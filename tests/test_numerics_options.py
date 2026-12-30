"""Euler timing, lattice scaling, movement limits and the template model options."""

import json
import logging
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

import numpy as np
from scipy.spatial import cKDTree

from biophysics_model import BiophysicsModel
from gui.model_files import model_grid, model_request, normalize_model
from voronoi_grid import MovementPlan, VoronoiGrid

ROOT = Path(__file__).resolve().parents[1]
MINIMAL_MODEL = {'params': 'params = dict(dT=0.05, n_var=1)',
                 'ode': 'def ode(Y, t, params, cell_positions):\n    return np.zeros_like(Y)'}


def legacy_honeycomb(shape, cell_dist, pos_rand):
    """The honeycomb coordinates of the manuscript runs."""
    cells = []
    for x in range(shape[0]):
        for y in range(shape[1]):
            if y % 2 == 0:
                px = x + (1 + (np.random.random_sample() - 0.5) * pos_rand) * cell_dist
                py = y + (1 + (np.random.random_sample() - 0.5) * pos_rand) * cell_dist
            else:
                px = x + (1 + (np.random.random_sample() - 0.5) * pos_rand) * cell_dist + 0.5 * cell_dist
                py = y + (1 + (np.random.random_sample() - 0.5) * pos_rand) * cell_dist
            cells.append([px, py])
    return np.array(cells)


def run_static(grid, plan, steps, d_t=1.0):
    """Move a grid with a plan through BiophysicsModel; return the positions per frame."""
    model = BiophysicsModel(len(grid.cells), {'dT': d_t}, lambda Y, t, p, c: np.zeros_like(Y),
                            init_Y=np.zeros((len(grid.cells), 1)), vor_grid=grid, movement_plan=plan)
    _, positions = model.simulate(steps * d_t)
    return [np.asarray(frame) for frame in positions]


class EulerTimeTests(unittest.TestCase):
    def test_derivative_uses_the_time_at_the_start_of_each_step(self):
        grid = VoronoiGrid((4, 4), 1.0, 0.0, 'honeycomb')
        seen = []

        def ode(Y, t, params, cell_positions):
            seen.append(t)
            return np.ones_like(Y)

        model = BiophysicsModel(len(grid.cells), {'dT': 0.25}, ode,
                                init_Y=np.zeros((len(grid.cells), 1)), vor_grid=grid)
        history, _ = model.simulate(1.0)
        np.testing.assert_allclose(seen, [0.0, 0.25, 0.5])
        self.assertEqual(len(history), 4)
        np.testing.assert_allclose(history[-1], 0.75)


class LatticeTests(unittest.TestCase):
    def test_honeycomb_at_unit_distance_matches_earlier_releases(self):
        np.random.seed(3)
        legacy = legacy_honeycomb((7, 5), 1.0, 0.35)
        np.random.seed(3)
        grid = VoronoiGrid((7, 5), 1.0, 0.35, 'honeycomb')
        np.testing.assert_array_equal(grid.cells, legacy)

    def test_lattice_and_jitter_scale_with_cell_distance(self):
        for mode in ('honeycomb', 'hexagonal'):
            np.random.seed(5)
            unit = VoronoiGrid((6, 4), 1.0, 0.3, mode).cells
            np.random.seed(5)
            scaled = VoronoiGrid((6, 4), 2.5, 0.3, mode).cells
            np.testing.assert_allclose(scaled, 2.5 * unit)

    def test_hexagonal_cells_are_one_distance_from_six_neighbours(self):
        grid = VoronoiGrid((9, 9), 1.3, 0.0, 'hexagonal')
        tree = cKDTree(grid.cells)
        distances, _ = tree.query(grid.cells, k=2)
        np.testing.assert_allclose(distances[:, 1], 1.3)
        centre = int(np.argmin(np.linalg.norm(grid.cells - grid.cells.mean(0), axis=1)))
        self.assertEqual(len(tree.query_ball_point(grid.cells[centre], 1.3 + 1e-9)), 7)


class MovementLimitTests(unittest.TestCase):
    def test_defaults_keep_the_earlier_rules(self):
        plan = MovementPlan()
        self.assertEqual(plan.repulsion_range, 1.5)
        self.assertEqual(plan.convergent_min_spacing, 0.0)
        self.assertFalse(plan.confine)

    def test_invalid_settings_are_rejected(self):
        for settings in ({'repulsion_range': 0.0}, {'convergent_min_spacing': -0.1},
                         {'confine_margin': -1.0}, {'repulsion_range': float('nan')}):
            with self.assertRaises(ValueError):
                MovementPlan(**settings)

    def test_repulsion_acts_only_within_its_range(self):
        cells = VoronoiGrid((8, 8), 1.0, 0.0, 'hexagonal').cells
        short = VoronoiGrid.from_cells(cells)
        short.apply_movement(MovementPlan(repulsion_strength=0.1, repulsion_range=0.99))
        np.testing.assert_array_equal(short.cells, cells)
        default = VoronoiGrid.from_cells(cells)
        default.apply_movement(MovementPlan(repulsion_strength=0.1))
        self.assertFalse(np.array_equal(default.cells, cells))

    def test_spacing_limited_convergent_extension_keeps_cells_apart(self):
        np.random.seed(11)
        start = VoronoiGrid((30, 5), 1.0, 0.35, 'honeycomb').cells
        initial_gap = cKDTree(start).query(start, k=2)[0][:, 1].min()

        def smallest_gap(plan):
            frames = run_static(VoronoiGrid.from_cells(start), plan, 300)
            return min(cKDTree(f).query(f, k=2)[0][:, 1].min() for f in frames)

        self.assertLess(smallest_gap(MovementPlan(convergent_strength=0.04)), 0.1)
        limited = smallest_gap(MovementPlan(convergent_strength=0.04, convergent_min_spacing=0.5))
        self.assertGreaterEqual(limited, min(0.5, initial_gap) - 1e-12)

    def test_spacing_limited_convergent_extension_stops_at_the_midline(self):
        np.random.seed(2)
        grid = VoronoiGrid((12, 9), 1.0, 0.35, 'honeycomb')
        before = grid.copy_cells()
        centre_y = before[:, 1].mean()
        grid.apply_movement(MovementPlan(convergent_strength=0.3, convergent_min_spacing=0.2))
        old, new = before[:, 1] - centre_y, grid.cells[:, 1] - centre_y
        self.assertTrue(np.all(old * new >= -1e-12))                  # landing on the midline may round across it
        self.assertTrue(np.all(np.abs(new) <= np.abs(old) + 1e-12))
        self.assertTrue(np.any(np.abs(new) < np.abs(old)))

    def test_confinement_keeps_cells_in_the_starting_box(self):
        np.random.seed(7)
        grid = VoronoiGrid((10, 10), 1.0, 0.35, 'honeycomb')
        start = grid.copy_cells()
        low, high = start.min(0) - 0.5, start.max(0) + 0.5
        free = run_static(VoronoiGrid.from_cells(start), MovementPlan(random_strength=0.3, repulsion_strength=0.08), 60)
        self.assertTrue(np.any(free[-1] < low) or np.any(free[-1] > high))
        frames = run_static(grid, MovementPlan(random_strength=0.3, repulsion_strength=0.08, confine=True), 60)
        for frame in frames:
            self.assertTrue(np.all(frame >= low - 1e-12) and np.all(frame <= high + 1e-12))

    def test_direct_movement_fixes_the_box_on_first_use(self):
        np.random.seed(8)
        grid = VoronoiGrid((6, 6), 1.0, 0.35, 'honeycomb')
        low, high = grid.cells.min(0) - 1.0, grid.cells.max(0) + 1.0
        for _ in range(40):
            grid.apply_movement(MovementPlan(random_strength=0.5, confine=True, confine_margin=1.0))
        self.assertTrue(np.all(grid.cells >= low - 1e-12) and np.all(grid.cells <= high + 1e-12))


class ModelFileTests(unittest.TestCase):
    def test_new_keys_default_to_the_earlier_rules(self):
        config = normalize_model(MINIMAL_MODEL)
        self.assertEqual(config['move_repulsion_range'], '1.5')
        self.assertEqual(config['move_ce_min_spacing'], '0.0')
        self.assertIs(config['move_confine'], False)
        grid = VoronoiGrid.from_cells(VoronoiGrid((4, 4), 1.0, 0.0, 'honeycomb').cells)
        self.assertEqual(model_request(config, grid).movement, MovementPlan())

    def test_movement_keys_reach_the_plan(self):
        config = normalize_model({**MINIMAL_MODEL, 'move_ce': True, 'move_ce_strength': 0.04,
                                  'move_repulsion_range': 1.0, 'move_ce_min_spacing': 0.4,
                                  'move_confine': True})
        grid = VoronoiGrid.from_cells(VoronoiGrid((4, 4), 1.0, 0.0, 'honeycomb').cells)
        plan = model_request(config, grid).movement
        self.assertEqual((plan.convergent_strength, plan.repulsion_range, plan.convergent_min_spacing, plan.confine),
                         (0.04, 1.0, 0.4, True))

    def test_invalid_keys_are_rejected(self):
        for bad in ({'move_repulsion_range': 0}, {'move_ce_min_spacing': -0.1},
                    {'move_confine': 'yes'}, {'grid_mode': 5}):
            with self.assertRaises(ValueError):
                normalize_model({**MINIMAL_MODEL, **bad})

    def test_hexagonal_grid_mode(self):
        config = normalize_model({**MINIMAL_MODEL, 'grid_mode': 4, 'grid_shape_x': 5,
                                  'grid_shape_y': 4, 'pos_rand': 0.0})
        grid = model_grid(config)
        self.assertEqual(grid.mode, 'hexagonal')
        self.assertEqual(len(grid.cells), 20)


def template_ode(name):
    config = json.loads((ROOT / 'templates' / name).read_text(encoding='utf-8'))
    namespace = {}
    exec(config['ode'], namespace)
    params = eval(config['params'].split('=', 1)[1], {'__builtins__': {}, 'dict': dict}, {})
    return namespace['ode'], params


class TemplateOptionTests(unittest.TestCase):
    def setUp(self):
        np.random.seed(4)
        cells = VoronoiGrid((6, 6), 1.0, 0.35, 'honeycomb').cells
        self.positions = np.vstack([cells, [[40.0, 40.0]]])       # the last cell has no short contact
        self.Y = np.random.rand(len(self.positions), 3) * 30 + 1

    def derivative(self, ode, params, seed=9):
        np.random.seed(seed)
        return ode(self.Y.copy(), 0.0, params, self.positions)

    def test_defaults_reproduce_the_manuscript_rule(self):
        for name in ('3.Ionocyte-like.json', '5.CNS-like.json'):
            ode, params = template_ode(name)
            self.assertEqual((params['noise_ref_dT'], params['isolated_cells']), (0.05, 'hold'))
            legacy = {k: v for k, v in params.items() if k not in ('noise_ref_dT', 'isolated_cells')}
            current = self.derivative(ode, params)
            np.testing.assert_array_equal(current, self.derivative(ode, legacy))
            np.testing.assert_array_equal(current[-1], 0.0)

    def test_noise_amplitude_scales_with_the_square_root_of_the_step(self):
        ode, params = template_ode('3.Ionocyte-like.json')
        quiet = self.derivative(ode, {**params, 'dT': 0.0125, 'Dgr_Noise': 0.0})[:, 0]
        offset = 0.005 * self.Y[:, 0]                                # the mean shift a * 0.5 * D
        scaled = self.derivative(ode, {**params, 'dT': 0.0125})[:, 0] - quiet - offset
        per_step = self.derivative(ode, {**params, 'dT': 0.0125, 'noise_ref_dT': None})[:, 0] - quiet - offset
        np.testing.assert_allclose(scaled[:-1], 2 * per_step[:-1], atol=1e-9)   # the isolated cell is held

    def test_zero_input_updates_isolated_cells(self):
        ode, params = template_ode('3.Ionocyte-like.json')
        self.Y[-1] = [1.0, 0.5, 1.0]                                  # low repressor: Delta production dominates
        dY = self.derivative(ode, {**params, 'isolated_cells': 'zero_input'})
        self.assertAlmostEqual(dY[-1, 1], -self.Y[-1, 1])
        self.assertGreater(dY[-1, 0], 0)
        with self.assertRaises(ValueError):
            self.derivative(ode, {**params, 'isolated_cells': 'freeze'})


class DefaultOdeTests(unittest.TestCase):
    def test_isolated_cells_are_updated_and_input_is_never_negative(self):
        from gui.default_ode import get_default_ode
        from gui.default_params import get_default_params
        from gui.simulation_session import SimulationSession

        ode = SimulationSession._compile_model(get_default_ode())[0]
        params = eval(get_default_params().split('=', 1)[1], {'__builtins__': {}, 'dict': dict}, {})
        params.update(sD_ratio=0.5, KsD_inhib=5.0, isolated_cells='zero_input')
        np.random.seed(4)
        positions = np.vstack([VoronoiGrid((5, 5), 1.0, 0.35, 'honeycomb').cells, [[40.0, 40.0]]])
        Y = np.random.rand(len(positions), params['n_var']) * 30 + 1
        dY = ode(Y.copy(), 0.0, params, positions)
        self.assertTrue(np.isfinite(dY).all())
        self.assertAlmostEqual(dY[-1, 1], -Y[-1, 1])


class GuiSettingsTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PyQt6.QtWidgets import QApplication
        cls.app = QApplication.instance() or QApplication([])

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.patches = [
            patch.dict(os.environ, {'VORONOI_CELL_ODE_DATA_DIR': self.temp.name}),
            patch('gui.main_window.CONFIG_PATH', str(Path(self.temp.name, 'config.json'))),
            patch('gui.main_window.CONFIG_EXAMPLE_PATH', str(Path(self.temp.name, 'no-example.json'))),
            patch('gui.main_window.setup_logger', return_value=logging.Logger('test-window')),
        ]
        for item in self.patches:
            item.start()
        from gui.main_window import MainWindow
        self.window = MainWindow()

    def tearDown(self):
        from PyQt6.QtCore import QCoreApplication, QEvent
        self.window.close()
        self.window.deleteLater()
        QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)
        self.app.processEvents()
        for item in reversed(self.patches):
            item.stop()
        self.temp.cleanup()

    def test_movement_limits_and_hexagonal_mode_round_trip(self):
        self.window.apply_config({**MINIMAL_MODEL, 'move_repulsion_range': '1.0',
                                  'move_ce_min_spacing': '0.4', 'move_confine': True, 'grid_mode': 4})
        config = self.window.current_config()
        self.assertEqual((config['move_repulsion_range'], config['move_ce_min_spacing'],
                          config['move_confine'], config['grid_mode']), ('1.0', '0.4', True, 4))
        self.window.on_preview()
        self.assertEqual(self.window.preview_canvas.get_grid().mode, 'hexagonal')
        self.window.apply_config(MINIMAL_MODEL)
        config = self.window.current_config()
        self.assertEqual((config['move_repulsion_range'], config['move_ce_min_spacing'], config['move_confine']),
                         ('1.5', '0.0', False))


if __name__ == '__main__':
    unittest.main()
