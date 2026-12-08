import unittest

import numpy as np

from voronoi_grid import MovementPlan, VoronoiGrid


class CellDivisionTests(unittest.TestCase):
    def setUp(self):
        self.addCleanup(np.random.set_state, np.random.get_state())
        np.random.seed(3)
        self.grid = VoronoiGrid((30, 5), 1.0, 0.35, 'honeycomb')

    def _moved(self, before):
        moved = np.where(np.linalg.norm(self.grid.cells[:len(before)] - before, axis=1) > 1e-12)[0]
        return [int(i) for i in moved]

    def test_daughters_are_symmetric_about_the_mother(self):
        before = self.grid.copy_cells()
        new = self.grid.cell_proliferation(n=1, mode='area')
        mother = self._moved(before)
        self.assertEqual(len(mother), 1)
        a, b = self.grid.cells[mother[0]], self.grid.cells[new[0]]
        np.testing.assert_allclose((a + b) / 2, before[mother[0]], atol=1e-12)
        self.assertAlmostEqual(float(np.linalg.norm(a - b)), 0.75)
        # Neither daughter stays at the mother's original position.
        self.assertGreater(float(np.linalg.norm(b - before[mother[0]])), 0.3)

    def test_one_event_does_not_divide_a_newborn_cell(self):
        before = self.grid.copy_cells()
        new = self.grid.cell_proliferation(n=2, mode='area')
        mothers = self._moved(before)
        self.assertEqual(len(new), 2)
        self.assertEqual(len(mothers), 2)
        distances = np.linalg.norm(self.grid.cells[:, None] - self.grid.cells[None], axis=2)
        distances += np.eye(len(distances)) * 10
        self.assertGreater(float(distances.min()), 0.3)

    def test_repeated_events_with_movement_avoid_coincident_seeds(self):
        # Only cells the event created or moved are checked: convergent extension alone can
        # bring two untouched cells within 0.01 of each other in long runs.
        plan = MovementPlan(random_strength=0.02, convergent_strength=0.04, repulsion_strength=0.06)
        for frame in range(1, 201):
            if frame % 20 == 0:
                before = self.grid.copy_cells()
                new = self.grid.cell_proliferation(n=2, mode='area')
                changed = self._moved(before) + list(new)
                d = np.linalg.norm(self.grid.cells[changed, None] - self.grid.cells[None], axis=2)
                d[np.arange(len(changed)), changed] = np.inf
                self.assertGreater(float(d.min()), 0.1, f'near-coincident seeds at frame {frame}')
            self.grid.apply_movement(plan)

    def test_area_mode_never_divides_a_tissue_boundary_cell(self):
        # Edge cells that are not hull points have closed polygons reaching far outside the
        # tissue; their area is not a cell size and must not make them the largest cell.
        plan = MovementPlan(random_strength=0.02, convergent_strength=0.04, repulsion_strength=0.06)
        for frame in range(1, 201):
            if frame % 20 == 0:
                boundary = self.grid.get_boundary_cell_indices()
                before = self.grid.copy_cells()
                self.grid.cell_proliferation(n=2, mode='area')
                mothers = self._moved(before)
                self.assertEqual(len(mothers), 2)
                self.assertFalse(boundary.intersection(mothers), f'boundary mother at frame {frame}')
            self.grid.apply_movement(plan)

    def test_daughters_inherit_state_and_custom_separation(self):
        state = np.arange(len(self.grid.cells) * 2, dtype=float).reshape(-1, 2)
        before = self.grid.copy_cells()
        new, out = self.grid.cell_proliferation(n=1, concentrations=state, daughter_separation=0.5)
        mother = self._moved(before)[0]
        np.testing.assert_array_equal(out[new[0]], state[mother])
        self.assertEqual(out.shape, (len(state) + 1, 2))
        self.assertAlmostEqual(float(np.linalg.norm(self.grid.cells[mother] - self.grid.cells[new[0]])), 0.5)

    def test_target_indices_divide_the_requested_cell_once(self):
        target = self.grid.get_inner_cell_indices()[0]
        before = self.grid.copy_cells()
        new = self.grid.cell_proliferation(target_indices=[target, target])
        self.assertEqual(len(new), 1)
        self.assertEqual(self._moved(before), [target])

    def test_signed_targets_use_the_original_cell_rows(self):
        before = self.grid.copy_cells()
        first = self.grid.get_inner_cell_indices()[0]
        last = len(before) - 1
        new = self.grid.cell_proliferation(target_indices=[first, np.int64(-1), last])
        self.assertEqual(len(new), 2)
        self.assertEqual(self._moved(before), [first, last])

    def test_out_of_range_targets_are_skipped(self):
        before = self.grid.copy_cells()
        first = self.grid.get_inner_cell_indices()[0]
        new = self.grid.cell_proliferation(target_indices=[first, len(before), -len(before) - 1])
        self.assertEqual(len(new), 1)
        self.assertEqual(self._moved(before), [first])

    def test_noninteger_target_leaves_the_grid_unchanged(self):
        before = self.grid.copy_cells()
        first = self.grid.get_inner_cell_indices()[0]
        with self.assertRaises(TypeError):
            self.grid.cell_proliferation(target_indices=[first, first + 0.5])
        np.testing.assert_array_equal(self.grid.cells, before)

    def test_invalid_separation_leaves_the_grid_unchanged(self):
        before = self.grid.copy_cells()
        for separation in (0, -0.5, np.inf, np.nan):
            with self.subTest(separation=separation):
                with self.assertRaisesRegex(ValueError, 'finite and positive'):
                    self.grid.cell_proliferation(daughter_separation=separation)
                np.testing.assert_array_equal(self.grid.cells, before)


if __name__ == '__main__':
    unittest.main()
