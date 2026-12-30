"""The models that ship with the application load, run and match the manuscript settings."""
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from gui.model_files import model_grid, model_request, read_model, template_files
from gui.simulation_session import SimulationSession

PROJECT = Path(__file__).resolve().parents[1]
TEMPLATES = ('1.Noisy_oscillator', '2.Activator-inhibitor(stripe)', '3.Ionocyte-like', '4.Cell_Cycle',
             '5.CNS-like', '6.PSM-like_with_DAPT', '7.cardiac_pulses')


def parameters(config):
    return eval(config['params'].split('=', 1)[1], {'__builtins__': {}, 'dict': dict}, {})


class ShippedModelTests(unittest.TestCase):
    def test_first_start_model_runs_with_the_manuscript_settings(self):
        config = read_model(PROJECT / 'config_example.json')
        params = parameters(config)
        self.assertEqual((params['sD_ratio'], params['KsD_inhib'], params['inhibition_rule'], params['n_var']),
                         (0.0765, 0.15, 'subtraction', 3))
        self.assertEqual((config['grid_shape_x'], config['grid_shape_y'], config['move_ce'], config['move_division']),
                         (20, 20, False, False))
        config['T'] = '0.5'
        np.random.seed(0)
        result = SimulationSession(model_request(config, model_grid(config))).run()
        self.assertEqual(result.history[-1].shape, (400, 3))
        self.assertTrue(np.isfinite(result.history[-1]).all())
        self.assertGreater(result.history[-1][:, 2].max(), 0)

    def test_built_in_defaults_and_soluble_delta_templates_share_one_model(self):
        from gui.default_ode import get_default_ode
        from gui.default_params import get_default_params
        example = read_model(PROJECT / 'config_example.json')
        self.assertEqual(example['ode'], get_default_ode().strip())
        self.assertEqual(example['params'], get_default_params().strip())
        for name, grid in (('3.Ionocyte-like', (20, 10)), ('5.CNS-like', (30, 5))):
            template = read_model(PROJECT / 'templates' / f'{name}.json')
            self.assertEqual(template['ode'], example['ode'])
            self.assertEqual({**parameters(template), 'sD_ratio': 0.0765}, parameters(example))
            self.assertEqual(parameters(template)['sD_ratio'], 0.0)
            self.assertEqual((template['grid_shape_x'], template['grid_shape_y']), grid)

    def test_seven_templates_are_listed_with_and_without_a_folder_beside_the_exe(self):
        with tempfile.TemporaryDirectory() as folder:
            folder = Path(folder)
            with patch.dict(os.environ, {'VORONOI_CELL_ODE_DATA_DIR': str(folder / 'settings')}), \
                    patch.object(sys, 'frozen', True, create=True), \
                    patch.object(sys, '_MEIPASS', str(PROJECT), create=True), \
                    patch.object(sys, 'executable', str(folder / 'VoronoiCellODE.exe')):
                self.assertEqual(tuple(path.stem for path in template_files()), TEMPLATES)
                (folder / 'templates').mkdir()
                edited = folder / 'templates' / '4.Cell_Cycle.json'
                edited.write_text(json.dumps({'ode': '', 'params': ''}), encoding='utf-8')
                self.assertEqual(tuple(path.stem for path in template_files()), TEMPLATES)
                self.assertIn(edited, template_files())


if __name__ == '__main__':
    unittest.main()
