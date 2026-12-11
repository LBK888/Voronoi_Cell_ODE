"""Exercise the light application UI when Windows supplies a dark palette."""

from contextlib import ExitStack
import logging
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')

from PyQt6.QtCore import QCoreApplication, QEvent
from PyQt6.QtGui import QColor, QPalette
from PyQt6.QtWidgets import QApplication, QLabel

from gui.main_window import MainWindow


def contrast(first, second):
    def luminance(color):
        channels = [color.redF(), color.greenF(), color.blueF()]
        linear = [c / 12.92 if c <= .04045 else ((c + .055) / 1.055) ** 2.4
                  for c in channels]
        return sum(c * weight for c, weight in zip(linear, (.2126, .7152, .0722)))
    low, high = sorted((luminance(first), luminance(second)))
    return (high + .05) / (low + .05)


class DarkSystemPaletteTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])

    def setUp(self):
        self.original_style = self.app.style().objectName()
        self.original_palette = self.app.palette()
        self.app.setStyle('Fusion')
        dark = QPalette()
        for role in (QPalette.ColorRole.Window, QPalette.ColorRole.Base, QPalette.ColorRole.Button):
            dark.setColor(role, QColor('#202020'))
        for role in (QPalette.ColorRole.WindowText, QPalette.ColorRole.Text, QPalette.ColorRole.ButtonText):
            dark.setColor(role, QColor('#eeeeee'))
        self.app.setPalette(dark)
        self.stack = ExitStack()
        directory = self.stack.enter_context(tempfile.TemporaryDirectory())
        self.stack.enter_context(patch.dict(os.environ, {'VORONOI_CELL_ODE_DATA_DIR': directory}))
        self.stack.enter_context(patch('gui.main_window.CONFIG_PATH', str(Path(directory, 'config.json'))))
        self.stack.enter_context(patch('gui.main_window.CONFIG_EXAMPLE_PATH', str(Path(directory, 'absent.json'))))
        self.stack.enter_context(patch('gui.main_window.setup_logger', return_value=logging.Logger('theme-test')))
        self.window = MainWindow()
        self.window.show()
        self.app.processEvents()

    def tearDown(self):
        self.window.close()
        self.window.deleteLater()
        QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)
        self.app.processEvents()
        self.stack.close()
        self.app.setStyle(self.original_style)
        self.app.setPalette(self.original_palette)

    def test_main_window_hints_and_actions_have_readable_contrast(self):
        hint = self.window.findChild(QLabel, 'fieldHint')
        self.assertIsNotNone(hint)
        palette = hint.palette()
        self.assertGreaterEqual(contrast(palette.color(QPalette.ColorRole.WindowText),
                                         palette.color(QPalette.ColorRole.Window)), 4.5)
        palette = self.window.open_node_editor_btn.palette()
        self.assertGreaterEqual(contrast(palette.color(QPalette.ColorRole.ButtonText),
                                         palette.color(QPalette.ColorRole.Button)), 4.5)
        self.assertGreater(self.window.cell_dist_edit.palette().color(QPalette.ColorRole.Base).lightnessF(), .9)

    def test_embedded_code_editors_keep_readable_dark_backgrounds(self):
        for editor in (self.window.ode_edit, self.window.params_edit, self.window.color_func_edit):
            with self.subTest(editor=editor):
                palette = editor.palette()
                self.assertLess(palette.color(QPalette.ColorRole.Base).lightnessF(), .2)
                self.assertGreaterEqual(contrast(palette.color(QPalette.ColorRole.Text),
                                                 palette.color(QPalette.ColorRole.Base)), 7)


if __name__ == '__main__':
    unittest.main()
