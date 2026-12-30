"""Demo window: one single surface and one collection, sharing an undo stack.

Run: python tests/gui/demo_opt_sfc.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from PySide6.QtCore import Qt
from PySide6.QtGui import QKeySequence, QUndoStack
from PySide6.QtWidgets import QApplication, QMainWindow, QSplitter

from JenTrace.gui.widgets.opt_sfc_widget import OptSfcWidget
from core.opt_sfc import aspheric, grin, paraxial, standard


def build():
    window = QMainWindow()
    window.setWindowTitle("opt_sfc demo")
    window.resize(1100, 600)
    stack = QUndoStack(window)

    lens = standard(5, 1 / 30, "N-BK7")
    lens.mark_variable("curvature")
    splitter = QSplitter(Qt.Orientation.Vertical)
    splitter.addWidget(OptSfcWidget(standard(), stack))
    splitter.addWidget(OptSfcWidget([lens, paraxial(), grin(), aspheric()], stack))
    splitter.setSizes([150, 450])
    window.setCentralWidget(splitter)

    bar = window.addToolBar("Undo")
    undo, redo = stack.createUndoAction(window), stack.createRedoAction(window)
    undo.setShortcuts(QKeySequence.StandardKey.Undo)
    redo.setShortcuts(QKeySequence.StandardKey.Redo)
    bar.addActions([undo, redo])
    return window


if __name__ == "__main__":
    app = QApplication(sys.argv)
    demo = build()
    demo.show()
    sys.exit(app.exec())
