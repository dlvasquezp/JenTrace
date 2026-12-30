"""Main window for testing and debugging the opt_sfc widget only.

It is not the application main window, which will live in
src/JenTrace/gui/windows/ and combine the widgets of all classes.

Run: python tests/gui/opt_sfc_main_window_test.py
"""
import sys
from pathlib import Path
from string import Template

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from PySide6.QtCore import Qt
from PySide6.QtGui import (
    QAction, QActionGroup, QColor, QKeySequence, QPalette, QUndoStack,
)
from PySide6.QtWidgets import (
    QApplication, QFileDialog, QGroupBox, QMainWindow, QMessageBox, QSplitter,
    QToolBar, QVBoxLayout,
)

from JenTrace.gui.widgets.opt_sfc_widget import OptSfcWidget
from core.opt_sfc import aspheric, grin, paraxial, standard

# --------------------------------------------------------------------------
# Themes: one QSS template + one colour palette per theme
# --------------------------------------------------------------------------
QSS_TEMPLATE = Template("""
QMainWindow, QDialog { background-color: $bg; }
QWidget { color: $text; }
QLabel { background: transparent; }
QToolTip { background-color: $base; color: $text; border: 1px solid $border; }

QMenuBar, QToolBar, QStatusBar { background-color: $bg; color: $text; }
QMenuBar::item:selected { background: $button_hover; }
QMenu { background-color: $base; color: $text; border: 1px solid $border; }
QMenu::item:selected { background-color: $accent; color: $accent_text; }
QMenu::item:disabled { color: $muted; }
QMenu::separator { height: 1px; background: $border; margin: 3px 6px; }

QSplitter::handle { background: $border; }
QGroupBox { border: 1px solid $border; border-radius: 4px; margin-top: 10px; padding-top: 6px; }
QGroupBox::title { subcontrol-origin: margin; left: 8px; padding: 0 3px; }

QLineEdit, QComboBox, QAbstractItemView {
    background-color: $field; color: $text; border: 1px solid $border;
    border-radius: 3px;
    selection-background-color: $accent; selection-color: $accent_text;
}
QLineEdit { padding: 0 4px; }
QComboBox { padding: 1px 6px; }
QLineEdit:focus, QComboBox:focus { border: 1px solid $accent; }

QPushButton {
    background-color: $button; border: 1px solid $border;
    border-radius: 3px; padding: 3px 10px;
}
QPushButton:hover { background-color: $button_hover; }
QPushButton:pressed { background-color: $accent; color: $accent_text; }
QPushButton:disabled { background-color: $bg; color: $muted; }

QToolButton { background: transparent; border: 1px solid transparent; border-radius: 3px; }
QToolButton:hover { background-color: $button_hover; }
QToolButton:checked { background-color: $accent; color: $accent_text; }
QCheckBox:disabled, QToolButton:disabled { color: $muted; }

/* ---- the table header and surface rows (see opt_sfc_widget.py) ---- */
QFrame#headerRow { background-color: $button; border: 1px solid $border; border-radius: 3px; }
QFrame#headerRow QLabel { background: transparent; }
QFrame#objectRow { background-color: $alt; border: 1px solid $border; border-radius: 3px; }
QFrame#objectRow[selected="true"] { background-color: $row_sel; border: 1px solid $accent; }

QTabWidget::pane { border: 1px solid $border; background: transparent; }
QTabBar::tab {
    background: $button; border: 1px solid $border; border-bottom: none;
    padding: 2px 10px; margin-right: 2px;
}
QTabBar::tab:selected { background: $base; }

QScrollArea { border: none; }
QScrollArea > QWidget, QScrollArea > QWidget > QWidget { background-color: $bg; }
QScrollBar:vertical { background: $bg; width: 12px; margin: 0; }
QScrollBar:horizontal { background: $bg; height: 12px; margin: 0; }
QScrollBar::handle:vertical { background: $border; min-height: 24px; border-radius: 5px; margin: 2px; }
QScrollBar::handle:horizontal { background: $border; min-width: 24px; border-radius: 5px; margin: 2px; }
QScrollBar::handle:hover { background: $muted; }
QScrollBar::add-line, QScrollBar::sub-line { width: 0; height: 0; }
QScrollBar::add-page, QScrollBar::sub-page { background: none; }
""")

# "field" must be clearly lighter than "alt" in dark themes: the widget darkens the
# row colour to show disabled fields.
LIGHT = dict(bg="#f3f3f3", base="#ffffff", field="#ffffff", alt="#fafafa", text="#202020",
             muted="#8a8a8a", border="#c4c4c4", button="#e6e6e6", button_hover="#d6d6d6",
             accent="#2d7ff9", accent_text="#ffffff", row_sel="#dbe8fd")
DARK = dict(bg="#232629", base="#1b1e20", field="#41474e", alt="#2a2e32", text="#e6e6e6",
            muted="#7d848b", border="#565d65", button="#31363b", button_hover="#3d444a",
            accent="#3d8bfd", accent_text="#ffffff", row_sel="#2b3a55")

# Check box marks are drawn from the palette, not from the style sheet
PALETTES = {"Light": LIGHT, "Dark": DARK}
THEMES = {
    "Light": QSS_TEMPLATE.substitute(LIGHT),
    "Dark": QSS_TEMPLATE.substitute(DARK),
    "System default": "",  # no style sheet at all
}


# --------------------------------------------------------------------------
# Main window
# --------------------------------------------------------------------------
class OptSfcMainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("opt_sfc test window")
        self.resize(850, 600)

        self.undo_stack = QUndoStack(self)  # shared by all widgets
        self.splitter = QSplitter(Qt.Orientation.Vertical)
        self.setCentralWidget(self.splitter)
        self.panels: list[QGroupBox] = []

        self._themes = dict(THEMES)
        self._theme_actions: dict[str, QAction] = {}
        self._theme_group = QActionGroup(self)
        self._theme_group.setExclusive(True)
        self._current_theme = "Light"

        self._build_toolbar()
        self._build_menu()

        self.add_panel([standard(), paraxial(), grin(), aspheric()])  # collection
        self.add_panel(standard(material="N-BK7"))  # single object
        self.set_theme("Light")

    # -- panels ----------------------------------------------------------------
    def add_panel(self, surfaces=None) -> OptSfcWidget:
        """Show one surface, a list of surfaces, or an empty list."""
        box = QGroupBox(f"Panel {len(self.panels) + 1}")
        layout = QVBoxLayout(box)
        layout.setContentsMargins(2, 2, 2, 2)
        widget = OptSfcWidget(surfaces, self.undo_stack)
        layout.addWidget(widget)
        box.surface_widget = widget
        self.panels.append(box)
        self.splitter.addWidget(box)
        return widget

    def remove_panel(self):
        if self.panels:
            box = self.panels.pop()
            box.setParent(None)
            box.deleteLater()

    # -- menus / toolbar -------------------------------------------------------
    def _build_toolbar(self):
        bar = QToolBar("Panels")
        bar.setMovable(False)
        self.addToolBar(bar)
        bar.addAction("Add panel", lambda: self.add_panel())
        bar.addAction("Remove last panel", lambda: self.remove_panel())

    def _build_menu(self):
        edit = self.menuBar().addMenu("&Edit")
        undo = self.undo_stack.createUndoAction(self)
        undo.setShortcuts(QKeySequence.StandardKey.Undo)
        redo = self.undo_stack.createRedoAction(self)
        redo.setShortcuts(QKeySequence.StandardKey.Redo)
        edit.addActions([undo, redo])

        view = self.menuBar().addMenu("&View")
        self._theme_menu = view.addMenu("&Theme")
        for name in self._themes:
            self._add_theme_action(name)
        view.addAction("&Load stylesheet file...", self._load_stylesheet)
        toggle = QAction("Toggle &light / dark", self)
        toggle.setShortcut(QKeySequence("Ctrl+T"))
        toggle.triggered.connect(self._toggle_theme)
        view.addAction(toggle)

    def _add_theme_action(self, name):
        action = QAction(name, self, checkable=True)
        action.triggered.connect(lambda _=False, n=name: self.set_theme(n))
        self._theme_group.addAction(action)
        self._theme_menu.addAction(action)
        self._theme_actions[name] = action

    # -- theming ---------------------------------------------------------------
    def set_theme(self, name):
        app = QApplication.instance()
        palette = app.style().standardPalette()
        if name in PALETTES:
            role = QPalette.ColorRole
            for color_role, key in ((role.Window, "bg"), (role.Base, "field"),
                                    (role.Text, "text"), (role.WindowText, "text")):
                palette.setColor(color_role, QColor(PALETTES[name][key]))
        app.setPalette(palette)
        app.setStyleSheet(self._themes[name])
        self._current_theme = name
        self._theme_actions[name].setChecked(True)
        self.statusBar().showMessage(f"Theme: {name}", 3000)

    def _toggle_theme(self):
        self.set_theme("Dark" if self._current_theme != "Dark" else "Light")

    def _load_stylesheet(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "Load Qt style sheet", "",
            "Qt style sheet (*.qss *.css);;All files (*)")
        if not path:
            return
        try:
            text = Path(path).read_text(encoding="utf-8")
        except (OSError, UnicodeDecodeError) as exc:
            QMessageBox.warning(self, "Cannot read file", str(exc))
            return
        name = f"Custom: {Path(path).name}"
        is_new = name not in self._themes
        self._themes[name] = text  # also reloads an edited file
        if is_new:
            self._add_theme_action(name)
        self.set_theme(name)


if __name__ == "__main__":
    app = QApplication(sys.argv)
    app.setStyle("Fusion")  # consistent base so the themes look the same everywhere
    window = OptSfcMainWindow()
    window.show()
    sys.exit(app.exec())
