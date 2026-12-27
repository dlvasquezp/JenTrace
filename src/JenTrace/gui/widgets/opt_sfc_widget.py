"""Widget that shows and edits optical surfaces through an OptSfcModel."""
from PySide6.QtCore import (
    QEvent, QItemSelection, QItemSelectionModel, QModelIndex, QPersistentModelIndex,
    Qt, Signal,
)
from PySide6.QtGui import QKeySequence
from PySide6.QtWidgets import (
    QCheckBox, QComboBox, QCompleter, QFrame, QGridLayout, QHBoxLayout, QLabel,
    QLineEdit, QPushButton, QScrollArea, QTabWidget, QToolButton, QVBoxLayout, QWidget,
)

from JenTrace.gui.models.opt_sfc_model import (
    CHECK, CHOICES, COLUMNS, COMMON_NAMES, EDIT, SUGGESTIONS, SURFACE_CLASSES,
    OptSfcModel, parameters,
)

ARROW_CLOSED = "\u25B8"  # ▸
ARROW_OPEN = "\u25BE"    # ▾
OTHERS_PER_LINE = 4

# Table columns: attribute -> (header, widest text the editor must show)
HEADERS = {
    "surfType": ("Type", max(SURFACE_CLASSES, key=len)),
    "thickness": ("Thickness", "-0.000000"),
    "curvature": ("Curvature", "-0.000000"),
    "material": ("Material", max(SUGGESTIONS["material"], key=len)),
    "clearSemDia": ("Clear semi-diameter", "-0.000000"),
}
VARIABLE_HEADER = "v"
NUMBER_WIDTH, ARROW_WIDTH, CHECK_WIDTH = 28, 18, 22
EDITOR_PADDING, COMBO_PADDING = 16, 44
CELL_SPACING, COLUMN_SPACING = 4, 8
MAX_MESSAGE = 160

# Translucent colours, so they work on top of light and dark themes. Attributes that
# are None (not used by the surface type) are disabled and get a darker background.
STATE_STYLE = """
QLineEdit:disabled { background-color: rgba(0, 0, 0, 70); }
QLineEdit[variable="true"] { background-color: rgba(255, 165, 0, 90); }
QLineEdit[pending="true"], QComboBox[pending="true"], QCheckBox[pending="true"] {
    border: 1px dashed rgb(45, 127, 249);
}
"""


def _set_state(widget, name, value):
    """Set a dynamic property and make the style sheet re-evaluate."""
    if widget.property(name) != value:
        widget.setProperty(name, value)
        widget.style().unpolish(widget)
        widget.style().polish(widget)


class _LineEdit(QLineEdit):
    """Leaves Ctrl+Z / Ctrl+Y to the window unless the user is typing."""

    def event(self, event):
        if (event.type() == QEvent.Type.ShortcutOverride and not self.isModified()
                and (event.matches(QKeySequence.StandardKey.Undo)
                     or event.matches(QKeySequence.StandardKey.Redo))):
            event.ignore()
            return False
        return super().event(event)


class _ComboBox(QComboBox):
    """Ignores the wheel, so scrolling the list cannot change a value."""

    def wheelEvent(self, event):
        event.ignore()


def _can_be_variable(name):
    return any(name in cls.validOptimizationParam for cls in SURFACE_CLASSES.values())


def _editor_width(widget, name):
    """Width of a table column, the same for the header and all rows."""
    text = widget.fontMetrics().horizontalAdvance(HEADERS[name][1])
    return text + (COMBO_PADDING if name in CHOICES else EDITOR_PADDING)


def _row_layout(parent=None):
    """Horizontal layout shared by the header and the rows, so the columns match."""
    layout = QHBoxLayout() if parent is None else QHBoxLayout(parent)
    layout.setContentsMargins(0, 0, 0, 0)
    layout.setSpacing(COLUMN_SPACING)
    return layout


class HeaderRow(QFrame):
    """Column titles of the common attributes."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName("headerRow")  # can be styled by the themes
        self.setFrameShape(QFrame.Shape.StyledPanel)
        outer = QVBoxLayout(self)
        outer.setContentsMargins(2, 1, 2, 1)
        layout = _row_layout()
        outer.addLayout(layout)

        number = QLabel("#")
        number.setFixedWidth(NUMBER_WIDTH)
        number.setAlignment(Qt.AlignmentFlag.AlignCenter)
        layout.addWidget(number)
        layout.addSpacing(ARROW_WIDTH + COLUMN_SPACING)

        for name in COMMON_NAMES:
            cell = QHBoxLayout()
            cell.setSpacing(CELL_SPACING)
            title = QLabel(HEADERS[name][0])
            title.setToolTip(name)
            if name != COMMON_NAMES[-1]:  # the last title may be wider than its column
                title.setFixedWidth(_editor_width(self, name))
            cell.addWidget(title)
            if _can_be_variable(name):
                variable = QLabel(VARIABLE_HEADER)
                variable.setFixedWidth(CHECK_WIDTH)
                variable.setAlignment(Qt.AlignmentFlag.AlignCenter)
                variable.setToolTip("Optimization variable")
                cell.addWidget(variable)
            layout.addLayout(cell)
        layout.addStretch(1)


class _TableArea(QScrollArea):
    """Scroll area with a header that stays on top and follows sideways scrolling."""

    def __init__(self, header, content, parent=None):
        super().__init__(parent)
        self._header = header
        header.setParent(self)
        content.setMinimumWidth(header.sizeHint().width())
        self.setWidgetResizable(True)
        self.setWidget(content)
        self.horizontalScrollBar().valueChanged.connect(self._place_header)

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self._place_header()

    def event(self, event):
        if event.type() == QEvent.Type.LayoutRequest:
            self._place_header()
        return super().event(event)

    def _place_header(self, *_):
        height = self._header.sizeHint().height()
        if self.viewportMargins().top() != height + 2:
            self.setViewportMargins(0, height + 2, 0, 0)
        frame = self.frameWidth()
        self._header.setGeometry(frame - self.horizontalScrollBar().value(), frame,
                                 max(self.widget().width(), self.viewport().width()), height)


class AttributeField(QWidget):
    """Editor + "optimization variable" check box for one model cell.

    Table cells (labelled=False) have the width of their column and no label.
    """

    def __init__(self, model, row_index, name, labelled=True, parent=None):
        super().__init__(parent)
        self._model = model
        self._row_index = row_index
        self._column = COLUMNS.index(name)

        layout = QHBoxLayout(self)
        # The right margin keeps the check box next to its own field
        layout.setContentsMargins(0, 0, 10 if labelled else 0, 0)
        layout.setSpacing(CELL_SPACING)
        if labelled:
            layout.addWidget(QLabel(name))

        if name in CHOICES:
            self.editor = _ComboBox()
            self.editor.addItems(CHOICES[name])
            self.editor.activated.connect(self._commit)
        else:
            self.editor = _LineEdit()
            self.editor.setMinimumWidth(50)
            self.editor.editingFinished.connect(self._commit)
            if name in SUGGESTIONS:
                completer = QCompleter(SUGGESTIONS[name], self.editor)
                completer.setCaseSensitivity(Qt.CaseSensitivity.CaseInsensitive)
                self.editor.setCompleter(completer)
        if not labelled:
            self.editor.setFixedWidth(_editor_width(self, name))
        layout.addWidget(self.editor, 1)

        self.check = QCheckBox()
        self.check.setFixedWidth(CHECK_WIDTH)
        self.check.setToolTip(f"Use {name} as optimization variable")
        policy = self.check.sizePolicy()
        policy.setRetainSizeWhenHidden(_can_be_variable(name))  # keeps the columns aligned
        self.check.setSizePolicy(policy)
        self.check.clicked.connect(self._commit_check)
        layout.addWidget(self.check)

        flags = self._index().flags()
        self.editor.setEnabled(bool(flags & Qt.ItemFlag.ItemIsEditable))
        self.check.setVisible(bool(flags & Qt.ItemFlag.ItemIsUserCheckable))
        self.refresh()

    def refresh(self):
        """Show the model values, without disturbing text that is being typed."""
        index = self._index()
        value = index.data(EDIT)
        text = "" if value is None else str(value)
        if isinstance(self.editor, QComboBox):
            self.editor.setCurrentText(text)
        elif not self.editor.isModified():
            if self.editor.text() != text:
                self.editor.setText(text)
                self.editor.setCursorPosition(0)
            self.editor.setToolTip(text)

        state = index.data(CHECK)
        variable = state is not None and Qt.CheckState(state) == Qt.CheckState.Checked
        self.check.setChecked(variable)
        _set_state(self.editor, "variable", variable)
        pending = bool(index.data(OptSfcModel.PendingRole))
        _set_state(self.editor, "pending", pending)
        _set_state(self.check, "pending", pending)

    def _index(self):
        return self._model.index(self._row_index.row(), self._column)

    def _commit(self, *_):
        if not self._row_index.isValid():
            return
        if isinstance(self.editor, QComboBox):
            text = self.editor.currentText()
        elif self.editor.isModified():
            text = self.editor.text()
            self.editor.setModified(False)
        else:
            return
        self._model.setData(self._index(), text)
        if self._row_index.isValid():
            self.refresh()  # restores the stored value after a rejected input

    def _commit_check(self, checked):
        if self._row_index.isValid():
            self._model.setData(self._index(), checked, CHECK)
            self.refresh()


class SurfaceRow(QFrame):
    """One surface: common attributes on top, the others in tabs below."""

    selectToggled = Signal(bool)

    def __init__(self, model, row, parent=None):
        super().__init__(parent)
        self._row_index = QPersistentModelIndex(model.index(row, 0))
        self.surface_class = type(model.surface(row))
        self.fields = {}

        self.setObjectName("objectRow")  # used by the themes of the main window
        self.setProperty("selected", False)
        self.setFrameShape(QFrame.Shape.StyledPanel)
        outer = QVBoxLayout(self)
        outer.setContentsMargins(2, 1, 2, 1)
        outer.setSpacing(1)

        top = _row_layout()
        self.number = QToolButton()
        self.number.setCheckable(True)
        self.number.setFixedSize(NUMBER_WIDTH, 20)
        self.number.setToolTip("List position. Click to select / deselect")
        self.number.toggled.connect(self.selectToggled)
        top.addWidget(self.number)

        self.arrow = QToolButton()
        self.arrow.setText(ARROW_CLOSED)
        self.arrow.setAutoRaise(True)
        self.arrow.setFixedSize(ARROW_WIDTH, 20)
        self.arrow.setToolTip("Show / hide the other attributes")
        self.arrow.clicked.connect(lambda: self.set_expanded(not self.expanded))
        top.addWidget(self.arrow)

        for name in COMMON_NAMES:
            self.fields[name] = AttributeField(model, self._row_index, name, labelled=False)
            top.addWidget(self.fields[name])
        top.addStretch(1)
        outer.addLayout(top)

        self.tabs = QTabWidget()
        self.tabs.setDocumentMode(True)
        self.tabs.setVisible(False)
        page = QWidget()
        grid = QGridLayout(page)
        grid.setContentsMargins(4, 2, 4, 2)
        others = [n for n in parameters(self.surface_class) if n not in COMMON_NAMES]
        for i, name in enumerate(others):
            self.fields[name] = AttributeField(model, self._row_index, name)
            grid.addWidget(self.fields[name], i // OTHERS_PER_LINE, i % OTHERS_PER_LINE)
        for column in range(OTHERS_PER_LINE):
            grid.setColumnStretch(column, 1)
        self.tabs.addTab(page, "Other attributes")
        self.arrow.setEnabled(bool(others))
        outer.addWidget(self.tabs)
        self.refresh()

    @property
    def row(self):
        return self._row_index.row()

    @property
    def expanded(self):
        return not self.tabs.isHidden()

    def set_expanded(self, expanded):
        expanded = expanded and self.arrow.isEnabled()
        self.tabs.setVisible(expanded)
        self.arrow.setText(ARROW_OPEN if expanded else ARROW_CLOSED)

    def set_selected(self, selected):
        self.number.blockSignals(True)
        self.number.setChecked(selected)
        self.number.blockSignals(False)
        _set_state(self, "selected", selected)

    def refresh(self):
        self.number.setText(str(self.row))
        for field in self.fields.values():
            field.refresh()


class OptSfcWidget(QWidget):
    """Editable list of optical surfaces. See docs/gui for the specification."""

    def __init__(self, surfaces=None, undo_stack=None, parent=None):
        super().__init__(parent)
        self.model = OptSfcModel(surfaces, undo_stack, self)
        self.selection = QItemSelectionModel(self.model, self)
        self.rows = []
        self.setStyleSheet(STATE_STYLE)

        self.type_combo = QComboBox()
        self.type_combo.addItems(list(SURFACE_CLASSES))
        self.add_button = QPushButton("Add")
        self.add_button.setToolTip("Add below the last selected surface, or at the end")
        self.add_button.clicked.connect(lambda: self.add_surface())
        self.remove_button = QPushButton("Remove selected")
        self.remove_button.clicked.connect(lambda: self.remove_selected())
        select_all = QPushButton("Select all")
        select_all.clicked.connect(lambda: self.select_all())
        clear = QPushButton("Clear selection")
        clear.clicked.connect(lambda: self.selection.clearSelection())

        self.immediate_check = QCheckBox("Immediate")
        self.immediate_check.setToolTip(
            "On: every edit is written at once.\nOff: edits wait for Apply or Revert.")
        self.immediate_check.setChecked(self.model.immediate)
        self.immediate_check.toggled.connect(self.model.set_immediate)
        self.apply_button = QPushButton("Apply")
        self.apply_button.clicked.connect(lambda: self.model.apply())
        self.revert_button = QPushButton("Revert")
        self.revert_button.clicked.connect(lambda: self.model.revert())

        bar = QHBoxLayout()
        for widget in (self.type_combo, self.add_button, self.remove_button,
                       select_all, clear):
            bar.addWidget(widget)
        bar.addStretch(1)
        for widget in (self.immediate_check, self.apply_button, self.revert_button):
            bar.addWidget(widget)

        container = QWidget()
        self._rows_layout = QVBoxLayout(container)
        self._rows_layout.setContentsMargins(0, 0, 0, 0)
        self._rows_layout.setSpacing(2)
        self._rows_layout.addStretch(1)
        self.header = HeaderRow()
        table = _TableArea(self.header, container)

        self.message = QLabel()
        self.message.setWordWrap(True)
        self.message.setTextFormat(Qt.TextFormat.PlainText)
        self.message.hide()

        root = QVBoxLayout(self)
        root.setContentsMargins(4, 4, 4, 4)
        root.addLayout(bar)
        root.addWidget(table, 1)
        root.addWidget(self.message)

        self.model.rowsInserted.connect(self._on_rows_inserted)
        self.model.rowsRemoved.connect(self._on_rows_removed)
        self.model.dataChanged.connect(self._on_data_changed)
        self.model.pendingChanged.connect(self._on_pending_changed)
        self.model.errorOccurred.connect(self._show_error)
        self.model.editAccepted.connect(self.message.hide)
        self.model.undo_stack.indexChanged.connect(self.message.hide)
        self.selection.selectionChanged.connect(self._on_selection_changed)

        for row in range(self.model.rowCount()):
            self._insert_row(row)
        self._on_pending_changed(False)
        self._on_selection_changed()

    # -- public ----------------------------------------------------------------
    def surfaces(self):
        return self.model.surfaces()

    def selected_rows(self):
        return [r for r in range(self.model.rowCount())
                if self.selection.isRowSelected(r, QModelIndex())]

    def selected_surfaces(self):
        return [self.model.surface(r) for r in self.selected_rows()]

    def add_surface(self, surface=None):
        """Add a surface (default: a new one of the type chosen in the tool bar)."""
        if surface is None:
            surface = SURFACE_CLASSES[self.type_combo.currentText()]()
        selected = self.selected_rows()
        row = self.model.add_surface(surface, selected[-1] + 1 if selected else None)
        self.selection.clearSelection()
        self._select(row, True)
        return surface

    def remove_selected(self):
        self.model.remove_surfaces(self.selected_rows())

    def select_all(self):
        if self.model.rowCount():
            self.selection.select(
                QItemSelection(self.model.index(0, 0),
                               self.model.index(self.model.rowCount() - 1, len(COLUMNS) - 1)),
                QItemSelectionModel.SelectionFlag.Select)

    # -- internals -------------------------------------------------------------
    def _select(self, row, selected):
        flag = QItemSelectionModel.SelectionFlag
        self.selection.select(self.model.index(row, 0),
                              (flag.Select if selected else flag.Deselect) | flag.Rows)

    def _insert_row(self, row):
        widget = SurfaceRow(self.model, row)
        widget.selectToggled.connect(lambda on, w=widget: self._select(w.row, on))
        widget.set_selected(self.selection.isRowSelected(row, QModelIndex()))
        self.rows.insert(row, widget)
        self._rows_layout.insertWidget(row, widget)
        return widget

    def _delete_row(self, row):
        widget = self.rows.pop(row)
        self._rows_layout.removeWidget(widget)
        widget.hide()
        widget.deleteLater()  # it may be the sender of the current signal
        return widget

    def _on_rows_inserted(self, _parent, first, last):
        for row in range(first, last + 1):
            self._insert_row(row)

    def _on_rows_removed(self, _parent, first, last):
        for row in range(last, first - 1, -1):
            self._delete_row(row)
        self._on_selection_changed()

    def _on_data_changed(self, top_left, bottom_right, _roles=None):
        for row in range(top_left.row(), bottom_right.row() + 1):
            if self.rows[row].surface_class is type(self.model.surface(row)):
                self.rows[row].refresh()
            else:  # surfType changed: other attributes, so other fields
                expanded = self._delete_row(row).expanded
                self._insert_row(row).set_expanded(expanded)

    def _on_selection_changed(self, *_):
        for widget in self.rows:
            widget.set_selected(self.selection.isRowSelected(widget.row, QModelIndex()))
        self.remove_button.setEnabled(bool(self.selected_rows()))

    def _on_pending_changed(self, pending):
        self.apply_button.setEnabled(pending)
        self.revert_button.setEnabled(pending)
        self.immediate_check.setEnabled(not pending)

    def _show_error(self, text):
        short = text if len(text) <= MAX_MESSAGE else text[:MAX_MESSAGE] + "…"
        self.message.setText(f"Rejected: {short}")
        self.message.setToolTip(text)
        self.message.show()
