"""Qt table model that adapts core optical surfaces (one row = one surface)."""
import inspect
import math

import pandas as pd
from PySide6.QtCore import QAbstractTableModel, QModelIndex, Qt, Signal
from PySide6.QtGui import QUndoCommand, QUndoStack

from core.cat_grin import DISP_MODELS
from core.catalog import OPT_GLASS
from core.opt_sfc import OpSurface, aspheric, grin, paraxial, standard

DISPLAY = Qt.ItemDataRole.DisplayRole
EDIT = Qt.ItemDataRole.EditRole
CHECK = Qt.ItemDataRole.CheckStateRole

# surfType text -> class. Register new core surface classes here.
SURFACE_CLASSES = {cls().surfType: cls for cls in (standard, paraxial, grin, aspheric)}

COMMON_NAMES = ["surfType", "thickness", "curvature", "material", "clearSemDia"]


def parameters(cls):
    """Names of the editable attributes of a surface class (its constructor arguments)."""
    return list(inspect.signature(cls).parameters)


OTHER_NAMES = list(dict.fromkeys(
    name for cls in SURFACE_CLASSES.values() for name in parameters(cls)
    if name not in COMMON_NAMES))
COLUMNS = COMMON_NAMES + OTHER_NAMES

CHOICES = {"surfType": list(SURFACE_CLASSES), "dispersionModel": list(DISP_MODELS)}
SUGGESTIONS = {"material": list(OPT_GLASS)}

_INPUT_ERRORS = (AssertionError, TypeError, ValueError)


# --------------------------------------------------------------------------
# Undo commands
# --------------------------------------------------------------------------
def _locate(surfaces, surface, row):
    """Row of `surface` (by identity), trying the expected row first; -1 if absent."""
    if 0 <= row < len(surfaces) and surfaces[row] is surface:
        return row
    return next((i for i, s in enumerate(surfaces) if s is surface), -1)


class SetAttributeCommand(QUndoCommand):
    def __init__(self, surface, name, value):
        super().__init__(f"set {name}")
        self._surface, self._name = surface, name
        self._old, self._new = getattr(surface, name), value

    def redo(self):
        setattr(self._surface, self._name, self._new)

    def undo(self):
        setattr(self._surface, self._name, self._old)


class SetVariableCommand(QUndoCommand):
    def __init__(self, surface, name, variable):
        super().__init__(f"{'mark' if variable else 'unmark'} {name} as variable")
        self._surface, self._name, self._variable = surface, name, variable

    def _write(self, variable):
        if variable:
            self._surface.mark_variable(self._name)
        else:
            self._surface.unmark_variable(self._name)

    def redo(self):
        self._write(self._variable)

    def undo(self):
        self._write(not self._variable)


class InsertSurfaceCommand(QUndoCommand):
    def __init__(self, surfaces, row, surface):
        super().__init__("add surface")
        self._surfaces, self._row, self._surface = surfaces, row, surface

    def redo(self):
        self._surfaces.insert(self._row, self._surface)

    def undo(self):
        row = _locate(self._surfaces, self._surface, self._row)
        if row >= 0:
            del self._surfaces[row]


class RemoveSurfaceCommand(InsertSurfaceCommand):
    def __init__(self, surfaces, row):
        super().__init__(surfaces, row, surfaces[row])
        self.setText("remove surface")

    def redo(self):
        super().undo()

    def undo(self):
        super().redo()


class ReplaceSurfaceCommand(QUndoCommand):
    """Swap a surface for one of another class (surfType change)."""

    def __init__(self, surfaces, row, surface):
        super().__init__("change surfType")
        self._surfaces, self._row = surfaces, row
        self._old, self._new = surfaces[row], surface

    def _swap(self, current, replacement):
        row = _locate(self._surfaces, current, self._row)
        if row >= 0:
            self._surfaces[row] = replacement

    def redo(self):
        self._swap(self._old, self._new)

    def undo(self):
        self._swap(self._new, self._old)


# --------------------------------------------------------------------------
# Model
# --------------------------------------------------------------------------
class OptSfcModel(QAbstractTableModel):
    """Accepts one surface or a list of surfaces. A list is edited in place."""

    errorOccurred = Signal(str)     # an input was rejected
    editAccepted = Signal()         # an input was written or stored as pending
    pendingChanged = Signal(bool)   # True while there are edits waiting for apply()

    PendingRole = Qt.ItemDataRole.UserRole + 1  # True if the cell has a pending edit

    def __init__(self, surfaces=None, undo_stack=None, parent=None):
        super().__init__(parent)
        if surfaces is None:
            surfaces = []
        elif isinstance(surfaces, OpSurface):
            surfaces = [surfaces]
        elif not isinstance(surfaces, list):
            surfaces = list(surfaces)
        for surface in surfaces:
            self._check_surface(surface)

        self._surfaces = surfaces        # source of truth, shared with the caller
        self._shown = list(surfaces)     # rows as the views currently know them
        self._cache = self._build_cache(self._shown)
        self._immediate = True
        # id(surface) -> {(name, role): value}; surfaces in _shown keep the ids alive
        self._pending = {}

        self.undo_stack = undo_stack if undo_stack is not None else QUndoStack(self)
        self.undo_stack.indexChanged.connect(self.refresh)

    # -- Qt overrides ----------------------------------------------------------
    def rowCount(self, parent=QModelIndex()):
        return 0 if parent.isValid() else len(self._shown)

    def columnCount(self, parent=QModelIndex()):
        return 0 if parent.isValid() else len(COLUMNS)

    def headerData(self, section, orientation, role=DISPLAY):
        if role != DISPLAY:
            return None
        return COLUMNS[section] if orientation == Qt.Orientation.Horizontal else section

    def data(self, index, role=DISPLAY):
        if not index.isValid():
            return None
        surface, name = self._shown[index.row()], COLUMNS[index.column()]
        pending = self._pending.get(id(surface), {})
        if role in (DISPLAY, EDIT):
            return pending.get((name, EDIT), self._cache.iat[index.row(), index.column()])
        if role == CHECK and name in surface.validOptimizationParam:
            on = pending.get((name, CHECK), name in surface.varProp)
            return Qt.CheckState.Checked if on else Qt.CheckState.Unchecked
        if role == self.PendingRole:
            return (name, EDIT) in pending or (name, CHECK) in pending
        return None

    def flags(self, index):
        if not index.isValid():
            return Qt.ItemFlag.NoItemFlags
        flags = Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable
        surface, name = self._shown[index.row()], COLUMNS[index.column()]
        if self._applies(surface, name):
            flags |= Qt.ItemFlag.ItemIsEditable
        if name in surface.validOptimizationParam:
            flags |= Qt.ItemFlag.ItemIsUserCheckable
        return flags

    def setData(self, index, value, role=EDIT):
        """Write a value (EditRole) or the optimization flag (CheckStateRole)."""
        if not index.isValid() or role not in (EDIT, CHECK):
            return False
        surface, name = self._shown[index.row()], COLUMNS[index.column()]
        try:
            if role == CHECK:
                value = (value if isinstance(value, bool)
                         else Qt.CheckState(value) == Qt.CheckState.Checked)
            else:
                value = self._parse(name, value)
            pending = dict(self._pending.get(id(surface), {}))
            if value == self._stored(surface, name, role):
                pending.pop((name, role), None)
            else:
                pending[(name, role)] = value
                self._validate(surface, name, role, pending)
        except _INPUT_ERRORS as exc:
            self.errorOccurred.emit(str(exc))
            return False

        if self._immediate:
            self._push(self._commands(surface, pending), "edit surface")
        else:
            self._set_pending(surface, pending)
            self.refresh()
        self.editAccepted.emit()
        return True

    # -- editing modes ---------------------------------------------------------
    @property
    def immediate(self):
        return self._immediate

    def set_immediate(self, immediate):
        """Change the edit mode. Refused (returns False) while edits are pending."""
        if self._pending and immediate != self._immediate:
            self.errorOccurred.emit("Apply or revert the pending edits first.")
            return False
        self._immediate = bool(immediate)
        return True

    def has_pending(self):
        return bool(self._pending)

    def apply(self):
        """Write all pending edits as one undo step. All or nothing."""
        commands = []
        try:
            for surface in self._unique_shown():
                pending = self._pending.get(id(surface), {})
                for name, role in pending:
                    self._validate(surface, name, role, pending)
                commands += self._commands(surface, pending)
        except _INPUT_ERRORS as exc:
            self.errorOccurred.emit(str(exc))
            return False
        self.revert()
        self._push(commands, "apply edits")
        return True

    def revert(self):
        """Discard all pending edits."""
        if self._pending:
            self._pending.clear()
            self.pendingChanged.emit(False)
            self.refresh()

    # -- collection ------------------------------------------------------------
    def surfaces(self):
        return list(self._surfaces)

    def surface(self, row):
        return self._shown[row]

    def add_surface(self, surface, row=None):
        """Insert a surface (default: at the end) and return its row."""
        self._check_surface(surface)
        count = len(self._surfaces)
        row = count if row is None else max(0, min(row, count))
        self._push([InsertSurfaceCommand(self._surfaces, row, surface)])
        return row

    def remove_surfaces(self, rows):
        """Remove rows as one undo step. Their pending edits are discarded."""
        self._push([RemoveSurfaceCommand(self._surfaces, row)
                    for row in sorted(set(rows), reverse=True)], "remove surfaces")

    def refresh(self, *_):
        """Reload from the surfaces. Call it after changing them outside the GUI."""
        old, new = self._shown, list(self._surfaces)
        # The changed block is what remains after the common start and end.
        first = 0
        while first < min(len(old), len(new)) and old[first] is new[first]:
            first += 1
        tail = 0
        while (tail < min(len(old), len(new)) - first
               and old[-1 - tail] is new[-1 - tail]):
            tail += 1
        n_old, n_new = len(old) - first - tail, len(new) - first - tail

        if n_old == n_new:  # same rows, or surfaces replaced in place
            self._load(new)
        else:
            if n_old:
                self.beginRemoveRows(QModelIndex(), first, first + n_old - 1)
                self._load(old[:first] + old[first + n_old:])
                self.endRemoveRows()
            if n_new:
                self.beginInsertRows(QModelIndex(), first, first + n_new - 1)
                self._load(new)
                self.endInsertRows()
            self._load(new)

        self._drop_stale_pending()
        if new:
            self.dataChanged.emit(self.index(0, 0),
                                  self.index(len(new) - 1, len(COLUMNS) - 1))

    # -- internals -------------------------------------------------------------
    @staticmethod
    def _check_surface(surface):
        if not isinstance(surface, OpSurface):
            raise TypeError(f"{surface!r} is not a core.opt_sfc surface "
                            "(import the classes from 'core.opt_sfc', "
                            "not from 'JenTrace.core.opt_sfc')")

    @staticmethod
    def _applies(surface, name):
        return name == "surfType" or name in parameters(type(surface))

    @staticmethod
    def _build_cache(surfaces):
        return pd.DataFrame([[getattr(s, name, None) for name in COLUMNS] for s in surfaces],
                            columns=COLUMNS, dtype=object)

    def _load(self, surfaces):
        self._shown = list(surfaces)
        self._cache = self._build_cache(self._shown)

    def _unique_shown(self):
        return list({id(s): s for s in self._shown}.values())

    @staticmethod
    def _stored(surface, name, role):
        return name in surface.varProp if role == CHECK else getattr(surface, name, None)

    @staticmethod
    def _parse(name, value):
        """Turn text into the type the core expects. Range checks are left to the core."""
        if name in CHOICES:
            if value not in CHOICES[name]:
                raise ValueError(f"{name}: '{value}' is not one of {CHOICES[name]}")
            return value
        if isinstance(value, str):
            text = value.strip()
            for number in (int, float):
                try:
                    value = number(text)
                    break
                except ValueError:
                    continue
            else:
                if name in SUGGESTIONS and text:
                    return text
                raise ValueError(f"{name}: '{text}' is not a number")
        if isinstance(value, float) and not math.isfinite(value):
            raise ValueError(f"{name} must be a finite number")
        return value

    def _validate(self, surface, name, role, pending):
        """Let the core check one edit on a scratch surface; raises if it is rejected."""
        if not self._applies(surface, name):
            raise ValueError(f"{name} does not apply to {surface.surfType} surfaces")
        if name == "surfType":
            return
        value = pending.get((name, EDIT), getattr(surface, name))
        variable = pending.get((name, CHECK), name in surface.varProp)
        scratch = type(surface)(**{name: value})
        if variable:
            scratch.mark_variable(name)
        elif role == CHECK:
            scratch.unmark_variable(name)

    def _commands(self, surface, pending):
        """Commands for the edits of one surface, in an order valid for redo and undo."""
        values, marks, unmarks = [], [], []
        for (name, role), value in pending.items():
            if name == "surfType":
                continue
            if role == EDIT:
                values.append(SetAttributeCommand(surface, name, value))
            else:
                (marks if value else unmarks).append(SetVariableCommand(surface, name, value))
        commands = unmarks + values + marks
        if ("surfType", EDIT) in pending:
            row = _locate(self._surfaces, surface, -1)
            new = self._converted(surface, SURFACE_CLASSES[pending["surfType", EDIT]], pending)
            commands.append(ReplaceSurfaceCommand(self._surfaces, row, new))
        return commands

    @staticmethod
    def _converted(surface, cls, pending):
        """New surface of class `cls` that keeps the attributes both classes share."""
        values = {name: pending.get((name, EDIT), getattr(surface, name))
                  for name in parameters(cls) if name in parameters(type(surface))}
        new = cls(**values)
        for name in new.validOptimizationParam:
            if name in values and pending.get((name, CHECK), name in surface.varProp):
                new.mark_variable(name)
        return new

    def _push(self, commands, text=""):
        if len(commands) == 1:
            self.undo_stack.push(commands[0])
        elif commands:
            self.undo_stack.beginMacro(text)
            for command in commands:
                self.undo_stack.push(command)
            self.undo_stack.endMacro()

    def _set_pending(self, surface, pending):
        had = bool(self._pending)
        if pending:
            self._pending[id(surface)] = pending
        else:
            self._pending.pop(id(surface), None)
        if had != bool(self._pending):
            self.pendingChanged.emit(bool(self._pending))

    def _drop_stale_pending(self):
        """Forget edits of removed surfaces and edits that no longer change anything."""
        if not self._pending:
            return
        kept = {}
        for surface in self._unique_shown():
            edits = {(name, role): value
                     for (name, role), value in self._pending.get(id(surface), {}).items()
                     if value != self._stored(surface, name, role)}
            if edits:
                kept[id(surface)] = edits
        self._pending = kept
        if not kept:
            self.pendingChanged.emit(False)
