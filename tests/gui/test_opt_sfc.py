import pytest
from PySide6.QtCore import QEvent, Qt
from PySide6.QtGui import QUndoStack
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication

from JenTrace.gui.models.opt_sfc_model import CHECK, COLUMNS, OptSfcModel
from JenTrace.gui.widgets.opt_sfc_widget import OptSfcWidget
from core.opt_sfc import aspheric, grin, paraxial, standard


@pytest.fixture(scope="session", autouse=True)
def app():
    yield QApplication.instance() or QApplication([])


@pytest.fixture
def surfaces():
    return [standard(), paraxial(), grin(), aspheric()]


def put(model, row, name, value, role=Qt.ItemDataRole.EditRole):
    return model.setData(model.index(row, COLUMNS.index(name)), value, role)


def get(model, row, name, role=Qt.ItemDataRole.EditRole):
    return model.index(row, COLUMNS.index(name)).data(role)


def type_text(field, text):
    field.editor.selectAll()
    QTest.keyClicks(field.editor, text)
    QTest.keyClick(field.editor, Qt.Key.Key_Return)


# -- model ---------------------------------------------------------------------
def test_single_object_is_one_row():
    surface = standard()
    model = OptSfcModel(surface)
    assert model.rowCount() == 1
    assert put(model, 0, "thickness", "3.5")
    assert surface.thickness == 3.5


def test_rejects_foreign_objects():
    with pytest.raises(TypeError):
        OptSfcModel([object()])


def test_immediate_edit_undo_redo(surfaces):
    model = OptSfcModel(surfaces)
    put(model, 3, "A4", "1e-5")
    assert surfaces[3].A4 == 1e-5
    model.undo_stack.undo()
    assert surfaces[3].A4 == 0 == get(model, 3, "A4")
    model.undo_stack.redo()
    assert surfaces[3].A4 == 1e-5 == get(model, 3, "A4")


def test_unchanged_value_adds_no_undo_step(surfaces):
    model = OptSfcModel(surfaces)
    assert put(model, 0, "thickness", "10")
    assert model.undo_stack.count() == 0


@pytest.mark.parametrize("row, name, value", [
    (0, "thickness", "abc"), (0, "thickness", ""), (0, "thickness", "nan"),
    (0, "clearSemDia", "0"), (0, "clearSemDia", "-1"),
    (0, "material", "NoSuchGlass"), (1, "focalLength", "0"),
    (0, "surfType", "Unknown"), (2, "dispersionModel", "Unknown"),
    (1, "curvature", "1"), (2, "material", "1.5"), (0, "A4", "1"),
])
@pytest.mark.parametrize("immediate", [True, False])
def test_invalid_input_is_rejected(surfaces, row, name, value, immediate):
    model = OptSfcModel(surfaces)
    model.set_immediate(immediate)
    errors = []
    model.errorOccurred.connect(errors.append)
    before = repr(surfaces)
    assert not put(model, row, name, value)
    assert len(errors) == 1
    assert repr(surfaces) == before
    assert model.undo_stack.count() == 0 and not model.has_pending()


def test_apply_is_one_undo_step(surfaces):
    model = OptSfcModel(surfaces)
    model.set_immediate(False)
    put(model, 0, "thickness", "1")
    put(model, 1, "focalLength", "2")
    put(model, 1, "focalLength", True, CHECK)
    assert surfaces[0].thickness == 10 and get(model, 0, "thickness") == 1
    assert not model.set_immediate(True)

    assert model.apply()
    assert (surfaces[0].thickness, surfaces[1].focalLength) == (1, 2)
    assert surfaces[1].varProp == {"focalLength"}
    assert model.undo_stack.count() == 1 and not model.has_pending()
    model.undo_stack.undo()
    assert (surfaces[0].thickness, surfaces[1].focalLength) == (10, 10)
    assert surfaces[1].varProp == set()


def test_revert_and_reentering_stored_value_clear_pending(surfaces):
    model = OptSfcModel(surfaces)
    model.set_immediate(False)
    put(model, 0, "thickness", "1")
    model.revert()
    assert not model.has_pending() and get(model, 0, "thickness") == 10
    put(model, 0, "thickness", "1")
    put(model, 0, "thickness", "10")
    assert not model.has_pending()


def test_variable_flag(surfaces):
    model = OptSfcModel(surfaces)
    assert put(model, 0, "curvature", Qt.CheckState.Checked, CHECK)
    assert surfaces[0].varProp == {"curvature"}
    model.undo_stack.undo()
    assert surfaces[0].varProp == set()
    assert not put(model, 0, "clearSemDia", True, CHECK)
    assert get(model, 0, "clearSemDia", CHECK) is None


def test_glass_name_cannot_be_variable(surfaces):
    model = OptSfcModel(surfaces)
    put(model, 0, "material", True, CHECK)
    assert not put(model, 0, "material", "N-BK7")
    put(model, 0, "material", False, CHECK)
    assert put(model, 0, "material", "N-BK7")
    assert not put(model, 0, "material", True, CHECK)


def test_apply_order_is_valid_for_undo(surfaces):
    """Value edited before the flag is cleared: undo must still restore both."""
    surfaces[0].mark_variable("material")
    model = OptSfcModel(surfaces)
    model.set_immediate(False)
    put(model, 0, "material", "1.5")
    put(model, 0, "material", False, CHECK)
    put(model, 0, "material", "N-BK7")
    assert model.apply()
    assert surfaces[0].material == "N-BK7" and surfaces[0].varProp == set()
    model.undo_stack.undo()
    assert surfaces[0].material == 1 and surfaces[0].varProp == {"material"}


@pytest.mark.parametrize("immediate", [True, False])
def test_type_change_keeps_shared_values(surfaces, immediate):
    old = surfaces[0]
    old.thickness = 7
    old.mark_variable("thickness")
    old.mark_variable("curvature")
    model = OptSfcModel(surfaces)
    model.set_immediate(immediate)
    put(model, 0, "surfType", "Paraxial")
    if not immediate:
        put(model, 0, "clearSemDia", "4")
        assert surfaces[0] is old
        model.apply()
        assert surfaces[0].clearSemDia == 4
    assert type(surfaces[0]) is paraxial
    assert surfaces[0].thickness == 7 and surfaces[0].varProp == {"thickness"}
    assert model.undo_stack.count() == 1
    model.undo_stack.undo()
    assert surfaces[0] is old and old.clearSemDia == 10
    assert old.varProp == {"thickness", "curvature"}


def test_add_and_remove_with_undo(surfaces):
    original = list(surfaces)
    model = OptSfcModel(surfaces)
    new = standard()
    assert model.add_surface(new, 1) == 1
    assert surfaces[1] is new and model.rowCount() == 5
    model.remove_surfaces([0, 1, 3])
    assert surfaces == [original[1], original[3]]
    model.undo_stack.undo()
    model.undo_stack.undo()
    assert surfaces == original and model.rowCount() == 4


def test_removing_a_surface_drops_its_pending_edits(surfaces):
    model = OptSfcModel(surfaces)
    model.set_immediate(False)
    put(model, 0, "thickness", "1")
    model.remove_surfaces([0])
    assert not model.has_pending()


def test_external_changes_need_refresh(surfaces):
    model = OptSfcModel(surfaces)
    surfaces[0].thickness = 99
    surfaces.insert(2, standard(42))
    model.refresh()
    assert get(model, 0, "thickness") == 99
    assert get(model, 2, "thickness") == 42 and model.rowCount() == 5


# -- widget --------------------------------------------------------------------
def test_widget_edit_and_rejected_input():
    surface = standard()
    widget = OptSfcWidget(surface)
    field = widget.rows[0].fields["clearSemDia"]
    type_text(field, "4")
    assert surface.clearSemDia == 4 and widget.message.isHidden()
    type_text(field, "-4")
    assert surface.clearSemDia == 4 and field.editor.text() == "4"
    assert not widget.message.isHidden()


def test_none_attributes_are_disabled_and_darker(surfaces):
    widget = OptSfcWidget(surfaces)
    widget.resize(1200, 400)
    widget.show()
    QApplication.processEvents()

    def lightness(field):
        editor = field.editor
        return editor.grab().toImage().pixelColor(editor.width() // 2, 4).lightness()

    for row, surface in enumerate(surfaces):
        for name, field in widget.rows[row].fields.items():
            assert field.editor.isEnabled() == (getattr(surface, name) is not None)
    paraxial_row, grin_row = widget.rows[1].fields, widget.rows[2].fields
    assert lightness(paraxial_row["curvature"]) < lightness(grin_row["curvature"]) - 30
    type_text(paraxial_row["curvature"], "5")
    assert surfaces[1].curvature is None
    widget.close()


def test_widget_check_box_sets_tint(surfaces):
    widget = OptSfcWidget(surfaces)
    field = widget.rows[0].fields["thickness"]
    field.check.click()
    assert surfaces[0].varProp == {"thickness"}
    assert field.editor.property("variable") is True
    assert widget.rows[0].fields["clearSemDia"].check.isHidden()
    widget.model.undo_stack.undo()
    assert field.editor.property("variable") is False and not field.check.isChecked()


def test_widget_apply_mode(surfaces):
    widget = OptSfcWidget(surfaces)
    widget.immediate_check.setChecked(False)
    field = widget.rows[0].fields["thickness"]
    type_text(field, "3")
    assert surfaces[0].thickness == 10 and field.editor.property("pending") is True
    assert not widget.immediate_check.isEnabled()
    widget.apply_button.click()
    assert surfaces[0].thickness == 3 and field.editor.property("pending") is False
    assert not widget.apply_button.isEnabled() and widget.immediate_check.isEnabled()


def test_widget_type_change_rebuilds_row_and_stays_expanded(surfaces):
    widget = OptSfcWidget(surfaces)
    assert not widget.rows[0].arrow.isEnabled()
    row = widget.rows[3]
    assert not row.expanded
    row.arrow.click()
    assert row.expanded
    combo = row.fields["surfType"].editor
    combo.setCurrentText("Grin")
    combo.activated.emit(combo.currentIndex())
    QApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)
    assert type(surfaces[3]) is grin
    assert "n2" in widget.rows[3].fields and widget.rows[3].expanded
    widget.model.undo_stack.undo()
    assert "A14" in widget.rows[3].fields


def test_widget_add_remove_selection(surfaces):
    widget = OptSfcWidget(surfaces)
    assert not widget.remove_button.isEnabled()
    widget.rows[1].number.click()
    widget.add_button.click()
    assert widget.selected_rows() == [2]
    assert [r.number.text() for r in widget.rows] == list("01234")
    widget.remove_button.click()
    assert len(widget.rows) == 4 and widget.selected_rows() == []
    widget.select_all()
    widget.remove_button.click()
    assert surfaces == [] and widget.rows == []
    widget.model.undo_stack.undo()
    assert len(widget.rows) == 4


def test_widgets_with_shared_stack_and_objects_stay_in_sync(surfaces):
    stack = QUndoStack()
    one, two = OptSfcWidget(surfaces, stack), OptSfcWidget(surfaces, stack)
    type_text(one.rows[0].fields["thickness"], "6")
    assert two.rows[0].fields["thickness"].editor.text() == "6"
    one.add_surface()
    assert len(two.rows) == 5


# -- windows -------------------------------------------------------------------
def test_main_window_ctrl_z_after_editing_a_field():
    from opt_sfc_main_window_test import OptSfcMainWindow
    window = OptSfcMainWindow()
    window.show()
    window.activateWindow()
    QApplication.processEvents()
    widget = window.panels[1].surface_widget
    field = widget.rows[0].fields["thickness"]
    field.editor.setFocus()
    type_text(field, "8")
    assert widget.surfaces()[0].thickness == 8
    QTest.keyClick(field.editor, Qt.Key.Key_Z, Qt.KeyboardModifier.ControlModifier)
    assert widget.surfaces()[0].thickness == 10 and field.editor.text() == "10"
    window.remove_panel()
    window.add_panel()
    window.close()


def test_demo_window_builds():
    import demo_opt_sfc
    demo_opt_sfc.build().close()
