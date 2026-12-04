"""Run inside a fresh ChimeraX GUI after installing the wheel."""
assert session.ui.is_gui
menu = session.ui.main_window.tools_menu

def action(category):
    sub, = [a.menu() for a in menu.actions() if a.text().replace('&', '') == category and a.menu() is not None]
    entry, = [a for a in sub.actions() if a.text().replace('&', '') == 'MutTile']
    assert entry.isEnabled() and entry.isVisible()
    return entry

def panels():
    return [t for t in session.tools.list() if t.tool_name == 'MutTile']

assert not panels()
action('General').trigger()
session.ui.processEvents()
tool, = panels()
assert (tool.radius.value(), tool.flank.value(), tool.map_range.value()) == (4, 3, 2.5)
assert tool.tool_window.shown and tool.tool_window.ui_area.isVisible()
tool.display(False)
action('Volume Data').trigger()
session.ui.processEvents()
assert panels() == [tool] and tool.tool_window.shown and tool.tool_window.ui_area.isVisible()
print('MUTTILE_MENU_PASS', flush=True)
