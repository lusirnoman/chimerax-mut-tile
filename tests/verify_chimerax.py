"""Run in an empty ChimeraX session with MutTile installed (see README)."""
import os
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from fixture import fixtures
import numpy as np
from chimerax.atomic import AtomicStructure, check_for_changes
from chimerax.core.commands import run
from chimerax.core.models import Model
from chimerax.core.errors import UserError
from chimerax.geometry import rotation, translation
from chimerax.map import Volume
from chimerax.mut_tile.cmd import originals


def verify():
    pairs = fixtures(session, length=24)
    (r, a), (m, b) = pairs
    # Check that a source mesh with its own alpha stays untouched.
    b.surfaces[0].show_mesh = True
    b.surfaces[0].rgba = (*b.surfaces[0].rgba[:3], 0.8)
    original_styles = [(v.surfaces[0].show_mesh, v.surfaces[0].rgba, v.surfaces[0].level) for _,v in pairs]
    # Simulate a map nested under an independently positioned parent.
    parent = Model('map holder',session)
    session.models.add([parent])
    bp = b.scene_position
    session.models.add([b],parent=parent)
    parent.position = translation((9,-2,1))
    b.scene_position = bp
    other = r.copy(name='unselected')
    session.models.add([other])
    other.display = False
    source_pos = [obj.scene_position.matrix.copy() for obj in (r,a,m,b)]
    source_atom_count = [r.num_atoms, m.num_atoms]
    displays = [r.atoms.displays.copy(),m.atoms.displays.copy()]
    cam = session.main_view.camera
    cam.position = cam.position * rotation((1,2,3),23)
    orig_cam_matrix = cam.position.matrix.copy()
    cmd = f"muttile models #{r.id_string},{m.id_string} ref {r.atomspec} maps {m.atomspec}={b.atomspec},{r.atomspec}={a.atomspec} site /A:120,/A:121"
    if session.ui.is_gui:
        mm = session.ui.mouse_modes
        previous_left = mm.mode('left')
        mm.bind_mouse_mode(mouse_button='left', mode=mm.named_mode('rotate independent'))
    run(session, cmd)
    if session.ui.is_gui:
        assert mm.mode('left').name == 'rotate'
    s = session._muttile
    assert not r.visible and not m.visible and not a.visible and not b.visible
    assert not other.display
    assert originals(session, AtomicStructure)==[r,m,other]
    assert s.camera.name=='orthographic'
    np.testing.assert_allclose(s.camera.position.matrix[:,:3],orig_cam_matrix[:,:3])
    def check_panels(numbers):
        assert len(s.panels)==2
        for i,((g,_,_,title), (model,vol)) in enumerate(zip(s.panels,pairs)):
            c = next(x for x in g.child_models() if isinstance(x,AtomicStructure))
            v = next(x for x in g.child_models() if isinstance(x,Volume))
            assert v.data is not vol.data and any(j<k for j,k in zip(v.data.size,vol.data.size))
            surface, source_surface = v.surfaces[0], vol.surfaces[0]
            assert not surface.show_mesh and surface.display_style == surface.Solid
            np.testing.assert_allclose(surface.rgba, (*source_surface.rgba[:3], 0.40), atol=1e-6)
            assert (source_surface.show_mesh,source_surface.rgba,source_surface.level) == original_styles[i]
            assert surface.level == original_styles[i][2]
            assert surface.triangles is not None and len(surface.triangles), title
            src = model.find_residue('B' if i else 'A',numbers[i]).find_atom('CA')
            cp = c.find_residue('B' if i else 'A',numbers[i]).find_atom('CA')
            orig = vol.scene_position.inverse()*src.scene_coord
            out = v.scene_position.inverse()*cp.scene_coord
            np.testing.assert_allclose(out,orig,atol=2e-5)
            np.testing.assert_allclose(v.interpolated_values([out]),vol.interpolated_values([orig]),atol=1e-5)
            assert 0 < c.num_atoms < model.num_atoms
    check_panels([120,220])
    prev=[p[0].position.matrix.copy() for p in s.panels]
    for i in range(2):
        run(session,'muttile next')
        check_panels([121,221])
        run(session,'muttile prev')
    for p, mat in zip(s.panels,prev):
        np.testing.assert_allclose(p[0].position.matrix,mat,atol=1e-5)
    # A rotation about the common pivot changes orientation in both tiles equally.
    def screen_centers():
        return [s.camera.position.inverse()*(g.position*center) for g,center,_,_ in s.panels]
    before = screen_centers()
    session.main_view.rotate((1,0,0),32)
    s.update()
    np.testing.assert_allclose(screen_centers(),before,atol=1e-5)
    s.camera.field_width *= .95
    field_width = s.camera.field_width
    session.main_view.translate((.4,0,0))
    camera_pose = s.camera.position.matrix.copy()
    run(session,'muttile next')
    np.testing.assert_allclose(s.camera.position.matrix,camera_pose)
    assert s.camera.field_width == field_width
    run(session,'muttile prev')
    # Test a missing reference, an unmatched mobile, both contact flags and overlay.
    keep=s.root
    try:
        run(session,cmd.replace('/A:120,/A:121','/B:999'))
        raise AssertionError("missing reference accepted")
    except UserError:
        assert s.root is keep and not keep.deleted
    run(session,cmd+' mode all tile false contacts true hbonds true')
    assert all(len([o for o in g.child_models() if isinstance(o,Volume)])==2 for g,*_ in s.panels)
    for g, *_ in s.panels:
        c = next(x for x in g.child_models() if isinstance(x, AtomicStructure))
        for name in ('MutTile H-bonds', 'MutTile contacts'):
            group = c.pseudobond_group(name, create_type=None)
            assert group is not None and group.num_pseudobonds > 0 and group.visible
        assert c.num_bonds and c.bonds.displays.all()
    # Retain two discontinuous one-residue fragments. ChimeraX generates a
    # missing-structure bridge in each crop, but neither may be rendered.
    run(session, cmd.replace('/A:120,/A:121', '/A:117,/A:125') + ' radius 1 flank 0 mode all tile false')
    check_for_changes(session)
    if session.ui.is_gui:
        run(session, 'wait 2')
    for i,(g,*_) in enumerate(s.panels):
        c = next(x for x in g.child_models() if isinstance(x, AtomicStructure))
        assert c.visible and c.bonds.displays.all() and c.num_bonds > 0
        gaps = c.pseudobond_group(c.PBG_MISSING_STRUCTURE, create_type=None)
        assert gaps is not None and gaps.num_pseudobonds == 1
        ends = {a.residue.number for a in gaps.pseudobonds[0].atoms}
        assert ends == {117+i*100, 125+i*100}
        assert not gaps.display and not gaps.visible
    run(session,cmd+' align false')
    assert 'missing' in s.panels[1][-1]
    run(session,cmd)
    run(session,'muttile reset')
    if session.ui.is_gui:
        def frames(): run(session,'wait 3')
        from chimerax.mut_tile.tool import MutTileTool
        tool = run(session,'ui tool show MutTile')
        if tool is None: tool = session.tools.find_by_class(MutTileTool)[0]
        from Qt.QtCore import Qt
        for model, it, box in tool.rows:
            if model in (r,m):
                it.setCheckState(Qt.CheckState.Checked)
                v = a if model is r else b
                box.setCurrentIndex(next(i for i in range(box.count()) if box.itemData(i) is v))
        tool.entry.setText('/A:120')
        tool.add_sites()
        # Extending the list without changing the selection must update command navigation.
        tool.entry.setText('/A:120,/A:121')
        tool.add_sites()
        assert '/A:120' in tool.status.text()
        run(session, 'muttile next')
        assert str(s.options['sites'][s.index]) == '/A:121'
        run(session, 'muttile prev')
        assert str(s.options['sites'][s.index]) == '/A:120'
        tool.navigate(-1)
        assert '/A:121' in tool.status.text()
        tool.navigate(1)
        assert '/A:120' in tool.status.text()
        tool.radius.setValue(4.5)
        tool.flank.setValue(2)
        tool.map_range.setValue(3.0)
        tool.apply()
        assert (s.options['radius'], s.options['flank'], s.options['map_range']) == (4.5, 2, 3)
        assert '/A:120' in tool.status.text()
        assert len(s.labels)==2
        tool.all.setChecked(True)
        assert (s.rows,s.cols,len(s.panels),len(s.labels)) == (2,2,4,4)
        assert any(word in tool.status.text() for word in ('4 tiles', '4 格'))
        tool.all.setChecked(False)
        assert len(s.panels) == 2
        tool.display(False)
        frames()
        if os.environ.get('MUTTILE_SCREENSHOT'):
            run(session,f'save "{os.environ["MUTTILE_SCREENSHOT"]}" supersample 2')
    run(session,'muttile clear')
    if session.ui.is_gui:
        assert mm.mode('left').name=='rotate independent'
        mm.bind_mouse_mode(mouse_button='left', mode=previous_left)
    assert session._muttile is None and session.main_view.camera is cam
    np.testing.assert_allclose(cam.position.matrix,orig_cam_matrix)
    for obj, pos in zip((r,a,m,b),source_pos):
        np.testing.assert_allclose(obj.scene_position.matrix,pos)
        assert obj.visible
    assert [(v.surfaces[0].show_mesh, v.surfaces[0].rgba, v.surfaces[0].level) for _,v in pairs] == original_styles
    assert not other.display and [r.num_atoms,m.num_atoms]==source_atom_count
    for model, mask in zip([r,m],displays):
        np.testing.assert_array_equal(model.atoms.displays,mask)
    run(session,cmd)
    session.models.close([session._muttile.root])
    assert session._muttile is None and r.visible
    # Move a source map away from its model, then use the restore-before-save path.
    map_pos = b.scene_position
    b.scene_position = translation((500,0,0)) * map_pos
    run(session,cmd)
    assert 'no contour' in session._muttile.panels[1][-1]
    assert not any(isinstance(x,Volume) for x in session._muttile.panels[1][0].child_models())
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        saved = Path(td) / 'test.cxs'
        run(session, f'save "{saved}"')
        assert saved.is_file() and saved.stat().st_size > 0
    assert session._muttile is None and r.visible and b.visible
    b.scene_position = map_pos
    # A real gap already visible on the synthetic source must remain visible
    # there after the comparison. Only the preview copy suppresses it.
    r.find_residue('A', 121).atoms.delete()
    check_for_changes(session)
    source_gap = r.pseudobond_group(r.PBG_MISSING_STRUCTURE, create_type=None)
    assert source_gap.visible and source_gap.num_pseudobonds == 1
    run(session, cmd.replace('/A:120,/A:121', '/A:120'))
    check_for_changes(session)
    preview = next(x for x in session._muttile.panels[0][0].child_models() if isinstance(x, AtomicStructure))
    gaps = preview.pseudobond_group(preview.PBG_MISSING_STRUCTURE, create_type=None)
    assert gaps.num_pseudobonds and not gaps.visible and source_gap.display
    run(session, 'muttile clear')
    assert source_gap.visible and source_gap.num_pseudobonds == 1
    print("MUTTILE_INTEGRATION_PASS",flush=True)


verify()
