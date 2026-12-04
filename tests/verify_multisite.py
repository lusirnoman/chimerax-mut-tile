"""Exercise 4 × N on four synthetic structures with distant sites, no downloads."""
import os
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from fixture import fixtures
from chimerax.atomic import AtomicStructure
from chimerax.core.commands import run
from chimerax.map import Volume
from chimerax.geometry import Place

demo = bool(os.getenv('MUTTILE_GRID_SCREENSHOT'))
pairs = fixtures(session, length=58, count=4, renumber=not demo)
r = pairs[0][0]
sites = [120, 168]
def ca(m, n):
    chain = m.chains[0]
    return m.find_residue(chain.chain_id, n + chain.existing_residues[0].number-116).find_atom('CA')
assert np.linalg.norm(np.subtract(ca(r, 120).scene_coord, ca(r, 168).scene_coord)) > 60
cmd = ('muttile models #' + ','.join(m.id_string for m,v in pairs) +
       ' maps ' + ','.join(f'{m.atomspec}={v.atomspec}' for m,v in pairs) + ' mode all radius 3.5 site ')

if demo:
    target = ca(r, 120)
    z = np.subtract(target.residue.find_atom('CB').scene_coord, target.scene_coord)
    z /= np.linalg.norm(z)
    x = np.subtract(ca(r,124).scene_coord, ca(r,118).scene_coord)
    x -= x.dot(z)*z
    x /= np.linalg.norm(x)
    cam = session.main_view.camera
    cam.position = Place(axes=[x, np.cross(z,x), z], origin=cam.position.origin())

run(session,cmd+'/A:120,/A:168')
s = session._muttile
assert (s.rows,s.cols,len(s.panels)) == (4,2,8)
if session.ui.is_gui:
    assert len(s.labels)==8
for i,(g,center,extent,title) in enumerate(s.panels):
    row,col = divmod(i,2)
    source,volume = pairs[row]
    n = sites[col]
    a = ca(source, n)
    c, = [m for m in g.child_models() if isinstance(m,AtomicStructure)]
    v, = [m for m in g.child_models() if isinstance(m,Volume)]
    pa = c.find_residue(a.residue.chain_id,a.residue.number).find_atom('CA')
    assert c.find_residue(a.residue.chain_id, ca(source,sites[1-col]).residue.number) is None
    assert source.atomspec in title and 'map '+volume.atomspec in title
    assert v.data.full_data is volume.data and v.surfaces[0].triangle_mask.any()
    assert v.surfaces[0].level == volume.surfaces[0].level and not v.surfaces[0].show_mesh
    np.testing.assert_allclose(v.surfaces[0].rgba[3],.4)
    np.testing.assert_allclose(c.position*pa.coord, center, atol=2e-5)
    np.testing.assert_allclose(v.scene_position.inverse()*pa.scene_coord,
                               volume.scene_position.inverse()*a.scene_coord,atol=2e-5)
    assert 0 < extent < 20  # Local fit is independent of distance to the second site.

def centers_in_window():
    w,h = s.view.window_size
    centers=[]
    for g,center,*_ in s.panels:
        x,y,_ = s.camera.position.inverse()*(g.position*center)
        centers.append((.5+x/s.camera.field_width, .5-y/s.camera.field_width*w/h))
    return centers
def draw():
    if session.ui.is_gui:
        run(session,'wait 2')
    else:
        s.update()
draw()
expected = [((j+.5)/2,(i+.53)/4) for i in range(4) for j in range(2)]
np.testing.assert_allclose(centers_in_window(),expected,atol=2e-6)
width = s.camera.field_width
run(session, 'zoom 1.5')
draw()
np.testing.assert_allclose(s.camera.field_width,width/1.5,rtol=1e-6)
np.testing.assert_allclose(centers_in_window(),expected,atol=2e-6)
if demo:
    session.ui.processEvents()
    draw()
    run(session,f'save "{os.environ["MUTTILE_GRID_SCREENSHOT"]}" supersample 2')
run(session,'turn y 59')
draw()
np.testing.assert_allclose(centers_in_window(),expected,atol=2e-6)
run(session,'turn x 31')
run(session,'zoom 1.2')
draw()
np.testing.assert_allclose(centers_in_window(),expected,atol=2e-6)
# Missing reference gets a whole placeholder column. Existing columns must not shift.
run(session,cmd+'/A:168,/A:9999,/A:120')
assert (s.rows,s.cols,len(s.panels)) == (4,3,12)
for i,(g,center,extent,title) in enumerate(s.panels):
    row,col=divmod(i,3)
    if col==1:
        assert '/A:9999' in title and 'missing' in title and not g.child_models()
    else:
        c, = [m for m in g.child_models() if isinstance(m,AtomicStructure)]
        k=ca(pairs[row][0],168 if col==0 else 120).residue
        assert c.find_residue(k.chain_id,k.number)
# An unresolved mobile site keeps its own slot, even with several empty rows.
if not demo:
    run(session,cmd+'/A:120,/A:168 align false')
    assert all('missing' in p[-1] for p in s.panels[2:])
    assert not any('missing' in p[-1] for p in s.panels[:2])
run(session,cmd+'/A:120')
assert (s.rows,s.cols,len(s.panels)) == (2,2,4)
run(session,'muttile clear')
assert all(m.visible and v.visible for m,v in pairs)
print("MUTTILE_4XN_PASS", flush=True)
