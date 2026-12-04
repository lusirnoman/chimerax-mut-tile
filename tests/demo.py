"""Run inside ChimeraX. Creates two synthetic source pairs and opens a comparison."""
from pathlib import Path
import sys
import os
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from fixture import fixtures
from chimerax.core.commands import run
from chimerax.geometry import Place

(r, a), (m, b) = fixtures(session, renumber=False)
target = r.find_residue('A',120)
cam = session.main_view.camera
z = np.array(target.find_atom("CB").scene_coord - target.find_atom("CA").scene_coord)
z /= np.linalg.norm(z)
x = np.array(r.find_residue("A",124).find_atom("CA").scene_coord - r.find_residue("A",118).find_atom("CA").scene_coord)
x -= x.dot(z)*z
x /= np.linalg.norm(x)
y = np.cross(z,x)
cam.position = Place(axes=[x,y,z], origin=cam.position.origin())
run(session, f"muttile models #{r.id_string},{m.id_string} ref {r.atomspec} maps {r.atomspec}={a.atomspec},{m.atomspec}={b.atomspec} site /A:120,/A:121 radius 3.5")
run(session,'zoom 1.48')
if session.ui.is_gui:
    # Allow any startup docking events to settle before taking a snapshot.
    session.ui.processEvents()
    run(session,'wait 5')
    if os.environ.get('MUTTILE_SCREENSHOT'):
        run(session, f'save "{os.environ["MUTTILE_SCREENSHOT"]}" width 1200 height 560 supersample 2')
