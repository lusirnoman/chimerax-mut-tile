"""Compare the displayed residues and exported voxel mask against native volume zone."""
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np
from chimerax.atomic import AtomicStructure, Residue, Residues, concise_residue_spec
from chimerax.core.commands import run
from chimerax.core.errors import UserError
from chimerax.map import Volume

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fixture import fixtures


def residue_id(r):
    return r.chain_id, r.number, r.insertion_code.strip()


def reference_selection(m, target, radius, flank):
    # Independent of MutTile: direct atomic distances, then walk actual peptide bonds.
    seeds = {r for r in m.residues if r.polymer_type == Residue.PT_AMINO and
             np.min(np.linalg.norm(r.atoms.coords[:, None] - target.atoms.coords, axis=-1)) <= radius}
    keep = seeds | {target}
    for r in seeds:
        for atom, partner in [('N', 'C'), ('C', 'N')]:
            cur = r
            for _ in range(flank):
                nxt = [a.residue for a in cur.find_atom(atom).neighbors
                       if a.name == partner and a.residue != cur and a.residue.chain_id == r.chain_id]
                if not nxt:
                    break
                cur, = nxt
                keep.add(cur)
    return keep


with TemporaryDirectory() as td:
    (base, source), = fixtures(session, directory=td, length=32, count=1)
    # Two spatially adjacent chains, a sequence insertion, a real break and a nearby water.
    rows = [line for line in (Path(td)/'WT.pdb').read_text().splitlines() if line.startswith('ATOM')]
    protein = [line if int(line[22:26]) != 121 else line[:22]+' 120A'+line[27:]
               for line in rows if int(line[22:26]) != 122]
    other = [line[:21]+'B'+line[22:30]+f'{float(line[30:38])+2.8:8.3f}'+line[38:]
             for line in rows if int(line[22:26]) <= 125]
    xyz = base.find_residue('A',120).find_atom('CA').coord
    water = f"HETATM 9999  O   HOH W   1    {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]+1:8.3f}  1.00 20.00           O"
    p = Path(td)/'neighborhood.pdb'
    p.write_text('\n'.join(protein+['TER']+other+['TER',water,'END','']))
    model = run(session, f'open "{p}"')[0]
    model.scene_position = base.scene_position
    session.models.close([base])
    assert model.find_residue('W',1) and model.find_residue('A',120,'A')
    before = source.data.full_matrix().copy()
    cmd = f'muttile models {model.atomspec} maps {model.atomspec}={source.atomspec} site /A:120'
    for suffix, radius, flank, density_range in [('',4,3,2.5), (' radius .1 flank 3 mapRange 1.25',.1,3,1.25),
                                                (' radius 4 flank 0 mapRange 2.5',4,0,2.5)]:
        run(session, cmd+suffix)
        group = session._muttile.panels[0][0]
        copy, = [m for m in group.child_models() if isinstance(m, AtomicStructure)]
        actual, = [m for m in group.child_models() if isinstance(m, Volume)]
        expected = reference_selection(model, model.find_residue('A',120), radius, flank)
        ids = {residue_id(r) for r in expected}
        assert {residue_id(r) for r in copy.residues} == ids
        assert all(k[0] != 'W' for k in ids)
        if radius == .1:
            assert ids == {('A',k,'') for k in (117,118,119,120)} | {('A',120,'A')}, ids
        else:
            assert any(k[0] == 'B' for k in ids)
        spec = concise_residue_spec(session, Residues(list(expected)))
        run(session, f'volume zone {source.atomspec} near {spec} range {density_range} newMap true minimalBounds true modelId 97')
        native, = [v for v in session.models.list(type=Volume) if v.id == (97,)]
        np.testing.assert_allclose(actual.data.ijk_to_xyz_transform.matrix, native.data.ijk_to_xyz_transform.matrix, atol=1e-6)
        np.testing.assert_array_equal(actual.data.full_matrix(), native.data.full_matrix())
        assert np.count_nonzero(actual.data.full_matrix()) and actual.data.size != source.data.size
        if not suffix:
            # A round-trip through MRC verifies the *saved* data exclude off-zone voxels.
            saved = Path(td)/'local.mrc'
            run(session, f'save "{saved}" models {actual.atomspec}')
            reopened = run(session, f'open "{saved}"')[0]
            np.testing.assert_array_equal(reopened.data.full_matrix(), native.data.full_matrix())
            offset = np.rint(source.data.xyz_to_ijk(actual.data.origin)).astype(int)
            block = source.data.matrix(tuple(offset), actual.data.size)
            assert np.any((block != 0) & (reopened.data.full_matrix() == 0))
            session.models.close([reopened])
        session.models.close([native])
    for invalid in ('flank -1', 'mapRange 0', 'radius 0'):
        try:
            run(session, cmd+' '+invalid)
        except UserError:
            pass
        else:
            raise AssertionError(f'Accepted {invalid}')
    run(session,'muttile clear')
    np.testing.assert_array_equal(source.data.full_matrix(), before)
    assert source.visible and model.visible
print('MUTTILE_ZONE_PASS', flush=True)
