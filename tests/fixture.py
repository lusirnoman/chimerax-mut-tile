"""Synthetic peptide/map pairs generated locally. No experimental data required."""
import tempfile
from pathlib import Path
import numpy as np
from chimerax.core.commands import run
from chimerax.geometry import rotation, translation
from chimerax.map import volume_from_grid_data
from chimerax.map_data import ArrayGridData


def place(a,b,c,length,angle,dihedral):
    bc = c-b
    bc = bc/np.linalg.norm(bc)
    normal = np.cross(b-a,bc)
    normal /= np.linalg.norm(normal)
    theta, phi = np.radians([angle,dihedral])
    return c+length*(-np.cos(theta)*bc+np.sin(theta)*(np.cos(phi)*np.cross(normal,bc)+np.sin(phi)*normal))


def fixtures(session, directory=None, renumber=True, length=12, count=2):
    directory = Path(directory or tempfile.mkdtemp())
    backbone = [np.array(a,dtype=float) for a in [(0,0,0),(1.46,0,0),(1.99,1.43,0)]]
    for i in range(length-1):
        for l, a, d in [(1.33,116.2,-45),(1.46,121.7,180),(1.52,111.2,-62)]:
            backbone.append(place(*backbone[-3:],l,a,d))
    result = []
    series = [('A',116,'WT'), ('B',216,'A120V'), ('C',316,'A168S'), ('D',416,'A120V+A168S')]
    for k, (chain, first, name) in enumerate(series[:count]):
        if k and not renumber:
            chain, first = 'A', 116
        lines, xyz = [], []
        for i in range(length):
            n,ca,c = backbone[3*i:3*i+3]
            o = place(n,ca,c,1.23,120.8,135)
            cb = place(c,n,ca,1.53,110,122)
            atoms = [('N',n),('CA',ca),('C',c),('O',o),('CB',cb)]
            aa = ['ALA','SER','LEU','GLN','ALA','SER','VAL','THR','LEU','SER','ALA','GLY'][i % 12]
            if (k & 1) and i == 4:
                aa = 'VAL'
            if (k & 2) and i == 52:
                aa = 'SER'
            if aa=='VAL':
                atoms.extend([('CG1',place(n,ca,cb,1.53,111,65)),('CG2',place(n,ca,cb,1.53,111,-60))])
            if aa=='SER':
                atoms.append(('OG',place(n,ca,cb,1.42,109,64)))
            if aa=='GLY': atoms.pop()
            for atom, p in atoms:
                x,y,z=p
                xyz.append(p)
                lines.append(f"ATOM  {len(xyz):5d} {atom:4s} {aa:3s} {chain}{first+i:4d}    {x:8.3f}{y:8.3f}{z:8.3f}{1:6.2f}{18:6.2f}          {atom[0]:>2s}")
        path = directory / (name+'.pdb')
        path.write_text('\n'.join(lines+['TER','END','']))
        m = run(session, f'open "{path}"')[0]
        m.name = name
        pose = translation((26,-18,13))*rotation((1,2,1),48) if k else translation((4,0,0))
        m.scene_position = pose
        # Deliberately give the map a different local origin AND rigid transform.
        local = translation((-2,4,1))*rotation((0,0,1),20)
        coords = local.inverse()*np.array(xyz)
        origin = coords.min(axis=0)-5
        step = 0.55
        shape = np.ceil((coords.max(axis=0)+5-origin)/step).astype(int)+1
        matrix = np.zeros(tuple(shape[::-1]),np.float32)
        for a in coords:
            delta = a-origin
            # Local stencil makes long, synthetic helices cheap to generate.
            lo = np.maximum(0, np.floor((delta-4.0)/step).astype(int))
            hi = np.minimum(shape, np.ceil((delta+4.0)/step).astype(int)+1)
            region = tuple(slice(j,k) for j,k in zip(lo[::-1],hi[::-1]))
            z,y,x = np.ogrid[region]
            matrix[region] += np.exp(-((x*step-delta[0])**2+(y*step-delta[1])**2+
                                (z*step-delta[2])**2)/(2*.64**2)).astype(np.float32)
        gd = ArrayGridData(matrix*(k+1),origin=origin,step=(step,)*3,name=name+' density')
        v = volume_from_grid_data(gd,session,style=None,show_dialog=False)
        v.scene_position = pose*local
        color = [(.50,.72,.90,1),(.64,.75,.66,1),(.74,.65,.85,1),(.83,.72,.64,1)][k]
        v.add_surface(.38*(k+1),color)
        result.append((m,v))
    return result
