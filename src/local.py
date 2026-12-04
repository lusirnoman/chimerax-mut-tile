"""Resolve equivalent residues and make bounded views of the paired source grids."""
import numpy as np
from chimerax.atomic import Atom, Residue, Residues
from chimerax.core.errors import UserError
from chimerax.geometry import find_close_points
from chimerax.map import volume_from_grid_data
from chimerax.map_data import zone_masked_grid_data

SURFACE_OPACITY = 0.40  # Alpha for the local density only (60% transparent).

ACCENTS = [(255, 183, 68, 255), (57, 201, 215, 255), (200, 148, 251, 255),
           (125, 209, 118, 255), (255, 137, 144, 255)]


def key(r):
    return (r.chain_id, r.number, r.insertion_code.strip())


def anchor(r):
    a = r.principal_atom
    return a.scene_coord if a else r.atoms.scene_coords.mean(axis=0)


def match_residue(reference, mobile, fitted, sequence):
    chain, number, insert = key(reference)
    exact = mobile.find_residue(chain, number, insert or ' ')
    if not fitted:
        return exact, 'ID'
    # Sequence correspondence distinguishes deletions from nearby sequence neighbours.
    partner = sequence.get(reference)
    if partner is not None:
        return partner, 'ID' if partner == exact else 'Matchmaker sequence'
    if exact is not None and np.linalg.norm(anchor(exact) - anchor(reference)) <= 3.0:
        return exact, 'ID'
    candidates = [(np.linalg.norm(anchor(r) - anchor(reference)), r) for r in mobile.residues
                  if r.polymer_type == reference.polymer_type and r.principal_atom is not None]
    near = sorted(((d, r) for d, r in candidates if d <= 3.0), key=lambda x: x[0])
    if near and (len(near) == 1 or near[1][0] - near[0][0] >= 1.0):
        return near[0][1], f'spatial {near[0][0]:.2f} Å'
    return None, 'no unique aligned residue within 3 Å'


def site_neighborhoods(structure, site_keys, radius, flank):
    """Resolve each site's complete residue set before deleting any atoms."""
    # ChimeraX returns N-to-C runs, split at chain changes and missing backbone.
    if not site_keys:
        return {}
    positions = {}
    if flank:
        for run, polymer_type in structure.polymers(structure.PMS_NEVER_CONNECTS):
            if polymer_type == Residue.PT_AMINO:
                segment = list(run)
                positions.update((r, (segment, i)) for i, r in enumerate(segment))
    atoms = structure.atoms
    coords = atoms.coords
    result = {}
    for k in site_keys:
        focus = lookup(structure, k)
        hits, _ = find_close_points(coords, focus.atoms.coords, radius)
        seeds = {r for r in atoms[hits].unique_residues if r.polymer_type == Residue.PT_AMINO}
        keep = seeds | {focus}
        for r in seeds:
            if r in positions:
                segment, i = positions[r]
                keep.update(segment[max(0, i-flank):i+flank+1])
        result[k] = {key(r) for r in keep}
    return result


def crop_to_residues(copy, keep):
    near = Residues([lookup(copy, k) for k in keep]).atoms
    (copy.atoms - near).delete()
    gaps = copy.pseudobond_group(copy.PBG_MISSING_STRUCTURE, create_type=None)
    if gaps is not None:
        gaps.display = False
    return near


def style_local(copy, mapped, keep, accent):
    focus = Residues(mapped).atoms
    near = crop_to_residues(copy, keep)
    copy.residues.ribbon_displays = False
    copy.residues.ring_displays = False
    near.displays = True
    near.hides = 0
    near.draw_modes = Atom.STICK_STYLE
    from chimerax.atomic.colors import element_colors
    near.colors = element_colors(near.element_numbers)
    near.filter(near.element_numbers == 6).colors = (155, 160, 168, 255)
    focus.draw_modes = Atom.BALL_STYLE
    focus.filter(focus.element_numbers == 6).colors = accent
    copy.bonds.displays = True
    copy.update_graphics_if_needed()
    return near, focus


def local_map(session, parent, source, aligned_pose, points, radius, levels, name):
    # Use the same voxel mask as "volume zone ... newMap true minimalBounds true".
    # Points are in source-grid XYZ even when models have transformed parents.
    lo, hi, _ = source.bounding_region(points, padding=radius, step=(1, 1, 1), clamp=False)
    if np.any(np.maximum(lo, 0) > np.minimum(hi, np.array(source.data.size) - 1)):
        session.logger.warning(f"{name}: site outside paired map {source.atomspec}.")
        return None, False
    grid = zone_masked_grid_data(source.data, points, radius, minimal_bounds=True)
    grid.name = name
    v = volume_from_grid_data(grid, session, style=None, open_model=False, show_dialog=False)
    session.models.add([v], parent=parent)
    v.name = name
    v.position = aligned_pose
    v.rendering_options.cap_faces = False
    v.new_region(ijk_step=(1, 1, 1), adjust_step=False)
    for level, rgba in levels:
        v.add_surface(level, (*rgba[:3], SURFACE_OPACITY))
    v.update_drawings()
    present = any(s.triangles is not None and len(s.triangles) for s in v.surfaces)
    if not present:
        session.logger.warning(f"{name}: no contour at this site at the source map level(s).")
    return v, present


def contours(session, v):
    surfaces = [s for s in v.surfaces if s.display] or list(v.surfaces)
    if surfaces:
        return [(s.level, tuple(s.rgba)) for s in surfaces]
    session.logger.info(f"{v.atomspec}: using ChimeraX default contour(s) from the source map.")
    levels, colors = v.initial_surface_levels()
    return list(zip(levels, colors))


def prepare(session, root, opts, index):
    from chimerax.core.models import Model
    from chimerax.match_maker.match import cmd_match
    ref = opts['ref']
    sites = opts['sites'] if opts['mode'] == 'all' else [opts['sites'][index]]
    if any(m.deleted or m.id is None for m in [*opts['models'], *opts['pairs'].values()]):
        raise UserError("A selected structure or map was closed. Refresh the selection.")
    scratch = Model("Alignment", session)
    session.models.add([scratch], parent=root)
    copies = {}
    for m in opts['models']:
        c = copies[m] = m.copy(name=m.name)
        session.models.add([c], parent=scratch)
        c.scene_position = m.scene_position
        c.display = True
    rc = copies[ref]
    refs = [(s, rc.find_residue(s.chain, s.number, s.insert or ' ')) for s in sites]
    for s, r in refs:
        if r is None:
            session.logger.warning(f"{ref.atomspec}: reference site {s} is missing.")
    found_refs = [r for _, r in refs if r is not None]
    if not found_refs:
        raise UserError(f"No requested site found in reference {ref.atomspec}.")
    # Complete every fit before cropping any reference atoms.
    matches = {}
    for m, c in copies.items():
        if m == ref or not opts['align']:
            matches[m] = {}
            continue
        guide = found_refs[0].chain
        mob_atoms, ref_atoms, pairing = c.atoms, rc.atoms, 'bb'
        if guide is not None:
            ref_atoms, pairing = guide.existing_residues.atoms, 'bs'
            same_chain = next((ch for ch in c.chains if ch.chain_id == guide.chain_id), None)
            if same_chain is not None:
                mob_atoms, pairing = same_chain.existing_residues.atoms, 'ss'
        result = cmd_match(session, mob_atoms, to=ref_atoms, pairing=pairing, show_alignment=False,
                           verbose=None, log_parameters=False)
        if not result:
            raise UserError(f"Matchmaker could not align {m.atomspec} to {ref.atomspec}. "
                            "If already registered, try align false.")
        matches[m] = {a.residue: b.residue for fit in result for a, b in
                      zip(fit['full ref atoms'], fit['full match atoms'])}
    # Resolve every site while all alignment copies still contain full chains.
    keys = {}
    for m, c in copies.items():
        row = []
        for site, rr in refs:
            if rr is None:
                row.append(None)
                continue
            r, how = (rr, 'ID') if m is ref else match_residue(rr, c, opts['align'], matches[m])
            k = key(r) if r is not None else None
            row.append(k)
            if k is None:
                session.logger.warning(f"{m.atomspec}: missing {site} ({how}).")
            else:
                session.logger.info(f"{m.atomspec}: {site} → /{k[0]}:{k[1]}{k[2]} {r.name} ({how}); map {opts['pairs'][m].atomspec}.")
        keys[m] = row

    split = opts['tile'] and opts['mode'] == 'all' and len(sites) > 1
    overlay_center = np.mean([anchor(r) for r in found_refs], axis=0) if not opts['tile'] else None
    panels = []
    for i, (m, template) in enumerate(copies.items()):
        source = opts['pairs'][m]
        fitted_pose = template.scene_position
        map_pose = fitted_pose * m.scene_position.inverse() * source.scene_position
        row = keys[m]
        slots = [([s], [k]) for s, k in zip(sites, row)] if split else [(sites, row)]
        populated = [j for j, (_, ks) in enumerate(slots) if any(k is not None for k in ks)]
        levels = contours(session, source) if populated else []
        neighborhoods = site_neighborhoods(template, dict.fromkeys(k for k in row if k is not None),
                                           opts['radius'], opts['flank'])
        if len(populated) > 1:
            crop_to_residues(template, set().union(*neighborhoods.values()))
        for j, (requested, slot_keys) in enumerate(slots):
            name = f"{m.atomspec} {m.name}"
            g = Model(name + ("  " + str(requested[0]) if split else ""), session)
            session.models.add([g], parent=root)
            valid = [k for k in dict.fromkeys(slot_keys) if k is not None]
            if not valid:
                title = f"{name}  |  {', '.join(map(str, requested))}  [site missing]"
                panels.append((g, np.zeros(3), 0, title))
                continue
            # Reuse the template on the last populated tile; every earlier tile
            # owns a small independent copy, including when neighborhoods overlap.
            c = template if j == populated[-1] else template.copy(name=m.name)
            session.models.add([c], parent=g)
            c.scene_position = fitted_pose
            mapped = [lookup(c, k) for k in valid]
            center = np.asarray(anchor(mapped[0])) if opts['tile'] else overlay_center
            extent, coverage = populate_panel(session, g, c, mapped, neighborhoods, center, opts,
                    ACCENTS[i % len(ACCENTS)], source, map_pose, levels)
            names = ', '.join(f"{r.name} {r.chain_id}{r.number}{r.insertion_code.strip()}" for r in mapped)
            if split and valid[0] != tuple(requested[0]):
                names = f"{requested[0]} → {names}"
            if split:
                title = f"{m.atomspec}  |  {names}  |  map {source.atomspec}{coverage}  |  {m.name}"
            else:
                title = f"{name}  |  {names}  |  map {source.atomspec}{coverage}"
            panels.append((g, center, extent, title))
    session.models.close([scratch])
    return panels


def lookup(structure, k):
    return structure.find_residue(k[0], k[1], k[2] or ' ')


def populate_panel(session, group, copy, mapped, neighborhoods, center, opts, color, source, pose, levels):
    keep = set().union(*(neighborhoods[key(r)] for r in mapped))
    near, focus = style_local(copy, mapped, keep, color)
    shown = 0
    for r in mapped:
        zone_atoms = near if len(mapped) == 1 else Residues([lookup(copy, k) for k in neighborhoods[key(r)]]).atoms
        points = pose.inverse() * zone_atoms.scene_coords
        _, has_data = local_map(session, group, source, pose, points, opts['map_range'], levels,
                                f"{source.atomspec} {r.name} /{r.chain_id}:{r.number}{r.insertion_code.strip()}")
        shown += int(has_data)
    neighbors = near - focus
    if opts['contacts'] and len(neighbors):
        from chimerax.clashes.cmd import cmd_contacts
        cmd_contacts(session, focus, restrict=neighbors, inter_model=False, ignore_hidden_models=False,
                     name='MutTile contacts', set_attrs=False, select=False, make_pseudobonds=True)
    if opts['hbonds'] and len(neighbors):
        from chimerax.hbonds.cmd import cmd_hbonds
        cmd_hbonds(session, focus, restrict=neighbors, inter_model=False, coordsets=False,
                   name='MutTile H-bonds', reveal=False)
    extent = np.linalg.norm(near.scene_coords-center, axis=1).max() + max(1, opts['map_range'])
    coverage = '' if shown == len(mapped) else ('  [partial]' if shown else '  [no contour]')
    return extent, coverage
