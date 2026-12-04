import math
from chimerax.atomic import AtomicStructure
from chimerax.core.commands import (CmdDesc, BoolArg, FloatArg, IntArg, StringArg, ModelsArg,
                                    ModelArg, EnumOf, register)
from chimerax.core.errors import UserError
from chimerax.map import Volume
from .inputs import DEFAULT_RADIUS, DEFAULT_FLANK, DEFAULT_MAP_RANGE, parse_pairs, parse_sites


def originals(session, cls, models=None):
    def original(m):
        while m is not None:
            if getattr(m, '_muttile_preview', False):
                return False
            m = m.parent
        return True
    available = session.models.list() if models is None else models
    return sorted({m for m in available if isinstance(m, cls) and original(m)}, key=lambda m: m.id)


def muttile(session, models=None, ref=None, site="", maps=None, radius=DEFAULT_RADIUS,
            align=True, tile=True, mode="current", hbonds=False, contacts=False,
            flank=DEFAULT_FLANK, map_range=DEFAULT_MAP_RANGE):
    from .scene import show_comparison
    targets = originals(session, AtomicStructure, models)
    if not targets:
        raise UserError("Select at least one open source atomic structure.")
    if ref is None:
        ref = targets[0]
    if ref not in targets:
        raise UserError("Choose the reference from the selected structures.")
    if not math.isfinite(radius) or radius <= 0:
        raise UserError("Radius must be a positive finite distance in Å.")
    if flank < 0:
        raise UserError("Flank must be a non-negative number of residues.")
    if not math.isfinite(map_range) or map_range <= 0:
        raise UserError("Map range must be a positive finite distance in Å.")
    try:
        sites = parse_sites(site)
        ids = parse_pairs(maps) if maps else {}
    except ValueError as e:
        raise UserError(str(e)) from e
    vols = {v.id: v for v in originals(session, Volume)}
    if not ids or set(ids) != {m.id for m in targets}:
        raise UserError("Pair every selected structure with one map. Example: maps #1=#2,#3=#4")
    pairs = {}
    for m in targets:
        v = vols.get(ids[m.id])
        if v is None:
            raise UserError(f"The map paired with {m.atomspec} is not an open source volume.")
        pairs[m] = v
    opts = dict(models=targets, pairs=pairs, ref=ref, sites=sites, radius=radius, flank=flank, map_range=map_range,
                align=align, tile=tile, mode=mode, hbonds=hbonds, contacts=contacts)
    return show_comparison(session, opts, 0)


def active(session):
    state = getattr(session, '_muttile', None)
    if state is None:
        raise UserError("No active MutTile comparison.")
    return state


def advance(session, delta):
    from .scene import show_comparison
    s = active(session)
    o = dict(s.options, mode="current")
    return show_comparison(session, o, (s.index + delta) % len(o["sites"]))


def clear(session):
    state = getattr(session, '_muttile', None)
    if state is not None:
        state.close()


def register_commands(logger):
    kw = [('models', ModelsArg), ('ref', ModelArg), ('site', StringArg),
          ('maps', StringArg), ('radius', FloatArg), ('flank', IntArg), ('map_range', FloatArg),
          ('align', BoolArg), ('tile', BoolArg),
          ('mode', EnumOf(['current', 'all'])), ('hbonds', BoolArg), ('contacts', BoolArg)]
    register('muttile', CmdDesc(keyword=kw, synopsis="Compare density around corresponding residues"),
             muttile, logger=logger)
    for name, fn in [('next', lambda session: advance(session, 1)),
                     ('prev', lambda session: advance(session, -1)),
                     ('clear', clear), ('reset', lambda session: active(session).reset())]:
        register('muttile ' + name, CmdDesc(synopsis=name + " MutTile comparison view"), fn, logger=logger)
