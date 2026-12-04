"""Input grammar is intentionally narrower than a general ChimeraX atom spec."""
import re
from typing import NamedTuple


DEFAULT_RADIUS = 4.0
DEFAULT_FLANK = 3
DEFAULT_MAP_RANGE = 2.5


class Site(NamedTuple):
    chain: str
    number: int
    insert: str

    def __str__(self):
        return f"/{self.chain}:{self.number}{self.insert}"


def parse_sites(value):
    result = []
    for token in value.split(","):
        m = re.fullmatch(r"/?([^/,:#\s]+):(-?\d+)([A-Za-z]?)", token.strip())
        if not m:
            raise ValueError(f"Invalid residue '{token}'. Use /A:120 or /A:120B.")
        site = Site(m[1], int(m[2]), m[3])
        if site not in result:
            result.append(site)
    return result


def parse_pairs(text):
    pairs = {}
    ident = r"#(\d+(?:\.\d+)*)"
    for item in text.split(","):
        m = re.fullmatch(ident + r"\s*=\s*" + ident, item.strip())
        if not m:
            raise ValueError("Use explicit structure=map IDs, e.g. #1=#2,#3=#4.")
        key, val = (tuple(map(int, s.split("."))) for s in m.groups())
        if key in pairs:
            raise ValueError(f"Duplicate map assignment for #{m[1]}.")
        pairs[key] = val
    return pairs
