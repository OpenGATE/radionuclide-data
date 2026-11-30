"""
Read the database files data/<source>/<name>.json (readme 004, readme 005).

Units: keV, intensities per decay of the parent, s.
"""
import json
import re
from functools import lru_cache
from pathlib import Path

import numpy as np

# installed package: radionuclide_data/data; repo or editable install: data/ next to it
DATA_PATH = Path(__file__).resolve().parent / "data"
if not DATA_PATH.is_dir():
    DATA_PATH = Path(__file__).resolve().parent.parent / "data"
DATABASES = ["ensdf", "ddep", "icrp107"]
EMISSIONS = ["gamma", "X", "annihilation", "beta-", "beta+", "ce", "auger", "alpha",
             "alpha_recoil", "fission_fragment", "neutron"]
SPECTRA = ["beta-", "beta+", "beta"]
# other names accepted for the emission types
ALIASES = {"x": "X", "xray": "X", "x-ray": "X", "e-": "beta-", "e+": "beta+",
           "ie": "ce", "conversion": "ce", "alpha recoil": "alpha_recoil",
           "fission": "fission_fragment", "g": "gamma", "photon": "gamma"}


class NotInDatabase(KeyError):
    """The nuclide is not in the database, or the database does not give this type."""

    def __str__(self):
        return self.args[0]


def nuclide_name(name):
    """Canonical name: 'Lu177', 'lu-177', '177Lu', 'Tc99m', 'ir192m2' ->
    'Lu-177', 'Tc-99m', 'Ir-192m2'."""
    s = name.strip().replace("_", "-")
    m = re.match(r"^([A-Za-z]{1,2})-?(\d+)([mM]\d?)?$", s)
    if m:
        sym, a, iso = m.groups()
    else:
        m = re.match(r"^(\d+)([mM]\d?)?-?([A-Za-z]{1,2})$", s)
        if not m:
            raise ValueError(f"not a nuclide name: {name}")
        a, iso, sym = m.groups()
    return f"{sym.capitalize()}-{int(a)}{(iso or '').lower()}"


def _database(database):
    db = database.lower()
    if db not in DATABASES:
        raise ValueError(f"unknown database '{database}', must be one of {DATABASES}")
    return db


def _kind(kind, allowed):
    k = ALIASES.get(kind.lower(), kind) if kind not in allowed else kind
    if k not in allowed:
        raise ValueError(f"unknown type '{kind}', must be one of {allowed}")
    return k


def nuclides(database):
    """Sorted list of the nuclide names of a database."""
    return sorted(f.stem for f in (DATA_PATH / _database(database)).glob("*.json"))


@lru_cache(maxsize=256)
def _load(name, database):
    f = DATA_PATH / database / f"{name}.json"
    if not f.exists():
        raise NotInDatabase(f"{name} is not in the database {database}")
    return json.loads(f.read_text())


def load(name, database):
    """The whole JSON content of one nuclide (a dict, see readme 004). Do not modify it:
    it is cached."""
    return _load(nuclide_name(name), _database(database))


def _missing(d, need):
    """Why the data d cannot give 'need' (None if it can)."""
    if need is None:
        return None
    if need not in d["source"]["provides"]:
        return f"does not give {need}"
    if need.startswith("spectra:"):
        kind = need.split(":")[1]
        if kind in d.get("spectra", {}):
            return None
        if kind in ("beta-", "beta+") and "beta" in d.get("spectra", {}):
            return f"no {kind} spectrum (beta- and beta+ together: ask for 'beta')"
        return f"no {kind} spectrum"
    rows = d["emissions"].get(need, {"data": []})["data"]
    if not rows:
        return f"no {need} lines"
    if not any(r[0] is not None and r[2] is not None for r in rows):
        # ENSDF datasets without absolute normalisation: lines, but no intensity
        return f"{need} lines without intensities"
    return None


def _first(name, database, need):
    """database: a name or a list of names, tried in order. Return (database, data)
    of the first one that has the nuclide and gives 'need' (e.g. 'gamma',
    'spectra:beta-', None for anything). Raise NotInDatabase otherwise."""
    dbs = [database] if isinstance(database, str) else list(database)
    tried = []
    for db in dbs:
        try:
            d = load(name, db)
        except NotInDatabase:
            tried.append(f"{db}: no {nuclide_name(name)}")
            continue
        why = _missing(d, need)
        if why is None:
            return _database(db), d
        tried.append(f"{db}: {why}")
    raise NotInDatabase(f"{nuclide_name(name)}: " + "; ".join(tried))


def info(name, database="ensdf"):
    """Nuclide (name, Z, A, level, half-life), source, decay modes."""
    db, d = _first(name, database, None)
    return {"database": db, **d["nuclide"], "source": d["source"], "decay_modes": d["decay_modes"]}


def half_life(name, database="ensdf"):
    """Half-life in s."""
    return info(name, database)["half_life_s"]


def lines(name, kind="gamma", database="ensdf", columns=False):
    """Discrete emissions of one type.

    Return a dict: 'energy_keV' and 'intensity' (per decay of the parent) as numpy
    arrays, 'database' (the one used, when a list is given), and if columns is True
    all the columns of the table (lists). Raise NotInDatabase if there is no line with
    an intensity: nuclide not in the database, type not given by the database
    (readme 004, 'provides'), no line of this type for this nuclide, or lines without
    intensities (ENSDF without normalisation, e.g. Ba-129m). Lines with an unknown
    intensity are dropped from the arrays (but kept in the columns).
    """
    kind = _kind(kind, EMISSIONS)
    db, d = _first(name, database, kind)
    t = d["emissions"][kind]
    rows = [r for r in t["data"] if r[0] is not None and r[2] is not None]
    out = {"database": db, "name": d["nuclide"]["name"], "type": kind,
           "energy_keV": np.array([r[0] for r in rows], dtype=float),
           "intensity": np.array([r[2] for r in rows], dtype=float)}
    if columns:
        for i, c in enumerate(t["columns"]):
            out[c] = [r[i] for r in t["data"]]
    return out


def spectrum(name, kind="beta-", database="ensdf"):
    """Continuous spectrum (beta-, beta+, beta for ICRP 107 nuclides with both).

    Return a dict: 'energy_keV', 'dn_de' (1/keV per decay of the parent) as numpy
    arrays, 'binning' ('points' or 'edges'), 'normalisation' (betas per decay),
    'database'. Raise NotInDatabase if there is no such spectrum (with a list of
    databases: in none of them). ICRP 107 gives one
    spectrum per nuclide: for a nuclide with both beta- and beta+ (Cu-64), ask for
    'beta'.
    """
    kind = _kind(kind, SPECTRA)
    db, d = _first(name, database, f"spectra:{kind}")
    s = d["spectra"][kind]
    return {"database": db, "name": d["nuclide"]["name"], "type": kind, "binning": s["binning"],
            "energy_keV": np.array(s["energy_keV"], dtype=float),
            "dn_de": np.array(s["dn_de"], dtype=float), "normalisation": s.get("normalisation")}


def spectrum_histogram(name, kind="beta-", database="ensdf"):
    """The spectrum as a histogram: 'edges_keV' (n+1) and 'weights' (n), the betas
    per decay in each bin (sum = normalisation). Points are integrated with the
    trapezoid rule between two points."""
    s = spectrum(name, kind, database)
    e, d = s["energy_keV"], s["dn_de"]
    if s["binning"] == "points":
        w = 0.5 * (d[1:] + d[:-1]) * np.diff(e)
    else:
        w = d[:len(e) - 1] * np.diff(e)
    return {"database": s["database"], "name": s["name"], "type": s["type"],
            "edges_keV": e, "weights": w}
