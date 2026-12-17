"""Positive-tone, independent vertical columns with a Mack-type rate law.

All defaults are illustrative. See docs/continuous-development.md for the
normalization, supported input schema, scope and numerical conventions.
"""
from dataclasses import asdict, dataclass
from math import isfinite
from numbers import Real

import numpy as np

from .bake import arrhenius_scale
from .exposure import acid_fraction


def _number(value, label, lo, hi):
    if (isinstance(value, bool) or not isinstance(value, Real)
            or not isfinite(value) or not lo <= value <= hi):
        raise ValueError(f"{label} must be finite and in [{lo}, {hi}]")
    return float(value)


@dataclass(frozen=True)
class Developer:
    """Illustrative process parameters. Rates are physical endpoints in nm/s."""
    film_nm: float = 30.0
    time_s: float = 30.0
    dark_nm_s: float = 0.02
    fast_nm_s: float = 2.0
    inflection: float = 0.5
    exponent: float = 6.0

    def __post_init__(self):
        for key, (lo, hi) in _BOUNDS.items():
            object.__setattr__(self, key, _number(getattr(self, key), key, lo, hi))
        if self.fast_nm_s < self.dark_nm_s:
            raise ValueError("fast_nm_s must be at least dark_nm_s")


_BOUNDS = dict(film_nm=(0.1, 10000), time_s=(0, 3600), dark_nm_s=(0, 10000),
               fast_nm_s=(0, 10000), inflection=(0.01, 0.99), exponent=(1.01, 32))


def dissolution_rate(deprotected, developer):
    """Local virgin-film rate in nm/s, for deprotected fractions in [0,1]."""
    f = np.asarray(deprotected)
    if f.dtype.kind not in "iuf" or not np.all(np.isfinite(f) & (f >= 0) & (f <= 1)):
        raise ValueError("Invalid deprotected fraction")
    d = developer
    n = d.exponent
    a = (n+1)/(n-1) * d.inflection**n
    power = f.astype(float)**n
    response = (1+a)*power/(a+power)
    return d.dark_nm_s + (d.fast_nm_s-d.dark_nm_s)*np.clip(response, 0, 1)


def remaining_thickness(deprotected, developer):
    """Residual film in nm after vertical dissolution at a time-independent rate."""
    return np.maximum(0., developer.film_nm - developer.time_s *
                      dissolution_rate(deprotected, developer))


def _opening(margin, dx):
    """Connected cleared interval at x=0, interpolating signed excess removal."""
    count = len(margin)
    mid = count//2
    if margin[mid] < 0:
        return "closed", 0., None
    if np.all(margin >= 0):
        return "merged", count*dx, None
    edges = []
    for sign in (-1, 1):
        i = mid
        steps = 0
        while margin[(i+sign) % count] >= 0:
            i = (i+sign) % count
            steps += 1
        t = margin[i]/(margin[i]-margin[(i+sign) % count])
        edges.append(float(sign*dx*(steps+t)))
    width = edges[1]-edges[0]
    return ("open", width, edges) if width > 0 else ("closed", 0., None)


def develop_pattern(x_nm, deprotected, developer):
    """Develop one even, uniform, endpoint-exclusive pitch centered at zero."""
    x = np.asarray(x_nm)
    if (x.ndim != 1 or x.size < 4 or x.size % 2 or x.dtype.kind not in "iuf"
            or not np.all(np.isfinite(x))):
        raise ValueError("Expected an even finite x grid")
    dx = -float(x[0])/(len(x)//2)
    if (dx <= 0 or not isfinite(dx*len(x)) or
            not np.allclose(x, dx*(np.arange(len(x))-len(x)//2), rtol=0, atol=dx*1e-6)):
        raise ValueError("Grid must start at -pitch/2 and exclude +pitch/2")
    rate = dissolution_rate(deprotected, developer)
    if rate.shape != x.shape:
        raise ValueError("One deprotected fraction is required per lateral sample")
    margin = rate*developer.time_s-developer.film_nm
    state, cd, edges = _opening(margin, dx)
    mid = len(x)//2
    clear_time = developer.film_nm/float(rate[mid]) if rate[mid] else None
    if clear_time is not None and not isfinite(clear_time):
        raise ValueError("Center rate too small to represent clearing time")
    return dict(state=state, cd_nm=cd, edges_nm=edges,
                center_clear_s=clear_time,
                x_nm=x.astype(float).tolist(), rate_nm_s=rate.tolist(),
                remaining_nm=np.maximum(-margin, 0.).tolist())


def open_frame(doses, developer, *, temperature_c, bake_s, dill_c, quencher,
               ea_kcal_mol, k_ref, reference_temperature_c):
    """Uniform, unit-intensity exposure and instant quench, without a mask."""
    doses = np.asarray(doses)
    if (doses.ndim != 1 or not doses.size or doses.dtype.kind not in "iuf"
            or not np.isfinite(doses).all() or np.any(doses < 0)):
        raise ValueError("Supply finite nonnegative doses in mJ/cm²")
    temperature_c = _number(temperature_c, 'temperature_c', 0, 250)
    ref = _number(reference_temperature_c, 'reference_temperature_c', 0, 250)
    bake_s = _number(bake_s, 'bake_s', 0, 3600)
    ea = _number(ea_kcal_mol, 'ea_kcal_mol', 0, 150)
    k = _number(k_ref, 'k_ref', 0, 1000) * arrhenius_scale(ea, temperature_c, ref)
    acid = acid_fraction(1., doses.astype(float), _number(dill_c, 'dill_c', 0, 10))
    free = np.maximum(acid-_number(quencher, 'quencher', 0, 1), 0.)
    f = -np.expm1(-k*bake_s*free)
    return dict(dose_mj_cm2=doses.astype(float).tolist(), deprotected=f.tolist(),
                remaining_nm=remaining_thickness(f, developer).tolist())


def develop_process(process, developer):
    """Use a deterministic resistsim process export. Ignore the threshold for kinetics."""
    p, fixed, profiles = process["inputs"], process["fixed"], process["profiles"]
    if process.get("schema") != 2 or fixed.get("wavelength_nm") != 13.5:
        raise ValueError("Expected a resistsim schema 2 EUV process result")
    pattern = develop_pattern(profiles["x_nm"], profiles["deprotected"], developer)
    pitch = _number(p["pitch"], 'pitch', 16, 200)
    _number(p["dose"], 'dose', 0, 200)
    _number(p["temperature"], 'temperature', 60, 140)
    _number(p["time"], 'time', 0, 180)
    _number(p["threshold"], 'threshold', 0, 1)
    _number(process["metrics"]["space_cd_nm"], 'threshold CD', 0, pitch+1e-7)
    if len(pattern["x_nm"]) > 100000 or not np.isclose(
            -2*pattern["x_nm"][0], pitch, rtol=1e-6, atol=0):
        raise ValueError("Pitch does not match the x grid")
    curve = open_frame(np.arange(201), developer, temperature_c=p["temperature"],
                       bake_s=p["time"], dill_c=fixed["dill_c_cm2_mj"],
                       quencher=fixed["quencher"], ea_kcal_mol=fixed["ea_kcal_mol"],
                       k_ref=fixed["k_ref"], reference_temperature_c=fixed["reference_temperature_c"])
    return dict(model="vertical-mack-v1", calibrated=False, developer=asdict(developer),
                pattern=pattern, open_frame=curve)
