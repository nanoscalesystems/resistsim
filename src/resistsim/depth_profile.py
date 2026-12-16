"""Weighted comparison of reconstructed, single-channel resist depth profiles.

Depth increases from air to substrate. This is a separate analysis of supplied
signals. It does not simulate through-film chemistry or invert reflectivity.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import NamedTuple


class Point(NamedTuple):
    depth_nm: float
    signal: float
    sigma: float


_NAMES = ("Uniform", "Linear", "Surface-localized", "Underlayer-localized")


def parse_profile(csv_text: str) -> list[Point]:
    """Read an unquoted 3-column CSV and sort its distinct depths."""
    lines = csv_text.lstrip("\ufeff").strip().splitlines()
    if not lines or lines[0].strip() != "depth_nm,signal,sigma":
        raise ValueError("Expected depth_nm,signal,sigma")
    if not 12 <= len(lines)-1 <= 1200:
        raise ValueError("Use 12–1200 depths")
    points = []
    for i, line in enumerate(lines[1:], start=2):
        try:
            point = Point(*map(float, line.split(",")))
        except (ValueError, TypeError) as exc:
            raise ValueError(f"Invalid numeric row {i}") from exc
        if not all(map(math.isfinite, point)) or point.depth_nm < 0 or point.sigma <= 0:
            raise ValueError(f"Check depth, signal and positive sigma at row {i}")
        points.append(point)
    points.sort()
    if len({p.depth_nm for p in points}) != len(points):
        raise ValueError("Duplicate depths. Supply one sample and channel.")
    return points


def _fit(points, train, bases, *, uniform):
    """Select a basis and fit an offset and signed amplitude on training rows."""
    scale = min(points[i].sigma for i in train)
    weights = [(scale / points[i].sigma)**2 for i in train]
    total = sum(weights)
    weights = [w/total for w in weights]
    origin = points[train[0]].signal
    ybar = origin + sum(w*(points[i].signal-origin) for i, w in zip(train, weights))
    best_loss = math.inf
    best = None
    for length, x in bases:
        xbar = sum(w*x[i] for i, w in zip(train, weights))
        slope = 0.
        if not uniform:
            var = sum(w*(x[i]-xbar)**2 for i, w in zip(train, weights))
            if var <= 1e-24:
                continue
            cov = sum(w*(x[i]-xbar)*(points[i].signal-ybar) for i, w in zip(train, weights))
            slope = cov / var
        fitted = [ybar + slope*(v-xbar) for v in x]
        loss = sum(((fitted[i]-points[i].signal)/points[i].sigma)**2 for i in train)
        if loss < best_loss:
            best_loss = loss
            best = (length, fitted)
    if best is None:
        raise ValueError("Ill-conditioned fit. Check signal and uncertainty scales.")
    return best


def compare_profiles(csv_text: str) -> list[dict]:
    """Return four fits sorted by pooled standardized held-out prediction error."""
    points = parse_profile(csv_text)
    n = len(points)
    lo, hi = points[0].depth_nm, points[-1].depth_nm
    span = hi-lo
    lengths = [span * 0.025 * 40**(i/40) for i in range(41)]
    if lengths[0] <= 0:
        raise ValueError("Depth span too small")
    folds = [4*i//n for i in range(n)]
    results = []
    try:
        for name in _NAMES:
            if name == "Uniform":
                bases = [(None, [0.]*n)]
            elif name == "Linear":
                bases = [(None, [(p.depth_nm-lo)/span for p in points])]
            else:
                distances = [p.depth_nm-lo if name == "Surface-localized"
                             else hi-p.depth_nm for p in points]
                bases = [(length, [math.exp(-d/length) for d in distances])
                         for length in lengths]
            loss = 0.
            for f in range(4):
                train = [i for i in range(n) if folds[i] != f]
                _, pred = _fit(points, train, bases, uniform=name == "Uniform")
                for i, p in enumerate(points):
                    if folds[i] == f:
                        loss += ((pred[i]-p.signal)/p.sigma)**2
            length, fitted = _fit(points, list(range(n)), bases, uniform=name == "Uniform")
            if not math.isfinite(loss) or not all(map(math.isfinite, fitted)):
                raise ValueError("Non-finite fit. Check signal and uncertainty scales.")
            results.append(dict(name=name, score=math.sqrt(loss/n), length_nm=length,
                                at_grid_limit=length in (lengths[0], lengths[-1]),
                                fitted=fitted))
    except OverflowError as exc:
        raise ValueError("Profile overflow. Check signal and uncertainty scales.") from exc
    return sorted(results, key=lambda model: model["score"])


def _main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="CSV or depth-profile JSON export (version 1)")
    args = parser.parse_args()
    try:
        data = args.input.read_text(encoding="utf-8-sig")
        sample = args.input.name
        provenance = "Supplied file, unverified"
        if args.input.suffix.lower() == ".json":
            report = json.loads(data)
            if not isinstance(report, dict) or report.get("version") != 1 or not isinstance(report.get("rows"), list):
                raise ValueError("Expected a depth-profile v1 export")
            if not all(isinstance(row, dict) and
                       all(type(row.get(key)) in (int, float) for key in ("z", "y", "s"))
                       for row in report["rows"]):
                raise ValueError("Expected numeric z, y and s in each observation")
            if isinstance(report.get("sample"), str):
                sample = report["sample"]
            if isinstance(report.get("provenance"), str):
                provenance = "Source label (unverified) — " + report["provenance"]
            # Ignore saved fits and recompute from the observations.
            data = "depth_nm,signal,sigma\n" + "\n".join(
                f"{row['z']},{row['y']},{row['s']}" for row in report["rows"])
        models = compare_profiles(data)
        rows = [dict(z=z, y=y, s=s) for z, y, s in parse_profile(data)]
        print(json.dumps(dict(version=1, rows=rows, models=models,
                              sample=sample, provenance=provenance),
                         allow_nan=False, indent=2))
    except (OSError, ValueError, KeyError, TypeError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    _main()
