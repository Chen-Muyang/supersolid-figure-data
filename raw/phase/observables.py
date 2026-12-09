"""Screened phase rankings, vacancy slopes and zero crossings from the included energies."""
import csv
from collections import defaultdict
from pathlib import Path

import numpy as np


RAW = Path(__file__).resolve().parent


def read_rows(path):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream))


def coordinate(row):
    return tuple(float(row[k]) for k in ("lambda", "mh_over_me", "d_over_a"))


def phase_winners():
    candidates = defaultdict(list)
    for row in read_rows(RAW / "static/candidates.csv"):
        candidates[coordinate(row)].append(row)
    return {key: min(states, key=lambda s: float(s["energy_Ry"])) for key, states in candidates.items()}


def reference_slopes():
    """Matched-K normal reference and dilute SS(K) fits at m_h/m_e=0.5, in mRy."""
    by_distance = defaultdict(list)
    for r in read_rows(RAW / "criterion/F3_HFB_primary.csv"):
        by_distance[float(r["d"])].append(r)
    slopes = {}
    for d, rows in by_distance.items():
        reference = min(float(r["energy_Ry"]) for r in rows if r["branch"] == "normalK")
        energies = {}
        for r in rows:
            if r["branch"] == "K":
                x = round(1 - float(r["nu"]), 8)
                energies[x] = min(energies.get(x, np.inf), float(r["energy_Ry"]))
        x, energy = np.array(sorted(energies.items())).T
        slopes[d] = float(np.polyfit(x, 1000 * (energy - reference) / x, 2 if d < 0.5 else 1)[-1])
    return slopes


def zero_crossing(points):
    pairs = sorted(points)
    for (d0, y0), (d1, y1) in zip(pairs, pairs[1:]):
        if y0 <= 0 < y1:
            return d0 - y0 * (d1 - d0) / (y1 - y0)
    raise ValueError(f"No bracket for a zero crossing in {pairs}")


def criterion_boundary():
    """Compute both S2 methods and the sampled EC/SS to dWC brackets at nine masses."""
    reference = reference_slopes()
    energy_rows = read_rows(RAW / "criterion/S2_dilute_HFB_states.csv")
    dilute = defaultdict(list)
    for row in energy_rows:
        dilute[float(row["m"]), float(row["d"])].append((float(row["x"]), float(row["energy_Ry"])))
    table = []
    for row in read_rows(RAW / "criterion/S2_K_poles.csv"):
        m, d = float(row["m"]), float(row["d"])
        if m == 0.5:
            hfb = reference[d]
        else:
            x, energy = np.array(sorted(dilute[m, d])).T
            np.testing.assert_allclose(x, [0.0025, 0.005, 0.01], rtol=0, atol=1e-14)
            secants = 1000 * (energy - float(row["reference_energy_Ry"])) / x
            hfb = float(np.polyfit(x, secants, 2)[-1])
        tdhfb = 1000 * (float(row["mu_cr_Ry"]) - float(row["xi_X_Ry"]))
        table.append(dict(m=m, d=d, Delta_X_A=tdhfb, Delta_X_B=hfb))
    table.sort(key=lambda r: (r["m"], r["d"]))
    phases = phase_winners()
    bounds = []
    for m in sorted({r["m"] for r in table}):
        cut = sorted((d, w["phase"]) for (lbd, mass, d), w in phases.items() if lbd == 1.5 and mass == m)
        brackets = [(d0, d1, left.split("_")[0]) for (d0, left), (d1, right) in zip(cut, cut[1:])
                    if left.startswith(("EC", "SS")) and right == "dWC"]
        if len(brackets) != 1:
            raise ValueError(f"Expected one dWC bracket at mass {m}, found {brackets!r}")
        steps = [r for r in table if r["m"] == m]
        bounds.append(dict(m=m, map_bracket=brackets[0],
                           d_X_A=zero_crossing((r["d"], r["Delta_X_A"]) for r in steps),
                           d_X_B=zero_crossing((r["d"], r["Delta_X_B"]) for r in steps)))
    return table, bounds
