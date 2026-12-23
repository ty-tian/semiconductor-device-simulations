"""600 V superjunction drift-region screening. Run with Python 3.10+."""
from pathlib import Path
import csv
import json
import math
import numpy as np

ROOT = Path(__file__).resolve().parent
Q = 1.602176634e-19
EPS = 11.7 * 8.8541878128e-14  # F/cm
EC = 3e5  # V/cm
MU = 500.0  # cm²/V/s
TARGET = 600
SIGMA = np.array([0.01, 0.01, 0.005, 0.01])  # ND, NA, duty (absolute), depth
FIELDS = ['depth_um', 'doping_e15', 'nominal_mohm_cm2', 'pass_fraction',
          'wilson_low', 'wilson_high', 'p01_capacity_V', 'p95_mohm_cm2']


def sample(count, seed, scale=1.0):
    """Use common random numbers for every design in a given experiment."""
    return np.random.default_rng(seed).normal(size=(4, count)) * SIGMA[:, None] * scale


def evaluate(depth, doping, noise, pitch=2.0):
    """Return conservative field-screen capacity (V), drift Rsp (mΩ cm²)."""
    dn, dp, df, dl = noise
    n, p = doping * 1e15 * (1 + dn), doping * 1e15 * (1 + dp)
    f = 0.5 + df
    length = depth * 1e-4 * (1 + dl)
    if (pitch <= 0 or np.any(length <= 0) or np.any(n <= 0) or
            np.any(p <= 0) or np.any((f <= 0) | (f >= 1))):
        raise ValueError("Nonphysical geometry or doping")
    # Mean space charge drives the axial field slope.
    residual = Q * (f*n - (1-f)*p)
    delta = np.abs(residual) * length / (2*EPS)
    # Zero-mean periodic charge gives a triangular lateral field.
    ex = Q * (n+p) * f * (1-f) * pitch * 1e-4 / (2*EPS)
    ez_budget = np.sqrt(np.maximum(0, EC**2 - ex**2))
    capacity = length * np.maximum(0, ez_budget - delta)
    rsp = 1e3 * length / (Q * MU * n * f)
    return capacity, rsp


def wilson(k, count):
    z = 1.95996398454
    p = k/count
    denom = 1 + z*z/count
    mid = (p + z*z/(2*count))/denom
    half = z * math.sqrt(p*(1-p)/count + z*z/(4*count**2))/denom
    return max(0, mid-half), min(1, mid+half)


def score(depth, doping, noise):
    v, r = evaluate(depth, doping, noise)
    k = int(np.count_nonzero(v >= TARGET))
    lo, hi = wilson(k, len(v))
    r0 = evaluate(depth, doping, np.zeros(4))[1]
    return dict(zip(FIELDS, (depth, doping, float(r0), k/len(v), lo, hi,
                             float(np.quantile(v, .01)), float(np.quantile(r, .95)))))


def choose(rows, threshold=.99):
    valid = [r for r in rows if r['wilson_low'] >= threshold]
    if not valid:
        raise ValueError("No feasible design")
    return min(valid, key=lambda r: r['nominal_mohm_cm2'])


def main():
    train = sample(4096, 42)
    rows = [score(l, n/2, train) for l in range(20, 41) for n in range(4, 31)]
    best = choose(rows)
    with (ROOT/'grid.csv').open('w', newline='', encoding='utf8') as file:
        writer = csv.DictWriter(file, FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    out = {}
    for label, l, n in [('original', 20, 10), ('depth_only', 29, 10), ('selected', best['depth_um'], best['doping_e15'])]:
        out[label] = {str(s): score(l, n, sample(50000, 2026, s)) for s in (.5, 1, 1.5)}
    (ROOT/'validation.json').write_text(json.dumps(out, indent=2)+'\n', encoding='utf8')
    print(json.dumps(out['selected'], indent=2))
    print('baseline', out['original']['1'])
    from chart import draw
    draw(rows, best)


if __name__ == '__main__':
    main()
