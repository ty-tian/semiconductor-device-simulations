"""Independent follow-up at the stressed endpoint, using another noise generator."""
import numpy as np
import csv
from correlation import ROOT, DEPTH, DESIGNS, TARGET, SIGMA, evaluate, wilson


def confirm():
    count = 500000
    # Exact anticorrelation by construction, no correlation transform.
    a, b, c = np.random.default_rng(271828).standard_normal((3, count))
    rows = []
    for n, nm in [(DESIGNS[0], 10), (DESIGNS[1], 10), (DESIGNS[0], 8)]:
        noise = [SIGMA[0]*a, -SIGMA[1]*a, nm/2000*b, SIGMA[3]*c]
        voltage, _ = evaluate(DEPTH, n, noise)
        k = int((voltage >= TARGET).sum())
        rows.append([n, nm, count, k, k/count, *wilson(k, count)])
    return rows


if __name__ == '__main__':
    with (ROOT/'confirmation.csv').open('w', newline='', encoding='utf8') as f:
        w = csv.writer(f)
        w.writerow(['doping_e15','width_sigma_nm','trials','passed','fraction','low95','high95'])
        w.writerows(confirm())
