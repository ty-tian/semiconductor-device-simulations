"""Separate random width spread from lithography bias at rho=-1."""
import csv
from pathlib import Path
import numpy as np
from study import SIGMA, evaluate, TARGET, wilson

ROOT = Path(__file__).resolve().parent


def sweep(seed=481516, count=300000):
    a, b, c = np.random.default_rng(seed).standard_normal((3, count))
    for sigma in (10, 8, 6):
        for offset in (-5, -3, 0, 3, 5):
            df = (sigma*b + offset) / 2000
            v, r = evaluate(29, 10.5, [SIGMA[0]*a, -SIGMA[1]*a, df, SIGMA[3]*c])
            k = int((v >= TARGET).sum())
            low, high = wilson(k, count)
            yield [sigma, offset, count, k, k/count, low, high, float(np.median(r))]


if __name__ == '__main__':
    for name, seed, n in [('bias.csv',481516,300000), ('repeat.csv',1031,500000)]:
      with (ROOT/name).open('w', newline='', encoding='utf8') as file:
        w = csv.writer(file)
        w.writerow(['sigma_nm','offset_nm','trials','hits','fraction','low95','high95','median_rsp_mohm_cm2'])
        w.writerows(sweep(seed, n))
