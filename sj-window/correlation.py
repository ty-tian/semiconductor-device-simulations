"""Paired correlation stress test. Run: python correlation.py"""
import csv
import math
from pathlib import Path
import numpy as np
from study import evaluate, wilson, TARGET, EPS, MU, EC, Q, SIGMA

ROOT = Path(__file__).resolve().parent
DEPTH = 29
DESIGNS = (10.5, 10.0)
RHO = (-1., -.75, -.5, -.25, 0., .25, .5, .75, 1.)
COUNT = 200_000
SEED = 314159


def perturb(z, rho):
    """Rotate two independent normal variates into common/differential modes."""
    if not -1 <= rho <= 1:
        raise ValueError("rho must be within [-1,1]")
    common = math.sqrt((1+rho)/2)*z[0]
    diff = math.sqrt((1-rho)/2)*z[1]
    return np.array([common+diff, common-diff, z[2], z[3]])*SIGMA[:, None]


def approximation(doping, rho):
    """First-order residual, nominal lateral field and depth, Gaussian CDF."""
    length = DEPTH*1e-4
    n = doping*1e15
    lateral = Q*n*2e-4/(4*EPS)
    margin = math.sqrt(max(0., EC**2-lateral**2))-TARGET/length
    limit = max(0., margin)*2*EPS/(Q*n*length)
    sigma = math.sqrt(SIGMA[0]**2*(1-rho)/2 + 4*SIGMA[2]**2)
    return math.erf(limit/(math.sqrt(2)*sigma))


def run():
    z = np.random.default_rng(SEED).standard_normal((4, COUNT))
    rows = []
    for rho in RHO:
        noise = perturb(z, rho)
        for doping in DESIGNS:
            voltage, _ = evaluate(DEPTH, doping, noise)
            hits = int(np.count_nonzero(voltage >= TARGET))
            low, high = wilson(hits, COUNT)
            nominal = 1e3*DEPTH*1e-4/(Q*MU*doping*1e15*.5)
            rows.append(dict(rho=rho, doping_e15=doping, rsp_mohm_cm2=nominal,
                             passed=hits, trials=COUNT, fraction=hits/COUNT,
                             low95=low, high95=high, approx=approximation(doping, rho),
                             p01_v=float(np.quantile(voltage, .01))))
    return rows


if __name__ == '__main__':
    rows = run()
    with (ROOT/'correlation.csv').open('w', newline='', encoding='utf8') as file:
        writer = csv.DictWriter(file, rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    for r in rows:
        print('{rho:5.2f} {doping_e15:4.1f} {fraction:.6f} [{low95:.6f}, {high95:.6f}] {approx:.6f}'.format(**r))
