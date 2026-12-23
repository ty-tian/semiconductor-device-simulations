"""一维突变 PN 结耗尽近似与泊松方程有限差分求解.

参考公开教程的"用 NumPy 实现泊松方程数值解 + Matplotlib 可视化"思路,
并参考公开器件仿真报告给出的 Si 解析基准值(V_bi / W / E_max 公式).
扫描施主浓度和反向偏压。

依赖: numpy, scipy, matplotlib
运行: python pn_junction_sim.py
"""

import csv
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import solve_banded

ROOT = Path(__file__).resolve().parent
FIG_DIR = ROOT / "figures"
DATA_DIR = ROOT / "data"
FIG_DIR.mkdir(exist_ok=True)
DATA_DIR.mkdir(exist_ok=True)

# 物理常数 (cgs 制, 长度 cm, 电荷 C, 电势 V)
Q = 1.602176634e-19       # 元电荷 C
EPS0 = 8.8541878128e-14   # 真空介电常数 F/cm
EPS_SI = 11.7 * EPS0      # 硅介电常数 F/cm
NI = 1.0e10               # 硅本征载流子浓度 cm^-3 (300 K)
VT = 0.025852             # 热电压 V (300 K)

NA0 = 1.0e16  # p 区受主掺杂 cm^-3
ND0 = 1.0e17  # n 区施主掺杂 cm^-3


def depletion_params(NA, ND, Va=0.0):
    """突变结耗尽近似解析解.

    Va: 外加偏压, 正偏为正, 反偏为负 (V).
    返回内建电势、耗尽层宽度、两侧展开、峰值电场.
    """
    if not all(math.isfinite(v) for v in (NA, ND, Va)) or min(NA, ND) <= 0:
        raise ValueError("Finite bias and positive finite doping required")
    Vbi = VT * math.log(NA * ND / NI ** 2)
    Vj = Vbi - Va
    if Vj <= 0:
        raise ValueError("Depletion approximation requires Va < Vbi")
    W = math.sqrt(2 * EPS_SI * Vj / Q * (1.0 / NA + 1.0 / ND))
    xp = W * ND / (NA + ND)   # p 侧耗尽宽度
    xn = W * NA / (NA + ND)   # n 侧耗尽宽度
    Emax = Q * NA * xp / EPS_SI
    return {"Vbi": Vbi, "Vj": Vj, "W": W, "xp": xp, "xn": xn, "Emax": Emax}


def analytic_profiles(NA, ND, Va, x):
    """耗尽近似下解析的净电荷密度、电场、电势剖面 (结位于 x=0)."""
    p = depletion_params(NA, ND, Va)
    xp, xn, Emax = p["xp"], p["xn"], p["Emax"]

    x = np.asarray(x, dtype=float)
    rho = np.where(x < 0.0, -Q * NA, Q * ND)
    rho = np.where((x >= -xp) & (x <= xn), rho, 0.0)

    E = np.zeros_like(x)
    mask_p = (x >= -xp) & (x < 0.0)
    mask_n = (x >= 0.0) & (x <= xn)
    E[mask_p] = -Q * NA * (x[mask_p] + xp) / EPS_SI
    E[mask_n] = -Emax + Q * ND * x[mask_n] / EPS_SI

    psi_p0 = Q * NA * xp ** 2 / (2 * EPS_SI)
    psi = np.zeros_like(x)
    psi[x < -xp] = 0.0                                   # p 侧中性区电势保持 0
    psi[x > xn] = p["Vj"]                               # n 侧中性区电势保持 Vbi - Va
    psi[mask_p] = Q * NA * (x[mask_p] + xp) ** 2 / (2 * EPS_SI)
    psi[mask_n] = psi_p0 + Emax * x[mask_n] - Q * ND * x[mask_n] ** 2 / (2 * EPS_SI)
    return p, rho, E, psi


def poisson_fd(NA, ND, Va, x=None):
    """有限差分求解 d^2 psi/dx^2 = -rho/eps, 上/下三对角用 scipy 求解.

    边界条件: psi(-xp)=0, psi(xn)=Vbi-Va (由耗尽近似给出).
    这是复现公开教程里"泊松方程数值解"的核心步骤.
    """
    p = depletion_params(NA, ND, Va)
    xp, xn = p["xp"], p["xn"]
    # 在 [-xp, xn] 上构造均匀网格, 保证边界到首个内点的距离恰为 h
    # x specifies the resolution; rebuild the mesh on the exact depletion interval.
    n_all = 1201 if x is None else len(x)
    if n_all < 3:
        raise ValueError("At least three nodes required")
    x_full = np.linspace(-xp, xn, n_all)
    h = x_full[1] - x_full[0]
    inner = x_full[1:-1]
    rho = np.where(inner < 0.0, -Q * NA, Q * ND)

    n = len(inner)
    ab = np.zeros((3, n))
    ab[0, 1:] = 1.0 / h ** 2          # 上对角
    ab[1, :] = -2.0 / h ** 2          # 主对角
    ab[2, :-1] = 1.0 / h ** 2         # 下对角
    rhs = -rho / EPS_SI
    rhs[0] -= 0.0 / h ** 2            # 左边界 psi=0
    rhs[-1] -= p["Vj"] / h ** 2      # 右边界 psi=Vbi-Va
    psi_inner = solve_banded((1, 1), ab, rhs)
    return inner, psi_inner


def verify_invariants(NA, ND, Va):
    """解析不变量自检: 电荷中性、电场闭合、电势降等于 Vbi-Va."""
    p = depletion_params(NA, ND, Va)
    q_neutral = abs(Q * NA * p["xp"] - Q * ND * p["xn"]) / (Q * NA * p["xp"])
    e_closed = abs(p["Emax"] - 2 * p["Vj"] / p["W"]) / p["Emax"]
    return {
        "charge_neutrality_rel_err": q_neutral,
        "field_voltage_closure_rel_err": e_closed,
    }


def plot_equilibrium():
    """图1: 平衡态净电荷、电场、电势的解析与数值对照."""
    p = depletion_params(NA0, ND0)
    margin = 0.12 * p["W"]
    x = np.linspace(-p["xp"] - margin, p["xn"] + margin, 1201)
    p_a, rho, E, psi = analytic_profiles(NA0, ND0, 0.0, x)
    xi, psi_num = poisson_fd(NA0, ND0, 0.0, x)
    _, _, _, psi_a_xi = analytic_profiles(NA0, ND0, 0.0, xi)

    fig, axes = plt.subplots(3, 1, figsize=(8.4, 8.2), sharex=True)
    um = 1e-4  # cm -> um

    ax = axes[0]
    ax.plot(x * um, rho / Q, color="#4C78A8", lw=1.8, label="analytic rho/q")
    ax.axhline(0, color="0.6", lw=0.8)
    ax.set_ylabel("net charge / q  (cm$^{-3}$)")
    ax.set_ylim(-1.25 * ND0, 1.25 * ND0)
    ax.legend(loc="upper right", fontsize=9)

    ax = axes[1]
    ax.plot(x * um, E, color="#E45756", lw=1.8, label="analytic E")
    ax.axhline(0, color="0.6", lw=0.8)
    ax.set_ylabel("electric field  (V/cm)")
    ax.legend(loc="lower left", fontsize=9)

    ax = axes[2]
    ax.plot(x * um, psi, color="#54A24B", lw=1.8, label="analytic psi")
    ax.plot(xi * um, psi_num, "--", color="#F58518", lw=1.6, label="FD numerical psi")
    ax.set_ylabel("potential  (V)")
    ax.set_xlabel("position  ($\\mu$m), junction at x=0")
    ax.legend(loc="lower right", fontsize=9)

    fig.suptitle("Abrupt Si p-n junction at equilibrium (NA=1e16, ND=1e17 cm^-3)", fontsize=12)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_equilibrium_profiles.png", dpi=160)
    plt.close(fig)
    return p, float(np.max(np.abs(psi_num - psi_a_xi)))


def plot_doping_sweep():
    """图2: n 区掺杂浓度扫描."""
    NDs = np.logspace(15, 18, 25)
    W, Emax, Vbi = [], [], []
    for nd in NDs:
        p = depletion_params(NA0, nd)
        W.append(p["W"])
        Emax.append(p["Emax"])
        Vbi.append(p["Vbi"])
    W = np.array(W)
    Emax = np.array(Emax)

    fig, ax1 = plt.subplots(figsize=(7.6, 4.8))
    color1 = "#4C78A8"
    ax1.plot(NDs, W * 1e4, "-o", ms=3.5, color=color1, label="depletion width W")
    ax1.set_xscale("log")
    ax1.set_xlabel("n-side doping N_D  (cm$^{-3}$)")
    ax1.set_ylabel("W  ($\\mu$m)", color=color1)
    ax1.tick_params(axis="y", labelcolor=color1)

    ax2 = ax1.twinx()
    color2 = "#E45756"
    ax2.plot(NDs, Emax / 1e4, "-s", ms=3.5, color=color2, label="peak field E_max")
    ax2.set_ylabel("E_max  (10$^4$ V/cm)", color=color2)
    ax2.tick_params(axis="y", labelcolor=color2)

    fig.suptitle("Doping sweep: W decreases while E_max increases (NA fixed at 1e16 cm^-3)", fontsize=11)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_doping_sweep.png", dpi=160)
    plt.close(fig)

    with open(DATA_DIR / "doping_sweep.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["N_D_cm-3", "V_bi_V", "W_um", "x_p_um", "x_n_um", "E_max_V_cm"])
        for nd, vv, ww, ee in zip(NDs, Vbi, W, Emax):
            p = depletion_params(NA0, nd)
            w.writerow([f"{nd:.4e}", f"{vv:.6f}", f"{ww*1e4:.6f}",
                        f"{p['xp']*1e4:.6f}", f"{p['xn']*1e4:.6f}", f"{ee:.3f}"])
    return NDs, W, Emax


def plot_reverse_bias():
    """图3: 反向偏压扫描与电场剖面."""
    Vas = np.linspace(0.0, -3.0, 25)
    W = np.array([depletion_params(NA0, ND0, va)["W"] for va in Vas])
    Emax = np.array([depletion_params(NA0, ND0, va)["Emax"] for va in Vas])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.4))
    ax1.plot(-Vas, W * 1e4, "-o", ms=3.5, color="#4C78A8")
    ax1.set_xlabel("reverse bias |V_a|  (V)")
    ax1.set_ylabel("W  ($\\mu$m)")
    ax1.set_title("Depletion width vs reverse bias")

    ax2.plot(-Vas, Emax / 1e4, "-s", ms=3.5, color="#E45756")
    ax2.set_xlabel("reverse bias |V_a|  (V)")
    ax2.set_ylabel("E_max  (10$^4$ V/cm)")
    ax2.set_title("Peak field vs reverse bias")

    fig.suptitle("Reverse-bias sweep (NA=1e16, ND=1e17 cm^-3)", fontsize=12)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_reverse_bias.png", dpi=160)
    plt.close(fig)

    with open(DATA_DIR / "reverse_bias.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["V_a_V", "W_um", "E_max_V_cm"])
        for va, ww, ee in zip(Vas, W, Emax):
            w.writerow([f"{va:.3f}", f"{ww*1e4:.6f}", f"{ee:.3f}"])
    return Vas, W, Emax


def main():
    p, fd_err = plot_equilibrium()
    NDs, Ws, Es = plot_doping_sweep()
    Vas, Wv, Ev = plot_reverse_bias()
    inv = verify_invariants(NA0, ND0, 0.0)

    metrics = {
        "reference": {
            "poisson_finite_difference_tutorial": "https://wenku.csdn.net/column/9upxx5nwxiq",
            "device_benchmark_report": "https://github.com/ilo-love7/drift-diffusion-pn-junction",
        },
        "material": "Si, 300 K, eps_r=11.7, ni=1e10 cm^-3",
        "doping": {"NA_cm-3": NA0, "ND_cm-3": ND0},
        "equilibrium": {
            "V_bi_V": round(p["Vbi"], 6),
            "W_um": round(p["W"] * 1e4, 6),
            "x_p_um": round(p["xp"] * 1e4, 6),
            "x_n_um": round(p["xn"] * 1e4, 6),
            "E_max_V_cm": round(p["Emax"], 2),
        },
        "invariants": {k: float(f"{v:.3e}") for k, v in inv.items()},
        "fd_vs_analytic_max_potential_error_V": float(f"{fd_err:.3e}"),
        "sweep_parameters": {
            "doping_sweep_ND_range_cm-3": [float(NDs[0]), float(NDs[-1])],
            "reverse_bias_range_V": [float(Vas[0]), float(Vas[-1])],
            "W_range_at_zero_bias_um": [round(float(Ws[0]) * 1e4, 6), round(float(Ws[-1]) * 1e4, 6)],
            "E_max_range_at_zero_bias_V_cm": [round(float(Es[0]), 2), round(float(Es[-1]), 2)],
        },
    }
    with open(DATA_DIR / "metrics.json", "w", encoding="utf-8") as f:
        json.dump(metrics, f, indent=2, ensure_ascii=False)

    print("=== 平衡态基准值 ===")
    print(f"V_bi   = {p['Vbi']:.6f} V")
    print(f"W      = {p['W']*1e4:.6f} um")
    print(f"E_max  = {p['Emax']:.2f} V/cm")
    print("=== 自检 ===")
    print(f"电荷中性相对误差 = {inv['charge_neutrality_rel_err']:.3e}")
    print(f"场-压闭合相对误差 = {inv['field_voltage_closure_rel_err']:.3e}")
    print(f"FD 数值解与解析解电势最大偏差 = {fd_err:.3e} V")
    print("输出目录:", DATA_DIR, FIG_DIR)


if __name__ == "__main__":
    main()
