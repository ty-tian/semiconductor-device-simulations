"""4H-SiC 肖特基势垒二极管(SBD)特性仿真：热电子发射 + 镜像力势垒降低 + 串联电阻.

基于热电子发射理论 I = A A** T^2 exp(-q Phi_B / kT)(exp(qV/nkT)-1)，
加入镜像力势垒降低(IMAGE-FORCE barrier lowering)与串联电阻自洽求解，
并做温度扫描与 Richardson 图势垒高度提取。对比 Si 与 4H-SiC 的临界电场。

模型为教学级一维解析模型，忽略隧穿、界面态与二维场分布，边界见 README。

依赖: numpy, scipy, matplotlib
运行: python sic_sbd_sim.py
"""

import csv
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parent
FIG_DIR = ROOT / "figures"
DATA_DIR = ROOT / "data"
FIG_DIR.mkdir(exist_ok=True)
DATA_DIR.mkdir(exist_ok=True)

Q = 1.602176634e-19
K_B = 1.380649e-23
EPS0 = 8.8541878128e-14      # F/cm
EPS_SIC = 9.7 * EPS0
AREA = 0.02                  # cm^2
A_STAR_SIC = 110.0           # A/(cm^2 K^2), 4H-SiC Richardson 常数
PHI_B = 1.10                 # eV, Ti/4H-SiC 势垒高度（n 型）
N_D = 1.0e16                 # cm^-3, 漂移区掺杂
N_C_SIC = 1.7e19             # cm^-3, 4H-SiC 导带有效态密度 (300 K)
R_S = 0.35                   # Ohm, 串联电阻（漂移区+欧姆接触）
T0 = 300.0                   # K


def builtin_potential(phi_b, temp):
    """肖特基结内建电势 V_bi = Phi_B - V_T ln(N_C/N_D)."""
    vt = K_B * temp / Q
    return phi_b - vt * math.log(N_C_SIC / N_D)


def thermionic_current(v, temp, phi_b=PHI_B, n_ideal=1.05, a_star=A_STAR_SIC):
    """热电子发射电流（含镜像力势垒降低），单位 A.

    镜像力势垒降低: dPhi = sqrt(q E_m / (4 pi eps_s)), E_m = sqrt(2q N_D (V_bi - V)/eps_s)
    """
    v = np.asarray(v, dtype=float)
    vt = K_B * temp / Q
    v_bi = builtin_potential(phi_b, temp)
    # 正向偏压超过 V_bi 后耗尽区消失，镜像力降低归零
    v_eff = np.maximum(v_bi - v, 0.0)
    e_max = np.sqrt(2 * Q * N_D * v_eff / EPS_SIC)
    # 镜像力势垒降低 (以 eV 计): sqrt(q E_m / (4 pi eps_s)) 的量纲就是伏特，数值等于 eV
    dphi = np.sqrt(Q * e_max / (4 * math.pi * EPS_SIC))
    phi_eff = np.maximum(phi_b - dphi, 0.01)
    js = a_star * temp ** 2 * np.exp(-phi_eff / vt)
    return AREA * js * (np.exp(np.clip(v / (n_ideal * vt), -500, 500)) - 1)


def solve_with_rs(v_app, temp, phi_b=PHI_B):
    """含串联电阻的自洽求解：V_j = V_app - I R_s."""
    v_app = np.asarray(v_app, dtype=float)
    out = np.zeros_like(v_app)
    for i, va in enumerate(v_app):
        if va <= 0:
            out[i] = thermionic_current(va, temp, phi_b)
            continue
        f = lambda vj: thermionic_current(vj, temp, phi_b) - (va - vj) / R_S
        try:
            vj = brentq(f, 0.0, va, xtol=1e-12)
        except ValueError:
            vj = va
        out[i] = (va - vj) / R_S
    return out


def richardson_extraction(temp_arr, v_forward=0.6):
    """Richardson 图: ln(J/T^2) vs 1/T 线性拟合提取势垒高度.

    热电子发射: I/(A A** T^2) = exp(-Phi_B/V_T)(exp(V/(n V_T))-1)
    取正向偏压使 exp(V/(n V_T)) >> 1，则 ln(I/(A A** T^2)) = -(Phi_B - V/n)/V_T
    slope = -(Phi_B - V/n) * Q / K_B，故 Phi_B = -slope*K_B/Q + V/n
    """
    inv_t = 1.0 / temp_arr
    currents = np.array([thermionic_current(v_forward, t) for t in temp_arr])
    y = np.log(currents / (AREA * A_STAR_SIC * temp_arr ** 2))
    slope, intercept = np.polyfit(inv_t, y, 1)
    phi_extracted = -slope * K_B / Q + v_forward / 1.05
    return inv_t, y, phi_extracted


def breakdown_field(material="SiC"):
    """临界击穿电场 (V/cm): Si 3e5, 4H-SiC 2.5e6."""
    return {"Si": 3.0e5, "SiC": 2.5e6}[material]


def theoretical_bv(material="SiC", n_drift=1.0e16):
    """理想击穿电压 BV = eps E_crit^2 / (2 q N_D)."""
    eps = EPS_SIC if material == "SiC" else 11.7 * EPS0
    return eps * breakdown_field(material) ** 2 / (2 * Q * n_drift)


def plot_iv_temperature():
    """图1: 不同温度下的正向 I-V（含串联电阻）."""
    v = np.linspace(0, 3.0, 300)
    fig, ax = plt.subplots(figsize=(7.6, 5.2))
    for t in [273, 300, 350, 400, 450]:
        i = solve_with_rs(v, t)
        ax.semilogy(v, np.maximum(i, 1e-15), lw=1.7, label=f"T={t} K")
    ax.set_xlabel("V_forward (V)")
    ax.set_ylabel("I (A, log scale)")
    ax.set_title("SiC SBD forward I-V vs temperature (with R_s)")
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_iv_temperature.png", dpi=160)
    plt.close(fig)


def plot_barrier_lowering():
    """图2: 镜像力势垒降低随偏压变化（反向偏压起主导）."""
    v = np.linspace(-10.0, builtin_potential(PHI_B, T0), 300)
    v_eff = np.maximum(builtin_potential(PHI_B, T0) - v, 0.0)
    e_max = np.sqrt(2 * Q * N_D * v_eff / EPS_SIC)
    dphi = np.sqrt(Q * e_max / (4 * math.pi * EPS_SIC))
    dphi_zero = float(np.interp(0.0, v, dphi))
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    ax.plot(v, dphi * 1000, color="#E45756", lw=1.8)
    ax.axvline(0.0, color="0.5", ls="--", lw=0.9)
    ax.plot([0.0], [dphi_zero * 1000], "o", color="#4C78A8", ms=5,
            label=f"zero bias: {dphi_zero*1000:.1f} meV")
    ax.set_xlabel("Applied bias V (V), negative = reverse")
    ax.set_ylabel("barrier lowering (meV)")
    ax.set_title("Image-force barrier lowering vs bias")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_barrier_lowering.png", dpi=160)
    plt.close(fig)
    return dphi_zero


def plot_richardson():
    """图3（自有改动）: Richardson 图与势垒提取."""
    temps = np.linspace(280, 450, 60)
    inv_t, y, phi_ext = richardson_extraction(temps)
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    ax.plot(inv_t * 1000, y, "-o", ms=3.5, color="#4C78A8", label="simulation")
    slope, intercept = np.polyfit(inv_t, y, 1)
    ax.plot(inv_t * 1000, slope * inv_t + intercept, "--", color="#E45756",
            lw=1.6, label=f"fit: Phi_B={phi_ext:.3f} eV")
    ax.set_xlabel("1000/T (1/K)")
    ax.set_ylabel("ln(I / (A A** T^2))")
    ax.set_title("Richardson plot for barrier height extraction")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_richardson.png", dpi=160)
    plt.close(fig)
    return phi_ext


def plot_sic_vs_si():
    """图4（自有改动）: Si vs 4H-SiC 击穿电压对比."""
    nd = np.logspace(14, 17, 60)
    bv_si = np.array([theoretical_bv("Si", n) for n in nd])
    bv_sic = np.array([theoretical_bv("SiC", n) for n in nd])
    fig, ax = plt.subplots(figsize=(7.6, 5.2))
    ax.loglog(nd, bv_si, "-o", ms=3.5, color="#4C78A8", label="Si (E_c=3e5 V/cm)")
    ax.loglog(nd, bv_sic, "-s", ms=3.5, color="#E45756", label="4H-SiC (E_c=2.5e6 V/cm)")
    ax.set_xlabel("Drift doping N_D (cm^-3)")
    ax.set_ylabel("Breakdown voltage (V)")
    ax.set_title("Wide bandgap advantage: SiC vs Si breakdown")
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig4_sic_vs_si.png", dpi=160)
    plt.close(fig)
    return bv_si, bv_sic


def main():
    dphi_max = plot_barrier_lowering()
    phi_ext = plot_richardson()
    plot_iv_temperature()
    bv_si, bv_sic = plot_sic_vs_si()
    bv_sic_at_nd = theoretical_bv("SiC", N_D)
    bv_si_at_nd = theoretical_bv("Si", N_D)

    inv = {
        "phi_extracted_vs_config_rel_err": abs(phi_ext - PHI_B) / PHI_B,
        "sic_si_breakdown_ratio": bv_sic_at_nd / bv_si_at_nd,
    }

    metrics = {
        "model": "thermionic emission + image-force lowering + series resistance",
        "reference": {
            "thermionic_emission": "https://en.wikipedia.org/wiki/Schottky_diode",
            "sic_properties": "https://en.wikipedia.org/wiki/Silicon_carbide",
        },
        "parameters": {
            "Phi_B_eV": PHI_B, "A_cm2": AREA, "A_star": A_STAR_SIC,
            "N_D_cm-3": N_D, "N_C_cm-3": N_C_SIC, "R_s_Ohm": R_S,
            "V_bi_300K_V": round(float(builtin_potential(PHI_B, T0)), 6),
        },
        "extracted": {
            "Phi_B_Richardson_eV": round(float(phi_ext), 6),
            "barrier_lowering_zero_bias_meV": round(float(dphi_max * 1000), 4),
            "BV_SiC_at_ND_V": round(bv_sic_at_nd, 2),
            "BV_Si_at_ND_V": round(bv_si_at_nd, 2),
        },
        "invariants": {k: float(f"{v:.6e}") for k, v in inv.items()},
        "my_modifications": {
            "temperature_range_K": [280, 450],
            "doping_comparison_range_cm-3": [1e14, 1e17],
        },
    }
    with open(DATA_DIR / "metrics.json", "w", encoding="utf-8") as f:
        json.dump(metrics, f, indent=2, ensure_ascii=False)

    with open(DATA_DIR / "iv_temperature.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["V_V", "I_300K_A", "I_400K_A"])
        v = np.linspace(0, 3.0, 100)
        i300 = solve_with_rs(v, 300.0)
        i400 = solve_with_rs(v, 400.0)
        for vv, i1, i2 in zip(v, i300, i400):
            w.writerow([f"{vv:.4f}", f"{i1:.6e}", f"{i2:.6e}"])

    print("=== SiC SBD 结果 ===")
    print(f"势垒高度(配置)   = {PHI_B:.4f} eV")
    print(f"势垒高度(Richardson 提取) = {phi_ext:.4f} eV")
    print(f"镜像力势垒降低@零偏 = {dphi_max*1000:.2f} meV")
    print(f"BV(SiC) @ N_D={N_D:.0e} = {bv_sic_at_nd:.1f} V")
    print(f"BV(Si)  @ 同掺杂   = {bv_si_at_nd:.1f} V")
    print(f"SiC/Si 击穿比      = {bv_sic_at_nd/bv_si_at_nd:.2f}x")
    print("输出:", DATA_DIR, FIG_DIR)


if __name__ == "__main__":
    main()
