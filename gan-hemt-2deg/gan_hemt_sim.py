"""AlGaN/GaN HEMT 二维电子气(2DEG)面密度与阈值电压仿真.

基于异质结极化模型：自发极化 + 压电极化共同决定界面极化电荷，
进而决定 2DEG 面密度；扫描 Al 组分与 AlGaN 势垒厚度，
用线性外推提取阈值电压。这是 GaN 功率器件的物理核心。

模型为解析近似（Ambacher 极化模型简化），忽略二维泊松自洽与量子阱离散能级，
边界见 README。

依赖: numpy, matplotlib
运行: python gan_hemt_sim.py
"""

import csv
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
FIG_DIR = ROOT / "figures"
DATA_DIR = ROOT / "data"
FIG_DIR.mkdir(exist_ok=True)
DATA_DIR.mkdir(exist_ok=True)

Q = 1.602176634e-19
EPS0 = 8.8541878128e-14   # F/cm
EPS_GA_N = 9.0 * EPS0     # 简化取 9

# 晶格常数 (Å)
A_GAN = 3.189
A_ALN = 3.112

# 自发极化 (C/m^2)，线性插值
P_SP_GAN = -0.034
P_SP_ALN = -0.090

# 压电常数 (C/m^2) 与弹性常数 (GPa)
E31 = -0.58
E33 = 1.55
C13 = 108.0
C33 = 373.0

PHI_B = 1.10               # eV, 栅肖特基势垒高度
D_E_C = 0.30               # eV, AlGaN/GaN 导带偏移（x=0.25 近似）


def algan_lattice(x):
    return A_GAN * (1 - x) + A_ALN * x


def spontaneous_polarization(x):
    """AlGaN 自发极化，线性插值 (C/m^2)."""
    return x * P_SP_ALN + (1 - x) * P_SP_GAN


def piezoelectric_polarization(x):
    """(0001) 面双轴应变下的压电极化 (C/m^2)."""
    a = algan_lattice(x)
    eps_xx = (A_GAN - a) / a
    p_pz = 2 * eps_xx * (E31 - E33 * C13 / C33)
    return p_pz


def polarization_charge(x):
    """界面极化面电荷密度 sigma = P_GaN - P_AlGaN (C/m^2)."""
    p_algan = spontaneous_polarization(x) + piezoelectric_polarization(x)
    return P_SP_GAN - p_algan


def sheet_density(x, d_alm, vg=0.0, phi_b=PHI_B):
    """2DEG 面密度 (cm^-2).

    n_s = sigma/q - (eps/d)(phi_b - dE_c - V_g)/q
    极化电荷越大、势垒越厚，2DEG 密度越高；栅压正偏增大密度。
    """
    if d_alm <= 0:
        raise ValueError("Barrier thickness must be positive")
    sigma = polarization_charge(x)              # C/m^2
    eps = EPS_GA_N * 1e2                        # F/m (从 F/cm 换算)
    d_m = d_alm * 1e-9                          # nm -> m
    # 栅控项：耗尽电场对应的电荷
    v_gate_term = eps * (phi_b - D_E_C - vg) / (d_m * Q)
    ns_m2 = sigma / Q - v_gate_term
    return max(ns_m2, 0.0) / 1e4                # m^-2 -> cm^-2


def threshold_voltage(x, d_alm):
    """阈值电压: n_s = 0 时的栅压, V_TH = (phi_b - dE_c) - sigma*d/eps."""
    if d_alm <= 0:
        raise ValueError("Barrier thickness must be positive")
    sigma = polarization_charge(x)
    eps = EPS_GA_N * 1e2
    d_m = d_alm * 1e-9
    return (PHI_B - D_E_C) - sigma * d_m / eps


def plot_polarization_vs_x():
    """图1: 极化电荷随 Al 组分变化."""
    x = np.linspace(0, 0.4, 100)
    psp = np.array([spontaneous_polarization(xi) for xi in x])
    ppz = np.array([piezoelectric_polarization(xi) for xi in x])
    sigma = psp + ppz
    fig, ax = plt.subplots(figsize=(7.6, 5.0))
    ax.plot(x, psp, label="spontaneous P_sp", lw=1.8, color="#4C78A8")
    ax.plot(x, ppz, label="piezoelectric P_pz", lw=1.8, color="#54A24B")
    ax.plot(x, sigma, label="total AlGaN P", lw=2.0, color="#E45756")
    ax.set_xlabel("Al fraction x")
    ax.set_ylabel("polarization (C/m^2)")
    ax.set_title("Spontaneous + piezoelectric polarization in AlGaN")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_polarization.png", dpi=160)
    plt.close(fig)
    return x, sigma


def plot_2deg_vs_x():
    """图2: 2DEG 密度随 Al 组分变化."""
    x = np.linspace(0.05, 0.4, 100)
    ns = np.array([sheet_density(xi, 25.0) for xi in x])
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    ax.plot(x, ns / 1e13, lw=2.0, color="#E45756")
    ax.axvline(0.25, color="#F58518", ls="--", lw=1.2, label="x=0.25 baseline")
    ax.set_xlabel("Al fraction x")
    ax.set_ylabel("2DEG density (10^13 cm^-2)")
    ax.set_title("2DEG sheet density vs Al fraction (barrier=25 nm)")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_2deg_vs_alfraction.png", dpi=160)
    plt.close(fig)
    return x, ns


def plot_vth_vs_thickness():
    """图3: 阈值电压随势垒厚度变化."""
    d = np.linspace(10, 40, 100)
    vth = np.array([threshold_voltage(0.25, di) for di in d])
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    ax.plot(d, vth, lw=2.0, color="#4C78A8")
    ax.axhline(0, color="0.5", lw=0.8)
    ax.set_xlabel("AlGaN barrier thickness (nm)")
    ax.set_ylabel("threshold voltage V_TH (V)")
    ax.set_title("V_TH vs barrier thickness (x=0.25)")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_vth_vs_thickness.png", dpi=160)
    plt.close(fig)
    return d, vth


def plot_gate_control():
    """图4: 2DEG 密度随栅压变化（两种铝组分）.
    
    负栅压耗尽 2DEG，正栅压增强；V_TH 由零面密度条件给出。
    """
    vg = np.linspace(-6, 2, 200)
    ns_x025 = np.array([sheet_density(0.25, 25.0, v) for v in vg])
    ns_x010 = np.array([sheet_density(0.10, 25.0, v) for v in vg])
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    ax.plot(vg, ns_x025 / 1e13, lw=1.9, color="#E45756", label="x=0.25")
    ax.plot(vg, ns_x010 / 1e13, lw=1.9, color="#4C78A8", label="x=0.10")
    ax.axhline(0, color="0.5", lw=0.8)
    ax.set_xlabel("gate voltage V_G (V)")
    ax.set_ylabel("2DEG density (10^13 cm^-2)")
    ax.set_title("Gate control of 2DEG (depletion-mode behavior)")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig4_gate_control.png", dpi=160)
    plt.close(fig)
    return vg, ns_x025


def main():
    x_arr, sigma_arr = plot_polarization_vs_x()
    x2, ns_x = plot_2deg_vs_x()
    d_arr, vth_arr = plot_vth_vs_thickness()
    vg, ns_vg = plot_gate_control()

    ns_baseline = sheet_density(0.25, 25.0)
    vth_baseline = threshold_voltage(0.25, 25.0)

    inv = {
        "sheet_density_cm-2": ns_baseline,
        "threshold_voltage_V": vth_baseline,
        "polarization_charge_C_m2": polarization_charge(0.25),
        "ns_typical_range_cm-2": [1e12, 2e13],
    }

    metrics = {
        "model": "Ambacher-style polarization model (simplified), analytic 2DEG",
        "reference": {
            "polarization_model": "https://en.wikipedia.org/wiki/High_electron_mobility_transistor",
            "gan_material": "https://en.wikipedia.org/wiki/Gallium_nitride",
        },
        "parameters": {
            "phi_b_eV": PHI_B, "delta_Ec_eV": D_E_C,
            "x_baseline": 0.25, "barrier_nm": 25.0,
        },
        "extracted": {
            "P_sp_AlGaN_x0.25_C_m2": round(float(spontaneous_polarization(0.25)), 6),
            "P_pz_AlGaN_x0.25_C_m2": round(float(piezoelectric_polarization(0.25)), 6),
            "sigma_pol_C_m2": round(float(polarization_charge(0.25)), 6),
            "n_s_x0.25_25nm_cm-2": float(f"{ns_baseline:.6e}"),
            "V_TH_x0.25_25nm_V": round(float(vth_baseline), 6),
        },
        "invariants": {k: (float(f"{v:.6e}") if isinstance(v, float) else v)
                       for k, v in inv.items()},
        "sweep_parameters": {
            "Al_fraction_range": [float(x_arr[0]), float(x_arr[-1])],
            "barrier_thickness_range_nm": [float(d_arr[0]), float(d_arr[-1])],
        },
    }
    with open(DATA_DIR / "metrics.json", "w", encoding="utf-8") as f:
        json.dump(metrics, f, indent=2, ensure_ascii=False)

    with open(DATA_DIR / "2deg_vs_alfraction.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["Al_fraction", "sigma_C_m2", "n_s_cm-2"])
        for xi, ns in zip(x2, ns_x):
            w.writerow([f"{xi:.4f}", f"{polarization_charge(xi):.6f}", f"{ns:.6e}"])

    print("=== GaN HEMT 2DEG 结果 ===")
    print(f"P_sp(Al0.25Ga0.75N) = {spontaneous_polarization(0.25):.4f} C/m^2")
    print(f"P_pz(Al0.25Ga0.75N) = {piezoelectric_polarization(0.25):.4f} C/m^2")
    print(f"界面极化电荷 sigma  = {polarization_charge(0.25):.4f} C/m^2")
    print(f"2DEG 面密度 @ x=0.25, 25nm = {ns_baseline:.3e} cm^-2")
    print(f"阈值电压 V_TH = {vth_baseline:.3f} V")
    print("输出:", DATA_DIR, FIG_DIR)


if __name__ == "__main__":
    main()
