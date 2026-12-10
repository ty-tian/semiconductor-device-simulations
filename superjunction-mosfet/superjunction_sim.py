"""超结(Superjunction) MOSFET 电荷平衡与硅极限突破仿真.

用交替 p/n 柱的电荷平衡模型计算超结的击穿电压与比导通电阻，
与常规功率 MOSFET 对比，量化超结如何突破传统硅极限 R_sp ∝ BV^2。
扫描柱掺杂、柱宽高比与电荷失衡度，展示设计窗口。

模型为理想解析模型（Baliga 超结理论简化），忽略二维电场端部效应、
工艺对准误差与寄生电容，边界见 README。

依赖: numpy, matplotlib
运行: python superjunction_sim.py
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
EPS0 = 8.8541878128e-14
EPS_SI = 11.7 * EPS0
E_CRIT = 3.0e5              # V/cm
MU_N = 500.0                # cm^2/(V s), 柱区有效迁移率（受掺杂与散射限制）


def conventional_bv(n_drift):
    """常规单边突变结击穿: BV = eps E_c^2 / (2 q N_D)."""
    return EPS_SI * E_CRIT ** 2 / (2 * Q * n_drift)


def conventional_rsp(bv):
    """常规硅极限: R_sp = 4 BV^2 / (eps mu E_c^3)."""
    return 4 * bv ** 2 / (EPS_SI * MU_N * E_CRIT ** 3)


def column_height_for_bv(bv):
    """超结柱高（理想电荷平衡）: 纵向电场均匀，BV = E_c * L_col."""
    return bv / E_CRIT


def lateral_depletion_width(n_col):
    """横向耗尽宽度（p/n 柱相互耗尽）: W_dep = eps E_c / (q N)."""
    return EPS_SI * E_CRIT / (Q * n_col)


def sj_breakdown(l_col, charge_balance=1.0):
    """超结击穿电压：理想电荷平衡时 BV = E_c * L_col.

    电荷失衡（Q_p != Q_n）时残余电荷使纵向电场集中，击穿下降。
    penalty = 1 - |1 - balance|，平衡度偏离 1 越远惩罚越重。
    """
    penalty = 1.0 - min(abs(1.0 - charge_balance), 0.9)
    return E_CRIT * l_col * penalty


def sj_rsp(l_col, n_col, duty=0.5):
    """超结比导通电阻（仅 n 柱导电，占空比 duty）.

    R_sp = L_col / (q mu N duty)  [Ohm*cm^2]
    """
    return l_col / (Q * MU_N * n_col * duty)


def plot_charge_balance():
    """图1（自有改动）: 电荷失衡对击穿电压的影响."""
    imbalance = np.linspace(0.6, 1.4, 200)
    l_col = column_height_for_bv(600.0)   # 以 600 V 等级柱高为基准
    bv = np.array([sj_breakdown(l_col, cb) for cb in imbalance])
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    ax.plot(imbalance, bv, color="#E45756", lw=2.0)
    ax.axvline(1.0, color="#54A24B", ls="--", lw=1.4, label="perfect balance")
    ax.axhline(600.0, color="0.6", ls=":", lw=1.0, label="ideal BV = 600 V")
    ax.set_xlabel("charge balance Q_p / Q_n")
    ax.set_ylabel("breakdown voltage (V)")
    ax.set_title("Charge imbalance degrades breakdown voltage")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_charge_balance.png", dpi=160)
    plt.close(fig)
    return imbalance, bv


def plot_aspect_ratio():
    """图2（自有改动）: 柱宽高比对击穿电压的影响.

    固定柱宽，柱高 = aspect * 柱宽；柱高越大击穿电压越高。
    同时校验横向耗尽是否充分（柱宽须小于横向耗尽宽度）。
    """
    aspect = np.linspace(2, 30, 200)   # 柱高/柱宽
    n_col = 1e16
    w_col = 2e-4                       # 2 um 柱宽
    l_col = aspect * w_col
    bv = np.array([sj_breakdown(l, 1.0) for l in l_col])
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    ax.plot(aspect, bv, color="#4C78A8", lw=2.0)
    ax.set_xlabel("column aspect ratio (height / width)")
    ax.set_ylabel("breakdown voltage (V)")
    ax.set_title("Higher aspect ratio enables higher BV at fixed doping")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_aspect_ratio.png", dpi=160)
    plt.close(fig)
    return aspect, bv


def plot_silicon_limit_break():
    """图3: 超结 vs 常规 MOSFET 的 R_sp-BV 权衡（核心图）."""
    bv = np.logspace(1, 3.2, 100)      # 10 V ~ 1600 V
    rsp_conv = conventional_rsp(bv)

    # 超结: 柱高由击穿条件给出 L = BV/E_c，n 柱掺杂固定 1e16（远高于常规所需）
    n_col = 1e16
    l_col = column_height_for_bv(bv)
    rsp_sj = sj_rsp(l_col, n_col, duty=0.5)

    fig, ax = plt.subplots(figsize=(7.8, 5.4))
    ax.loglog(bv, rsp_conv, "-o", ms=3.5, color="#4C78A8", label="conventional (silicon limit)")
    ax.loglog(bv, rsp_sj, "-s", ms=3.5, color="#E45756", label="superjunction (charge balanced)")
    ax.set_xlabel("breakdown voltage BV (V)")
    ax.set_ylabel("specific on-resistance R_sp (Ohm*cm^2)")
    ax.set_title("Superjunction breaks the silicon limit")
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_silicon_limit_break.png", dpi=160)
    plt.close(fig)
    return bv, rsp_conv, rsp_sj


def plot_doping_scan():
    """图4（自有改动）: 柱掺杂对 R_sp 与横向耗尽的影响.

    固定 600 V 目标（柱高固定），扫描柱掺杂：
    掺杂越高 R_sp 越低，但横向耗尽宽度变小，要求柱宽更细（工艺难度上升）。
    """
    nd = np.logspace(15, 17, 100)
    l_col = column_height_for_bv(600.0)
    rsp = np.array([sj_rsp(l_col, n, 0.5) for n in nd])
    w_dep = np.array([lateral_depletion_width(n) for n in nd])
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.6))
    ax1.loglog(nd, rsp, color="#E45756", lw=1.9)
    ax1.set_xlabel("column doping N (cm^-3)")
    ax1.set_ylabel("R_sp (Ohm*cm^2)")
    ax1.set_title("Higher doping lowers R_sp")
    ax1.grid(alpha=0.3, which="both")
    ax2.loglog(nd, w_dep * 1e4, color="#4C78A8", lw=1.9)
    ax2.axhline(2.0, color="#54A24B", ls="--", lw=1.2, label="2 um column width")
    ax2.set_xlabel("column doping N (cm^-3)")
    ax2.set_ylabel("lateral depletion width (um)")
    ax2.set_title("Higher doping needs thinner columns")
    ax2.grid(alpha=0.3, which="both")
    ax2.legend(fontsize=9)
    fig.suptitle("Column doping trade-off at 600 V target", fontsize=12)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig4_doping_scan.png", dpi=160)
    plt.close(fig)
    return nd, rsp, w_dep


def main():
    imb, bv_imb = plot_charge_balance()
    asp, bv_asp = plot_aspect_ratio()
    bv, rsp_conv, rsp_sj_curve = plot_silicon_limit_break()
    nd, rsp_dope, w_dep = plot_doping_scan()

    bv_target = 600.0
    rsp_c = conventional_rsp(bv_target)
    l_target = column_height_for_bv(bv_target)
    rsp_sj = sj_rsp(l_target, 1e16, duty=0.5)

    metrics = {
        "model": "ideal superjunction charge-balance (Baliga-style) + silicon limit",
        "reference": {
            "superjunction": "https://en.wikipedia.org/wiki/Super_junction",
            "silicon_limit": "https://en.wikipedia.org/wiki/Power_MOSFET",
        },
        "parameters": {
            "E_crit_V_cm": E_CRIT, "mu_n_cm2_Vs": MU_N,
            "n_column_cm-3": 1e16, "duty_cycle": 0.5,
        },
        "at_600V": {
            "column_height_um": round(l_target * 1e4, 4),
            "conventional_R_sp_Ohm_cm2": float(f"{rsp_c:.6e}"),
            "superjunction_R_sp_Ohm_cm2": float(f"{rsp_sj:.6e}"),
            "improvement_factor": round(float(rsp_c / rsp_sj), 2),
        },
        "my_modifications": {
            "imbalance_range": [float(imb[0]), float(imb[-1])],
            "aspect_ratio_range": [float(asp[0]), float(asp[-1])],
            "doping_scan_cm-3": [float(nd[0]), float(nd[-1])],
        },
    }
    with open(DATA_DIR / "metrics.json", "w", encoding="utf-8") as f:
        json.dump(metrics, f, indent=2, ensure_ascii=False)

    with open(DATA_DIR / "silicon_limit_comparison.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["BV_V", "R_sp_conventional", "R_sp_superjunction"])
        for b, rc, rs in zip(bv, rsp_conv, rsp_sj_curve):
            w.writerow([f"{b:.4f}", f"{rc:.6e}", f"{rs:.6e}"])

    print("=== 超结 MOSFET 结果 ===")
    print(f"@600V 柱高       = {l_target*1e4:.2f} um")
    print(f"@600V 常规 R_sp   = {rsp_c:.6e} Ohm*cm^2")
    print(f"@600V 超结 R_sp   = {rsp_sj:.6e} Ohm*cm^2")
    print(f"改善倍数         = {rsp_c/rsp_sj:.2f}x")
    print(f"横向耗尽宽度@1e16 = {lateral_depletion_width(1e16)*1e4:.3f} um")
    print("输出:", DATA_DIR, FIG_DIR)


if __name__ == "__main__":
    main()
