"""超结(Superjunction) MOSFET 电荷平衡与硅极限突破仿真.

用交替 p/n 柱的电荷平衡模型计算超结的击穿电压与比导通电阻，
与常规功率 MOSFET 对比，量化超结如何突破传统硅极限 R_sp ∝ BV^2.5。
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


def sj_breakdown(n_col, w_col_cm, charge_balance=1.0):
    """超结击穿电压（电荷平衡时近似与掺杂无关）.

    理想超结: n 柱与 p 柱相互耗尽，纵向电场均匀，BV ≈ E_c * L_col（柱高）。
    电荷失衡度 charge_balance = Q_p/Q_n；失衡时残余电荷导致电场集中，BV 下降。
    """
    # 柱高由柱宽与掺杂决定：完全耗尽条件 L ≈ q N_D W / (eps E_c) * 系数
    l_col = EPS_SI * E_CRIT / (Q * n_col) * w_col_cm * 1e4  # 简化比例关系
    bv_ideal = E_CRIT * l_col
    # 失衡惩罚：偏离 1 越远，击穿下降
    penalty = 1.0 - min(abs(1.0 - charge_balance), 0.9)
    return bv_ideal * penalty


def sj_rsp(n_col, duty=0.5):
    """超结比导通电阻（仅 n 柱导电，占空比 duty）.

    R_sp = 1/(q mu N_D duty) * L_col，L_col 取实现目标 BV 所需的柱高。
    这里用柱高 L_col 作为参数直接计算（见 plot_sj_vs_conventional）。
    """
    return 1.0 / (Q * MU_N * n_col * duty)


def plot_charge_balance():
    """图1（自有改动）: 电荷失衡对击穿电压的影响."""
    imbalance = np.linspace(0.6, 1.4, 200)
    n_col = 1e16
    w_col = 2e-4  # 2 um 半柱宽
    bv = np.array([sj_breakdown(n_col, w_col, cb) for cb in imbalance])
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    ax.plot(imbalance, bv, color="#E45756", lw=2.0)
    ax.axvline(1.0, color="#54A24B", ls="--", lw=1.4, label="perfect balance")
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
    """图2（自有改动）: 柱宽高比对击穿电压的影响."""
    aspect = np.linspace(2, 30, 200)   # 柱高/柱宽
    n_col = 1e16
    w_col = 2e-4
    # BV 正比于柱高，柱高 = aspect * 2*w_col
    bv = E_CRIT * (aspect * 2 * w_col)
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

    # 超结: 假设柱高随 BV 线性增长 L = BV/E_c，n 柱掺杂固定 1e16（远高常规所需）
    n_col = 1e16
    l_col = bv / E_CRIT
    rsp_sj = l_col / (Q * MU_N * n_col * 0.5)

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

    ratio = rsp_conv[30] / rsp_sj[30]
    return bv, rsp_conv, rsp_sj, ratio


def plot_doping_scan():
    """图4（自有改动）: 柱掺杂对 R_sp 与 BV 的影响."""
    nd = np.logspace(15, 17, 100)
    w_col = 2e-4
    bv = np.array([sj_breakdown(n, w_col, 1.0) for n in nd])
    rsp = 1.0 / (Q * MU_N * nd * 0.5) * 1e-4  # 归一化展示
    fig, ax1 = plt.subplots(figsize=(7.6, 4.8))
    ax1.loglog(nd, bv, color="#4C78A8", lw=1.9, label="BV")
    ax1.set_xlabel("column doping N (cm^-3)")
    ax1.set_ylabel("BV (V)", color="#4C78A8")
    ax2 = ax1.twinx()
    ax2.loglog(nd, rsp, color="#E45756", lw=1.9, label="R_sp (arb.)")
    ax2.set_ylabel("R_sp (normalized)", color="#E45756")
    ax1.set_title("Superjunction doping trade-off")
    ax1.grid(alpha=0.3, which="both")
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig4_doping_scan.png", dpi=160)
    plt.close(fig)
    return nd, bv, rsp


def main():
    imb, bv_imb = plot_charge_balance()
    asp, bv_asp = plot_aspect_ratio()
    bv, rsp_conv, rsp_sj_curve, ratio = plot_silicon_limit_break()
    nd, bv_dope, rsp_dope = plot_doping_scan()

    bv_target = 600.0
    rsp_c = conventional_rsp(bv_target)
    l_target = bv_target / E_CRIT
    rsp_sj = l_target / (Q * MU_N * 1e16 * 0.5)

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
    print(f"@600V 常规 R_sp   = {rsp_c:.6e} Ohm*cm^2")
    print(f"@600V 超结 R_sp   = {rsp_sj:.6e} Ohm*cm^2")
    print(f"改善倍数         = {rsp_c/rsp_sj:.2f}x")
    print(f"电荷平衡@1.0 BV  = {sj_breakdown(1e16, 2e-4, 1.0):.1f} V")
    print("输出:", DATA_DIR, FIG_DIR)


if __name__ == "__main__":
    main()
