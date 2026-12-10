"""N 沟道增强型功率 MOSFET 特性仿真（标准平方律模型 + 硅极限）.

基于半导体器件物理的标准 MOSFET 平方律模型（教材通式），用 NumPy 实现
输出特性、转移特性、阈值电压提取、导通电阻与击穿电压，并加入自有改动：
栅氧厚度 / 沟道宽长比 / 漂移区掺杂的参数扫描与硅极限权衡曲线。

模型为教学级长沟道平方律，忽略 short-channel、速度饱和与自热效应——
这些边界在 README 中明确标注。

依赖: numpy, scipy, matplotlib
运行: python power_mosfet_sim.py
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

# 物理常数
Q = 1.602176634e-19
EPS0 = 8.8541878128e-14      # F/cm
EPS_SI = 11.7 * EPS0
EPS_OX = 3.9 * EPS0
NI = 1.0e10                  # cm^-3, 300 K
VT = 0.025852                # V, 300 K
MU_N = 500.0                 # cm^2/(V*s), 反型层电子迁移率
E_CRIT = 3.0e5               # V/cm, 硅临界击穿电场

# 基准器件参数（教学示意，非具体商用型号）
TOX = 100e-7                 # 栅氧厚度 100 nm = 1e-5 cm
NA = 1.0e16                  # p 型衬底掺杂 cm^-3
W_OVER_L = 1.0e4             # 沟道宽长比
V_FB = -0.5                  # 平带电压 V
LAMBDA = 0.02                # 沟道长度调制系数 V^-1
N_DRIFT = 5.0e14             # n 型漂移区掺杂 cm^-3（对应 ~600 V 等级）
AREA = 0.25                  # 芯片有源面积 cm^2 (5mm x 5mm)


def phi_f(NA_sub=NA):
    """费米势 phi_F = V_T ln(N_A / n_i)."""
    return VT * math.log(NA_sub / NI)


def threshold_voltage(tox=TOX, NA_sub=NA, vfb=V_FB):
    """增强型 NMOS 阈值电压: V_TH = V_FB + 2*phi_F + sqrt(4 eps_si q N_A phi_F)/C_ox."""
    cox = EPS_OX / tox
    phif = phi_f(NA_sub)
    return vfb + 2 * phif + math.sqrt(4 * EPS_SI * Q * NA_sub * phif) / cox


def drain_current(vgs, vds, vth, k, lam=LAMBDA):
    """长沟道平方律输出特性（含沟道长度调制）.

    k = mu_n C_ox (W/L)；线性区 V_DS < V_GS - V_TH，否则饱和区。
    """
    vgs = np.asarray(vgs, dtype=float)
    vds = np.asarray(vds, dtype=float)
    vov = vgs - vth
    idlin = k * ((vov * vds) - (vds ** 2) / 2) * (1 + lam * vds)
    idsat = 0.5 * k * vov ** 2 * (1 + lam * vds)
    return np.where(vov <= 0, 0.0, np.where(vds < vov, idlin, idsat))


def extract_vth_linear(id_arr, vgs_arr):
    """线性外推法提取阈值电压：饱和区 sqrt(I_D) 对 V_GS 拟合的横轴截距."""
    mask = (vgs_arr > 3.0) & (vgs_arr < 8.0)
    slope, intercept = np.polyfit(vgs_arr[mask], np.sqrt(id_arr[mask]), 1)
    return -intercept / slope


def breakdown_voltage(n_drift=N_DRIFT):
    """单边突变结理想雪崩击穿: BV = eps_si E_crit^2 / (2 q N_D)."""
    return EPS_SI * E_CRIT ** 2 / (2 * Q * n_drift)


def depletion_width_at_breakdown(n_drift):
    """击穿时漂移区耗尽宽度: W_B = eps_si E_crit / (q N_D) [cm]."""
    return EPS_SI * E_CRIT / (Q * n_drift)


def r_on_specific(n_drift=N_DRIFT, mu=MU_N):
    """漂移区比导通电阻: R_sp = W_B / (q mu_n N_D) [Ohm*cm^2].

    漂移区厚度取击穿所需的最小耗尽宽度 W_B，此时 R_sp 恰好落在理想硅极限上，
    与 silicon_limit() 自洽（这一自洽关系作为项目不变量自检）。
    """
    wb = depletion_width_at_breakdown(n_drift)
    return wb / (Q * mu * n_drift)


def silicon_limit(bv, mu=MU_N):
    """理想硅极限: R_sp,min = 4 BV^2 / (eps_si mu_n E_crit^3)."""
    return 4 * bv ** 2 / (EPS_SI * mu * E_CRIT ** 3)


def avalanche_current(vds, bv, ileak=1e-12, n=4.0):
    """雪崩倍增经验模型: I = I_leak / (1 - (V_DS/BV)^n)."""
    ratio = np.clip(np.asarray(vds, dtype=float) / bv, 0, 0.999999)
    return ileak / (1 - ratio ** n)


def plot_output_characteristics(vth, k):
    """图1: 输出特性 I_D-V_DS."""
    vds = np.linspace(0, 20, 400)
    fig, ax = plt.subplots(figsize=(7.6, 5.2))
    for vgs in [3, 4, 5, 6, 8, 10]:
        ax.plot(vds, drain_current(vgs, vds, vth, k), lw=1.8, label=f"V_GS={vgs} V")
    ax.set_xlabel("V_DS (V)")
    ax.set_ylabel("I_D (A)")
    ax.set_title("Output characteristics (V_TH extracted, lambda modulation)")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_output_characteristics.png", dpi=160)
    plt.close(fig)


def plot_transfer_and_vth(vth, k):
    """图2: 转移特性与线性外推法阈值提取."""
    vgs = np.linspace(0, 10, 500)
    ids = drain_current(vgs, 10.0, vth, k)
    vth_fit = extract_vth_linear(ids, vgs)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.6))
    ax1.plot(vgs, ids, color="#4C78A8", lw=1.8)
    ax1.set_xlabel("V_GS (V)")
    ax1.set_ylabel("I_D (A) at V_DS=10 V")
    ax1.set_title("Transfer characteristic")
    ax1.grid(alpha=0.3)

    mask = (vgs > 3) & (vgs < 8)
    slope, intercept = np.polyfit(vgs[mask], np.sqrt(ids[mask]), 1)
    xx = np.linspace(2, 8, 100)
    ax2.plot(vgs, np.sqrt(np.maximum(ids, 0)), color="#4C78A8", lw=1.8, label="sqrt(I_D)")
    ax2.plot(xx, slope * xx + intercept, "--", color="#E45756", lw=1.5, label="linear fit")
    ax2.axvline(vth_fit, color="#F58518", lw=1.2, label=f"V_TH fit={vth_fit:.3f} V")
    ax2.set_xlabel("V_GS (V)")
    ax2.set_ylabel("sqrt(I_D)")
    ax2.set_title(f"V_TH extraction (formula={vth:.3f} V)")
    ax2.grid(alpha=0.3)
    ax2.legend(fontsize=9)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_transfer_vth.png", dpi=160)
    plt.close(fig)
    return vth_fit


def plot_breakdown(bv):
    """图3: 雪崩击穿特性."""
    vds = np.linspace(0, bv * 1.05, 800)
    ids = avalanche_current(vds, bv)
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    ax.semilogy(vds, ids, color="#E45756", lw=1.8)
    ax.axvline(bv, color="#F58518", ls="--", lw=1.2, label=f"BV_DSS={bv:.1f} V")
    ax.set_xlabel("V_DS (V)")
    ax.set_ylabel("I_D (A, log scale)")
    ax.set_title("Avalanche breakdown characteristic")
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_breakdown.png", dpi=160)
    plt.close(fig)


def plot_silicon_limit():
    """图4（自有改动）: 漂移掺杂扫描下的 BV-R_sp 硅极限权衡."""
    nd = np.logspace(13, 17, 60)
    bv = np.array([breakdown_voltage(n) for n in nd])
    rsp = np.array([r_on_specific(n) for n in nd])
    limit = silicon_limit(bv)

    fig, ax = plt.subplots(figsize=(7.6, 5.2))
    ax.loglog(bv, rsp, "-o", ms=3.5, color="#4C78A8", label="drift R_sp (this model)")
    ax.loglog(bv, limit, "--", color="#E45756", lw=1.8, label="ideal silicon limit")
    ax.set_xlabel("Breakdown voltage BV (V)")
    ax.set_ylabel("Specific on-resistance R_sp (Ohm*cm^2)")
    ax.set_title("Silicon limit: R_sp rises steeply with BV")
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig4_silicon_limit.png", dpi=160)
    plt.close(fig)

    with open(DATA_DIR / "silicon_limit.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["N_drift_cm-3", "BV_V", "R_sp_Ohm_cm2", "silicon_limit_Ohm_cm2"])
        for n, b, r, l in zip(nd, bv, rsp, limit):
            w.writerow([f"{n:.4e}", f"{b:.4f}", f"{r:.6e}", f"{l:.6e}"])
    return nd, bv, rsp, limit


def plot_tox_sweep():
    """图5（自有改动）: 栅氧厚度对阈值电压的影响."""
    tox_nm = np.linspace(20, 200, 100)
    vths = np.array([threshold_voltage(t * 1e-7) for t in tox_nm])
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    ax.plot(tox_nm, vths, color="#54A24B", lw=1.8)
    ax.axvline(TOX * 1e7, color="#F58518", ls="--", lw=1.2, label=f"baseline {TOX*1e7:.0f} nm")
    ax.set_xlabel("Gate oxide thickness (nm)")
    ax.set_ylabel("V_TH (V)")
    ax.set_title("V_TH vs gate oxide thickness (fixed doping)")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig5_tox_sweep.png", dpi=160)
    plt.close(fig)
    return tox_nm, vths


def main():
    k = MU_N * (EPS_OX / TOX) * W_OVER_L
    vth = threshold_voltage()
    bv = breakdown_voltage()
    rsp = r_on_specific()
    rds_on = rsp / AREA

    plot_output_characteristics(vth, k)
    vth_fit = plot_transfer_and_vth(vth, k)
    plot_breakdown(bv)
    nd, bv_arr, rsp_arr, limit_arr = plot_silicon_limit()
    tox_nm, vth_sweep = plot_tox_sweep()

    # 不变量自检
    inv = {
        "vth_formula_vs_extracted_rel_err": abs(vth - vth_fit) / vth,
        "rsp_vs_silicon_limit_rel_err": abs(rsp - silicon_limit(bv)) / silicon_limit(bv),
        "rds_on_from_rsp_Ohm": rds_on,
    }

    metrics = {
        "model": "long-channel square-law enhancement NMOS + avalanche + silicon limit",
        "reference": {
            "standard_mosfet_equations": "https://en.wikipedia.org/wiki/MOSFET",
            "note": "教材通式：线性/饱和区平方律、体效应阈值、单边突变结雪崩击穿",
        },
        "baseline_device": {
            "tox_nm": TOX * 1e7,
            "NA_cm-3": NA,
            "W_over_L": W_OVER_L,
            "N_drift_cm-3": N_DRIFT,
            "W_B_um": depletion_width_at_breakdown(N_DRIFT) * 1e4,
        },
        "extracted": {
            "V_TH_formula_V": round(vth, 6),
            "V_TH_linear_extracted_V": round(float(vth_fit), 6),
            "k_muCoxWoverL_A_per_V2": round(k, 6),
            "BV_DSS_V": round(bv, 3),
            "R_sp_Ohm_cm2": float(f"{rsp:.6e}"),
            "R_DS_on_Ohm": round(rds_on, 6),
        },
        "invariants": {key: float(f"{val:.6e}") for key, val in inv.items()},
        "my_modifications": {
            "N_drift_sweep_cm-3": [float(nd[0]), float(nd[-1])],
            "BV_range_V": [round(float(bv_arr[-1]), 3), round(float(bv_arr[0]), 3)],
            "tox_sweep_nm": [float(tox_nm[0]), float(tox_nm[-1])],
        },
    }
    with open(DATA_DIR / "metrics.json", "w", encoding="utf-8") as f:
        json.dump(metrics, f, indent=2, ensure_ascii=False)

    with open(DATA_DIR / "transfer_characteristics.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["V_GS_V", "I_D_A_at_VDS10"])
        vgs = np.linspace(0, 10, 500)
        ids = drain_current(vgs, 10.0, vth, k)
        for v, i in zip(vgs, ids):
            w.writerow([f"{v:.4f}", f"{i:.6e}"])

    print("=== 基准器件提取结果 ===")
    print(f"V_TH(公式)      = {vth:.4f} V")
    print(f"V_TH(线性外推)  = {vth_fit:.4f} V")
    print(f"BV_DSS          = {bv:.2f} V")
    print(f"R_sp            = {rsp:.6e} Ohm*cm^2")
    print(f"R_DS(on)        = {rds_on*1000:.2f} mOhm")
    print("=== 自检 ===")
    print(f"V_TH 公式 vs 外推相对误差 = {inv['vth_formula_vs_extracted_rel_err']:.3e}")
    print(f"R_sp vs 硅极限相对误差    = {inv['rsp_vs_silicon_limit_rel_err']:.3e}")
    print("输出目录:", DATA_DIR, FIG_DIR)


if __name__ == "__main__":
    main()
