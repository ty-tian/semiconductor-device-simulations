# Semiconductor Device Simulations

功率半导体器件与 PN 结特性的 Python 仿真项目集。面向功率半导体器件研发岗位的作品集，
沿"传统硅器件 → 先进结构 → 宽禁带材料"的技术演进线组织，
每个项目均包含可运行代码、图表、原始数据与验证指标。

## 项目列表

### 基础器件与结构

| 项目 | 核心内容 | 关键结果 |
|---|---|---|
| [一维 PN 结耗尽层与电场仿真](pn-junction-simulation/) | 耗尽近似解析解 + 泊松方程有限差分 | W 0.332 μm，E_max 4.66×10⁴ V/cm，FD 误差 5.3×10⁻⁴ V |
| [N 沟道功率 MOSFET 特性仿真](power-mosfet-simulation/) | 平方律输出/转移特性、雪崩击穿、硅极限 | V_TH 1.624 V，BV_DSS 582 V，R_DS(on) 387 mΩ |
| [超结 MOSFET 电荷平衡仿真](superjunction-mosfet/) | 电荷平衡、硅极限突破、失衡惩罚 | 600 V 下 R_sp 比常规低 20.6× |

### 宽禁带器件

| 项目 | 核心内容 | 关键结果 |
|---|---|---|
| [4H-SiC 肖特基二极管仿真](sic-schottky-diode/) | 热电子发射、镜像力势垒降低、Richardson 提取 | Φ_B 1.074 eV，SiC/Si 击穿比 57.6× |
| [AlGaN/GaN HEMT 2DEG 仿真](gan-hemt-2deg/) | 自发/压电极化、2DEG 密度、栅控与阈值 | n_s 1.5×10¹³ cm⁻²，V_TH −7.5 V |

## 快速运行

```bash
pip install numpy scipy matplotlib
cd pn-junction-simulation && python pn_junction_sim.py
cd power-mosfet-simulation && python power_mosfet_sim.py
cd superjunction-mosfet && python superjunction_sim.py
cd sic-schottky-diode && python sic_sbd_sim.py
cd gan-hemt-2deg && python gan_hemt_sim.py
```

每个脚本会重新生成各自 `figures/` 下的图表与 `data/` 下的数据文件。

## 方法说明与边界

所有项目基于教科书标准模型（耗尽近似、长沟道平方律、热电子发射、
Ambacher 极化模型、Baliga 超结理论、理想硅极限），在公开资料基础上
加入参数扫描与不变量自检作为自有改动。模型为教学级实现，
未涵盖短沟道效应、速度饱和、自热效应与二维场分布，具体边界见各项目 README。

## 目录结构

```
semiconductor-device-simulations/
├── pn-junction-simulation/      # 基础：耗尽近似 + 泊松有限差分
├── power-mosfet-simulation/     # 基础：硅 MOSFET + 硅极限
├── superjunction-mosfet/        # 先进结构：电荷平衡突破硅极限
├── sic-schottky-diode/          # 宽禁带：SiC SBD + 势垒提取
└── gan-hemt-2deg/               # 宽禁带：GaN HEMT 极化与 2DEG
```
