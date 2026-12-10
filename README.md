# Semiconductor Device Simulations

功率半导体器件与 PN 结特性的 Python 仿真项目集。面向功率半导体器件研发岗位的作品集，
每个项目均包含可运行代码、图表、原始数据与验证指标。

## 项目列表

| 项目 | 核心内容 | 关键结果 |
|---|---|---|
| [功率 MOSFET 特性仿真](power-mosfet-simulation/) | 平方律输出/转移特性、雪崩击穿、硅极限 | V_TH 1.624 V，BV_DSS 582 V，R_DS(on) 387 mΩ |
| [一维 PN 结耗尽层与电场仿真](pn-junction-simulation/) | 耗尽近似解析解 + 泊松方程有限差分 | W 0.332 μm，E_max 4.66×10⁴ V/cm，FD 误差 5.3×10⁻⁴ V |

## 快速运行

```bash
pip install numpy scipy matplotlib
cd power-mosfet-simulation && python power_mosfet_sim.py
cd pn-junction-simulation && python pn_junction_sim.py
```

脚本会重新生成 `figures/` 下的图表与 `data/` 下的数据文件。

## 方法说明与边界

两个项目均基于教科书标准模型（长沟道平方律、耗尽近似、单边突变结雪崩判据、理想硅极限），
在公开教程基础上加入参数扫描与不变量自检作为自有改动。模型为教学级实现，
未涵盖短沟道效应、速度饱和、自热效应与二维结构，具体边界见各项目 README。

## 目录结构

```
semiconductor-device-simulations/
├── power-mosfet-simulation/
│   ├── power_mosfet_sim.py
│   ├── README.md
│   ├── figures/          # 5 张特性曲线
│   └── data/             # CSV + metrics.json
└── pn-junction-simulation/
    ├── pn_junction_sim.py
    ├── README.md
    ├── resume_bullet.md
    ├── figures/          # 3 张特性曲线
    └── data/             # CSV + metrics.json
```
