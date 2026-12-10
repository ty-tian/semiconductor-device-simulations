# AlGaN/GaN HEMT 二维电子气（2DEG）仿真

宽禁带器件项目。基于异质结极化模型计算界面极化电荷与 2DEG 面密度，
扫描 Al 组分与势垒厚度，仿真栅控特性与阈值电压——这是 GaN 功率器件的物理核心。

## 一、来源与复现声明

- HEMT 基本结构与 2DEG 概念参考公开资料：
  https://en.wikipedia.org/wiki/High_electron_mobility_transistor
- GaN 材料特性参考：https://en.wikipedia.org/wiki/Gallium_nitride
- 自有改动：极化电荷随 Al 组分的显式分解（自发 + 压电）、
  2DEG 密度扫描、势垒厚度对阈值电压的影响、栅控耗尽型特性仿真。

## 二、物理模型

- 自发极化：P_sp(x) = x·P_sp(AlN) + (1−x)·P_sp(GaN)，P_sp(GaN)=−0.034，P_sp(AlN)=−0.090 C/m²
- 压电极化（(0001) 面双轴应变）：P_pz = 2ε_xx(e31 − e33·C13/C33)
- 界面极化电荷：σ = P_sp(GaN) − [P_sp(AlGaN) + P_pz(AlGaN)]
- 2DEG 面密度：n_s = σ/q − ε(V_bi − V_G)/(q·d)，势垒越厚、极化越强，n_s 越高
- 阈值电压：V_TH = Φ_b − ΔE_c − σ·d/ε

## 三、结果

基准器件（Al₀.₂₅Ga₀.₇₅N，势垒 25 nm）：

| 指标 | 结果 | 说明 |
|---|---|---|
| P_sp(Al₀.₂₅Ga₀.₇₅N) | −0.048 C/m² | 自发极化 |
| P_pz(Al₀.₂₅Ga₀.₇₅N) | −0.013 C/m² | 压电极化 |
| 界面极化电荷 σ | +0.027 C/m² | 两者共同贡献 |
| 2DEG 面密度 | 1.5×10¹³ cm⁻² | 落在文献典型 1e12–2e13 区间 |
| 阈值电压 V_TH | −7.5 V | 耗尽型（normally-on） |

## 四、自有改动与结论

1. Al 组分扫描（0.05–0.40）：极化电荷随 Al 组分单调增大，2DEG 密度同步上升——
   这是 AlGaN/GaN HEMT 通常选用 x≈0.25 的原因：兼顾 2DEG 密度与晶格质量。
2. 势垒厚度扫描（10–40 nm）：势垒越厚，极化电荷诱导的 2DEG 越多，
   阈值电压越负（更难耗尽）；但过厚会引入应变弛豫，实际有上限。
3. 栅控特性：x=0.25 器件在 V_G=0 时即有高 2DEG（耗尽型）；
   x=0.10 需正栅压才开启——演示了增强型/耗尽型 HEMT 的设计差异。

## 五、模型局限（面试如实说明）

解析近似模型，未做二维泊松-薛定谔自洽求解，忽略量子阱离散能级、
界面态、陷阱效应与短沟道效应；极化常数取线性插值简化。
真实器件的 2DEG 迁移率、电流崩塌等需更复杂的模型。

## 六、运行方式

```bash
pip install numpy matplotlib
python gan_hemt_sim.py
```

产出 4 张图与 `data/` 下的 CSV、metrics.json。
