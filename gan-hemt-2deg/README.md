# AlGaN/GaN HEMT 的极化电荷和栅控

扫描铝摩尔分数、势垒厚度和栅压，观察二维电子气的形成与耗尽。

![AlGaN/GaN HEMT 的极化电荷和栅控](figures/fig4_gate_control.png)

## 结果与限制

势垒厚度为 25 nm、铝摩尔分数为 0.25 时，零栅压面密度为 1.495×10¹³ cm⁻²，阈值约 −7.51 V。将铝摩尔分数降至 0.10，模型仍给出负阈值和非零的零栅压面密度。

面密度下限设为零。图中的栅压从 −6 V 开始，因此未展示 0.25 组分的完全耗尽点。计算假设界面保持应变，固定导带偏移，忽略量子限域、陷阱和应变弛豫。

## 计算方法

- 自发极化：P_sp(x) = x·P_sp(AlN) + (1−x)·P_sp(GaN)，P_sp(GaN)=−0.034，P_sp(AlN)=−0.090 C/m²
- 压电极化（(0001) 面双轴应变）：P_pz = 2ε_xx(e31 − e33·C13/C33)
- 界面极化电荷：σ = P_sp(GaN) − [P_sp(AlGaN) + P_pz(AlGaN)]
- 2DEG 面密度：n_s = σ/q − ε(Φ_b − ΔE_c − V_G)/(q·d)，势垒越厚、极化越强，n_s 越高
- 阈值电压：V_TH = Φ_b − ΔE_c − σ·d/ε

## 复现

在仓库根目录安装 [依赖](../requirements.txt) 后运行：

```bash
python gan-hemt-2deg/gan_hemt_sim.py
```

[数值指标](data/metrics.json) · [扫描数据](data/) · [全部图表](figures/)

## 参考资料

- <https://en.wikipedia.org/wiki/High_electron_mobility_transistor>
- <https://en.wikipedia.org/wiki/Gallium_nitride>
