# 半导体器件数值实验

从一维 PN 结的电场分布出发，比较不同器件的耐压、导通电阻和栅控特性。所有数据均由模型计算，数值自检只验证实现与方程的一致性。

| 实验 | 自变量 | 观察量 |
| --- | --- | --- |
| [硅 PN 结](pn-junction-simulation/) | 施主浓度、反向偏压 | 耗尽层宽度、电势分布及有限差分误差 |
| [功率 MOSFET](power-mosfet-simulation/) | 栅压、栅氧厚度、漂移区掺杂 | 阈值电压、理想击穿电压、漂移区电阻 |
| [超结 MOSFET](superjunction-mosfet/) | 柱高、柱掺杂、电荷平衡度 | 理想耐压与比导通电阻 |
| [超结工艺容差](sj-window/) | 柱宽偏移、随机波动、掺杂相关性 | 600 V 筛选通过率与置信区间 |
| [4H-SiC 肖特基二极管](sic-schottky-diode/) | 温度、偏压 | 正向电流、表观势垒高度 |
| [AlGaN/GaN HEMT](gan-hemt-2deg/) | 铝组分、势垒厚度、栅压 | 二维电子气面密度与阈值电压 |

## 示例：柱宽波动相同，平均偏移会改变筛选结果吗？

固定柱高 29 μm，柱宽标准差 8 nm，假设两柱掺杂误差完全负相关。将 n 柱平均宽度从 1000 nm 改为 1005 nm 后，30 万次抽样中的模拟通过率从 99.33% 降至 98.88%。这是简化静电模型下的压力测试，不能据此推算生产良率。

[模型和边界条件](sj-window/) · [15 组初测](sj-window/bias.csv) · [独立抽样复核](sj-window/repeat.csv)

![掺杂偏差相关性对两种设计的影响](sj-window/correlation.svg)

## 运行

在仓库根目录执行。测试环境为 Python 3.12，建议在独立虚拟环境中安装依赖。

```bash
python -m pip install -r requirements.txt
python -m unittest -v test_devices
python -m unittest discover -s sj-window -v
```

以下脚本可分别运行，会覆盖对应目录中的模拟数据和图表。

```bash
python pn-junction-simulation/pn_junction_sim.py
python power-mosfet-simulation/power_mosfet_sim.py
python superjunction-mosfet/superjunction_sim.py
python sic-schottky-diode/sic_sbd_sim.py
python gan-hemt-2deg/gan_hemt_sim.py
```

工艺容差实验按顺序生成设计网格、相关性扫描、独立复核、柱宽偏移数据和离线报告。最后用浏览器打开 `sj-window/report.html`。

```bash
python sj-window/study.py
python sj-window/correlation.py
python sj-window/confirm.py
python sj-window/bias.py
python sj-window/report.py
```
