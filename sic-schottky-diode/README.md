# 4H-SiC 肖特基二极管的温度响应

比较不同温度下的正向电流，区分串联电阻对端电压的影响和镜像力对势垒的影响。

![4H-SiC 肖特基二极管的温度响应](figures/fig3_richardson.png)

## 结果与限制

正向曲线自洽求解结电压和串联电阻压降。Richardson 拟合另取固定结电压 0.6 V，在 280–450 K 范围提取表观势垒 1.074 eV，较设定值 1.10 eV 低约 2.4%。电流模型包含镜像力修正，拟合使用简化直线关系。

300 K 时内建电势约为 0.908 V。相同掺杂下，按所设临界场及介电常数计算的 SiC 与 Si 理想击穿电压之比约为 57.6。计算忽略隧穿、边缘场与自热。

## 计算方法

- 热电子发射：I = A·A_star·T²·exp(−qΦ_B/kT)·[exp(qV/nkT) − 1]
- 内建电势：V_bi = Φ_B − V_T·ln(N_C/N_D)，N_C(4H-SiC)=1.7×10¹⁹ cm⁻³
- 镜像力势垒降低：ΔΦ = sqrt(q·E_m / (4π·ε_s))，E_m = sqrt(2qN_D(V_bi−V)/ε_s)
- 串联电阻自洽：V_j = V_app − I·R_s，用 scipy.optimize.brentq 求解
- Richardson 提取：ln(I/(A·A_star·T²)) = −(Φ_B − V/n)/V_T 对 1/T 线性拟合
- 击穿电压：BV = ε·E_c²/(2qN_D)，E_c(Si)=3×10⁵，E_c(4H-SiC)=2.5×10⁶ V/cm

## 复现

在仓库根目录安装 [依赖](../requirements.txt) 后运行：

```bash
python sic-schottky-diode/sic_sbd_sim.py
```

[数值指标](data/metrics.json) · [扫描数据](data/) · [全部图表](figures/)

## 参考资料

- <https://en.wikipedia.org/wiki/Schottky_diode>
- <https://en.wikipedia.org/wiki/Silicon_carbide>
