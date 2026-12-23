# 硅突变 PN 结的电场与电势

在 300 K 下改变施主浓度和反向偏压，对比解析电势与一维泊松方程的有限差分解。

![硅突变 PN 结的电场与电势](figures/fig1_equilibrium_profiles.png)

## 结果与限制

固定受主浓度 10¹⁶ cm⁻³、施主浓度 10¹⁷ cm⁻³ 时，零偏耗尽层宽 0.332 μm，施加 −3 V 后增至 0.733 μm。零偏下 1201 点网格的最大电势偏差约 0.53 mV。

掺杂扫描固定受主浓度。施主浓度远高于受主浓度时，宽度主要由低掺杂侧决定，不能在整个区间使用单一的反平方根关系。模型忽略耗尽区内的自由载流子，要求外加电压低于内建电势。

## 计算方法

耗尽近似下，结位于 x=0，p 区受主浓度 N_A，n 区施主浓度 N_D：

- 内建电势：V_bi = V_T · ln(N_A · N_D / n_i²)
- 耗尽层宽度：W = sqrt(2·eps·(V_bi - V_a)/q · (1/N_A + 1/N_D))
- 两侧展开：x_p = W·N_D/(N_A+N_D)，x_n = W·N_A/(N_A+N_D)
- 峰值电场：E_max = q·N_A·x_p/eps = q·N_D·x_n/eps = 2·(V_bi-V_a)/W
- 电场在耗尽区内呈三角形分布，电势呈两段抛物线，中性区电势保持常数

数值部分：在 [-x_p, x_n] 上对 d²ψ/dx² = -rho/eps 作中心差分，
边界条件 ψ(-x_p)=0、ψ(x_n)=V_bi−V_a，用 scipy.linalg.solve_banded 解三对角方程组。

## 复现

在仓库根目录安装 [依赖](../requirements.txt) 后运行：

```bash
python pn-junction-simulation/pn_junction_sim.py
```

[数值指标](data/metrics.json) · [扫描数据](data/) · [全部图表](figures/)

## 参考资料

- <https://wenku.csdn.net/column/9upxx5nwxiq>
- <https://github.com/ilo-love7/drift-diffusion-pn-junction>
