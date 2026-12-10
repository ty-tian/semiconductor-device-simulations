# 一维突变 PN 结耗尽层与静电场分布仿真

面向半导体工艺/器件岗位的项目练习。用 Python 实现硅突变 p-n 结的耗尽近似解析解，
并用有限差分法数值求解泊松方程进行交叉验证；在公开教程基础上加入**掺杂浓度扫描**
与**反向偏压扫描**两部分自有改动。

## 一、来源与复现声明

- 基础方法参考公开教程《半导体萌新必看：用 Python 可视化理解 PN 结的电场与载流子分布》
  中"用 NumPy 实现泊松方程数值解 + Matplotlib 可视化"的思路：
  https://wenku.csdn.net/column/9upxx5nwxiq
- 基准值对照参考公开器件仿真报告的 Si 解析参数（eps_r=11.7, ni=1e10 cm^-3, 300 K）：
  https://github.com/ilo-love7/drift-diffusion-pn-junction
- 本项目的自有改动：掺杂浓度扫描（N_D 从 1e15 到 1e18 cm^-3）、
  反向偏压扫描（0 到 -3 V）、电荷中性/场-压闭合两项不变量自检。

## 二、物理模型

耗尽近似下，结位于 x=0，p 区受主浓度 N_A，n 区施主浓度 N_D：

- 内建电势：V_bi = V_T · ln(N_A · N_D / n_i²)
- 耗尽层宽度：W = sqrt(2·eps·(V_bi - V_a)/q · (1/N_A + 1/N_D))
- 两侧展开：x_p = W·N_D/(N_A+N_D)，x_n = W·N_A/(N_A+N_D)
- 峰值电场：E_max = q·N_A·x_p/eps = q·N_D·x_n/eps = 2·(V_bi-V_a)/W
- 电场在耗尽区内呈三角形分布，电势呈两段抛物线，中性区电势保持常数

数值部分：在 [-x_p, x_n] 上对 d²ψ/dx² = -rho/eps 作中心差分，
边界条件 ψ(-x_p)=0、ψ(x_n)=V_bi，用 scipy.linalg.solve_banded 解三对角方程组。

## 三、结果

基准器件（N_A=1e16、N_D=1e17 cm^-3，零偏压）：

| 量 | 本仿真 | 说明 |
|---|---|---|
| V_bi | 0.773844 V | 与公开报告基准 0.780 V 相差 <1% |
| W | 0.331780 μm | 与公开报告基准 0.333 μm 相差 <1% |
| E_max | 4.66×10⁴ V/cm | 与公开报告基准 4.68×10⁴ V/cm 相差 <1% |

自检：

| 不变量 | 结果 |
|---|---|
| 电荷中性误差 q·N_A·x_p vs q·N_D·x_n | 0（解析构造） |
| 场-压闭合 E_max vs 2·V_j/W | 1.56×10⁻¹⁶ |
| 有限差分数值解 vs 解析解最大电势偏差 | 5.27×10⁻⁴ V |

## 四、自有改动与结论

1. 掺杂扫描：N_D 从 1e15 增至 1e18 cm^-3 时，W 从 0.96 μm 降至 0.33 μm，
   E_max 从 1.3×10⁴ 升至 5.1×10⁴ V/cm 并趋于饱和。原因是 W ∝ N_D^(-1/2)，
   而 E_max ≈ 2V_bi/W；V_bi 随 N_D 仅对数增长，因此高掺杂区 E_max 增速放缓。
2. 反偏扫描：V_a 从 0 增至 -3 V 时，W 从 0.33 μm 增至 0.73 μm，
   E_max 从 4.7×10⁴ 增至 1.03×10⁵ V/cm，符合 W ∝ sqrt(V_bi - V_a)。
3. 这两组扫描把"结宽随掺杂/偏压变化"从公式变成了可复核的数值结果。

## 五、运行方式

```bash
pip install numpy scipy matplotlib
python pn_junction_sim.py
```

产出：
- `figures/fig1_equilibrium_profiles.png` — 平衡态电荷/电场/电势剖面（解析 + 数值对照）
- `figures/fig2_doping_sweep.png` — 掺杂浓度扫描
- `figures/fig3_reverse_bias.png` — 反向偏压扫描
- `data/doping_sweep.csv`、`data/reverse_bias.csv`、`data/metrics.json` — 原始数据与指标

## 六、简历写法

基于本项目的完整简历条目见 `resume_bullet.md`。
面试被问来源时，回答：基础模型参考公开教程与教材耗尽近似，
本人完成了数值求解、参数扫描与不变量自检，并输出了可复现的代码与图表。
