# 4H-SiC 肖特基势垒二极管（SBD）特性仿真

宽禁带功率器件项目。用 Python 实现热电子发射模型，加入镜像力势垒降低与串联电阻自洽求解，
做温度扫描与 Richardson 图势垒提取，并对比 SiC 与 Si 的击穿优势。

## 一、来源与复现声明

- 热电子发射理论与肖特基二极管模型参考公开资料：
  https://en.wikipedia.org/wiki/Schottky_diode
- SiC 材料特性参考：https://en.wikipedia.org/wiki/Silicon_carbide
- 自有改动：镜像力势垒降低的显式建模、串联电阻的 brentq 自洽求解、
  温度扫描（273–450 K）、Richardson 图势垒提取、Si/SiC 击穿对比曲线。

## 二、物理模型

- 热电子发射：I = A·A**·T²·exp(−qΦ_B/kT)·[exp(qV/nkT) − 1]
- 内建电势：V_bi = Φ_B − V_T·ln(N_C/N_D)，N_C(4H-SiC)=1.7×10¹⁹ cm⁻³
- 镜像力势垒降低：ΔΦ = sqrt(q·E_m / (4π·ε_s))，E_m = sqrt(2qN_D(V_bi−V)/ε_s)
- 串联电阻自洽：V_j = V_app − I·R_s，用 scipy.optimize.brentq 求解
- Richardson 提取：ln(I/(A·A**·T²)) = −(Φ_B − V/n)/V_T 对 1/T 线性拟合
- 击穿电压：BV = ε·E_c²/(2qN_D)，E_c(Si)=3×10⁵，E_c(4H-SiC)=2.5×10⁶ V/cm

## 三、结果

基准器件（Ti/4H-SiC，Φ_B=1.10 eV，N_D=1e16 cm⁻³，R_s=0.35 Ω，面积 0.02 cm²）：

| 指标 | 结果 | 说明 |
|---|---|---|
| V_bi（300 K） | 0.906 V | Φ_B − V_T·ln(N_C/N_D) |
| Φ_B（Richardson 提取） | 1.0737 eV | 与配置值 1.10 eV 相差 2.4% |
| 镜像力势垒降低 @ 零偏 | 29.4 meV | 反向偏压下更大，量级合理 |
| BV（SiC，同掺杂） | 1675 V | 宽禁带高临界电场 |
| BV（Si，同掺杂） | 29 V | — |
| SiC/Si 击穿比 | 57.6× | E_c 平方关系（8.3²≈69，掺杂与介电常数修正后 57.6） |

## 四、自有改动与结论

1. 温度扫描：正向 I-V 的单对数区随温度升高左移（热发射电流指数增大），
   大电流区因串联电阻主导而收敛，符合功率二极管实际行为。
2. Richardson 提取：从 280–450 K 的 I–T 数据拟合得到 Φ_B=1.074 eV，
   与配置值偏差来自镜像力降低与理想因子 n=1.05，属可解释范围。
3. 镜像力势垒降低随偏压：反向偏压越大耗尽区电场越强，降低量越大；
   正向偏压超过 V_bi 后耗尽区消失，降低量归零。
4. SiC vs Si 对比：同样漂移区掺杂下，SiC 因临界电场高 8.3 倍，
   击穿电压高约 58 倍——这就是 SiC 适合高压功率器件的物理根源。

## 五、模型局限（面试如实说明）

一维解析模型，忽略隧穿电流、界面态、二维场分布与自热效应；
镜像力用显式公式而非自洽泊松求解；击穿用理想突变结判据，
未考虑终端结构（如场板、JTE）对实际击穿电压的提升/限制。

## 六、运行方式

```bash
pip install numpy scipy matplotlib
python sic_sbd_sim.py
```

产出 4 张图与 `data/` 下的 CSV、metrics.json。
