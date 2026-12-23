# 功率 MOSFET 的转移特性与漂移区电阻

用饱和区 √I_D 对栅压的线性外推检验阈值电压。另用单边突变结近似扫描漂移区掺杂。

![功率 MOSFET 的转移特性与漂移区电阻](figures/fig2_transfer_vth.png)

## 结果与限制

栅氧厚度 100 nm 时，阈值公式和外推法均得到 1.6245 V。漂移区掺杂为 5×10¹⁴ cm⁻³ 时，理想击穿电压约 581.9 V，比导通电阻为 0.09686 Ω·cm²。

掺杂从 10¹³ 增至 10¹⁷ cm⁻³，理想击穿电压从 29096 V 降至 2.91 V。固定临界场和迁移率时，漂移区比导通电阻与击穿电压的平方成正比。这一关系可直接由方程推出。电阻估计不含沟道、JFET 区和封装。雪崩电流在临界点附近做了数值截断，不能用截断后的平台预测击穿后电流。

## 计算方法

- 阈值电压：V_TH = V_FB + 2φ_F + sqrt(4 ε_si q N_A φ_F)/C_ox，φ_F = V_T ln(N_A/n_i)
- 线性区（V_DS < V_GS − V_TH）：I_D = μ_n C_ox (W/L)[(V_GS−V_TH)V_DS − V_DS²/2] × (1+λV_DS)
- 饱和区：I_D = ½ μ_n C_ox (W/L)(V_GS−V_TH)²(1+λV_DS)
- 击穿电压（单边突变结）：BV = ε_si E_c²/(2 q N_D)，E_c = 3×10⁵ V/cm
- 漂移区耗尽宽度：W_B = ε_si E_c/(q N_D)
- 比导通电阻：R_sp = W_B/(q μ_n N_D)
- 理想硅极限：R_sp,min = 4 BV²/(ε_si μ_n E_c³)，漂移区取 W_B 时 R_sp 恰好等于该极限

## 复现

在仓库根目录安装 [依赖](../requirements.txt) 后运行：

```bash
python power-mosfet-simulation/power_mosfet_sim.py
```

[数值指标](data/metrics.json) · [扫描数据](data/) · [全部图表](figures/)

## 参考资料

- <https://en.wikipedia.org/wiki/MOSFET>
