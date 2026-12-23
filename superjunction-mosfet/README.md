# 超结与常规硅漂移区的电阻比较

固定迁移率与临界场，分别计算常规漂移区和理想电荷平衡超结的比导通电阻。

![超结与常规硅漂移区的电阻比较](figures/fig3_silicon_limit_break.png)

## 结果与限制

目标耐压 600 V，柱掺杂 10¹⁶ cm⁻³，n 柱占比 50%。理想柱高为 20 μm。常规与超结漂移区比导通电阻分别为 102.97 和 4.99 mΩ·cm²，前者约为后者的 20.6 倍。

图 1 的线性失衡折减是预设假设，不能从曲线反推出实测容差。图 2 假定纵向电场均匀，图 4 单独给出横向耗尽尺度。考虑柱宽和掺杂偏差时，参见[工艺容差实验](../sj-window/)。

## 计算方法

- 常规单边突变结：BV = ε·E_c²/(2qN_D)；硅极限 R_sp,min = 4BV²/(ε·μ·E_c³) ∝ BV²
- 超结原理：交替 p/n 柱在关断时相互耗尽，形成均匀纵向电场，
  击穿电压由柱高决定（BV ≈ E_c·L_col），而掺杂可远高于常规器件
- 超结导通电阻：R_sp = L_col/(q·μ·N_D·duty)，duty 为 n 柱占空比
- 电荷失衡扫描：BV 乘以 max(0.1, 1 − |1 − Q_p/Q_n|)

## 复现

在仓库根目录安装 [依赖](../requirements.txt) 后运行：

```bash
python superjunction-mosfet/superjunction_sim.py
```

[数值指标](data/metrics.json) · [扫描数据](data/) · [全部图表](figures/)

## 参考资料

- <https://en.wikipedia.org/wiki/Super_junction>
- <https://en.wikipedia.org/wiki/Power_MOSFET>
