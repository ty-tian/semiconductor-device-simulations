"""Generate a standalone report and GitHub-friendly chart from both CSV files."""
from pathlib import Path
import csv

ROOT = Path(__file__).resolve().parent


def read(name):
    with (ROOT/name).open(encoding='utf8') as f:
        return [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]


rows, check = read('correlation.csv'), read('confirmation.csv')
colors = ['#bd521c','#00796d']
svg = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 880 410" width="880" height="410">',
       '<rect width="880" height="410" fill="white"/><g font-family="Microsoft YaHei, sans-serif">']


def label(x, y, s, color='#344b60', anchor='middle'):
    svg.append(f'<text x="{x}" y="{y}" font-size="15" fill="{color}" text-anchor="{anchor}">{s}</text>')


def X(rho):
    return 460+360*rho


def Y(p):
    return 60+16000*(1-p)


label(100, 30, '模拟通过率',anchor='start')
label(420,30,'●   较高掺杂  1.05 × 10¹⁶ cm⁻³',colors[0])
label(702,30,'●   对照  1.00 × 10¹⁶ cm⁻³',colors[1])
for p in [1,.995,.99,.985]:
    y = Y(p)
    color = '#526277' if p==.99 else '#dbe4e9'
    svg.append(f'<path d="M100 {y} H820" stroke="{color}" stroke-dasharray="5 4"/>')
    label(85,y+5,f'{p:.1%}',anchor='end')
for i,r in enumerate(rows[::2]):
    label(X(r['rho']),350,f"{r['rho']:g}")
label(460,389,'两侧掺杂偏差相关系数  ρ')
for i, color in enumerate(colors):
    series = rows[i::2]
    points = ' '.join(f"{X(r['rho'])},{Y(r['fraction'])}" for r in series)
    svg.append(f'<polyline points="{points}" stroke="{color}" stroke-width="3" fill="none"/>')
    for r in series:
        x,y = X(r['rho']),Y(r['fraction'])
        svg.append(f'<path d="M{x} {Y(r["low95"])} V{Y(r["high95"])}" stroke="{color}" stroke-width="2"/>')
        svg.append(f'<circle cx="{x}" cy="{y}" r="4" fill="white" stroke="{color}" stroke-width="2"/>')
        if r['rho'] in (-1,0):
            label(x,y+(26 if i==0 else -16),f"{r['fraction']:.2%}",color)
svg.append('</g></svg>')
plot = '\n'.join(svg)
(ROOT/'correlation.svg').write_text(plot,encoding='utf8')
table = ''.join(f'<tr><td>{r["doping_e15"]/10:.2f}</td><td>{r["width_sigma_nm"]:g} nm</td><td>{r["fraction"]:.3%}</td><td>{r["low95"]:.3%} – {r["high95"]:.3%}</td></tr>' for r in check)
scan, repeat = read('bias.csv'), read('repeat.csv')
def fmt(a):
    color = '#00796d' if a['low95'] >= .99 else '#a03a14'
    return f'<td style="color:{color}">{a["fraction"]:.3%}</td>'
matrix = ''.join(f'<tr><td>{s} nm</td>'+''.join(fmt(a) for a in scan if a['sigma_nm']==s)+'</tr>' for s in (10,8,6))
assert len(scan)==len(repeat)==15
assert all((a['low95']>=.99)==(b['low95']>=.99) and a['offset_nm']==b['offset_nm'] and a['sigma_nm']==b['sigma_nm'] for a,b in zip(scan,repeat))
gap = max(abs(r['fraction']-r['approx']) for r in rows)*100
html = f"""<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>600 V 超结 MOSFET · 掺杂相关性试验</title>
<style>
body{{margin:0 auto;padding:4vw;max-width:900px;color:#18324b;font:16px/1.8 'Microsoft YaHei',sans-serif}}
header{{border-top:5px solid #00796d;padding-top:18px;color:#00796d;font-weight:bold}}
h1{{font-size:clamp(24px,4vw,34px);line-height:1.4}}h2{{font-size:21px;margin:28px 0 8px}}
svg{{width:100%;height:auto}}aside{{padding:14px 20px;background:#edf7f5;border-left:4px solid #00796d}}
table{{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums}}td,th{{padding:8px;border-bottom:1px solid #cad9df;text-align:left}}
small{{display:block;color:#52657a}}section{{overflow:auto}}@media print{{body{{font-size:11pt;padding:0}}svg{{max-height:270px}}}}
</style>
<header>柱宽偏差与工艺容差　 /　600 V 超结 MOSFET</header>
<h1>两侧掺杂偏差反向时，低电阻设计还能达标吗？</h1>
<aside>在 29 μm 柱高、2 μm 周期下，较高掺杂让名义漂移区比导通电阻从 7.240 降至 6.895 mΩ·cm²。但当两柱偏差完全反向，模拟通过率从独立情形的 {rows[8]['fraction']:.2%} 降至 {rows[0]['fraction']:.2%}，低于 99% 目标。</aside>
<h2>01　固定波动幅度，只改变相关性</h2>
每侧掺杂和柱高的相对标准差均为 1%，n 柱宽度标准差为 10 nm。两柱同向偏移时，电荷更容易相互抵消。反向偏移时，净电荷增加，纵向峰值电场更容易越过筛选上限。
{plot}
<small>每点 20 万次模拟，竖线为逐点 95% Wilson 区间。虚线 99% 为目标。左右端点是极端压力测试，连线仅引导阅读。</small>
<h2>02　完全反向时，降低掺杂还是收紧柱宽公差？</h2>
<p>用新随机种子复算，每组 50 万次。通过判据为耐压筛选指标 ≥ 600 V。设计要求为通过率的 95% Wilson 区间下限 ≥ 99%。</p>
<section><table><thead><tr><th>掺杂 (10¹⁶ cm⁻³)</th><th>柱宽标准差</th><th>通过率</th><th>95% 区间</th></tr></thead><tbody>{table}</tbody></table></section>
<p>在平均柱宽无偏时，若维持 10 nm 波动，可选较低掺杂。若能将标准差控制到 8 nm，模型允许保留低电阻方案。8 nm 是待验证的工艺假设，未证明是最宽许可值。</p>
<h2>03　如果柱宽整体偏移，8 nm 还够吗？</h2>
<p>保持两侧掺杂完全反向波动，固定高掺杂方案。每行改变随机波动的标准差，每列改变 n 柱平均宽度相对 1 μm 的偏移，p 柱宽度随之反向变化。每格模拟 30 万次。</p>
<section><table><thead><tr><th>标准差</th><th>−5 nm</th><th>−3 nm</th><th>0 nm</th><th>+3 nm</th><th>+5 nm</th></tr></thead><tbody>{matrix}</tbody></table></section>
<small>绿色为区间下限达到 99%，棕色为未达到。各格区间独立判定，未作多重比较校正。</small>
<p>标准差为 8 nm 时，平均偏移 ±3 nm 的两个采样点均达标，±5 nm 的两个点均未达标。标准差为 6 nm 时，五个采样点均达标。换用另一随机种子、每格 50 万次复核，15 个点的判定全部一致。</p>
<aside>设计建议：还需同时测量平均偏移和随机离散度。若实测偏移接近 5 nm，应优先比较重新校准柱宽中心与收紧随机波动的成本。未扫描的连续区间仍需验证。</aside>
<h2>04　如何核对结果</h2>
<p>用一阶电荷失衡近似独立推算 18 个点，与模拟相差最多 {gap:.3f} 个百分点。两种算法共用物理假设。实际工艺需测量相邻柱的掺杂与宽度分布，并用二维器件仿真或测试结构复核。</p>
<small>基于完全耗尽、固定临界场和恒定迁移率的静电近似。未计柱端效应、部分耗尽和冲击电离。模拟通过率不能代表产线良率。代码与种子见 sj-window 目录。</small></html>"""
(ROOT/'report.html').write_text(html,encoding='utf8')
