from pathlib import Path


def draw(rows, best):
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="960" height="600" viewBox="0 0 960 600">',
           '<rect width="960" height="600" rx="14" fill="#10243a"/>',
           '<g font-family="Arial,Microsoft YaHei,sans-serif" fill="#edf4ff">']

    def text(x, y, label, size=15, color="#edf4ff"):
        svg.append(f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}">{label}</text>')

    text(42, 50, '600 V   /   超结漂移区设计窗口', 27)
    text(42, 83, '颜色表示模拟通过率的 95% Wilson 区间下限     ·     每格 4,096 次抽样', 16, '#b9cedf')
    bins = [(0.99, '#30c2a3', '≥ 99%'), (0.95, '#70a4ce', '95 – 99%'),
            (0.50, '#536b94', '50 – 95%'), (0, '#253d58', '低于 50%')]
    for row in rows:
        x = 87 + (row['depth_um']-20)*28
        y = 126 + (15-row['doping_e15'])*28
        color = next(c for t, c, _ in bins if row['wilson_low'] >= t)
        svg.append(f'<rect x="{x}" y="{y}" width="26" height="12" rx="2" fill="{color}"/>')
        if row == best:
            svg.append(f'<circle cx="{x+13}" cy="{y+6}" r="8" fill="#ffc26a" stroke="#10243a" stroke-width="2"/>')
    for i in range(20, 41, 2):
        text(91+(i-20)*28, 530, i)
    for n in range(3, 16, 2):
        text(49, 137+(15-n)*28, n)
    text(43, 114, '掺杂浓度 (10¹⁵ cm⁻³)', 14)
    text(320, 567, '柱高 (μm)', 17)
    for i, (_, color, label) in enumerate(bins):
        svg.append(f'<rect x="726" y="{132+i*37}" width="21" height="16" fill="{color}"/>')
        text(762, 146+i*37, label, 17)
    text(726, 330, '●  入选方案', 18, '#ffc26a')
    text(726, 370, f"{best['depth_um']} μm", 25)
    text(726, 406, f"{best['doping_e15']} × 10¹⁵ cm⁻³", 19)
    text(726, 448, f"{best['nominal_mohm_cm2']:.3f} mΩ·cm²", 20)
    text(726, 491, '仅限假设波动下的模型筛选', 14, '#b9cedf')
    svg.append('</g></svg>')
    Path(__file__).with_name('window.svg').write_text('\n'.join(svg), encoding='utf8')
