"""Assemble lecture v2 from lecture_v1 (old structure) + snippets.md, renumbering chapters/sections/figures/refs."""
import re, sys
from pathlib import Path

here = Path(__file__).parent
old = (here.parent / 'lecture_v1_2026-11-08.md').read_text().split('\n')
snip = {}
cur = None
for line in (here / 'snippets.md').read_text().split('\n'):
    m = re.match(r'^<<<(\w+)>>>$', line)
    if m:
        cur = m.group(1); snip[cur] = []; continue
    if cur: snip[cur].append(line)
snip = {k: '\n'.join(v).strip('\n') for k, v in snip.items()}

def lines(a, b):  # 1-based inclusive line range of the old file
    return '\n'.join(old[a-1:b])

def find(pattern, start=1):
    for i in range(start-1, len(old)):
        if re.match(pattern, old[i]): return i + 1
    raise ValueError(pattern)

# ---- locate old blocks by headings
L = {}
L['ch1'] = find(r'^# 第 1 章'); L['s1_5'] = find(r'^## 1\.5 '); L['ch2'] = find(r'^# 第 2 章')
L['s2_4'] = find(r'^## 2\.4 '); L['part2'] = find(r'^# 第二部分'); L['ch3'] = find(r'^# 第 3 章')
L['ch4'] = find(r'^# 第 4 章'); L['ch5'] = find(r'^# 第 5 章'); L['ch6'] = find(r'^# 第 6 章')
L['part3'] = find(r'^# 第三部分'); L['ch7'] = find(r'^# 第 7 章'); L['ch8'] = find(r'^# 第 8 章')
L['ch9'] = find(r'^# 第 9 章'); L['s9_1'] = find(r'^## 9\.1 '); L['s9_2'] = find(r'^## 9\.2 ')
L['s9_3'] = find(r'^## 9\.3 '); L['s9_4'] = find(r'^## 9\.4 '); L['s9_5'] = find(r'^## 9\.5 ')
L['part4'] = find(r'^# 第四部分'); L['ch10'] = find(r'^# 第 10 章'); L['s10_1'] = find(r'^## 10\.1 ')
L['ch11'] = find(r'^# 第 11 章'); L['ch12'] = find(r'^# 第 12 章'); L['part5'] = find(r'^# 第五部分')
L['ch13'] = find(r'^# 第 13 章'); L['ch14'] = find(r'^# 第 14 章'); L['part6'] = find(r'^# 第六部分')
L['ch15'] = find(r'^# 第 15 章'); L['ch16'] = find(r'^# 第 16 章'); L['appA'] = find(r'^# 附录 A')
L['appB'] = find(r'^# 附录 B'); L['appC'] = find(r'^# 附录 C'); L['appD'] = find(r'^# 附录 D')
N = len(old)

CH = {1: 1, 2: 2, 3: 3, 4: 4, 5: 5, 6: 6, 7: 7, 8: 8, 9: 15, 10: 9, 11: 10, 12: 11, 13: 13, 14: 13, 15: 12, 16: 17}
SEC9 = {'9.1': '15.1', '9.2': '15.2', '9.3': '15.7', '9.4': '15.6', '9.5': '17.5'}
OLDFIG = {1: 'f01', 3: 'f03', 4: 'f04', 5: 'f05', 6: 'f06', 7: 'f07', 8: 'f08', 9: 'f09', 10: 'f10', 11: 'f11', 12: 'f12', 13: 'f13'}

def fmt_set(nums):
    nums = sorted(set(nums)); out = []; i = 0
    while i < len(nums):
        j = i
        while j + 1 < len(nums) and nums[j+1] == nums[j] + 1: j += 1
        out.append(f'{nums[i]}–{nums[j]}' if j > i else f'{nums[i]}'); i = j + 1
    return '、'.join(out)

def sec_map(a, b):
    key = f'{a}.{b}'
    if key in SEC9: return SEC9[key]
    return f'{CH[int(a)]}.{b}'

def remap(text):
    """Map old cross references inside an old block to the new numbering."""
    text = text.replace('PoF 图 2', 'PoF 图@@2')
    text = re.sub(r'第 (\d+)–(\d+) 章', lambda m: '第 ' + fmt_set(CH[k] for k in range(int(m.group(1)), int(m.group(2)) + 1)) + ' 章', text)
    text = re.sub(r'第 (\d+(?:、\d+)+) 章', lambda m: '第 ' + '、'.join(str(CH[int(x)]) for x in m.group(1).split('、')) + ' 章', text)
    text = re.sub(r'第 (\d+) 章', lambda m: f'第 {CH[int(m.group(1))]} 章', text)
    text = re.sub(r'(?<![\d.])(\d+)\.(\d+) 节', lambda m: sec_map(m.group(1), m.group(2)) + ' 节', text)
    text = re.sub(r'图 (\d+)', lambda m: '{FIG:' + OLDFIG[int(m.group(1))] + '}' if int(m.group(1)) in OLDFIG else m.group(0), text)
    text = text.replace('图 {FIG:', '{FIG:').replace('图{FIG:', '{FIG:')
    # think-question labels
    text = text.replace('思考题 7–9', '思考题 @@15@@')
    text = re.sub(r'思考题 (\d+)(\.\d+)?', lambda m: f'思考题 {CH[int(m.group(1))]}{m.group(2) or ""}' if int(m.group(1)) in CH else m.group(0), text)
    return text.replace('PoF 图@@2', 'PoF 图 2').replace('@@15@@', '15')

def head_remap(text):
    text = re.sub(r'^## (\d+)\.(\d+) ', lambda m: f'## {sec_map(m.group(1), m.group(2))} ', text, flags=re.M)
    return text

def block(a, b):
    return head_remap(remap(lines(a, b)))

def insert_before_think(text, extra):
    k = text.rfind('::: think')
    return (text[:k] + extra + '\n\n' + text[k:]) if k >= 0 else (text.rstrip() + '\n\n' + extra + '\n')

parts = []
parts.append(snip['TITLE']); parts.append(snip['PREFACE'])
parts.append('# 第一部分　问题与主线\n')
parts.append(block(L['ch1'], L['s1_5'] - 1)); parts.append(snip['CH1_5'])
ch2 = block(L['ch2'], L['part2'] - 1)
k = ch2.find('## 2.4 '); ch2 = ch2[:k] + snip['CH2_C_EXTRA'] + '\n\n' + ch2[k:]
parts.append(ch2)
parts.append('# 第二部分　工具：怎样计算，以及为什么可信\n')
parts.append(block(L['ch3'], L['ch4'] - 1).rstrip() + '\n\n' + snip['CH3_EXTRA'])
parts.append(insert_before_think(block(L['ch4'], L['ch5'] - 1), snip['CH4_EXTRA']))
parts.append(block(L['ch5'], L['ch6'] - 1)); parts.append(block(L['ch6'], L['part3'] - 1))
parts.append('# 第三部分　论证核心：从静盘扰动到转盘行进波\n')
parts.append(insert_before_think(block(L['ch7'], L['ch8'] - 1), snip['CH7_EXTRA']))
parts.append(insert_before_think(block(L['ch8'], L['ch9'] - 1), snip['CH8_EXTRA']))
ch10 = block(L['ch10'], L['ch11'] - 1)
k = ch10.find('## 9.1 '); ch10 = ch10[:k] + snip['CH9_INTRO'] + '\n\n' + ch10[k:]
parts.append(ch10)
parts.append(block(L['ch11'], L['ch12'] - 1)); parts.append(block(L['ch12'], L['part5'] - 1))
ch15 = lines(L['ch15'], L['ch16'] - 1).replace('接近定常横流模态，见第 6 章', '接近定常横流模态，见第 @@14@@ 章')
ch15 = head_remap(remap(ch15)).replace('@@14@@', '14')
parts.append(ch15)
ch13 = block(L['ch13'], L['ch14'] - 1)
ch14 = lines(L['ch14'], L['part6'] - 1).replace('# 第 14 章　哪些静盘结构真正起作用', '## 13.5 哪些静盘结构真正起作用')
parts.append(ch13.rstrip() + '\n\n' + remap(ch14))
parts.append('# 第四部分　稳健性：共振与湍流基流\n')
parts.append(snip['CH14'])
c15 = snip['CH15_HEAD'] + '\n\n' + block(L['s9_1'], L['s9_3'] - 1) + '\n' + snip['CH15_NEW'] + '\n\n' + block(L['s9_4'], L['s9_5'] - 1)
s93 = block(L['s9_3'], L['s9_4'] - 1).replace('## 15.7 敏感性：对两条路径的影响', '## 15.7 对主线的影响')
c15 += '\n' + s93 + '\n' + snip['CH15_TAIL']
# keep the old think block of chapter 9 (inside 9.5)
s95 = lines(L['s9_5'], L['part4'] - 1); kt = s95.find('::: think'); ke = s95.find(':::', kt + 9)
c15 += '\n\n' + remap(s95[kt:ke + 3]) + '\n\n---\n'
parts.append(c15)
parts.append(snip['CH16']); parts.append(snip['CH17'] + '\n\n---\n')
parts.append(block(L['appA'], L['appB'] - 1)); parts.append(block(L['appB'], L['appC'] - 1))
parts.append(block(L['appC'], L['appD'] - 1))
appD = lines(L['appD'], N)
appD = appD.replace('**7–9.1**', '**@@15@@.1**').replace('**7–9.3**', '**@@15@@.3**')
appD = re.sub(r'\* \*\*(\d+)\.(\d+)\*\*', lambda m: f'* **{CH[int(m.group(1))]}.{m.group(2)}**', appD)
appD = remap(appD).replace('@@15@@', '15')
parts.append(appD); parts.append(snip['APPE'])
doc = '\n\n'.join(p.strip('\n') for p in parts) + '\n'

# ---- figures: number by order of appearance, then substitute {FIG:fxx}
order = []
for m in re.finditer(r'!\[(?:\{FIG:(f\d+)\}|图 \d+)', doc):
    pass
for m in re.finditer(r'!\[\{FIG:(f\d+)\}', doc):
    if m.group(1) not in order: order.append(m.group(1))
num = {f: i + 1 for i, f in enumerate(order)}
missing = set(re.findall(r'\{FIG:(f\d+)\}', doc)) - set(num)
if missing: print('WARNING: figure refs without image:', missing)
doc = re.sub(r'\{FIG:(f\d+)\}', lambda m: f'图 {num.get(m.group(1), "?")}', doc)
APP = [
 ("| 转盘层最大增长率 |", "| SA 七组对照（$R=330$） | 放开核心区：$K$ 变化 <2%；转盘层漏涡粘 0.1–0.24：增长率降 20–37%；转盘层湍流：$K\\approx0.40$、模态衰减 | 第 15.4 节 |\n| 自由圆盘 SA 检验（$R=668$） | 壁面流动角 16.5°（DNS 约 17°），$R_\\theta\\approx1900$（实验 1704） | 第 15.5 节 |\n| 二维算子一致性 | 局部极限与 `cavity_pencil` 相差 $2\\times10^{-14}$；组装误差 $10^{-15}$；径向四阶 | 第 16.3 节 |"),
 ("| 到达 × 耦合分解、塌缩检验 |", "| 湍流基流 (R, z) 云图与 PPT 图 | `compute_turbulent_baseflow_rz.jl`、`plot_turbulent_baseflow_rz.py`、`plot_turbulent_baseflow_rz_ppt.py` | `results/turbulent_baseflow/rz_*`、`ppt/` |\n| SA 七组对照 | `compare_sa_variants.jl`、`plot_sa_variants_ppt.py` | `results/sa_variants/` |\n| 自由圆盘 SA 检验 | `free_disk_sa.jl` | `results/free_disk_sa/` |\n| 二维全局算子与一致性检验 | `CavityGlobal.jl`、`validate_global_operator.jl` | `results/global_check/` |\n| 二维校核入门的一维小例子 | `notes/global_check_intro/toy_models.jl` | 同目录 |"),
 ("| 8 | 增长率图第一版 |", "| 9 | 压力不贡献阶数，只需 5 个边界条件 | 总阶数为 6，$p$ 贡献 1 阶；6 个条件全在速度上 | 把 $p_z$ 也算进阶数 |\n| 10 | 直接路径\"到达时只剩 $10^{-5}$\" | $2\\times10^{-5}$ 是激发系数（留数），不是到达幅值；到达比约 $2.6\\times10^{-5}$ | 区分激发系数和到达幅值 |\n| 11 | 0.62 是转盘层的耦合系数 | 0.62 是拟合截距，吸收了源、盖子、归一化等因子；真正的耦合要在外缘断开计算 | 拟合常数不等于物理量 |\n| 12 | SA 变体 A2 与原模型差别很大 | 限制范围时误用了到两壁中较近者的距离，修正后与原模型一致 | 每个新开关都要先复现默认结果 |\n| 13 | $R=632.5$ 处可以设转盘层流来对比 DNS | 该半径上转盘层本来就是湍流，只有两侧湍流的设定有物理意义 | 先确认工况在模型前提之内 |\n| 14 | $K$ 的不确定主要来自闭合模型 | $K$ 首先取决于转盘层是层流还是湍流 | 先找主导因素 |"),
]
for anchor, add in APP:
    i = doc.find(anchor); assert i >= 0, anchor
    j = doc.find('\n', i); doc = doc[:j+1] + add + '\n' + doc[j+1:]
D_add = "* **14.1** 共振尖峰的宽度由极点到实轴的距离决定：$\\alpha_f$ 沿实轴扫描时，$\\kappa-\\kappa_j=\\alpha_n-\\alpha_f-\\kappa_j$ 的最小模是 $|\\mathrm{Im}(\\alpha_n-\\kappa_j)|$。\n* **14.2** $n_f=-11$ 时 $|\\mathrm{Im}\\,\\kappa_j|=0.014$，相对判据（例如 $d_h<|\\mathrm{Im}\\,\\kappa_j|$）比固定的 0.02 更严，共振带变窄。\n* **16.1** 穿过间隙要求 $k_h\\Delta\\zeta\\lesssim1$，即水平波长 $\\gtrsim2\\pi\\Delta\\zeta$；而这个长度已和 $R$ 同量级，局部平行要求的\"波长远小于 $R$\"不再成立。\n* **16.2** 机理（滤波、耦合普适、散射占优的方向）不变；需要修改的是长波端的定量值（$h^*$ 的数值和到达幅值的前置系数）。"
i = doc.find('* **15.1** 转盘层湍流化'); j = doc.find('\n* **9.2**')
blk15 = doc[i:j]; doc = doc[:i] + doc[j+1:]
k = doc.find('\n\n# 附录 E'); d14, d16 = D_add.split('\n* **16.1**'); doc = doc[:k] + '\n' + d14 + '\n' + blk15.rstrip('\n') + '\n* **16.1**' + d16 + doc[k:]
for a, b in (('# 第 9 章　理论推导', '# 第 9 章　间隙滤波：理论推导'), ('# 第 10 章　数值验证', '# 第 10 章　间隙滤波：数值验证'),
             ('# 第 11 章　惯性区、临界层与统一规律', '# 第 11 章　间隙滤波：惯性区、临界层与统一规律'),
             ('# 第 12 章　长波转换系数', '# 第 12 章　到达 × 耦合：长波转换系数')):
    assert a in doc, a; doc = doc.replace(a, b)
(here.parent / 'lecture.md').write_text(doc)
print('figures:', num)
print('lines:', doc.count('\n'))
