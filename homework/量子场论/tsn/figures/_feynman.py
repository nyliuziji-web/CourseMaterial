# -*- coding: utf-8 -*-
r"""费曼多重图的几何布局与 TikZ 输出。

从 第4次作业-拓扑数据.json 读取顶点、标记外点、平行边、自环、箭头
及对称因子。单边为直线，平行边为二次贝塞尔弧，自环为切于顶点的圆。
线型、顶点、字号、行列间距和图题均由根目录 preamble.tex 的公共样式设置。
第4次作业-figXX.py 分别生成对应 TikZ 文件，并核对边与外腿的重数。
"""
from pathlib import Path
import math
import re
import sys
import json

FIG = Path(__file__).resolve().parent
DATA = FIG / '第4次作业-拓扑数据.json'


def graph_data(group):
    """Read the requested multigraph group from the topology data."""
    payload = json.loads(DATA.read_text(encoding='utf-8'))
    assert payload['format'] == 1
    return payload['groups'][str(group)]


def build(cell):
    nodes = [tuple(p) for p in cell['nodes']]
    external = [tuple(p) for p in cell['external']]
    edges = [(int(i), int(j), bool(arrow),
              tuple(tuple(p) for p in controls) if controls else None)
             for i, j, arrow, controls in cell['edges']]
    return nodes, external, edges


# ---------------------------------------------------------------- 绘制
def layout_chain(nodes, exts, edges):
    """二点图专用：以 x1--x2 的最短路径为"主干"水平排开，其余顶点挂在其上方。

    只改变顶点坐标，连边（含重数与自环）原样保留。
    """
    N = len(nodes)
    if N == 0 or len(exts) != 2:
        return None
    adj = {}
    for (i, j, a, c) in edges:
        if i != j:
            adj.setdefault(i, set()).add(j)
            adj.setdefault(j, set()).add(i)
    src, dst = N, N + 1
    prev = {src: None}
    queue = [src]
    while queue:
        u = queue.pop(0)
        for v in adj.get(u, ()):
            if v not in prev:
                prev[v] = u
                queue.append(v)
    if dst not in prev:
        return None
    path, u = [], dst
    while u is not None:
        path.append(u)
        u = prev[u]
    path.reverse()
    spine = [v for v in path if v < N]
    pos = {}
    m = len(spine)
    for i, v in enumerate(spine):
        pos[v] = (-0.86 + 1.72 * (i + 1) / (m + 1), 0.0)
    dist = {v: 0 for v in spine}
    queue = list(spine)
    order = []
    while queue:
        u = queue.pop(0)
        for v in adj.get(u, ()):
            if v not in dist:
                dist[v] = dist[u] + 1
                order.append(v)
                queue.append(v)
    for v in order:
        nb = [u for u in adj.get(v, ()) if u in pos]
        if nb:
            mx = sum(pos[u][0] for u in nb) / len(nb)
            my = sum(pos[u][1] for u in nb) / len(nb)
            pos[v] = (mx, my + 0.52 * min(dist[v], 2))
        else:
            pos[v] = (0.0, 0.52 * min(dist[v], 2))
    out = []
    for v in range(N):
        q = pos.get(v, nodes[v])
        out.append((max(-0.88, min(0.88, q[0])), max(-0.86, min(0.80, q[1]))))
    return out


def relax(nodes, edges, mind=0.40, iters=24):
    """顶点过近时沿连线方向互相推开，避免顶点挤成一团；不改变任何连边。"""
    p = [list(q) for q in nodes]
    for _ in range(iters):
        moved = False
        for a in range(len(p)):
            for b in range(a + 1, len(p)):
                dx, dy = p[b][0] - p[a][0], p[b][1] - p[a][1]
                d = math.hypot(dx, dy)
                if d < mind:
                    if d < 1e-6:
                        dx, dy, d = 1.0, 0.6, 1.2
                    ux, uy = dx / d, dy / d
                    k = (mind - d) / 2
                    p[a][0] -= ux * k; p[a][1] -= uy * k
                    p[b][0] += ux * k; p[b][1] += uy * k
                    moved = True
        for q in p:
            q[0] = max(-0.84, min(0.84, q[0]))
            q[1] = max(-0.74, min(0.74, q[1]))
        if not moved:
            break
    return [tuple(q) for q in p]


def draw_cell(nodes, exts, edges):
    nodes = layout_chain(nodes, exts, edges) or nodes
    nodes = relax(nodes, edges)
    N = len(nodes)
    pos = list(nodes) + list(exts)
    kinds = ['dot'] * N + ['ext'] * len(exts)
    out = []
    loops = {}
    multi = {}
    for (i, j, arrow, ctrl) in edges:
        if i == j:
            loops.setdefault(i, []).append((arrow, ctrl))
        elif i >= N or j >= N:
            out.append(('lin', pos[i], pos[j], arrow))
        else:
            key = (min(i, j), max(i, j))
            multi.setdefault(key, []).append((i, j, arrow))

    # 中心，用于自环朝外
    cx = sum(p[0] for p in nodes) / max(N, 1)
    cy = sum(p[1] for p in nodes) / max(N, 1)

    for key, group in multi.items():
        a, b = key
        p, q = pos[a], pos[b]
        d = math.dist(p, q)
        ux, uy = (q[0] - p[0]) / d, (q[1] - p[1]) / d
        nx, ny = -uy, ux                 # 规范法向，与每条边的走向无关
        k = len(group)
        if k == 1:
            i0, j0, arrow = group[0]
            out.append(('lin', pos[i0], pos[j0], arrow))
        else:
            if k == 2:
                coef = [-0.38, 0.38]
            elif k == 3:
                coef = [0.62, 0.0, -0.62]
            else:
                coef = [0.62 - 1.24 * t / (k - 1) for t in range(k)]
            for (i0, j0, arrow), c in zip(group, coef):
                P, Q = pos[i0], pos[j0]
                mx = (P[0] + Q[0]) / 2 + nx * c * d
                my = (P[1] + Q[1]) / 2 + ny * c * d
                out.append(('bez', P, (mx, my), Q, arrow))

    for i, lst in loops.items():
        p = pos[i]
        base = math.atan2(p[1] - cy, p[0] - cx)
        if math.dist(p, (cx, cy)) < 1e-3:
            base = math.pi / 2
        m = len(lst)
        for t, (arrow, ctrl) in enumerate(lst):
            ang = base + (0 if m == 1 else (t - (m - 1) / 2) * 1.35)
            if ctrl:                       # 由控制点确定自环朝向
                c1, c2 = ctrl
                vx = (c1[0] + c2[0]) / 2 - p[0]
                vy = (c1[1] + c2[1]) / 2 - p[1]
                if math.hypot(vx, vy) > 0.05:
                    ang = math.atan2(vy, vx)
                    ccw = (c1[0] - p[0]) * (c2[1] - p[1]) - (c1[1] - p[1]) * (c2[0] - p[0]) > 0
                else:
                    ccw = True
            else:
                ccw = True
            r = 0.19
            cxx, cyy = p[0] + r * math.cos(ang), p[1] + r * math.sin(ang)
            a0 = ang + math.pi
            out.append(('arc', (cxx, cyy), r, a0, 360 if ccw else -360, arrow))

    # 顶点与外点
    for k, q in enumerate(pos):
        out.append(('mark', q, kinds[k]))
    return out


def fmt(p):
    return '(%.3f,%.3f)' % p


def fit(prims, box=(0.92, 0.80)):
    xs, ys = [], []
    for t in prims:
        if t[0] in ('lin', 'bez'):
            for p in t[1:4 if t[0] == 'bez' else 3]:
                if isinstance(p, tuple):
                    xs.append(p[0]); ys.append(p[1])
        elif t[0] == 'arc':
            (cx, cy), r = t[1], t[2]
            xs += [cx - r, cx + r]; ys += [cy - r, cy + r]
        elif t[0] == 'mark':
            xs.append(t[1][0]); ys.append(t[1][1])
    w = max(xs) - min(xs)
    h = max(ys) - min(ys)
    s = min(2 * box[0] / w if w > 1e-6 else 9,
            2 * box[1] / h if h > 1e-6 else 9, 1.0)
    s = max(s, 0.55)
    cx, cy = (max(xs) + min(xs)) / 2, (max(ys) + min(ys)) / 2
    T = lambda p: ((p[0] - cx) * s, (p[1] - cy) * s)
    res = []
    for t in prims:
        if t[0] == 'lin':
            res.append(('lin', T(t[1]), T(t[2]), t[3]))
        elif t[0] == 'bez':
            res.append(('bez', T(t[1]), T(t[2]), T(t[3]), t[4]))
        elif t[0] == 'arc':
            res.append(('arc', T(t[1]), t[2] * s, t[3], t[4], t[5]))
        else:
            res.append(('mark', T(t[1]), t[2]))
    return res


def emit(prims, tag):
    L = []
    for t in prims:
        if t[0] == 'lin':
            st = 'feynscalararrow' if t[3] else 'feynscalar'
            L.append('\\draw[%s] %s -- %s;' % (st, fmt(t[1]), fmt(t[2])))
        elif t[0] == 'bez':
            st = 'feynscalararrow' if t[4] else 'feynscalar'
            L.append('\\draw[%s] %s .. controls %s .. %s;'
                     % (st, fmt(t[1]), fmt(t[2]), fmt(t[3])))
        elif t[0] == 'arc':
            (cx, cy), r, a0, span, arrow = t[1], t[2], t[3], t[4], t[5]
            st = 'feynscalararrow' if arrow else 'feynscalar'
            start = (cx + r * math.cos(a0),
                     cy + r * math.sin(a0))
            L.append('\\draw[%s] %s arc[start angle=%.1f, end angle=%.1f, radius=%.3f];'
                     % (st, fmt(start), math.degrees(a0), math.degrees(a0) + span, r))
        else:
            q, kind = t[1], t[2]
            if kind == 'dot':
                L.append('\\fill %s circle (\\feynvertex);' % fmt(q))
            else:
                L.append('\\draw[feyn,fill=white] %s circle (\\feynext);' % fmt(q))
    L.append('\\feyntag%s' % tag)
    return L


TAG = re.compile(r'\$(.+?)\$\s*No\.\\?,?\s*(\d+),\s*\$S=(\d+)\$')


PITCH = 2.4632          # 共享的列距（坐标单位），与 \feynrow 的包围盒一致
SCALE = 1.45            # 本地 feynpic 尺度：5 列总宽 17.24 cm，不超过版心
COLS = 5

# 数据组号 -> 该组内部的分块（按对称因子切块；每块自成一个图，图题在正文中给出）
SPLITS = {2: [9, 15], 3: [45, 108, 60], 5: [6, 22]}

# 图号 -> (数据组号, 块序号)；与正文 图 1..图 11 一一对应
SEQ = [(1, 0),
       (2, 0), (2, 1),
       (3, 0), (3, 1), (3, 2),
       (4, 0),
       (5, 0), (5, 1),
       (6, 0),
       (7, 0)]


def render(nfig):
    """生成 figures/第4次作业-figNN.tex（NN = nfig）。"""
    src_no, blk = SEQ[nfig - 1]
    cells = graph_data(src_no)
    rendered = []
    for c in cells:
        nodes, exts, edges = build(c)

        def mult(nodes, edges):
            m = {}
            for (i, j, a, _) in edges:
                key = (i, j) if i <= j else (j, i)
                m[key] = m.get(key, 0) + 1
            return m

        before = mult(nodes, edges)
        prims = fit(draw_cell(nodes, exts, edges))
        marks = [p[1] for p in prims if p[0] == 'mark']
        after = {}
        for primitive in prims:
            kind = primitive[0]
            if kind == 'lin':
                endpoints = primitive[1:3]
            elif kind == 'bez':
                endpoints = (primitive[1], primitive[3])
            elif kind == 'arc':
                center, radius, angle = primitive[1:4]
                endpoint = (center[0] + radius * math.cos(angle),
                            center[1] + radius * math.sin(angle))
                endpoints = (endpoint, endpoint)
            else:
                continue
            ends = []
            for endpoint in endpoints:
                nearest = min(range(len(marks)), key=lambda j: math.dist(endpoint, marks[j]))
                assert math.dist(endpoint, marks[nearest]) < 1e-8, ('绘图端点脱离顶点', endpoint)
                ends.append(nearest)
            key = tuple(sorted(ends))
            after[key] = after.get(key, 0) + 1
        assert before == after, ('重绘前后拓扑不同', before, after)
        theory, no, s = c['theory'], c['number'], c['symmetry']
        rendered.append(('{%s}{%s}{%s}' % (theory, no, s), prims))

    blocks, idx = [], 0
    for cnt in SPLITS.get(src_no, [len(rendered)]):
        blocks.append(rendered[idx:idx + cnt])
        idx += cnt
    block = blocks[blk]

    n = len(block)
    cols = min(COLS, n)
    rows = -(-n // cols)
    per = [n // rows + (1 if r < n % rows else 0) for r in range(rows)]
    out = ['%% 第4次作业-fig%02d.tex —— 由 figures/第4次作业-fig%02d.py 生成，勿手改。'
           % (nfig, nfig),
           '%% 紧凑排布：仅在本图局部覆盖 feynpic 几何尺度；线型、顶点与字号均取自 preamble.tex。',
           '\\begingroup',
           '\\tikzset{feynpic/.style={x=%.2fcm,y=%.2fcm}}' % (SCALE, SCALE)]
    j = 0
    for cnt in per:
        out.append('\\feynrow{%')
        for c in range(cnt):
            tag, prims = block[j]; j += 1
            out.append('\\begin{scope}[shift={(%.2f,0)}]' % (c * PITCH))
            out += emit(prims, tag)
            out.append('\\end{scope}')
        out.append('}{%d}' % cnt)
    out.append('\\endgroup')
    dst = FIG / ('第4次作业-fig%02d.tex' % nfig)
    dst.write_text('\n'.join(out) + '\n', encoding='utf-8')
    print('%s: %d 图，%d 行（数据组 %02d，第 %d 块）' % (dst.name, n, rows, src_no, blk + 1))


