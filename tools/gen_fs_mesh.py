# -*- coding: utf-8 -*-
"""
gen_fs_mesh.py -- 自动生成 NEMOH QTF 自由面网格（Contrib=3 / HASFS 用）

流程
----
1. 读体网格（Nemoh "flag 2" 文本格式：`2 ISym` / `idx x y z` / `0 0 0 0` /
   `p1 p2 p3 p4` / `0 0 0 0`），从 z=0 的面元边中提取水线闭合环；
2. 用每个水线环的包围盒识别立柱/浮体在水面的 footprint（要求近似轴对齐矩形，
   圆角偏差会被忽略并给出提示）；
3. 在"方形内十字块 + 方形到圆环"的块结构上生成全四边形网格：
        ┌───────┬───────┐
        │ 立柱  │  N    │ 立柱
        ├───────┼───────┼───────┬───
        │   W   │   C   │   E   │  环
        ├───────┼───────┼───────┴───
        │ 立柱  │  S    │ 立柱
        └───────┴───────┘
   立柱位置不开网格（= 自由面的洞）；环带由方形边界径向过渡到半径 Rext 的圆。
4. 输出 NEMOH 自由面网格文件：
        ISym Npoints Npanels NbdyLines
        idx x y z              (Npoints 行)
        0 0 0 0                (分隔行)
        p1 p2 p3 p4            (Npanels 行)
        p1 p2                  (NbdyLines 行)
        0 0 0 0                (结尾行)

与官方范例（TestCases/10_QTF_SOFTWIND/mesh_1872half_nolid_QTF_Floating_FS）
一致的约定
--------------------------------------------------------------------------
* 面板法向 = -z（自 +z 俯视为顺时针）。QTF 中自由面项只用面积与形心，
  法向不参与计算，这里保持与范例一致以免其他分支受影响；
* NbdyLines = 网格的全部边界边（外圆 + 各立柱孔），每个闭合环按 CCW 排列；
  QTFHASFS 依据 `|r-Rext|<0.01` 区分外圆与内孔来取法向，因此外圆必须严格
  落在半径 Rext 上；
* 输出 ISym=0（全网格）。若体网格是半模，水线会先镜像成 4 个环。
"""

import argparse
import os
import sys
from collections import defaultdict

import numpy as np

ZERO_EPS = 1e-9


# --------------------------------------------------------------------------- #
# 读体网格
# --------------------------------------------------------------------------- #
def read_nemoh_mesh(path):
    """读 Nemoh 文本体网格，返回 (isym, nodes(N,3), panels(M,4) 0-based)。"""
    with open(path, "r", errors="ignore") as f:
        lines = f.read().splitlines()

    hdr = [float(v) for v in lines[0].split()]
    if int(hdr[0]) != 2:
        raise ValueError("mesh header must start with format flag 2, got %r" % (hdr,))
    isym = int(hdr[1])

    nodes, i = [], 1
    while i < len(lines):
        v = [float(t) for t in lines[i].split()]
        if len(v) >= 4 and v[0] == 0 and all(abs(t) < ZERO_EPS for t in v[1:4]):
            i += 1
            break
        nodes.append(v[1:4])
        i += 1

    panels = []
    while i < len(lines):
        v = [float(t) for t in lines[i].split()]
        if len(v) >= 4 and max(abs(t) for t in v[:4]) < ZERO_EPS:
            break
        panels.append([int(t) for t in v[:4]])
        i += 1

    return isym, np.asarray(nodes, float), np.asarray(panels, int) - 1


def waterline_loops(nodes, panels):
    """提取 z=0 处只被一个面元使用的边，串成闭合环（返回节点索引数组列表）。"""
    z = nodes[:, 2]
    on_wl = np.abs(z) < ZERO_EPS

    used = defaultdict(int)
    for p in panels:
        for a, b in ((p[0], p[1]), (p[1], p[2]), (p[2], p[3]), (p[3], p[0])):
            if on_wl[a] and on_wl[b]:
                used[(min(a, b), max(a, b))] += 1

    adj = defaultdict(list)
    for (a, b), n in used.items():
        if n == 1:                       # 只被一个面元引用 -> 水线（外壳边）
            adj[a].append(b)
            adj[b].append(a)

    seen, loops = set(), []
    for start in sorted(adj):
        if start in seen:
            continue
        loop, prev, cur = [start], None, start
        seen.add(start)
        while True:
            cand = [m for m in adj[cur] if m != prev]
            if not cand:
                break
            prev, cur = cur, cand[0]
            if cur == loop[0]:
                break
            loop.append(cur)
            seen.add(cur)
        if len(loop) >= 3:
            loops.append(np.asarray(loop, int))

    # 按面积从大到小排序（稳定输出）
    loops.sort(key=lambda lp: -poly_area(nodes[lp, :2]))
    return loops


def poly_area(pts):
    x, y = pts[:, 0], pts[:, 1]
    return 0.5 * np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)


# --------------------------------------------------------------------------- #
# 节点注册表：按坐标去重，保证块之间共节点（不出现裂缝）
# --------------------------------------------------------------------------- #
class NodeSet(object):
    def __init__(self, nd=7):
        self.X, self.key, self.nd = [], {}, nd

    def add(self, x, y):
        k = (round(float(x), self.nd), round(float(y), self.nd))
        i = self.key.get(k)
        if i is None:
            i = len(self.X)
            self.key[k] = i
            self.X.append((float(x), float(y), 0.0))
        return i


def add_grid(nodes, quads, xs, ys):
    ids = [[nodes.add(x, y) for x in xs] for y in ys]
    for j in range(len(ys) - 1):
        for i in range(len(xs) - 1):
            quads.append((ids[j][i], ids[j][i + 1], ids[j + 1][i + 1], ids[j + 1][i]))


# --------------------------------------------------------------------------- #
# 环带径向分级
# --------------------------------------------------------------------------- #
def ring_fractions(dist, h0, h1, nmin=6, nmax=400):
    """求把厚度 dist 分成 h0->h1 的等比级数，返回 s_k (k=1..n) 及 n。"""
    q = max(h1 / h0, 1.0001)
    best = None
    for n in range(nmin, nmax + 1):
        g = q ** (1.0 / (n - 1)) if n > 1 else 1.0
        s = h0 * (g ** n - 1.0) / (g - 1.0) if g > 1.0 else h0 * n
        if s >= dist:
            best = (n, g)
            break
    if best is None:
        best = (nmax, q ** (1.0 / (nmax - 1)))
    n, g = best
    frac = (g ** np.arange(1, n + 1) - 1.0) / (g ** n - 1.0)
    return frac, n, g


# --------------------------------------------------------------------------- #
# 生成网格
# --------------------------------------------------------------------------- #
def build_mesh(a, b, rext, h_center, h_arm, h_near, h_far):
    """a=立柱内边到原点距离, b=立柱外边到原点距离。返回 nodes/quads/outline。"""
    nc = max(2, int(round(2.0 * a / h_center)))          # 中心区每侧分段数
    na = max(2, int(round((b - a) / h_arm)))             # 臂区每侧分段数

    center = np.linspace(-a, a, nc + 1)
    arm_pos = np.linspace(a, b, na + 1)
    arm_neg = -arm_pos[::-1]
    full = np.concatenate([arm_neg, center[1:], arm_pos[1:]])   # -b .. b

    nodes, quads = NodeSet(), []

    # ---- 十字五块 ----
    add_grid(nodes, quads, center, center)      # C
    add_grid(nodes, quads, arm_pos, center)     # E
    add_grid(nodes, quads, arm_neg, center)     # W
    add_grid(nodes, quads, center, arm_pos)     # N
    add_grid(nodes, quads, center, arm_neg)     # S

    # ---- 方形外边界（CCW），同时作为环带内边界 ----
    n = len(full)
    outline = ([(full[i], -b) for i in range(n)] +            # 下边 左->右
               [(b, full[i]) for i in range(1, n)] +          # 右边 下->上
               [(full[n - 1 - i], b) for i in range(1, n)] +  # 上边 右->左
               [(-b, full[n - 1 - i]) for i in range(1, n - 1)])  # 左边 上->下
    outline = np.asarray(outline, float)

    # 按极角排序（方形关于原点星形，角度严格单调），使环带径向线不交叉
    th = np.arctan2(outline[:, 1], outline[:, 0])
    outline = outline[np.argsort(th)]
    Nout = len(outline)

    # 环带外边界用"外接正多边形"：顶点半径 Rc=R/cos(pi/N)，
    # 使每条弦的中点半径恰好 = Rext。QTF 的 HASFS 用
    # |‖XM‖-Rext|<0.01 判定外圆边界（XM 是弦中点），若顶点只放在 R 上，
    # 粗网格的弦中点会内缩 R(1-cos(dθ/2))（R=150、172 段时约 0.18 m），
    # 会被误判成内部孔边界而取反法向。
    Rc = rext / np.cos(np.pi / Nout)
    phi = -np.pi + 2.0 * np.pi * (np.arange(Nout) + 0.5) / Nout
    circle = Rc * np.column_stack([np.cos(phi), np.sin(phi)])

    inner = [nodes.add(x, y) for x, y in outline]
    r_in = np.hypot(outline[:, 0], outline[:, 1])

    frac, nring, growth = ring_fractions(float(rext - r_in.mean()), h_near, h_far)
    prev = inner
    for s in frac:
        pts = (1.0 - s) * outline + s * circle       # 直线混合，避免放射线汇聚
        cur = [nodes.add(x, y) for x, y in pts]
        m = len(prev)
        for i in range(m):
            j = (i + 1) % m
            quads.append((prev[i], cur[i], cur[j], prev[j]))
        prev = cur

    return nodes, quads, outline, dict(n=nring, growth=growth,
                                       nc=nc, na=na, n_side=n,
                                       rc=Rc, n_out=Nout)


def build_mesh_half(a, b, rext, h_center, h_arm, h_near, h_far):
    """半域（y>=0）自由面网格，ISym=1；孔 = +y 侧两个立柱 footprint。

    内侧是矩形块（C / W / E / N），外侧是「U 形内边界 -> 半圆」的径向混合环带。
    U 形内边界按极角单调排列（0 -> pi），因此起止两条射线严格落在 y=0 上，
    与体网格的 y 对称面一致（Fortran 侧按 2**ISym 做镜像，必须同构）。
    """
    nc = max(2, int(round(a / h_center)))          # 0..a 的分段数
    na = max(1, int(round((b - a) / h_arm)))       # a..b 的分段数

    xs_c = np.linspace(-a, a, 2 * nc + 1)          # 含 0
    ys_c = np.linspace(0.0, a, nc + 1)             # 含 0 和 a
    ys_u = np.linspace(a, b, na + 1)               # a..b
    xs_r = np.linspace(a, b, na + 1)
    xs_l = -xs_r[::-1]

    nodes, quads = NodeSet(), []
    add_grid(nodes, quads, xs_c, ys_c)             # C
    add_grid(nodes, quads, xs_l, ys_c)             # W
    add_grid(nodes, quads, xs_r, ys_c)             # E
    add_grid(nodes, quads, xs_c, ys_u)             # N

    # ---- 环带内边界：U 形折线，极角单调递增 0 -> pi ----
    pts = [(b, 0.0)]
    pts += [(b, y) for y in ys_c[1:]]              # x=b, 0..a（E 块右边）
    pts += [(b, y) for y in ys_u[1:]]              # x=b, a..b（立柱外侧面）
    pts += [(x, b) for x in xs_r[::-1][1:]]        # y=b, b..a（立柱顶面）
    pts += [(x, b) for x in xs_c[::-1][1:]]        # y=b, a..-a（N 块顶边）
    pts += [(x, b) for x in xs_l[::-1][1:]]        # y=b, -a..-b
    pts += [(-b, y) for y in ys_u[::-1][1:]]       # x=-b, b..a
    pts += [(-b, y) for y in ys_c[::-1][1:]]       # x=-b, a..0

    poly = [pts[0]]
    for p in pts[1:]:
        if abs(p[0] - poly[-1][0]) > 1e-12 or abs(p[1] - poly[-1][1]) > 1e-12:
            poly.append(p)
    poly = np.asarray(poly, float)

    ang = np.mod(np.arctan2(poly[:, 1], poly[:, 0]), 2.0 * np.pi)
    if np.any(np.diff(ang) <= 0.0):
        raise RuntimeError("inner boundary is not monotone in polar angle")

    inner = [nodes.add(x, y) for x, y in poly]

    # ---- 外边界：半圆，等角度外接正多边形（弦中点严格落在 Rext 上）----
    m = len(poly)
    th = np.linspace(0.0, np.pi, m)
    rc = rext / np.cos(0.5 * (th[1] - th[0]))
    outer = np.column_stack([rc * np.cos(th), rc * np.sin(th)])

    # ---- 环带 ----
    r_in = np.hypot(poly[:, 0], poly[:, 1])
    frac, nring, growth = ring_fractions(float(rext - r_in.mean()), h_near, h_far)
    prev = inner
    for s in frac:
        cur_xy = (1.0 - s) * poly + s * outer
        cur = [nodes.add(x, y) for x, y in cur_xy]
        for i in range(m - 1):
            quads.append((prev[i], cur[i], cur[i + 1], prev[i + 1]))
        prev = cur

    return nodes, quads, poly, dict(n=nring, growth=growth,
                                    nc=nc, na=na, n_side=m, n_out=m - 1,
                                    rc=rc, isym=1)


# --------------------------------------------------------------------------- #
# 边界边 -> 闭合环（统一 CCW）
# --------------------------------------------------------------------------- #
def boundary_loops(quads):
    cnt = defaultdict(int)
    for q in quads:
        for a, b in ((q[0], q[1]), (q[1], q[2]), (q[2], q[3]), (q[3], q[0])):
            cnt[(a, b)] += 1

    nxt = {}
    for (a, b), c in cnt.items():
        if (b, a) not in cnt:
            if c != 1:
                raise RuntimeError("edge %s used %d times" % ((a, b), c))
            if a in nxt:
                raise RuntimeError("non-manifold boundary at node %d" % a)
            nxt[a] = b

    loops, seen = [], set()
    for start in nxt:
        if start in seen:
            continue
        loop, cur = [start], start
        seen.add(start)
        while True:
            cur = nxt.get(cur)
            if cur is None or cur == start or cur in seen:
                break
            loop.append(cur)
            seen.add(cur)
        if len(loop) >= 3:
            loops.append(loop)
    return loops


def orient_ccw(loops, X):
    out = []
    for lp in loops:
        p = X[np.asarray(lp)][:, :2]
        out.append(lp if poly_area(p) > 0 else lp[::-1])
    return out


# --------------------------------------------------------------------------- #
# 写出 + 自检
# --------------------------------------------------------------------------- #
def write_fs(path, nodes, quads, bdy, isym=0):
    with open(path, "w") as f:
        f.write("%d %d %d %d\n" % (isym, len(nodes.X), len(quads), len(bdy)))
        for i, (x, y, z) in enumerate(nodes.X, 1):
            f.write("%d %.6f %.6f %.6f\n" % (i, x, y, z))
        f.write("0 0 0 0\n")
        for q in quads:
            # 反序 -> 面板法向 -z，与官方范例（TestCases/10_QTF_SOFTWIND）一致
            f.write("%d %d %d %d\n" % (q[0] + 1, q[3] + 1, q[2] + 1, q[1] + 1))
        for a, b in bdy:
            f.write("%d %d\n" % (a + 1, b + 1))
        f.write("0 0 0 0\n")


def panel_geom(X, q):
    """与 Fortran CALC_PANEL_PROPERTIES 完全一致的面元几何。"""
    x1, x2, x3, x4 = X[q[0]], X[q[1]], X[q[2]], X[q[3]]
    n1 = np.cross(x2 - x1, x4 - x2)
    n2 = np.cross(x4 - x3, x2 - x3)
    nn = n1 + n2
    area = 0.5 * np.linalg.norm(np.cross(x2 - x1, x4 - x2)) + \
        0.5 * np.linalg.norm(np.cross(x4 - x3, x2 - x3))
    nrm = nn / np.linalg.norm(nn)
    xm = (x1 + x2 + x4) / 3.0 * (0.5 * np.linalg.norm(np.cross(x2 - x1, x4 - x2))) / area + \
         (x2 + x3 + x4) / 3.0 * (0.5 * np.linalg.norm(np.cross(x4 - x3, x2 - x3))) / area
    return nrm, area, xm


def validate(path, a, b, rext, wl_perimeter, n_out=None, half=False):
    """按 Fortran 读法回读文件并做几何自检。"""
    with open(path) as f:
        lines = f.read().splitlines()
    isym, npnt, npan, nline = [int(v) for v in lines[0].split()]
    X = np.array([[float(t) for t in l.split()][1:4]
                  for l in lines[1:1 + npnt]])
    P = np.array([[int(t) for t in l.split()] for l in lines[2 + npnt:2 + npnt + npan]]) - 1
    B = np.array([[int(t) for t in l.split()] for l in lines[2 + npnt + npan:2 + npnt + npan + nline]]) - 1

    rep = {}
    rep["isym"], rep["npoints"], rep["npanels"], rep["nbdy"] = isym, npnt, npan, nline

    nz, areas, edge = [], [], []
    for q in P:
        nrm, ar, _ = panel_geom(X, q)
        nz.append(nrm[2])
        areas.append(ar)
        for i in range(4):
            edge.append(np.linalg.norm(X[q[i]] - X[q[(i + 1) % 4]]))
    nz, areas, edge = np.asarray(nz), np.asarray(areas), np.asarray(edge)
    rep["normal_z_min"] = nz.min()
    rep["area_min"], rep["area_max"], rep["area_sum"] = areas.min(), areas.max(), areas.sum()
    rep["edge_min"], rep["edge_max"] = edge.min(), edge.max()

    # 边界：环闭合、长度核对
    r = np.hypot(X[:, 0], X[:, 1])
    seg = np.linalg.norm(X[B[:, 1], :2] - X[B[:, 0], :2], axis=1)
    rep["bdy_len"] = seg.sum()
    rep["bdy_r_min"], rep["bdy_r_max"] = r[B.ravel()].min(), r[B.ravel()].max()

    # 与 Fortran CALC_BDY_LINE_PROPERTIES 一致：用弦中点半径判定外圆边界
    xm = 0.5 * (X[B[:, 0], :2] + X[B[:, 1], :2])
    rm = np.hypot(xm[:, 0], xm[:, 1])
    outer = np.abs(rm - rext) < 0.01
    rep["outer_segments"] = int(outer.sum())
    rep["outer_expected"] = n_out if n_out else -1
    rep["outer_dev_max"] = float(np.abs(rm[outer] - rext).max()) if outer.any() else np.inf
    rep["outer_len"] = seg[outer].sum()
    rep["expected_outer_len"] = np.pi * rext if half else 2 * np.pi * rext
    rep["hole_len"] = seg[~outer].sum()
    # 半域时对称面（y=0）也是边界，需从"孔周长"里剔除，才能与体水线比较
    sym = (np.abs(X[B[:, 0], 1]) < 1e-9) & (np.abs(X[B[:, 1], 1]) < 1e-9)
    rep["sym_len"] = seg[sym].sum()
    rep["hole_only"] = rep["hole_len"] - rep["sym_len"]

    # 四边形质量：最小内角
    amin = 90.0
    for q in P:
        for i in range(4):
            u = X[q[(i + 1) % 4], :2] - X[q[i], :2]
            v = X[q[(i + 3) % 4], :2] - X[q[i], :2]
            c = np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v) + 1e-30)
            amin = min(amin, np.degrees(np.arccos(np.clip(c, -1, 1))))
    rep["min_angle"] = amin

    # 面积核对：半域为 πR²/2，全圆为 πR²；各减去立柱 footprint
    if half:
        rep["area_expected"] = 0.5 * np.pi * rext ** 2 - 2 * (b - a) ** 2
    else:
        rep["area_expected"] = np.pi * rext ** 2 - 4 * (b - a) ** 2
    rep["wl_perimeter"] = wl_perimeter

    ok = (abs(rep["normal_z_min"] + 1) < 1e-6 and
          abs(rep["area_sum"] - rep["area_expected"]) / rep["area_expected"] < 0.02 and
          abs(rep["outer_len"] - rep["expected_outer_len"]) / rep["expected_outer_len"] < 1e-3 and
          (n_out is None or rep["outer_segments"] == n_out) and
          rep["min_angle"] > 20.0)
    rep["ok"] = bool(ok)
    return rep


def plot(path, a, b, rext, png):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception:
        return False
    with open(path) as f:
        lines = f.read().splitlines()
    isym, npnt, npan, nline = [int(v) for v in lines[0].split()]
    X = np.array([[float(t) for t in l.split()][1:4] for l in lines[1:1 + npnt]])
    P = np.array([[int(t) for t in l.split()] for l in lines[2 + npnt:2 + npnt + npan]]) - 1

    fig, ax = plt.subplots(1, 2, figsize=(12.5, 5.6))
    for p in P:
        q = np.vstack([X[p, :2], X[p[0], :2]])
        ax[0].plot(q[:, 0], q[:, 1], "-", lw=0.15, color="#3b6ea5")
    ax[0].set_aspect("equal")
    ax[0].set_title("free-surface mesh: %d panels, Rext=%.0f m" % (len(P), rext))

    sel = (np.abs(X[:, 0]) < b + 25) & (np.abs(X[:, 1]) < b + 25)
    for p in P[np.all(sel[P], axis=1)]:
        q = np.vstack([X[p, :2], X[p[0], :2]])
        ax[1].plot(q[:, 0], q[:, 1], "-", lw=0.35, color="#3b6ea5")
    ax[1].add_patch(plt.Rectangle((a, a), b - a, b - a, fill=False, ec="r", lw=1.2, ls="--"))
    ax[1].set_aspect("equal")
    ax[1].set_title("zoom near column (dashed = body waterline box)")
    fig.tight_layout()
    fig.savefig(png, dpi=120)
    plt.close(fig)
    return True


# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(description="generate NEMOH QTF free-surface mesh")
    ap.add_argument("bodymesh", help="body mesh (Nemoh static format)")
    ap.add_argument("-o", "--out", required=True, help="output FS mesh file")
    ap.add_argument("--rext", type=float, default=150.0, help="outer radius (m)")
    ap.add_argument("--h-center", type=float, default=2.8, help="cell size in the central square (m)")
    ap.add_argument("--h-arm", type=float, default=1.6, help="cell size in the arms between columns (m)")
    ap.add_argument("--h-near", type=float, default=3.4, help="first ring layer thickness (m)")
    ap.add_argument("--h-far", type=float, default=3.8, help="last ring layer thickness (m)")
    ap.add_argument("--wmin", type=float, default=0.0, help="lowest QTF omega (rad/s), for resolution check")
    ap.add_argument("--wmax", type=float, default=0.0, help="highest QTF omega (rad/s), for resolution check")
    ap.add_argument("--hole-offset", type=float, default=0.0,
                    help="inflate the column hole by this much (m).  The QTF free-surface "
                         "line integral is evaluated on the hole boundary; if that boundary "
                         "coincides with the body waterline the first-order potential there is "
                         "singular (NaN), so keep this at about one body panel size")
    ap.add_argument("--png", default="", help="optional preview image")
    args = ap.parse_args()

    isym, Xb, Pb = read_nemoh_mesh(args.bodymesh)
    loops = waterline_loops(Xb, Pb)
    if not loops:
        sys.exit("no waterline loop found at z=0")

    rects = []
    for lp in loops:
        p = Xb[lp, :2]
        x0, x1, y0, y1 = p[:, 0].min(), p[:, 0].max(), p[:, 1].min(), p[:, 1].max()
        dev = np.minimum.reduce([np.abs(p[:, 0] - x0), np.abs(p[:, 0] - x1),
                                 np.abs(p[:, 1] - y0), np.abs(p[:, 1] - y1)]).max()
        rects.append((x0, x1, y0, y1, dev, lp))
        if isym == 1:                       # 半模：镜像出另一半
            rects.append((x0, x1, -y1, -y0, dev, lp))

    # 立柱 footprint 的径向范围
    a_vals = sorted({round(min(abs(r[0]), abs(r[1])), 6) for r in rects})
    b_vals = sorted({round(max(abs(r[0]), abs(r[1])), 6) for r in rects})
    if len(a_vals) != 1 or len(b_vals) != 1:
        sys.exit("waterline boxes are not congruent in radius: a=%s b=%s" % (a_vals, b_vals))
    a, b = a_vals[0], b_vals[0]

    dev = max(r[4] for r in rects)
    print("[waterline] %d loop(s) (ISym=%d), footprint radius %.3f..%.3f m, "
          "outer bbox deviation %.3f m" % (len(loops), isym, a, b, dev))
    if dev > 0.1 * (b - a):
        print("[warn] waterline is not close to an axis-aligned rectangle; "
              "the hole will be the bounding box (deviation %.2f m)" % dev)

    if args.rext <= b * 1.2:
        sys.exit("Rext=%.1f must be clearly larger than the body footprint (%.1f)"
                 % (args.rext, b))

    ah = a - args.hole_offset          # 孔比立柱 footprint 略大，避免与体网格水线重合
    bh = b + args.hole_offset
    if args.hole_offset > 0:
        print("[hole] inflated by %.2f m -> hole radius %.2f..%.2f m"
              % (args.hole_offset, ah, bh))
    half = (isym == 1)
    if half:
        nodes, quads, outline, meta = build_mesh_half(ah, bh, args.rext,
                                                      args.h_center, args.h_arm,
                                                      args.h_near, args.h_far)
    else:
        nodes, quads, outline, meta = build_mesh(ah, bh, args.rext,
                                                 args.h_center, args.h_arm,
                                                 args.h_near, args.h_far)
    loops_b = orient_ccw(boundary_loops(quads), np.asarray(nodes.X))
    bdy = []
    for lp in loops_b:
        for i in range(len(lp)):
            bdy.append((lp[i], lp[(i + 1) % len(lp)]))

    write_fs(args.out, nodes, quads, bdy, isym=1 if half else 0)

    # 体网格水线周长（半模要乘 2），用来核对孔的周长
    wl_per = 0.0
    for lp in loops:
        q = Xb[np.append(lp, lp[0]), :2]
        wl_per += np.linalg.norm(np.diff(q, axis=0), axis=1).sum()
    wl_per *= (2 if isym == 1 else 1)
    if half:
        wl_per *= 0.5            # 半域的孔只对应半个水线，不必翻倍
    rep = validate(args.out, ah, bh, args.rext, wl_per, meta["n_out"], half=half)

    # 分辨率判据：Δω_max 对应差频波长
    print("[mesh] nodes %d, panels %d, bdy segments %d, boundary loops %d"
          % (rep["npoints"], rep["npanels"], rep["nbdy"], len(loops_b)))
    print("[mesh] ring layers %d (growth %.4f), centre/arm divisions %d/%d, side nodes %d"
          % (meta["n"], meta["growth"], meta["nc"], meta["na"], meta["n_side"]))
    print("[geom] area %.1f m2 (analytic %.1f, %.2f%% off), panel %.2f..%.2f m2, "
          "edge %.2f..%.2f m" % (rep["area_sum"], rep["area_expected"],
                                 100 * (rep["area_sum"] / rep["area_expected"] - 1),
                                 rep["area_min"], rep["area_max"],
                                 rep["edge_min"], rep["edge_max"]))
    print("[bdy ] normal_z min %.6f (want -1); outer length %.2f m vs 2*pi*R %.2f m"
          % (rep["normal_z_min"], rep["outer_len"], rep["expected_outer_len"]))
    print("[bdy ] outer segments detected by |XM|-R < 0.01: %d (expect %d), max |dev| %.4f m"
          % (rep["outer_segments"], rep["outer_expected"], rep["outer_dev_max"]))
    print("[bdy ] hole perimeter %.1f m vs body waterline %.1f m (%+.1f%%, "
          "sharp corners instead of the fillet; symmetry-plane line %.1f m excluded)" %
          (rep["hole_only"], rep["wl_perimeter"],
           100 * (rep["hole_only"] / rep["wl_perimeter"] - 1), rep["sym_len"]))
    print("[qual] min interior angle %.1f deg" % rep["min_angle"])
    if args.wmax > args.wmin > 0:
        dw = args.wmax - args.wmin
        sw = args.wmax + args.wmin
        g = 9.81
        kd = dw * sw / g                     # 最大差频波数
        lam = 2 * np.pi / kd
        h_typ = np.sqrt(rep["area_sum"] / rep["npanels"])
        print("[reso] dw_max = %.4f rad/s -> lambda_diff = %.2f m; mean panel %.2f m "
              "= %.1f pts/lambda (target >= 4)" % (dw, lam, h_typ, lam / h_typ))
    print("[check] %s" % ("PASS" if rep["ok"] else "FAIL"))

    if args.png and plot(args.out, a, b, args.rext, args.png):
        print("[png] %s" % args.png)
    return 0 if rep["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
