# -*- coding: utf-8 -*-
"""
25_redraw_fig5d_v3.py — Fig. 5d v3（Reviewer 3：软化因果措辞 + 年龄/数字修正）

v1: 六框蛇形，但顺序为 ...Primed enhancers → Loss of clock licence，与图注 (d)
    的因果方向相反；且把 1,122（全部 DA 峰）标为 "open"（实际 821 开放）；
    padj 3e-9 属 NR1D1 而非整条通路；"motor-neuron decline" 本研究未测。
v2: 五框，顺序严格对齐图注 (d)：
   ①Ageing → ②Clock repressor-arm collapse → ③Loss of clock licence
   ↓ ④Senescence enhancers open（1,122 DA peaks；821 opening；>90% primed, OR 1.85–2.55）
   ← ⑤FAP senescence & fibrotic niche（IL6·PRG4·ADAMTS16↑）
   底栏 myonuclear niche 条不变。全部正交箭头、零交叉。
输出：panels_600dpi/p_model_600.png（600 dpi，7.4×3.6 in）。
"""
import os
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle
import numpy as np

ROOT = r"D:/workbuddy/outputs/2026-10-25-20-23-31"
RES = os.path.join(ROOT, "results", "GSE268953")
PAN = os.path.join(RES, "panels_600dpi")
OUT = os.path.join(PAN, "p_model_600.png")
OLD = os.path.join(RES, "_archive", "p_model_600_v1_six_box_snake.png")

if os.path.exists(OUT) and not os.path.exists(OLD):
    shutil.copy2(OUT, OLD)
    print("v1 面板已备份 ->", OLD)

COLX = [0.025, 0.365, 0.705]
BW, BH = 0.275, 0.30
ROW1_Y = 0.615
ROW2_Y = 0.245
STRIP_Y = 0.052
STRIP_H = 0.055

# span: 跨列数（1 或 2）
BOXES = [
    dict(col=0, row=1, span=1, fill="#ECECEC", accent="#9E9E9E", icon="hourglass", num=1,
         title="AGEING",
         lines=[("n", "donors 60\u201377 vs 19\u201327 y"), ("n", "n = 5 + 5")]),
    dict(col=1, row=1, span=1, fill="#D6EAF8", accent="#2E86C1", icon="clock", num=2,
         title="CLOCK REPRESSOR-ARM\nCOLLAPSE",
         lines=[("i", "NR1D1 · PER1 · PER3 · DBP \u2193"),
                ("n", "NR1D1 padj 3\u00d710\u207b\u2079")]),
    dict(col=2, row=1, span=1, fill="#FCF3CF", accent="#B7950B", icon="takeover", num=3,
         title="CLOCK REPRESSOR OUTPUT REDUCED",
         lines=[("mix", [("AP-1 · CEBP · ", False), ("NFIA", True)]),
                ("n", "motifs enriched at open enhancers")]),
    dict(col=1, row=2, span=2, fill="#FADBD8", accent="#CB4335", icon="secretion", num=4,
         title="SASP / FIBROTIC ENHANCERS OPEN",
         lines=[("n", "1,122 DA peaks, 821 opening"),
                ("n", "90.4% chromatin-primed (Fisher OR 2.17)")]),
    dict(col=0, row=2, span=1, fill="#F5B7B1", accent="#922B21", icon="cell", num=5,
         title="FAP SENESCENCE &\nFIBROTIC NICHE",
         lines=[("i", "IL6 · PRG4 · ADAMTS16 \u2191")]),
]

INK = "#2C3E50"
EDGE = "#5D6D7E"

fig = plt.figure(figsize=(7.4, 3.6))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 1.005)
ax.set_ylim(0, 1)
ax.axis("off")
ax.set_title("Working model (correlative; causal steps not functionally validated): clock repressor decline is associated with senescence-enhancer opening in aged FAPs",
             fontsize=10.5, fontweight="bold", color=INK, pad=8)

RENDERER = None


def _text_w(s, fontsize, italic=False, bold=False):
    """量字符串宽度（axes 坐标），用于混排文本续接。"""
    t = ax.text(0, -0.1, s, fontsize=fontsize,
                fontstyle="italic" if italic else "normal",
                fontweight="bold" if bold else "normal")
    global RENDERER
    if RENDERER is None:
        fig.canvas.draw()
        RENDERER = fig.canvas.get_renderer()
    w_px = t.get_window_extent(RENDERER).width
    t.remove()
    inv = ax.transData.inverted()
    x1 = inv.transform((w_px, 0))[0]
    x0 = inv.transform((0, 0))[0]
    return x1 - x0


def draw_mixed(cx_or_x, y, segs, fontsize, centered=False, color="#424949"):
    """segs: [(text, italic, bold)]；centered=True 时以 cx_or_x 为中心。"""
    total = sum(_text_w(s, fontsize, it, b) for s, it, b in segs)
    x = cx_or_x - total / 2 if centered else cx_or_x
    for s, it, b in segs:
        ax.text(x, y, s, fontsize=fontsize, color=color,
                fontstyle="italic" if it else "normal",
                fontweight="bold" if b else "normal",
                ha="left", va="center", zorder=5)
        x += _text_w(s, fontsize, it, b)


def box_geom(b):
    x = COLX[b["col"]]
    w = BW * b["span"] + 0.065 * (b["span"] - 1)
    y = ROW1_Y if b["row"] == 1 else ROW2_Y
    return x, y, w


def draw_box(b):
    x, y, w = box_geom(b)
    ax.add_patch(FancyBboxPatch(
        (x + 0.014, y - BH / 2), w - 0.014, BH,
        boxstyle="round,pad=0.004,rounding_size=0.016",
        facecolor=b["fill"], edgecolor=EDGE, linewidth=0.9, zorder=2))
    ax.add_patch(plt.Rectangle(
        (x + 0.014, y - BH / 2), 0.009, BH,
        facecolor=b["accent"], edgecolor="none", zorder=3))
    cx, cy, r = x + 0.014 + 0.0135, y + BH / 2 - 0.028, 0.0135
    ax.add_patch(Circle((cx, cy), r, facecolor=b["accent"], edgecolor="white",
                        linewidth=0.8, zorder=5))
    ax.text(cx, cy, str(b["num"]), ha="center", va="center", fontsize=6.2,
            color="white", fontweight="bold", zorder=6)

    tx = x + 0.034
    title_lines = b["title"].split("\n")
    nlines = len(title_lines) + len(b["lines"])
    step = 0.030
    ty0 = y + (step * (nlines - 1)) / 2 - 0.004
    for k, tl in enumerate(title_lines):
        ax.text(tx, ty0 - step * k, tl, fontsize=7.0, fontweight="bold",
                color=INK, ha="left", va="center", zorder=5)
    ty1 = ty0 - step * len(title_lines)
    for k, (style, s) in enumerate(b["lines"]):
        yy = ty1 - step * k
        if style == "mix":  # [(text, italic)] 混排（基因符号斜体）
            draw_mixed(tx, yy, [(t, it, False) for t, it in s], fontsize=6.8)
            continue
        ax.text(tx, yy, s, fontsize=6.8,
                fontstyle="italic" if style == "i" else "normal",
                color="#424949", ha="left", va="center", zorder=5)
    return x, y, w


def arrow(p0, p1):
    ax.add_patch(FancyArrowPatch(
        p0, p1, arrowstyle="-|>", mutation_scale=11,
        linewidth=1.3, color=EDGE, shrinkA=0, shrinkB=0, zorder=4))


geo = {}
for b in BOXES:
    geo[b["num"]] = draw_box(b)

G = 0.018
# 1 -> 2 -> 3（上排，左→右）
arrow((COLX[0] + BW + G, ROW1_Y), (COLX[1] - G + 0.014, ROW1_Y))
arrow((COLX[1] + BW + G, ROW1_Y), (COLX[2] - G + 0.014, ROW1_Y))
# 3 ↓ 4（同列垂直）
arrow((COLX[2] + BW / 2, ROW1_Y - BH / 2 - 0.004), (COLX[2] + BW / 2, ROW2_Y + BH / 2 + 0.004))
# 4 -> 5（下排，右→左）
x4, _, _ = geo[4]
arrow((x4 + 0.014 - 0.006, ROW2_Y), (COLX[0] + BW + G, ROW2_Y))

# 底部通栏
sy = STRIP_Y - STRIP_H / 2
ax.add_patch(FancyBboxPatch(
    (COLX[0] + 0.014, sy), COLX[2] + BW - COLX[0] - 0.014, STRIP_H,
    boxstyle="round,pad=0.004,rounding_size=0.012",
    facecolor="#E8F8F5", edgecolor="#76A5AF", linewidth=0.8, zorder=2))
ax.text((COLX[0] + COLX[2] + BW) / 2, STRIP_Y, "", zorder=5)
draw_mixed((COLX[0] + COLX[2] + BW) / 2, STRIP_Y,
           [("Myonuclear niche:  glycolytic / sarcomeric decline  ·  ", False, False),
            ("MUSK", True, False),
            (" up-regulation", False, False)],
           fontsize=7.2, centered=True, color="#0E6251")

IC = "#4A545C"


def icon_hourglass(cx, cy, s=0.011):
    w, h = s * 0.72, s
    ax.plot([cx - w, cx + w], [cy + h, cy + h], color=IC, lw=1.0, zorder=5)
    ax.plot([cx - w, cx + w], [cy - h, cy - h], color=IC, lw=1.0, zorder=5)
    ax.plot([cx - w, cx, cx + w], [cy + h, cy, cy - h], color=IC, lw=1.0, zorder=5)
    ax.plot([cx - w, cx, cx + w], [cy - h, cy, cy + h], color=IC, lw=1.0, zorder=5)
    ax.add_patch(plt.Polygon([(cx - w * 0.45, cy + h * 0.55), (cx + w * 0.45, cy + h * 0.55),
                              (cx, cy + h * 0.05)], closed=True, color=IC, zorder=5))


def icon_clock(cx, cy, r=0.0115):
    ax.add_patch(Circle((cx, cy), r, facecolor="white", edgecolor=IC, lw=1.1, zorder=5))
    ax.plot([cx, cx], [cy, cy + r * 0.72], color=IC, lw=1.1, zorder=6)
    ax.plot([cx, cx + r * 0.55], [cy, cy], color=IC, lw=1.1, zorder=6)


def icon_nucleosome(cx, cy, s=0.055):
    xs = np.linspace(cx - s / 2, cx + s / 2, 60)
    ys = cy + 0.004 * np.sin(14 * np.pi * (xs - xs[0]) / s)
    ax.plot(xs, ys, color=IC, lw=0.9, zorder=5)
    for fx in (-0.28, 0.0, 0.28):
        ax.add_patch(Circle((cx + fx * s, cy), 0.0072, facecolor="white",
                            edgecolor=IC, lw=1.0, zorder=6))


def icon_takeover(cx, cy):
    for k in (-1, 0, 1):
        ax.annotate("", xy=(cx + 0.020, cy + k * 0.008), xytext=(cx - 0.016, cy + k * 0.008),
                    arrowprops=dict(arrowstyle="-|>", color=IC, lw=1.0), zorder=6)


def icon_secretion(cx, cy, r=0.0095):
    ax.add_patch(Circle((cx - r * 1.1, cy), r, facecolor="white", edgecolor=IC, lw=1.0, zorder=5))
    for k, (dx, dy) in enumerate([(1.5, 0.55), (1.75, 0.0), (1.5, -0.55)]):
        rr = r * (0.42 - 0.09 * k)
        ax.add_patch(Circle((cx - r * 1.1 + dx * r, cy + dy * r), rr, color=IC, zorder=6))


def icon_cell(cx, cy, rx=0.016, ry=0.012):
    t = np.linspace(0, 2 * np.pi, 80)
    wob = 1 + 0.13 * np.sin(3 * t)
    ax.fill(cx + rx * wob * np.cos(t), cy + ry * wob * np.sin(t),
            facecolor="white", edgecolor=IC, lw=1.0, zorder=5)
    ax.add_patch(Circle((cx + rx * 0.25, cy), 0.0048, facecolor=IC, edgecolor="none", zorder=6))


ICON_FN = dict(hourglass=icon_hourglass, clock=icon_clock, nucleosome=icon_nucleosome,
               takeover=icon_takeover, secretion=icon_secretion, cell=icon_cell)

for b in BOXES:
    x, y, w = box_geom(b)
    ICON_FN[b["icon"]](x + w - 0.026, y + BH / 2 - 0.032)

fig.savefig(OUT, dpi=600, facecolor="white")
plt.close(fig)
from PIL import Image
print("已生成", OUT, Image.open(OUT).size)
