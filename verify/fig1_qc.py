#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""fig1_qc.py — Figure 1 geometry + connection-semantics gate (v0.6 redraw).

Runs d4_scripts/d7_figures.py headless, captures the Figure 1 canvas, then checks
  C1  no two boxes overlap
  C2  every box text fits inside its box (>=0.9 mm margin) / labels do not cover boxes
  C4  no arrow segment crosses a box or a text
  C5  no two texts overlap
  L1  every link starts at a source or cohort box and ends at an analysis box
      (the only analysis->analysis link allowed is Lauren interaction -> expanded model)
  L2  the required connection list of the redraw spec (review 2.4) is present, no duplicates
Exit code 0 = PASS, 1 = FAIL.
"""
import sys, os, runpy, pathlib
import matplotlib
matplotlib.use("Agg")
import matplotlib.figure as mfig

sys.stdout.reconfigure(encoding="utf-8")
VERIFY_DIR = pathlib.Path(__file__).resolve().parent
REPO = str(VERIFY_DIR.parent)
SCRIPT = os.path.join(REPO, "d4_scripts", "d7_figures.py")

captured = {}
orig = mfig.Figure.savefig
def hook(self, *a, **k):
    if "Figure1" in str(a[0] if a else ""):
        captured["fig"] = self
    return orig(self, *a, **k)
mfig.Figure.savefig = hook
runpy.run_path(SCRIPT, run_name="__main__")
mfig.Figure.savefig = orig
fig = captured["fig"]
fig.canvas.draw()
ren = fig.canvas.get_renderer()
ax = fig.axes[0]
inv = ax.transData.inverted()


def dbox(bb):
    (x0, y0) = inv.transform((bb.x0, bb.y0)); (x1, y1) = inv.transform((bb.x1, bb.y1))
    return min(x0, x1), min(y0, y1), max(x0, x1), max(y0, y1)


boxes = [(nid, dbox(p.get_window_extent(ren))) for nid, p in fig._f1_boxes]
texts = [(tid, dbox(t.get_window_extent(ren))) for tid, t in fig._f1_texts]
errs = []

# C1 box overlap
for i in range(len(boxes)):
    for j in range(i + 1, len(boxes)):
        a, b = boxes[i][1], boxes[j][1]
        if min(a[2], b[2]) - max(a[0], b[0]) > 0 and min(a[3], b[3]) - max(a[1], b[1]) > 0:
            errs.append(f"C1 box overlap {boxes[i][0]} & {boxes[j][0]}")
# C2 text margins
for tid, tb in texts:
    cx, cy = (tb[0] + tb[2]) / 2, (tb[1] + tb[3]) / 2
    home = [b for _, b in boxes if b[0] <= cx <= b[2] and b[1] <= cy <= b[3]]
    if not home:
        for nid, b in boxes:
            if min(tb[2], b[2]) > max(tb[0], b[0]) and min(tb[3], b[3]) > max(tb[1], b[1]):
                errs.append(f"C2 label overlaps box {nid}: {tid}")
        continue
    b = min(home, key=lambda z: (z[2] - z[0]) * (z[3] - z[1]))
    m = min(tb[0] - b[0], b[2] - tb[2], tb[1] - b[1], b[3] - tb[3])
    if m < 0.9:
        errs.append(f"C2 margin {m:.2f} mm in {tid}")
# C5 text overlap
for i in range(len(texts)):
    for j in range(i + 1, len(texts)):
        a, b = texts[i][1], texts[j][1]
        if min(a[2], b[2]) > max(a[0], b[0]) and min(a[3], b[3]) > max(a[1], b[1]):
            errs.append(f"C5 text overlap {texts[i][0]} vs {texts[j][0]}")


def seg_rect(x0, y0, x1, y1, r, pad=0.6):
    xmin, ymin, xmax, ymax = r[0] - pad, r[1] - pad, r[2] + pad, r[3] + pad
    dx, dy = x1 - x0, y1 - y0
    p = [-dx, dx, -dy, dy]; q = [x0 - xmin, xmax - x0, y0 - ymin, ymax - y0]
    u1, u2 = 0.0, 1.0
    for pi, qi in zip(p, q):
        if pi == 0:
            if qi < 0:
                return False
        else:
            t = qi / pi
            if pi < 0:
                u1 = max(u1, t)
            else:
                u2 = min(u2, t)
            if u1 > u2:
                return False
    return True


# C4 arrows vs boxes/text; C3 minimum segment length
for e in fig._f1_edges:
    pts = e["pts"]
    for (x0, y0), (x1, y1) in zip(pts[:-1], pts[1:]):
        if abs(x1 - x0) + abs(y1 - y0) < 1.2:
            errs.append(f"C3 short segment {e['src']}->{e['dst']} ({x0},{y0})-({x1},{y1})")
        for nid, b in boxes:
            if nid in (e["src"], e["dst"]):
                bb = (b[0] + 0.4, b[1] + 0.4, b[2] - 0.4, b[3] - 0.4)
                if seg_rect(x0, y0, x1, y1, bb, 0):
                    errs.append(f"C4 {e['src']}->{e['dst']} crosses own box {nid}")
            elif seg_rect(x0, y0, x1, y1, b, 0.6):
                errs.append(f"C4 {e['src']}->{e['dst']} hits box {nid} seg=({x0:.1f},{y0:.1f})-({x1:.1f},{y1:.1f})")
        for tid, tb in texts:
            if seg_rect(x0, y0, x1, y1, tb, 0.15):
                errs.append(f"C4 {e['src']}->{e['dst']} hits text {tid} seg=({x0:.1f},{y0:.1f})-({x1:.1f},{y1:.1f})")

# L1 link types
TYPE = {nid: v[4] for nid, v in fig._f1_nodes.items()}
for e in fig._f1_edges:
    s, d = TYPE[e["src"]], TYPE[e["dst"]]
    ok = (s in ("src", "cohort") and d in ("cohort", "pre", "post")) or \
         (s == "pre" and d == "pre" and (e["src"], e["dst"]) == ("C5", "C6"))
    if not ok:
        errs.append(f"L1 invalid link {e['src']}({s})->{e['dst']}({d})")

# L3 arrow endpoints must touch the boundary of their source/destination box
def on_edge(p, b, tol=0.9):
    x, y = p
    inside_x = b[0] - tol <= x <= b[2] + tol
    inside_y = b[1] - tol <= y <= b[3] + tol
    near_x = min(abs(x - b[0]), abs(x - b[2])) <= tol
    near_y = min(abs(y - b[1]), abs(y - b[3])) <= tol
    return inside_x and inside_y and (near_x or near_y)

bb = dict(boxes)
for e in fig._f1_edges:
    if not on_edge(e["pts"][0], bb[e["src"]]):
        errs.append(f"L3 start not on {e['src']} boundary: {e['pts'][0]}")
    if not on_edge(e["pts"][-1], bb[e["dst"]]):
        errs.append(f"L3 end not on {e['dst']} boundary: {e['pts'][-1]}")

# L2 required link list (review 2.4) + duplicates
REQ = [
    ("S_expr", "F450"), ("F450", "F415"), ("F415", "F411"), ("F411", "F369"),
    ("F450", "N35"), ("N35", "N32"), ("S_clin", "F411"),
    ("F369", "C1"), ("S_laur", "C5"), ("F369", "C5"), ("C5", "C6"),
    ("S_geo", "E1"), ("S_geo", "E3"), ("S_geo", "E4"),
    ("E1", "C3"), ("E3", "C3"), ("E4", "C3"),
    ("F369", "C4"), ("E1", "C4"), ("E3", "C4"), ("E4", "C4"),
    ("E1", "D1"), ("E3", "D1"), ("G33", "D1"), ("E3", "DS"),
    ("F369", "D4"), ("F369", "C6"), ("N32", "D5"), ("S_hpa", "D6"),
]
have = [(e["src"], e["dst"]) for e in fig._f1_edges]
for r in REQ:
    if r not in have:
        errs.append(f"L2 missing required link {r}")
if len(set(have)) != len(have):
    errs.append("L2 duplicate link present")

print(f"QC summary: boxes={len(boxes)} arrows={len(fig._f1_edges)} texts={len(texts)} | ERRORS={len(errs)}")
for e in errs:
    print("  -", e)
print("FIG1 STRICT QC:", "PASS" if not errs else "FAIL")
sys.exit(1 if errs else 0)
