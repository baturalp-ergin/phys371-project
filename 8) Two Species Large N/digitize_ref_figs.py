"""digitize_ref_figs.py - reference data for stage 8 (two species, large N).

Reads the vector graphics of [YY] = Yesil & Yalabik, PRE 93, 012123 (2016) from
../Article.pdf (page 2) and writes, into "Ref Figures/":
  YY_fig1.png, YY_fig2.png             raster crops (4x) for visual comparison
  YY_fig1_contours_digitized.json      the published 75 % / 25 % contour paths of Fig. 1,
                                       converted to (n1, n2) coordinates
  YY_fig2_digitized.csv                the nine published curves rho_{n1}(i) of Fig. 2
Both figures are vector paths in the PDF, so this is an exact read-out of the plotted
points, not a hand digitisation. Calibration: Fig. 2 y axis on the tick marks 0.2
(y = 672.96 pt) and 0.9 (y = 512.43 pt), x axis on the frame (0 at 78.10 pt, 100 at
287.74 pt); Fig. 1 on the four panel frames (0..N in both directions, N = 200).
Run from any folder:  python digitize_ref_figs.py
"""
import json, os, warnings
import numpy as np
warnings.filterwarnings("ignore")
import pymupdf

HERE = os.path.dirname(os.path.abspath(__file__))
PDF = os.path.join(HERE, "..", "Article.pdf")
OUT = os.path.join(HERE, "Ref Figures")


def fig2(page):
    dr = [x for x in page.get_drawings() if x["rect"].y0 > 480 and x["rect"].x1 < 300]
    curves = [x for x in dr if len(x["items"]) > 50]
    labels = [30, 40, 45, 50, 55, 60, 65, 70, 80]   # legend order = drawing order
    assert len(curves) == len(labels), "Fig. 2: expected nine curves"
    Y0, Y9, X0, X100 = 672.96, 512.43, 78.10, 287.74
    rows = []
    for lab, c in zip(labels, curves):
        pts = [c["items"][0][1]] + [it[-1] for it in c["items"]]
        for q in pts:
            rows.append((lab, (q.x - X0) / (X100 - X0) * 100.0,
                         0.2 + (Y0 - q.y) * 0.7 / (Y0 - Y9)))
    path = os.path.join(OUT, "YY_fig2_digitized.csv")
    with open(path, "w", newline="\n") as f:
        f.write("# [YY] Fig. 2 (N = 100, alpha1 = alpha2 = 1, beta = 0.2675), read from the vector paths "
                "of Article.pdf page 2 by digitize_ref_figs.py\n")
        f.write("# i_published: the published abscissa, which runs 0..99 (zero-based site index; our site i = i_published + 1)\n")
        f.write("# check: each complete curve sums to n1 - 1.00 over its 100 points, not n1 (the n1 = 30 curve has 99 points)\n")
        f.write("n1_label,i_published,rho\n")
        for lab, i, r in rows:
            f.write(f"{lab},{i:.3f},{r:.4f}\n")
    return rows


def fig1(page):
    dr = [x for x in page.get_drawings() if x["rect"].y1 < 135]
    frames = {"a": 61.69, "b": 119.53, "c": 177.37, "d": 235.21}
    W, Y0, H, N = 117.70 - 61.69, 117.95, 117.95 - 76.08, 200
    beta = {"a": [0.285, 0.285], "b": [0.275, 0.275], "c": [0.265, 0.265], "d": [0.265, 0.285]}
    out = {k: {"beta1_beta2": beta[k], "paths": []} for k in frames}
    for x in dr:
        if len(x["items"]) <= 8:
            continue
        r = x["rect"]
        pan = [k for k, v in frames.items() if v - 1 <= r.x0 <= v + W + 1][0]
        level = "75" if x["color"] == (1.0, 0.0, 0.0) else "25"
        sub, last = [], None
        for it in x["items"]:
            a, b = it[1], it[-1]
            if last is not None and (abs(a.x - last.x) > 0.05 or abs(a.y - last.y) > 0.05):
                out[pan]["paths"].append({"level": level, "pts": sub}); sub = []
            if not sub:
                sub.append([round((a.x - frames[pan]) / W * N, 2), round((Y0 - a.y) / H * N, 2)])
            sub.append([round((b.x - frames[pan]) / W * N, 2), round((Y0 - b.y) / H * N, 2)])
            last = b
        out[pan]["paths"].append({"level": level, "pts": sub})
    with open(os.path.join(OUT, "YY_fig1_contours_digitized.json"), "w") as f:
        json.dump({"source": "[YY] Fig. 1, Article.pdf page 2, vector paths; red = 75 %, green = 25 % "
                             "(caption: contours enclose approximately 75 % and 25 %)",
                   "N": N, "panels": out}, f, indent=1)
    return out


def main():
    os.makedirs(OUT, exist_ok=True)
    doc = pymupdf.open(PDF)
    page = doc[1]
    for name, clip in (("YY_fig1.png", (44, 66, 300, 196)), ("YY_fig2.png", (44, 500, 300, 760))):
        page.get_pixmap(matrix=pymupdf.Matrix(4, 4), clip=pymupdf.Rect(*clip)).save(os.path.join(OUT, name))
    rows = fig2(page)
    pans = fig1(page)
    a = np.array(rows)
    for lab in sorted(set(a[:, 0])):
        r = a[a[:, 0] == lab]
        print(f"Fig. 2  n1 = {int(lab):2d}: {len(r)} points, sum = {r[:, 2].sum():6.2f}")
    for k, v in pans.items():
        for p in v["paths"]:
            q = np.array(p["pts"])
            print(f"Fig. 1 ({k}) {v['beta1_beta2']} {p['level']} %: n1 {q[:,0].min():.0f}..{q[:,0].max():.0f}, "
                  f"n2 {q[:,1].min():.0f}..{q[:,1].max():.0f}, closed = {np.hypot(*(q[0]-q[-1])) < 1.5}")


if __name__ == "__main__":
    main()
