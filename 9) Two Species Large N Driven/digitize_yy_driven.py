"""digitize_yy_driven.py - reference data for stages 9 and 10 (two species, driven).

Reads the vector graphics of [YY] = Yesil & Yalabik, PRE 93, 012123 (2016), Figs. 3-12,
from ../Article.pdf and writes the plotted points exactly (not a hand digitisation):

  stage 9  -> "9) Two Species Large N Driven/Ref Figures/"   Figs. 3-8
  stage 10 -> "10) Two Species Pulse Response/Ref Figures/"   Figs. 9-12

Calibration: linear fit of the axis tick labels (label centre minus the measured label offset
of this PDF: +0.80 pt in x, +0.34 pt in y, checked on every frame of Figs. 2, 4-12, where the
first and last tick sit on the frame). Panels of Fig. 3 are calibrated on their frames (0..N).
Run from any folder:  python digitize_yy_driven.py
"""
import json, os, warnings
import numpy as np
warnings.filterwarnings("ignore")
import pymupdf

HERE = os.path.dirname(os.path.abspath(__file__))
CODE = os.path.dirname(HERE)
PDF = os.path.join(CODE, "Article.pdf")
OUT9 = os.path.join(CODE, "9) Two Species Large N Driven", "Ref Figures")
OUT10 = os.path.join(CODE, "10) Two Species Pulse Response", "Ref Figures")
DX, DY = 0.80, 0.34
RED, GREEN, BLUE, BLACK, MAG, CYAN = (1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 0, 0), (1, 0, 1), (0, 1, 1)


def cmap(c):
    return None if c is None else tuple(int(round(v)) for v in c)


def ticks(page, frame, xaxis):
    """Tick marks on the bottom (x) or left (y) edge of a frame."""
    x0, y0, x1, y1 = frame
    out = set()
    for d in page.get_drawings():
        for it in d["items"]:
            if it[0] != "l":
                continue
            a, b = it[1], it[2]
            if xaxis and abs(a.x - b.x) < 0.01 and 0.5 < abs(a.y - b.y) < 8 and x0 - 0.3 <= a.x <= x1 + 0.3 \
                    and abs(max(a.y, b.y) - y1) < 0.3:
                out.add(round(a.x, 3))
            if not xaxis and abs(a.y - b.y) < 0.01 and 0.5 < abs(a.x - b.x) < 8 and y0 - 0.3 <= a.y <= y1 + 0.3 \
                    and abs(min(a.x, b.x) - x0) < 0.3:
                out.add(round(a.y, 3))
    return np.array(sorted(out))


def axis(pairs, xaxis, tk):
    """Pair every numeric tick label with its tick mark (nearest within 3 pt) and fit."""
    v, c = [], []
    for val, centre in pairs:
        if len(tk):
            k = np.argmin(np.abs(tk - centre))
            if abs(tk[k] - centre) < 3:
                v.append(val); c.append(tk[k]); continue
        v.append(val); c.append(centre - (DX if xaxis else DY))
    v, c = np.array(v, float), np.array(c, float)
    a, b = np.polyfit(c, v, 1)
    res = np.abs(a * c + b - v).max()
    return (lambda px: a * np.asarray(px) + b), res


def words(page, box):
    x0, y0, x1, y1 = box
    return [w for w in page.get_text("words") if x0 <= w[0] and w[2] <= x1 and y0 <= w[1] and w[3] <= y1]


def labels(page, box, xaxis, exclude=()):
    out = []
    for w in words(page, box):
        try:
            val = float(w[4])
        except ValueError:
            continue
        if w[4] in exclude:
            continue
        out.append((val, (w[0] + w[2]) / 2 if xaxis else (w[1] + w[3]) / 2))
    return out


def subpaths(d):
    """Split a drawing into its continuous pieces (a gap = a move)."""
    out, cur, last = [], [], None
    for it in d["items"]:
        if it[0] not in ("l", "c"):
            continue
        a, b = it[1], it[-1]
        if last is not None and (abs(a.x - last.x) > 0.01 or abs(a.y - last.y) > 0.01):
            out.append(cur); cur = []
        if not cur:
            cur.append([a.x, a.y])
        cur.append([b.x, b.y]); last = b
    out.append(cur)
    return [np.array(c) for c in out if len(c) >= 2]


def is_legend(q):
    """Legend sample: a short horizontal segment (2-3 points, one y)."""
    return len(q) <= 3 and np.ptp(q[:, 1]) < 0.01 and np.ptp(q[:, 0]) < 25


def paths(page, box, minitems, keep_order=False):
    """Data pieces of every stroked drawing inside box, legend samples removed.
    keep_order: the longest piece as drawn (loops, contours); else all pieces merged, sorted by x."""
    x0, y0, x1, y1 = box
    res = []
    for d in page.get_drawings():
        r = d["rect"]
        if not (r.x0 >= x0 - 0.5 and r.x1 <= x1 + 0.5 and r.y0 >= y0 - 0.5 and r.y1 <= y1 + 0.5):
            continue
        pieces = [q for q in subpaths(d) if not is_legend(q)]
        if not pieces or sum(len(q) for q in pieces) < minitems:
            continue
        if keep_order == "pieces":
            for q in pieces:
                res.append((cmap(d.get("color")), tuple(d.get("dashes") or ""), q))
            continue
        if keep_order:
            res.append((cmap(d.get("color")), tuple(d.get("dashes") or ""), np.vstack(pieces)))
            continue
        p = np.vstack(pieces); p = p[np.argsort(p[:, 0], kind="stable")]
        p = p[np.r_[True, np.any(np.abs(np.diff(p, axis=0)) > 1e-3, axis=1)]]
        res.append((cmap(d.get("color")), tuple(d.get("dashes") or ""), p))
    return res


def curves(page, frame, xl, yl, spec, minitems=20, exclude_x=(), keep_order=False):
    fx, rx = axis(labels(page, xl, True, exclude_x), True, ticks(page, frame, True))
    fy, ry = axis(labels(page, yl, False), False, ticks(page, frame, False))
    out = {}
    for col, dash, p in paths(page, frame, minitems, keep_order):
        for name, (c, pick) in spec.items():
            if col == c and pick(p):
                q = np.column_stack([fx(p[:, 0]), fy(p[:, 1])])
                if keep_order:
                    out[name] = q if name not in out else np.vstack([out[name], q])
                else:
                    out[name] = q if name not in out else np.vstack([out[name], q])
    if not keep_order:
        for k in out:
            out[k] = out[k][np.argsort(out[k][:, 0], kind="stable")]
    return out, max(rx, ry)


def write_csv(path, header, data, cols):
    with open(path, "w", newline="\n") as f:
        for h in header:
            f.write("# " + h + "\n")
        f.write(",".join(cols) + "\n")
        for name, arr in data.items():
            for row in arr:
                f.write(name + "," + ",".join(f"{v:.6g}" for v in row) + "\n")


SRC = "[YY] Yesil & Yalabik PRE 93, 012123 (2016), Article.pdf, vector paths read by digitize_yy_driven.py"
ANY = lambda p: True


def main():
    os.makedirs(OUT9, exist_ok=True); os.makedirs(OUT10, exist_ok=True)
    doc = pymupdf.open(PDF)
    p3, p4, p5, p6 = doc[2], doc[3], doc[4], doc[5]
    report = []

    # crops (4x)
    for page, clip, name, out in ((p3, (44, 355, 300, 710), "YY_fig3.png", OUT9),
                                  (p4, (44, 66, 300, 258), "YY_fig4.png", OUT9),
                                  (p4, (44, 512, 300, 706), "YY_fig5.png", OUT9),
                                  (p4, (307, 66, 562, 258), "YY_fig6.png", OUT9),
                                  (p4, (307, 462, 562, 706), "YY_fig7.png", OUT9),
                                  (p5, (44, 66, 300, 258), "YY_fig8.png", OUT9),
                                  (p5, (44, 540, 300, 728), "YY_fig9.png", OUT10),
                                  (p5, (307, 66, 562, 258), "YY_fig10.png", OUT10),
                                  (p5, (307, 492, 562, 684), "YY_fig11.png", OUT10),
                                  (p6, (44, 66, 300, 258), "YY_fig12.png", OUT10)):
        page.get_pixmap(matrix=pymupdf.Matrix(4, 4), clip=pymupdf.Rect(*clip)).save(os.path.join(out, name))

    # Fig. 3: 5 x 4 panels, frames are [0, N]^2 with N = 200
    rows = [(364.9, 420.6, 140), (429.3, 485.0, 190), (493.8, 549.5, 300), (558.2, 617.4, 610), (626.1, 681.8, 2900)]
    cols = [(58.6, 114.3, "0"), (117.8, 173.5, "tau/4"), (177.0, 232.7, "tau/2"), (236.2, 291.9, "3tau/4")]
    fig3 = {"source": SRC + "; Fig. 3", "N": 200, "dbeta": 0.1,
            "note": "solid red = p(n1,n2,t) at the column time, dashed green = at t + tau/4 (caption); "
                    "contour levels are not stated in [YY] (Fig. 1 used 75 % and 25 %)", "panels": []}
    for (ry0, ry1, tau) in rows:
        for (cx0, cx1, t) in cols:
            pan = {"tau": tau, "t": t, "paths": []}
            for col, dash, p in paths(p3, (cx0, ry0, cx1, ry1), 6, keep_order="pieces"):
                if col not in (RED, GREEN):
                    continue
                n1 = (p[:, 0] - cx0) / (cx1 - cx0) * 200; n2 = (ry1 - p[:, 1]) / (ry1 - ry0) * 200
                pan["paths"].append({"when": "t" if col == RED else "t+tau/4",
                                     "pts": np.round(np.column_stack([n1, n2]), 2).tolist()})
            fig3["panels"].append(pan)
            ext = [np.array(q["pts"]) for q in pan["paths"] if q["when"] == "t"]
            if ext:
                e = np.vstack(ext)
                report.append(f"Fig. 3 tau={tau:5d} t={t:6s}: {len(pan['paths'])} paths; red extent n1 "
                              f"{e[:,0].min():.0f}..{e[:,0].max():.0f}, n2 {e[:,1].min():.0f}..{e[:,1].max():.0f}")
    json.dump(fig3, open(os.path.join(OUT9, "YY_fig3_contours_digitized.json"), "w"), indent=0)

    # Fig. 4: spread vs tau (main 0..2000, inset 2000..10000), N = 200, dbeta = 0.1
    main, r1 = curves(p4, (75.0, 76.0, 286.2, 235.5), (70, 232, 295, 246), (60, 70, 76, 242),
                      {"main": (BLACK, lambda p: p[:, 0].min() < 100)}, 50)
    ins, r2 = curves(p4, (209.8, 94.8, 276.3, 143.1), (200, 145, 290, 153), (195, 90, 208, 147),
                     {"inset": (BLACK, ANY)}, 15)
    write_csv(os.path.join(OUT9, "YY_fig4_digitized.csv"),
              [SRC + "; Fig. 4", "N = 200, dbeta = 0.1; main: tau 0..2000, inset: tau 2000..10000",
               "letters (caption): A tau=140, B 190, C 300, D 610, E 2900",
               f"max calibration residual on the tick labels: {max(r1, r2):.2g} (axis units)"],
              {**main, **ins}, ["part", "tau", "spread"])
    a = main["main"]
    for lab, tau in (("A", 140), ("B", 190), ("C", 300), ("D", 610)):
        k = np.argmin(abs(a[:, 0] - tau)); report.append(f"Fig. 4 {lab}: point nearest tau={tau}: tau={a[k,0]:.1f}, spread={a[k,1]:.2f}")
    report.append(f"Fig. 4: global min tau={a[np.argmin(a[:,1]),0]:.0f} ({a[:,1].min():.2f}), max tau={a[np.argmax(a[:,1]),0]:.0f} ({a[:,1].max():.2f}); {len(a)} points")

    # Fig. 5: spread vs tau for two amplitudes
    f5, r = curves(p4, (75.8, 519.7, 292.8, 683.2), (70, 684, 296, 694), (60, 514, 74, 690),
                   {"dbeta=0.05": (RED, lambda p: len(p) > 40), "dbeta=0.1": (GREEN, lambda p: len(p) > 40)}, 40)
    write_csv(os.path.join(OUT9, "YY_fig5_digitized.csv"), [SRC + "; Fig. 5", "N = 200", f"calibration residual {r:.2g}"],
              f5, ["dbeta", "tau", "spread"])
    for k, v in f5.items():
        report.append(f"Fig. 5 {k}: {len(v)} points, min spread {v[:,1].min():.2f} at tau={v[np.argmin(v[:,1]),0]:.0f}, max {v[:,1].max():.2f} at tau={v[np.argmax(v[:,1]),0]:.0f}")

    # Fig. 6: spread/N vs tau/N, N = 50..400 (dbeta = 0.1 by the text)
    f6, r = curves(p4, (341.7, 76.0, 551.6, 236.9), (330, 238, 560, 247), (325, 70, 340, 242),
                   {"N=50": (RED, lambda p: len(p) > 30), "N=100": (GREEN, lambda p: len(p) > 15),
                    "N=200": (BLUE, ANY), "N=300": (MAG, ANY), "N=400": (BLACK, lambda p: len(p) > 25)}, 15)
    write_csv(os.path.join(OUT9, "YY_fig6_digitized.csv"), [SRC + "; Fig. 6", f"calibration residual {r:.2g}"],
              f6, ["N", "tau_over_N", "spread_over_N"])
    for k, v in f6.items():
        report.append(f"Fig. 6 {k}: {len(v)} points, tau/N {v[:,0].min():.2f}..{v[:,0].max():.2f}, min {v[:,1].min():.3f} at tau/N={v[np.argmin(v[:,1]),0]:.2f}, max {v[:,1].max():.3f} at {v[np.argmax(v[:,1]),0]:.2f}")

    # Fig. 7: hysteresis loops <n2> vs <n1>, N = 200 (dbeta = 0.1 by the text)
    f7, r = curves(p4, (344.0, 472.0, 550.4, 678.4), (330, 682, 560, 691), (325, 466, 341, 684),
                   {"tau=5000": (RED, lambda p: np.ptp(p[:, 0]) > 50), "tau=4000": (GREEN, ANY), "tau=3000": (BLUE, ANY),
                    "tau=2000": (BLACK, ANY), "tau=1000": (CYAN, ANY), "tau=500": (RED, lambda p: np.ptp(p[:, 0]) < 30),
                    "x=y": (MAG, ANY)}, 30, keep_order=True)
    write_csv(os.path.join(OUT9, "YY_fig7_digitized.csv"),
              [SRC + "; Fig. 7", "points in drawing order (t_i order within the period as plotted)",
               f"calibration residual {r:.2g}"], f7, ["curve", "n1", "n2"])
    for k, v in f7.items():
        if k == "x=y":
            continue
        x, y = v[:, 0], v[:, 1]
        area = 0.5 * abs(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y))
        report.append(f"Fig. 7 {k}: {len(v)} points, n1 {x.min():.0f}..{x.max():.0f}, n2 {y.min():.0f}..{y.max():.0f}, "
                      f"|shoelace| of the closed path {area:.0f} (whole figure eight, lobes cancel in sign)")

    # Fig. 8: hysteresis area A/N^2 vs tau/N (main) and inset
    f8, r1 = curves(p5, (83.1, 73.1, 288.7, 233.3), (80, 235, 296, 244), (66, 78, 82, 228),
                    {"dbeta=0.1": (RED, lambda p: np.ptp(p[:, 0]) > 150),
                     "dbeta=0.05": (GREEN, lambda p: np.ptp(p[:, 0]) > 150)}, 40)
    f8i, r2 = curves(p5, (202.5, 108.4, 261.4, 157.1), (200, 160, 265, 166), (187, 105, 201, 157),
                     {"inset dbeta=0.1": (RED, ANY), "inset dbeta=0.05": (GREEN, ANY)}, 40)
    write_csv(os.path.join(OUT9, "YY_fig8_digitized.csv"), [SRC + "; Fig. 8", "N = 200",
              f"calibration residual {max(r1, r2):.2g}"], {**f8, **f8i}, ["curve", "tau_over_N", "A_over_N2"])
    for k, v in {**f8, **f8i}.items():
        report.append(f"Fig. 8 {k}: {len(v)} points, A/N^2 {v[:,1].min():.4f}..{v[:,1].max():.4f}, min at tau/N={v[np.argmin(v[:,1]),0]:.2f}")

    # Fig. 9: P(n1, t) after the pulse, N = 100
    f9, r = curves(p5, (84.4, 549.0, 288.1, 704.5), (70, 707, 296, 715), (64, 544, 82, 709),
                   {"t=120": (RED, ANY), "t=300": (GREEN, ANY), "t=1500": (BLUE, ANY), "t=10000": (MAG, ANY)}, 60)
    write_csv(os.path.join(OUT10, "YY_fig9_digitized.csv"), [SRC + "; Fig. 9", "N = 100; P(n1,t) on the leg n2 < n1, normalised",
              f"calibration residual {r:.2g}"], f9, ["t", "n1", "P"])
    for k, v in f9.items():
        report.append(f"Fig. 9 {k}: {len(v)} points, sum P = {v[:,1].sum():.3f}, peak {v[:,1].max():.4f} at n1={v[np.argmax(v[:,1]),0]:.0f}")

    # Figs. 10, 11: conditioned profiles after the pulse
    for fig, frame, xl, yl, name in ((10, (340.4, 76.2, 551.2, 237.8), (330, 240, 560, 248), (326, 70, 339, 243), "rho30"),
                                     (11, (344.0, 500.6, 551.2, 662.1), (330, 664, 560, 672), (326, 495, 342, 667), "rho65")):
        fc, r = curves(p5, frame, xl, yl, {"t=120": (RED, ANY), "t=300": (GREEN, ANY), "t=1500": (BLUE, ANY),
                                           "t=10000": (BLACK, ANY)}, 60)
        write_csv(os.path.join(OUT10, f"YY_fig{fig}_digitized.csv"),
                  [SRC + f"; Fig. {fig}", f"N = 100; {name}(i,t), published abscissa (Fig. 2 was zero-based)",
                   f"calibration residual {r:.2g}"], fc, ["t", "i_published", "rho"])
        for k, v in fc.items():
            report.append(f"Fig. {fig} {k}: {len(v)} points, sum rho = {v[:,1].sum():.2f}, i {v[:,0].min():.1f}..{v[:,0].max():.1f}")

    # Fig. 12: delta1(t), N = 100. The first x label reads "100" but sits where 200 belongs.
    f12, r1 = curves(p6, (89.0, 75.6, 293.0, 240.3), (100, 243, 290, 250), (64, 70, 86, 245),
                     {"n1>50": (RED, ANY), "n1<50": (GREEN, ANY)}, 50, exclude_x=("100",))
    f12i, r2 = curves(p6, (213.1, 104.3, 280.3, 163.9), (226, 167, 253, 173), (198, 100, 210, 167),
                      {"inset all n1": (BLUE, ANY)}, 30, exclude_x=("100", "100012001400"))
    write_csv(os.path.join(OUT10, "YY_fig12_digitized.csv"),
              [SRC + "; Fig. 12", "N = 100; delta1(t) = sum_n1 [P(n1,t) - P(n1,inf)]^2",
               "x calibrated on the tick marks of 400..1400 (uniform spacing 200, axis 0..1500); the first tick label reads '100' but its tick is at 200 (labelling slip in [YY])",
               f"calibration residual {max(r1, r2):.2g}"], {**f12, **f12i}, ["part", "t", "delta1"])
    for k, v in {**f12, **f12i}.items():
        report.append(f"Fig. 12 {k}: {len(v)} points, t {v[:,0].min():.0f}..{v[:,0].max():.0f}, max {v[:,1].max():.5f} at t={v[np.argmax(v[:,1]),0]:.0f}")

    print("\n".join(report))


if __name__ == "__main__":
    main()
