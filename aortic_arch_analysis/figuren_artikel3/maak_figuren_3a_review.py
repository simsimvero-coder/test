# Figures for paper 3a (non-acute arch surgery), drawn from aggregated output of artikel3a_alles_review.R
# (reviewer analyses v2, complete case per research question; run of 19 December 2026). No patient-level data.
# All estimates: centre fixed effect + CR2 variance (Satterthwaite df); adjusted for age, sex, EuroSCORE II (logit), previous cardiac surgery.
import math, os
os.chdir(os.path.dirname(os.path.abspath(__file__)))
FONT = "Arial, Helvetica, sans-serif"
INK = "#1F2A2E"; MUTE = "#5C6B70"; GRID = "#E3E8E6"; PINE = "#0A7353"; LIGHT = "#8FCDB4"; BAND = "#CFE9DC"
POPC = {"iso13": "#05402E", "iso18": "#0A7353", "all13": "#0A7353", "all18": "#8FCDB4"}
POPN = {"iso13": "Isolated arch, 2013–2024", "iso18": "Isolated arch, 2018–2024", "all13": "All arch, 2013–2024", "all18": "All arch, 2018–2024"}

def T(x, y, s, size=12, anchor="start", fill=INK, weight="normal", rot=None):
    r = f' transform="rotate({rot} {x:.1f} {y:.1f})"' if rot is not None else ""
    return f'<text x="{x:.1f}" y="{y:.1f}" font-family="{FONT}" font-size="{size}" text-anchor="{anchor}" fill="{fill}" font-weight="{weight}"{r}>{s}</text>'
def L(x1, y1, x2, y2, c=INK, w=1, dash=None):
    d = f' stroke-dasharray="{dash}"' if dash else ""
    return f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{c}" stroke-width="{w}" stroke-linecap="round"{d}/>'
def svg(w, h, body): return f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}"><rect width="{w}" height="{h}" fill="#fff"/>' + "".join(body) + "</svg>"
def fp(p): return "p<.001" if p < .001 else "p=" + f"{p:.3f}".lstrip("0")

OUT = ["In-hospital mortality", "30-day mortality", "One-year mortality", "Renal failure", "Stroke with deficit", "Ventilation >24 h", "Re-exploration for bleeding"]

# ------------------------------------------------------------------ Figure 1: deep versus moderate hypothermia at circulatory arrest
DEEP = {  # (OR, lo, hi, p) per outcome, order as OUT
 "iso13": [(3.45, 1.07, 11.10, .041), (2.97, 1.09, 8.06, .037), (2.15, 0.99, 4.66, .051), (2.72, 0.94, 7.87, .061), (0.70, 0.22, 2.20, .465), (1.68, 0.93, 3.03, .077), (1.75, 0.79, 3.91, .138)],
 "iso18": [(4.27, 0.95, 19.19, .056), (3.29, 0.94, 11.54, .059), (2.43, 1.08, 5.45, .037), (4.03, 1.62, 10.00, .012), (0.69, 0.16, 3.01, .530), (1.97, 0.87, 4.44, .087), (1.82, 0.73, 4.54, .155)],
 "all13": [(2.44, 0.76, 7.83, .118), (2.03, 0.73, 5.65, .149), (1.58, 0.83, 3.00, .129), (1.94, 0.91, 4.13, .073), (0.75, 0.29, 1.92, .463), (1.51, 0.82, 2.77, .158), (1.53, 0.73, 3.21, .206)],
 "all18": [(2.64, 0.59, 11.92, .170), (2.34, 0.72, 7.63, .130), (1.81, 0.85, 3.87, .099), (2.03, 0.94, 4.40, .061), (0.66, 0.17, 2.60, .451), (1.64, 0.72, 3.71, .188), (1.58, 0.66, 3.77, .237)]}
# ------------------------------------------------------------------ Figure 2: duration of circulatory arrest, per 10 min
# Isolated 2018-2024 is not shown: confidence limits for three outcomes were not available in the output.
DUR = {
 "iso13": [(1.22, 1.08, 1.37, .006), (1.16, 1.04, 1.29, .016), (1.15, 1.06, 1.25, .008), (1.15, 0.94, 1.39, .118), (1.17, 1.06, 1.28, .008), (1.23, 1.10, 1.37, .002), (1.12, 1.01, 1.24, .034)],
 "all13": [(1.17, 1.01, 1.36, .039), (1.12, 0.97, 1.29, .095), (1.17, 1.09, 1.26, .003), (1.12, 1.01, 1.25, .035), (1.12, 1.04, 1.22, .012), (1.23, 1.12, 1.36, .0009), (1.10, 1.00, 1.21, .050)],
 "all18": [(1.16, 0.96, 1.41, .109), (1.12, 0.92, 1.36, .193), (1.15, 1.06, 1.26, .012), (1.13, 1.01, 1.28, .046), (1.09, 0.98, 1.21, .083), (1.26, 1.14, 1.40, .0009), (1.13, 1.04, 1.23, .016)]}

def forest(D, pops, LO, HI, ticks, title, xlab, note, fname):
    rh = 21; gap = 12; top = 96; lx = 30; x0 = 430; pw = 380; tx = x0 + pw + 22
    nrow = len(OUT) * len(pops); H = top + nrow * rh + (len(OUT) - 1) * gap + 110; W = 1120
    sx = lambda v: x0 + pw * (math.log(v) - math.log(LO)) / (math.log(HI) - math.log(LO))
    b = [T(lx, 38, title, 15, weight="bold")]
    ybot = top + nrow * rh + (len(OUT) - 1) * gap
    for t in ticks:
        b.append(L(sx(t), top - 10, sx(t), ybot, GRID if t != 1 else MUTE, 1, None if t != 1 else "4,3"))
        b.append(T(sx(t), ybot + 18, f"{t:g}", 11, "middle", MUTE))
    b.append(T(x0 + pw / 2, ybot + 38, xlab, 12, "middle"))
    b.append(T(tx, top - 18, "OR (95% CI)", 11.5, weight="bold")); b.append(T(tx + 170, top - 18, "p", 11.5, weight="bold"))
    y = top
    for oi, o in enumerate(OUT):
        b.append(T(lx, y + rh / 2 + 4, o, 12.5, weight="bold"))
        for pk in pops:
            o_, l, h, p = D[pk][oi]; yc = y + rh / 2; col = POPC[pk]
            b.append(T(lx + 190, yc + 4, POPN[pk], 11, fill=MUTE))
            b.append(L(sx(max(l, LO)), yc, sx(min(h, HI)), yc, col, 2.2))
            if h > HI: b.append(f'<polygon points="{sx(HI):.1f},{yc - 4:.1f} {sx(HI) + 7:.1f},{yc:.1f} {sx(HI):.1f},{yc + 4:.1f}" fill="{col}"/>')
            if l < LO: b.append(f'<polygon points="{sx(LO):.1f},{yc - 4:.1f} {sx(LO) - 7:.1f},{yc:.1f} {sx(LO):.1f},{yc + 4:.1f}" fill="{col}"/>')
            fill = col if p < .05 else "#fff"
            b.append(f'<circle cx="{sx(o_):.1f}" cy="{yc:.1f}" r="5" fill="{fill}" stroke="{col}" stroke-width="2"/>')
            b.append(T(tx, yc + 4, f"{o_:.2f} ({l:.2f}–{h:.2f})", 11, fill=INK if p < .05 else MUTE))
            b.append(T(tx + 170, yc + 4, fp(p).replace("p=", "").replace("p<", "<"), 11, fill=INK if p < .05 else MUTE))
            y += rh
        if oi < len(OUT) - 1: b.append(L(lx, y + gap / 2, tx + 210, y + gap / 2, GRID)); y += gap
    yl = ybot + 62
    b.append(f'<circle cx="{lx + 5}" cy="{yl - 4}" r="5" fill="{PINE}" stroke="{PINE}" stroke-width="2"/>'); b.append(T(lx + 16, yl, "p<.05", 11))
    b.append(f'<circle cx="{lx + 75}" cy="{yl - 4}" r="5" fill="#fff" stroke="{PINE}" stroke-width="2"/>'); b.append(T(lx + 86, yl, "p≥.05", 11))
    b.append(T(lx + 140, yl, note, 11, fill=MUTE))
    b.append(T(lx, yl + 20, "Centre fixed effect with CR2 variance (Satterthwaite df); adjusted for age, sex, EuroSCORE II (logit) and previous cardiac surgery. Arrow: limit beyond the axis.", 11, fill=MUTE))
    open(fname, "w").write(svg(W, H, b))

forest(DEEP, ["all13", "all18"], 0.1, 25, [0.1, 0.25, 0.5, 1, 2, 4, 8, 16],
       "Deep (≤20 °C) versus moderate (20.1–28 °C) hypothermia in patients with circulatory arrest",
       "Odds ratio, deep versus moderate (log scale)",
       "Duration of arrest not in the model (total effect); complete case per analysis.", "fig3a_deep_vs_moderate.svg")
forest(DUR, ["all13", "all18"], 0.8, 1.6, [0.8, 0.9, 1, 1.1, 1.2, 1.3, 1.4, 1.6],
       "Duration of circulatory arrest and outcome, per 10 minutes longer",
       "Odds ratio per 10 min (log scale)",
       "Patients with arrest and recorded duration; model includes nadir temperature.", "fig3a_arrest_duration.svg")

# ------------------------------------------------------------------ Figure 3: standardised risk by nadir temperature at arrest, all arch 2018-2024
# Only population with the full per-degree curve (estimate + 95% CI) for all seven outcomes in the output.
RISK = {  # x = 18..29: (risk %, lo, hi)
 "In-hospital mortality": ([(7.8, 2.8, 19.7), (4.7, 2.0, 10.6), (3.0, 1.4, 6.1), (2.4, 1.3, 4.2), (2.5, 1.7, 3.6), (3.3, 2.5, 4.2), (4.5, 3.0, 6.7), (5.5, 3.4, 9.0), (5.9, 3.5, 9.8), (5.7, 3.0, 10.6), (5.2, 2.1, 12.6), (4.8, 1.3, 15.8)], .0009, .0009),
 "30-day mortality": ([(7.4, 3.3, 15.9), (4.8, 2.6, 8.7), (3.3, 1.9, 5.7), (2.8, 1.7, 4.6), (3.0, 2.1, 4.4), (4.0, 3.4, 4.8), (5.5, 4.1, 7.3), (6.8, 4.4, 10.3), (7.2, 4.3, 11.8), (7.0, 3.7, 12.8), (6.5, 2.9, 14.2), (6.0, 2.0, 16.4)], .083, .036),
 "One-year mortality": ([(12.5, 7.5, 20.3), (9.1, 5.3, 14.9), (7.0, 3.8, 12.4), (6.3, 3.5, 11.1), (7.1, 4.8, 10.4), (9.0, 7.0, 11.4), (11.1, 7.7, 15.8), (12.3, 7.7, 19.0), (12.2, 7.3, 19.9), (11.3, 5.9, 20.6), (10.1, 4.2, 22.5), (8.9, 2.7, 25.7)], .129, .112),
 "Renal failure": ([(6.2, 3.0, 12.2), (7.4, 4.7, 11.4), (8.6, 6.0, 12.0), (9.2, 6.6, 12.9), (9.1, 6.9, 11.9), (8.2, 6.3, 10.7), (6.9, 4.6, 10.2), (5.6, 3.6, 8.6), (4.4, 3.0, 6.3), (3.3, 2.2, 5.0), (2.5, 1.2, 5.1), (1.8, 0.6, 5.7)], .010, .029),
 "Stroke with deficit": ([(5.4, 2.3, 12.1), (5.3, 3.1, 8.8), (5.3, 3.1, 8.9), (5.6, 3.0, 10.1), (6.3, 3.7, 10.5), (7.2, 4.9, 10.6), (8.1, 5.3, 12.2), (8.3, 5.1, 13.2), (7.7, 4.9, 11.8), (6.6, 4.4, 9.9), (5.5, 3.2, 9.4), (4.5, 2.0, 10.0)], .647, .446),
 "Ventilation >24 h": ([(15.7, 9.4, 25.1), (11.9, 7.6, 18.1), (9.2, 6.1, 13.8), (7.9, 5.4, 11.6), (8.0, 5.9, 10.8), (9.2, 7.5, 11.3), (10.9, 8.9, 13.4), (12.6, 10.0, 15.7), (13.6, 11.0, 16.9), (14.3, 11.4, 17.7), (14.7, 11.0, 19.4), (15.1, 10.1, 22.1)], .032, .013),
 "Re-exploration for bleeding": ([(19.1, 10.5, 32.2), (18.1, 13.1, 24.4), (17.0, 13.0, 21.9), (15.9, 11.2, 22.0), (14.7, 10.6, 20.1), (13.6, 10.8, 17.0), (12.6, 10.4, 15.2), (12.0, 9.4, 15.1), (11.6, 8.8, 15.1), (11.3, 8.3, 15.2), (11.1, 7.8, 15.7), (11.0, 7.1, 16.6)], .465, .717)}
NEV = {"In-hospital mortality": (906, 45), "30-day mortality": (905, 51), "One-year mortality": (786, 79), "Renal failure": (904, 54),
       "Stroke with deficit": (905, 58), "Ventilation >24 h": (904, 106), "Re-exploration for bleeding": (901, 129)}  # arrest + recorded duration
XS = list(range(18, 30))
pw = 250; ph = 180; W = 4 * (pw + 80) + 40; H = 2 * (ph + 110) + 110
b = [T(30, 36, "Standardised risk by nadir temperature in patients with circulatory arrest — all arch operations, 2018–2024", 15, weight="bold")]
for i, o in enumerate(OUT):
    r, c = divmod(i, 4); x0 = 80 + c * (pw + 80); y0 = 90 + r * (ph + 110)
    pts, pa, pn = RISK[o]; ymax = max(h for _, _, h in pts); step = 5 if ymax <= 25 else 10; ymax = step * math.ceil(ymax / step)
    sx = lambda x: x0 + pw * (x - 18) / 11; sy = lambda v: y0 + ph - ph * v / ymax
    b.append(T(x0, y0 - 24, o, 12.5, weight="bold"))
    b.append(T(x0, y0 - 9, f"overall {fp(pa)}; non-linear {fp(pn)} · n={NEV[o][0]}, events={NEV[o][1]}", 10.5, fill=MUTE))
    for t in range(0, ymax + 1, step): b.append(L(x0, sy(t), x0 + pw, sy(t), GRID)); b.append(T(x0 - 7, sy(t) + 4, str(t), 10.5, "end", MUTE))
    for t in range(18, 30, 2): b.append(T(sx(t), y0 + ph + 16, str(t), 10.5, "middle", MUTE)); b.append(L(sx(t), y0 + ph, sx(t), y0 + ph + 4, INK))
    b.append(L(x0, y0 + ph, x0 + pw, y0 + ph, INK))
    up = " ".join(f"{sx(x):.1f},{sy(h):.1f}" for x, (_, _, h) in zip(XS, pts)); lo = " ".join(f"{sx(x):.1f},{sy(l):.1f}" for x, (_, l, _) in reversed(list(zip(XS, pts))))
    b.append(f'<polygon points="{up} {lo}" fill="{BAND}"/>')
    b.append(f'<polyline points="{" ".join(f"{sx(x):.1f},{sy(e):.1f}" for x, (e, _, _) in zip(XS, pts))}" fill="none" stroke="{PINE}" stroke-width="2" stroke-linejoin="round"/>')
    for x, (e, _, _) in zip(XS, pts): b.append(f'<circle cx="{sx(x):.1f}" cy="{sy(e):.1f}" r="2.6" fill="{PINE}"/>')
    b.append(T(x0 + pw / 2, y0 + ph + 34, "Nadir temperature (°C)", 11, "middle"))
    if c == 0: b.append(T(x0 - 42, y0 + ph / 2, "Standardised risk (%)", 11, "middle", rot=-90))
# legend / note in the empty eighth cell
x0 = 80 + 3 * (pw + 80); y0 = 90 + (ph + 110)
b.append(f'<rect x="{x0}" y="{y0 + 10}" width="26" height="12" fill="{BAND}"/>'); b.append(L(x0, y0 + 16, x0 + 26, y0 + 16, PINE, 2)); b.append(T(x0 + 34, y0 + 20, "Standardised risk, 95% CI", 11))
for j, s in enumerate(["Restricted cubic spline, 4 knots (5th/35th/65th/95th", "percentile); model includes arrest duration.", "Centre fixed effect, CR2 variance; adjusted for", "age, sex, EuroSCORE II (logit) and previous", "cardiac surgery. Complete case. Curve shown", "18–29 °C (P2.5–P97.5)."]):
    b.append(T(x0, y0 + 48 + j * 16, s, 10.5, fill=MUTE))
open("fig3a_risk_nadir_all_arch_2018_2024.svg", "w").write(svg(W, H, b))
print("ok")

# ------------------------------------------------------------------ Figure 4: standardised risk by nadir temperature at arrest, 2013-2024
# Arrest patients with recorded duration (model includes duration). Point estimates per degree from the output; 95% CI drawn only
# where it was printed in the output (not available for every degree). x: (risk %, lo, hi) or risk %.
ISO = {
 "In-hospital mortality": {18: (8.6, 3.1, 21.5), 19: 6.3, 20: (4.7, 2.2, 9.4), 21: 3.7, 22: 3.3, 23: 3.3, 24: 3.6, 25: 3.8, 26: 4.0, 27: 4.2, 28: (4.3, 1.4, 12.8), 29: (4.5, 1.0, 18.2)},
 "30-day mortality": {18: 7.8, 21: 3.5, 22: 3.3, 23: 3.6, 24: 4.1, 25: 4.6, 26: 5.0, 27: 5.1, 28: (5.2, 2.0, 12.9), 29: 5.3},
 "One-year mortality": {18: 12.2, 20: 8.7, 22: 7.7, 24: 8.6, 26: 8.3, 28: 7.1, 29: 6.5},
 "Renal failure": {18: 4.7, 19: 5.2, 20: 5.6, 21: 5.7, 22: 5.5, 23: 4.9, 24: 4.3, 25: 4.0, 26: 3.9, 27: 4.1, 28: (4.3, 1.4, 12.1), 29: 4.6},
 "Stroke with deficit": {18: 4.6, 20: 5.0, 22: 5.7, 24: 6.6, 26: 6.3, 28: 5.2},
 "Ventilation >24 h": {18: 13.7, 20: 9.5, 22: 8.9, 24: 11.7, 26: 13.5, 28: 13.3, 29: 13.1},
 "Re-exploration for bleeding": {18: 20.1, 20: 14.5, 22: 12.2, 24: 12.7, 26: 13.4, 28: 13.4}}
ALL = {
 "In-hospital mortality": {18: 9.2, 19: 6.3, 20: 4.5, 21: 3.6, 22: 3.4, 23: 3.9, 24: 4.8, 25: 5.5, 26: 5.8, 27: 5.7, 28: 5.5, 29: 5.3},
 "30-day mortality": {18: 8.4, 20: 4.4, 21: 3.6, 22: 3.6, 24: 5.5, 26: 6.8, 28: 6.5},
 "One-year mortality": {18: 11.9, 20: 7.9, 21: 7.2, 22: 7.5, 24: 10.5, 26: 11.5, 28: 10.0, 29: 9.1},
 "Renal failure": {18: 5.8, 19: 6.2, 20: 6.6, 21: 6.7, 22: 6.5, 23: 5.9, 24: 5.4, 25: 5.1, 26: 5.1, 27: 5.1, 28: (5.3, 1.7, 15.5), 29: 5.5},
 "Stroke with deficit": dict(zip(range(18, 30), [(5.6, 3.1, 9.9), (5.5, 3.6, 8.2), (5.5, 3.6, 8.2), (5.6, 3.5, 8.9), (6.0, 4.0, 9.0), (6.7, 5.1, 8.8), (7.4, 5.4, 10.1), (7.7, 5.2, 11.2), (7.4, 5.1, 10.7), (6.9, 4.8, 9.7), (6.1, 3.9, 9.6), (5.5, 2.8, 10.4)])),
 "Ventilation >24 h": dict(zip(range(18, 30), [(15.5, 9.9, 23.5), (13.3, 9.4, 18.4), (11.6, 8.9, 15.0), (10.6, 8.5, 13.2), (10.5, 8.7, 12.5), (11.1, 9.8, 12.7), (12.3, 10.8, 14.0), (13.5, 11.7, 15.6), (14.5, 12.6, 16.6), (15.3, 13.2, 17.7), (16.0, 13.1, 19.4), (16.8, 12.7, 21.9)])),
 "Re-exploration for bleeding": dict(zip(range(18, 30), [(19.8, 11.5, 31.9), (17.2, 12.7, 22.8), (15.1, 11.6, 19.4), (13.6, 9.5, 19.2), (12.9, 8.8, 18.5), (12.7, 9.5, 16.7), (12.9, 10.5, 15.7), (13.1, 10.4, 16.3), (13.1, 10.0, 17.0), (13.1, 9.5, 17.7), (13.1, 8.9, 18.9), (13.0, 8.0, 20.4)]))}
P13 = {  # (isolated overall, isolated non-linear, all arch overall, all arch non-linear); HOOFD Wald CR2
 "In-hospital mortality": (.295, .348, .174, .100), "30-day mortality": (.227, .156, .284, .151), "One-year mortality": (.170, .167, .209, .119),
 "Renal failure": (.543, .344, .867, .870), "Stroke with deficit": (.865, .757, .760, .601), "Ventilation >24 h": (.181, .097, .095, .083),
 "Re-exploration for bleeding": (.722, .665, .683, .708)}
N13 = {"In-hospital mortality": (1097, 59), "30-day mortality": (1094, 64), "One-year mortality": (965, 96), "Renal failure": (1094, 63), "Stroke with deficit": (1095, 71), "Ventilation >24 h": (1094, 143), "Re-exploration for bleeding": (1054, 151)}
SER = [("All arch", ALL, PINE, 0.0)]
def val(v): return v if isinstance(v, tuple) else (v, None, None)
pw = 250; ph = 180; W = 4 * (pw + 80) + 40; H = 2 * (ph + 110) + 110
H = H + 20; b = [T(30, 36, "Standardised risk by nadir temperature in patients with circulatory arrest — all arch operations, 2013–2024", 15, weight="bold")]
for i, o in enumerate(OUT):
    r, c = divmod(i, 4); x0 = 80 + c * (pw + 80); y0 = 106 + r * (ph + 120)
    allv = [val(v) for _, D, _, _ in SER for v in D[o].values()]
    ymax = max(max(e if h is None else h for e, _, h in allv), 1); step = 5 if ymax <= 25 else 10; ymax = step * math.ceil(ymax / step)
    sx = lambda x: x0 + pw * (x - 18) / 11; sy = lambda v: y0 + ph - ph * v / ymax
    q = P13[o]; b.append(T(x0, y0 - 26, o, 12.5, weight="bold"))
    b.append(T(x0, y0 - 9, f"overall {fp(q[2])}; non-linear {fp(q[3])} · n={N13[o][0]}, events={N13[o][1]}", 10.5, fill=MUTE))
    for t in range(0, ymax + 1, step): b.append(L(x0, sy(t), x0 + pw, sy(t), GRID)); b.append(T(x0 - 7, sy(t) + 4, str(t), 10.5, "end", MUTE))
    for t in range(18, 30, 2): b.append(T(sx(t), y0 + ph + 16, str(t), 10.5, "middle", MUTE)); b.append(L(sx(t), y0 + ph, sx(t), y0 + ph + 4, INK))
    b.append(L(x0, y0 + ph, x0 + pw, y0 + ph, INK))
    for nm, D, col, off in SER:
        pts = sorted((x, val(v)) for x, v in D[o].items())
        for x, (e, l, h) in pts:
            if l is not None: b.append(L(sx(x + off), sy(max(l, 0)), sx(x + off), sy(min(h, ymax)), col, 1.4))
        b.append(f'<polyline points="{" ".join(f"{sx(x + off):.1f},{sy(e):.1f}" for x, (e, _, _) in pts)}" fill="none" stroke="{col}" stroke-width="2" stroke-linejoin="round"/>')
        for x, (e, _, _) in pts: b.append(f'<circle cx="{sx(x + off):.1f}" cy="{sy(e):.1f}" r="3" fill="{col}" stroke="#fff" stroke-width="1"/>')
    b.append(T(x0 + pw / 2, y0 + ph + 34, "Nadir temperature (°C)", 11, "middle"))
    if c == 0: b.append(T(x0 - 42, y0 + ph / 2, "Standardised risk (%)", 11, "middle", rot=-90))
x0 = 80 + 3 * (pw + 80); y0 = 106 + (ph + 120)
for j, (nm, _, col, _) in enumerate(SER):
    yy = y0 + 14 + j * 22; b.append(L(x0, yy, x0 + 26, yy, col, 2)); b.append(f'<circle cx="{x0 + 13}" cy="{yy}" r="3" fill="{col}" stroke="#fff" stroke-width="1"/>')
    b.append(T(x0 + 34, yy + 4, f"{nm}, 2013–2024", 11))
for j, s in enumerate(["Points: standardised risk at the degrees printed", "in the output; vertical bars: 95% CI where printed.", "Arrest patients with recorded duration; spline,", "4 knots; model includes arrest duration. Centre", "fixed effect, CR2; adjusted for age, sex,", "EuroSCORE II (logit), previous cardiac surgery.", "p: Wald test (CR2) for any association and", "for non-linearity of the spline."]):
    b.append(T(x0, y0 + 74 + j * 16, s, 10.5, fill=MUTE))
open("fig3a_risk_nadir_2013_2024.svg", "w").write(svg(W, H, b))
print("ok4")
