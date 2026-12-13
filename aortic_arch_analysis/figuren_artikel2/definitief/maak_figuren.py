# Figures for paper 2, drawn from the aggregated output of the analysis scripts (no patient-level data).
FONT = "Arial, Helvetica, sans-serif"
INK = "#1F2A2E"; MUTE = "#5C6B70"; GRID = "#E3E8E6"; BLUE = "#0A7353"; LIGHT = "#8FCDB4"; BAND = "#CFE9DC"; PT = "#1F2A2E"; RED = "#1F2A2E"

def T(x, y, s, size=12, anchor="start", fill=INK, weight="normal", style="normal", rot=None):
    r = f' transform="rotate({rot} {x} {y})"' if rot is not None else ""
    return f'<text x="{x:.1f}" y="{y:.1f}" font-family="{FONT}" font-size="{size}" text-anchor="{anchor}" fill="{fill}" font-weight="{weight}" font-style="{style}"{r}>{s}</text>'

# ---------------------------------------------------------------- Figure 1
NON = """4 9.02 4.61 13.75
5 8.26 4.42 12.32
6 7.56 4.23 10.99
7 6.91 4.04 10.02
8 6.31 3.89 9.19
9 5.78 3.74 8.35
10 5.29 3.53 7.42
11 4.87 3.16 6.72
12 4.49 2.83 6.32
13 4.17 2.62 6.04
14 3.89 2.42 5.63
15 3.65 2.24 5.33
16 3.46 2.15 5.06
17 3.30 2.08 4.85
18 3.18 2.04 4.69
19 3.09 2.08 4.56
20 3.03 2.03 4.50
21 2.99 2.01 4.45
22 2.97 2.04 4.41
23 2.97 2.06 4.39
24 2.99 2.09 4.64
25 3.03 2.12 5.17
26 3.09 2.18 6.01
27 3.17 2.29 7.17
28 3.26 2.40 8.56
29 3.37 2.48 10.39
30 3.50 2.61 12.65"""
ACU = """8 12.48 8.25 16.44
9 12.61 8.76 16.28
10 12.73 9.35 15.95
11 12.86 9.87 15.65
12 12.98 10.33 15.80
13 13.10 10.74 15.73
14 13.22 10.91 15.90
15 13.33 11.17 16.20
16 13.43 11.08 16.55
17 13.51 11.17 17.07
18 13.57 11.14 17.47
19 13.61 11.04 17.71
20 13.62 10.91 17.81
21 13.60 10.75 17.91
22 13.55 10.67 17.66
23 13.47 10.56 17.50
24 13.36 10.30 17.21
25 13.23 9.49 16.81
26 13.07 9.16 16.40
27 12.90 8.48 15.85
28 12.70 7.97 15.19
29 12.49 7.12 14.81
30 12.27 6.36 14.41
31 12.04 5.65 13.87
32 11.80 4.92 13.44
33 11.56 4.24 13.03
34 11.31 3.61 12.62
35 11.06 3.04 12.21
36 10.82 2.59 11.79
37 10.58 2.19 11.45
38 10.34 1.84 11.18
39 10.10 1.55 10.99
40 9.87 1.31 10.87"""
def tab(s): return [tuple(float(v) for v in l.split()) for l in s.strip().split("\n")]
# observed mortality by volume group: mean volume of the group, %, Wilson lower, upper, label n/N
G_NON = [(3.2, 11.5, 6.2, 20.5, "9/78"), (5.9, 6.7, 2.9, 14.7, "5/75"), (8.2, 6.7, 3.1, 13.9, "6/89"), (12.1, 3.8, 2.0, 7.1, "9/237"), (16.9, 2.8, 1.3, 5.9, "6/216"), (30.2, 5.0, 3.3, 7.4, "23/461")]
G_ACU = [(6.3, 11.6, 5.1, 24.5, "5/43"), (8.3, 12.7, 6.8, 22.4, "9/71"), (12.8, 15.0, 11.5, 19.3, "48/321"), (16.8, 10.9, 7.8, 15.0, "32/293"), (28.5, 12.6, 10.6, 14.8, "122/970")]
RUG_NON = [2.4, 2.9, 3.3, 4.7, 5.4, 5.9, 8.0, 9.7, 10.9, 12.0, 13.0, 16.0, 18.3, 27.0, 28.9]
RUG_ACU = [10.1, 10.3, 10.3, 11.4, 11.6, 11.9, 13.9, 15.0, 17.7, 19.9, 21.0, 22.0, 27.3, 27.6, 34.1]

def fig1():
    W, H = 1040, 520; PW, PH = 400, 330; L = [90, 590]; TOP = 86; XM, YM = 40, 25
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}"><rect width="{W}" height="{H}" fill="#ffffff"/>']
    def panel(x0, letter, title, curve, groups, rug, ptxt, cp):
        X = lambda v: x0 + PW * v / XM; Y = lambda p: TOP + PH * (1 - p / YM)
        o.append(T(x0 - 52, TOP - 34, letter, 17, weight="bold")); o.append(T(x0 - 32, TOP - 34, title, 15, weight="bold"))
        for p in (0, 5, 10, 15, 20, 25):
            o.append(f'<line x1="{x0}" x2="{x0+PW}" y1="{Y(p):.1f}" y2="{Y(p):.1f}" stroke="{GRID}" stroke-width="1"/>'); o.append(T(x0 - 9, Y(p) + 4, str(p), 12, "end", MUTE))
        for v in (0, 10, 20, 30, 40):
            o.append(f'<line x1="{X(v):.1f}" x2="{X(v):.1f}" y1="{TOP+PH}" y2="{TOP+PH+5}" stroke="{MUTE}" stroke-width="1"/>'); o.append(T(X(v), TOP + PH + 20, str(v), 12, "middle", MUTE))
        o.append(f'<line x1="{x0}" x2="{x0+PW}" y1="{TOP+PH}" y2="{TOP+PH}" stroke="{MUTE}" stroke-width="1"/>')
        if cp:
            o.append(f'<rect x="{X(6):.1f}" y="{TOP}" width="{X(23)-X(6):.1f}" height="{PH}" fill="#EEF1F0"/>')
            for p in (5, 10, 15, 20): o.append(f'<line x1="{X(6):.1f}" x2="{X(23):.1f}" y1="{Y(p):.1f}" y2="{Y(p):.1f}" stroke="#FFFFFF" stroke-width="1"/>')
            o.append(f'<line x1="{X(cp):.1f}" x2="{X(cp):.1f}" y1="{TOP}" y2="{TOP+PH}" stroke="{RED}" stroke-width="1.4" stroke-dasharray="5 4"/>')
            o.append(T(X(cp) + 6, TOP + 13, "Change-point 10", 11.5, fill=RED)); o.append(T(X(cp) + 6, TOP + 28, "(95% CI 6-23, shaded)", 11.5, fill=RED))
        up = " ".join(f"{X(v):.1f},{Y(min(u, YM)):.1f}" for v, p, l, u in curve); lo = " ".join(f"{X(v):.1f},{Y(l):.1f}" for v, p, l, u in reversed(curve))
        o.append(f'<polygon points="{up} {lo}" fill="{BAND}"/>')
        o.append(f'<polyline points="{" ".join(f"{X(v):.1f},{Y(p):.1f}" for v, p, l, u in curve)}" fill="none" stroke="{BLUE}" stroke-width="2.4" stroke-linejoin="round" stroke-linecap="round"/>')
        for v, p, l, u, lab in groups:
            o.append(f'<line x1="{X(v):.1f}" x2="{X(v):.1f}" y1="{Y(min(u, YM)):.1f}" y2="{Y(l):.1f}" stroke="{PT}" stroke-width="1.2"/>')
            o.append(f'<circle cx="{X(v):.1f}" cy="{Y(p):.1f}" r="4.6" fill="#ffffff" stroke="{PT}" stroke-width="1.6"/>')
        for v in rug: o.append(f'<line x1="{X(v):.1f}" x2="{X(v):.1f}" y1="{TOP+PH-9}" y2="{TOP+PH-1}" stroke="{LIGHT}" stroke-width="2"/>')
        for i, s in enumerate(ptxt): o.append(T(x0 + PW - 6, TOP + 13 + 15 * i, s, 11.5, "end", MUTE, style="italic"))
        o.append(T(x0 + PW / 2, TOP + PH + 42, "Annual institutional volume (operations per year)", 12.5, "middle"))
    panel(L[0], "A", "Non-acute surgery", tab(NON), G_NON, RUG_NON, ["p for non-linearity = .011", "p for overall association = .087"], None)
    panel(L[1], "B", "Acute surgery", tab(ACU), G_ACU, RUG_ACU, ["p for non-linearity = .44", "p for overall association = .65"], None)
    o.append(T(30, TOP + PH / 2, "Case-mix-standardised 30-day mortality (%)", 12.5, "middle", rot=-90))
    y = H - 34; x = 90
    o.append(f'<rect x="{x}" y="{y-9}" width="30" height="12" fill="{BAND}"/><line x1="{x}" x2="{x+30}" y1="{y-3}" y2="{y-3}" stroke="{BLUE}" stroke-width="2.4"/>'); o.append(T(x + 38, y + 1, "Spline estimate with 95% CI", 12))
    x = 320; o.append(f'<line x1="{x+8}" x2="{x+8}" y1="{y-12}" y2="{y+6}" stroke="{PT}" stroke-width="1.2"/><circle cx="{x+8}" cy="{y-3}" r="4.6" fill="#fff" stroke="{PT}" stroke-width="1.6"/>'); o.append(T(x + 22, y + 1, "Observed mortality by volume group (95% CI)", 12))
    x = 640; o.append(f'<line x1="{x+4}" x2="{x+4}" y1="{y-8}" y2="{y+1}" stroke="{LIGHT}" stroke-width="2"/><line x1="{x+10}" x2="{x+10}" y1="{y-8}" y2="{y+1}" stroke="{LIGHT}" stroke-width="2"/>'); o.append(T(x + 20, y + 1, "Mean annual volume of each centre", 12))
    o.append("</svg>"); open("figure1_volume_outcome.svg", "w").write("\n".join(o))

# ---------------------------------------------------------------- Figure 2
# The segmented model on the relative scale: odds of death relative to the change-point.
# For a volume v the fitted odds ratio is slope_below^(v - cp) below and slope_above^(v - cp) above the change-point,
# so line and band follow exactly from the reported slopes and their confidence intervals (no patient-level data needed).
def fig2():
    import math
    W, H = 1040, 560; PW, PH = 400, 320; TOP = 96; XM = 30; lo, hi = math.log(0.5), math.log(16)
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}"><rect width="{W}" height="{H}" fill="#ffffff"/>']
    P = [("A", "30-day mortality", 10, (6, 23), (0.80, 0.72, 0.89, "0.44-0.96"), (1.02, 0.98, 1.06, "0.94-1.13"), 2, ".026"),
         ("B", "In-hospital mortality", 12, (6, 26), (0.83, 0.78, 0.89, "0.50-0.93"), (1.03, 0.98, 1.08, "0.97-1.46"), 2, ".026")]
    for k, (let, ttl, cp, cpci, bl, ab, vmin, pt) in enumerate(P):
        x0 = 90 + k * 500; X = lambda v: x0 + PW * v / XM; Y = lambda r: TOP + PH * (1 - (math.log(r) - lo) / (hi - lo))
        o.append(T(x0 - 52, TOP - 40, let, 17, weight="bold")); o.append(T(x0 - 32, TOP - 40, ttl, 15, weight="bold"))
        o.append(f'<rect x="{X(cpci[0]):.1f}" y="{TOP}" width="{X(cpci[1])-X(cpci[0]):.1f}" height="{PH}" fill="#EEF1F0"/>')
        for r in (0.5, 1, 2, 4, 8, 16):
            o.append(f'<line x1="{x0}" x2="{x0+PW}" y1="{Y(r):.1f}" y2="{Y(r):.1f}" stroke="{"#FFFFFF" if False else GRID}" stroke-width="1"/>'); o.append(T(x0 - 9, Y(r) + 4, f"{r:g}", 12, "end", MUTE))
        o.append(f'<line x1="{x0}" x2="{x0+PW}" y1="{Y(1):.1f}" y2="{Y(1):.1f}" stroke="{MUTE}" stroke-width="1.1"/>')
        for v in (0, 10, 20, 30):
            o.append(f'<line x1="{X(v):.1f}" x2="{X(v):.1f}" y1="{TOP+PH}" y2="{TOP+PH+5}" stroke="{MUTE}" stroke-width="1"/>'); o.append(T(X(v), TOP + PH + 20, str(v), 12, "middle", MUTE))
        o.append(f'<line x1="{x0}" x2="{x0+PW}" y1="{TOP+PH}" y2="{TOP+PH}" stroke="{MUTE}" stroke-width="1"/>')
        vs = [vmin + i * 0.5 for i in range(int((XM - vmin) / 0.5) + 1)]
        f = lambda v, b, a: (b if v < cp else a) ** (v - cp)
        clip = lambda r: min(max(r, 0.5), 16)
        up = [(v, max(f(v, bl[1], ab[1]), f(v, bl[2], ab[2]))) for v in vs]; dn = [(v, min(f(v, bl[1], ab[1]), f(v, bl[2], ab[2]))) for v in vs]
        o.append('<polygon points="' + " ".join(f"{X(v):.1f},{Y(clip(r)):.1f}" for v, r in up) + " " + " ".join(f"{X(v):.1f},{Y(clip(r)):.1f}" for v, r in reversed(dn)) + f'" fill="{BAND}"/>')
        o.append(f'<line x1="{X(cp):.1f}" x2="{X(cp):.1f}" y1="{TOP}" y2="{TOP+PH}" stroke="{INK}" stroke-width="1.4" stroke-dasharray="5 4"/>')
        o.append('<polyline points="' + " ".join(f"{X(v):.1f},{Y(f(v, bl[0], ab[0])):.1f}" for v in vs) + f'" fill="none" stroke="{BLUE}" stroke-width="2.6" stroke-linejoin="round" stroke-linecap="round"/>')
        o.append(f'<circle cx="{X(cp):.1f}" cy="{Y(1):.1f}" r="4.5" fill="#fff" stroke="{BLUE}" stroke-width="2.2"/>')
        o.append(T(X(cp) + 7, TOP + 14, f"Change-point {cp}", 11.5, weight="bold")); o.append(T(X(cp) + 7, TOP + 29, f"(95% CI {cpci[0]}-{cpci[1]}, shaded)", 11.5, fill=MUTE))
        o.append(T(X(cp) + 7, TOP + 52, "Below: OR " + f"{bl[0]:.2f}" + " per operation", 11.5)); o.append(T(X(cp) + 7, TOP + 67, f"95% CI {bl[1]:.2f}-{bl[2]:.2f}; bootstrap {bl[3]}", 11.5, fill=MUTE))
        o.append(T(X(cp) + 7, TOP + 90, "Above: OR " + f"{ab[0]:.2f}" + " per operation", 11.5)); o.append(T(X(cp) + 7, TOP + 105, f"95% CI {ab[1]:.2f}-{ab[2]:.2f}; bootstrap {ab[3]}", 11.5, fill=MUTE))
        o.append(T(x0 + PW - 6, TOP + PH - 12, f"Segmented versus linear model: p = {pt}", 11.5, "end", MUTE, style="italic"))
        o.append(T(x0 + PW / 2, TOP + PH + 42, "Annual institutional volume (operations per year)", 12.5, "middle"))
    o.append(T(30, TOP + PH / 2, "Odds of death relative to the change-point (log scale)", 12.5, "middle", rot=-90))
    y = H - 34; x = 90
    o.append(f'<rect x="{x}" y="{y-9}" width="30" height="12" fill="{BAND}"/><line x1="{x}" x2="{x+30}" y1="{y-3}" y2="{y-3}" stroke="{BLUE}" stroke-width="2.6"/>'); o.append(T(x + 38, y + 1, "Segmented model with 95% CI (conditional on the change-point)", 12))
    x = 560; o.append(f'<line x1="{x+8}" x2="{x+8}" y1="{y-12}" y2="{y+6}" stroke="{INK}" stroke-width="1.4" stroke-dasharray="5 4"/>'); o.append(T(x + 22, y + 1, "Estimated change-point", 12))
    o.append("</svg>"); open("figure2_segmented.svg", "w").write("\n".join(o))

# ---------------------------------------------------------------- Figure 4 (forest)
def fig4():
    import math
    rows = [("Non-acute surgery", None), ("30-day mortality", (0.93, 0.58, 1.50, ".70", "OR")), ("In-hospital mortality", (0.89, 0.49, 1.62, ".61", "OR")), ("One-year mortality", (1.05, 0.73, 1.51, ".74", "OR")),
            ("FTR, 30 days", (1.13, 0.63, 2.02, ".57", "OR")), ("Long-term mortality", (1.01, 0.87, 1.16, ".94", "HR")), ("Long-term mortality from day 30", (1.04, 0.90, 1.22, ".55", "HR")),
            ("Acute surgery", None), ("30-day mortality", (0.92, 0.76, 1.10, ".27", "OR")), ("In-hospital mortality", (0.90, 0.74, 1.10, ".22", "OR")), ("One-year mortality", (0.86, 0.71, 1.04, ".090", "OR")),
            ("FTR, 30 days", (0.75, 0.52, 1.07, ".088", "OR")), ("Long-term mortality", (0.86, 0.78, 0.94, ".003", "HR")), ("Long-term mortality from day 30", (0.73, 0.61, 0.87, ".002", "HR"))]
    W = 900; rh = 30; top = 74; H = top + rh * len(rows) + 70; x1 = 300; pw = 300; lo, hi = math.log(0.4), math.log(2.5); X = lambda v: x1 + pw * (math.log(v) - lo) / (hi - lo)
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}"><rect width="{W}" height="{H}" fill="#ffffff"/>']
    o.append(T(40, 40, "Outcome", 12.5, weight="bold")); o.append(T(x1 + pw + 20, 40, "Estimate (95% CI)", 12.5, weight="bold")); o.append(T(W - 40, 40, "p", 12.5, "end", weight="bold", style="italic"))
    o.append(f'<line x1="40" x2="{W-40}" y1="52" y2="52" stroke="{INK}" stroke-width="1.2"/>')
    yb = top + rh * len(rows) - 8
    for v in (0.5, 0.75, 1, 1.5, 2):
        o.append(f'<line x1="{X(v):.1f}" x2="{X(v):.1f}" y1="{top-12}" y2="{yb}" stroke="{GRID if v != 1 else MUTE}" stroke-width="{1 if v != 1 else 1.2}"/>'); o.append(T(X(v), yb + 18, f"{v:g}", 12, "middle", MUTE))
    o.append(T(x1 + pw / 2, yb + 40, "OR or HR per 10 additional operations per year", 12.5, "middle"))
    o.append(f'<rect x="40" y="{yb+30}" width="10" height="10" fill="{BLUE}"/>'); o.append(T(56, yb + 40, "Odds ratio (CR2)", 11.5, fill=MUTE))
    o.append(f'<circle cx="170" cy="{yb+35}" r="5.5" fill="#fff" stroke="{BLUE}" stroke-width="2.2"/>'); o.append(T(182, yb + 40, "Hazard ratio", 11.5, fill=MUTE))
    o.append(T(X(0.42), yb + 58, "Lower with higher volume", 11, "start", MUTE, style="italic")); o.append(T(X(2.4), yb + 58, "Higher with higher volume", 11, "end", MUTE, style="italic"))
    for i, (lab, v) in enumerate(rows):
        y = top + i * rh
        if v is None: o.append(T(40, y + 4, lab, 13, weight="bold")); continue
        e, a, b, p, kind = v
        o.append(T(56, y + 4, lab, 12.5))
        o.append(f'<line x1="{X(a):.1f}" x2="{X(b):.1f}" y1="{y}" y2="{y}" stroke="{BLUE}" stroke-width="2"/>')
        o.append(f'<rect x="{X(e)-5:.1f}" y="{y-5}" width="10" height="10" fill="{BLUE}"/>' if kind == "OR" else f'<circle cx="{X(e):.1f}" cy="{y}" r="5.5" fill="#fff" stroke="{BLUE}" stroke-width="2.2"/>')
        o.append(T(x1 + pw + 20, y + 4, f"{kind} {e:.2f} ({a:.2f}-{b:.2f})", 12.5)); o.append(T(W - 40, y + 4, p, 12.5, "end"))
    o.append("</svg>"); open("figure4_forest.svg", "w").write("\n".join(o))

fig1(); fig2(); fig4(); print("ok")
