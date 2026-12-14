# Figures for paper 3 (perfusion strategy and outcome), drawn from aggregated output of
# artikel3_alles.R (run of 13 December 2026; isolated arch operations, D1, 2013-2024).
# No patient-level data. Curves and odds ratios: within-centre analysis (centre fixed effect, CR2).
import json, math, os
os.chdir(os.path.dirname(os.path.abspath(__file__)))
FONT = "Arial, Helvetica, sans-serif"
INK = "#1F2A2E"; MUTE = "#5C6B70"; GRID = "#E3E8E6"; PINE = "#0A7353"; LIGHT = "#8FCDB4"; BAND = "#CFE9DC"; MID = "#3E9C78"

def T(x, y, s, size=12, anchor="start", fill=INK, weight="normal", rot=None):
    r = f' transform="rotate({rot} {x:.1f} {y:.1f})"' if rot is not None else ""
    return f'<text x="{x:.1f}" y="{y:.1f}" font-family="{FONT}" font-size="{size}" text-anchor="{anchor}" fill="{fill}" font-weight="{weight}"{r}>{s}</text>'
def L(x1, y1, x2, y2, c=INK, w=1, dash=None):
    d = f' stroke-dasharray="{dash}"' if dash else ""
    return f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{c}" stroke-width="{w}"{d}/>'
def svg(w, h, body): return f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}"><rect width="{w}" height="{h}" fill="#fff"/>' + "".join(body) + "</svg>"
def fp(p): return "p<.001" if p < .001 else "p=" + f"{p:.3f}".lstrip("0")

# ------------------------------------------------------------------ Figure 1: practice
ERA = ["2013–2016", "2017–2020", "2021–2024"]; ECOL = [LIGHT, MID, PINE]
IND = ["Deep hypothermia\n(≤20 °C)", "Nadir >28 °C", "Circulatory\narrest", "Arrest\n≥40 min"]
PR = {"Acute": dict(v=[[32.9, 30.4, 24.8], [4.5, 3.3, 4.8], [83.6, 93.0, 94.0], [63.1, 63.6, 65.0]], p=[.451, .544, .467, .798]),
      "Non-acute": dict(v=[[25.2, 28.3, 24.9], [5.9, 8.2, 9.3], [83.2, 88.8, 88.2], [52.1, 47.1, 41.1]], p=[.786, .325, .873, .155])}
CEN = {"Acute": [(0, 11, 83), (0, 3, 15), (79, 94, 100), (40, 68, 89)], "Non-acute": [(0, 13, 66), (0, 8, 27), (61, 88, 99), (19, 48, 65)]}
b = []; W = 1000; H = 790
b.append(T(30, 34, "A", 16, weight="bold")); b.append(T(52, 34, "Perfusion practice by period", 14, weight="bold"))
for gi, g in enumerate(["Acute", "Non-acute"]):
    x0 = 80 + gi * 470; y0 = 70; pw = 400; ph = 260
    b.append(T(x0 + pw / 2, y0 - 4, g, 13, "middle", weight="bold"))
    for t in range(0, 101, 20):
        y = y0 + ph - ph * t / 100; b.append(L(x0, y, x0 + pw, y, GRID)); b.append(T(x0 - 8, y + 4, str(t), 11, "end", MUTE))
    b.append(L(x0, y0 + ph, x0 + pw, y0 + ph, INK))
    if gi == 0: b.append(T(x0 - 44, y0 + ph / 2, "Patients (%)", 12, "middle", rot=-90))
    for k in range(4):
        cx = x0 + pw * (k + .5) / 4
        for e in range(3):
            v = PR[g]["v"][k][e]; bx = cx - 39 + e * 26; by = y0 + ph - ph * v / 100
            b.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="24" height="{y0 + ph - by:.1f}" fill="{ECOL[e]}"/>')
        for j, line in enumerate(IND[k].split("\n")): b.append(T(cx, y0 + ph + 18 + j * 14, line, 11, "middle"))
        b.append(T(cx, y0 + ph + 52, "trend " + fp(PR[g]["p"][k]), 10.5, "middle", MUTE))
for e in range(3):
    b.append(f'<rect x="{360 + e * 110}" y="418" width="14" height="14" fill="{ECOL[e]}"/>'); b.append(T(380 + e * 110, 430, ERA[e], 11.5))
y0 = 490; b.append(T(30, y0 - 18, "B", 16, weight="bold")); b.append(T(52, y0 - 18, "Variation between the 15 centres, 2013–2024", 14, weight="bold"))
x0 = 250; pw = 640; rh = 50
for t in range(0, 101, 20):
    x = x0 + pw * t / 100; b.append(L(x, y0, x, y0 + 4 * rh, GRID)); b.append(T(x, y0 + 4 * rh + 16, str(t), 11, "middle", MUTE))
b.append(T(x0 + pw / 2, y0 + 4 * rh + 36, "Proportion of patients per centre (%)", 12, "middle"))
for k in range(4):
    yc = y0 + rh * (k + .5); b.append(T(x0 - 14, yc + 4, IND[k].replace("\n", " "), 12, "end"))
    for gi, (g, col) in enumerate([("Acute", PINE), ("Non-acute", LIGHT)]):
        lo, md, hi = CEN[g][k]; yy = yc - 8 + gi * 16
        b.append(L(x0 + pw * lo / 100, yy, x0 + pw * hi / 100, yy, col, 3))
        b.append(f'<circle cx="{x0 + pw * md / 100:.1f}" cy="{yy:.1f}" r="5.5" fill="{col}" stroke="#fff" stroke-width="1.5"/>')
ly = y0 + 4 * rh + 58
for gi, (g, col) in enumerate([("Acute", PINE), ("Non-acute", LIGHT)]):
    lx = 330 + gi * 200; b.append(L(lx, ly, lx + 28, ly, col, 3)); b.append(f'<circle cx="{lx + 14}" cy="{ly}" r="5.5" fill="{col}" stroke="#fff" stroke-width="1.5"/>'); b.append(T(lx + 36, ly + 4, g, 11.5))
b.append(T(500, ly + 26, "Line: lowest to highest centre; dot: median centre. p<.001 for differences between centres in each characteristic.", 11, "middle", MUTE))
open("figure1_practice.svg", "w").write(svg(W, H, b))

# ------------------------------------------------------------------ Figures 2 and 3: standardised mortality curves
CUR = json.load(open("curven_binnen_centrum_2013_2024.json"))
PV = {("Acute", "Duur", "d30"): .014, ("Acute", "Duur", "d1y"): .002, ("Non-acute", "Duur", "d30"): .036, ("Non-acute", "Duur", "d1y"): .012,
      ("Acute", "Nadir", "d30"): .670, ("Acute", "Nadir", "d1y"): .087, ("Non-acute", "Nadir", "d30"): .382, ("Non-acute", "Nadir", "d1y"): .476}
def curves(kind, fname, xlab, XR, XT):
    b = []; W = 980; H = 700; pw = 380; ph = 230; ymax = 30
    for gi, g in enumerate(["Acute", "Non-acute"]):
        for oi, (o, on) in enumerate([("d30", "30-day mortality"), ("d1y", "One-year mortality")]):
            x0 = 100 + gi * 470; y0 = 70 + oi * 310; lab = "ABCD"[oi * 2 + gi]; xr = XR[g]; xt = XT[g]
            b.append(T(x0 - 70, y0 - 20, lab, 16, weight="bold")); b.append(T(x0, y0 - 20, f"{g} — {on}", 13, weight="bold"))
            sx = lambda x: x0 + pw * (x - xr[0]) / (xr[1] - xr[0]); sy = lambda y: y0 + ph - ph * y / ymax
            for t in range(0, ymax + 1, 5): b.append(L(x0, sy(t), x0 + pw, sy(t), GRID)); b.append(T(x0 - 8, sy(t) + 4, str(t), 11, "end", MUTE))
            for t in xt: b.append(T(sx(t), y0 + ph + 17, str(t), 11, "middle", MUTE)); b.append(L(sx(t), y0 + ph, sx(t), y0 + ph + 4, INK))
            b.append(L(x0, y0 + ph, x0 + pw, y0 + ph, INK))
            b.append(T(x0 + pw / 2, y0 + ph + 38, xlab, 12, "middle"))
            if gi == 0: b.append(T(x0 - 44, y0 + ph / 2, "Standardised mortality (%)", 12, "middle", rot=-90))
            pts = [r for r in CUR[f"{g}|{kind}"] if r[o] is not None]
            up = " ".join(f"{sx(r['x']):.1f},{sy(r[o][2]):.1f}" for r in pts); lo = " ".join(f"{sx(r['x']):.1f},{sy(r[o][1]):.1f}" for r in reversed(pts))
            b.append(f'<polygon points="{up} {lo}" fill="{BAND}"/>')
            b.append(f'<polyline points="{" ".join(f"{sx(r["x"]):.1f},{sy(r[o][0]):.1f}" for r in pts)}" fill="none" stroke="{PINE}" stroke-width="2.5"/>')
            for r in pts: b.append(f'<circle cx="{sx(r["x"]):.1f}" cy="{sy(r[o][0]):.1f}" r="3.2" fill="{PINE}"/>')
            b.append(T(x0 + pw - 4, y0 + 16, fp(PV[(g, kind, o)]), 11.5, "end", MUTE))
    b.append(T(100, H - 18, "Line: standardised mortality within centres (centre fixed effect; adjusted for age, sex, EuroSCORE II and previous cardiac surgery); band: 95% CI. p: any association (CR2).", 11, fill=MUTE))
    open(fname, "w").write(svg(W, H, b))
curves("Duur", "figure2_arrest_duration.svg", "Duration of circulatory arrest (min)", {"Acute": (20, 80), "Non-acute": (20, 80)}, {"Acute": range(20, 81, 10), "Non-acute": range(20, 81, 10)})
curves("Nadir", "figure3_nadir_temperature.svg", "Nadir temperature (°C)", {"Acute": (18, 28), "Non-acute": (18, 32)}, {"Acute": range(18, 29, 2), "Non-acute": range(18, 33, 2)})

# ------------------------------------------------------------------ Figure 4: forest, within-centre odds ratios
M = json.load(open("hoofdtabel_2013_2024.json"))
EXP = [("Nadirtemperatuur, per 2 C kouder", "Nadir temperature, per 2 °C colder"), ("Diepe hypothermie", "Deep hypothermia (≤20 °C) vs warmer"),
       ("Circulatiestilstand, ja versus nee", "Circulatory arrest, yes vs no"), ("Duur circulatiestilstand, per 10 min", "Arrest duration, per 10 min"),
       ("ECC-duur, per 30 min", "CPB duration, per 30 min")]
OUT = [("30-dagensterfte", "30-day mortality"), ("Eenjaarssterfte", "One-year mortality"), ("Nierfalen", "Renal failure"), ("Beroerte met restverschijnselen", "Stroke with deficit")]
def parse(s):
    a, rest = s.split(" ("); lo, hi = rest.rstrip(")").split("-"); return float(a), float(lo), float(hi)
LO, HI = 0.2, 12.0
rows = sum(1 + len(OUT) for _ in EXP); rh = 19; top = 90; W = 1290; H = top + rows * rh + 90
b = []; lx = 30; cols = [(400, "Acute", "ACUTE 2013-2024"), (850, "Non-acute", "NON-ACUTE 2013-2024")]; pw = 280
b.append(T(lx, 40, "Within-centre odds ratios (95% CI), 2013–2024", 14, weight="bold"))
for x0, g, key in cols:
    sx = lambda v: x0 + pw * (math.log(v) - math.log(LO)) / (math.log(HI) - math.log(LO))
    b.append(T(x0 + pw / 2, top - 30, g, 13, "middle", weight="bold"))
    for t in [0.25, 0.5, 1, 2, 4, 8]:
        b.append(L(sx(t), top - 12, sx(t), top + rows * rh, GRID if t != 1 else MUTE, 1, None if t != 1 else "4,3"))
        b.append(T(sx(t), top + rows * rh + 16, f"{t:g}", 11, "middle", MUTE))
    b.append(T(x0 + pw / 2, top + rows * rh + 36, "Odds ratio (log scale)", 12, "middle"))
    r = 0
    for ek, en in EXP:
        r += 1
        for ok, on in OUT:
            yc = top + r * rh + rh / 2 - 8; e = M[key][ek][ok]; o, l, h = parse(e["within"]); p = float(e["p_within"].replace("<.001", "0.0009"))
            col = PINE if p < .05 else LIGHT
            b.append(L(sx(max(l, LO)), yc, sx(min(h, HI)), yc, col, 2))
            if h > HI: b.append(f'<polygon points="{sx(HI):.1f},{yc - 4:.1f} {sx(HI) + 7:.1f},{yc:.1f} {sx(HI):.1f},{yc + 4:.1f}" fill="{col}"/>')
            b.append(f'<rect x="{sx(o) - 4:.1f}" y="{yc - 4:.1f}" width="8" height="8" fill="{col}"/>')
            b.append(T(x0 + pw + 12, yc + 4, f"{o:.2f} ({l:.2f}–{h:.2f})", 10.5, fill=INK if p < .05 else MUTE))
            r += 1
r = 0
for ek, en in EXP:
    b.append(T(lx, top + r * rh + rh / 2 - 4, en, 12, weight="bold")); r += 1
    for ok, on in OUT: b.append(T(lx + 16, top + r * rh + rh / 2 - 4, on, 11.5)); r += 1
yl = H - 26
b.append(f'<rect x="{lx}" y="{yl - 9}" width="9" height="9" fill="{PINE}"/>'); b.append(T(lx + 14, yl, "p<.05", 11))
b.append(f'<rect x="{lx + 70}" y="{yl - 9}" width="9" height="9" fill="{LIGHT}"/>'); b.append(T(lx + 84, yl, "p≥.05", 11))
b.append(T(lx + 140, yl, "Centre fixed effect, CR2 variance; adjusted for age, sex, EuroSCORE II and previous cardiac surgery. Arrow: upper limit beyond the axis.", 11, fill=MUTE))
open("figure4_forest_within_centre.svg", "w").write(svg(W, H, b))
print("ok")
