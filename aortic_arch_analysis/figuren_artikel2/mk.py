import math
DK,LT,INK,MUT,GRID,BAND="#0A7353","#8FCDB4","#1F2A2E","#5C6B70","#E3E8E6","#CFE9DC"
HALO=' paint-order="stroke" stroke="#FFFFFF" stroke-width="5" stroke-linejoin="round"'
def head(W,H,title,sub):
    return [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" font-family="Helvetica, Arial, sans-serif" role="img" aria-label="{title}">',
            f'<rect width="{W}" height="{H}" fill="#FFFFFF"/>', f'<text x="40" y="40" font-size="21" font-weight="700" fill="{INK}">{title}</text>',
            f'<text x="40" y="64" font-size="14.5" fill="{MUT}">{sub}</text>']
def notes(o,H,lines):
    for i,ln in enumerate(lines): o.append(f'<text x="40" y="{H-10-16*len(lines)+16*i:.0f}" font-size="11.5" fill="{MUT}">{ln}</text>')
# ---------- Figure 1: standardised 30-day mortality by volume ----------
W,H=960,610; o=head(W,H,"Non-acute surgery: centre volume and 30-day mortality","Mortality falls up to about 10 operations per year; above it, no further decrease."); a=o.append
pts=[(5,8.3,4.7,11.6),(10,5.3,3.2,7.5),(15,3.7,2.3,5.5),(20,3.0,2.0,4.8),(25,3.0,2.0,5.3),(30,3.5,2.5,14.2)]
x0,x1,y0,y1=90,900,110,440; X=lambda v:x0+v/32*(x1-x0); Y=lambda r:y1-r/14*(y1-y0)
for r in range(0,15,2):
    a(f'<line x1="{x0}" x2="{x1}" y1="{Y(r):.1f}" y2="{Y(r):.1f}" stroke="{GRID}" stroke-width="1"/>'); a(f'<text x="{x0-10}" y="{Y(r)+5:.1f}" font-size="14" text-anchor="end" fill="{MUT}">{r}</text>')
for v in range(0,31,5): a(f'<text x="{X(v):.1f}" y="{y1+22}" font-size="14" text-anchor="middle" fill="{MUT}">{v}</text>')
a(f'<line x1="{x0}" x2="{x1}" y1="{y1}" y2="{y1}" stroke="{MUT}" stroke-width="1"/>')
a(f'<text x="{(x0+x1)/2}" y="{y1+50}" font-size="15" text-anchor="middle" fill="{INK}">Non-acute arch operations per centre per year</text>')
a(f'<text transform="translate(38,{(y0+y1)/2}) rotate(-90)" font-size="15" text-anchor="middle" fill="{INK}">Standardised 30-day mortality (%)</text>')
a(f'<defs><clipPath id="c"><rect x="{x0}" y="{y0}" width="{x1-x0}" height="{y1-y0}"/></clipPath></defs>')
a(f'<rect x="{X(6):.1f}" y="{y0}" width="{X(23)-X(6):.1f}" height="{y1-y0}" fill="#F1F4F3"/>')
a('<polygon clip-path="url(#c)" fill="'+BAND+'" points="'+" ".join(f"{X(v):.1f},{Y(h):.1f}" for v,_,_,h in pts)+" "+" ".join(f"{X(v):.1f},{Y(l):.1f}" for v,_,l,_ in reversed(pts))+'"/>')
a(f'<line x1="{x0}" x2="{x1}" y1="{Y(5.1):.1f}" y2="{Y(5.1):.1f}" stroke="{MUT}" stroke-width="1.2" stroke-dasharray="5 4"/>')
a(f'<text x="{x1-6}" y="{Y(5.1)-7:.1f}" font-size="13" text-anchor="end" fill="{MUT}"{HALO}>Overall 5.1%</text>')
a(f'<line x1="{X(10):.1f}" x2="{X(10):.1f}" y1="{y0}" y2="{y1}" stroke="{INK}" stroke-width="1.4" stroke-dasharray="3 4"/>')
a(f'<polyline fill="none" stroke="{DK}" stroke-width="2.8" stroke-linejoin="round" points="'+" ".join(f"{X(v):.1f},{Y(m):.1f}" for v,m,_,_ in pts)+'"/>')
for v,m,l,h in pts:
    a(f'<circle cx="{X(v):.1f}" cy="{Y(m):.1f}" r="5.5" fill="{DK}" stroke="#FFFFFF" stroke-width="2"/>')
    a(f'<text x="{X(v):.1f}" y="{Y(m)-13:.1f}" font-size="13.5" font-weight="700" text-anchor="middle" fill="{INK}"{HALO}>{m:.1f}%</text>')
a(f'<text x="{X(14.5):.1f}" y="{y0-10}" font-size="14" font-weight="700" text-anchor="middle" fill="{INK}">Change-point 10 (95% CI 6–23)</text>')
a(f'<text x="{X(16):.1f}" y="{Y(12.2):.1f}" font-size="14" font-weight="700" fill="{INK}"{HALO}>Below: OR 0.80 per additional operation (0.72–0.89)</text>')
a(f'<text x="{X(16):.1f}" y="{Y(12.2)+19:.1f}" font-size="14" font-weight="700" fill="{INK}"{HALO}>Above: OR 1.02 per additional operation (0.98–1.06)</text>')
a(f'<text x="{X(16):.1f}" y="{Y(12.2)+38:.1f}" font-size="13" fill="{MUT}"{HALO}>Change-point versus a linear association: p=.026</text>')
notes(o,H,["Case-mix-standardised 30-day mortality from a restricted cubic spline model; 1156 non-acute isolated arch operations, 58 deaths, 15 centres, 2018–2024.",
 "Green band: 95% CI (bootstrap of centres); the upper limit at 30 operations per year (14.2%) is cut off. Grey area: 95% CI of the change-point of the segmented model. Slopes: segmented logistic",
 "regression (CR2). Adjusted for age, sex, EuroSCORE II, previous cardiac surgery and year. The location of the change-point depended on the volume measure."])
o.append('</svg>'); open("fig1_nonacute_volume_30d.svg","w").write("\n".join(o))
# ---------- generic forest ----------
def forest(fn,title,sub,rows,xlab,series,note,xmin=0.4,xmax=9,ticks=(0.5,1,2,4,8)):
    rowh=46; W=960; top=118; H=top+rowh*len(rows)+70+16*len(note)+26; o=head(W,H,title,sub); a=o.append
    x0,x1=430,900; X=lambda r:x0+(math.log(r)-math.log(xmin))/(math.log(xmax)-math.log(xmin))*(x1-x0); yb=top+rowh*len(rows)
    for t in ticks:
        a(f'<line x1="{X(t):.1f}" x2="{X(t):.1f}" y1="{top-8}" y2="{yb}" stroke="{MUT if t==1 else GRID}" stroke-width="{1.2 if t==1 else 1}" {"stroke-dasharray=\'5 4\'" if t==1 else ""}/>')
        a(f'<text x="{X(t):.1f}" y="{yb+20}" font-size="13.5" text-anchor="middle" fill="{MUT}">{t:g}</text>')
    a(f'<text x="{(x0+x1)/2}" y="{yb+44}" font-size="14.5" text-anchor="middle" fill="{INK}">{xlab}</text>')
    for k,(nm,_) in enumerate(series):
        lx=40+k*210; a(f'<circle cx="{lx+7}" cy="92" r="6" fill="{DK if k==0 else "#FFFFFF"}" stroke="{DK}" stroke-width="2"/>'); a(f'<text x="{lx+20}" y="97" font-size="13.5" fill="{INK}">{nm}</text>')
    for i,(lab,vals) in enumerate(rows):
        yc=top+rowh*i+rowh/2
        if i%2==0: a(f'<rect x="30" y="{top+rowh*i}" width="{W-60}" height="{rowh}" fill="#F7F9F8"/>')
        a(f'<text x="40" y="{yc+5:.1f}" font-size="14.5" fill="{INK}">{lab}</text>')
    for i,(lab,vals) in enumerate(rows):
        yc=top+rowh*i+rowh/2
        for k,(m,l,h) in enumerate(vals):
            y=yc+(-9 if k==0 else 9) if len(vals)>1 else yc
            a(f'<line x1="{X(max(l,xmin)):.1f}" x2="{X(min(h,xmax)):.1f}" y1="{y:.1f}" y2="{y:.1f}" stroke="{DK}" stroke-width="2"/>')
            a(f'<circle cx="{X(m):.1f}" cy="{y:.1f}" r="6" fill="{DK if k==0 else "#FFFFFF"}" stroke="{DK}" stroke-width="2"/>')
            a(f'<text x="{x0-14}" y="{y+4.5:.1f}" font-size="12.5" text-anchor="end" fill="{MUT}">{m:.2f} ({l:.2f}–{h:.2f})</text>')
    notes(o,H,note); o.append('</svg>'); open(fn,"w").write("\n".join(o))
S=[("30-day mortality",0),("In-hospital mortality",1)]
forest("fig2_nonacute_fixed_limits.svg","Non-acute surgery: mortality below fixed volume limits","The excess mortality in low-volume centre-years fades as the limit rises and is absent from 15 operations per year.",
 [("Fewer than 5 per year",[(2.75,1.49,5.07),(2.90,1.58,5.31)]),("Fewer than 8",[(2.20,1.22,3.98),(2.39,1.35,4.24)]),("Fewer than 10",[(2.04,1.00,4.19),(2.49,1.15,5.38)]),
  ("Fewer than 12",[(1.70,0.87,3.33),(2.07,1.01,4.25)]),("Fewer than 15",[(1.46,0.68,3.17),(1.53,0.64,3.65)]),("Fewer than 20",[(1.04,0.53,2.04),(1.24,0.53,2.91)])],
 "Odds ratio, centre-years below versus at or above the limit (log scale)",S,
 ["Logistic regression with cluster-robust (CR2) 95% CI; 1156 non-acute isolated arch operations in 15 centres, 2018–2024 (58 deaths within 30 days, 54 in hospital).",
  "Volume: non-acute operations in the same centre and year. Adjusted for age, sex, EuroSCORE II, previous cardiac surgery and year."])
forest("fig3_nonacute_adjustment.svg","Non-acute surgery: is the volume effect explained by extent or perfusion?","Odds ratio for centre-years with fewer than 10 operations; the estimate does not shrink after adjustment.",
 [("Main model, all patients",[(2.04,1.00,4.19),(2.49,1.15,5.38)]),("+ extent of repair",[(2.21,1.15,4.26),(2.74,1.33,5.65)]),("Main model, temperature recorded",[(2.05,0.96,4.37),(2.80,1.29,6.09)]),
  ("+ arrest, temperature, deep hypothermia",[(2.41,1.26,4.60),(3.45,1.89,6.32)]),("+ perfusion and extent of repair",[(2.49,1.32,4.69),(3.89,2.11,7.17)])],
 "Odds ratio, fewer than 10 versus 10 or more operations per year (log scale)",S,
 ["Logistic regression with cluster-robust (CR2) 95% CI. Extent: aortic segments involved and frozen elephant trunk or hybrid repair. Perfusion: circulatory arrest, nadir temperature",
  "and deep hypothermia (≤20 °C). Models with temperature include the 890 patients with a recorded nadir temperature. Adjusted for age, sex,",
  "EuroSCORE II, previous cardiac surgery and year."])
# ---------- Figure 4: acute, below vs above median ----------
W,H=960,560; o=head(W,H,"Acute surgery: outcome in centres below and above the median volume","The difference is largest for failure to rescue: death among patients with a major complication."); a=o.append
G=[("In-hospital\nmortality",16.4,11.4,".020"),("30-day\nmortality",15.0,11.9,".12"),("One-year\nmortality",19.8,15.4,".081"),("FTR,\nin hospital",34.8,17.0,".002"),("FTR,\n30 days",28.9,18.5,".014"),("FTR,\none year",38.3,25.1,".037")]
x0,x1,y0,y1=90,900,120,410; Y=lambda r:y1-r/40*(y1-y0)
for r in range(0,41,10):
    a(f'<line x1="{x0}" x2="{x1}" y1="{Y(r):.1f}" y2="{Y(r):.1f}" stroke="{GRID}" stroke-width="1"/>'); a(f'<text x="{x0-10}" y="{Y(r)+5:.1f}" font-size="14" text-anchor="end" fill="{MUT}">{r}</text>')
a(f'<text transform="translate(38,{(y0+y1)/2}) rotate(-90)" font-size="15" text-anchor="middle" fill="{INK}">Patients (%)</text>')
a(f'<rect x="{x0}" y="84" width="14" height="14" rx="3" fill="{LT}"/><text x="{x0+22}" y="96" font-size="13.5" fill="{INK}">Below median volume (7 centres)</text>')
a(f'<rect x="{x0+260}" y="84" width="14" height="14" rx="3" fill="{DK}"/><text x="{x0+282}" y="96" font-size="13.5" fill="{INK}">Above median volume (8 centres)</text>')
gw=(x1-x0)/len(G); bw=44
for i,(lab,lo,hi,p) in enumerate(G):
    cx=x0+gw*(i+.5)
    for k,(v,col) in enumerate([(lo,LT),(hi,DK)]):
        bx=cx-bw-1+k*(bw+2); a(f'<path d="M{bx:.1f},{y1} V{Y(v)+4:.1f} q0,-4 4,-4 h{bw-8} q4,0 4,4 V{y1} Z" fill="{col}"/>')
        a(f'<text x="{bx+bw/2:.1f}" y="{Y(v)-7:.1f}" font-size="13.5" font-weight="700" text-anchor="middle" fill="{INK}">{v:.1f}</text>')
    for j,t in enumerate(lab.split("\n")): a(f'<text x="{cx:.1f}" y="{y1+22+17*j}" font-size="13.5" text-anchor="middle" fill="{INK}">{t}</text>')
    a(f'<text x="{cx:.1f}" y="{y1+62}" font-size="12.5" text-anchor="middle" fill="{MUT}">p={p}</text>')
a(f'<line x1="{x0}" x2="{x1}" y1="{y1}" y2="{y1}" stroke="{MUT}" stroke-width="1"/>')
a(f'<line x1="{x0+gw*3:.1f}" x2="{x0+gw*3:.1f}" y1="{y0}" y2="{y1+66}" stroke="{GRID}" stroke-width="1.2"/>')
notes(o,H,["1848 acute isolated arch operations in 15 centres, 2018–2024; median centre volume 15 acute operations per year. FTR: failure to rescue (388 patients with a major complication).",
 "P values from logistic regression adjusted for age, sex, EuroSCORE II, previous cardiac surgery and year, with cluster-robust (CR2) standard errors.",
 "The linear association with volume was not significant for mortality (30-day mortality: OR 0.92 per 10 additional operations, 95% CI 0.76–1.10)."])
o.append('</svg>'); open("fig4_acute_median.svg","w").write("\n".join(o))
