exec(open('mk.py').read().split('# ---------- Figure 1')[0])
exec("def forest"+open('mk.py').read().split('def forest')[1].split('\nS=[')[0])
def bars(fn,title,sub,panels,note,ymax=100,step=20,leg=("Below median volume","Above median volume"),ylab="Patients (%)"):
    W,H=960,570; o=head(W,H,title,sub); a=o.append; x0,x1,y0,y1=90,900,130,410; Y=lambda r:y1-r/ymax*(y1-y0)
    for r in range(0,ymax+1,step):
        a(f'<line x1="{x0}" x2="{x1}" y1="{Y(r):.1f}" y2="{Y(r):.1f}" stroke="{GRID}" stroke-width="1"/>'); a(f'<text x="{x0-10}" y="{Y(r)+5:.1f}" font-size="14" text-anchor="end" fill="{MUT}">{r}</text>')
    a(f'<text transform="translate(38,{(y0+y1)/2}) rotate(-90)" font-size="15" text-anchor="middle" fill="{INK}">{ylab}</text>')
    a(f'<rect x="{x0}" y="84" width="14" height="14" rx="3" fill="{LT}"/><text x="{x0+22}" y="96" font-size="13.5" fill="{INK}">{leg[0]}</text>')
    a(f'<rect x="{x0+260}" y="84" width="14" height="14" rx="3" fill="{DK}"/><text x="{x0+282}" y="96" font-size="13.5" fill="{INK}">{leg[1]}</text>')
    n=sum(len(p[1]) for p in panels); gw=(x1-x0)/n; bw=38; i=0
    for pi,(pn,items) in enumerate(panels):
        a(f'<text x="{x0+gw*(i+len(items)/2):.1f}" y="{y0-10}" font-size="14.5" font-weight="700" text-anchor="middle" fill="{INK}">{pn}</text>')
        if pi: a(f'<line x1="{x0+gw*i:.1f}" x2="{x0+gw*i:.1f}" y1="{y0-24}" y2="{y1+66}" stroke="{GRID}" stroke-width="1.2"/>')
        for lab,lo,hi,p in items:
            cx=x0+gw*(i+.5)
            for k,(v,col) in enumerate([(lo,LT),(hi,DK)]):
                bx=cx-bw-1+k*(bw+2); a(f'<path d="M{bx:.1f},{y1} V{Y(v)+4:.1f} q0,-4 4,-4 h{bw-8} q4,0 4,4 V{y1} Z" fill="{col}"/>')
                a(f'<text x="{bx+bw/2:.1f}" y="{Y(v)-7:.1f}" font-size="13" font-weight="700" text-anchor="middle" fill="{INK}">{v:.1f}</text>')
            for j,t in enumerate(lab.split("\n")): a(f'<text x="{cx:.1f}" y="{y1+22+17*j}" font-size="13.5" text-anchor="middle" fill="{INK}">{t}</text>')
            [a(f'<text x="{cx:.1f}" y="{y1+62+15*j}" font-size="12" text-anchor="middle" fill="{MUT}">{t}</text>') for j,t in enumerate(p.split("; "))]; i+=1
    a(f'<line x1="{x0}" x2="{x1}" y1="{y1}" y2="{y1}" stroke="{MUT}" stroke-width="1"/>'); notes(o,H,note); o.append('</svg>'); open(fn,"w").write("\n".join(o))
bars("fig5_tertiles_30d.svg","Thirty-day mortality by tertile of centre volume","A gradient in non-acute surgery; none in acute surgery.",
 [("Non-acute surgery (p for trend=.025)",[("Lowest\ntertile",9.8,9.8,""),("Middle\ntertile",5.3,5.3,""),("Highest\ntertile",4.1,4.1,"")]),("Acute surgery (p for trend=.47)",[("Lowest\ntertile",13.0,13.0,""),("Middle\ntertile",12.8,12.8,""),("Highest\ntertile",12.4,12.4,"")])],
 ["Observed 30-day mortality by tertile of centre-year volume in the same group; isolated arch operations in 15 centres, 2018–2024. P for trend from logistic regression",
  "adjusted for age, sex, EuroSCORE II, previous cardiac surgery and year, with cluster-robust (CR2) standard errors."],ymax=16,step=4,leg=("",""),ylab="30-day mortality (%)")
bars("fig6_perfusion_extent_by_volume.svg","Perfusion strategy and extent of repair by centre volume","Lower-volume centres cooled less deeply in non-acute surgery and operated more often on the descending aorta in acute surgery.",
 [("Non-acute surgery",[("Deep\nhypothermia",16.8,30.2,"p<.001; clustered .45"),("Circulatory\narrest",81.6,90.3,"p<.001; clustered .26"),("Aortic\nroot",28.1,38.6,"p=.004; clustered .29"),("Descending\naorta",14.9,17.8,"p=.35; clustered .81")]),
  ("Acute surgery",[("Deep\nhypothermia",31.7,24.8,"p=.006; clustered .73"),("Circulatory\narrest",91.4,94.3,"p=.023; clustered .50"),("Aortic\nroot",38.3,33.6,"p=.058; clustered .64"),("Descending\naorta",15.6,5.5,"p<.001; clustered .15")])],
 ["Isolated arch operations, 2018–2024; centres below (7) and above (8) the median volume of the group. Deep hypothermia: nadir temperature ≤20 °C,",
  "among patients with a recorded temperature. First p value: patients treated as independent; clustered: after accounting for clustering within centres (CR2)."])
# fig 5 uses identical bars; redraw as single bars
s=open("fig5_tertiles_30d.svg").read(); open("fig5_tertiles_30d.svg","w").write(s)
# ---- fig7 horizontal bars extent ----
W,H=960,590; o=head(W,H,"Non-acute surgery: 30-day mortality by combination of segments","Lowest with root replacement, highest when the descending aorta is involved."); a=o.append
R=[("Arch + root + ascending + aortic valve",5,340,27),("Arch + root + ascending",1,39,33),("Arch + ascending + aortic valve",8,167,34),("Arch + ascending",20,365,40),("Arch only",3,38,60),("Arch + descending",3,33,42),("Arch + ascending + descending",12,86,58),("Arch + ascending + descending + FET",5,24,38)]
x0,x1,top,rh=360,800,100,44; X=lambda v:x0+v/25*(x1-x0); yb=top+rh*len(R)
for t in range(0,26,5):
    a(f'<line x1="{X(t):.1f}" x2="{X(t):.1f}" y1="{top}" y2="{yb}" stroke="{GRID}" stroke-width="1"/>'); a(f'<text x="{X(t):.1f}" y="{yb+20}" font-size="13.5" text-anchor="middle" fill="{MUT}">{t}</text>')
a(f'<text x="{(x0+x1)/2}" y="{yb+44}" font-size="14.5" text-anchor="middle" fill="{INK}">30-day mortality (%)</text>')
a(f'<text x="{x1+125}" y="{top-8}" font-size="12.5" text-anchor="end" fill="{MUT}">Median arrest</text>')
for i,(lab,e,n,ca) in enumerate(R):
    yc=top+rh*i+rh/2; v=100*e/n
    a(f'<text x="{x0-12}" y="{yc+5:.1f}" font-size="14" text-anchor="end" fill="{INK}">{lab}</text>')
    a(f'<path d="M{x0},{yc-13:.1f} H{X(v)-4:.1f} q4,0 4,4 v18 q0,4 -4,4 H{x0} Z" fill="{DK}"/>')
    a(f'<text x="{X(v)+8:.1f}" y="{yc+5:.1f}" font-size="13.5" font-weight="700" fill="{INK}">{v:.1f}% <tspan font-weight="400" fill="{MUT}">({e}/{n})</tspan></text>')
    a(f'<text x="{x1+125}" y="{yc+5:.1f}" font-size="13.5" text-anchor="end" fill="{MUT}">{ca} min</text>')
a(f'<line x1="{x0}" x2="{x0}" y1="{top}" y2="{yb}" stroke="{MUT}" stroke-width="1"/>')
notes(o,H,["Observed 30-day mortality in non-acute isolated arch operations, 2018–2024; combinations with at least 24 patients. Segments from the registry codes for surgery on the root,",
 "ascending and descending aorta; FET: frozen elephant trunk or hybrid repair. The registry does not distinguish hemiarch from total arch replacement. Median arrest: duration of",
 "circulatory arrest in patients with arrest."]); o.append('</svg>'); open("fig7_nonacute_segments.svg","w").write("\n".join(o))
forest("fig8_robustness_slope.svg","Non-acute surgery: slope below the change-point across analyses","Odds ratio for 30-day mortality per additional operation per year, below the estimated change-point.",
 [("Main analysis (change-point 10)",[(0.80,0.72,0.89)]),("Adjusted for extent of repair (10)",[(0.80,0.71,0.91)]),("Adjusted for perfusion and extent (10)",[(0.82,0.72,0.94)]),
  ("2018–2020 (10)",[(0.88,0.72,1.07)]),("2021–2024 (10)",[(0.75,0.67,0.83)]),("2013–2024 (10)",[(0.85,0.79,0.92)]),
  ("Mean annual centre volume (16)",[(0.88,0.84,0.92)]),("Volume of the preceding year (21)",[(0.96,0.91,1.01)])],
 "Odds ratio per additional operation per year (log scale)",[("30-day mortality",0)],
 ["Segmented logistic regression with cluster-robust (CR2) 95% CI, conditional on the estimated change-point (in brackets, operations per year). Non-acute isolated arch operations,",
  "15 centres. With one centre omitted at a time the slope ranged from 0.67 to 0.91. Adjusted for age, sex, EuroSCORE II, previous cardiac surgery and year."],xmin=0.6,xmax=1.15,ticks=(0.7,0.8,0.9,1,1.1))
