import csv, docx
from docx.shared import Pt, Cm
from docx.enum.section import WD_ORIENT
from docx.oxml.ns import qn
D="/home/user/test/aortic_arch_analysis/figuren_artikel3/"
doc=docx.Document(); s=doc.sections[0]; s.orientation=WD_ORIENT.LANDSCAPE; s.page_width, s.page_height = s.page_height, s.page_width
for m in ("left_margin","right_margin","top_margin","bottom_margin"): setattr(s,m,Cm(1.5))
st=doc.styles["Normal"]; st.font.name="Calibri"; st.font.size=Pt(9)
def T(title, header, rows, foot):
    doc.add_paragraph().add_run(title).bold=True
    t=doc.add_table(rows=1, cols=len(header)); t.style="Table Grid"
    for i,h in enumerate(header):
        c=t.rows[0].cells[i]; c.text=""; r=c.paragraphs[0].add_run(h); r.bold=True; r.font.size=Pt(8)
    for row in rows:
        cells=t.add_row().cells
        for i,v in enumerate(row):
            txt=str(v); bold=txt.startswith("**"); txt=txt.replace("**","")
            cells[i].text=""; r=cells[i].paragraphs[0].add_run(txt); r.font.size=Pt(8); r.bold=bold
    p=doc.add_paragraph(); r=p.add_run(foot); r.italic=True; r.font.size=Pt(7.5)
    doc.add_page_break()
POP="Non-acute aortic arch surgery, patients with circulatory arrest only (arrest recorded as 'no' with duration >5 min counted as 'yes'), complete case. "
h=doc.add_heading("Paper 3a – Nadir temperature in non-acute aortic arch surgery: all tables",0)
doc.add_paragraph("Netherlands Heart Registration, 15 centres. Main analysis 2018–2024; sensitivity 2013–2024. Aggregated results from myDRE output (status 02-01-2027). "
 "Bold = p < 0.05. OR = odds ratio (95% CI); where no CI is shown, only the point estimate and p were printed in the output. "
 "Adjustment sets: Model 3 = age, sex, EuroSCORE II (logit), redo + random intercept hospital (primary). M4+RI = age, sex, EuroSCORE II, redo + random intercept; "
 "M5 = M4 + hospital fixed effect; '+ duration' = additionally adjusted for arrest duration (per 10 min). Concomitant CABG/valve surgery and procedure type were not used as adjustment factors.")
doc.add_page_break()

# ---------- Table 1 ----------
t1=[("Age, years, median (IQR)","65.0 | 67.0 | 68.0",".055","66.0 (56–73) | 67.0 (59–73) | 68.0 (61–73)","**.028"),
("Female sex, %","39.3 | 41.9 | 50.8","**.038","40.0 | 42.4 | 49.1",".093"),
("EuroSCORE II, %, median","4.7 | 5.3 | 5.1",".307","4.8 | 5.3 | 5.1",".213"),
("eGFR, median","70.5 | 73.2 | 74.7",".106","70.8 | 73.1 | 73.5",".150"),
("BMI, median","26.0 | 26.2 | 26.4",".438","26.3 | 26.2 | 26.2",".897"),
("LVEF, median","55 | 55 | 55",".181","55 | 55 | 55",".454"),
("Previous cardiac surgery (redo), %","22.6 | 23.2 | 15.0",".056","22.1 | 21.7 | 15.2",".085"),
("Urgent, %","18.1 | 20.8 | 23.8",".327","19.4 | 21.5 | 24.1",".411"),
("Endocarditis, %","3.3 | 1.7 | 1.0",".210","2.6 | 2.1 | 0.9",".318"),
("Operation year, median","2021 | 2021 | 2021",".069","2020 | 2019.5 | 2021","**<.001"),
("Concomitant CABG and/or valve, %","13.7 | 16.2 | 18.1",".421","14.7 | 16.2 | 19.2",".365"),
("  CABG, %","10.0 | 13.9 | 15.0",".204","10.9 | 13.8 | 16.5",".150"),
("Aortic valve surgery, %","51.9 | 45.3 | 61.1","**<.001","51.8 | 48.4 | 60.7","**.006"),
("Mitral / tricuspid / pulmonary, %","1.5/0.4/1.9 | 2.3/0.8/0.2 | 3.1/1.0/0","pulm **.023","2.1/0.6/1.5 | 2.4/0.9/0.1 | 2.7/0.9/0","pulm **.024"),
("Root replacement, %","38.1 | 32.3 | 46.6","**.002","37.6 | 32.5 | 46.0","**.001"),
("Ascending aorta, %","90.4 | 94.3 | 96.9","**.013","88.8 | 94.8 | 96.9","**<.001"),
("Descending aorta, %","7.8 | 14.3 | 18.1","**.003","8.2 | 13.8 | 17.9","**.003"),
("Hybrid / FET, %","0.4 | 4.2 | 9.8","**<.001","0.3 | 3.0 | 8.7","**<.001"),
("Other cardiac surgery, %","24.4 | 12.0 | 7.8","**<.001","20.0 | 10.1 | 7.1","**<.001"),
("Nadir temperature, °C, median","18.8 | 23.3 | 26.8","**<.001","18.6 (18.0–19.7) | 23.3 (22.0–24.6) | 26.8 (26.0–27.7)","**<.001"),
("Circulatory arrest duration, min, median (IQR)","36 (19–71) | 37 (25–52) | 29 (20–41)","**<.001","35 (19–66) | 36.5 (24–51) | 30 (20–41)","**<.001"),
("CPB time, min, median","254 | 219 | 214","**<.001","251 (216–300) | 221 (185–274) | 214 (180–252)","**<.001"),
("Cross-clamp time, min, median","150 | 139.5 | 113","**<.001","144 (107–184) | 136 (98–175) | 117 (80–146)","**<.001")]
T("Table 1. Patient and operative characteristics by nadir temperature group",
  ["Characteristic","2018–2024: ≤20 | 20.1–25 | 25.1–30 °C","p","2013–2024: ≤20 | 20.1–25 | 25.1–30 °C","p"], t1,
  POP+"2018–2024: n = 270 | 475 | 193 (938); 2013–2024: n = 340 | 674 | 224 (1238). Patients >30 °C (n = 19–21) not shown. p: Kruskal–Wallis (continuous) or chi-square/Fisher (categorical). IQRs not printed for 2018–2024 except arrest duration.")

# ---------- Table 2 ----------
O=["In-hospital mortality","30-day mortality","Operative mortality","1-year mortality","Renal failure","Stroke (any)","Bleeding/tamponade re-intervention","GI complication","Delirium (from 2022)"]
raw18=["6.3 | 3.4 | 8.3","7.1 | 3.8 | 9.3","7.4 | 3.8 | 9.8","12.4 | 8.6 | 13.5","8.2 | 5.3 | 5.7","6.7 | 9.7 | 10.9","17.8 | 14.0 | 11.9","2.2 | 1.7 | 2.6","25.0 | 9.3 | 9.5"]
a18=[("**0.38 (0.17–0.85) .019","**0.34 .014","0.42 .053","2.19 .078","1.53 .409","**3.13 (1.25–7.81) .015"),
("**0.41 .019","**0.37 .016","**0.45 .046","**2.55 (1.15–5.65) .021","1.87 .202","**3.43 (1.52–7.71) .003"),
("**0.39 (0.18–0.82) .013","**0.35 .012","**0.41 .030","**2.63 (1.18–5.85) .018","1.95 .170","**3.48 (1.53–7.92) .003"),
("0.57 .075","0.53 .061","0.67 .231","1.39 .372","1.13 .777","1.82 .106"),
("0.57 .144","0.51 .104","0.85 .711","0.51 .179","0.40 .077","0.60 .311"),
("1.41 .240","1.59 .173","1.51 .185","1.21 .510","0.67 .285","1.30 .381"),
("0.73 .142","0.65 .090","0.79 .321","0.79 .381","0.63 .187","0.91 .746"),
("0.73 .572","0.87 .826","0.74 .592","1.73 .350","1.65 .537","1.75 .346"),
("**0.18 (0.05–0.59) .005","**0.08 .001","**0.18 .005","1.40 .581","2.70 .237","1.41 .569")]
T("Table 2. Outcomes by nadir temperature group, 2018–2024",
  ["Outcome","Observed % ≤20 | 20.1–25 | 25.1–30","20.1–25 vs ≤20: M4+RI","M5 (hospital fixed)","M4+RI + duration","25.1–30 vs 20.1–25: M4+RI","M5 (hospital fixed)","M4+RI + duration"],
  [[o,raw18[i],*a18[i]] for i,o in enumerate(O)],
  POP+"n = 270 | 475 | 193. OR (95% CI) p. 25.1–30 vs ≤20 °C was not significant in M4+RI or M5 for mortality. Delirium registered from 2022 (n = 202; identical in both periods). Models with duration include only patients with known duration (e.g. operative mortality 904/52).")

raw13=["5.9 | 4.5 | 8.9","6.5 | 4.8 | 9.8","7.1 | 5.1 | 10.3","11.0 | 9.0 | 13.6","7.7 | 4.8 | 5.4","6.8 | 9.6 | 11.0","17.5 | 13.7 | 12.8","2.4 | 2.4 | 3.2","25.0 | 9.3 | 9.5"]
a13=[("**0.44 (0.22–0.89) .022","**0.35 (0.16–0.75) .007","0.53 .108","1.55 .214","1.33 .434","2.02 (0.97–4.21) .060"),
("**0.51 (0.26–0.98) .044","**0.42 .017","0.54 .095","1.75 .094","1.46 .286","**2.24 (1.12–4.48) .023"),
("**0.49 (0.25–0.93) .028","**0.41 (0.20–0.83) .013","0.52 .065","1.64 .132","1.40 .333","**2.06 (1.04–4.08) .039"),
("0.63 .105","0.58 .071","0.75 .355","1.26 .455","1.14 .692","1.55 .168"),
("**0.49 (0.25–0.95) .036","**0.45 .027","0.66 .253","0.96 .927","0.88 .757","1.18 .694"),
("1.37 .255","1.36 .306","1.47 .201","1.02 .938","0.80 .474","1.06 .830"),
("0.70 .098","0.66 .084","0.74 .190","0.87 .599","0.80 .436","1.01 .984"),
("0.98 .955","1.09 .860","1.00 .991","1.42 .453","0.93 .901","1.39 .479"),
("**0.18 (0.05–0.59) .005","**0.08 .001","**0.18 .005","1.40 .581","2.70 .237","1.41 .569")]
T("Supplementary Table S1. Outcomes by nadir temperature group, 2013–2024",
  ["Outcome","Observed % ≤20 | 20.1–25 | 25.1–30","20.1–25 vs ≤20: M4+RI","M5","M4+RI + duration","25.1–30 vs 20.1–25: M4+RI","M5","M4+RI + duration"],
  [[o,raw13[i],*a13[i]] for i,o in enumerate(O)], POP+"n = 340 | 674 | 224. Renal failure 25.1–30 vs ≤20 in M8: 0.32 (0.11–0.94) .038.")

# ---------- Table 3 ----------
t3=[("Operative mortality (956/58)","0.79 (0.48–1.28)",".203 / .129","24.0 (20.0–28.6)","9.3 / 6.7 / 5.2 / 4.7 / 5.0 / 5.6","0.64 (0.36–1.13) .123","1.99 (0.75–5.28) .169"),
("In-hospital mortality (957/50)","0.70 (0.41–1.19)",".098 / .085","24.2 (22.8–28.2)","9.3 / 6.1 / 4.4 / 3.8 / 4.0 / 4.5","0.55 (0.30–1.03) .060","2.23 (0.76–6.53) .144"),
("30-day mortality (956/56)","0.83 (0.51–1.35)",".245 / .129","23.8 (18.0–28.6)","8.8 / 6.4 / 5.1 / 4.7 / 5.0 / 5.7","0.67 (0.38–1.19) .172","1.97 (0.79–4.91) .146"),
("1-year mortality (834/88)","0.79 (0.52–1.20)",".452 / .535","29.0 (boundary)","13.1 / 11.1 / 9.7 / 8.9 / 8.6 / 8.4","0.69 (0.43–1.10) .120","1.56 (0.61–4.02) .352"),
("Major complication (950/148)","0.96 (0.69–1.35)",".928 / .746","29.0 (boundary)","14.6 / 14.9 / 15.1 / 15.0 / 14.5 / 13.9","0.86 (0.60–1.24) .426","1.98 (0.85–4.58) .111"),
("Renal failure (955/58)","0.54 (0.28–1.05)","**.045 / .089","27.8 (boundary)","4.3 / 4.8 / 4.7 / 3.5 / 2.0 / 1.0*","**0.48 (0.24–0.97) .041","1.90 (0.26–13.73) .524"),
("Stroke, any (956/87)","1.16 (0.85–1.59)",".734 / .893","18.0 (boundary)","7.8 / 8.4 / 8.9 / 9.4 / 9.9 / 10.3","0.87 (0.56–1.35) .542","**1.72 (1.05–2.83) .032"),
("Stroke with residual deficit (956/63)","1.33 (0.93–1.90)",".435 / .612","18.0 (boundary)","4.5 / 5.5 / 6.5 / 7.2 / 7.8 / 8.2","0.93 (0.56–1.55) .785","**2.18 (1.22–3.89) .008"),
("Ventilation >24 h (955/115)","1.09 (0.74–1.60); model 1 **1.67 (1.28–2.19)",".337 / .158","23.0","12.1 / 10.1 / 8.9 / 8.8 / 9.8 / 11.3","0.98 (0.65–1.47) .929","**5.04 (1.56–16.26) .007"),
("Bleeding/tamponade (952/138)","**0.73 (0.55–0.98)",".099 / .588","29.0 (boundary)","19.4 / 16.7 / 14.5 / 13.1 / 12.2 / 11.6","**0.59 (0.40–0.87) .008","0.98 (0.66–1.46) .913"),
("GI complication (949/20)","1.25 (0.67–2.32)",".498 / .336","22.8 (18.0–26.6)","2.3 / 1.9 / 1.7* / 1.8 / 2.2 / 2.8*","1.34 (0.63–2.84) .441","1.09 (0.39–3.01) .869")]
T("Table 3. Nadir temperature as a continuous variable (model 3), 2018–2024",
  ["Outcome (n/events)","OR per 5 °C warmer","Spline p overall / non-linear","Lowest-risk temperature, °C (95% interval)","Standardised risk (%) at 18/20/22/24/26/28 °C","Within-hospital OR per 5 °C","Between-hospital OR per 5 °C"], t3,
  POP+"Model 3. Restricted cubic spline, 3 knots (18.0/23.0/27.0 °C); risks for an average hospital; interval of lowest risk from 1000 draws; * outside supported range. Within/between: deviation from own hospital mean and hospital mean in one model.")
t3b=[("Operative mortality (1255/82)","0.79 (0.51–1.22)",".340 / .298","24.8 (18.0–29.0)","8.6 / 6.9 / 5.7 / 5.2 / 5.2 / 5.4","0.68 (0.42–1.10) .118","2.14 (0.78–5.90) .141"),
("In-hospital mortality (1259/71)","0.69 (0.43–1.11)",".104 / .125","24.8 (22.8–28.6)","9.1 / 6.3 / 4.7 / 4.1 / 4.2 / 4.4","**0.58 (0.34–0.98) .044","2.55 (0.85–7.68) .096"),
("30-day mortality (1255/77)","0.86 (0.56–1.33)",".377 / .214","24.0","8.1 / 6.4 / 5.4 / 5.0 / 5.3 / 5.7","0.73 .206","2.19 (0.89–5.38) .087"),
("1-year mortality (1122/115)","0.81 (0.55–1.19)",".554 / .756","29.0 (boundary)","11.4 / 10.3 / 9.3 / 8.7 / 8.3 / 7.9","0.74 .152","1.60 .338"),
("Major complication (1229/194)","1.03 (0.77–1.38)",".974 / .887","21.0 (boundary)","14.6 / 14.5 / 14.5 / 14.7 / 14.9 / 15.2","0.95 .742","1.86 (0.86–4.03) .116"),
("Renal failure (1253/71)","0.75 (0.44–1.27)",".559 / .906","29.0 (boundary)","5.1 / 4.5 / 4.0 / 3.6 / 3.3 / 3.0","0.71 .236","1.25 .794"),
("Stroke, any (1233/112)","1.04 (0.74–1.46)",".975 / .924","18.0 (boundary)","8.4 / 8.7 / 8.9 / 9.0 / 9.0 / 9.1","0.88 .536","**1.84 (1.00–3.38) .050"),
("Stroke with residual deficit (1254/81)","1.23 (0.85–1.77)",".493 / .459","18.0 (boundary)","4.5 / 5.5 / 6.4 / 7.0 / 7.2 / 7.2","0.98 .925","**2.22 (1.28–3.83) .004"),
("Ventilation >24 h (1253/166)","1.04 (0.75–1.45); model 1 **1.62 (1.28–2.06)",".418 / .193","23.2","14.0 / 12.1 / 10.9 / 10.8 / 11.7 / 13.0","0.95 .769","**4.11 (1.52–11.12) .005"),
("Bleeding/tamponade (1115/161)","0.76 (0.57–1.03)",".105 / .258","26.2 (22.8–29.0)","19.9 / 16.5 / 14.1 / 12.9 / 12.7 / 12.7","**0.69 (0.49–0.97) .034","1.04 .889"),
("GI complication (1247/32)","1.21 (0.72–2.02)",".754 / .830","18.0","2.3 / 2.3 / 2.4 / 2.6 / 2.9 / 3.2*","1.26 .469","1.12 .793")]
T("Supplementary Table S2. Nadir temperature as a continuous variable (model 3), 2013–2024",
  ["Outcome (n/events)","OR per 5 °C warmer","Spline p overall / non-linear","Lowest-risk temperature, °C","Standardised risk (%) at 18/20/22/24/26/28 °C","Within-hospital OR per 5 °C","Between-hospital OR per 5 °C"], t3b, POP+"As Table 3.")

# ---------- Table 4 ----------
t4=[("Operative mortality","7.4 vs 5.5","**2.06 (1.02–4.17) .045","1.96 (0.94–4.10) .075","1.79 (0.84–3.81) .133","7.1 vs 6.4","1.86 (0.99–3.48) .053","1.87 .066","1.68 .136"),
("In-hospital mortality","6.3 vs 4.9","**2.14 (1.00–4.58) .050","2.02 .087","1.78 .177","5.9 vs 5.7","**2.03 (1.03–4.01) .042","1.84 .097","1.60 .219"),
("30-day mortality","7.1 vs 5.4","1.98 (0.97–4.01) .059","1.86 .099","1.68 .181","6.5 vs 6.1","1.76 .083","1.75 .106","1.58 .198"),
("1-year mortality","12.4 vs 9.8","1.64 (0.90–2.98) .105","1.58 .149","1.36 .349","11.0 vs 10.0","1.51 .134","1.47 .180","1.26 .445"),
("Major complication","15.2 vs 15.3","1.02 .920","0.98 .946","0.88 .645","14.2 vs 16.0","0.97 .904","0.93 .765","0.83 .441"),
("Renal failure","8.2 vs 5.2","1.88 (0.88–4.02) .105","1.46 .353","1.23 .630","7.7 vs 4.8","**2.12 (1.09–4.12) .027","1.77 .107","1.56 .226"),
("Stroke, any","6.7 vs 10.0","0.67 .158","0.68 .225","0.65 .187","6.8 vs 9.9","0.73 .243","0.75 .325","0.68 .193"),
("Stroke with residual deficit","4.5 vs 7.4","0.61 .136","0.66 .282","0.61 .208","4.2 vs 7.3","0.62 .149","0.62 .173","0.55 .093"),
("Ventilation >24 h","7.1 vs 13.7","1.27 .461","1.15 .672","1.13 .731","8.0 vs 15.1","1.25 .412","1.15 .608","1.07 .825"),
("Bleeding/tamponade","17.8 vs 13.3","1.44 (0.97–2.12) .069","1.44 .090","1.34 .174","17.5 vs 13.4","1.47 .070","1.46 .083","1.36 .167"),
("GI complication","2.2 vs 1.9","1.22 .691","1.23 .681","1.39 .523","2.4 vs 2.5","0.96 .925","0.94 .888","1.11 .811")]
T("Table 4. Deep (≤20 °C) vs moderate (20.1–28 °C) hypothermia",
  ["Outcome","2018–24 observed % deep vs moderate","Model 3","Model 3A (duration known)","Model 3B (+ duration)","2013–24 observed %","Model 3","Model 3A","Model 3B"], t4,
  POP+"Mild (>28 °C, n 28–33) vs moderate: not significant (except GI in 2018–24 model 3B: 5.12 (1.04–25.18) .045). Subgroups (operative mortality): isolated arch deep vs moderate **2.91 (1.33–6.36) .008** (2018–24) and **2.60 (1.28–5.30) .008** (2013–24); with concomitant CABG/valve 0.46 and 0.52 (n.s.); p interaction .155 and .049.")

# ---------- Table 5 ----------
t5=[("Operative mortality","1.09 (0.98–1.21) .096","**1.11 (1.01–1.21) .023",".944 / .552",".885 / .932"),
("In-hospital mortality","**1.14 (1.02–1.27) .018¹","**1.16 (1.05–1.28) .002¹",".912 / .453",".821 / .751"),
("30-day mortality","1.10 (0.99–1.22) .070¹","**1.11 (1.01–1.22) .032¹",".860 / .410",".975 / .655"),
("1-year mortality","**1.15 (1.06–1.25) <.001¹","**1.16 (1.07–1.25) <.001¹",".407 / .137",".647 / .352"),
("Major complication","**1.09 (1.02–1.17) .015","**1.11 (1.04–1.18) .002",".130 / .471","**.043 / .387"),
("Renal failure","**1.14 (1.03–1.26) .012","**1.14 (1.04–1.24) .006",".161 / .307","**.025 / .632"),
("Stroke, any","1.06 .219","**1.09 (1.01–1.18) .026",".351 / .852",".248 / .803"),
("Stroke with residual deficit","1.09 .096","**1.12 (1.03–1.23) .012",".663 / .806",".581 / .898"),
("Ventilation >24 h","**1.23 (1.12–1.34) <.001","**1.19 (1.11–1.28) <.001",".297 / .167",".298 / .166"),
("Bleeding/tamponade","**1.12 (1.05–1.20) <.001","**1.10 (1.03–1.17) .005",".842 / .675",".648 / .374"),
("GI complication","1.03 .687","1.00 .986",".213 / .088",".222 / .079")]
T("Table 5. Duration of circulatory arrest: OR per 10 min longer, and duration × temperature interaction",
  ["Outcome","OR per 10 min, 2018–2024","OR per 10 min, 2013–2024","Interaction p 2018–24: spline / linear temperature","Interaction p 2013–24: spline / linear"], t5,
  POP+"OR per 10 min: model 3 + nadir temperature (primary analysis, section 5); ¹ from the duration analysis (model 3 + temperature, patients with known duration). "
  "Interaction: likelihood-ratio test, main effects vs duration (per 10 min) × temperature (spline, 2 df, or linear, 1 df), adjusted for age, sex, EuroSCORE II, random intercept hospital; same patients. "
  "Hospital fixed effect and the subset of hospitals with ≥10 patients in ≥2 temperature categories gave similar results (subset spline: major complication .009/.009, renal failure .030/.006; linear all >.2). Exploratory, post hoc.")

# ---------- S3 models ----------
rows=list(csv.DictReader(open(D+"forest_modellen_operatieve_sterfte.csv")))
ML=["M1","M2","M3","M4","M4+RI","M5","M6","M7","M8"]; lab={"M1":"M1 unadjusted","M2":"M2 EuroSCORE II","M3":"M3 + age, sex","M4":"M4 + redo","M4+RI":"M4 + random intercept","M5":"M5 M4 + hospital fixed","M6":"M6 M3 + hospital fixed","M7":"M7 M3 + year","M8":"M8 M7 + hospital fixed"}
def cell(p,d,c,m):
    r=[x for x in rows if x["periode"]==p and x["duur"]==d and x["contrast"]==c and x["model"]==m][0]
    ci=f" ({float(r['lo_exact']):.2f}–{float(r['hi_exact']):.2f})" if r["lo_exact"] else ""
    pn=float(r["p_num"]); s=f"{float(r['or']):.2f}{ci} {r['p_tekst']}"; return ("**"+s) if pn<.05 else s
S3=[[lab[m]]+[cell(p,d,c,m) for p in ("2018-2024","2013-2024") for c in ("20-25 vs <=20","25-30 vs 20-25") for d in ("zonder duur","+ duur")] for m in ML]
T("Supplementary Table S3. Operative mortality by temperature group in all adjustment models",
  ["Model","2018–24 20.1–25 vs ≤20","+ duration","2018–24 25.1–30 vs 20.1–25","+ duration","2013–24 20.1–25 vs ≤20","+ duration","2013–24 25.1–30 vs 20.1–25","+ duration"], S3,
  POP+"OR (95% CI where printed) p. 25.1–30 vs ≤20 °C: not significant in all models without duration.")

# ---------- S4 per degree ----------
pg=[r for r in csv.DictReader(open(D+"per_graad_met_stilstand_aggregaat.csv")) if r["uitkomst"]=="Operatieve sterfte"]
bands=[r["band"] for r in pg if r["periode"]=="2018-2024"]
def pc(p,b):
    r=[x for x in pg if x["periode"]==p and x["band"]==b][0]; e,n=int(r["events"]),int(r["n"]); return f"{e}/{n} ({100*e/n:.1f})", r["duur_mediaan"], r["es2_mediaan"]
S4=[]
for b in bands:
    a=pc("2018-2024",b); c=pc("2013-2024",b); S4.append([b.replace("<=","≤"),*a,*c])
T("Supplementary Table S4. Operative mortality per 1 °C band of nadir temperature (observed)",
  ["Nadir band, °C","2018–24 deaths/n (%)","median arrest, min","median EuroSCORE II","2013–24 deaths/n (%)","median arrest, min","median EuroSCORE II"], S4, POP+"Unadjusted.")

# ---------- S5 determinants ----------
S5=[("Age (per 10 y)","+0.07 (−0.08 to 0.22) .376","−0.00 (−0.18 to 0.18) 1.000","0.91 / 1.08","0.95 / 0.99"),
("Female","+0.03 (−0.28 to 0.34) .851","+0.01 (−0.34 to 0.37) .938","0.98 / 1.19","1.07 / 1.31"),
("EuroSCORE II (per doubling)","−0.16 (−0.37 to 0.04) .118","−0.19 (−0.44 to 0.05) .120","1.13 / 0.91","1.03 / 0.88"),
("Redo","−0.24 (−0.73 to 0.26) .350","−0.11 (−0.67 to 0.46) .708","1.17 / 0.90","1.28 / 0.95"),
("Urgent","−0.03 (−0.42 to 0.35) .864","+0.22 (−0.23 to 0.68) .332","1.15 / 1.40","1.01 / **1.97 (1.11–3.48) .020"),
("Concomitant CABG/valve","+0.28 (−0.13 to 0.68) .178","+0.14 (−0.34 to 0.61) .570","0.74 / 1.37","0.71 / 1.07"),
("Root","+0.10 (−0.22 to 0.42) .544","+0.05 (−0.32 to 0.43) .780","1.17 / 1.21","1.16 / 1.15"),
("Descending aorta","**−0.94 (−1.46 to −0.41) <.001","**−1.25 (−1.88 to −0.62) <.001","**2.17 (1.20–3.92) .010 / 0.59","**2.29 (1.17–4.50) .016 / 0.46"),
("Hybrid / FET","**+1.58 (0.67 to 2.49) <.001","**+1.59 (0.61 to 2.57) .001","0.16 / 1.50","0.19 / 1.40"),
("Other cardiac surgery","−0.01 (−0.47 to 0.46) .976","+0.14 (−0.37 to 0.65) .597","0.84 / 0.67","0.67 / 0.68"),
("Endocarditis","+0.14 (−0.93 to 1.21) .801","−0.53 (−1.78 to 0.72) .406","0.76 / 0.69","2.33 / 0.77"),
("Operation year (per year)","**+0.08 (0.02 to 0.13) .006","**+0.11 (0.02 to 0.20) .016","1.03 / **1.25 (1.16–1.35) <.001","**0.90 (0.81–0.99) .037 / 1.11")]
T("Supplementary Table S5. Determinants of nadir temperature",
  ["Characteristic","Difference in nadir, °C, 2013–24","Difference in nadir, °C, 2018–24","OR nadir ≤20 / >25 °C, 2013–24","OR nadir ≤20 / >25 °C, 2018–24"], S5,
  POP+"Linear and logistic multilevel models with all characteristics simultaneously + random intercept hospital (n 1242 and 955). Hospital ICC 0.30–0.31 (2013–24) and 0.34–0.37 (2018–24); hospital means 19.7–26.8 °C; R² characteristics only 0.06–0.07, with hospital 0.44–0.46.")

# ---------- S6 within hospital ----------
S6=[("Operative mortality","0.64 (0.36–1.13) .123","0.79 (0.48–1.28) .332; LR .304","0.68 (0.42–1.10) .118","0.79 (0.51–1.22) .286; LR .749"),
("In-hospital mortality","0.55 (0.30–1.03) .060 (spline **.039)","0.70 (0.41–1.19) .185; LR .094","**0.58 (0.34–0.98) .044","0.69 (0.43–1.11) .129; LR .376"),
("30-day mortality","0.67 (0.38–1.19) .172","0.83 (0.51–1.35) .456; LR .342","0.73 (0.45–1.19) .206","0.86 (0.56–1.33) .502; LR .760"),
("1-year mortality","0.69 (0.43–1.11) .130","0.79 (0.52–1.20) .265; LR .736","0.74 (0.49–1.13) .163","0.81 (0.55–1.19) .291; LR .653"),
("Renal failure","**0.48 (0.24–0.97) .041","0.54 (0.28–1.05) .070; LR .791","0.71 (0.41–1.25) .236","0.75 (0.44–1.27) .286; LR .242")]
T("Supplementary Table S6. Association of nadir temperature with outcome within hospitals",
  ["Outcome","2018–24 within-hospital OR per 5 °C warmer than own mean","2018–24 random slope: pooled OR per 5 °C; LR p slope variation","2013–24 within-hospital","2013–24 random slope"], S6,
  POP+"Within-hospital: deviation from own hospital mean, adjusted for hospital mean, age, sex, EuroSCORE II, redo + random intercept. Random slope: (1 + temperature | hospital). Observed operative mortality (all hospitals) ≤20 / 20.1–25 / 25.1–30 °C: 7.4 / 3.8 / 9.8% (2018–24) and 7.1 / 5.1 / 10.3% (2013–24).")

# ---------- S7 absolute risk ----------
rr=list(csv.DictReader(open(D+"risico_per_duur.csv")))
def rk(p,u,d):
    x=[r for r in rr if r["periode"]==p and r["uitkomst"]==u and int(r["duur"])==d]
    return f"{float(x[0]['risico']):.1f} ({float(x[0]['lo']):.1f}–{float(x[0]['hi']):.1f})" if x else "–"
UU=["Operative mortality|Operatieve sterfte","In-hospital mortality|Ziekenhuissterfte","1-year mortality|Eenjaarssterfte","Major complication|Major complicatie","Renal failure|Nierfalen","Stroke, any|Beroerte (elk)","Ventilation >24 h|Beademing >24 uur","Bleeding/tamponade|Bloeding/tamponade"]
S7=[]
for p in ("2018-2024","2013-2024"):
    for u in UU:
        en,nl=u.split("|"); pv=[r for r in rr if r["periode"]==p and r["uitkomst"]==nl][0]
        S7.append([p if u==UU[0] else "",en,*[rk(p,nl,d) for d in (15,30,45,60,75,90)],f"{pv['p_verband']} / {pv['p_nietlin']}"])
T("Supplementary Table S7. Standardised absolute risk (%) by duration of circulatory arrest",
  ["Period","Outcome","15 min","30 min","45 min","60 min","75 min","90 min","p overall / non-linear"], S7,
  POP+"Duration (spline, 3 knots) + temperature (spline) + age, sex, EuroSCORE II + random intercept hospital; average hospital; 95% band from 1000 draws; '–' = not supported (<20 patients or <3 events/non-events within ±5 min) or outside 5th–95th percentile.")

# ---------- S8 duration x temperature ----------
mc=list(csv.DictReader(open(D+"model_C_duur_x_temp.csv")))
NMC=["Operatieve sterfte|Operative mortality","Ziekenhuissterfte|In-hospital mortality","Eenjaarssterfte|1-year mortality","Major complicatie|Major complication","Nierfalen|Renal failure","Beroerte (elk)|Stroke, any","Beademing >24 uur|Ventilation >24 h","Bloeding/tamponade|Bleeding/tamponade"]
S8=[]
for p in ("2018-2024","2013-2024"):
    for u in NMC:
        nl,en=u.split("|"); x=[r for r in mc if r["periode"]==p and r["uitkomst"]==nl]
        S8.append([p if u==NMC[0] else "",en,*[f"{float(r['or']):.2f} ({float(r['lo']):.2f}–{float(r['hi']):.2f})" for r in x],f"{x[0]['p_int_RI']} / {x[0]['p_int_FE']} / {x[0]['p_int_subset']}"])
T("Supplementary Table S8. OR per 10 min longer circulatory arrest at different nadir temperatures",
  ["Period","Outcome","18 °C","20 °C","22 °C","24 °C","26 °C","28 °C","Interaction p: RI / hospital fixed / subset"], S8,
  POP+"Duration (linear) × temperature (spline) + age, sex, EuroSCORE II; random intercept hospital (RI). Subset = hospitals with ≥10 patients in ≥2 of ≤20/20.1–25/>25 °C (8 hospitals 2018–24, 10 hospitals 2013–24). With linear temperature no interaction was significant for these outcomes (Table 5). Exploratory.")

# ---------- S9 arrest vs no arrest ----------
S9=[("Operative mortality","6.1 vs 7.3 (2018–24); 6.5 vs 6.8 (2013–24)","n.s. in all models; M5 1.29 (0.60–2.77) .518 (2013–24)"),
("Stroke, any","9.1 vs 4.2 (2018–24); 9.1 vs 4.7 (2013–24)","M5/M6/M8 **≈3.1–3.2 .04 (2018–24); **≈2.65 .03 (2013–24)"),
("Renal failure","6.1 vs 2.1 (2018–24); 5.7 vs 3.0 (2013–24)","M6 **4.70 .049, M5 .055 (2018–24); M5 2.12 .179 (2013–24)"),
("No arrest and nadir >30 °C vs all others: operative mortality","8.5 vs 6.1 (2018–24); 6.9 vs 6.5 (2013–24)","M4 1.72 (0.59–5.06) .323 / 1.28 (0.44–3.71) .647; M5 1.09 / 0.87"),
("No arrest and nadir >30 °C: stroke","4.3 vs 8.8; 3.5 vs 8.9","M5 0.29 .106 / 0.26 (0.06–1.13) .072")]
T("Supplementary Table S9. Patients with vs without circulatory arrest",
  ["Outcome","Observed %, with vs without arrest","Adjusted OR (with vs without arrest)"], S9,
  "Non-acute, with and without circulatory arrest: 2018–24 957 vs 97; 2013–24 1259 vs 134. Patients without arrest underwent different procedures (descending 25–30 vs 13%, ascending 70–76 vs 93%, shorter CPB) and were not considered a valid comparison group.")

# ---------- S10 replications ----------
S10=[("Study 1 (STS hemiarch; spline 4 knots)","Operative mortality","**p .015, nl .008; lowest 21.2 °C; 22 °C 0.51 (0.29–0.90)","p .089, nl .066; lowest 21.4 °C"),
("","Hemiarch composite (death, stroke, renal failure, GI)","p .523","p .679"),
("","STS-like major morbidity","p .104; 18 °C **1.73 (1.10–2.72)","p .069; 18 °C **1.74 (1.15–2.62)"),
("","Duration × temperature interaction (GEE)","none (p .55–.94)","none (p .72–.97)"),
("Study 2 (multicentre total arch)","In-hospital mortality","**p .012, nl .010; lowest 21.4 °C","**p .045, nl .054; lowest 21.6 °C"),
("","Stroke / total-arch composite","p .816 / .290","p .995 / .245; 18 °C **1.67"),
("Study 3 (4 groups ≤20/20.1–24/24.1–28/>28 °C)","Operative mortality, observed %","7.4 / 3.3 / 7.8 / 5.4 (p .054)","7.1 / 5.2 / 7.7 / 5.0 (p .501)"),
("","Adjusted: >20 vs ≤20 °C","**0.48 (0.24–0.96) .039","**0.53 (0.28–0.99) .046"),
("","Adjusted: 20.1–24 / 24.1–28 / >28 vs ≤20","**0.34 (0.15–0.79) .012 / 0.79 .551 / 0.42 .292; trend .363","0.53 .062 / 0.56 .124 / 0.33 .176; trend .100"),
("","Ventilation >24 h, observed %","7.1 / 9.1 / **18.4 / 18.9 (p <.001)","8.0 / 11.1 / **19.4 / 17.5 (p <.001)"),
("","Delirium, observed %","25.0 / 11.4 / **5.3 / 16.7 (p .016)","same (p .012)"),
("","Long-term survival, Cox vs ≤20 °C","**0.61 (0.38–0.96) .034 / 0.69 .208 / **0.31 (0.10–0.94) .038","0.73 .114 / 0.63 .051 / 0.43 .088"),
("Study 4 (hemiarch, ≤20 vs >20 °C)","30-day / 1-year mortality, %","7.1 vs 5.4 (.401) / 12.4 vs 9.8 (.325)","6.5 vs 6.0 (.853) / 11.0 vs 10.0 (.704)"),
("","Length of stay, linear regression (+ hospital fixed)","**−0.29 days per °C .049","**−0.37 days per °C .010")]
T("Supplementary Table S10. Replication of published analysis methods in the NHR data",
  ["Study / method","Outcome","2018–2024","2013–2024"], S10,
  POP+"All models adjusted for age, sex, EuroSCORE II, redo + random intercept hospital (Study 1 additionally GEE with cluster-robust SE per hospital; with 15 clusters GEE standard errors are underestimated). Only the analysis methods were replicated, not the original adjustment sets.")
doc.save("/home/user/test/aortic_arch_analysis/figuren_artikel3/Artikel3a_tabellen_20270102.docx"); print("ok")
