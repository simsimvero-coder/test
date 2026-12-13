import re
TABLES=[]
def add(t,h,r,f): TABLES.append((t,h,r,f))
def P(x):
    x=str(x)
    if x.startswith("<") or x in("","–"): return x
    v=float(x)
    return (".%03d"%round(v*1000)) if v<.0995 else (".%02d"%int(v*100+0.5+1e-9))
def C(s): return s.replace("-","–")
ADJ="adjusted for age, sex, previous cardiac surgery, logit-transformed EuroSCORE II and calendar year, with bias-reduced cluster-robust (CR2) variance estimation by centre and Satterthwaite degrees of freedom"
ABB="CI, confidence interval; EuroSCORE, European System for Cardiac Operative Risk Evaluation; FTR, failure to rescue; OR, odds ratio."
# ---------------- Table 1
t1=[("Patient characteristics",),
("Age, years","67 [58–73]","64 [56–72]",0,"<.001"),("Female sex","541 (45.9)","725 (39.2)",0,"<.001"),
("EuroSCORE II, %","5.0 [3.1–8.5]","9.9 [5.7–19.1]",144,"<.001"),("eGFR, mL/min/1.73 m²","72.4 [61.8–85.9]","66.0 [53.6–80.8]",65,"<.001"),
("Previous cardiac surgery","265 (22.5)","89 (4.8)",1,"<.001"),
("Urgency","","",1,"<.001"),("  Elective","947 (80.4)","40 (2.2)","",""),("  Urgent","231 (19.6)","104 (5.6)","",""),("  Emergency","0 (0.0)","1480 (80.1)","",""),("  Salvage","0 (0.0)","223 (12.1)","",""),
("Aortic pathology","","",5,"<.001"),("  Aneurysm","1012 (86.1)","54 (2.9)","",""),("  Acute aortic dissection","0 (0.0)","1713 (92.8)","",""),("  Other","164 (13.9)","78 (4.2)","",""),
("Procedural characteristics",),
("Ascending aorta involved","1089 (92.5)","1806 (97.8)",3,"<.001"),("Aortic root involved","431 (36.6)","647 (35.0)",3,"0.401"),
("Descending aorta involved","203 (17.2)","158 (8.6)",2,"<.001"),("FET or hybrid repair","51 (4.3)","71 (3.8)",2,"0.568"),("Aortic valve surgery","564 (47.9)","648 (35.1)",0,"<.001"),
("Perfusion management",),
("Nadir temperature, °C","23.3 [20.0–25.4]","23.2 [20.0–25.0]",697,"0.152"),("Deep hypothermia (≤20 °C)","247 (27.1)","388 (27.4)",697,"0.912"),
("Circulatory arrest","1043 (88.6)","1726 (93.4)",2,"<.001"),("Circulatory arrest time, min^a^","36 [23–55]","46 [34–63]",498,"<.001"),
("CPB time, min","224 [185–272]","249 [202–307]",412,"<.001"),("AoX time, min","129 [94–164]","136 [105–180]",259,"<.001"),
("Outcomes",),
("30-day mortality","60 (5.1)","235 (12.8)",18,"<.001"),("In-hospital mortality","57 (4.8)","238 (12.9)",0,"<.001"),("One-year mortality^b^","101 (10.0)","254 (16.7)",487,"<.001"),
("Stroke with residual deficit","59 (5.0)","165 (9.0)",14,"<.001"),("Any stroke","81 (6.9)","212 (11.5)",14,"<.001"),("Renal failure","57 (4.8)","227 (12.4)",24,"<.001"),
("Gastrointestinal complication","23 (2.0)","59 (3.2)",39,"0.047"),("At least one of these three complications","147 (12.5)","420 (23.2)",41,"<.001"),
("Mechanical ventilation >24 h","124 (10.6)","413 (22.5)",18,"<.001"),("Length of stay, days","9 [6–14]","12 [8–18]",38,"<.001")]
add("<b>Table 1.</b> Patient, procedural and outcome characteristics of patients undergoing open aortic arch surgery, by non-acute and acute presentation, 2018–2024",
["Characteristic","Non-acute (n = 1178)","Acute (n = 1848)","Missing, n","p"],
[r[0] if len(r)==1 else [r[0],r[1],r[2],str(r[3]),P(r[4])] for r in t1],
"Values are n (%) or median [interquartile range]; percentages are calculated among patients with available data. p values were derived from the Wilcoxon rank-sum test for continuous variables and the chi-square test for categorical variables. ^a^Among patients with circulatory arrest; the number missing includes patients without circulatory arrest. ^b^Operations performed up to 2023; the number missing includes operations in 2024. AoX, aortic cross-clamp; CPB, cardiopulmonary bypass; eGFR, estimated glomerular filtration rate; EuroSCORE, European System for Cardiac Operative Risk Evaluation; FET, frozen elephant trunk.")
# ---------------- Table 2 linear
lin=[("Mortality",),
("  30-day","58/1156","0.93 (0.58-1.50)","0.703","216/1708","0.92 (0.76-1.10)","0.268"),
("  In-hospital","54/1158","0.89 (0.49-1.62)","0.610","218/1724","0.90 (0.74-1.10)","0.222"),
("  One-year","96/995","1.05 (0.73-1.51)","0.739","233/1418","0.86 (0.71-1.04)","0.090"),
("Mortality after a selected end-organ complication",),
("  30-day (failure to rescue)","28/143","1.13 (0.63-2.02)","0.565","87/388","0.75 (0.52-1.07)","0.088"),
("  In-hospital","26/143","1.04 (0.49-2.25)","0.873","91/392","0.70 (0.46-1.06)","0.079"),
("  One-year","35/126","1.16 (0.73-1.83)","0.397","98/323","0.66 (0.39-1.14)","0.105")]
add("<b>Table 2.</b> Association between annual institutional volume and outcomes after non-acute and acute open aortic arch surgery (linear models)",
["Outcome","Non-acute, events/n","Non-acute, OR per 10 operations (95% CI)","p","Acute, events/n","Acute, OR per 10 operations (95% CI)","p"],
[r[0] if len(r)==1 else [r[0],r[1],C(r[2]),P(r[3]),r[4],C(r[5]),P(r[6])] for r in lin],
"Odds ratios per 10 additional arch operations per year in the same group at the centre, from logistic regression "+ADJ+"; models of mortality after a complication were additionally adjusted for the number of these complications. Failure to rescue (FTR) is 30-day mortality among patients with at least one selected end-organ complication (stroke, renal failure or gastrointestinal complication); in-hospital and one-year mortality after such a complication are shown in addition. n is the number of patients with complete covariate data and known outcome. "+ABB)
add("<b>Table 3.</b> Association between annual institutional volume and mortality after non-acute and acute open aortic arch surgery (segmented models)",
["Outcome","Change-point, operations per year (95% CI)","Patients (deaths) below change-point","OR per additional operation below (95% CI)","p","Centre-bootstrap 95% CI for OR below^b^","OR per additional operation above (95% CI)","p","Centre-bootstrap 95% CI for OR above^b^","p bootstrap^a^","p Davies"],[
"Non-acute",
["  30-day mortality","10 (6–23)","242 (20)","0.80 (0.72–0.89)","<.001","0.44–0.96","1.02 (0.98–1.06)",".22","0.94–1.13",".026",".008"],
["  In-hospital mortality","12 (6–26)","312 (23)","0.83 (0.78–0.89)","<.001","0.50–0.93","1.03 (0.98–1.08)",".21","0.97–1.46",".026",".003"],
["  One-year mortality","10 (6–40)","202 (26)","0.92 (0.79–1.07)",".23","0.76–1.55","1.01 (0.97–1.06)",".42","0.72–1.21",".57",".48"],
"Acute",
["  30-day mortality","11 (9–37)","144 (18)","1.12 (0.90–1.39)",".24","0.96–2.16","0.99 (0.97–1.00)",".089","0.80–1.08",".47",".13"],
["  In-hospital mortality","11 (9–40)","154 (22)","1.07 (0.92–1.26)",".30","0.95–1.44","0.99 (0.97–1.01)",".13","0.84–1.29",".75",".42"],
["  One-year mortality","28 (8–31)","1045 (179)","0.99 (0.95–1.04)",".73","0.93–1.30","0.96 (0.83–1.12)",".41","0.84–1.02",".82",".81"]],
"Segmented logistic regression "+ADJ+". The change-point was estimated by profile likelihood, with its confidence interval from bootstrap resampling of centres; the p values of the slopes are conditional on the estimated change-point. ^a^Parametric bootstrap test of the segmented against the linear model, under a model with a random intercept for centre; this is the formal test for the presence of a change-point. ^b^Percentile interval from 500 bootstrap samples of centres, with the change-point estimated again in each sample. In acute surgery no change-point was supported and the estimates are shown for completeness. "+ABB)
# ---------------- Table 4 fixed limits
fx=[("<5","9/78 (11.5)","49/1078 (4.5)","2.75 (1.49-5.07)","0.006","9/78 (11.5)","45/1080 (4.2)","2.90 (1.58-5.31)","0.005"),
("<8","14/153 (9.2)","44/1003 (4.4)","2.20 (1.22-3.98)","0.014","14/153 (9.2)","40/1005 (4.0)","2.39 (1.35-4.24)","0.007"),
("<10","20/242 (8.3)","38/914 (4.2)","2.04 (1.00-4.19)","0.051","21/242 (8.7)","33/916 (3.6)","2.49 (1.15-5.38)","0.024"),
("<12","22/312 (7.1)","36/844 (4.3)","1.70 (0.87-3.33)","0.113","23/312 (7.4)","31/846 (3.7)","2.07 (1.01-4.25)","0.048"),
("<15","29/479 (6.1)","29/677 (4.3)","1.46 (0.68-3.17)","0.295","28/479 (5.8)","26/679 (3.8)","1.53 (0.64-3.65)","0.298"),
("<20","35/695 (5.0)","23/461 (5.0)","1.04 (0.53-2.04)","0.881","35/696 (5.0)","19/462 (4.1)","1.24 (0.53-2.91)","0.550")]
add("<b>Table 4.</b> Early mortality after non-acute open aortic arch surgery below versus at or above fixed limits of annual institutional volume",
["Volume limit, operations per year","30-day mortality below limit, n/N (%)","30-day mortality at or above limit, n/N (%)","Adjusted OR (95% CI)","p","In-hospital mortality below limit, n/N (%)","In-hospital mortality at or above limit, n/N (%)","Adjusted OR (95% CI)","p"],
[[r[0],r[1],r[2],C(r[3]),P(r[4]),r[5],r[6],C(r[7]),P(r[8])] for r in fx],
"Institutional volume is the number of non-acute arch operations at the centre in the calendar year of the index operation. Odds ratios compare centre-years below the limit with centre-years at or above it, from logistic regression "+ADJ+". CI, confidence interval; EuroSCORE, European System for Cardiac Operative Risk Evaluation; OR, odds ratio.")
add("<b>Table 5.</b> Institutional volume and long-term survival after non-acute and acute open aortic arch surgery",
["Analysis","Patients (deaths)","HR per 10 operations (95% CI)^a^","p","95% CI, centre bootstrap","Shared frailty, HR (95% CI)","p"],[
"Non-acute (median follow-up 3.5 years)",
["  From the operation","1158 (184)","1.01 (0.87–1.16)",".94","0.53–1.14","0.91 (0.78–1.08)",".28"],
["  From day 30, among patients alive at day 30","1098 (126)","1.04 (0.90–1.22)",".55","0.74–1.23","0.92 (0.77–1.11)",".41"],
"Acute (median follow-up 3.1 years)",
["  From the operation","1712 (338)","0.86 (0.78–0.94)",".003","0.71–0.97","0.84 (0.73–0.97)",".016"],
["  From day 30, among patients alive at day 30","1492 (122)","0.73 (0.61–0.87)",".002","0.54–0.86","0.73 (0.59–0.90)",".004"]],
"Cox regression adjusted for age, sex, previous cardiac surgery, logit-transformed EuroSCORE II and calendar year. Volume is the number of operations in the same group at the centre in the calendar year of the index operation. ^a^Cluster-robust standard errors by centre, with a t distribution with 14 degrees of freedom (number of centres minus one). Median follow-up by the reverse Kaplan–Meier method. Schoenfeld residual tests did not reject the proportional-hazards assumption for volume (p=.13 to .98); the global test was rejected in the acute model from the operation (p<.001) and not in the other models (p=.074 to .15). CI, confidence interval; HR, hazard ratio.")
# ---------------- S1 volume groups
add("<b>Supplementary Table S1.</b> Observed early mortality by annual institutional volume after non-acute and acute open aortic arch surgery",
["Operations per year","Centre-years, n","30-day mortality, n/N (%)","95% CI","In-hospital mortality, n/N (%)","95% CI"],[
"Non-acute",
["  0–4","29","9/78 (11.5)","6.2–20.5","9/78 (11.5)","6.2–20.5"],["  5–7","13","5/75 (6.7)","2.9–14.7","5/75 (6.7)","2.9–14.7"],["  8–9","11","6/89 (6.7)","3.1–13.9","7/89 (7.9)","3.9–15.4"],
["  10–14","20","9/237 (3.8)","2.0–7.1","7/237 (3.0)","1.4–6.0"],["  15–19","13","6/216 (2.8)","1.3–5.9","7/217 (3.2)","1.6–6.5"],["  ≥20","17","23/461 (5.0)","3.3–7.4","19/462 (4.1)","2.6–6.3"],
"Acute",
["  0–4","3","0/10 (0.0)","0.0–27.8","0/10 (0.0)","0.0–27.8"],["  5–7","7","5/43 (11.6)","5.1–24.5","6/43 (14.0)","6.6–27.3"],["  8–9","9","9/71 (12.7)","6.8–22.4","8/71 (11.3)","5.8–20.7"],
["  10–14","26","48/321 (15.0)","11.5–19.3","51/332 (15.4)","11.9–19.6"],["  15–19","18","32/293 (10.9)","7.8–15.0","33/295 (11.2)","8.1–15.3"],["  ≥20","40","122/970 (12.6)","10.6–14.8","120/973 (12.3)","10.4–14.5"]],
"Crude percentages among patients with complete covariate data and known outcome, by the number of operations in the same group at the centre in the calendar year of the index operation. The number of centre-years refers to 30-day mortality. Confidence intervals are Wilson intervals. CI, confidence interval.")
# ---------------- S2 median split
g=[("Non-acute (median 9.7 operations per year; 7 centres below, 8 at or above)",),
("  30-day mortality","21/220 (9.5)","37/936 (4.0)","0.38 (0.19-0.80)","0.015"),("  In-hospital mortality","22/220 (10.0)","32/938 (3.4)","0.32 (0.15-0.68)","0.007"),
("  One-year mortality","29/188 (15.4)","67/807 (8.3)","0.50 (0.20-1.23)","0.114"),("  After complication, 30-day (FTR)","10/45 (22.2)","18/98 (18.4)","0.79 (0.23-2.66)","0.650"),
("  After complication, in-hospital","10/45 (22.2)","16/98 (16.3)","0.66 (0.18-2.41)","0.462"),("  After complication, one-year","12/41 (29.3)","23/85 (27.1)","0.90 (0.32-2.55)","0.813"),
("  At least one selected end-organ complication","45/220 (20.5)","98/932 (10.5)","0.48 (0.18-1.27)","0.121"),
("Acute (median 15.0 operations per year; 7 centres below, 8 at or above)",),
("  30-day mortality","80/529 (15.1)","136/1179 (11.5)","0.71 (0.45-1.11)","0.117"),("  In-hospital mortality","88/540 (16.3)","130/1184 (11.0)","0.61 (0.40-0.91)","0.020"),
("  One-year mortality","85/430 (19.8)","148/988 (15.0)","0.69 (0.45-1.06)","0.081"),("  After complication, 30-day (FTR)","38/126 (30.2)","49/262 (18.7)","0.51 (0.31-0.85)","0.014"),
("  After complication, in-hospital","46/129 (35.7)","45/263 (17.1)","0.34 (0.19-0.62)","0.002"),("  After complication, one-year","42/106 (39.6)","56/217 (25.8)","0.50 (0.26-0.95)","0.037"),
("  At least one selected end-organ complication","129/539 (23.9)","263/1163 (22.6)","0.93 (0.54-1.61)","0.777")]
add("<b>Supplementary Table S2.</b> Outcomes in centres below versus at or above the median institutional volume",
["Outcome","Below median, n/N (%)","At or above median, n/N (%)","Adjusted OR, at or above versus below (95% CI)","p"],
[r[0] if len(r)==1 else [r[0],r[1],r[2],C(r[3]),P(r[4])] for r in g],
"Centres were divided at the median of their mean annual volume in the same group over 2018–2024. Odds ratios from logistic regression "+ADJ+"; models of mortality after a complication were additionally adjusted for the number of these complications. Selected end-organ complications: stroke, renal failure or gastrointestinal complication. "+ABB)
# ---------------- S3 model specification
A=[("Non-acute",),
("  30-day mortality","0.93 (0.58-1.50)","0.703","0.93 (0.70-1.23)","0.599","0.93 (0.74-1.18)","0.560"),
("  In-hospital mortality","0.89 (0.49-1.62)","0.610","0.90 (0.66-1.23)","0.525","0.89 (0.70-1.14)","0.352"),
("  One-year mortality","1.05 (0.73-1.51)","0.739","0.90 (0.69-1.17)","0.431","1.05 (0.88-1.25)","0.608"),
("  After complication, 30-day (FTR)","1.13 (0.63-2.02)","0.565","1.13 (0.80-1.60)","0.490","1.13 (0.80-1.60)","0.490"),
("  After complication, in-hospital","1.04 (0.49-2.25)","0.873","1.04 (0.73-1.50)","0.814","1.04 (0.73-1.50)","0.814"),
("  After complication, one-year","1.16 (0.73-1.83)","0.397","1.16 (0.84-1.60)","0.372","1.16 (0.84-1.60)","0.372"),
("Acute",),
("  30-day mortality","0.92 (0.76-1.10)","0.268","0.92 (0.76-1.12)","0.425","0.92 (0.78-1.08)","0.293"),
("  In-hospital mortality","0.90 (0.74-1.10)","0.222","0.92 (0.75-1.13)","0.428","0.90 (0.77-1.06)","0.213"),
("  One-year mortality","0.86 (0.71-1.04)","0.090","0.84 (0.69-1.03)","0.093","0.86 (0.73-1.01)","0.061"),
("  After complication, 30-day (FTR)","0.75 (0.52-1.07)","0.088","0.75 (0.56-1.00)","0.047","0.75 (0.56-1.00)","0.047"),
("  After complication, in-hospital","0.70 (0.46-1.06)","0.079","0.75 (0.51-1.10)","0.140","0.70 (0.52-0.93)","0.016"),
("  After complication, one-year","0.66 (0.39-1.14)","0.105","0.66 (0.48-0.90)","0.009","0.66 (0.50-0.89)","0.006")]
add("<b>Supplementary Table S9.</b> Association between annual institutional volume and outcomes by model specification",
["Outcome","Cluster-robust (CR2), OR (95% CI)","p","Random intercept for centre, OR (95% CI)","p","Clustering ignored, OR (95% CI)","p"],
[r[0] if len(r)==1 else [r[0],C(r[1]),P(r[2]),C(r[3]),P(r[4]),C(r[5]),P(r[6])] for r in A],
"Odds ratios per 10 additional arch operations per year in the same group at the centre, adjusted for age, sex, previous cardiac surgery, logit-transformed EuroSCORE II and calendar year; models of mortality after a complication were additionally adjusted for the number of these complications. The cluster-robust model is the main analysis (Table 2). Where the estimated variance of the random intercept was zero, the random-intercept model equals the model in which clustering is ignored. CR2, bias-reduced cluster-robust variance estimation with Satterthwaite degrees of freedom; "+ABB)
# ---------------- S4 alternative volume measures
B=[("Non-acute",),
("  30-day mortality","0.81 (0.43-1.54)","0.421","1.07 (0.73-1.56)","0.628","0.92 (0.71-1.19)","0.458"),
("  In-hospital mortality","0.75 (0.38-1.45)","0.298","1.02 (0.66-1.57)","0.906","0.90 (0.67-1.22)","0.441"),
("  One-year mortality","1.13 (0.60-2.11)","0.639","1.27 (0.89-1.81)","0.132","1.04 (0.83-1.31)","0.698"),
("  After complication, 30-day (FTR)","1.10 (0.39-3.07)","0.805","1.59 (0.95-2.68)","0.066","1.07 (0.76-1.49)","0.639"),
("  After complication, in-hospital","0.93 (0.31-2.80)","0.852","1.38 (0.81-2.35)","0.156","1.01 (0.67-1.52)","0.968"),
("  After complication, one-year","1.21 (0.62-2.37)","0.452","1.71 (1.01-2.88)","0.047","1.08 (0.83-1.41)","0.492"),
("Acute",),
("  30-day mortality","0.88 (0.67-1.16)","0.278","0.95 (0.77-1.18)","0.601","1.00 (0.86-1.16)","0.942"),
("  In-hospital mortality","0.84 (0.63-1.14)","0.197","0.93 (0.75-1.16)","0.453","0.97 (0.84-1.13)","0.656"),
("  One-year mortality","0.86 (0.64-1.16)","0.243","0.93 (0.70-1.23)","0.551","0.99 (0.83-1.19)","0.929"),
("  After complication, 30-day (FTR)","0.69 (0.43-1.11)","0.097","0.75 (0.55-1.03)","0.065","0.88 (0.68-1.13)","0.248"),
("  After complication, in-hospital","0.58 (0.33-1.04)","0.060","0.71 (0.54-0.92)","0.019","0.86 (0.62-1.19)","0.284"),
("  After complication, one-year","0.65 (0.30-1.38)","0.193","0.71 (0.42-1.19)","0.150","0.88 (0.58-1.33)","0.453")]
add("<b>Supplementary Table S8.</b> Association between institutional volume and outcomes with alternative definitions of volume",
["Outcome","Mean annual volume of the centre, OR (95% CI)","p","Volume in the preceding year, OR (95% CI)","p","All arch operations in the centre-year, OR (95% CI)","p"],
[r[0] if len(r)==1 else [r[0],C(r[1]),P(r[2]),C(r[3]),P(r[4]),C(r[5]),P(r[6])] for r in B],
"Odds ratios per 10 additional operations per year, from logistic regression "+ADJ+"; models of mortality after a complication were additionally adjusted for the number of these complications. Mean annual volume: mean number of operations in the same group at the centre over 2018–2024. Preceding year: number of operations in the same group at the centre in the calendar year before the index operation. All arch operations: acute and non-acute operations at the centre in the calendar year combined, counted over operations that met the inclusion criteria (operations with concomitant surgery remained excluded; volume including those operations is given in Supplementary Table S6). The main analysis (operations in the same group in the calendar year of the index operation) is given in Table 2. "+ABB)
# ---------------- S5 robustness slope
add("<b>Supplementary Table S6.</b> Robustness of the association between institutional volume and 30-day mortality below the change-point in non-acute open aortic arch surgery",
["Analysis","Change-point, operations per year","OR per additional operation below (95% CI)"],[
["Main analysis","10","0.80 (0.72–0.89)"],["Adjusted for extent of repair","10","0.80 (0.71–0.91)"],["Adjusted for perfusion management and extent of repair","10","0.82 (0.72–0.94)"],
["2018–2020","10","0.88 (0.72–1.07)"],["2021–2024","10","0.75 (0.67–0.83)"],["2013–2024","10","0.85 (0.79–0.92)"],
["Adjusted for EuroSCORE II and calendar year only","10","0.80 (0.72–0.89)"],["Volume including operations with concomitant surgery^a^","20","0.91 (0.87–0.95)"],["Mean annual volume of the centre","16","0.88 (0.84–0.92)"],["Volume in the preceding calendar year","21","0.96 (0.91–1.01)"],
["One centre omitted at a time (range over 15 analyses)^b^","7–19","0.68–0.91"]],
"Segmented logistic regression as in Table 3. For the two calendar periods the change-point was fixed at 10 operations per year. With the volume of the preceding year, the segmented model was not significantly better than the linear model (p=.16). With one centre omitted at a time, the slope below the change-point was significant in all 15 analyses (all p≤.009). ^a^Volume counted over all arch operations in the same group, including those with concomitant coronary artery bypass grafting or mitral, tricuspid or pulmonary valve surgery; outcomes in the analysis cohort. With this definition, 30-day mortality in centre-years with fewer than 10 operations was 9.6% (20/209) versus 4.0% (38/947) (OR 2.42, 95% CI 1.25–4.68; p=.013). ^b^Converted from the estimates per 10 operations (0.02 to 0.40). CI, confidence interval; OR, odds ratio.")
# ---------------- S6 extent and perfusion by median
D=[("Non-acute (251 patients in 54 centre-years below 10; 927 patients in 50 centre-years at or above 10)",),
("  Deep hypothermia (≤20 °C), n/N (%)","41/234 (17.5)","206/678 (30.4)","OR 0.49 (0.07-3.35)","<.001","0.43"),
("  Circulatory arrest, n/N (%)","216/251 (86.1)","827/926 (89.3)","OR 0.74 (0.26-2.11)","0.18","0.54"),
("  CPB time, min","229 [191-288]","224 [183-268]","+15.1 (-15.1 to 45.4)","","0.29"),
("  AoX time, min","125 [95-173]","129 [94-162]","+5.7 (-13.5 to 24.8)","","0.53"),
("  Nadir temperature, °C","24.1 [22.0-25.4]","23.0 [20.0-25.2]","+0.8 (-2.3 to 3.9)","","0.58"),
("  Circulatory arrest time, min^a^","40 [28-58]","35 [22-53]","+4.2 (-4.7 to 13.2)","","0.32"),
("Acute (135 patients in 20 centre-years below 10; 1713 patients in 85 centre-years at or above 10)",),
("  Deep hypothermia (≤20 °C), n/N (%)","52/130 (40.0)","336/1287 (26.1)","OR 1.89 (0.34-10.53)","0.001","0.40"),
("  Circulatory arrest, n/N (%)","127/135 (94.1)","1599/1712 (93.4)","OR 1.12 (0.37-3.42)","0.90","0.80"),
("  CPB time, min","281 [232-343]","246 [201-303]","+28.6 (-4.2 to 61.5)","","0.076"),
("  AoX time, min","149 [117-194]","135 [104-178]","+12.9 (-14.0 to 39.9)","","0.28"),
("  Nadir temperature, °C","21.6 [18.7-24.8]","23.5 [20.0-25.0]","-1.2 (-4.2 to 1.7)","","0.33"),
("  Circulatory arrest time, min^a^","53 [37-73]","46 [34-62]","+2.0 (-15.7 to 19.7)","","0.79")]
add("<b>Supplementary Table S4.</b> Perfusion management in centre-years with fewer than 10 versus 10 or more operations",
["Characteristic","<10 per centre-year","≥10 per centre-year","Difference or OR, <10 versus ≥10 (95% CI)","p, crude","p, clustered"],
[r[0] if len(r)==1 else [r[0],r[1],r[2],C(r[3]),P(r[4]) if r[4] else "–",P(r[5])] for r in D],
"Values are n/N (%) or median [interquartile range]. Numbers of patients with data for continuous characteristics, below/at or above 10: non-acute CPB 251/730, AoX 245/823, nadir temperature 234/678, arrest time 209/736; acute CPB 134/1499, AoX 132/1567, nadir temperature 130/1287, arrest time 124/1459. Volume is the number of operations in the same group at the centre in the calendar year of the index operation. Difference: difference in means. p, crude: chi-square test, which treats patients as independent (proportions only). p, clustered: regression of the characteristic on the volume group with CR2 variance estimation by centre and Satterthwaite degrees of freedom; none was significant. A recorded duration of 0 minutes was treated as missing. ^a^Among patients with circulatory arrest. AoX, aortic cross-clamp; CI, confidence interval; CPB, cardiopulmonary bypass; CR2, bias-reduced cluster-robust variance estimation; OR, odds ratio.")
# ---------------- S7A adjustment
Cc=[("Non-acute, all patients",),
("  Main model","20/242 (8.3)","38/914 (4.2)","2.04 (1.00-4.19)","0.051","2.49 (1.15-5.38)","0.024"),
("  + extent of repair^a^","","","2.11 (1.07-4.16)","0.034","2.60 (1.23-5.52)","0.017"),
("Non-acute, patients with recorded nadir temperature",),
("  Main model","20/225 (8.9)","28/665 (4.2)","2.05 (0.96-4.37)","0.061","2.80 (1.29-6.09)","0.014"),
("  + perfusion management^b^","","","2.41 (1.26-4.60)","0.012","3.45 (1.89-6.32)","<.001"),
("  + perfusion management^b^ and extent of repair^a^","","","2.49 (1.32-4.69)","0.009","3.89 (2.11-7.17)","<.001"),
("Acute, all patients",),
("  Main model","14/124 (11.3)","202/1584 (12.8)","0.87 (0.43-1.77)","0.641","0.87 (0.55-1.38)","0.472"),
("  + extent of repair^a^","","","0.91 (0.43-1.91)","0.744","0.90 (0.57-1.42)","0.570"),
("Acute, patients with recorded nadir temperature",),
("  Main model","14/119 (11.8)","156/1179 (13.2)","0.84 (0.40-1.76)","0.578","0.86 (0.54-1.35)","0.417"),
("  + perfusion management^b^","","","0.82 (0.40-1.70)","0.522","0.84 (0.51-1.39)","0.419"),
("  + perfusion management^b^ and extent of repair^a^","","","0.84 (0.39-1.81)","0.592","0.86 (0.52-1.42)","0.469")]
add("<b>Supplementary Table S7.</b> Early mortality in centre-years with fewer than 10 operations, without and with adjustment for extent of repair and perfusion management",
["Model","30-day mortality, <10 per year, n/N (%)","30-day mortality, ≥10 per year, n/N (%)","30-day mortality, OR (95% CI)","p","In-hospital mortality, OR (95% CI)","p"],
[r[0] if len(r)==1 else [r[0],r[1],r[2],C(r[3]),P(r[4]),C(r[5]),P(r[6])] for r in Cc],
"Odds ratios compare centre-years with fewer than 10 operations in the same group with centre-years with 10 or more; main model as in Table 4. ^a^Aortic root, descending aorta and FET or hybrid repair. ^b^Circulatory arrest, nadir temperature and deep hypothermia (≤20 °C). CI, confidence interval; FET, frozen elephant trunk; OR, odds ratio.")
add("<b>Supplementary Table S5.</b> Thirty-day mortality after non-acute open aortic arch surgery by combination of repaired segments",
["Combination","30-day mortality, n/N","%","Median circulatory arrest time, min"],[
["Arch + root + ascending aorta + aortic valve","5/340","1.5","27"],["Arch + root + ascending aorta","1/39","2.6","33"],["Arch + ascending aorta + aortic valve","8/167","4.8","34"],
["Arch + ascending aorta","20/365","5.5","40"],["Arch only","3/38","7.9","60"],["Arch + descending aorta","3/33","9.1","42"],
["Arch + ascending aorta + descending aorta","12/86","14.0","58"],["Arch + ascending aorta + descending aorta + FET","5/24","20.8","38"]],
"Crude percentages. Each patient belongs to one combination; the most frequent combinations are shown (1092 patients), less frequent combinations are not. Combinations are ordered by mortality. FET, frozen elephant trunk or hybrid repair.")
add("<b>Supplementary Table S10.</b> Between-centre variation in mortality and the proportion explained by institutional volume",
["Group and outcome","Median odds ratio (95% CI)","Variance explained by linear volume, %","Variance explained by segmented volume, %"],[
"Non-acute",
["  30-day mortality","1.50 (1.00–2.41)","11.1","98.5"],["  In-hospital mortality","1.65 (1.00–2.70)","14.6","73.2"],["  One-year mortality","1.71 (1.28–2.66)","0.0","0.0"],
"Acute",
["  30-day mortality","1.23 (1.00–1.56)","17.2","–"],["  In-hospital mortality","1.29 (1.00–1.64)","18.6","–"]],
"Median odds ratio from a logistic model with a random intercept for centre and patient-level covariates, without volume. Variance explained: relative reduction in the between-centre variance after adding volume. The segmented volume terms were estimated on the same data, so the proportion explained is optimistic. No change-point was identified in acute surgery. CI, confidence interval. Values were not truncated; 0.0 means that adding volume did not reduce the between-centre variance.")

add("<b>Supplementary Table S3.</b> Selected end-organ complications and 30-day mortality after each complication, in centres below versus at or above the median institutional volume",
["Complication","Below median, n/N (%)","At or above median, n/N (%)","p","30-day mortality after complication, below median, n/N (%)","30-day mortality after complication, at or above median, n/N (%)"],[
"Non-acute",
["  Stroke","22/228 (9.6)","59/948 (6.2)",".091","6/22 (27.3)","11/59 (18.6)"],["  Renal failure","19/228 (8.3)","38/948 (4.0)",".011","4/19 (21.1)","9/38 (23.7)"],
["  Gastrointestinal complication","7/228 (3.1)","16/943 (1.7)",".28","1/7 (14.3)","4/16 (25.0)"],["  At least one of the three","46/228 (20.2)","101/944 (10.7)","<.001","10/46 (21.7)","19/101 (18.8)"],
"Acute",
["  Stroke","78/555 (14.1)","134/1281 (10.5)",".033","23/76 (30.3)","22/134 (16.4)"],["  Renal failure","69/555 (12.4)","158/1271 (12.4)","1.00","18/68 (26.5)","30/157 (19.1)"],
["  Gastrointestinal complication","25/555 (4.5)","34/1261 (2.7)",".063","6/24 (25.0)","9/33 (27.3)"],["  At least one of the three","138/555 (24.9)","282/1258 (22.4)",".28","39/135 (28.9)","52/281 (18.5)"]],
"Crude numbers in the full cohort. p: chi-square test, which treats patients as independent; the adjusted comparisons with cluster-robust inference are given in Supplementary Table S2. Mortality after a complication is given for patients with known 30-day status.")
add("<b>Supplementary Table S11.</b> Between-centre and within-centre association of institutional volume with outcomes",
["Outcome","Between centres, OR per 10 operations (95% CI)","p","Within centres, OR per 10 operations (95% CI)","p"],[
"Non-acute",
["  30-day mortality","0.78 (0.39–1.53)",".36","1.25 (0.61–2.54)",".39"],["  In-hospital mortality","0.71 (0.38–1.33)",".21","1.27 (0.67–2.43)",".32"],["  One-year mortality","1.14 (0.59–2.23)",".62","0.92 (0.43–1.95)",".70"],
["  After complication, 30-day (FTR)","1.02 (0.29–3.56)",".97","1.36 (0.32–5.82)",".53"],
"Acute",
["  30-day mortality","0.88 (0.67–1.16)",".28","1.05 (0.75–1.46)",".76"],["  In-hospital mortality","0.84 (0.63–1.13)",".18","1.12 (0.79–1.60)",".46"],["  One-year mortality","0.86 (0.65–1.15)",".23","0.84 (0.68–1.04)",".092"],
["  After complication, 30-day (FTR)","0.69 (0.43–1.11)",".097","0.98 (0.60–1.59)",".92"]],
"Between centres: mean annual volume of the centre over 2018–2024. Within centres: deviation of the volume in the calendar year of the index operation from that mean. Both terms were entered in the same model, "+ADJ+". The Satterthwaite degrees of freedom of the volume terms ranged from 2 to 10. "+ABB)

# order supplementary tables by number (order of first citation in the text)
def _key(t):
    mm=re.search(r"Supplementary Table S(\d+)", t[0])
    return (1,int(mm.group(1))) if mm else (0,0)
TABLES.sort(key=_key)
