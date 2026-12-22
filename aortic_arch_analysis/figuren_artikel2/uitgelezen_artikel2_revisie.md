# Artikel 2 – revisie (run 22-12-2026), uitgelezen foto's
Bron: Mac-map `volume_uitkomst_20261212/aanvullend VO 20261222` (22 foto's, 15:50–15:52).
2018–2024; non-acuut en acuut apart (D1). Correctie: leeftijd (spline), geslacht, EuroSCORE II (logit), eerdere hartchirurgie, jaar; FTR + aantal complicaties. OR/HR met 95% CI (CR2 Satterthwaite / robuust met t(centra−1)). Bootstraps: V1 300, overige 100; parametrische bootstrap-test 199.

## A. Centrumjaren en volumedefinities
| Groep | Centra | Centrumjaren | Operaties alle bogen | waarvan geïsoleerd | Mediaan/centrumjaar alle (IQR) | Mediaan geïsoleerd (IQR) |
|---|---|---|---|---|---|---|
| Acuut | 15 | 105 | 1997 | 1848 | 17 (13–24) | 16 (11–23) |
| Non-acuut | 15 | 104 | 1388 | 1178 | 10 (5–18) | 8 (4–15) |

Centrumjaren onder vaste grens, V1 (alle bogen) vs V3 (geïsoleerd); wisselen van kant; patiënten in die centrumjaren (V1 / V3):
| Grens | Acuut V1/V3 (wissel) | pt V1/V3 | Non-acuut V1/V3 (wissel) | pt V1/V3 |
|---|---|---|---|---|
| 5 | 2/3 (1) | 6/10 | 22/29 (7) | 62/79 |
| 10 | 18/20 (2) | 130/135 | 50/54 (4) | 252/251 |
| 15 | 38/47 (9) | 383/475 | 66/74 (8) | 451/490 |
| 20 | 62/65 (3) | 785/775 | 82/87 (5) | 725/708 |

## NON-ACUUT
### V1 alle bogen (PRIMAIR); uitkomst geïsoleerd
**Vroege sterfte** (1156 pt, 62 events)
- Lineair OR per 10: 0.92 (0.61–1.38) p .593 | spline: verband p .143 (df 4.0), **niet-lineair p .019** (df 9.0)
- Risico % (95% CI): 5: 9.1 (5.0–16.0) | 10: 6.5 (4.2–9.9) | 15: 4.8 (3.3–6.9) | 20: 3.8 (2.5–5.7) | 25: 3.4 (2.2–5.3) | 30: 3.4 (2.2–5.2) | 35: 3.7 | 40: 4.3
- Risicoverschil: **20 vs 10 −2.7 (−5.2 tot −0.3) p .033; 30 vs 10 −3.1 (−6.1 tot −0.1) p .042**
- **Change-point 19** (profiel 7–30; centrum-bootstrap **5–22**; 8% aan rand) | OR onder **0.92 (0.87–0.97) p .004** per operatie | boven 1.02 (1.00–1.06) p .079 | LR 9.21, **parametrische bootstrap p .040**
- Elbow risicocurve: 24.1 (bootstrap 16.2–28.9; uit knopen alleen 26.5)
- Grenzen (OR <grens vs ≥): **5: 2.87 (1.26–6.51) p .022; 10: 2.33 (1.13–4.80) p .026**; 15: 1.71 (0.83–3.54) .133; 20: 1.27 .461; 25: 0.95 .854

**30-dagensterfte** (1156 pt, 58 events)
- Lineair 0.92 (0.60–1.42) .616 | spline verband .058, **niet-lineair .004**
- Risico: 5: 9.1 | 10: 6.2 (4.1–9.1) | 15: 4.3 | 20: 3.3 (2.2–4.8) | 25: 2.9 | 30: 2.9 | 35: 3.2 | 40: 3.9
- RV: **20 vs 10 −2.9 (−5.0 tot −0.8) .010; 30 vs 10 −3.3 (−5.8 tot −0.8) .014**
- **Change-point 20** (profiel 8–27; bootstrap 5–23) | onder **0.91 (0.87–0.95) <.001** | boven **1.03 (1.01–1.06) .028** | LR 11.96
- Elbow 24.1 (15.7–30.5)
- Grenzen: **5: 3.32 (1.45–7.61) .015; 10: 2.42 (1.25–4.68) .013**; 15: 1.84 (0.94–3.61) .073; 20: 1.45 .227

**Ziekenhuissterfte** (1158 pt, 54 events)
- Lineair 0.89 (0.51–1.57) .597 | spline **verband .043, niet-lineair .002**
- Risico: 5: 9.2 | 10: 5.9 (3.7–9.1) | 15: 3.8 | 20: 2.8 (1.9–4.0) | 25: 2.4 | 30: 2.4 | 35: 2.7 | 40: 3.3
- RV: **20 vs 10 −3.1 (−5.3 tot −0.8) .010; 30 vs 10 −3.5 (−6.1 tot −0.8) .015**
- **Change-point 19** (profiel 9–33; bootstrap 5–24) | onder **0.89 (0.85–0.94) <.001** | boven 1.03 (0.99–1.07) .096 | LR 12.87
- Elbow 23.3 (16.9–30.9)
- Grenzen: **5: 3.34 (1.50–7.42) .013; 10: 2.94 (1.43–6.05) .007**; 15: 1.94 .090; 20: 1.44 .358

**Eenjaarssterfte** (995 pt, 96 events): lineair 1.05 (0.74–1.47) .732; spline .817 / nl .569; risico 10.3 → 8.7 → 10.0%; change-point 15 (bootstrap 6–51) n.s.; elbow 26.5 (16.9–30.5); grenzen alle n.s.

**Failure to rescue** (143 pt, 28 events): lineair 1.08 (0.59–2.00) .716; spline .547 / .260; change-point 17 (bootstrap 5–51) n.s.; elbow 26.8; grenzen n.s.

**Langetermijnoverleving** (1158 pt, 184 overleden; mediane follow-up 2.9 jaar)
- Lineair HR per 10 1.00 (0.88–1.14) .940 | spline .338 / nl .151
- HR vs 10/jaar: 5: 1.15 (0.93–1.43) | 15: 0.88 (0.72–1.07) | 20: 0.80 (0.57–1.13) | 25: 0.78 (0.52–1.17) | 30: 0.79 | 35: 0.83 | 40: 0.89
- **Change-point 13** (profiel 9–19; bootstrap 6–27) | HR onder per operatie **0.925 (0.870–0.982) p .015** | boven 1.012 (0.998–1.026) .083
- Elbow HR-curve 26.5 (16.9–28.9; uit knopen 26.5)

**Kawczynski-methode (HR/OR per centrum vs overige centra; RCS-meta-regressie)**
| Uitkomst / correctie | τ² | I² | p Q | p verband | p niet-lineair | Elbow (95% int.) | laatste sign. dalende helling |
|---|---|---|---|---|---|---|---|
| Overleving, ongecorrigeerd | 0.083 | 44% | .044 | **.026** | **.008** | 15.7 (9.8–18.6) | 14.3 |
| Overleving, leeftijd/geslacht/ES II | 0.060 | 33% | .119 | **.009** | **.002** | 15.7 (9.8–18.5) | 14.5 |
| Overleving, volledig | 0.045 | 26% | .186 | **.007** | **.002** | 15.7 (9.9–18.6) | 14.8 |
| Vroege sterfte, ongecorrigeerd | 0.218 | 37% | .090 | **.023** | **.017** | 15.7 (9.7–18.6) | 15.4 |
| Vroege sterfte, leeftijd/geslacht/ES II | 0.209 | 32% | .125 | **.029** | **.015** | 15.7 (9.8–18.8) | 15.1 |
| Vroege sterfte, volledig | 0.156 | 20% | .245 | **.023** | **.016** | 15.7 (9.6–18.5) | 15.6 |
(elbow uit knopen alleen: steeds 15.7)

### V2 alle bogen; uitkomst alle bogen + correctie concomitant
- **Vroege sterfte** (1357 pt, 82 ev): lineair 0.90 (0.62–1.32) .479; spline .304 / nl .080; risico 5: 9.7 | 10: 7.4 | 20: 4.7 | 30: 4.2 | 40: 4.9; RV 20 vs 10 −2.7 (−5.6 tot 0.3) .072; **change-point 10** (profiel 7–23; bootstrap 5–40; 14% rand); onder **0.82 (0.73–0.91) .003**; boven 1.01 .500; elbow 24.1 (16.2–28.9); grenzen 5: 2.58 (0.99–6.72) .051; **10: 2.29 (1.12–4.65) .026**; 15–25 n.s.
- **Eenjaarssterfte** (1167 pt, 124 ev): alle n.s.; change-point 14 (bootstrap 5–49); elbow 26.5
- **Overleving** (1359 pt, 233 overleden; FU 2.8 j): lineair 0.98 (0.87–1.11) .783; spline .384 / .179; **change-point 13** (profiel 9–18; bootstrap 5–38); HR onder **0.927 (0.876–0.980) .012**; boven 1.009 .146; elbow 26.5 (17.7–28.9)

### V3 alleen geïsoleerd (oude primaire definitie)
- **Vroege sterfte** (1156 pt, 62 ev): lineair 0.93 (0.60–1.44) .672; spline .147 / **nl .023**; risico 5: 8.3 | 10: 5.7 | 15: 4.2 | 20: 3.5 | 25: 3.5 | 30: 4.0 | 40: 6.0; RV **20 vs 10 −2.2 (−4.1 tot −0.2) .032**; 30 vs 10 −1.8 .133; **change-point 10** (profiel 5–24; bootstrap 4–26; 9% rand); onder **0.82 (0.75–0.91) .001**; boven 1.02 .279; elbow 19.1 (13.4–22.8; knopen 20.9); grenzen **5: 2.44 (1.34–4.44) .010**; 10: 1.96 (0.90–4.31) .086; 15–25 n.s.
- **Eenjaarssterfte** (995 pt, 96 ev): alle n.s.; change-point 10 (bootstrap 4–40); elbow 20.9
- **Overleving**: lineair 1.01 (0.87–1.16) .935; spline .331 / .149; **change-point 10** (profiel 5–14; bootstrap 4–20); HR onder **0.897 (0.831–0.969) .009**; boven 1.013 .109; elbow 20.9 (14.0–22.2)
- **Kawczynski V3**: overleving ongecorr. τ² 0.090, I² 46%, p Q .035, **p verband .037, nl .011**, elbow 13.3 (8.2–15.8); leeftijd/geslacht/ES II: p .015 / nl .004; volledig: p .011 / nl .003 | vroege sterfte ongecorr. p .039 / nl .028, elbow 13.3 (8.2–15.6); ES-gecorr. .048 / .025; volledig .039 / .028

### V4 gemiddeld jaarvolume centrum (alle bogen)
- **Vroege sterfte** (1156/62): lineair 0.88 (0.51–1.51) .534; spline **verband .018, nl .003**; risico 5: 9.9 | 10: 5.9 | 15: 3.7 | 20: 3.0 (2.2–4.1) | 25: 3.3 | 30: 4.5 | 35: 6.6; RV **20 vs 10 −2.8 (−4.6 tot −1.1) .004**; 30 vs 10 −1.4 .374; **change-point 17** (profiel 12–26; bootstrap 6–22; 0% rand); onder **0.89 (0.85–0.93) <.001**; boven 1.05 (0.99–1.11) .082; elbow 16.8 (14.1–22.3); grenzen **5: 2.77 (1.11–6.93) .040; 10: 2.47 (1.14–5.38) .027**; 15: 1.97 .080
- **Eenjaarssterfte** (995/96): spline .093 / **nl .016**; risico 5: 14.0 | 10: 9.0 | 20: 5.5 | 30: 9.6 | 35: 14.8 (U-vorm); **change-point 20** (bootstrap 4–26); onder **0.91 (0.85–0.98) .018**; boven **1.10 (1.01–1.19) .032**; elbow 18.9
- **Overleving**: spline **verband <.001, nl <.001**; HR vs 10: 5: **1.43 (1.20–1.69)** | 15: **0.75 (0.65–0.87)** | 20: **0.68 (0.55–0.86)** | 25: 0.77 (0.60–1.00) | 30: 1.01 | 35: 1.41 (0.98–2.04); **change-point 15** (profiel 12–25; bootstrap 8–23); HR onder **0.918 (0.883–0.954) <.001**; boven **1.039 (1.021–1.056) <.001**; elbow 18.9 (14.3–22.6)

### V5 volume vorig jaar (alle bogen)
- Vroege sterfte (1137/62): lineair 1.03 .794; spline .193 / nl .038; change-point 22 (bootstrap 3–43) n.s.; grenzen alle n.s.
- Eenjaarssterfte (976/96): alle n.s.
- Overleving (1139/182): spline .059 / .243; change-point 21; boven 1.017 (1.004–1.030) .015

## ACUUT
### V1 alle bogen (PRIMAIR); uitkomst geïsoleerd
- **Vroege sterfte** (1711/236): lineair 0.90 (0.75–1.09) .198; spline .533 / .706; risico 5: 15.0 | 10: 14.9 | 20: 14.4 | 30: 13.3 | 40: 11.8; RV n.s.; change-point 10 (bootstrap 9–32; 24% rand) n.s., LR p .550; elbow 24.7 (18.4–30.7); grenzen n.s.
- 30-dagen (1708/216) en ziekenhuis (1724/218): alles n.s.
- Eenjaarssterfte (1418/233): lineair 0.87 (0.71–1.06) .124; alles n.s.
- Failure to rescue (390/99): **lineair 0.72 (0.52–0.99) .045**; spline .166; risico 10: 31.9 → 20: 28.1 → 30: 22.2 → 40: 15.8; grens **15: 1.96 (1.23–3.11) .010**
- **Overleving** (1712/338; FU 2.4 j): **lineair HR per 10 0.87 (0.79–0.96) .008**; spline **verband .009**, nl .959 (lineair); HR vs 10: 20 0.86 | 30 0.75 | 35 **0.70 (0.50–0.98)** | 40 **0.65 (0.48–0.89)**; change-point 9 (bootstrap 9–35): onder 1.081 .272; boven **0.984 (0.975–0.994) .004**; elbow 25.3 (20.9–28.4)
- Kawczynski: overleving ongecorr. τ² 0.044, I² 46%, p Q .037, verband .181, nl .179, elbow 20.9 (16.2–24.0); ES-gecorr. .156/.273; volledig .167/.275 | vroege sterfte ongecorr. τ² 0.108, I² 55%, p Q .009, verband .214, nl .153, elbow 20.9 (16.3–23.8); ES .139/.176; volledig .172/.196 → **alle n.s.**

### V2 (uitkomst alle bogen + correctie concomitant)
- Vroege sterfte (1853/289): spline .338/.474; risico 5: 20.9 → 20: 15.8 → 40: 13.3; change-point 16, onder 0.94 (0.89–1.00) .054; grens **15: 1.65 (1.08–2.53) .026**
- Eenjaarssterfte (1536/278): lineair 0.82 (0.66–1.02) .067; RV **30 vs 10 −7.8 (−15.3 tot −0.2) .044**; change-point 16, onder **0.93 (0.88–0.98) .014**; grenzen **10: 1.66 (1.07–2.56) .030; 15: 1.73 (1.19–2.52) .009**
- **Overleving** (1853/400): **lineair 0.83 (0.75–0.93) .003**; spline **.001**, nl .212; HR vs 10: 15 **0.85** | 20 **0.73 (0.57–0.95)** | 25 **0.66** | 30 **0.61 (0.45–0.84)** | 35 **0.59** | 40 **0.57 (0.44–0.74)**; **change-point 16** (profiel 12–28; bootstrap 9–32): onder **0.941 (0.920–0.963) <.001**, boven **0.990 (0.981–0.999) .029**; elbow 25.3 (21.2–28.4)

### V3 alleen geïsoleerd
- Vroege/eenjaarssterfte: alle n.s. (change-point 9/8, elbow 22.1)
- Overleving: **lineair 0.86 (0.78–0.94) .003**; spline **.003**, nl .845; HR vs 10: 35 **0.68 (0.53–0.88)**; change-point 8; boven **0.982 (0.972–0.992) .001**; elbow 23.2 (18.8–25.4)
- Kawczynski: elbow 19.3 (15.3–21.8); alle verband/nl n.s. (.166–.241)

### V4 / V5
- V4: vroege sterfte change-point 21 (bootstrap 12–31), onder 0.94 (0.88–1.01) .066; overige n.s.
- V5: alles n.s.

## E. Overzicht change-points (schatting; 95% interval)
| Groep | Def | Uitkomst | Segmented | Elbow spline | Kawczynski elbow |
|---|---|---|---|---|---|
| Non-acuut | V1 | Vroege sterfte | **19 (bootstrap 5–22)** | 24.1 (16.2–28.9) | 15.7 (9.7–18.6) |
| Non-acuut | V1 | 30-dagen | 20 (5–23) | 24.1 (15.7–30.5) | – |
| Non-acuut | V1 | Ziekenhuis | 19 (5–24) | 23.3 (16.9–30.9) | – |
| Non-acuut | V1 | Overleving | 13 (6–27) | 26.5 (16.9–28.9) | 15.7 (9.8–18.6) |
| Non-acuut | V2 | Vroege sterfte | 10 (5–40) | 24.1 | – |
| Non-acuut | V3 | Vroege sterfte | 10 (4–26) | 19.1 (13.4–22.8) | 13.3 (8.2–15.6) |
| Non-acuut | V3 | Overleving | 10 (4–20) | 20.9 (14.0–22.2) | 13.3 (8.2–15.8) |
| Non-acuut | V4 | Vroege sterfte | 17 (6–22) | 16.8 (14.1–22.3) | – |
| Acuut | V1 | Overleving | 9 (9–35) | 25.3 (20.9–28.4) | 20.9 (16.2–24.0), n.s. |
| Acuut | V2 | Overleving | 16 (9–32) | 25.3 (21.2–28.4) | – |

Diagnostiek: geen meldingen. 18 R-warnings (niet getoond). Uitvoer: `results/complete_case/volume_revisie/`.
