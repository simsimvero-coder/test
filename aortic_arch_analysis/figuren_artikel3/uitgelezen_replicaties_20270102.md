# Uitgelezen: artikel3a_risico_duur_en_replicaties.R, deel 2 (replicaties; myDRE 02-01-2027)
Alleen patiënten met circulatiestilstand; correctie leeftijd, geslacht, ES II, redo + ziekenhuis. GEE-rijen leeg in deze run (geepack ontbrak in myDRE; script inmiddels aangepast).

## Studie 1, NON-ACUUT 2018-2024 (957 pt met stilstand, 15 ziekenhuizen), random intercept gecorrigeerd, temperatuur spline 4 knopen
| Uitkomst (n/events) | verband p | niet-lineair p | laagste | OR vs 24 C: 18 / 20 / 22 / 26 / 28 / 30 |
|---|---|---|---|---|
| Operatieve sterfte (956/58) | **.015** | **.008** | 21.2 | 1.77 (0.84-3.71) / 0.61 (0.30-1.25) / **0.51 (0.29-0.90)** / 1.37 (0.99-1.89) / 1.19 (0.62-2.28) / - |
| Hemiarch-composiet (949/176) | .523 | .439 | 21.6 | 1.34 (0.78-2.32) / 0.98 (0.61-1.56) / 0.89 (0.62-1.27) / 1.05 (0.87-1.28) / 1.01 (0.68-1.50) / - |
| STS-achtige major morbiditeit (951/297) | .104 | .120 | 22.4 | **1.73 (1.10-2.72)** / 1.17 (0.81-1.71) / 0.97 (0.73-1.29) / 1.05 (0.90-1.22) / 1.07 (0.79-1.45) / - |
| Beroerte met restverschijnselen (956/63) | .493 | .608 | 19.4 | 0.63 (0.29-1.38) / 0.63 (0.36-1.09) / 0.74 (0.47-1.17) / 1.14 (0.89-1.48) / 1.12 (0.67-1.85) / - |
Interactie stilstandduur x temperatuur (GEE) en GEE-modellen: niet berekend in deze run.

## Studie 2, NON-ACUUT 2018-2024 (957 pt), spline 4 knopen, gecorrigeerd, random intercept
| Subgroep / uitkomst (n/events) | verband p | niet-lineair p | laagste | OR vs 24 C: 18 / 20 / 22 / 26 / 28 |
|---|---|---|---|---|
| Alle: ziekenhuissterfte (957/50) | **.012** | **.010** | 21.4 | 2.14 (0.96-4.75) / 0.67 (0.30-1.47) / **0.52 (0.28-0.98)** / 1.36 (0.96-1.94) / 1.19 (0.58-2.40) |
| Alle: beroerte elk (956/87) | .816 | .845 | 20.0 | 0.82 (0.43-1.55) / 0.79 (0.49-1.27) / 0.85 (0.57-1.25) / 1.09 (0.87-1.35) / 1.08 (0.70-1.68) |
| Alle: totale-boog-composiet (dood/beroerte/nierfalen/paraplegie) (955/159) | .290 | .649 | 29.0 | 1.59 (0.90-2.82) / 1.16 (0.71-1.89) / 0.99 (0.68-1.44) / 0.96 (0.78-1.19) / 0.86 (0.55-1.35) |
Subgroepen non-acuut: unilaterale ACP 1 pt, bilaterale ACP 2 pt (ACP-zijde vrijwel niet ingevuld bij non-acuut), dissectie 0 pt; 'geen dissectie' = alle patiënten. Paraplegie niet als aparte uitkomst (< 10 events of niet gevonden). Canulatie: niet gevonden.

## Studie 3, NON-ACUUT 2018-2024 (957 pt): DH <=20 (270) | LMH 20.1-24 (329) | HMH 24.1-28 (321) | MH >28 (37); a/b/c = Bonferroni < .05 vs DH/LMH/HMH
Baseline: leeftijd 62.6 (12.9) | 65.2 (11.1)a | 64.6 (10.8) | 64.7 (11.6), p .039 | vrouw 39.3 | 42.6 | 46.7 | 35.1%, p .231 | ES II 4.7 [3.0-8.0] | 5.5 [3.2-9.4] | 4.9 [3.1-8.4] | 5.1 [3.2-11.2], p .465 | redo 22.6 | 24.6 | 16.8 | 27.0%, p .075 | CABG/klep 13.7 | 15.8 | 17.4 | 16.2%, p .670 | wortel 38.1 | NA (ontbrekende waarden; tabelfout, hersteld) | 38.0 | 45.9%, p .482 | descendens 7.8 | 13.7 | 17.4a | 16.2%, p .004 | hybride/FET 0.4 | NA | 9.0ab | 8.1a%, p <.001 | urgent 18.1 | 22.2 | 21.5 | 24.3%, p .594 | dissectie 0 in alle groepen (letters/p artefact) | stilstandduur 36.0 [19.2-70.8] | 37.0 [23.0-56.0] | 34.0 [24.0-44.0] | 31.5 [20.5-50.0], p .099 | ECC 254 [220-304] | 218a | 216a | 215.5a, p <.001 | klemtijd 150 [111-186] | 137 | 128a | 124a, p <.001.
Uitkomsten: operatieve sterfte 20/269 7.4% | 11/329 3.3% | 25/321 7.8% | 2/37 5.4%, p .054 | ziekenhuissterfte 6.3 | 3.0 | 6.9 | 2.7%, p .100 | 30-dagen 7.1 | 3.3 | 7.5 | 5.4%, p .074 | nierfalen 8.2 | 4.6 | 5.9 | 5.6%, p .351 | beroerte 6.7 | 9.7 | 10.3 | 10.8%, p .397 | beroerte restv. 4.5 | 6.4 | 8.4 | 8.1%, p .242 | beademing 7.1 | 9.1 | 18.4ab | 18.9%, p <.001 | bloeding 17.8 | 14.3 | 12.3 | 10.8%, p .263 | GI 2.2 | 1.2 | 2.5 | 5.6%, p .233 | delier 25.0 (9/36) | 11.4 | 5.3a | 16.7% (2/12), p .016 | opnameduur 8 [5-14] | 9 [6-15] | 8 [6-14] | 9 [7-13], p .313.
Logistisch operatieve sterfte, ongecorrigeerd: per 1 C 1.00 (0.93-1.08) p .916 | >20 vs <=20 0.73 (0.42-1.28) p .269 | LMH vs DH 0.43 (0.20-0.92) p .029 | HMH 1.05 (0.57-1.94) p .872 | MH 0.71 (0.16-3.18) p .656 | trend p .833.
Gecorrigeerd (RI): per 1 C 0.95 (0.86-1.05) p .332 | >20 vs <=20 0.48 (0.24-0.96) p .039 | LMH vs DH 0.34 (0.15-0.79) p .012 | HMH 0.79 (0.36-1.73) p .551 | MH 0.42 (0.08-2.11) p .292 | trend p .363.
Spline 4 knopen gecorrigeerd: verband p .015, niet-lineair p .008, laagste 21.2 C (zie studie 1).
Lange termijn (957 pt, 160 overleden, mediane follow-up 2.8 j): RMST tot 5 j DH 4.17 | LMH 4.40 | HMH 4.21 | MH 4.49 j; log-rank p .294. Cox gecorrigeerd (strata ziekenhuis) vs DH: LMH HR 0.61 (0.38-0.96) p .034 | HMH 0.69 (0.39-1.22) p .208 | MH 0.31 (0.10-0.94) p .038.

## Studie 4, NON-ACUUT 2018-2024 (<=20 vs >20 C)
30-dagensterfte 19/269 7.1% vs 37/687 5.4%, p .401 | eenjaarssterfte 30/242 12.4% vs 58/592 9.8%, p .325 | heropname 5/98 5.1% vs 34/615 5.5%, p 1.000 (heropname slechts deels ingevuld) | nierfalen 8.2 vs 5.2%, p .120 | beroerte 6.7 vs 10.0%, p .135 | stilstandduur gem 47.0 vs 39.3 min, p <.001 | ECC 273.8 vs 233.2, p <.001 | klemtijd 152.2 vs 135.1, p <.001 | opnameduur gem 12.4 vs 12.4 d, p .962 | lineaire regressie opnameduur: ongecorrigeerd -0.01 d per 1 C (p .904); gecorrigeerd + ziekenhuis vast -0.29 d per 1 C (p .049).

## Studie 1, NON-ACUUT 2013-2024 (1259 pt), random intercept gecorrigeerd, spline 4 knopen (GEE leeg)
| Uitkomst (n/events) | verband p | niet-lineair p | laagste | OR vs 24 C: 18 / 20 / 22 / 26 / 28 |
|---|---|---|---|---|
| Operatieve sterfte (1255/82) | .089 | .066 | 21.4 | 1.53 (0.76-3.06) / 0.77 (0.41-1.44) / 0.66 (0.40-1.09) / 1.14 (0.86-1.51) / 0.94 (0.50-1.76) |
| Hemiarch-composiet (1228/232) | .679 | .507 | 22.0 | 1.27 (0.79-2.05) / 1.03 (0.69-1.56) / 0.95 (0.70-1.30) / 1.05 (0.89-1.24) / 1.09 (0.77-1.53) |
| STS-achtige major morbiditeit (1136/382) | .069 | .072 | 23.4 | **1.74 (1.15-2.62)** / 1.26 (0.90-1.75) / 1.02 (0.79-1.33) / 1.05 (0.90-1.21) / 1.11 (0.84-1.47) |
| Beroerte met restverschijnselen (1254/81) | .672 | .713 | 18.0 | 0.61 (0.28-1.33) / 0.76 (0.44-1.32) / 0.90 (0.59-1.40) / 1.03 (0.81-1.31) / 1.01 (0.62-1.65) |

## Studie 2, NON-ACUUT 2013-2024 (1259 pt)
| Uitkomst (n/events) | verband p | niet-lineair p | laagste | OR vs 24 C: 18 / 20 / 22 / 26 / 28 |
|---|---|---|---|---|
| Ziekenhuissterfte (1259/71) | **.045** | .054 | 21.6 | 2.08 (0.98-4.38) / 0.91 (0.46-1.80) / 0.70 (0.41-1.20) / 1.14 (0.84-1.55) / 0.98 (0.51-1.89) |
| Beroerte elk (1233/112) | .995 | .987 | 18.0 | 0.92 (0.49-1.72) / 0.94 (0.57-1.56) / 0.97 (0.66-1.43) / 1.01 (0.82-1.24) / 1.00 (0.65-1.55) |
| Totale-boog-composiet (1236/205) | .245 | .332 | 24.0 | **1.67 (1.01-2.76)** / 1.24 (0.81-1.92) / 1.04 (0.75-1.44) / 1.01 (0.85-1.20) / 1.03 (0.71-1.49) |
Subgroepen: ACP 1 en 2 pt, dissectie 0 pt (niet bruikbaar bij non-acuut); 'geen dissectie' = alle patiënten.
