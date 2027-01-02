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

## Studie 3, NON-ACUUT 2013-2024 (1259 pt): DH 340 | LMH 461 | HMH 418 | MH 40
Baseline: leeftijd 62.6 (13.1) | 64.8 (11.2) | 64.9 (11.0) | 65.2 (11.4), p .029 | vrouw 40.0 | 42.7 | 45.7 | 35.0%, p .319 | ES II 4.8 | 5.3 | 5.2 | 5.0, p .597 | redo 22.1 | 23.2 | 16.5 | 25.0%, p .070 | CABG/klep 14.7 | 15.2 | 18.7 | 15.0%, p .421 | wortel 37.6 | NA | 37.6 | 50.0%, p .183 | descendens 8.2 | 12.6 | 17.5a | 15.0%, p .003 | hybride NA | NA | NA | 7.5% (NA-tabelfout, hersteld) | urgent 19.4 | 22.3 | 22.2 | 22.5%, p .745 | dissectie 0 (artefact) | stilstandduur 35 | 36 | 35 | 31, p .277 | ECC 251 | 219a | 220a | 210a, p <.001 | klemtijd 144 | 133 | 129a | 125, p <.001.
Uitkomsten: operatieve sterfte 7.1 | 5.2 | 7.7 | 5.0%, p .501 | ziekenhuis 5.9 | 4.6 | 6.9 | 2.5%, p .440 | 30-dagen 6.5 | 4.8 | 7.4 | 5.0%, p .428 | nierfalen 7.7 | 4.6 | 5.0 | 7.7%, p .213 | beroerte 6.8 | 9.3 | 10.7 | 10.0%, p .313 | beroerte restv. 4.2 | 6.3 | 8.4 | 7.5%, p .104 | beademing 8.0 | 11.1 | 19.4ab | 17.5%, p <.001 | bloeding 17.5 | 13.6 | 13.2 | 12.8%, p .395 | GI 2.4 | 2.0 | 3.1 | 5.1%, p .391 | delier 25.0 | 11.4 | 5.3a | 16.7%, p .012 | opnameduur 8.0 | 9.0 | 8.5 | 9.0 d, p .195.
Logistisch operatieve sterfte ongecorrigeerd: per 1 C 1.02 (0.96-1.09) p .543 | >20 vs <=20 0.89 (0.54-1.45) p .634 | LMH 0.72 (0.40-1.30) p .279 | HMH 1.09 (0.63-1.89) p .756 | MH 0.69 (0.16-3.04) p .624 | trend p .821.
Gecorrigeerd: per 1 C 0.95 (0.87-1.04) p .286 | >20 vs <=20 0.53 (0.28-0.99) p .046 | LMH 0.53 (0.27-1.03) p .062 | HMH 0.56 (0.27-1.17) p .124 | MH 0.33 (0.07-1.64) p .176 | trend p .100. Spline 4 knopen: p .089, nl .066, laagste 21.4.
Lange termijn (1258 pt, 226 overleden, mediane FU 3.5 j): RMST 5 j 4.25 | 4.33 | 4.21 | 4.44 j; log-rank p .711. Cox vs DH: LMH 0.73 (0.50-1.08) p .114 | HMH 0.63 (0.39-1.00) p .051 | MH 0.43 (0.16-1.13) p .088.

## Studie 4, NON-ACUUT 2013-2024
30-dagensterfte 6.5 vs 6.0%, p .853 | eenjaars 11.0 vs 10.0%, p .704 | heropname 6.6 (11/166) vs 6.8% (57/844), p 1.000 | nierfalen 7.7 vs 4.9%, p .078 | beroerte 6.8 vs 9.9%, p .114 | stilstandduur 45.2 vs 39.0, p .002 | ECC 269.8 vs 233.6, p <.001 | klemtijd 149.5 vs 135.3, p <.001 | opnameduur 12.3 vs 12.6 d, p .762 | lineair opnameduur: ongecorr -0.01 d/C (p .903); gecorr + ziekenhuis vast -0.37 d/C (p .010).

## Studie 1, ACUUT 2018-2024 (1353 pt met stilstand, 15 ziekenhuizen), random intercept gecorrigeerd, spline 4 knopen
| Uitkomst (n/events) | verband p | niet-lineair p | laagste | OR vs 24 C: 18 / 20 / 22 / 26 / 28 |
|---|---|---|---|---|
| Operatieve sterfte (1339/216) | .391 | .448 | 25.2 | 1.46 (0.95-2.25) / 1.29 (0.90-1.87) / 1.13 (0.86-1.48) / 0.99 (0.84-1.16) / 1.06 (0.76-1.47) |
| Hemiarch-composiet (1326/459) | **.026** | **.013** | 24.2 | **1.60 (1.13-2.26)** / 1.32 (0.99-1.78) / 1.11 (0.89-1.37) / 1.08 (0.95-1.22) / 1.30 (1.00-1.70) |
| STS-achtige major morbiditeit (1323/643) | .188 | .091 | 21.2 | 1.16 (0.84-1.61) / 0.89 (0.68-1.16) / 0.85 (0.70-1.04) / 1.10 (0.98-1.24) / 1.13 (0.87-1.46) |
| Beroerte restverschijnselen (1345/131) | .214 | .160 | 21.6 | 1.23 (0.75-2.01) / 0.97 (0.63-1.48) / 0.90 (0.65-1.24) / 1.19 (1.00-1.42) / **1.44 (1.03-2.00)** |

## Studie 2, ACUUT 2018-2024 (1353 pt)
| Subgroep / uitkomst (n/events) | verband p | niet-lineair p | laagste | OR vs 24 C: 18 / 20 / 22 / 26 / 28 |
|---|---|---|---|---|
| Alle: ziekenhuissterfte (1353/202) | .508 | .391 | 25.0 | 1.36 (0.86-2.14) / 1.30 (0.89-1.90) / 1.16 (0.87-1.53) / 1.00 (0.85-1.17) / 1.11 (0.80-1.54) |
| Alle: beroerte elk (1345/166) | **.044** | **.043** | 21.6 | 1.23 (0.82-1.84) / 0.97 (0.68-1.37) / 0.89 (0.68-1.17) / **1.23 (1.06-1.43)** / **1.55 (1.16-2.07)** |
| Alle: totale-boog-composiet (1344/440) | **.043** | **.020** | 24.2 | **1.53 (1.07-2.19)** / 1.30 (0.97-1.75) / 1.11 (0.89-1.37) / 1.08 (0.95-1.22) / 1.30 (0.99-1.69) |
| Unilaterale ACP (28 pt) | < 10 events | | | |
| Bilaterale ACP: ziekenhuissterfte (546/92) | .687 | .552 | 28.4 | 0.97 (0.51-1.87) / 0.88 (0.53-1.45) / 0.88 (0.57-1.35) / 0.91 (0.64-1.28) / 0.64 (0.26-1.61) |
| Bilaterale ACP: beroerte (546/68) | .156 | .080 | 21.8 | 1.45 (0.79-2.67) / 0.94 (0.57-1.54) / 0.79 (0.51-1.22) / **1.35 (1.02-1.78)** / 1.66 (0.99-2.76) |
| Bilaterale ACP: composiet (546/174) | .442 | .261 | 24.0 | 1.34 (0.79-2.28) / 1.18 (0.79-1.76) / 1.06 (0.76-1.48) / 1.11 (0.89-1.39) / 1.40 (0.88-2.22) |
| Dissectie: ziekenhuissterfte (1294/199) | .550 | .489 | 25.2 | 1.34 (0.85-2.13) / 1.31 (0.89-1.91) / 1.17 (0.88-1.55) / 0.98 (0.83-1.16) / 1.06 (0.75-1.50) |
| Dissectie: beroerte (1287/159) | .182 | .145 | 21.6 | 1.19 (0.77-1.83) / 0.97 (0.67-1.40) / 0.90 (0.68-1.20) / **1.19 (1.01-1.40)** / **1.43 (1.05-1.96)** |
| Dissectie: composiet (1287/427) | .098 | .051 | 24.0 | **1.48 (1.04-2.11)** / 1.24 (0.92-1.66) / 1.07 (0.86-1.33) / 1.08 (0.95-1.22) / 1.26 (0.96-1.66) |
| Geen dissectie (59 pt): composiet (57/13) | .033 | .013 | - (geen ondersteuning) | alle - |
Unilaterale ACP slechts 28 pt (< 10 events); ACP-zijde bij acuut alleen bij 574 van 1353 ingevuld.

## Studie 3, ACUUT 2018-2024 (1353 pt): DH 386 | LMH 444 | HMH 488 | MH 35
Baseline: leeftijd 63.4 | 62.8 | 64.1 | 65.2, p .245 | vrouw 39.9 | 40.1 | 41.8 | 40.0%, p .935 | ES II 10.1 [5.5-20.0] | 8.8 | 11.2b | 9.2, p .022 | redo 3.9 | 5.0 | 3.9 | 8.6%, p .412 | CABG/klep 7.0 | 7.0 | 8.0 | 8.6%, p .883 | wortel NA | NA | 41.4 | 37.1% (tabelfout) | descendens 6.5 | 5.4 | 12.1ab | 8.6%, p <.001 | hybride/FET 0.8 | 1.4 | 8.8ab | 2.9%, p <.001 | urgent 98.4 | 98.0 | 97.3 | 91.4%, p .093 | dissectie 95.3 | 94.8 | 96.9 | 91.4%, p .176 | stilstandduur 45 | 48 | 43b | 47, p .007 | ECC 277 | 246a | 232ab | 221.5a, p <.001 | klemtijd 152 | 145 | 126ab | 123, p <.001.
Uitkomsten: operatieve sterfte 18.4 | 13.9 | 16.0 | 20.0%, p .317 | ziekenhuis 16.6 | 12.6 | 15.4 | 20.0%, p .322 | 30-dagen 17.7 | 12.8 | 14.9 | 14.3%, p .273 | nierfalen 15.9 | 12.9 | 13.5 | 20.6%, p .382 | beroerte 11.8 | 10.9 | 12.7 | 32.4%abc (11/34), p .011 | beroerte restv. 9.7 | 8.4 | 10.1 | 23.5%, p .058 | beademing 19.1 | 25.2 | 31.5a | 29.4%, p <.001 | bloeding 20.8 | 20.9 | 22.1 | 17.6%, p .913 | GI 4.7 | 2.5 | 3.4 | 6.2%, p .235 | delier 17.6 | 23.4 | 23.4 | 0% (0/6), p .483 | opnameduur 11 | 12 | 11 | 12 d, p .192.
Logistisch operatieve sterfte ongecorrigeerd: per 1 C 0.98 (0.94-1.02) p .348 | >20 vs <=20 0.79 (0.58-1.08) p .145 | LMH 0.71 (0.49-1.04) p .077 | HMH 0.85 (0.59-1.20) p .352 | MH 1.11 (0.46-2.63) p .820 | trend p .567.
Gecorrigeerd: per 1 C 0.97 (0.92-1.02) p .240 | >20 vs <=20 0.76 (0.52-1.12) p .164 | LMH 0.77 (0.50-1.19) p .238 | HMH 0.73 (0.47-1.13) p .160 | MH 1.03 (0.41-2.60) p .953 | trend p .296. Spline 4 knopen: p .391, nl .448, laagste 25.2.
Lange termijn (1339 pt, 303 overleden, mediane FU 2.4 j): RMST 5 j 3.78 | 3.97 | 4.05 | 3.60 j; log-rank p .180. Cox vs DH: LMH 0.83 (0.59-1.17) p .297 | HMH **0.64 (0.43-0.95) p .028** | MH 1.17 (0.59-2.32) p .660.

## Studie 4, ACUUT 2018-2024
30-dagensterfte 17.7 vs 13.9%, p .096 | eenjaars 22.3 vs 17.3%, p .064 | heropname 4.8 (10/210) vs 6.9%, p .328 | nierfalen 15.9 vs 13.5%, p .280 | beroerte 11.8 vs 12.6%, p .762 | stilstandduur 54.0 vs 50.6, p .081 | ECC 295.4 vs 254.0, p <.001 | klemtijd 166.9 vs 144.2, p <.001 | opnameduur 14.6 vs 16.0 d, p .113 | lineair opnameduur: ongecorr +0.04 d/C (p .756); gecorr -0.06 d/C (p .692).

## Studie 1, ACUUT 2013-2024 (1653 pt met stilstand), random intercept gecorrigeerd, spline 4 knopen
| Uitkomst (n/events) | verband p | niet-lineair p | laagste | OR vs 24 C: 18 / 20 / 22 / 26 / 28 |
|---|---|---|---|---|
| Operatieve sterfte (1630/264) | .777 | .644 | 25.2 | 1.17 (0.78-1.75) / 1.20 (0.85-1.68) / 1.13 (0.88-1.45) / 0.98 (0.84-1.13) / 1.04 (0.76-1.42) |
| Hemiarch-composiet (1597/564) | .102 | **.047** | 23.6 | 1.28 (0.94-1.75) / 1.14 (0.87-1.49) / 1.03 (0.85-1.26) / 1.11 (0.99-1.24) / **1.32 (1.03-1.70)** |
| STS-achtige major morbiditeit (1562/799) | **.008** | **.003** | 21.2 | 1.16 (0.88-1.54) / 0.82 (0.65-1.03) / **0.78 (0.65-0.94)** / **1.18 (1.05-1.31)** / 1.22 (0.96-1.56) |
| Beroerte restverschijnselen (1639/168) | .110 | .100 | 21.8 | 1.19 (0.76-1.87) / 0.99 (0.67-1.45) / 0.92 (0.68-1.23) / **1.20 (1.02-1.41)** / **1.48 (1.10-2.00)** |

## Studie 2, ACUUT 2013-2024 (1653 pt)
| Subgroep / uitkomst (n/events) | verband p | niet-lineair p | laagste | OR vs 24 C: 18 / 20 / 22 / 26 / 28 |
|---|---|---|---|---|
| Alle: ziekenhuissterfte (1653/244) | .732 | .526 | 25.0 | 1.09 (0.71-1.68) / 1.18 (0.83-1.67) / 1.13 (0.87-1.47) / 1.00 (0.86-1.16) / 1.10 (0.81-1.50) |
| Alle: beroerte elk (1613/208) | **.020** | **.032** | 21.6 | 1.16 (0.78-1.72) / 0.95 (0.67-1.33) / 0.89 (0.68-1.16) / **1.24 (1.07-1.43)** / **1.58 (1.20-2.07)** |
| Alle: totale-boog-composiet (1619/533) | .087 | **.040** | 23.6 | 1.29 (0.94-1.76) / 1.14 (0.88-1.49) / 1.04 (0.85-1.26) / 1.11 (0.98-1.24) / **1.33 (1.04-1.70)** |
| Unilaterale ACP (28 pt) | < 10 events | | | |
| Bilaterale ACP (546 pt) | identiek aan 2018-2024 (ACP-zijde alleen vanaf 2018 ingevuld) | | | |
| Dissectie: ziekenhuissterfte (1318/203) | .505 | .401 | 25.0 | 1.35 (0.86-2.13) / 1.30 (0.90-1.88) / 1.16 (0.87-1.53) / 0.99 (0.84-1.17) / 1.10 (0.79-1.54) |
| Dissectie: beroerte (1311/162) | .140 | .118 | 21.6 | 1.19 (0.78-1.82) / 0.96 (0.67-1.37) / 0.89 (0.67-1.19) / **1.20 (1.02-1.41)** / **1.46 (1.07-1.99)** |
| Dissectie: composiet (1311/435) | .079 | **.037** | 23.8 | **1.46 (1.04-2.06)** / 1.20 (0.91-1.59) / 1.04 (0.84-1.29) / 1.09 (0.96-1.24) / 1.29 (0.98-1.69) |
| Geen dissectie: ziekenhuissterfte (335/41) | .276 | .728 | 18.0 | 0.37 (0.12-1.10) / 0.54 (0.22-1.36) / 0.77 (0.37-1.59) / 1.12 (0.76-1.67) / - |
| Geen dissectie: beroerte (302/46) | **.039** | .078 | 21.4 | 1.11 (0.45-2.73) / - / 0.78 (0.39-1.55) / **1.57 (1.15-2.16)** / - |
| Geen dissectie: composiet (308/98) | .175 | .621 | 18.0 | 0.73 (0.34-1.55) / 0.75 (0.37-1.52) / 0.83 (0.48-1.41) / **1.33 (1.01-1.76)** / - |

## Studie 3, ACUUT 2013-2024 (1653 pt): DH 459 | LMH 547 | HMH 604 | MH 43
Baseline: leeftijd 63.2 | 63.1 | 63.6 | 65.0, p .692 | vrouw 39.4 | 39.7 | 40.7 | 41.9%, p .964 | ES II 10.5 | 9.4 | 11.8 | 9.2, p .050 | redo 3.5 | 5.3 | 3.5 | 7.0%, p .231 | CABG/klep 6.3 | 6.8 | 7.3 | 9.3%, p .797 | wortel NA | NA | 38.6 | 37.2% (tabelfout) | descendens 6.1 | 5.1 | 11.1ab | 7.0%, p .002 | hybride NA (tabelfout) | 2.3% MH | urgent 98.7 | 98.4 | 97.8 | 93.0%, p .095 | dissectie 80.2 | 78.2 | 81.0 | 76.7%, p .658 | stilstandduur 44 | 47.5 | 44b | 45, p .020 | ECC 272.5 | 247.5a | 235ab | 214a, p <.001 | klemtijd 149 | 145 | 126ab | 117a, p <.001.
Uitkomsten: operatieve sterfte 17.5 | 15.0 | 16.3 | 16.3%, p .765 | ziekenhuis 15.3 | 13.3 | 15.6 | 16.3%, p .718 | 30-dagen 16.8 | 13.7 | 15.0 | 11.6%, p .509 | nierfalen 15.6 | 12.3 | 14.4 | 21.4%, p .248 | beroerte 12.3 | 11.2 | 13.7 | 31.0%abc (13/42), p .003 | beroerte restv. 10.2 | 8.8 | 10.6 | 23.8%b, p .036 | beademing 22.9 | 27.4 | 36.2ab | 33.3%, p <.001 | bloeding 20.0 | 19.6 | 21.9 | 15.8%, p .675 | GI 4.7 | 2.4 | 4.1 | 5.0%, p .167 | delier 17.6 | 23.4 | 23.4 | 0%, p .467 | opnameduur 11 | 12 | 12 | 12 d, p .062.
Logistisch operatieve sterfte ongecorrigeerd: per 1 C 0.99 (0.95-1.03) p .661 | >20 vs <=20 0.88 (0.66-1.17) p .371 | LMH 0.83 (0.59-1.17) p .284 | HMH 0.92 (0.66-1.27) p .596 | MH 0.92 (0.39-2.13) p .839 | trend p .667.
Gecorrigeerd: per 1 C 0.99 (0.94-1.04) p .638 | >20 vs <=20 0.88 (0.61-1.27) p .489 | LMH 0.90 (0.60-1.34) p .594 | HMH 0.85 (0.56-1.29) p .456 | MH 0.92 (0.37-2.27) p .857 | trend p .517. Spline: p .777, nl .644, laagste 25.2.
Lange termijn (1631 pt, 391 overleden, mediane FU 2.8 j): RMST 5 j 3.82 | 3.91 | 3.99 | 3.87; log-rank p .649. Cox vs DH: LMH 0.98 (0.72-1.34) p .915 | HMH 0.75 (0.53-1.08) p .125 | MH 1.00 (0.51-1.96) p .996.

## Studie 4, ACUUT 2013-2024
30-dagensterfte 16.8 vs 14.3%, p .221 | eenjaars 21.1 vs 18.3%, p .265 | heropname 5.8 vs 7.1%, p .522 | nierfalen 15.6 vs 13.7%, p .370 | beroerte 12.3 vs 13.1%, p .706 | stilstandduur 53.4 vs 50.6, p .107 | ECC 290.3 vs 255.4, p <.001 | klemtijd 161.1 vs 143.3, p <.001 | opnameduur 14.5 vs 16.5 d, p .013 | lineair opnameduur: ongecorr +0.11 d/C (p .325); gecorr -0.03 d/C (p .846).

# Studie 1 met GEE (artikel3a_gee_studie1.R; myDRE 02-01-2027). Non-acuut, met stilstand. Spline 4 knopen, Wald; OR vs 24 C bij 18 / 20 / 22 / 26 / 28 C. Interactie temperatuur (per 1 C) x duur (per 10 min), ongecorrigeerd.
## 2018-2024 (957 pt)
| Uitkomst (n/ev) | interactie | GEE ongecorrigeerd | GEE gecorrigeerd |
|---|---|---|---|
| Operatieve sterfte (956/58) | 0.99 (0.95-1.04) p .746 | p .003, nl <.001; 1.53 (0.80-2.91) / 0.58 (0.30-1.15) / **0.51 (0.30-0.87)** / **1.42 (1.12-1.80)** / 1.32 (0.78-2.22) | p <.001, nl <.001; 1.67 (0.92-3.03) / 0.54 (0.28-1.05) / **0.46 (0.26-0.80)** / **1.50 (1.17-1.92)** / 1.38 (0.81-2.34) |
| Hemiarch-composiet (949/176) | 1.00 (0.98-1.02) p .857 | p .209, nl .125; 1.20 / 0.88 / 0.83 / 1.15 (0.93-1.42) / 1.22 (0.83-1.78) | p .052, nl **.028**; 1.29 (0.76-2.17) / 0.85 / 0.78 / 1.19 (0.96-1.47) / 1.26 (0.86-1.85) |
| STS-achtige morbiditeit (951/297) | 1.00 (0.99-1.02) p .941 | p .092, nl .080; 1.15 / 0.88 / 0.84 / 1.13 (0.99-1.29) / **1.18 (1.02-1.36)** | p .057, nl **.033**; 1.18 / 0.85 / 0.80 / **1.16 (1.01-1.32)** / **1.21 (1.03-1.41)** |
| Beroerte restverschijnselen (956/63) | 1.00 (0.99-1.01) p .553 | p .202, nl .593; 0.61 / 0.62 / 0.74 / 1.14 / 1.10 | p .220, nl .625; 0.63 / 0.63 / 0.74 / 1.14 / 1.12 |
## 2013-2024 (1259 pt)
| Uitkomst (n/ev) | interactie | GEE ongecorrigeerd | GEE gecorrigeerd |
|---|---|---|---|
| Operatieve sterfte (1255/82) | 1.00 (0.97-1.04) p .957 | p <.001, nl <.001; 1.09 (0.57-2.09) / **0.57 (0.37-0.88)** / **0.55 (0.41-0.74)** / **1.28 (1.10-1.49)** / 1.12 (0.68-1.84) | p <.001, nl <.001; 1.16 (0.62-2.19) / **0.56 (0.37-0.84)** / **0.53 (0.39-0.72)** / **1.32 (1.12-1.56)** / 1.16 (0.69-1.95) |
| Hemiarch-composiet (1228/232) | 1.00 (0.98-1.02) p .723 | p .168, nl .089; 1.01 / 0.83 / 0.83 / 1.14 / 1.21 | p .069, nl **.032**; 1.07 / 0.82 / 0.80 / 1.16 (0.98-1.38) / 1.24 (0.87-1.78) |
| STS-achtige morbiditeit (1136/382) | 1.00 (0.99-1.01) p .973 | p .131, nl .071; 1.15 / 0.91 / 0.86 / 1.14 (1.00-1.30) / **1.22 (1.02-1.45)** | p .098, nl **.049**; 1.18 / 0.89 / 0.83 / **1.17 (1.02-1.33)** / **1.24 (1.03-1.50)** |
| Beroerte restverschijnselen (1254/81) | 1.00 (0.99-1.01) p .832 | p .067, nl .639; **0.55 (0.33-0.90)** / 0.69 / 0.85 / 1.08 / 1.11 | p .085, nl .695; **0.57 (0.35-0.92)** / 0.70 / 0.85 / 1.08 / 1.11 |
Let op: GEE-SE's (robust, 15 clusters) veel kleiner dan random-intercept-model (zelfde data: operatieve sterfte RI p .015 / .089); met 15 clusters onderschat de sandwich-schatter de SE (geen small-sample-correctie).
