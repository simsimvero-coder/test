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
