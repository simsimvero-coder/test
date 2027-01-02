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
