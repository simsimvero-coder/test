# Uitgelezen: artikel3a_ucurves_en_binnen_ziekenhuis.R (myDRE, 01-01-2027)
Alleen patiënten met circulatiestilstand, non-acuut, complete case. Diagnostiek: geen meldingen (alleen package-versiewaarschuwingen).
Volledige getallen in: ucurves_band_model3.csv, binnen_ziekenhuis_deelA.csv, binnen_ziekenhuis_deelB_2018/2013.csv, binnen_ziekenhuis_deelC_2018/2013.csv.

## Deel 1: U-curves (model 3), laagste risico (95%), p verband, p niet-lineair
| Uitkomst | 2018-2024 | 2013-2024 |
|---|---|---|
| Operatieve sterfte | 24.0 (21.4-28.6); .203; .129 (956/58) | 24.8 (18.0-29.0); .340; .298 (1255/82) |
| Ziekenhuissterfte | 24.2 (22.8-28.2); .098; .085 | 24.8 (22.8-28.6); .104; .125 |
| 30-dagensterfte | 23.8 (18.0-28.6); .245; .129 | 24.0 (18.0-29.0); .377; .214 |
| Eenjaarssterfte | 29.0 (18.0-29.0); .452; .535 | 29.0 (18.0-29.0); .554; .756 |
| Major complicatie | 29.0 (18.0-29.0); .928; .746 | 21.0 (18.0-29.0); .974; .887 |
| Nierfalen | 27.8 (18.0-27.8); .045; .089 | 29.0 (18.0-29.0); .559; .906 |
| Beroerte (elk) | 18.0 (18.0-29.0); .734; .893 | 18.0 (18.0-29.0); .975; .924 |
| Beroerte restverschijnselen | 18.0 (18.0-29.0); .435; .612 | 18.0 (18.0-29.0); .493; .459 |
| Beademing >24 u | 23.0 (18.0-29.0); .337; .158 | 23.2 (18.0-29.0); .418; .193 |
| Bloeding/tamponade | 29.0 (23.2-29.0); .099; .588 | 26.2 (22.8-29.0); .105; .258 |
| GI-complicatie | 22.8 (18.0-26.6); .498; .336 | 18.0 (18.0-26.6); .754; .830 |

## Deel 2A: binnen ziekenhuis, OR per 5 C warmer dan eigen ziekenhuisgemiddelde
| Uitkomst | 2018-2024 | 2013-2024 |
|---|---|---|
| Operatieve sterfte | 0.64 (0.36-1.13) p .123; spline .132, nl .218 | 0.68 (0.42-1.10) p .118; .156, .279 |
| Ziekenhuissterfte | 0.55 (0.30-1.03) p .060; spline .039, nl .102 | 0.58 (0.34-0.98) p .044; .050, .193 |
| 30-dagensterfte | 0.67 (0.38-1.19) p .172; .166, .204 | 0.73 (0.45-1.19) p .206; .209, .225 |
| Eenjaarssterfte | 0.69 (0.43-1.11) p .130; .298, .916 | 0.74 (0.49-1.13) p .163; .356, .821 |
| Nierfalen | 0.48 (0.24-0.97) p .041; .105, .807 | 0.71 (0.41-1.25) p .236; .476, .866 |

## Deel 2B: random slope, gepoold OR per 5 C; LR p verschil helling; SD helling per C
| Uitkomst | 2018-2024 | 2013-2024 |
|---|---|---|
| Operatieve sterfte | 0.79 (0.48-1.28) p .332; LR .304; SD niet in beeld | 0.79 (0.51-1.22) p .286; LR .749; SD 0.093 |
| Ziekenhuissterfte | 0.70 (0.41-1.19) p .185; LR .094 | 0.69 (0.43-1.11) p .129; LR .376; SD 0.138 |
| 30-dagensterfte | 0.83 (0.51-1.35) p .456; LR .342 | 0.86 (0.56-1.33) p .502; LR .760; SD 0.092 |
| Eenjaarssterfte | 0.79 (0.52-1.20) p .265; LR .736 | 0.81 (0.55-1.19) p .291; LR .653; SD 0.051 (singulier) |
| Nierfalen | 0.54 (0.28-1.05) p .070; LR .791; SD 0.068 | 0.75 (0.44-1.27) p .286; LR .242; SD 0.108 (singulier) |

## Deel 2C: alle ziekenhuizen samen, operatieve sterfte
2018-2024: <=20 20/269 (7.4%); 20.1-25 18/475 (3.8%); 25.1-30 19/193 (9.8%).
2013-2024: <=20 24/339 (7.1%); 20.1-25 34/671 (5.1%); 25.1-30 23/224 (10.3%).
