# Artikel 3a – NIEUWE PRIMAIRE ANALYSE (artikel3a_primair_nieuw.R, run 28-12-2026)

## Opzet
Non-acute boogchirurgie met circulatiestilstand (hercodering duur > 5 min), alle patiënten als individu, complete case.
Model 1 = temperatuur; model 2 = + leeftijd, geslacht, EuroSCORE II, redo; model 3 = model 2 + CABG/klep + random intercept ziekenhuis.
OR per 1 en per 5 °C WARMER. Spline: sterfte 3 knopen, MMM 4 knopen; LR-toetsen.

## Hoofdanalyse 2018–2024 (inclusie 957/1252, 76.4%; nadir ontbreekt 270, ES II 28; duur bekend 922)

### 1. Temperatuur en operatieve sterfte (956 pt, 58 events)
| Model | OR per 1 °C warmer | per 5 °C | Spline verband / nl | Laagste (95% int.) | Risico 18/20/22/24/26/28/30 |
|---|---|---|---|---|---|
| 1 | 1.00 (0.93-1.08) p .916 | 1.02 (0.70-1.50) | .265 / .104 | 23.0 (18.0-28.6) | 7.6/6.0/5.1/5.1/5.8/7.0/8.5* |
| 2 | 1.01 (0.93-1.09) p .891 | 1.03 (0.69-1.53) | .184 / .066 | 23.0 (18.0-28.6) | 7.9/6.0/5.0/5.0/5.8/7.1/8.8* |
| 3 | 0.95 (0.86-1.05) p .337 | 0.77 (0.46-1.30) | .164 / .104 | 24.0 (21.2-28.6) | 9.6/6.8/5.2/4.7/5.0/5.6/6.3* |
Model 3 gesplitst: binnen ziekenhuis OR per 5 °C warmer 0.63 (0.36-1.12) p .116 | tussen ziekenhuizen 1.97 (0.72-5.39) p .184.

### 1. Temperatuur en MMM (946 pt, 320 events)
| Model | OR per 1 °C | per 5 °C | Spline verband / nl | Laagste | Risico 18/20/22/24/26/28/30 |
|---|---|---|---|---|---|
| 1 | 1.02 (0.98-1.06) p .313 | 1.10 (0.91-1.34) | .108 / .080 | 21.4 (18.8-24.2) | 36.9/30.4/29.1/32.8/36.5/38.9/41.1* |
| 2 | 1.02 (0.98-1.06) p .272 | 1.12 (0.92-1.36) | **.035 / .025** | 21.4 (20.4-23.0) | 37.8/29.7/28.1/32.9/37.1/39.4/41.5* |
| 3 | 0.98 (0.93-1.04) p .456 | 0.90 (0.68-1.19) | .052 / **.028** | 22.0 (21.2-29.0) | 43.9/34.2/30.3/32.2/34.6/36.4/38.2* |
Model 3 gesplitst: binnen 0.77 (0.59-1.02) p .070 | tussen **1.78 (1.31-2.43) p <.001**.

### 2. Diep vs matig vs mild (model 3)
- Operatieve sterfte: matig 36/650 (5.5%), diep 20/269 (7.4%), mild 2/30 (6.7%); **diep vs matig 2.17 (1.05-4.48) p .037**; mild vs matig 0.91 (0.19-4.42) p .908.
- MMM: matig 210/642 (32.7%), diep 91/268 (34.0%), mild 17/29 (58.6%); diep vs matig 1.47 (0.99-2.16) p .055; **mild vs matig 2.42 (1.08-5.43) p .033**.

### 3. Temperatuur × duur (continu)
- Operatieve sterfte (921/53): interactie OR per 1 °C × 10 min 0.99 (0.96-1.02) p .503; duur bij 24 °C OR per 10 min 1.07 (0.94-1.21) p .285; OR per 5 °C warmer bij 15/30/45/60 min 1.09/1.01/0.94/0.87 (alle n.s.); risico 20/24/28 °C: 15 min 4.1/4.3/4.6, 30 min 4.7/4.8/4.8, 45 min 5.5/5.2/5.0, 60 min 6.4/5.8/5.2.
- MMM (911/301): interactie 1.00 (0.98-1.02) p .907; **duur OR per 10 min 1.13 (1.06-1.22) p <.001**; OR per 5 °C 0.97/0.98/0.99/1.00; risico 15 min 27.1/26.7/26.3 … 60 min 38.5/38.4/38.4.

### 4. Geïsoleerd vs met CABG/klep
- Operatieve sterfte: interactie ratio OR per 5 °C 2.05 (0.76-5.50) p .155. Geïsoleerd (805/43): OR per 5 °C 0.68 (0.39-1.18) p .171; matig 23/542 (4.2%), diep 18/232 (7.8%), mild 2/25; **diep vs matig 2.91 (1.31-6.47) p .009**. Met CABG/klep (151/15): OR per 5 °C 1.61 (0.69-3.75) p .273; matig 13/108 (12.0%), diep 2/37 (5.4%); diep vs matig 0.46 (0.10-2.20) p .331.
- MMM: interactie 1.37 (0.77-2.41) p .282. Geïsoleerd (797/256): OR per 5 °C 0.87 p .362; diep vs matig 1.51 (0.99-2.31) p .056; **mild vs matig 2.60 (1.08-6.28) p .033**. Met CABG/klep (149/64): OR per 5 °C 1.44 p .179; diep vs matig 0.85 p .686.

### 5. Duur stilstand en complicaties (OR per 10 min langer; + temperatuur + model 3)
Operatieve sterfte 1.10 (0.99-1.22) p .077 | **MMM 1.13 (1.07-1.20) p <.001** | **nierfalen 1.15 (1.04-1.27) p .008** | beroerte elk 1.06 (0.97-1.16) p .199 | beroerte restverschijnselen 1.09 (0.99-1.21) p .083 | **beademing 1.23 (1.12-1.35) p <.001 (nl <.001)** | **bloeding/tamponade 1.12 (1.05-1.20) p <.001** | GI 1.03 p .701.

## Gevoeligheidsanalyse 2013–2024 (inclusie 1259/2054, 61.3%; nadir ontbreekt 734, ES II 395; duur bekend 1188)

### 1. Operatieve sterfte (1255 pt, 82 events)
| Model | OR per 1 °C | per 5 °C | Spline | Laagste | Risico 18/20/22/24/26/28/30 |
|---|---|---|---|---|---|
| 1 | 1.02 (0.96-1.09) p .543 | 1.11 (0.80-1.54) | .566 / .379 | 22.2 (18.0-29.0) | 6.7/6.2/6.0/6.2/6.8/7.8/8.8* |
| 2 | 1.02 (0.95-1.09) p .535 | 1.11 (0.79-1.57) | .470 / .288 | 22.4 (18.0-29.0) | 6.9/6.2/5.9/6.1/6.8/7.9/9.1* |
| 3 | 0.95 (0.86-1.04) p .255 | 0.76 (0.48-1.22) | .250 / .231 | 24.8 (18.4-29.0) | 9.1/7.0/5.7/5.1/5.2/5.4/5.6* |
Model 3 gesplitst: binnen 0.66 (0.40-1.08) p .095 | tussen 2.14 (0.75-6.13) p .156.

### 1. MMM (1136 pt, 417 events)
| Model | OR per 1 °C | per 5 °C | Spline | Laagste | Risico |
|---|---|---|---|---|---|
| 1 | 1.02 (0.98-1.05) p .333 | 1.09 (0.91-1.31) | .099 / .070 | 21.6 (18.0-24.2) | 39.6/33.8/32.2/35.7/39.2/41.8/44.2* |
| 2 | 1.02 (0.98-1.06) p .294 | 1.10 (0.92-1.33) | **.037 / .025** | 21.6 (20.6-23.4) | 40.2/33.3/31.4/35.6/39.7/42.3/44.7* |
| 3 | 0.98 (0.93-1.03) p .400 | 0.90 (0.71-1.15) | **.048 / .028** | 22.6 (21.4-29.0) | 46.1/38.2/34.0/34.4/36.3/38.6/40.9* |
Model 3 gesplitst: binnen 0.82 (0.64-1.05) p .122 | tussen **1.78 (1.05-2.99) p .031**.

### 2. Klassen (model 3)
Operatieve sterfte: diep 24/339 (7.1%), matig 56/876 (6.4%), mild 2/33; **diep vs matig 2.01 (1.05-3.85) p .036**; mild 0.81 p .790.
MMM: matig 287/800 (35.9%), diep 109/298 (36.6%), mild 19/31 (61.3%); diep vs matig 1.38 (0.97-1.96) p .072; **mild vs matig 2.44 (1.12-5.34) p .025**.

### 3. Temperatuur × duur
Operatieve sterfte (1184/72): interactie 1.00 (0.97-1.03) p .905; duur 1.11 (1.00-1.24) p .058; OR per 5 °C 0.94/0.93/0.92/0.91.
MMM (1086/388): interactie 1.00 p .972; **duur 1.11 (1.04-1.18) p .002**.

### 4. Geïsoleerd vs CABG/klep
Operatieve sterfte: interactie **2.30 (1.00-5.28) p .050**. Geïsoleerd (1051/56): OR per 5 °C 0.60 (0.36-1.01) p .054; diep 20/289 (6.9%), matig 34/728 (4.7%); **diep vs matig 2.60 (1.26-5.38) p .010**. Met CABG/klep (204/26): OR per 5 °C 2.06 (0.84-5.07) p .114; diep vs matig 0.52 p .344.
MMM: interactie 1.08 p .776; geïsoleerd diep vs matig 1.37 p .101, **mild vs matig 2.63 (1.13-6.14) p .025**; met CABG/klep diep vs matig 1.01.

### 5. Duur en complicaties
**Operatieve sterfte 1.12 (1.03-1.22) p .017** | **MMM 1.11 p <.001** | **nierfalen 1.15 (1.05-1.26) p .003** | **beroerte 1.10 (1.01-1.19) p .024** | **beroerte restverschijnselen 1.12 (1.03-1.23) p .010** | **beademing 1.20 (1.11-1.29) p <.001 (nl .002)** | **bloeding 1.10 (1.03-1.17) p .006** | GI 1.00 p .993.
