# Artikel 3a: alle resultaten, met analyse en correctie per resultaat (stand 02-01-2027)

Alle getallen komen uit de uitgelezen myDRE-output in deze map (bron tussen haakjes). Notatie: OR (95%-BI) p; **vet** = p < .05.
Tenzij anders vermeld: non-acute boogchirurgie, **alleen patiënten mét circulatiestilstand** (stilstand "nee" + duur > 5 min = "ja"),
complete case, geïsoleerd + gelijktijdige CABG/klep samen. Hoofdanalyse 2018–2024, gevoeligheid 2013–2024.

---

## 0. Definities en correctiesets

**Populatie en inclusie**
- Met stilstand: 2018–2024 957 van 1252 (76,4%; nadir ontbrak 270, EuroSCORE II 28; duur bekend 922); 2013–2024 1259 van 2054 (61,3%; duur bekend 1188).
- Met + zonder stilstand: 2018–2024 1054 van 1387 (957 met, 97 zonder); 2013–2024 1393 van 2253 (1259 met, 134 zonder).

**Uitkomsten:** operatieve sterfte (ziekenhuis óf 30 dagen), ziekenhuissterfte, 30-dagensterfte, eenjaarssterfte (operaties t/m 2023), nierfalen,
beroerte (elk; met restverschijnselen), GI-complicatie (codes 1/10/90), beademing > 24 u, re-interventie bloeding/tamponade (30 d), delier (vanaf 2022),
major complicatie = nierfalen óf beroerte óf GI.

**Correctiesets (hoe de resultaten hieronder zijn gecorrigeerd)**

| Naam | Correctie | Gebruikt in |
|---|---|---|
| Model 1 | geen | primair |
| Model 2 | leeftijd, geslacht, EuroSCORE II (logit), redo | primair |
| **Model 3 (primair)** | Model 2 + random intercept ziekenhuis | primair, U-curves, duur deel 1 (+ temperatuur), replicaties |
| Model 3A / 3B | model 3 bij bekende duur, zonder (3A) / met (3B) duur (spline) | primair |
| M1 | geen | vergelijkingen |
| M2 | EuroSCORE II | vergelijkingen |
| M3 | leeftijd, geslacht, EuroSCORE II | vergelijkingen |
| M4 | M3 + redo | vergelijkingen |
| M4+RI | M4 + random intercept ziekenhuis | vergelijkingen |
| M5 | M4 + ziekenhuis als vast effect | vergelijkingen |
| M6 | M3 + ziekenhuis vast | vergelijkingen |
| M7 | M3 + operatiejaar | vergelijkingen |
| M8 | M7 + ziekenhuis vast | vergelijkingen |
| "+duur" | elk M-model + duur stilstand per 10 min | vergelijkingen |
| Analyseplan-duur | leeftijd, geslacht, EuroSCORE II + temperatuur (spline) + RI of ziekenhuis vast (FE) | duur deel 2, LR-controle, risico per duur |
| GEE | als model 2, logistisch met cluster-robuuste SE per ziekenhuis | replicatie studie 1 |

Gelijktijdige CABG/klep is **nooit** correctiefactor (verzoek auteur). Type ingreep (wortel/descendens/hybride) is nergens als correctie gebruikt.

---

## 1. Temperatuur continu: primaire analyse (model 3; spline 3 knopen 18/23/27 °C) (uitgelezen_primair_nieuw_v3)

**2018–2024** (OR per 5 °C warmer; laagste risico uit spline, 95%-interval uit 1000 trekkingen)

| Uitkomst (n/ev) | M1 OR/5 °C | M3 OR/5 °C | Spline p verband / niet-lineair | Laagste risico | Risico 18/20/22/24/26/28 °C | Binnen zh OR/5 °C | Tussen zh OR/5 °C |
|---|---|---|---|---|---|---|---|
| Operatieve sterfte (956/58) | 1,02 | 0,79 (0,48–1,28) | .203 / .129 | 24,0 (20,0–28,6) | 9,3/6,7/5,2/4,7/5,0/5,6% | 0,64 (0,36–1,13) .123 | 1,99 (0,75–5,28) .169 |
| Ziekenhuissterfte (957/50) | 1,01 | 0,70 (0,41–1,19) | .098 / .085 | 24,2 (22,8–28,2) | 9,3/6,1/4,4/3,8/4,0/4,5 | 0,55 (0,30–1,03) .060 | 2,23 .144 |
| 30-dagensterfte (956/56) | 1,04 | 0,83 | .245 / .129 | 23,8 | 8,8/6,4/5,1/4,7/5,0/5,7 | 0,67 .172 | 1,97 .146 |
| Eenjaarssterfte (834/88) | 0,97 | 0,79 | .452 / .535 | 29,0 (rand) | 13,1/11,1/9,7/8,9/8,6/8,4 | 0,69 .120 | 1,56 .352 |
| Major complicatie (950/148) | 1,09 | 0,96 | .928 / .746 | 29,0 (rand) | 14,6–15,1 | 0,86 .426 | 1,98 .111 |
| Nierfalen (955/58) | 0,82 | 0,54 (0,28–1,05) | **.045** / .089 | 27,8 (rand) | 4,3/4,8/4,7/3,5/2,0/1,0 | **0,48 (0,24–0,97) .041** | 1,90 .524 |
| Beroerte (956/87) | 1,18 | 1,16 | .734 / .893 | 18,0 (rand) | 7,8→10,3 | 0,87 .542 | **1,72 (1,05–2,83) .032** |
| Beroerte restverschijnselen (956/63) | 1,34 | 1,33 | .435 / .612 | 18,0 (rand) | 4,5→8,2 | 0,93 .785 | **2,18 (1,22–3,89) .008** |
| Beademing > 24 u (955/115) | **1,67 (1,28–2,19)**; M2 **1,76** | 1,09 | .337 / .158 | 23,0 | 12,1/10,1/8,9/8,8/9,8/11,3 | 0,98 .929 | **5,04 (1,56–16,26) .007** |
| Bloeding (952/138) | **0,76 .042** | **0,73 (0,55–0,98)** | .099 / .588 | 29,0 (rand) | 19,4→11,6 | **0,59 (0,40–0,87) .008** | 0,98 .913 |
| GI (949/20) | 1,23 | 1,25 | .498 / .336 | 22,8 | 1,7–2,8 | 1,34 .441 | 1,09 .869 |

- Model 3A/3B (duur bekend; 3B + duur): operatieve sterfte 3A 0,89, laagste 23,4 °C; 3B 0,95, laagste 23,2 °C. Ziekenhuissterfte 3A niet-lineair **p .034** (laagste 23,6 °C), 3B **p .045** (23,4 °C). Bloeding 3A 0,75 .069, 3B 0,83 .201.
- **Binnen/tussen ziekenhuis** = model 3 met afwijking van het eigen ziekenhuisgemiddelde (binnen) en het ziekenhuisgemiddelde (tussen).

**2013–2024** (model 3)
- Operatieve sterfte 0,79 (0,51–1,22) .286; spline .340/.298; laagste 24,8 °C (18,0–29,0); risico 8,6/6,9/5,7/5,2/5,2/5,4%.
- Ziekenhuissterfte 0,69 .129; laagste 24,8 (22,8–28,6); binnen **0,58 (0,34–0,98) .044**.
- Bloeding 0,76 .073; binnen **0,69 (0,49–0,97) .034**.
- Tussen ziekenhuizen: beroerte **1,84 (1,00–3,38) .050**; beroerte restv. **2,22 (1,28–3,83) .004**; beademing **4,11 (1,52–11,12) .005** (M1 beademing **1,62**, M2 **1,67**).
- Overige uitkomsten niet significant.

## 2. Diep (≤20) vs matig (20,1–28) vs mild (>28 °C) (primair, model 3; 3A; 3B)

**2018–2024:** operatieve sterfte diep 7,4% vs matig 5,5%: **2,06 (1,02–4,17) .045**; 3A 1,96 .075; 3B (+duur) 1,79 .133. Ziekenhuissterfte **2,14 (1,00–4,58) .050**; 30-dagen 1,98 .059; eenjaars 1,64 .105; nierfalen 1,88 .105; bloeding 1,44 .069; beroerte 0,67 .158; beademing 1,27 .461; GI 1,22. Mild vs matig n.s. (n 28–30), behalve GI in 3B **5,12 (1,04–25,18) .045**.

**2013–2024:** operatieve sterfte 1,86 (0,99–3,48) .053; ziekenhuissterfte **2,03 (1,03–4,01) .042**; nierfalen **2,12 (1,09–4,12) .027** (3B 1,56 .226); bloeding 1,47 .070; overige n.s.

## 3. Interacties in de primaire analyse

- **Temperatuur × duur** (model 3): operatieve sterfte p .544 (2018–24), .927 (2013–24); major complicatie p .545 / .436.
- **Geïsoleerd vs CABG/klep** (model 2 + RI, gestratificeerd): geïsoleerd diep vs matig **2,91 (1,33–6,36) .008** (2018–24) en **2,60 (1,28–5,30) .008** (2013–24); met CABG/klep 0,46 / 0,52 n.s.; interactie .155 / **.049**. Geïsoleerd OR/5 °C 0,68 .159 / **0,60 (0,36–1,00) .048**.

## 4. Duur stilstand, OR per 10 min (primair sectie 5: model 3 + temperatuur)

| Uitkomst | 2018–2024 | 2013–2024 |
|---|---|---|
| Operatieve sterfte | 1,09 (0,98–1,21) .096 | **1,11 (1,01–1,21) .023** |
| Major complicatie | **1,09 (1,02–1,17) .015** | **1,11 (1,04–1,18) .002** |
| Nierfalen | **1,14 (1,03–1,26) .012** | **1,14 (1,04–1,24) .006** |
| Beroerte | 1,06 .219 | **1,09 (1,01–1,18) .026** |
| Beroerte restv. | 1,09 .096 | **1,12 (1,03–1,23) .012** |
| Beademing | **1,23 (1,12–1,34) <.001** (nl <.001) | **1,19 (1,11–1,28) <.001** |
| Bloeding | **1,12 (1,05–1,20) <.001** | **1,10 (1,03–1,17) .005** |
| GI | 1,03 .687 | 1,00 .986 |

---

## 5. Temperatuurgroepen en stilstand (vergelijkingen M1–M8, ± duur) (uitgelezen_vergelijkingen_alles_M1M8 / _duur)

**5a. Binnen stilstand ≤20 / 20,1–25 / 25,1–30 °C.** Ruwe operatieve sterfte 7,4 / 3,8 / 9,8% (2018–24); 7,1 / 5,1 / 10,3% (2013–24).

20–25 vs ≤20 °C, operatieve sterfte:
- 2018–24: M1–M4 **0,45–0,49 (p .019–.033)**; M4+RI **0,39 .013**; M5/M6/M8 **≈0,35 .012**; met duur en centrum vast **≈0,38 .033**.
- 2013–24: M4+RI **0,49 .028**; M5/M6/M8 **0,41 .013**; met duur en centrum vast **0,41–0,42 .026–.029**.

25–30 vs 20–25 °C, operatieve sterfte:
- 2018–24: M1–M4 **2,77–2,93 .002–.003**; RI **2,63 .018**; M5/M6/M8 1,9–2,0 n.s. (.17–.19); + duur M1–M4 **3,7–3,9 <.001**; + duur RI **3,48 .003**; + duur centrum vast 2,5 .07.
- 2013–24: M1–M4 **2,12–2,15**; RI 1,64 .132; M5/M6/M8 1,39–1,50 n.s.; + duur M1–M4 **2,8–2,9**; + duur RI **2,06 .039**; + duur centrum vast 1,7 .15.

25–30 vs ≤20 °C: niet significant in alle modellen.
- Nierfalen: 20–25 vs ≤20 (2013–24, RI/M5/M6/M8) **≈0,45–0,49 p < .04**; 25–30 vs ≤20 (2018–24, RI/M5/M6/M8) **0,19–0,29 p ≤ .04**; met duur n.s.
- **Delier** (202 pt, vanaf 2022): 20–25 vs ≤20 **0,07–0,31, p ≤ .03 in alle modellen**, ook met duur; ruw 25,0 / 9,3 / 9,5%.
- Beroerte en GI n.s.; bloeding grensgeval lager bij warmer.

**5b. Stilstandgroepen vs geen stilstand.** Nierfalen 2018–24 (RI/M5/M6/M8): ≤20 **10,9–16,1**, 20–25 **6,1–8,0** (zeer brede BI; 2 events zonder stilstand). Beroerte 20–25 vs geen stilstand 2013–24 (M5/M6/M8) **≈2,85 .02**. "+duur" hier niet interpreteerbaar (extrapolatie naar duur 0).

**5c. Met vs zonder stilstand:** sterfte gelijk (6,1 vs 7,3% en 6,5 vs 6,8%). Beroerte hoger met stilstand alleen met centrum vast: 2013–24 **≈2,65 .03**, 2018–24 **≈3,1–3,2 .04**. Nierfalen 2018–24 M6 **4,70 .049**.

**5d. Zonder stilstand én > 30 °C vs rest:** geen enkele uitkomst significant (operatieve sterfte M4 1,72 .323 / 1,28 .647; beroerte 4,3 vs 8,8% en 3,5 vs 8,9%, beste p M5 .072). Andere ingreep (descendens 25–30 vs 13%, ascendens 70–76 vs 93%, kortere ECC): geen geschikte vergelijkingsgroep. Met stilstand > 30 °C: 19–21 pt, operatieve sterfte 1/19–1/21 (niet toetsbaar).

## 6. Drempels > X vs ≤ X (17–30 °C; M1–M8 ± duur) (uitgelezen_vergelijkingen_alles)

- > 25 °C, operatieve sterfte 2018–24: M1–M4/M7 **≈1,9–2,0 .02**; RI 1,78 .107; M5/M6/M8 ≈1,35 .45.
- > 20 °C 2018–24, centrum vast **≈0,40 .02**.
- Met duur: > 23 / 24 / 25 / 26 °C zonder centrumcorrectie **≈1,7–3,0 significant**; > 25 °C RI + duur **2,3–2,5 p .01–.04**; met centrum vast 1,0–1,9 n.s.
- 18–22 °C en 27–30 °C n.s. (drempels overlappen; groep > 27 °C bevat de kleine groep > 28 °C).
- Nierfalen met duur + centrum (2018–24) lager bij > 25/26/27 °C **0,15–0,36**. Delier en bloeding consequent lager bij > 19–23 °C.

## 7. Per graad (beschrijvend, ruw) (uitgelezen_per_graad)

Operatieve sterfte met stilstand 2018–24: ≤17 °C 21,4% (n 14); 17–20 °C 5,7–7,1%; **20–23 °C 1,3–3,4%**; 23–25 °C 4,8–5,8%; **25–27 °C 10,6–12,7%**; 27–28 °C 7,0%; > 28 °C 0–14% (n 7–19). 2013–24: 20–23 °C 2,4–4,8%; 25–28 °C 9,0–12,8%.
Type ingreep 20–25 vs 25–28 °C: meer wortel (p < .001), aortaklep (p ≤ .003), hybride (p ≤ .003); minder redo (p .02–.04); niet verschillend: CABG/klep, urgentie, EuroSCORE II, endocarditis.

## 8. Wie kreeg welke temperatuur (lineair multilevel; alle kenmerken tegelijk) (uitgelezen_wie_welke_temp)

- Geen verband: leeftijd, geslacht, EuroSCORE II, redo, urgentie, CABG/klep, wortel, overige hartchirurgie, endocarditis.
- Descendens **−0,94 °C (p < .001)** / **−1,25 °C**; kans ≤ 20 °C **OR 2,17 / 2,29**. Hybride **+1,58 / +1,59 °C**. Operatiejaar **+0,08 / +0,11 °C per jaar**. Urgent, kans > 25 °C **OR 1,97 .020** (2018–24). (2013–24 / 2018–24)
- ICC ziekenhuis 0,30–0,37; ziekenhuisgemiddelden 19,7–26,8 °C; R² kenmerken 0,06–0,07, + ziekenhuis 0,44–0,46.

---

## 9. U-curves met 95%-band (model 3) (uitgelezen_ucurves_binnen_ziekenhuis)

Laagste risico (95%); p verband; p niet-lineair — 2018–24 | 2013–24:
- Operatieve sterfte 24,0 (21,4–28,6); .203; .129 | 24,8 (18,0–29,0); .340; .298
- Ziekenhuissterfte 24,2 (22,8–28,2); .098; .085 | 24,8 (22,8–28,6); .104; .125
- 30-dagensterfte 23,8; .245; .129 | 24,0; .377; .214
- Eenjaarssterfte 29,0 (rand); .452 | 29,0; .554
- Nierfalen 27,8; **.045**; .089 | 29,0; .559
- Beademing 23,0; .337 | 23,2; .418. Bloeding 29,0; .099 | 26,2; .105. Beroerte(n), major, GI: geen verband.
(Het interval voor operatieve sterfte verschilt licht van de primaire run (20,0–28,6) door andere trekkingen.)

## 10. Binnen ziekenhuizen (uitgelezen_ucurves_binnen_ziekenhuis)

**A. Gepoold binnen-ziekenhuisverband** (afwijking eigen gemiddelde + ziekenhuisgemiddelde + model-3-covariaten + RI), OR per 5 °C warmer dan eigen gemiddelde:
- 2018–24: operatieve sterfte 0,64 (0,36–1,13) .123; ziekenhuissterfte 0,55 (0,30–1,03) .060 (spline **.039**); 30-dagen 0,67 .172; eenjaars 0,69 .130; nierfalen **0,48 (0,24–0,97) .041**.
- 2013–24: operatieve sterfte 0,68 .118; ziekenhuissterfte **0,58 (0,34–0,98) .044**; 30-dagen 0,73 .206; eenjaars 0,74 .163; nierfalen 0,71 .236.
- Kouder dan gebruikelijk: meer sterfte (bijv. OR 2,54 bij 5,5 °C kouder, 2018–24); warmer dan gebruikelijk: OR ≈ 0,95–1,08 (geen extra risico).

**B. Random slope:** gepoold operatieve sterfte 0,79 (0,48–1,28) .332 / 0,79 (0,51–1,22) .286; verschil in helling tussen ziekenhuizen LR p .304 / .749. 12 resp. 13 van 15 ziekenhuizen OR < 1; geen ziekenhuis afzonderlijk significant behalve 2018–24 code L 0,36 (0,14–0,94).

**C. Geobserveerd per groep (alle ziekenhuizen):** ≤20 / 20,1–25 / 25,1–30 °C: 7,4 / 3,8 / 9,8% (2018–24); 7,1 / 5,1 / 10,3% (2013–24). Hoge sterfte > 25 °C vooral uit twee ziekenhuizen die vaak warm koelen (J, K); J ook hoog bij 20–25 °C.

---

## 11. Duur stilstand en complicaties, algemeen en per temperatuur (deel 1: model 3 + temperatuur; alleen duur bekend) (uitgelezen_duur_en_temperatuur, deel 1)

**2018–24 (922 pt; duur mediaan 35 min, IQR 22–52):** OR per 10 min: operatieve sterfte 1,09 .096; ziekenhuissterfte **1,14 .018**; 30-dagen 1,10 .070; eenjaars **1,15 <.001**; major **1,09 .015**; nierfalen **1,14 .012**; beroerte 1,06 .219; beroerte restv. 1,09 .096; beademing **1,23 <.001** (nl <.001); bloeding **1,12 <.001**; GI 1,03; delier 1,02.
"Vanaf" (beschrijvend, ondergrens OR vs 20 min > 1): beademing/bloeding/major 25 min; nierfalen 70 min; eenjaarssterfte 75 min. Groepen vs ≤20 min: beademing 31–40 **2,81**, 41–50 **5,01**, 51–60 **5,47**, >60 **6,81**; bloeding 21–30 **3,06** … >60 **3,78**; major 41–50 **3,03**, >60 **2,36**; beroerte restv. 21–30 **3,36**, 41–50 **4,24**, >60 **3,64**.

**2013–24 (1188 pt):** operatieve sterfte **1,11 .023**; ziekenhuis **1,16 .002**; 30-dagen **1,11 .032**; eenjaars **1,16 <.001**; major **1,11 .002**; nierfalen **1,14 .006**; beroerte **1,09 .026**; restv. **1,12 .012**; beademing **1,19 <.001**; bloeding **1,10 .005**; GI 1,00.

**Per temperatuurcategorie (≤20 / 20,1–25 / 25,1–30 °C; model 2 + RI binnen categorie):** interactie duur (spline) × categorie: 2018–24 alle n.s. (p .13–.93); 2013–24 n.s. behalve **beroerte restv. .029** en **beademing .025**. Voorbeelden 20,1–25 °C: beademing 1,27 / 1,24 per 10 min; nierfalen 1,19 / 1,20; major 1,12 / 1,14.

## 12. Duur × temperatuur volgens analyseplan (leeftijd, geslacht, EuroSCORE II + temperatuur spline; RI primair, FE gevoeligheid, subset ziekenhuizen met ≥ 10 pt in ≥ 2 categorieën) (uitgelezen_duur_en_temperatuur, deel 2)

**Variatie binnen ziekenhuizen:** temperatuur 54% (2018–24) / 57% (2013–24) binnen ziekenhuis; duur 91% / 94%; correlatie temperatuur–duur binnen ziekenhuis r −0,20 / −0,22; subset 8 zh (753 pt) / 10 zh (1020 pt).

**Model A (duur lineair, OR per 10 min; RI | FE):**
- 2018–24: operatieve sterfte 1,09 .085 | 1,10 .057; ziekenhuis **1,14 .013 | 1,16 .008**; 30-dagen 1,10 .057 | **1,12 .035**; eenjaars **1,14 .002**; major **1,11 .004**; nierfalen **1,15 .006**; beroerte 1,07 .148; restv. 1,09 .077; beademing **1,23 <.001 | 1,25**; bloeding **1,10 .003**; GI 1,06; delier 1,01.
- 2013–24: operatieve sterfte **1,11 .019 | 1,12 .017**; ziekenhuis **1,16 .002**; 30-dagen **1,11 .025**; eenjaars **1,15 <.001**; major **1,12 <.001**; nierfalen **1,14 .004**; beroerte **1,10 .023**; restv. **1,12 .012**; beademing **1,19 <.001**; bloeding **1,08 .014**; GI 1,02; delier 1,01.

**Model B (duur spline):** significant niet-lineair alleen beademing (p <.001 / .001–.002), delier en GI (weinig events). Lokale OR: complicaties grootste effect bij 20–40 min (beademing 2,12→1,01; major 1,38→1,01); sterfte pas vanaf ~50 min (lokaal 1,10–1,26). Geen drempel.

**Model C (duur × temperatuur, interactie-p):** zie §14 (tabel). OR per 10 min bij 18→28 °C: sterfte vlak (~1,1–1,2); major en nierfalen omgekeerde U (18 °C ≈ 1,00; 22–24 °C 1,20–1,30; 28 °C 1,02–1,09); beademing stijgend (1,10 → 1,30–1,35); bloeding dalend (1,13 → 1,04–1,10).

## 13. Absoluut gestandaardiseerd risico per duur (duur spline + temperatuur spline + leeftijd, geslacht, EuroSCORE II + RI) (risico_per_duur.csv)

Van 15 → 60 min (2018–24 | 2013–24): beademing 2,4 → 16,6% | 4,1 → 17,9% (plateau ~18–19%); major 8,3 → 18,5 | 9,1 → 17,5%; bloeding 9,2 → 17,7 | 10,8 → 16,4%; nierfalen 2,0 → ~4 (5,8 bij 90) | 2,4 → 4,8 (6,4 bij 90); beroerte 5,9 → 10,8 | 5,8 → 10,3 (p .16 / .059); eenjaarssterfte ~7,7 tot 40 min → 15,2 bij 90 | 7,0 → 15,1; operatieve sterfte vlak ~4,5–5,4 tot ~50 min, 7,0 bij 80 (2018–24, n.s. p .112) | 8,7 bij 90 (2013–24, **p .023**).

## 14. LR-controle interactie duur × temperatuur (zelfde patiënten, covariaten, centrumstructuur; hoofdeffecten vs interactie) (uitgelezen_duur_en_temperatuur)

p-waarden — spline RI / FE / subset | lineair RI / FE / subset:

| Uitkomst | 2018–2024 | 2013–2024 |
|---|---|---|
| Operatieve sterfte | .944 / .983 / .986 \| .552 / .699 / .937 | .885 / .905 / .735 \| .932 / .977 / .879 |
| Ziekenhuissterfte | .912 / .942 / .997 \| .453 / .560 / .871 | .821 / .848 / .653 \| .751 / .818 / .955 |
| 30-dagensterfte | .860 / .931 / .962 \| .410 / .562 / .775 | .975 / .997 / .954 \| .655 / .753 / .839 |
| Eenjaarssterfte | .407 / .445 / .924 \| .137 / .179 / .673 | .647 / .690 / .600 \| .352 / .389 / .624 |
| Major complicatie | .130 / .127 / **.009** \| .471 / .433 / .261 | **.043 / .036 / .009** \| .387 / .341 / .239 |
| Nierfalen | .161 / .098 / **.030** \| .307 / .266 / .237 | **.025 / .015 / .006** \| .632 / .608 / .526 |
| Beroerte | .351 / .365 / .123 \| .852 / .960 / .798 | .248 / .252 / .151 \| .803 / .745 / .647 |
| Beroerte restv. | .663 / .758 / .363 \| .806 / .981 / .909 | .581 / .618 / .375 \| .898 / .767 / .728 |
| Beademing | .297 / .244 / .412 \| .167 / .131 / .392 | .298 / .222 / .382 \| .166 / .125 / .229 |
| Bloeding | .842 / .925 / .336 \| .675 / .732 / .217 | .648 / .607 / .435 \| .374 / .330 / .149 |
| GI | .213 / .168 / .204 \| .088 / .069 / .091 | .222 / .068 / .151 \| .079 / **.022** / .052 |
| Delier | .288 / .135 / .706 \| .247 / **.032** / .424 | zelfde (alleen ≥ 2022) |

Conclusie: geen interactie voor sterfte; voor major complicatie en nierfalen alleen met spline-temperatuur (omgekeerde U), niet lineair → afhankelijk van modelvorm, exploratief (post hoc; subset niet vooraf in protocol).

---

## 15. Replicatie van vier gepubliceerde studies (onze correctie: leeftijd, geslacht, EuroSCORE II, redo + ziekenhuis; alleen met stilstand; spline 4 knopen) (uitgelezen_replicaties)

**Studie 1 (STS hemiarch) — random intercept, non-acuut:** operatieve sterfte 2018–24 p **.015** (nl **.008**), laagste 21,2 °C, 22 °C **0,51 (0,29–0,90)**; 2013–24 p .089 (nl .066), laagste 21,4 °C. Hemiarch-composiet .523 / .679. STS-achtige morbiditeit .104 / .069 (18 °C **1,73 / 1,74**). Beroerte restv. .493 / .672.
**Studie 1 met GEE (non-acuut):** interactie duur × temperatuur geen (p .55–.97); operatieve sterfte gecorrigeerd p **<.001** (beide perioden), 22 °C **0,46 / 0,53**, 26 °C **1,50 / 1,32**; composiet nl **.028 / .032**; STS-morbiditeit nl **.033 / .049**, 26–28 °C **1,16–1,24**; beroerte restv. 18 °C **0,57** (2013–24). GEE-SE met 15 clusters te klein → alleen ter vergelijking.

**Studie 2 (multicentrum totale boog) — non-acuut:** ziekenhuissterfte p **.012** / **.045**, laagste 21,4 / 21,6 °C, 22 °C **0,52** (2018–24); beroerte .816 / .995; totale-boog-composiet .290 / .245 (18 °C **1,67** in 2013–24). Subgroepen niet bruikbaar (ACP 1–2 pt, dissectie 0).

**Studie 3 (Fuwai, DH ≤20 / LMH 20,1–24 / HMH 24,1–28 / MH >28) — non-acuut:**
- Operatieve sterfte ruw 7,4 / 3,3 / 7,8 / 5,4% (p .054) | 7,1 / 5,2 / 7,7 / 5,0% (p .501).
- Gecorrigeerd (RI): > 20 vs ≤ 20 **0,48 (0,24–0,96) .039** | **0,53 (0,28–0,99) .046**; LMH vs DH **0,34 (0,15–0,79) .012** | 0,53 .062; HMH 0,79 .551 | 0,56 .124; MH 0,42 | 0,33; trend .363 | .100. Ongecorrigeerd LMH **0,43 .029** (2018–24).
- Beademing > 24 u 7,1 / 9,1 / **18,4ab** / 18,9% (p < .001) | 8,0 / 11,1 / **19,4ab** / 17,5%. Delier 25,0 / 11,4 / **5,3a** / 16,7% (p .016 / .012).
- ECC 254 / 218 / 216 / 215,5 min; klemtijd 150 / 137 / 128 / 124 (p < .001).
- Lange termijn Cox (strata ziekenhuis) vs DH: LMH **0,61 (0,38–0,96) .034**, HMH 0,69 .208, MH **0,31 (0,10–0,94) .038** (2018–24); 0,73 / 0,63 (.051) / 0,43 (2013–24). Log-rank .294 / .711.

**Studie 4 (≤20 vs >20 °C, beschrijvend) — non-acuut:** 30-dagensterfte 7,1 vs 5,4% (.401) | 6,5 vs 6,0%; eenjaars 12,4 vs 9,8% | 11,0 vs 10,0%; stilstandduur 47,0 vs 39,3 | 45,2 vs 39,0 min; ECC 273,8 vs 233,2 | 269,8 vs 233,6; klemtijd 152,2 vs 135,1 | 149,5 vs 135,3 (alle p ≤ .002); opnameduur gelijk (12,4 d); lineair gecorrigeerd (+ ziekenhuis vast) **−0,29 d/°C .049** | **−0,37 d/°C .010**.

**Acute groep (ter vergelijking; hoort bij artikel 3b / acuut-artikel):** studie 1 hemiarch-composiet **p .026** (2018–24), laagste ~24 °C; STS-morbiditeit **p .008** (2013–24); operatieve sterfte geen verband (laagste ~25 °C). Studie 2: beroerte **p .044 / .020**, stijgend boven 24 °C (28 °C **1,55 / 1,58**); totale-boog-composiet **p .043** (2018–24), laagste 24 °C. Studie 3: gecorrigeerd > 20 vs ≤ 20 0,76 / 0,88 n.s.; MH > 28 °C beroerte **32,4 / 31,0%**; beademing 19 → 31–36%; Cox HMH **0,64 .028** (2018–24). ACP-unilateraal niet toetsbaar (28 pt).

---

## 16. Kernboodschap (non-acuut, met stilstand)

1. Laagste operatieve sterfte bij een nadir rond **21–24 °C** (model 3: 24,0 °C; 4 knopen: ~21–22 °C). Het verband is met 3 knopen niet significant (p .20), met 4 knopen wel in 2018–24 (p .015), niet in 2013–24 → vorm gevoelig voor modelkeuze.
2. **Diep (≤ 20 °C) ongunstig:** diep vs matig **2,06** (operatieve sterfte); 20–25 vs ≤ 20 °C **0,35–0,49**, robuust voor duur en centrum; > 20 vs ≤ 20 °C **0,48–0,53** (Fuwai-replicatie). Sterker bij geïsoleerde boog (**2,6–2,9**). Ook binnen ziekenhuizen: kouder dan gebruikelijk → meer sterfte.
3. **Warm (> 25 °C):** hogere ruwe sterfte (9,8–10,3%), significant zonder centrumcorrectie, **niet binnen ziekenhuizen** → grotendeels ziekenhuisverschil; meer beademing > 24 u (tussen-ziekenhuis OR **4,1–5,0** per 5 °C, binnen ≈ 1,0), en meer wortel/aortaklep/hybride.
4. Temperatuurkeuze = ziekenhuisbeleid (ICC 0,30–0,37; R² 0,06 → 0,45 met ziekenhuis).
5. **Langere stilstand** → meer sterfte en complicaties (~10–23% per 10 min), geleidelijk, geen drempel; niet duidelijk anders per temperatuur (interactie alleen exploratief voor major/nierfalen, modelafhankelijk).
6. Zonder stilstand: zelfde sterfte, andere ingreep → geen vergelijkingsgroep.

## 17. Beperkingen

Ontbrekende nadir (inclusie 61–76%); registerdata zonder meetplaats temperatuur en (bij non-acuut) nauwelijks ACP-zijde; confounding door ziekenhuis en type ingreep (niet als correctie gebruikt); kleine randen (≤ 17, > 28 °C, delier n 202–206); veel toetsen zonder multiple-testing-correctie; drempels en duur × temperatuur post hoc.

## 18. Eerdere, vervangen analyses (niet meer in het huidige kader)

Analyses van 14–23 december 2026 (isolated arch, referentie 18 °C, CR2/Satterthwaite, mediatie, strikt electief, reviewer-checks: uitgelezen_artikel3a_ref18_*, _revisie20dec, _reviewer*, _controle, _electief_strikt, temperatuur_vragen_*, voorlopige figuren) gebruikten een andere populatie en methode en zijn vervangen door de analyses hierboven. Ze staan nog in deze map ter referentie.
