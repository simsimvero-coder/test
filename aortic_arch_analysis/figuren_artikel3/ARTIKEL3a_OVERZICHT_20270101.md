# Artikel 3a: nadirtemperatuur bij non-acute boogchirurgie: overzicht van alle resultaten (01-01-2027)

Alle getallen komen letterlijk uit de uitgelezen bestanden in deze map. Tussen haakjes staat waar ze te vinden zijn.
Notatie: OR (95%-BI) p. Vet = p < .05.

---

## 1. Opzet

**Bron:** Netherlands Heart Registration (NHR), 15 centra, 2013–2024.

**Populatie**
- Non-acute (electieve + urgente) boogchirurgie.
- Geïsoleerd en met gelijktijdige CABG/klep samen ("totale populatie").
- Stilstand "nee" met een duur > 5 minuten is geteld als "ja".

**Perioden**
- Hoofdanalyse: 2018–2024 (de nadir is dan veel vollediger geregistreerd).
- Gevoeligheidsanalyse: 2013–2024.

**Complete case:** geen imputatie.

**Inclusie (met stilstand, primaire analyse)**

| Periode | Opgenomen | Ontbrekend | Duur bekend |
|---|---|---|---|
| 2018–2024 | 957 van 1252 (76,4%) | nadir 270, ES II 28 | 922 |
| 2013–2024 | 1259 van 2054 (61,3%) | – | 1188 |

**Inclusie (met en zonder stilstand)**

| Periode | Opgenomen | Met stilstand | Zonder stilstand |
|---|---|---|---|
| 2013–2024 | 1393 van 2253 (61,8%) | 1259 | 134 |
| 2018–2024 | 1054 van 1387 (76,0%) | 957 | 97 |

**Uitkomsten**
- Sterfte: ziekenhuissterfte, 30-dagensterfte, operatieve sterfte (in het ziekenhuis óf binnen 30 dagen), eenjaarssterfte.
- Complicaties:
  - nierfalen
  - beroerte (elk, en met restverschijnselen)
  - GI-complicatie (NHR-codes: 1 = type onbekend, 10 = bloeding, 90 = overig; darmischemie wordt niet apart geregistreerd)
  - beademing > 24 uur
  - re-interventie voor bloeding/tamponade binnen 30 dagen
  - delier (alleen geregistreerd vanaf 2022)
- Major complicatie: nierfalen óf beroerte óf GI.

**Modellen in de primaire analyse** (`artikel3a_primair_nieuw.R`)
- Model 1: alleen temperatuur.
- Model 2: + leeftijd, geslacht, EuroSCORE II, redo.
- Model 3: model 2 + random intercept per ziekenhuis.
- Model 3A/3B: model 3 bij bekende duur, zonder (3A) en met (3B) duur van de stilstand.
- Spline met 3 knopen (18 / 23 / 27 °C), gecentreerd op 24 °C.
- Laagste risico per 0,2 °C, met 1000 trekkingen.

**Modellen in de vergelijkingen** (`artikel3a_temperatuur_vergelijkingen_alles.R`)
- M1: geen correctie
- M2: EuroSCORE II
- M3: leeftijd, geslacht, EuroSCORE II
- M4: M3 + redo
- M4+RI: M4 + random intercept per ziekenhuis
- M5: M4 + centrum als vast effect
- M6: M3 + centrum
- M7: M3 + operatiejaar
- M8: M7 + centrum
- Elk model ook "+duur" (per 10 minuten stilstand).

**Niet als correctie gebruikt:** gelijktijdige CABG/klep (op jouw verzoek weggehaald).

---

## 2. Temperatuur als continue variabele (primair, model 3) (uitgelezen_primair_nieuw_v3)

**2018–2024**

| Uitkomst | OR per 5 °C warmer | Laagste risico | Binnen ziekenhuis | Tussen ziekenhuizen |
|---|---|---|---|---|
| Operatieve sterfte | 0,79 (0,48–1,28) | 24,0 °C (20,0–28,6) | 0,64 .123 | 1,99 .169 |
| Ziekenhuissterfte | 0,70 (0,41–1,19) | 24,2 °C | 0,55 .060 | – |
| Nierfalen | 0,54 (0,28–1,05), spline **p .045** | – | **0,48 .041** | – |
| Beroerte | – | – | – | **1,72 .032** |
| Beroerte met restverschijnselen | – | – | – | **2,18 .008** |
| Beademing > 24 uur | M1 **1,67** | – | – | **5,04 .007** |
| Bloeding/tamponade | **0,73 (0,55–0,98)** | – | **0,59 .008** | – |
| Major complicatie | 0,96 | – | – | – |
| 30-dagensterfte | 0,83 | – | – | – |
| Eenjaarssterfte | 0,79 | – | – | – |
| GI | 1,25 | – | – | – |

Bij operatieve sterfte is het voorspelde risico 9,3% bij 18 °C, 6,7% bij 20 °C, 5,2% bij 22 °C, 4,7% bij 24 °C, 5,0% bij 26 °C en 5,6% bij 28 °C.

In model 3A had ziekenhuissterfte een laagste punt bij 23,6 °C, met een significante niet-lineariteit (p .034).

**2013–2024**
- Operatieve sterfte: 0,79 (0,51–1,22), laagste risico bij 24,8 °C.
- Ziekenhuissterfte binnen ziekenhuis: **0,58 (0,34–0,98) p .044**.
- Bloeding binnen ziekenhuis: **0,69 p .034**.
- Tussen ziekenhuizen: beroerte **1,84 p .050**, beroerte met restverschijnselen **2,22 p .004**, beademing **4,11 p .005**.

---

## 3. Diep (≤20) vs matig (20,1–28) vs mild (>28 °C), model 3 (uitgelezen_primair_nieuw_v3)

**2018–2024**

| Uitkomst | Diep | Matig | Diep vs matig | Na duur (3B) |
|---|---|---|---|---|
| Operatieve sterfte | 7,4% | 5,5% | **2,06 (1,02–4,17) .045** | 1,79 .133 |
| Ziekenhuissterfte | – | – | **2,14 .050** | – |

**2013–2024**

| Uitkomst | Diep vs matig | Na duur (3B) |
|---|---|---|
| Operatieve sterfte | 1,86 (0,99–3,48) .053 | – |
| Ziekenhuissterfte | **2,03 .042** | – |
| Nierfalen | **2,12 .027** | 1,56 .226 |

Mild vs matig is niet significant (n = 30–33).

---

## 4. Interacties en duur (uitgelezen_primair_nieuw_v3)

**Temperatuur × duur:** geen interactie. Operatieve sterfte p .544 (2018–2024) en .927 (2013–2024).

**Geïsoleerd vs CABG/klep (operatieve sterfte)**
- Geïsoleerde boog, diep vs matig: **2,91 (1,33–6,36) .008** (2018–2024) en **2,60 .008** (2013–2024).
- Met CABG/klep: 0,46 en 0,52 (niet significant).
- Interactie: .155 (2018–2024) en **.049** (2013–2024).

**Duur (OR per 10 minuten langer)**

| Uitkomst | 2018–2024 | 2013–2024 |
|---|---|---|
| Major complicatie | **1,09** | **1,11** |
| Nierfalen | **1,14** | **1,14** |
| Beademing | **1,23** | **1,19** |
| Bloeding | **1,12** | **1,10** |
| Operatieve sterfte | – | **1,11 .023** |
| Beroerte | – | **1,09 .026** |

---

## 5. Stilstandgroepen (uitgelezen_vergelijkingen_alles_M1M8 / _duur; uitgelezen_stilstand_groepen)

### 5a. Binnen stilstand: ≤20 / 20,1–25 / 25,1–30 °C

**Ruwe operatieve sterfte:** 7,1 / 5,1 / 10,3% (2013–2024); 7,4 / 3,8 / 9,8% (2018–2024).

**20–25 vs ≤20 °C, operatieve sterfte**

| Model | 2018–2024 | 2013–2024 |
|---|---|---|
| M1–M4 | **0,45–0,49, p .019–.033** | – |
| RI | **0,39 .013** | **0,49 .028** |
| M5 / M6 / M8 | **≈ 0,35 .012** | **0,41 .013** |
| + duur, centrum vast (M5/M6/M8) | **≈ 0,38 .033** | **0,41–0,42 .026–.029** |

**25–30 vs 20–25 °C, operatieve sterfte**

| Model | 2018–2024 | 2013–2024 |
|---|---|---|
| M1–M4 | **2,77–2,93 .002–.003** | **2,12–2,15 .007–.009** |
| RI | **2,63 .018** | 1,64 .132 |
| M5 / M6 / M8 | 1,9–2,0, p .17–.19 | 1,39–1,50, p .25–.34 |
| + duur, M1–M4 | **3,7–3,9 <.001** | **2,8–2,9 ≤.001** |
| + duur, RI | **3,48 .003** | **2,06 .039** |
| + duur, centrum vast | 2,5 .07 | 1,7 .15 |

**25–30 vs ≤20 °C, operatieve sterfte:** niet significant in alle modellen.

**Nierfalen**
- 20–25 vs ≤20 (2013–2024, RI/M5/M6/M8): **≈ 0,45–0,49, p < .04**.
- 25–30 vs ≤20 (2018–2024, RI/M5/M6/M8): **0,19–0,29, p ≤ .04**.
- Met duur is dit niet meer significant.

**Delier** (202 patiënten, vanaf 2022): 20–25 vs ≤20 **0,07–0,31, p ≤ .03** in álle modellen, ook met duur. Ruw 25,0 / 9,3 / 9,5%.

**Beroerte en GI:** niet significant. Bloeding: grensgeval lager bij warmer.

### 5b. Stilstandgroepen vs geen stilstand (deel 1)
- 2018–2024, nierfalen (RI/M5/M6/M8): ≤20 **10,9–16,1** en 20–25 **6,1–8,0**. Dit zijn heel brede BI's: de groep zonder stilstand had 2 gevallen.
- 2013–2024, beroerte 20–25 vs geen stilstand (M5/M6/M8): **≈ 2,85 .02**.
- Met duur is de vergelijking met "geen stilstand" niet goed te interpreteren: het is een extrapolatie naar duur 0.

### 5c. Met vs zonder stilstand (deel 3)
- **Sterfte gelijk:** 6,5 vs 6,8% (2013–2024) en 6,1 vs 7,3% (2018–2024).
- **Beroerte hoger met stilstand**, alleen met centrum als vast effect:
  - 2013–2024: 9,1 vs 4,7%, **M5/M6/M8 ≈ 2,65 .03**
  - 2018–2024: 9,1 vs 4,2%, **≈ 3,1–3,2 .04**
- Nierfalen 2018–2024: 6,1 vs 2,1%; **M6 4,70 .049**, M5 .055.
- Kenmerken die verschillen:
  - EuroSCORE II 5,1 vs 4,6 (p .036, 2013–2024)
  - ascendens 93 vs 87% (2013–2024) en 93 vs 83% (2018–2024)
  - ECC- en klemtijd langer met stilstand
- Niet verschillend: redo, urgent, CABG/klep, wortel, descendens.

### 5d. Zonder stilstand én > 30 °C vs rest (deel 4)
- Alle uitkomsten niet significant. Beroerte 3,5–4,3 vs 8,8–8,9% (niet significant).
- Andere ingreep: descendens 25–30 vs 13%, ascendens 70–76 vs 93%, kortere ECC.
- Geen geschikte vergelijkingsgroep.

---

## 6. Drempels > X vs ≤ X, met stilstand (deel 5)

**Zonder duur**
- > 25 °C, operatieve sterfte (2018–2024): M1–M4 en M7 **≈ 1,9–2,0 .02**; RI 1,78 .107; M5/M6/M8 ≈ 1,35 .45.
- > 20 °C (2018–2024): centrum vast **≈ 0,40 .02**.
- Delier en bloeding zijn bij > 19–23 °C consequent lager.

**Met duur**
- > 23 / > 24 / > 25 / > 26 °C, zonder centrumcorrectie: sterfte **≈ 1,7–3,0, significant**.
  - Bij > 25 °C (2018–2024) ook RI + duur **2,3–2,5, p .01–.04**.
- Met centrum als vast effect: OR ≈ 1,0–1,9, niet significant.
- 18–22 °C en 27–30 °C: niet significant.
- Met duur en centrum (2018–2024): nierfalen lager bij > 25 / > 26 / > 27 °C (**0,15–0,36**).

**Belangrijk**
- De drempels lopen in elkaar over: de groep boven 27 °C bevat ook de kleine groep boven 28 °C.
- Dat verklaart waarom 27–30 °C "niet slechter" lijkt.
- Er is veel getest. Gebruik de drempels alleen als aanvullende analyse.

---

## 7. Per graad, beschrijvend (uitgelezen_per_graad)

**Operatieve sterfte met stilstand (2018–2024)**

| Nadir (°C) | Sterfte | Opmerking |
|---|---|---|
| ≤ 17 | 21,4% | n 14 |
| 17–20 | 5,7–7,1% | – |
| **20–23** | **1,3–3,4%** | – |
| 23–25 | 4,8–5,8% | – |
| **25–27** | **10,6–12,7%** | – |
| 27–28 | 7,0% | – |
| > 28 | 0–14% | n 7–19 per band |

2013–2024 geeft hetzelfde beeld: 20–23 °C 2,4–4,8%; 25–28 °C 9,0–12,8%.

In de band 25–26 °C zijn EuroSCORE II (6,2–6,4) en het aandeel CABG/klep (24–25%) het hoogst.

**Type ingreep per graad (20–25 vs 25–28 °C)**
- Meer bij 25–28 °C: **wortel** (p < .001), **aortaklep** (p ≤ .003), **hybride** (p ≤ .003).
- Minder bij 25–28 °C: **redo** (p .02–.04).
- Vrouw: p .027 in 2018–2024.
- Niet verschillend: CABG/klep, urgentie, EuroSCORE II (p .35–.50) en endocarditis.
- Over alle banden heen verschillen ook: descendens (p ≈ .015), overige hartchirurgie (p < .001, vaker bij 17–20 °C) en ascendens.

---

## 8. Wie kreeg welke temperatuur? (uitgelezen_wie_welke_temp)

Alleen patiënten met stilstand. Multilevel model, gecorrigeerd voor alle kenmerken tegelijk.

**Geen verband met de temperatuur:** leeftijd, geslacht, EuroSCORE II, redo, urgentie, CABG/klep, wortel, overige hartchirurgie en endocarditis.

**Wel verband**

| Kenmerk | 2013–2024 | 2018–2024 |
|---|---|---|
| Descendens | **−0,94 °C** | **−1,25 °C** |
| Descendens, kans op ≤ 20 °C | **OR 2,17** | **OR 2,29** |
| Hybride | **+1,58 °C** | **+1,59 °C** |
| Operatiejaar (per jaar) | **+0,08 °C** | **+0,11 °C** |
| Urgent, kans op > 25 °C | – | **OR 1,97 .020** |

**Het ziekenhuis bepaalt het meest**
- ICC: 0,30–0,37.
- Gemiddelde temperatuur per ziekenhuis: 19,7–26,8 °C.
- R²: kenmerken alleen 0,06–0,07; kenmerken + ziekenhuis 0,44–0,46.

---

## 9. Kernboodschap (voorlopig)

1. Bij non-acute boogchirurgie met stilstand is de operatieve sterfte het laagst bij een nadir van **ongeveer 20–25 °C** (spline-minimum ongeveer 24 °C).
2. **Diepe hypothermie (≤ 20 °C)** gaat samen met ongeveer 2× hogere sterfte dan matige hypothermie, vooral bij een geïsoleerde boog.
   - 20–25 vs ≤ 20 °C blijft significant, ook na correctie voor duur en centrum.
   - Ook nierfalen en delier zijn hoger bij ≤ 20 °C.
3. **Koelen boven ongeveer 25 °C** gaat ook samen met hogere sterfte, zeker na correctie voor duur (ongeveer 2,5–4×).
   - Binnen hetzelfde ziekenhuis is dat niet significant (OR ongeveer 1,4–2,5).
   - Bij 25–28 °C zitten ook meer wortel-, aortaklep- en hybride ingrepen.
4. De keuze voor de temperatuur is vooral **beleid van het ziekenhuis**: een derde van de variatie ligt tussen ziekenhuizen; patiëntkenmerken verklaren weinig.
5. **Langere stilstand** gaat samen met meer complicaties (major, nierfalen, beademing, bloeding), maar er is geen interactie met de temperatuur.
6. **Patiënten zonder stilstand** hebben dezelfde sterfte, maar krijgen een andere ingreep en zijn dus geen goede vergelijkingsgroep.

---

## 10. Beperkingen

- Veel nadirwaarden ontbreken, vooral in 2013–2017. Inclusie 61–76%.
- Registerdata: geen gegevens over cerebrale perfusie (ACP/RCP), de meetplaats van de temperatuur of de protocollen van ziekenhuizen. [check]
- Confounding door ziekenhuis en type ingreep, waarvoor niet volledig gecorrigeerd kan worden.
- Kleine aantallen aan de randen: ≤ 17 °C, > 28 °C en delier (n 202).
- Veel vergelijkingen zonder correctie voor multiple testing. De drempels zijn achteraf gekozen.

---

## 11. Nog te doen

- Beslissen over het gevoeligheidsmodel met wortel en hybride (nog niet toegevoegd).
- Methods bijwerken: major complicatie, geen correctie voor gelijktijdige chirurgie, M1–M8 / + duur, groepen, drempels, per graad, "wie kreeg welke temperatuur".
- Results en Discussion schrijven.
- Figuren maken in myDRE (dennengroen / lichtgroen).
- **PRO MEMORIE (01-01-2027, verzoek auteur): exact dezelfde analyses ook voor ACUTE patiënten.** Alle artikel-3a-scripts filteren nu op `acute %in% 0L`. Dat moeten wordt `acute %in% 1L`, met een eigen uitvoermap, zodat de non-acute resultaten niet worden overschreven. Het gaat om deze scripts:
  - primair_nieuw
  - temperatuur_vergelijkingen_alles (deel 1–5, drempels 17–30, M1–M8 + duur)
  - per_graad
  - wie_welke_temp
  - ucurves_en_binnen_ziekenhuis

  Verder dezelfde definities: stilstand-hercodering, periodes 2018–2024 en 2013–2024, complete case, geen extra correctiefactoren. Nog niet gestart.
- **PRO MEMORIE (02-01-2027): ARTIKEL 3b = acute groep, 2018-2021, ALLE analyses van artikel 3a** (primair, vergelijkingen M1-M8 + duur, per graad, wie welke temperatuur, U-curves + binnen ziekenhuis, duur x temperatuur, risico per duur + LR-controle, replicaties), plus ACP/SCP-analyses (in deze jaren ingevuld): SCP-verdeling per temperatuur, uitkomsten per SCP-groep, effect van temperatuur per SCP-groep en interactie temperatuur x SCP (SCP als stratificatie, niet als correctiefactor). Concept-module: concept/artikel3b_acp_module_concept.R. Nog niet gestart op verzoek van de auteur ("doen we later").
