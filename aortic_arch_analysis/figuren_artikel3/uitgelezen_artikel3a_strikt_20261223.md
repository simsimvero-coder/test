# Artikel 3a deel 1 (run 22-12, hercodering) – strikt electief aneurysma, uitgelezen
Bron: Mac-map `impact_perfusion_261212/Aanvullend_2026123` (119 foto's, 23-12 16:01–16:09).
Inhoud: alleen de strikt electieve populaties (urgentie 10 + pathologie aneurysma), 18–28 °C, model C primair (spline temperatuur + duur stilstand + leeftijd, geslacht, EuroSCORE II, eerdere hartchirurgie + centrum vast; CR2).
NB: 'Alle boogoperaties' (alle non-acute patiënten) staat NIET in deze map (uit RGui-buffer gerold); zie `toon_deel1_artikel3.R`.
Formaat: n / events | HTZ verband (df) / niet-lineair | risico % bij 18 / 22 / 24 / 28 | laagste risico (95% interval; % aan rand) | opvallend.

## Strikt electief, geïsoleerd | 2013–2024 (alleen staart gefotografeerd)
- (uitkomst vóór reïnterventie, waarschijnlijk beademing >24 u): laagste 20 °C (18–26; 34.2% rand); drie groepen n.s.
- Reïnterventie bloeding: 597 / 77 | .649 (3.5) / .931 | 20.5 / 13.7 / 11.2 / 8.7 | 28 °C (18–28; 69%) | alles n.s.
- Zh-sterfte of major organ injury: 598 / 94 | .908 (4.0) / .85 | 12.0 / 17.4 / 16.2 / 17.1 | 18 °C (18–28; 65.9%) | n.s.
- Major morbidity or mortality: 596 / 175 | .856 (4.5) / .660; LR .700 | 34.8 / 27.1 / 27.9 / 29.5 | 22 °C (18–28; 26.5%) | OR 22 vs 18 0.66 (0.19–2.27) .385; n.s.

## Strikt electief, geïsoleerd | 2018–2024
Ontbrekend: 652/843 geïncludeerd (77.3%); EuroSCORE II 10 (1.2%); nadir 182 (21.6%); duur 67 (8.7%).
- Ziekenhuissterfte: 573 / 16 | .936 (1.8) / .786 | 2.8 / 2.2 / 3.2 / 2.9 | 21 °C (18–28; 54.9%) | alle n.s., veel 'niet schatbaar' (weinig events)
- 30-dagensterfte: 572 / 20 | .767 (3.3) / .565 | 2.9 / 2.4 / 4.4 / 4.6 | 21 °C (18–28; 31.2%) | n.s.
- Eenjaarssterfte: 497 / 39 | .877 (2.7) / .681 | n.s.
- Beroerte met restverschijnselen: 572 / 33 | .909 (4.3) / .792 | n.s.

---
## Samenvatting model C (primair) per populatie – uit de letterlijke transcriptie
Volledige tekst: `transcriptie_artikel3a_strikt_20261223_letterlijk.txt` (alle 119 foto's; 16.06.31 en '16.06.31 1' zijn identiek).
Formaat: n/events | HTZ verband (df) / niet-lineair | laagste risico (95% interval; % aan rand).

### Strikt electief, geïsoleerd 2018–2024 (aanvulling)
- Nierfalen 572/26 | .905 (1.0) / .645 | 28 (18–28; 78.5%)
- Beademing >24 u 571/49 | .893 (2.5) / .711 | 20 (18–28; 41%)
- Reïnterventie 570/71 | .661 (3.2) / .846 | 28 (18–28; 65.7%)
- Zh-sterfte of MOI 571/86 | .959 (3.7) / .867 | 18 (18–28; 69.2%)
- MMM 569/159 | .884 (4.1) / .707 | 22 (18–28; 32.3%)
- Eenjaarssterfte laagste 28 (18–28; 52.3%); beroerte laagste 18 (61.8%). Niets significant.

### Strikt electief, alle boogoperaties 2013–2024
Ontbrekend: 792/1278 geïncludeerd (62.0%); EuroSCORE II 282 (22.1%); nadir 474 (37.1%); duur 345 (29.1%).
- Ziekenhuissterfte 698/27 | .504 (1.3) / .385 | 28 (18–28; 89.8%)
- 30-dagensterfte 696/31 | .735 (2.1) / .487 | 28 (79.1%)
- Eenjaarssterfte 603/54 | .729 (2.7) / .554 | 28 (62.1%)
- Beroerte 697/48 | .842 (4.7) / .641 | 18 (61.2%)
- Nierfalen 697/34 | .532 (1.1) / .770 | 18 (96.4%)
- Beademing >24 u 696/68 | .541 (3.0) / .466 | **22 (18–25; 8.5%)**
- Reïnterventie 695/93 | .419 (3.8) / .781 | 28 (69%) | drie groepen: hoog-matig (>24–28) vs laag-matig (>20–24) **0.53 (0.30–0.92) p .032**
- Zh-sterfte of MOI 695/116 | .985 (4.0) / .992 | 18 (57.6%)
- MMM 693/212 | .492 (4.3) / .308 | **24 (21–28; 12.6%)** | risico 18 °C 38.9%; OR vs 18 in model A/A+jaar/B bij 24 °C 0.45–0.46 (p .047–.052) en 25 °C 0.45–0.46 (p .039–.045); in model C/D n.s. (24: 0.55 (0.25–1.21) p .109)

### Strikt electief, alle boogoperaties 2018–2024
Ontbrekend: 760/977 geïncludeerd (77.8%).
- Ziekenhuissterfte 671/22 | .532 (1.9) / .257 | 28 (63.4%)
- 30-dagensterfte 670/27 | .820 (2.4) / .577 | 20 (51.6%)
- Eenjaarssterfte 579/49 | .666 (2.9) / .429 | 21 (19–28; 36.4%)
- Beroerte 670/45 | .845 (4.7) / .638 | 19 (55.3%)
- Nierfalen 670/33 | .801 (0.8) / .488 | 28 (94.7%)
- Beademing >24 u 669/64 | .707 (2.5) / .572 | **22 (18–26; 12.6%)**
- Reïnterventie 668/87 | .424 (3.6) / .562 | 28 (62.5%) | hoog-matig vs laag-matig **0.46 (0.23–0.93) p .035**; vs 22: 23–26 °C OR 0.51–0.81, p .068–.070
- Zh-sterfte of MOI 668/108 | .937 (3.8) / .815 | 18 (66.1%)
- MMM 666/196 | .629 (3.9) / .465 | **23 (20–28; 21%)** | risico 18 °C 37.1% → 23 °C 26.5%; OR 23 vs 18 0.57 (0.23–1.43) p .165

### Diagnostiek (einde deel 1)
glm-waarschuwingen 58; ongeldige Satterthwaite-df 9; gam_block mislukt 6; Satterthwaite alle df geldig 8847, deels ongeldig 9.

### Kernboodschap strikt electief
Geen enkele globale temperatuurtoets significant (HTZ .42–.99). Enige nominaal significante contrasten: reïnterventie lager bij 24–28 °C dan bij 20–24 °C in 'alle bogen' (OR 0.53 en 0.46), en MMM lager bij 24–25 °C dan 18 °C in modellen A/B (niet in primair model C). Laagste-risicotemperatuur voor MMM 23–24 °C en beademing 22 °C (enige met smalle intervallen); sterfte-optima liggen meestal aan de rand (onbetrouwbaar, weinig events: 16–31).
