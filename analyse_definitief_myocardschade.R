###############################################################################
#  DEFINITIEVE ANALYSE - MYOCARDSCHADE bij aortaboogchirurgie
#  Kloppend hart (warme myocardperfusie, vanaf juni 2022) vs cardioplegie
#  ---------------------------------------------------------------------------
#  Uitkomsten: piek CK, CK-MB en hsTnT (binnen 48 uur) en LVEF (pre -> post-op TTE)
#  D0  Indeling (ITT/AT/PP), omgezette patiënten, urgentie
#  D1  Tabel 1 per toegewezen techniek (ITT)
#  D2  Biomarkers per techniek (ratio geometrische gemiddelden)
#  D3  Klemtijd x techniek voor CK, CK-MB, hsTnT en LVEF  (co-primair: LVEF en CK)
#  D4  LVEF-verandering per techniek (+ 95%-BI per groep) en nieuwe LV-dysfunctie
#  D5  Samenhang biomarkers <-> LVEF-verandering en nieuwe LV-dysfunctie
#  D6  Gevoeligheidsanalyses LVEF (alleen MOD-biplane, tijdvensters echo's)
#  D7  Subgroepen pre-op LVEF;  D8  Bijkomende procedures (CABG/klep)
#  D9  Robuustheid: trend binnen techniek, overlappend klemtijdbereik, propensity-weging,
#      ontbrekende echo's (IPOW/MI), figuur voorspelde lijnen, composiet, E-value, Bayes
#  D10 Ischemietijd als blootstelling (KH-hybride onder cardioplegie; geïsoleerd KH = 0 min)
#  D11 Lange/zware operaties: CP > 150 min klemtijd vs KH, en langste derde op pomptijd
#  D12 FOCUS: voordeel kloppend hart naar pomptijd (per derde en doorlopend, interactie)
#  Figuren: fig1 (klemtijd vs LVEF en CK), fig2 (biomarkers vs LVEF)
#  Niet gecorrigeerd voor klemtijd/circulatiestilstand bij techniekvergelijkingen
#  (onderdeel van de strategie). Alle analyses verkennend.
#  Gebruik: source(file.choose(), encoding = "UTF-8", chdir = TRUE)
###############################################################################

## ======================= INSTELLINGEN (definitief) =========================
alleen_electief <- FALSE     # TRUE = alleen electieve operaties (zie de tabel 'Urgentie' in de uitvoer)
code_electief   <- 1         # waarde in kolom interv_gepland die "electief/gepland" betekent
code_kloppend <- 1           # waarde in perf_tech_toegewezen/-ontvangen die "kloppend hart" betekent
n_boot      <- 1000          # bootstrap voor BI's van de verandering
n_boot_med  <- 0             # 0 = snelle Monte Carlo-BI (aanbevolen); >0 = bootstrap (zeer traag)
prior_sd_zwak       <- 1.5   # zwak-informatieve prior op log-OR (95%: OR 0,05-19)
prior_sd_sceptisch  <- 0.35  # sceptische prior op log-OR (95%: OR 0,5-2)
## ===========================================================================

###############################################################################
# 0. DATA INLEZEN EN OPSCHONEN (identiek aan analyse_hartfunctie_postop.R)
###############################################################################
## ======================= INSTELLINGEN ======================================
data_bestand <- "Aortaboog 2014-2025 (1)_260412_AL (1).xlsx"   # .xlsx of .csv (bestaat het niet: kies-venster)
excel_sheet  <- 1
cutoff_datum <- as.Date("2022-07-01")   # "na juni 2022" = vanaf 1 juli 2022
ref_dag_tte  <- 5                       # rapporteer gecorrigeerde verandering bij TTE op dag X post-op
alleen_eerste_ok_per_patient <- TRUE    # bij meerdere OK's per pat_nr alleen de eerste
complicatie_NA_is_nee <- TRUE           # lege complicatie-cel = geen complicatie
n_boot_mediatie <- 2000                 # bootstrap-simulaties mediatie
run_mice <- TRUE                        # multiple imputation sensitiviteitsanalyse
out_dir  <- "output"
set.seed(2022)
## ===========================================================================

pkgs <- c("dplyr", "tidyr", "ggplot2", "readxl", "broom", "emmeans", "lme4",
          "mediation", "MASS", "tableone", "mice", "WeightIt", "cobalt", "sandwich")
nieuw <- setdiff(pkgs, rownames(installed.packages()))
if (getOption("repos")[["CRAN"]] == "@CRAN@") options(repos = c(CRAN = "https://cloud.r-project.org"))
# Mac/Windows: altijd kant-en-klare binaries (compileren vanaf broncode faalt zonder gfortran)
if (length(nieuw)) try(install.packages(nieuw, type = if (.Platform$pkgType == "source") "source" else "binary"))
heeft <- function(p) requireNamespace(p, quietly = TRUE)
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(broom)
  library(emmeans); library(lme4); library(splines)
})
select <- dplyr::select   # MASS maskeert anders dplyr::select
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out_pad <- normalizePath(out_dir)   # volledig pad, ook na source(chdir = TRUE)
schrijf <- function(x, naam) if (!is.null(x) && NROW(x) > 0) write.csv(x, file.path(out_dir, paste0(naam, ".csv")), row.names = FALSE)

###############################################################################
# 1. INLEZEN EN OPSCHONEN
###############################################################################
if (!file.exists(data_bestand)) data_bestand <- file.choose()
if (grepl("\\.csv$", data_bestand, ignore.case = TRUE)) {
  raw <- read.csv(data_bestand, check.names = FALSE, stringsAsFactors = FALSE,
                  na.strings = c("", "NA", "NULL", "-", "."))
} else {
  # Alles als tekst inlezen: kolommen met gemengde datums/tekst gaan anders deels verloren.
  # Excel-datums komen dan binnen als serienummer ("44927"); die zet parse_datum() om.
  raw <- readxl::read_excel(data_bestand, sheet = excel_sheet, .name_repair = "minimal",
                            col_types = "text", na = c("", "NA", "NULL", "-", "."))
}
raw <- as.data.frame(raw)

# 'AF' komt twee keer voor: eerste = ritme bij pre-op TTE, tweede = bij post-op TTE
af_idx <- which(trimws(names(raw)) == "AF")
if (length(af_idx) >= 1) names(raw)[af_idx[1]] <- "pre_af"
if (length(af_idx) >= 2) names(raw)[af_idx[2]] <- "post_af"

# Robuuste kolomnamen: kleine letters, alleen a-z0-9 en '_'
schoon_naam <- function(x) {
  x <- iconv(x, to = "ASCII//TRANSLIT", sub = "")
  x <- tolower(trimws(x))
  x <- gsub("[^a-z0-9]+", "_", x)
  x <- gsub("^_+|_+$", "", x)
  ifelse(grepl("^[0-9]", x), paste0("x", x), x)
}
names(raw) <- make.unique(schoon_naam(names(raw)), sep = "_")

# AVG: direct identificerende gegevens verwijderen (niet nodig voor analyse)
raw <- raw %>% select(-any_of(c("geb_naam", "partnernaam", "postcode", "geb_datum")))

# Helpers ---------------------------------------------------------------------
parse_datum <- function(x) {
  if (inherits(x, "Date")) return(x)
  if (inherits(x, "POSIXt")) return(as.Date(x))
  if (is.numeric(x)) return(as.Date(x, origin = "1899-12-30"))   # Excel serienummer
  x <- tolower(trimws(as.character(x)))
  out <- as.Date(rep(NA_character_, length(x)))
  # 1) Excel-serienummers als tekst, bv. "44927" of "44927.5"
  serie <- grepl("^[0-9]{5}(\\.[0-9]+)?$", x)
  out[serie] <- as.Date(floor(as.numeric(x[serie])), origin = "1899-12-30")
  # 2) Tekstdatums: tijd eraf, maandnamen -> nummer, scheidingstekens -> "-"
  y <- sub("[ t]+[0-9]{1,2}:[0-9]{2}.*$", "", x)
  maanden <- c("januari|jan" = "01", "februari|feb" = "02", "maart|mrt|maa|mar" = "03",
               "april|apr" = "04", "mei|may" = "05", "juni|jun" = "06", "juli|jul" = "07",
               "augustus|aug" = "08", "september|sept|sep" = "09", "oktober|okt|oct" = "10",
               "november|nov" = "11", "december|dec" = "12")
  for (m in names(maanden)) y <- gsub(paste0("\\b(", m, ")\\.?\\b"), maanden[[m]], y)
  y <- gsub("[ /.]+", "-", y)
  for (f in c("%d-%m-%Y", "%Y-%m-%d", "%d-%m-%y")) {
    nieuw <- suppressWarnings(as.Date(y, format = f))
    out[is.na(out)] <- nieuw[is.na(out)]
  }
  # onwaarschijnlijke datums (typefouten) -> NA
  out[!is.na(out) & (out < as.Date("1990-01-01") | out > as.Date("2035-12-31"))] <- NA
  out
}
parse_num <- function(x) suppressWarnings(as.numeric(gsub(",", ".", gsub("[<>\\s]", "", as.character(x), perl = TRUE))))
to01 <- function(x) {
  if (is.logical(x)) return(as.integer(x))
  if (is.numeric(x)) return(ifelse(is.na(x), NA_integer_, as.integer(x > 0)))
  s <- tolower(trimws(as.character(x)))
  ifelse(s %in% c("1", "ja", "j", "yes", "y", "true", "waar", "x"), 1L,
         ifelse(s %in% c("0", "nee", "n", "no", "false", "onwaar"), 0L, NA_integer_))
}

# ja(): 1 bij elke niet-lege waarde behalve nee/0 (bv. "hemiboog" telt als ja)
ja <- function(x) {
  if (is.null(x)) return(0L)
  y <- to01(x); s <- tolower(trimws(as.character(x)))
  y[is.na(y) & !is.na(x) & !(s %in% c("", "nee", "n", "no", "0", "geen"))] <- 1L
  y[is.na(y)] <- 0L; y
}

# Datums
datum_cols <- grep("datum", names(raw), value = TRUE)
raw_datum_tekst <- raw$interv_datum
raw[datum_cols] <- lapply(raw[datum_cols], parse_datum)
cat("\nOperatiedatum ingelezen voor", sum(!is.na(raw$interv_datum)), "van", nrow(raw), "operaties",
    "| bereik:", format(min(raw$interv_datum, na.rm = TRUE)), "t/m", format(max(raw$interv_datum, na.rm = TRUE)), "\n")
if (any(is.na(raw$interv_datum))) {
  cat("LET OP - operatiedatum niet herkend; voorbeelden van de waarden in Excel:\n")
  print(head(unique(raw_datum_tekst[is.na(raw$interv_datum)]), 15))
}

# Tekstkolommen die eigenlijk numeriek zijn (bv. decimale komma) omzetten
for (v in names(raw)) {
  if (is.character(raw[[v]])) {
    x <- raw[[v]]; nn <- !is.na(x) & x != ""
    if (sum(nn) > 0 && mean(!is.na(parse_num(x[nn]))) > 0.9) raw[[v]] <- parse_num(x)
  }
}

# Binaire variabelen ------------------------------------------------------------
comorb_vars <- c("diabetes", "chr_longziekte", "cardiochir_eerder", "endocarditis",
                 "krit_preop_toestand", "recent_mi", "thorac_aortachir", "dialyse",
                 "cva_eerder", "pci_eerder", "ecc", "circ_arrest", "cabg", "klepchir",
                 "aklepchir", "mklepchir", "pklepchir", "tklepchir", "aortachir",
                 "interv_afgebroken", "post_ic", "post_intubatie", "pre_af", "post_af",
                 "overleden_zkh", "x30d_mortaliteit", "nieuwe_interv", "ecmo_opname")
compl_vars <- c("postop_mi", "post_op_cardiale_dysfunctie", "arm_beenwond", "longinfectie",
                "urineweginfectie", "mediastinitis", "positieve_bloedkweek", "sepsis",
                "resp_insuff", "heropname_ic", "cva_restletsel", "cva_zonder_restletsel",
                "aki_zonder_dialyse", "nierfalen", "gastroint_compl", "ritmeprobleem",
                "delier", "longembolie", "dvt", "pneumothorax", "bloeding",
                "rethoracotomie", "tamponade")
comorb_vars <- intersect(comorb_vars, names(raw))
compl_vars  <- intersect(compl_vars, names(raw))
raw[comorb_vars] <- lapply(raw[comorb_vars], to01)
raw[compl_vars]  <- lapply(raw[compl_vars], function(x) {
  y <- to01(x); if (complicatie_NA_is_nee) y[is.na(y)] <- 0L; y })

# Echo-parameters: korte, consistente namen -------------------------------------
echo_map <- c(lvef_mod = "lvef_mod_biplane", lvef_teich = "lvef_teich",
              ivsd = "ivsd", lvesd = "lvesd", lvedd = "lvedd", lvpwd = "lvpwd",
              gls = "lv_gls_endo_peak_avg", rv_s = "s_snelheid_rv", tapse = "tapse",
              mv_ea = "mv_e_a", e_eprime = "e_e_gemiddelde", la_vol = "la_volume_biplane",
              la_strain = "la_ed_reservoir_ls_as", lvot_d = "lvot_diameter",
              lvot_vti = "lvot_v1_vti")
ontbreekt <- character(0)
for (k in names(echo_map)) for (t in c("pre_", "post_")) {
  oud <- paste0(t, echo_map[[k]])
  if (oud %in% names(raw)) names(raw)[names(raw) == oud] <- paste0(t, k)
  else ontbreekt <- c(ontbreekt, oud)
}
if (length(ontbreekt)) {
  cat("\nLET OP - deze echo-kolommen zijn niet gevonden (worden overgeslagen):\n ",
      paste(ontbreekt, collapse = ", "), "\nKolomnamen in je bestand na opschonen:\n")
  print(names(raw))
}
# biomarkers: pre_hstnt, post_hstnt, pre_ck_mb, post_lactaat, ... (na schoon_naam)

###############################################################################
# 2. AFGELEIDE VARIABELEN
###############################################################################
med <- function(x) median(x, na.rm = TRUE)

d <- raw %>%
  filter(is.na(interv_afgebroken) | interv_afgebroken == 0) %>%
  arrange(pat_nr, interv_datum)
if (alleen_eerste_ok_per_patient) d <- d %>% group_by(pat_nr) %>% slice(1) %>% ungroup()

# Eenheden harmoniseren PER WAARDE (cm en mm kunnen door elkaar staan)
# echo-dimensies -> cm, TAPSE -> mm
omzet <- function(x, grens, factor, richting = ">", naam = "") {
  i <- !is.na(x) & (if (richting == ">") x > grens else x < grens)
  if (any(i)) cat("  eenheid omgerekend", naam, ":", sum(i), "waarde(n) x", factor, "\n")
  x[i] <- x[i] * factor; x
}
for (t in c("pre_", "post_")) {
  for (k in c("ivsd", "lvpwd"))  if (paste0(t, k) %in% names(d)) d[[paste0(t, k)]] <- omzet(d[[paste0(t, k)]], 3, 0.1, naam = paste0(t, k))
  for (k in c("lvesd", "lvedd")) if (paste0(t, k) %in% names(d)) d[[paste0(t, k)]] <- omzet(d[[paste0(t, k)]], 15, 0.1, naam = paste0(t, k))
  v <- paste0(t, "lvot_d"); if (v %in% names(d)) d[[v]] <- omzet(d[[v]], 5, 0.1, naam = v)
  v <- paste0(t, "tapse");  if (v %in% names(d)) d[[v]] <- omzet(d[[v]], 5, 10, "<", naam = v)
  v <- paste0(t, "gls");    if (v %in% names(d)) d[[v]] <- abs(d[[v]])   # |GLS|: hoger = beter
}
if (isTRUE(med(d$lengte) < 3)) d$lengte <- d$lengte * 100

d <- d %>%
  mutate(
    periode   = factor(ifelse(interv_datum >= cutoff_datum, "na_jun2022", "voor_jun2022"),
                       levels = c("voor_jun2022", "na_jun2022")),
    geslacht  = factor(geslacht),
    euroscore2 = euroscoreii,
    bsa       = sqrt(lengte * gewicht / 3600),                       # Mosteller, m2
    # tijd tot post-op TTE (dagen); herberekenen indien leeg
    post_dagen = coalesce(post_dagen, as.numeric(post_datum - interv_datum)),
    pre_dagen  = coalesce(pre_dagen,  as.numeric(interv_datum - pre_datum)),
    tdub       = log2(post_dagen + 1),        # coefficient = effect per verdubbeling van tijd
    aox30      = aox_duur / 30,               # per 30 min klemtijd
    ecc_zonder_klem = ecc_duur - aox_duur,    # reperfusie-/overige pomptijd
    log_post_hstnt  = log(post_hstnt),
    # LVEF: biplane (MOD) bij voorkeur, anders Teichholz
    pre_lvef  = coalesce(pre_lvef_mod,  pre_lvef_teich),
    post_lvef = coalesce(post_lvef_mod, post_lvef_teich),
    # Slagvolume (ml) = LVOT-oppervlak (cm2) x VTI (cm); geïndexeerd voor BSA
    pre_sv    = pi * (pre_lvot_d / 2)^2 * pre_lvot_vti,
    post_sv   = pi * (post_lvot_d / 2)^2 * post_lvot_vti,
    pre_svi   = pre_sv / bsa, post_svi = post_sv / bsa,
    # LV-massa (ASE, lineair, cm) en geïndexeerd
    pre_lvmi  = (0.8 * 1.04 * ((pre_ivsd + pre_lvedd + pre_lvpwd)^3 - pre_lvedd^3) + 0.6) / bsa,
    post_lvmi = (0.8 * 1.04 * ((post_ivsd + post_lvedd + post_lvpwd)^3 - post_lvedd^3) + 0.6) / bsa,
    # Afkapwaarden (ASE/EACVI 2015)
    pre_lv_dysf  = as.integer(pre_lvef < 50),  post_lv_dysf  = as.integer(post_lvef < 50),
    pre_gls_abn  = as.integer(pre_gls < 18),   post_gls_abn  = as.integer(post_gls < 18),
    pre_rv_dysf  = as.integer(pre_tapse < 17 | pre_rv_s < 9.5),
    post_rv_dysf = as.integer(post_tapse < 17 | post_rv_s < 9.5),
    # Type ingreep
    # Type ingreep (aortaboog-cohort): boog / overige aorta, met of zonder CABG/klep
    bijkomend = ja(cabg) == 1 | ja(klepchir) == 1,
    ingreep = case_when(
      ja(aortaboog) == 1 & bijkomend   ~ "Boog+CABG/klep",
      ja(aortaboog) == 1               ~ "Boog",
      ja(aortachir) == 1 & bijkomend   ~ "Aorta+CABG/klep",
      ja(aortachir) == 1               ~ "Aorta overig",
      ja(cabg) == 1 & ja(klepchir) == 1 ~ "CABG+klep",
      ja(cabg) == 1                    ~ "CABG",
      ja(klepchir) == 1                ~ "Klep",
      TRUE                             ~ "Overig"),
    ingreep = factor(ingreep),
    ingreep = relevel(ingreep, ref = names(which.max(table(ingreep)))),   # grootste groep = referentie
    off_pump = as.integer(ecc == 0)
  )

# Composiet complicaties
d$compl_any <- as.integer(rowSums(d[compl_vars], na.rm = TRUE) > 0)
major <- intersect(c("x30d_mortaliteit", "postop_mi", "cva_restletsel", "nierfalen",
                     "rethoracotomie", "post_op_cardiale_dysfunctie", "resp_insuff",
                     "sepsis", "mediastinitis"), names(d))
d$compl_major <- as.integer(rowSums(d[major], na.rm = TRUE) > 0)

# Parameters voor de analyses
lv_par   <- c("lvef", "lvef_mod", "lvef_teich", "gls", "lvedd", "lvesd", "svi", "lvot_vti")
rv_par   <- c("tapse", "rv_s")
dia_par  <- c("e_eprime", "mv_ea", "la_vol", "la_strain")
alle_par <- c(lv_par, rv_par, dia_par, "lvmi")
hoofd_par <- c("lvef", "gls", "tapse", "rv_s")   # primaire LV/RV functie-uitkomsten

for (p in alle_par) d[[paste0("delta_", p)]] <- d[[paste0("post_", p)]] - d[[paste0("pre_", p)]]

# Variabelen zonder variatie (bv. iedereen dezelfde ingreep) kunnen niet in een model
varieert <- names(d)[sapply(d, function(x) length(unique(na.omit(x))) > 1)]
cat("Type ingreep:\n"); print(table(d$ingreep, d$periode, useNA = "ifany"))

na  <- d %>% filter(periode == "na_jun2022")
voor <- d %>% filter(periode == "voor_jun2022")
cat("N totaal:", nrow(d), "| na juni 2022:", nrow(na), "| voor juni 2022:", nrow(voor),
    "| datum onbekend:", sum(is.na(d$periode)), "\n")
if (nrow(na) < 5) stop("Er zijn (bijna) geen operaties na ", format(cutoff_datum),
                       " gevonden. Controleer de melding over de operatiedatum hierboven en stuur die door.")


out_dir <- "output_definitief"; dir.create(out_dir, showWarnings = FALSE)
out_pad <- normalizePath(out_dir)
schrijf <- function(x, naam) if (!is.null(x) && NROW(x) > 0)
  write.csv(x, file.path(out_dir, paste0(naam, ".csv")), row.names = FALSE)
for (p in c("logistf", "lavaan")) if (!heeft(p))
  try(install.packages(p, type = if (.Platform$pkgType == "source") "source" else "binary"))
set.seed(2022)

prim_par <- c("gls", "rv_s", "la_strain")          # primair
sec_par  <- c("lvef", "tapse", "e_eprime")         # secundair
alle_v2  <- c(prim_par, sec_par)
gunstig_hoger <- c(gls = TRUE, rv_s = TRUE, la_strain = TRUE, lvef = TRUE, tapse = TRUE, e_eprime = FALSE)
ref_t <- log2(ref_dag_tte + 1)

dc <- d %>% filter(!is.na(periode)) %>%
  mutate(per = as.integer(periode == "na_jun2022"),
         es2 = euroscore2,
         log_icu = log1p(icu_los),
         n_compl = rowSums(across(all_of(compl_vars)), na.rm = TRUE),
         # DAOH-30: dagen levend en buiten het ziekenhuis in de eerste 30 dagen na OK
         # alleen de 30-dagenmortaliteit-kolom (overleden_dagen_postop is niet betrouwbaar
         # als levende patiënten daar een 0 of follow-up-duur hebben)
         dood30 = ja(x30d_mortaliteit) == 1,
         daoh30 = ifelse(dood30, 0, pmax(0, 30 - pmin(in_hospital_los, 30))))

rond <- function(x) { x <- as.data.frame(x); num <- sapply(x, is.numeric)
  x[num] <- lapply(x[num], function(v) ifelse(abs(v) < 0.001 & v != 0, signif(v, 2), round(v, 3))); x }
toon <- function(x, titel) { if (is.null(x) || !NROW(x)) return(invisible())
  cat("\n==================", titel, "==================\n"); print(rond(x), row.names = FALSE) }
bayes <- function(est, se, prior_sd) {          # normaal-normaal benadering (log-schaal)
  v <- 1 / (1 / prior_sd^2 + 1 / se^2); m <- v * est / se^2
  c(post = m, laag = m - 1.96 * sqrt(v), hoog = m + 1.96 * sqrt(v), p_kleiner_0 = pnorm(0, m, sqrt(v)))
}


firth_eigen <- function(f, data) {
  mf <- model.frame(f, data); y <- model.response(mf); X <- model.matrix(f, mf)
  b <- rep(0, ncol(X))
  for (it in 1:200) {
    pr <- plogis(drop(X %*% b)); w <- pr * (1 - pr); XW <- X * sqrt(w)
    Iinv <- solve(crossprod(XW)); h <- rowSums((XW %*% Iinv) * XW)
    stap <- drop(Iinv %*% crossprod(X, y - pr + h * (0.5 - pr)))
    if (max(abs(stap)) > 5) stap <- stap * 5 / max(abs(stap))
    b <- b + stap; if (max(abs(stap)) < 1e-8) break
  }
  pr <- plogis(drop(X %*% b)); Iinv <- solve(crossprod(X * sqrt(pr * (1 - pr))))
  se <- sqrt(diag(Iinv)); names(b) <- names(se) <- colnames(X)
  list(b = b, se = se, ci_l = b - 1.96 * se, ci_h = b + 1.96 * se, p = 2 * pnorm(-abs(b / se)), methode = "Firth (Wald-BI)")
}
firth <- function(f, data) {
  if (heeft("logistf")) {
    r <- tryCatch({ fit <- logistf::logistf(f, data = data)
      b <- coef(fit); se <- sqrt(diag(fit$var)); names(se) <- names(b)
      ci_l <- fit$ci.lower; ci_h <- fit$ci.upper; names(ci_l) <- names(ci_h) <- names(b)
      list(b = b, se = se, ci_l = ci_l, ci_h = ci_h, p = setNames(fit$prob, names(b)), methode = "Firth (logistf, profiel-BI)")
    }, error = function(e) NULL)
    if (!is.null(r)) return(r)
  }
  firth_eigen(f, data)
}

cat("\n>> Bezig met M0. indeling technieken ...\n"); flush.console()
###############################################################################
# M0. BLOOTSTELLING: ITT / AT / PP
###############################################################################
tech_uit <- function(v) {
  if (!v %in% names(dc)) return(rep(NA_character_, nrow(dc)))
  x <- suppressWarnings(as.numeric(as.character(dc[[v]])))
  ifelse(is.na(x), NA, ifelse(x == code_kloppend, "kloppend_hart", "cardioplegie"))
}
dc$tech_itt <- tech_uit("perf_tech_toegewezen")
dc$tech_at  <- tech_uit("perf_tech_ontvangen")
if (all(is.na(dc$tech_itt))) { dc$tech_itt <- ifelse(dc$periode == "na_jun2022", "kloppend_hart", "cardioplegie")
  cat("perf_tech_toegewezen ontbreekt: ITT op basis van datum.\n") }
if (all(is.na(dc$tech_at))) dc$tech_at <- dc$tech_itt
dc$tech_pp <- ifelse(dc$tech_itt == dc$tech_at, dc$tech_itt, NA)
for (v in c("tech_itt", "tech_at", "tech_pp")) dc[[v]] <- factor(dc[[v]], levels = c("cardioplegie", "kloppend_hart"))
dc$omgezet <- as.integer(dc$tech_itt == "kloppend_hart" & dc$tech_at == "cardioplegie")
cat("\nToegewezen (rijen) x ontvangen (kolommen):\n"); print(table(dc$tech_itt, dc$tech_at, useNA = "ifany"))
definities <- c(ITT = "tech_itt", AT = "tech_at", PP = "tech_pp")


## Optioneel: alleen electieve operaties
cat("\nUrgentie (interv_gepland) per toegewezen techniek:\n")
if ("interv_gepland" %in% names(dc)) print(table(gepland = dc$interv_gepland, techniek = dc$tech_itt, useNA = "ifany"))
if (alleen_electief && "interv_gepland" %in% names(dc)) {
  x <- suppressWarnings(as.numeric(as.character(dc$interv_gepland)))
  dc <- dc[!is.na(x) & x == code_electief, ]
  cat("Alleen electief: n =", nrow(dc), "\n")
}

## Omgezette patiënten vs kloppend hart zoals bedoeld
bes_vars <- intersect(c("leeftijd_operatie", "es2", "bmi", "aox_duur", "circ_arrest_duur", "ecc_duur",
                        "pre_lvef", "pre_gls", "pre_rv_s", "min_temp"), names(dc))
bes_bin  <- intersect(c("geslacht", "ingreep", "cardiochir_eerder", "krit_preop_toestand", "endocarditis"), names(dc))
kh <- dc %>% filter(tech_itt == "kloppend_hart")
tab_M0 <- bind_rows(
  lapply(bes_vars, function(v) tibble(variabele = v,
    kloppend_zoals_bedoeld = sprintf("%.1f [%.1f-%.1f]", median(kh[[v]][kh$omgezet == 0], na.rm = TRUE),
      quantile(kh[[v]][kh$omgezet == 0], .25, na.rm = TRUE), quantile(kh[[v]][kh$omgezet == 0], .75, na.rm = TRUE)),
    omgezet_naar_cp = sprintf("%.1f [%.1f-%.1f]", median(kh[[v]][kh$omgezet == 1], na.rm = TRUE),
      quantile(kh[[v]][kh$omgezet == 1], .25, na.rm = TRUE), quantile(kh[[v]][kh$omgezet == 1], .75, na.rm = TRUE)),
    p = tryCatch(suppressWarnings(wilcox.test(kh[[v]] ~ kh$omgezet)$p.value), error = function(e) NA))),
  lapply(bes_bin, function(v) { tb <- table(kh[[v]], kh$omgezet)
    if (nrow(tb) < 2 || ncol(tb) < 2) return(NULL)
    pc <- round(100 * prop.table(tb, 2), 0)
    tibble(variabele = paste0(v, ": ", rownames(tb)), kloppend_zoals_bedoeld = paste0(tb[, "0"], " (", pc[, "0"], "%)"),
           omgezet_naar_cp = paste0(tb[, "1"], " (", pc[, "1"], "%)"),
           p = tryCatch(fisher.test(tb)$p.value, error = function(e) NA)) }))
schrijf(tab_M0, "M0_omgezette_patienten")


dc$pre_afstand <- abs(dc$pre_dagen)
bio <- intersect(c("ck", "ck_mb", "hstnt"), sub("^post_", "", names(dc)[grepl("^post_", names(dc))]))
for (b in bio) {
  dc[[paste0("log_post_", b)]]  <- ifelse(dc[[paste0("post_", b)]] > 0, log(dc[[paste0("post_", b)]]), NA)
  dc[[paste0("log2_post_", b)]] <- ifelse(dc[[paste0("post_", b)]] > 0, log2(dc[[paste0("post_", b)]]), NA)
}
mq <- function(x) { x <- x[!is.na(x)]; if (!length(x)) return("-")
  sprintf("%.1f [%.1f-%.1f]", median(x), quantile(x, .25), quantile(x, .75)) }
kk <- "techkloppend_hart"

###############################################################################
# D1. TABEL 1 per toegewezen techniek
###############################################################################
cat("\n>> D1. Tabel 1 ...\n"); flush.console()
t1_cont <- intersect(c("leeftijd_operatie", "bmi", "es2", "kreatinine_gehalte", "pre_lvef", "aox_duur",
                       "circ_arrest_duur", "ecc_duur", "min_temp", "pre_afstand", "post_dagen"), names(dc))
t1_cat  <- intersect(c("geslacht", "ingreep", "cardiochir_eerder", "krit_preop_toestand", "endocarditis",
                       "diabetes", "dialyse", "interv_gepland", "omgezet"), names(dc))
g <- dc$tech_itt
tab_D1 <- bind_rows(
  tibble(variabele = "n", cardioplegie = as.character(sum(g == "cardioplegie", na.rm = TRUE)),
         kloppend_hart = as.character(sum(g == "kloppend_hart", na.rm = TRUE)), p = NA_real_),
  bind_rows(lapply(t1_cont, function(v) tibble(variabele = paste(v, "mediaan [IQR]"),
    cardioplegie = mq(dc[[v]][g == "cardioplegie"]), kloppend_hart = mq(dc[[v]][g == "kloppend_hart"]),
    p = tryCatch(suppressWarnings(wilcox.test(dc[[v]] ~ g)$p.value), error = function(e) NA)))),
  bind_rows(lapply(t1_cat, function(v) { tb <- table(dc[[v]], g); if (nrow(tb) < 2) return(NULL)
    pc <- round(100 * prop.table(tb, 2))
    tibble(variabele = paste0(v, ": ", rownames(tb)),
           cardioplegie = paste0(tb[, "cardioplegie"], " (", pc[, "cardioplegie"], "%)"),
           kloppend_hart = paste0(tb[, "kloppend_hart"], " (", pc[, "kloppend_hart"], "%)"),
           p = tryCatch(fisher.test(tb, simulate.p.value = nrow(tb) > 2)$p.value, error = function(e) NA)) })))
schrijf(tab_D1, "D1_tabel1_per_techniek_ITT")

###############################################################################
# D2. BIOMARKERS per techniek
###############################################################################
cat("\n>> D2. Biomarkers ...\n"); flush.console()
res_D2 <- list()
for (def in names(definities)) for (b in bio) for (met_pre in c(FALSE, TRUE)) {
  tv <- definities[[def]]; y <- paste0("post_", b); pre <- paste0("pre_", b)
  if (met_pre && !pre %in% names(dc)) next
  dd <- dc[complete.cases(dc[, c(y, tv, "es2", if (met_pre) pre)]) & dc[[y]] > 0, ]
  if (met_pre) dd <- dd[dd[[pre]] > 0, ]
  dd$tech <- dd[[tv]]; nt <- table(dd$tech)
  rij <- tibble(definitie = def, marker = b, correctie = if (met_pre) "ES2 + pre-waarde" else "ES2",
    n_cp = nt[["cardioplegie"]], n_kh = nt[["kloppend_hart"]],
    cp_mediaan_IQR = mq(dd[[y]][dd$tech == "cardioplegie"]), kh_mediaan_IQR = mq(dd[[y]][dd$tech == "kloppend_hart"]),
    ratio = NA_real_, ci_laag = NA_real_, ci_hoog = NA_real_, p = NA_real_, p_wilcoxon = NA_real_)
  if (min(nt) >= 10) {           # vergelijking alleen bij >= 10 metingen per groep
    m <- lm(as.formula(paste0("log(", y, ") ~ tech + es2", if (met_pre) paste0(" + log(", pre, ")"))), dd)
    tt <- tidy(m, conf.int = TRUE) %>% filter(term == kk)
    rij$ratio <- exp(tt$estimate); rij$ci_laag <- exp(tt$conf.low); rij$ci_hoog <- exp(tt$conf.high); rij$p <- tt$p.value
    rij$p_wilcoxon <- suppressWarnings(wilcox.test(dd[[y]] ~ dd$tech)$p.value)
  } else if (met_pre) next
  res_D2[[length(res_D2) + 1]] <- rij
}
tab_D2 <- bind_rows(res_D2); schrijf(tab_D2, "D2_biomarkers_per_techniek")

###############################################################################
# D3. KLEMTIJD x TECHNIEK
###############################################################################
cat("\n>> D3. Klemtijd x techniek ...\n"); flush.console()
klem_fit <- function(dd, y, extra) {
  m <- lm(as.formula(paste(y, "~ aox30 * tech + es2", if (length(extra)) paste("+", paste(extra, collapse = " + ")) else "")), dd)
  tr <- as.data.frame(summary(emtrends(m, ~ tech, var = "aox30")))
  list(tr = tr, p = tidy(m) %>% filter(term == "aox30:techkloppend_hart") %>% pull(p.value))
}
res_D3 <- list()
for (def in names(definities)) for (y in c("delta_lvef", paste0("log_post_", bio))) {
  tv <- definities[[def]]; extra <- if (y == "delta_lvef") c("pre_lvef", "tdub") else character(0)
  dd <- dc[complete.cases(dc[, c(y, "aox30", "es2", tv, extra)]), ]; dd$tech <- dd[[tv]]
  if (nrow(dd) < 15 || min(table(dd$tech)) < 5) next
  r <- klem_fit(dd, y, extra); lg <- grepl("^log_", y)
  for (j in 1:2) res_D3[[length(res_D3) + 1]] <- tibble(definitie = def,
    uitkomst = if (lg) sub("log_post_", "piek ", y) else "LVEF-verandering",
    schaal = if (lg) "ratio per 30 min" else "procentpunten per 30 min",
    techniek = as.character(r$tr$tech[j]), n = sum(dd$tech == r$tr$tech[j]),
    effect = if (lg) exp(r$tr$aox30.trend[j]) else r$tr$aox30.trend[j],
    ci_laag = if (lg) exp(r$tr$lower.CL[j]) else r$tr$lower.CL[j],
    ci_hoog = if (lg) exp(r$tr$upper.CL[j]) else r$tr$upper.CL[j], p_interactie = r$p)
}
tab_D3 <- bind_rows(res_D3); schrijf(tab_D3, "D3_klemtijd_x_techniek")

###############################################################################
# D4. LVEF per techniek + nieuwe LV-dysfunctie
###############################################################################
cat("\n>> D4. LVEF ...\n"); flush.console()
lvef_fit <- function(dd, par) {
  pre <- paste0("pre_", par); dl <- paste0("delta_", par)
  m <- lm(as.formula(paste(dl, "~ tech +", pre, "+ tdub + es2")), dd)
  em <- as.data.frame(summary(emmeans(m, ~ tech, at = setNames(list(mean(dd[[pre]]), ref_t), c(pre, "tdub")))))
  tt <- tidy(m, conf.int = TRUE) %>% filter(term == kk)
  tibble(n_cp = sum(dd$tech == "cardioplegie"), n_kh = sum(dd$tech == "kloppend_hart"),
    pre_cp = mean(dd[[pre]][dd$tech == "cardioplegie"]), pre_kh = mean(dd[[pre]][dd$tech == "kloppend_hart"]),
    delta_cp = em$emmean[1], cp_ci_laag = em$lower.CL[1], cp_ci_hoog = em$upper.CL[1],
    delta_kh = em$emmean[2], kh_ci_laag = em$lower.CL[2], kh_ci_hoog = em$upper.CL[2],
    verschil = tt$estimate, ci_laag = tt$conf.low, ci_hoog = tt$conf.high, p = tt$p.value)
}
res_D4 <- list(); res_D4b <- list()
for (def in names(definities)) {
  tv <- definities[[def]]
  dd <- dc[complete.cases(dc[, c("delta_lvef", "pre_lvef", "tdub", "es2", tv)]), ]; dd$tech <- dd[[tv]]
  res_D4[[length(res_D4) + 1]] <- bind_cols(tibble(definitie = def), lvef_fit(dd, "lvef"))
  # nieuwe LV-dysfunctie
  d2 <- dc[!is.na(dc$pre_lv_dysf) & dc$pre_lv_dysf == 0 & !is.na(dc$post_lv_dysf) & !is.na(dc[[tv]]), ]
  d2$tech <- d2[[tv]]; d2$y <- d2$post_lv_dysf; ev <- tapply(d2$y, d2$tech, sum); nn <- table(d2$tech)
  r <- tryCatch(firth(y ~ tech + es2, d2[!is.na(d2$es2), ]), error = function(e) NULL)
  bi <- function(x, n) sprintf("%.0f-%.0f%%", 100 * binom.test(x, n)$conf.int[1], 100 * binom.test(x, n)$conf.int[2])
  res_D4b[[length(res_D4b) + 1]] <- tibble(definitie = def,
    cp = sprintf("%d/%d (%.0f%%)", ev[["cardioplegie"]], nn[["cardioplegie"]], 100 * ev[["cardioplegie"]] / nn[["cardioplegie"]]),
    cp_ci = bi(ev[["cardioplegie"]], nn[["cardioplegie"]]),
    kh = sprintf("%d/%d (%.0f%%)", ev[["kloppend_hart"]], nn[["kloppend_hart"]], 100 * ev[["kloppend_hart"]] / nn[["kloppend_hart"]]),
    kh_ci = bi(ev[["kloppend_hart"]], nn[["kloppend_hart"]]),
    OR = if (!is.null(r)) exp(r$b[[kk]]) else NA, OR_ci_laag = if (!is.null(r)) exp(r$ci_l[[kk]]) else NA,
    OR_ci_hoog = if (!is.null(r)) exp(r$ci_h[[kk]]) else NA,
    p_fisher = tryCatch(fisher.test(table(d2$tech, d2$y))$p.value, error = function(e) NA))
}
tab_D4 <- bind_rows(res_D4); tab_D4b <- bind_rows(res_D4b)
schrijf(tab_D4, "D4_LVEF_per_techniek"); schrijf(tab_D4b, "D4b_nieuwe_LV_dysfunctie")

###############################################################################
# D5. SAMENHANG BIOMARKERS <-> LVEF
###############################################################################
cat("\n>> D5. Biomarkers vs LVEF ...\n"); flush.console()
res_D5 <- list(); res_D5b <- list()
for (b in bio) {
  x <- paste0("log2_post_", b)
  # a) Spearman: piekwaarde vs LVEF-verandering (ruw), totaal en per techniek (ITT)
  for (grp in c("totaal", "cardioplegie", "kloppend_hart")) {
    dd <- dc[complete.cases(dc[, c(x, "delta_lvef")]), ]
    if (grp != "totaal") dd <- dd[!is.na(dd$tech_itt) & dd$tech_itt == grp, ]
    if (nrow(dd) < 8) next
    ct <- suppressWarnings(cor.test(dd[[x]], dd$delta_lvef, method = "spearman"))
    res_D5[[length(res_D5) + 1]] <- tibble(marker = b, analyse = paste("Spearman", grp), n = nrow(dd),
      schatting = unname(ct$estimate), ci_laag = NA, ci_hoog = NA, p = ct$p.value, p_interactie = NA)
  }
  # b) gecorrigeerd: LVEF-verandering per verdubbeling van de piekwaarde (+ interactie met techniek)
  dd <- dc[complete.cases(dc[, c(x, "delta_lvef", "pre_lvef", "tdub", "es2", "tech_itt")]), ]; dd$tech <- dd$tech_itt
  if (nrow(dd) >= 15) {
    m <- lm(as.formula(paste("delta_lvef ~", x, "+ pre_lvef + tdub + es2 + tech")), dd)
    tt <- tidy(m, conf.int = TRUE) %>% filter(term == x)
    pint <- if (min(table(dd$tech)) >= 5) tidy(lm(as.formula(paste("delta_lvef ~", x, "* tech + pre_lvef + tdub + es2")), dd)) %>%
      filter(grepl(":", term)) %>% pull(p.value) else NA
    res_D5[[length(res_D5) + 1]] <- tibble(marker = b, analyse = "LVEF-verandering per verdubbeling piekwaarde (gecorrigeerd)",
      n = nrow(dd), schatting = tt$estimate, ci_laag = tt$conf.low, ci_hoog = tt$conf.high, p = tt$p.value, p_interactie = pint)
  }
  # c) nieuwe LV-dysfunctie per verdubbeling van de piekwaarde (Firth, ES2)
  d2 <- dc[!is.na(dc$pre_lv_dysf) & dc$pre_lv_dysf == 0 & !is.na(dc$post_lv_dysf) & !is.na(dc[[x]]) & !is.na(dc$es2), ]
  if (nrow(d2) >= 15 && sum(d2$post_lv_dysf) >= 3) {
    d2$y <- d2$post_lv_dysf
    r <- firth(as.formula(paste("y ~", x, "+ es2")), d2)
    res_D5b[[length(res_D5b) + 1]] <- tibble(marker = b, n = nrow(d2), events = sum(d2$y),
      OR_per_verdubbeling = exp(r$b[[x]]), ci_laag = exp(r$ci_l[[x]]), ci_hoog = exp(r$ci_h[[x]]), p = r$p[[x]])
  }
}
tab_D5 <- bind_rows(res_D5); tab_D5b <- bind_rows(res_D5b)
schrijf(tab_D5, "D5_biomarkers_vs_LVEF"); schrijf(tab_D5b, "D5b_biomarkers_vs_nieuwe_LV_dysfunctie")

###############################################################################
# D6. GEVOELIGHEIDSANALYSES LVEF
###############################################################################
cat("\n>> D6. Gevoeligheidsanalyses LVEF ...\n"); flush.console()
varianten <- list(
  hoofdmodel          = list(par = "lvef",     f = function(x) rep(TRUE, nrow(x))),
  alleen_MOD_biplane  = list(par = "lvef_mod", f = function(x) rep(TRUE, nrow(x))),
  post_TTE_le30d      = list(par = "lvef",     f = function(x) !is.na(x$post_dagen) & x$post_dagen <= 30),
  post_TTE_dag1_10    = list(par = "lvef",     f = function(x) !is.na(x$post_dagen) & x$post_dagen >= 1 & x$post_dagen <= 10),
  pre_TTE_le90d       = list(par = "lvef",     f = function(x) !is.na(x$pre_afstand) & x$pre_afstand <= 90),
  pre90_post30        = list(par = "lvef",     f = function(x) !is.na(x$pre_afstand) & x$pre_afstand <= 90 &
                                                                !is.na(x$post_dagen) & x$post_dagen <= 30))
res_D6 <- list()
for (def in c("ITT", "AT")) for (vn in names(varianten)) {
  va <- varianten[[vn]]; tv <- definities[[def]]; dl <- paste0("delta_", va$par); pre <- paste0("pre_", va$par)
  dd <- dc[va$f(dc), ]; dd <- dd[complete.cases(dd[, c(dl, pre, "tdub", "es2", "aox30", tv)]), ]; dd$tech <- dd[[tv]]
  if (nrow(dd) < 15 || min(table(dd$tech)) < 5) next
  a <- lvef_fit(dd, va$par); r <- klem_fit(dd, dl, c(pre, "tdub"))
  res_D6[[length(res_D6) + 1]] <- tibble(definitie = def, variant = vn, n_cp = a$n_cp, n_kh = a$n_kh,
    delta_cp = a$delta_cp, delta_kh = a$delta_kh, verschil = a$verschil, ci_laag = a$ci_laag, ci_hoog = a$ci_hoog, p = a$p,
    klem_cp = r$tr$aox30.trend[1], klem_kh = r$tr$aox30.trend[2], p_interactie = r$p)
}
tab_D6 <- bind_rows(res_D6); schrijf(tab_D6, "D6_gevoeligheid_LVEF")

###############################################################################
# D7. VERKENNEND: SUBGROEPEN NAAR PRE-OPERATIEVE LVEF
###############################################################################
cat("\n>> D7. Subgroepen pre-op LVEF (verkennend) ...\n"); flush.console()
lvef_grenzen <- c(50, 55)
res_D7 <- list(); res_D7b <- list()
for (gr in lvef_grenzen) {
  for (sub in c("laag", "normaal")) {
    d0 <- dc[!is.na(dc$pre_lvef) & !is.na(dc$tech_itt), ]
    d0 <- if (sub == "laag") d0[d0$pre_lvef < gr, ] else d0[d0$pre_lvef >= gr, ]
    lab <- paste0("pre-op LVEF ", if (sub == "laag") "< " else ">= ", gr, "%")
    dd <- d0[complete.cases(d0[, c("delta_lvef", "pre_lvef", "tdub", "es2")]), ]; dd$tech <- dd$tech_itt
    nt <- table(dd$tech)
    rij <- tibble(subgroep = lab, n_cp = nt[["cardioplegie"]], n_kh = nt[["kloppend_hart"]],
                  delta_cp = NA_real_, delta_kh = NA_real_, verschil = NA_real_, ci_laag = NA_real_, ci_hoog = NA_real_,
                  klem_lvef_cp = NA_real_, klem_lvef_kh = NA_real_, p_int_klem = NA_real_,
                  klem_ck_cp = NA_real_, klem_ck_kh = NA_real_)
    if (min(nt) >= 5) {
      a <- lvef_fit(dd, "lvef")
      rij$delta_cp <- a$delta_cp; rij$delta_kh <- a$delta_kh; rij$verschil <- a$verschil
      rij$ci_laag <- a$ci_laag; rij$ci_hoog <- a$ci_hoog
      d2 <- dd[!is.na(dd$aox30), ]
      if (nrow(d2) >= 12 && min(table(d2$tech)) >= 5) {
        r <- klem_fit(d2, "delta_lvef", c("pre_lvef", "tdub"))
        rij$klem_lvef_cp <- r$tr$aox30.trend[1]; rij$klem_lvef_kh <- r$tr$aox30.trend[2]; rij$p_int_klem <- r$p
      }
    }
    d3 <- d0[complete.cases(d0[, c("log_post_ck", "aox30", "es2")]), ]; d3$tech <- d3$tech_itt
    if (nrow(d3) >= 12 && min(table(d3$tech)) >= 5) {
      r <- klem_fit(d3, "log_post_ck", character(0))
      rij$klem_ck_cp <- exp(r$tr$aox30.trend[1]); rij$klem_ck_kh <- exp(r$tr$aox30.trend[2])
    }
    res_D7[[length(res_D7) + 1]] <- rij
  }
  # formele toets: verschilt het techniekeffect op de LVEF-verandering tussen lage en normale pre-op LVEF?
  dd <- dc[complete.cases(dc[, c("delta_lvef", "pre_lvef", "tdub", "es2", "tech_itt")]), ]
  dd$tech <- dd$tech_itt; dd$laag <- as.integer(dd$pre_lvef < gr)
  if (sum(dd$laag) >= 5) {
    m <- lm(delta_lvef ~ tech * laag + pre_lvef + tdub + es2, dd)
    res_D7b[[length(res_D7b) + 1]] <- tibble(grens = paste0(gr, "%"), n_laag = sum(dd$laag), n_normaal = sum(!dd$laag),
      p_interactie_techniek_x_lage_LVEF = tidy(m) %>% filter(term == "techkloppend_hart:laag") %>% pull(p.value))
  }
}
tab_D7 <- bind_rows(res_D7); tab_D7b <- bind_rows(res_D7b)
schrijf(tab_D7, "D7_subgroep_preop_LVEF"); schrijf(tab_D7b, "D7b_interactie_techniek_x_lage_LVEF")

###############################################################################
# D8. GEVOELIGHEID: BIJKOMENDE PROCEDURES (CABG/KLEP)
#   a) gecorrigeerd voor bijkomende procedure; b) alleen geïsoleerde boog;
#   c) alleen boog + CABG/klep. Per analyse: LVEF-verschil, klemtijd-helling
#   LVEF en CK per techniek, en ratio piek-CK / CK-MB.
###############################################################################
cat("\n>> D8. Bijkomende procedures ...\n"); flush.console()
dc$bijk <- as.integer(as.character(dc$ingreep) != "Boog")
cat("\nBijkomende procedure (1 = CABG/klep) per toegewezen techniek:\n"); print(table(dc$bijk, dc$tech_itt, useNA = "ifany"))
cat("\nKlemtijd (min) per techniek en bijkomende procedure (mediaan [IQR]):\n")
print(dc %>% filter(!is.na(tech_itt)) %>% group_by(tech_itt, bijk) %>%
  summarise(n = n(), klemtijd = mq(aox_duur), circ_arrest = mq(circ_arrest_duur), .groups = "drop"))

d8_set <- list(
  gecorrigeerd_bijkomend = list(f = function(x) rep(TRUE, nrow(x)), extra = "bijk"),
  alleen_geisoleerde_boog = list(f = function(x) x$bijk == 0, extra = character(0)),
  alleen_boog_plus_CABG_klep = list(f = function(x) x$bijk == 1, extra = character(0)))
res_D8 <- list()
for (def in c("ITT", "AT", "PP")) for (sn in names(d8_set)) {
  s <- d8_set[[sn]]; tv <- definities[[def]]
  d0 <- dc[!is.na(dc$bijk) & s$f(dc) & !is.na(dc[[tv]]), ]; d0$tech <- d0[[tv]]
  ex <- if (length(s$extra)) paste("+", s$extra) else ""
  rij <- tibble(definitie = def, analyse = sn, n_cp = NA_integer_, n_kh = NA_integer_,
    lvef_delta_cp = NA_real_, lvef_delta_kh = NA_real_, lvef_verschil = NA_real_, lvef_ci_laag = NA_real_,
    lvef_ci_hoog = NA_real_, lvef_p = NA_real_,
    klem_lvef_cp = NA_real_, klem_lvef_kh = NA_real_, p_int_lvef = NA_real_,
    klem_ck_cp = NA_real_, klem_ck_kh = NA_real_, p_int_ck = NA_real_,
    ratio_ck = NA_real_, ratio_ck_ci = NA_character_, ratio_ckmb = NA_real_, ratio_ckmb_ci = NA_character_)
  # LVEF-verschil
  dd <- d0[complete.cases(d0[, c("delta_lvef", "pre_lvef", "tdub", "es2")]), ]
  if (nrow(dd) >= 15 && length(unique(dd$tech)) == 2 && min(table(dd$tech)) >= 5) {
    m <- lm(as.formula(paste("delta_lvef ~ tech + pre_lvef + tdub + es2", ex)), dd)
    em <- as.data.frame(summary(emmeans(m, ~ tech, at = list(pre_lvef = mean(dd$pre_lvef), tdub = ref_t))))
    tt <- tidy(m, conf.int = TRUE) %>% filter(term == kk)
    rij$n_cp <- sum(dd$tech == "cardioplegie"); rij$n_kh <- sum(dd$tech == "kloppend_hart")
    rij$lvef_delta_cp <- em$emmean[1]; rij$lvef_delta_kh <- em$emmean[2]
    rij$lvef_verschil <- tt$estimate; rij$lvef_ci_laag <- tt$conf.low; rij$lvef_ci_hoog <- tt$conf.high; rij$lvef_p <- tt$p.value
    d2 <- dd[!is.na(dd$aox30), ]
    if (nrow(d2) >= 15 && min(table(d2$tech)) >= 5 && all(tapply(d2$aox30, d2$tech, sd) > 0)) {
      r <- klem_fit(d2, "delta_lvef", c("pre_lvef", "tdub", s$extra))
      rij$klem_lvef_cp <- r$tr$aox30.trend[1]; rij$klem_lvef_kh <- r$tr$aox30.trend[2]; rij$p_int_lvef <- r$p
    }
  }
  # klemtijd-helling CK
  d3 <- d0[complete.cases(d0[, c("log_post_ck", "aox30", "es2")]), ]
  if (nrow(d3) >= 15 && length(unique(d3$tech)) == 2 && min(table(d3$tech)) >= 5 && all(tapply(d3$aox30, d3$tech, sd) > 0)) {
    r <- klem_fit(d3, "log_post_ck", s$extra)
    rij$klem_ck_cp <- exp(r$tr$aox30.trend[1]); rij$klem_ck_kh <- exp(r$tr$aox30.trend[2]); rij$p_int_ck <- r$p
  }
  # ratio piekwaarden
  for (b in c("ck", "ck_mb")) {
    y <- paste0("post_", b); d4 <- d0[complete.cases(d0[, c(y, "es2")]) & d0[[y]] > 0, ]
    if (length(unique(d4$tech)) == 2 && min(table(d4$tech)) >= 10) {
      tt <- tidy(lm(as.formula(paste0("log(", y, ") ~ tech + es2", ex)), d4), conf.int = TRUE) %>% filter(term == kk)
      rij[[paste0("ratio_", sub("_", "", b))]] <- exp(tt$estimate)
      rij[[paste0("ratio_", sub("_", "", b), "_ci")]] <- sprintf("%.2f-%.2f (p=%.3f)", exp(tt$conf.low), exp(tt$conf.high), tt$p.value)
    }
  }
  res_D8[[length(res_D8) + 1]] <- rij
}
tab_D8 <- bind_rows(res_D8); schrijf(tab_D8, "D8_bijkomende_procedures")

# D8b. Formele toets: verschilt het techniekeffect tussen geïsoleerde boog en boog + CABG/klep?
res_D8b <- list()
for (def in c("ITT", "AT", "PP")) {
  tv <- definities[[def]]; d0 <- dc[!is.na(dc$bijk) & !is.na(dc[[tv]]), ]; d0$tech <- d0[[tv]]
  dd <- d0[complete.cases(d0[, c("delta_lvef", "pre_lvef", "tdub", "es2")]), ]
  m <- lm(delta_lvef ~ tech * bijk + pre_lvef + tdub + es2, dd)
  res_D8b[[length(res_D8b) + 1]] <- tibble(definitie = def, uitkomst = "LVEF-verandering", n = nrow(dd),
    p_interactie_techniek_x_bijkomend = tidy(m) %>% filter(term == "techkloppend_hart:bijk") %>% pull(p.value))
  for (b in c("ck", "ck_mb")) {
    y <- paste0("post_", b); d4 <- d0[complete.cases(d0[, c(y, "es2")]) & d0[[y]] > 0, ]
    m <- lm(as.formula(paste0("log(", y, ") ~ tech * bijk + es2")), d4)
    res_D8b[[length(res_D8b) + 1]] <- tibble(definitie = def, uitkomst = paste("piek", b), n = nrow(d4),
      p_interactie_techniek_x_bijkomend = tidy(m) %>% filter(term == "techkloppend_hart:bijk") %>% pull(p.value))
  }
}
tab_D8b <- bind_rows(res_D8b); schrijf(tab_D8b, "D8b_interactie_techniek_x_bijkomend")

# D8c. Beschrijvend: patiënten toegewezen aan kloppend hart met geïsoleerde boog (geen identificerende gegevens)
tab_D8c <- dc %>% filter(tech_itt == "kloppend_hart", bijk == 0) %>%
  transmute(ok_jaar = if ("interv_datum" %in% names(dc)) format(interv_datum, "%Y") else NA_character_,
            omgezet, aox_duur, circ_arrest_duur, min_temp, pre_lvef = round(pre_lvef, 1), post_lvef = round(post_lvef, 1),
            delta_lvef = round(delta_lvef, 1), post_dagen, piek_ck = post_ck, piek_ck_mb = post_ck_mb) %>%
  arrange(ok_jaar, delta_lvef)
schrijf(tab_D8c, "D8c_kloppend_hart_geisoleerde_boog")
# ter vergelijking: LVEF-verandering per operatiejaar binnen kloppend hart (leercurve?)
tab_D8d <- dc %>% filter(tech_itt == "kloppend_hart", !is.na(delta_lvef)) %>%
  mutate(ok_jaar = if ("interv_datum" %in% names(dc)) format(interv_datum, "%Y") else NA_character_) %>%
  group_by(ok_jaar, bijk) %>% summarise(n = n(), delta_lvef_mediaan = median(delta_lvef), .groups = "drop")
schrijf(tab_D8d, "D8d_kloppend_hart_LVEF_per_jaar")

###############################################################################
# FIGUREN
###############################################################################
kl <- c(cardioplegie = "#B2182B", kloppend_hart = "#2166AC")
lab <- c(cardioplegie = "Cardioplegic arrest", kloppend_hart = "Beating heart")
basis <- theme_classic(base_size = 12) + theme(legend.position = "top", legend.title = element_blank())
fd <- dc %>% filter(!is.na(tech_itt), !is.na(aox_duur))
f1a <- ggplot(fd %>% filter(!is.na(delta_lvef)), aes(aox_duur, delta_lvef, colour = tech_itt, fill = tech_itt)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey50") + geom_point(alpha = .6) +
  geom_smooth(method = "lm", formula = y ~ x, alpha = .15) + scale_colour_manual(values = kl, labels = lab) +
  scale_fill_manual(values = kl, labels = lab) +
  labs(x = "Aortic cross-clamp time (min)", y = "Change in LVEF (percentage points)", title = "A") + basis
f1b <- ggplot(fd %>% filter(!is.na(post_ck), post_ck > 0), aes(aox_duur, post_ck, colour = tech_itt, fill = tech_itt)) +
  geom_point(alpha = .6) + geom_smooth(method = "lm", formula = y ~ x, alpha = .15) + scale_y_log10() +
  scale_colour_manual(values = kl, labels = lab) + scale_fill_manual(values = kl, labels = lab) +
  labs(x = "Aortic cross-clamp time (min)", y = "Peak CK within 48 h (log scale)", title = "B") + basis
figs2 <- lapply(bio, function(b) {
  y <- paste0("post_", b); dd <- dc %>% filter(!is.na(tech_itt), !is.na(delta_lvef), !is.na(.data[[y]]), .data[[y]] > 0)
  if (nrow(dd) < 8) return(NULL)
  ggplot(dd, aes(.data[[y]], delta_lvef, colour = tech_itt)) + geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
    geom_point(alpha = .7) + geom_smooth(aes(group = 1), method = "lm", formula = y ~ x, colour = "black", alpha = .15) +
    scale_x_log10() + scale_colour_manual(values = kl, labels = lab) +
    labs(x = paste("Peak", toupper(b), "within 48 h (log scale)"), y = "Change in LVEF (percentage points)") + basis
})
pdf(file.path(out_dir, "figuren_definitief.pdf"), width = 7, height = 5.5)
print(f1a); print(f1b); for (f in figs2) if (!is.null(f)) print(f)
dev.off()
ggsave(file.path(out_dir, "fig1A_klemtijd_LVEF.png"), f1a, width = 7, height = 5.5, dpi = 300)
ggsave(file.path(out_dir, "fig1B_klemtijd_CK.png"), f1b, width = 7, height = 5.5, dpi = 300)

###############################################################################
# D9. ROBUUSTHEID: periode-effect, overlap klemtijd, propensity-weging,
#     ontbrekende echo's, figuur, composiet, E-value en Bayesiaanse kansen
###############################################################################
cat("\n>> D9. Robuustheidsanalyses ...\n"); flush.console()
dc$ok_jaar_num <- if ("interv_datum" %in% names(dc)) as.numeric(format(dc$interv_datum, "%Y")) +
  (as.numeric(format(dc$interv_datum, "%j")) - 1) / 365.25 else NA_real_
lvef_basis <- c("delta_lvef", "pre_lvef", "tdub", "es2")

## D9a. Trend in de tijd BINNEN elke techniek (ITT). Geen trend binnen het
##      cardioplegie-tijdperk maakt een algemeen periode-effect minder waarschijnlijk.
res_D9a <- list()
for (tg in c("cardioplegie", "kloppend_hart")) {
  d0 <- dc[!is.na(dc$tech_itt) & dc$tech_itt == tg & !is.na(dc$ok_jaar_num), ]
  specs <- list(
    list(u = "LVEF-verandering (pp per jaar)", y = "delta_lvef", x = "pre_lvef + tdub + es2", lg = FALSE),
    list(u = "LVEF-verandering, + klemtijd (pp per jaar)", y = "delta_lvef", x = "pre_lvef + tdub + es2 + aox30", lg = FALSE),
    list(u = "piek CK (ratio per jaar)", y = "log_post_ck", x = "es2", lg = TRUE),
    list(u = "piek CK, + klemtijd (ratio per jaar)", y = "log_post_ck", x = "es2 + aox30", lg = TRUE),
    list(u = "piek CK-MB (ratio per jaar)", y = "log_post_ck_mb", x = "es2", lg = TRUE),
    list(u = "klemtijd (min per jaar)", y = "aox_duur", x = "1", lg = FALSE))
  for (s in specs) {
    if (!s$y %in% names(d0)) next
    vv <- unique(c(s$y, "ok_jaar_num", setdiff(all.vars(as.formula(paste("~", s$x))), character(0))))
    dd <- d0[complete.cases(d0[, vv]), ]
    if (nrow(dd) < 10) next
    tt <- tidy(lm(as.formula(paste(s$y, "~ ok_jaar_num +", s$x)), dd), conf.int = TRUE) %>% filter(term == "ok_jaar_num")
    tf <- if (s$lg) exp else identity
    res_D9a[[length(res_D9a) + 1]] <- tibble(techniek = tg, uitkomst = s$u, n = nrow(dd),
      jaren = sprintf("%.0f-%.0f", floor(min(dd$ok_jaar_num)), floor(max(dd$ok_jaar_num))),
      effect_per_jaar = tf(tt$estimate), ci_laag = tf(tt$conf.low), ci_hoog = tf(tt$conf.high), p = tt$p.value)
  }
  # veranderde de klemtijd-helling over de jaren? (interactie klemtijd x jaar)
  dd <- d0[complete.cases(d0[, c(lvef_basis, "aox30", "ok_jaar_num")]), ]
  if (nrow(dd) >= 15) {
    tt <- tidy(lm(delta_lvef ~ aox30 * ok_jaar_num + pre_lvef + tdub + es2, dd)) %>% filter(term == "aox30:ok_jaar_num")
    res_D9a[[length(res_D9a) + 1]] <- tibble(techniek = tg, uitkomst = "verandering klemtijd-LVEF-helling per jaar (interactie)",
      n = nrow(dd), jaren = NA, effect_per_jaar = tt$estimate, ci_laag = NA, ci_hoog = NA, p = tt$p.value)
  }
}
tab_D9a <- bind_rows(res_D9a); schrijf(tab_D9a, "D9a_trend_binnen_techniek")

## D9b. Klemtijd x techniek alleen binnen het OVERLAPPENDE klemtijdbereik
aox_cp <- dc$aox_duur[!is.na(dc$tech_itt) & dc$tech_itt == "cardioplegie"]
aox_kh <- dc$aox_duur[!is.na(dc$tech_itt) & dc$tech_itt == "kloppend_hart"]
bereiken <- list(
  volledig = c(-Inf, Inf),
  gedeeld_min_max = c(max(min(aox_cp, na.rm = TRUE), min(aox_kh, na.rm = TRUE)), min(max(aox_cp, na.rm = TRUE), max(aox_kh, na.rm = TRUE))),
  gedeeld_p10_p90 = c(max(quantile(aox_cp, .10, na.rm = TRUE), quantile(aox_kh, .10, na.rm = TRUE)),
                      min(quantile(aox_cp, .90, na.rm = TRUE), quantile(aox_kh, .90, na.rm = TRUE))),
  klem_minstens_30min = c(30, Inf))
res_D9b <- list()
for (def in c("ITT", "AT")) for (bn in names(bereiken)) for (y in c("delta_lvef", "log_post_ck", "log_post_ck_mb")) {
  if (!y %in% names(dc)) next
  b <- bereiken[[bn]]; tv <- definities[[def]]; extra <- if (y == "delta_lvef") c("pre_lvef", "tdub") else character(0)
  dd <- dc[complete.cases(dc[, c(y, "aox30", "aox_duur", "es2", tv, extra)]), ]
  dd <- dd[dd$aox_duur >= b[1] & dd$aox_duur <= b[2], ]; dd$tech <- dd[[tv]]
  if (nrow(dd) < 15 || length(unique(dd$tech)) < 2 || min(table(dd$tech)) < 5) next
  r <- klem_fit(dd, y, extra); lg <- grepl("^log_", y); tf <- if (lg) exp else identity
  res_D9b[[length(res_D9b) + 1]] <- tibble(definitie = def, bereik = bn,
    min_max = if (is.finite(b[1]) || is.finite(b[2])) sprintf("%.0f-%.0f min", max(b[1], 0), min(b[2], max(dc$aox_duur, na.rm = TRUE))) else "alle",
    uitkomst = if (lg) sub("log_post_", "piek ", y) else "LVEF-verandering",
    n_cp = sum(dd$tech == "cardioplegie"), n_kh = sum(dd$tech == "kloppend_hart"),
    helling_cp = tf(r$tr$aox30.trend[1]), helling_kh = tf(r$tr$aox30.trend[2]), p_interactie = r$p)
}
tab_D9b <- bind_rows(res_D9b); schrijf(tab_D9b, "D9b_klemtijd_overlappend_bereik")

## D9c. Propensity-weging (overlap weights; ITT). Logistisch PS-model op preoperatieve kenmerken.
ps_vars <- intersect(c("es2", "leeftijd_operatie", "geslacht", "bijk", "pre_lvef", "cardiochir_eerder"), names(dc))
dp <- dc[!is.na(dc$tech_itt), ]
for (v in ps_vars) if (is.numeric(dp[[v]])) {          # ontbrekende covariaten: mediaan (alleen voor het PS-model)
  dp[[paste0(v, "_ps")]] <- ifelse(is.na(dp[[v]]), median(dp[[v]], na.rm = TRUE), dp[[v]]) } else {
  x <- as.character(dp[[v]]); x[is.na(x)] <- names(which.max(table(x))); dp[[paste0(v, "_ps")]] <- factor(x) }
dp$z <- as.integer(dp$tech_itt == "kloppend_hart")
ps_f <- as.formula(paste("z ~", paste(paste0(ps_vars, "_ps"), collapse = " + ")))
dp$ps <- fitted(glm(ps_f, family = binomial, data = dp))
dp$w_ow <- ifelse(dp$z == 1, 1 - dp$ps, dp$ps)                     # overlap weights
dp$w_iptw <- ifelse(dp$z == 1, mean(dp$z) / dp$ps, (1 - mean(dp$z)) / (1 - dp$ps))   # gestabiliseerde IPTW
dp$w_iptw <- pmin(dp$w_iptw, quantile(dp$w_iptw, .99))           # afkappen op p99
smd <- function(x, z, w) {
  if (!is.numeric(x)) x <- as.numeric(x == names(which.max(table(x))))
  m1 <- weighted.mean(x[z == 1], w[z == 1]); m0 <- weighted.mean(x[z == 0], w[z == 0])
  s <- sqrt((var(x[z == 1]) + var(x[z == 0])) / 2); (m1 - m0) / s }
tab_D9c_bal <- bind_rows(lapply(ps_vars, function(v) { x <- dp[[paste0(v, "_ps")]]
  tibble(covariaat = v, SMD_ongewogen = smd(x, dp$z, rep(1, nrow(dp))),
         SMD_overlap = smd(x, dp$z, dp$w_ow), SMD_IPTW = smd(x, dp$z, dp$w_iptw)) }))
ess <- function(w) sum(w)^2 / sum(w^2)
cat("\nPropensity score: bereik CP", sprintf("%.2f-%.2f", min(dp$ps[dp$z == 0]), max(dp$ps[dp$z == 0])),
    "| KH", sprintf("%.2f-%.2f", min(dp$ps[dp$z == 1]), max(dp$ps[dp$z == 1])),
    "| effectieve n (overlap) CP", round(ess(dp$w_ow[dp$z == 0]), 1), "KH", round(ess(dp$w_ow[dp$z == 1]), 1), "\n")
wfit <- function(f, dd, wv, term) {
  m <- lm(f, dd, weights = dd[[wv]])
  V <- if (heeft("sandwich")) sandwich::vcovHC(m, type = "HC1") else vcov(m)
  est <- coef(m)[[term]]; se <- sqrt(V[term, term]); dfr <- m$df.residual
  c(est = est, l = est - qt(.975, dfr) * se, h = est + qt(.975, dfr) * se, p = 2 * pt(-abs(est / se), dfr))
}
dp$tech <- dp$tech_itt
res_D9c <- list()
for (wv in c("w_ow", "w_iptw")) {
  wn <- c(w_ow = "overlap weights", w_iptw = "IPTW (gestabiliseerd)")[[wv]]
  specs <- list(
    list(u = "LVEF-verandering: verschil KH-CP (pp)", f = delta_lvef ~ tech + pre_lvef + tdub + es2, v = c(lvef_basis), t = kk, lg = FALSE),
    list(u = "piek CK: ratio KH/CP", f = log_post_ck ~ tech + es2, v = c("log_post_ck", "es2"), t = kk, lg = TRUE),
    list(u = "piek CK-MB: ratio KH/CP", f = log_post_ck_mb ~ tech + es2, v = c("log_post_ck_mb", "es2"), t = kk, lg = TRUE),
    list(u = "LVEF: interactie klemtijd x techniek (pp per 30 min)", f = delta_lvef ~ aox30 * tech + pre_lvef + tdub + es2,
         v = c(lvef_basis, "aox30"), t = "aox30:techkloppend_hart", lg = FALSE),
    list(u = "CK: interactie klemtijd x techniek (ratio per 30 min)", f = log_post_ck ~ aox30 * tech + es2,
         v = c("log_post_ck", "es2", "aox30"), t = "aox30:techkloppend_hart", lg = TRUE))
  for (s in specs) {
    if (!all(s$v %in% names(dp))) next
    dd <- dp[complete.cases(dp[, s$v]), ]; r <- wfit(s$f, dd, wv, s$t); tf <- if (s$lg) exp else identity
    res_D9c[[length(res_D9c) + 1]] <- tibble(weging = wn, analyse = s$u, n = nrow(dd),
      schatting = tf(r[["est"]]), ci_laag = tf(r[["l"]]), ci_hoog = tf(r[["h"]]), p = r[["p"]])
  }
}
tab_D9c <- bind_rows(res_D9c); schrijf(tab_D9c, "D9c_propensity_gewogen"); schrijf(tab_D9c_bal, "D9c_balans_covariaten")

## D9d. Selectie door ontbrekende echo's
dc$echopaar <- as.integer(!is.na(dc$delta_lvef))
dc$dood30_i <- ja(dc$x30d_mortaliteit)
dc$card_dysf_i <- if ("post_op_cardiale_dysfunctie" %in% names(dc)) ja(dc$post_op_cardiale_dysfunctie) else NA
tab_D9d <- dc %>% filter(!is.na(tech_itt)) %>% group_by(tech_itt, echopaar) %>%
  summarise(n = n(), es2 = mq(es2), klemtijd = mq(aox_duur), piek_ck = mq(post_ck),
            dood30 = sprintf("%d (%.0f%%)", sum(dood30_i, na.rm = TRUE), 100 * mean(dood30_i, na.rm = TRUE)),
            cardiale_dysfunctie = sprintf("%d (%.0f%%)", sum(card_dysf_i, na.rm = TRUE), 100 * mean(card_dysf_i, na.rm = TRUE)),
            .groups = "drop")
schrijf(tab_D9d, "D9d_met_vs_zonder_echopaar")
# Gevoeligheid 1: inverse-probability-of-observation weighting (IPOW)
mis_vars <- intersect(c("tech_itt", "es2", "aox30", "bijk", "leeftijd_operatie", "dood30_i", "card_dysf_i"), names(dc))
dm <- dc[!is.na(dc$tech_itt), ]
for (v in setdiff(mis_vars, "tech_itt")) dm[[v]][is.na(dm[[v]])] <- median(dm[[v]], na.rm = TRUE)
p_obs <- fitted(glm(as.formula(paste("echopaar ~", paste(mis_vars, collapse = " + "))), family = binomial, data = dm))
dm$w_obs <- pmin(1 / p_obs, quantile(1 / p_obs, .99)); dm$tech <- dm$tech_itt
res_D9d2 <- list()
dd <- dm[complete.cases(dm[, c(lvef_basis, "aox30")]) & dm$echopaar == 1, ]
r1 <- wfit(delta_lvef ~ tech + pre_lvef + tdub + es2, dd, "w_obs", kk)
r2 <- wfit(delta_lvef ~ aox30 * tech + pre_lvef + tdub + es2, dd, "w_obs", "aox30:techkloppend_hart")
res_D9d2[[1]] <- tibble(methode = "IPOW (gewogen naar kans op echopaar)", analyse = "verschil KH-CP (pp)", n = nrow(dd),
  schatting = r1[["est"]], ci_laag = r1[["l"]], ci_hoog = r1[["h"]], p = r1[["p"]])
res_D9d2[[2]] <- tibble(methode = "IPOW (gewogen naar kans op echopaar)", analyse = "interactie klemtijd x techniek (pp per 30 min)",
  n = nrow(dd), schatting = r2[["est"]], ci_laag = r2[["l"]], ci_hoog = r2[["h"]], p = r2[["p"]])
# Gevoeligheid 2: multiple imputation (mice, pmm, m = 20) van de ontbrekende LVEF-verandering
if (heeft("mice")) {
  mi_d <- dc %>% filter(!is.na(tech_itt)) %>%
    transmute(delta_lvef, pre_lvef, tdub = ifelse(is.na(tdub) & is.na(delta_lvef), ref_t, tdub),
              tech = tech_itt, es2, aox30, bijk, log_post_ck, dood30_i, card_dysf_i = as.numeric(card_dysf_i))
  imp <- tryCatch(suppressWarnings(mice::mice(mi_d, m = 20, method = "pmm", seed = 2022, printFlag = FALSE)), error = function(e) NULL)
  if (!is.null(imp)) {
    # pooling via Rubin's rules; BI zelf berekend (kolomnamen verschillen tussen mice-versies)
    pl <- function(f, term) {
      s <- as.data.frame(summary(mice::pool(with(imp, lm(as.formula(f))))))
      s <- s[as.character(s$term) == term, ][1, ]
      est <- as.numeric(s$estimate); se <- as.numeric(s$std.error)
      dfr <- if ("df" %in% names(s)) as.numeric(s$df) else Inf
      q <- if (is.finite(dfr) && dfr > 0) qt(.975, dfr) else qnorm(.975)
      c(est = est, l = est - q * se, h = est + q * se, p = as.numeric(s$p.value)) }
    mi_res <- tryCatch(list(m1 = pl("delta_lvef ~ tech + pre_lvef + tdub + es2", kk),
                            m2 = pl("delta_lvef ~ aox30 * tech + pre_lvef + tdub + es2", "aox30:techkloppend_hart")),
                       error = function(e) { cat("Multiple imputation overgeslagen:", conditionMessage(e), "\n"); NULL })
    if (!is.null(mi_res)) {
      m1 <- mi_res$m1; m2 <- mi_res$m2
      res_D9d2[[3]] <- tibble(methode = "multiple imputation (m = 20)", analyse = "verschil KH-CP (pp)", n = nrow(mi_d),
        schatting = m1[["est"]], ci_laag = m1[["l"]], ci_hoog = m1[["h"]], p = m1[["p"]])
      res_D9d2[[4]] <- tibble(methode = "multiple imputation (m = 20)", analyse = "interactie klemtijd x techniek (pp per 30 min)",
        n = nrow(mi_d), schatting = m2[["est"]], ci_laag = m2[["l"]], ci_hoog = m2[["h"]], p = m2[["p"]])
    }
  }
}
tab_D9d2 <- bind_rows(res_D9d2); schrijf(tab_D9d2, "D9d2_ontbrekende_echos_IPOW_MI")

## D9e. Figuur: voorspelde waarde (95%-BI) tegen klemtijd per techniek (ITT), binnen het waargenomen bereik
pred_lijn <- function(y, extra, lg) {
  dd <- dc[complete.cases(dc[, c(y, "aox30", "aox_duur", "es2", "tech_itt", extra)]), ]; dd$tech <- dd$tech_itt
  m <- lm(as.formula(paste(y, "~ aox30 * tech + es2", if (length(extra)) paste("+", paste(extra, collapse = " + ")) else "")), dd)
  nd <- bind_rows(lapply(levels(dd$tech), function(tg) { r <- range(dd$aox_duur[dd$tech == tg])
    tibble(tech = factor(tg, levels = levels(dd$tech)), aox_duur = seq(r[1], r[2], length.out = 60)) }))
  nd$aox30 <- nd$aox_duur / 30; nd$es2 <- mean(dd$es2)
  if ("pre_lvef" %in% extra) nd$pre_lvef <- mean(dd$pre_lvef)
  if ("tdub" %in% extra) nd$tdub <- ref_t
  pr <- predict(m, nd, interval = "confidence"); nd$fit <- pr[, 1]; nd$lwr <- pr[, 2]; nd$upr <- pr[, 3]
  if (lg) nd[c("fit", "lwr", "upr")] <- lapply(nd[c("fit", "lwr", "upr")], exp)
  list(nd = nd, dd = dd)
}
p1 <- pred_lijn("delta_lvef", c("pre_lvef", "tdub"), FALSE); p2 <- pred_lijn("log_post_ck", character(0), TRUE)
f9a <- ggplot(p1$nd, aes(aox_duur, fit, colour = tech, fill = tech)) + geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
  geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = .15, colour = NA) + geom_line(linewidth = 1) +
  geom_rug(data = p1$dd, aes(x = aox_duur, colour = tech), inherit.aes = FALSE, sides = "b", alpha = .6) +
  scale_colour_manual(values = kl, labels = lab) + scale_fill_manual(values = kl, labels = lab) +
  labs(x = "Aortic cross-clamp time (min)", y = "Adjusted change in LVEF (percentage points)", title = "A") + basis
f9b <- ggplot(p2$nd, aes(aox_duur, fit, colour = tech, fill = tech)) +
  geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = .15, colour = NA) + geom_line(linewidth = 1) +
  geom_rug(data = p2$dd, aes(x = aox_duur, colour = tech), inherit.aes = FALSE, sides = "b", alpha = .6) + scale_y_log10() +
  scale_colour_manual(values = kl, labels = lab) + scale_fill_manual(values = kl, labels = lab) +
  labs(x = "Aortic cross-clamp time (min)", y = "Adjusted peak CK within 48 h (U/L, log scale)", title = "B") + basis
pdf(file.path(out_dir, "fig_D9e_voorspelde_lijnen.pdf"), width = 7, height = 5.5); print(f9a); print(f9b); dev.off()
ggsave(file.path(out_dir, "fig_D9eA_klemtijd_LVEF_model.png"), f9a, width = 7, height = 5.5, dpi = 300)
ggsave(file.path(out_dir, "fig_D9eB_klemtijd_CK_model.png"), f9b, width = 7, height = 5.5, dpi = 300)

## D9f. Composiet klinische myocarduitkomst (cardiale dysfunctie, ECMO, postop-MI of 30-dagenmortaliteit)
comp_v <- intersect(c("post_op_cardiale_dysfunctie", "ecmo_opname", "postop_mi", "x30d_mortaliteit"), names(dc))
dc$composiet <- as.integer(rowSums(sapply(comp_v, function(v) ja(dc[[v]]) == 1), na.rm = TRUE) > 0)
res_D9f <- list()
for (def in names(definities)) {
  tv <- definities[[def]]; dd <- dc[!is.na(dc[[tv]]) & !is.na(dc$es2), ]; dd$tech <- dd[[tv]]; dd$y <- dd$composiet
  ev <- tapply(dd$y, dd$tech, sum); nn <- table(dd$tech); r <- firth(y ~ tech + es2, dd)
  bq <- bayes(r$b[[kk]], r$se[[kk]], prior_sd_sceptisch)
  res_D9f[[length(res_D9f) + 1]] <- tibble(definitie = def, componenten = paste(comp_v, collapse = " / "),
    cp = sprintf("%d/%d (%.0f%%)", ev[["cardioplegie"]], nn[["cardioplegie"]], 100 * ev[["cardioplegie"]] / nn[["cardioplegie"]]),
    kh = sprintf("%d/%d (%.0f%%)", ev[["kloppend_hart"]], nn[["kloppend_hart"]], 100 * ev[["kloppend_hart"]] / nn[["kloppend_hart"]]),
    OR = exp(r$b[[kk]]), ci_laag = exp(r$ci_l[[kk]]), ci_hoog = exp(r$ci_h[[kk]]), p = r$p[[kk]],
    P_OR_kl1_sceptisch = bq[["p_kleiner_0"]])
}
tab_D9f <- bind_rows(res_D9f); schrijf(tab_D9f, "D9f_composiet_klinisch")

## D9g. E-value (VanderWeele & Ding 2017): hoe sterk moet onbekende confounding zijn
##      om het techniekeffect bij een klemtijd van 120 min (mediaan cardioplegie) te verklaren?
evalue_rr <- function(rr) { if (is.na(rr)) return(NA); if (rr < 1) rr <- 1 / rr; rr + sqrt(rr * (rr - 1)) }
dd <- dc[complete.cases(dc[, c(lvef_basis, "aox30", "tech_itt")]), ]; dd$tech <- dd$tech_itt
m <- lm(delta_lvef ~ aox30 * tech + pre_lvef + tdub + es2, dd)
em <- as.data.frame(summary(emmeans(m, ~ tech, at = list(aox30 = 4, pre_lvef = mean(dd$pre_lvef), tdub = ref_t)), infer = TRUE))
dif <- em$emmean[2] - em$emmean[1]; se_d <- sqrt(sum(em$SE^2)); sdy <- sigma(m)
ci_dicht <- if (dif > 0) max(0, dif - 1.96 * se_d) else min(0, dif + 1.96 * se_d)
dd2 <- dc[complete.cases(dc[, c("log_post_ck", "aox30", "es2", "tech_itt")]), ]; dd2$tech <- dd2$tech_itt
m2 <- lm(log_post_ck ~ aox30 * tech + es2, dd2)
c2 <- as.data.frame(summary(contrast(emmeans(m2, ~ tech, at = list(aox30 = 4)), "revpairwise"), infer = TRUE))
rr_ck <- exp(c2$estimate); rr_ck_ci <- exp(c2$upper.CL)
tab_D9g <- tibble(
  uitkomst = c("LVEF-verandering bij 120 min klemtijd (KH - CP, pp)", "piek CK bij 120 min klemtijd (ratio KH/CP)"),
  schatting = c(dif, rr_ck), ci_laag = c(dif - 1.96 * se_d, exp(c2$lower.CL)), ci_hoog = c(dif + 1.96 * se_d, exp(c2$upper.CL)),
  E_value_schatting = c(evalue_rr(exp(0.91 * dif / sdy)), evalue_rr(rr_ck)),
  E_value_BI_grens = c(if (ci_dicht == 0) 1 else evalue_rr(exp(0.91 * ci_dicht / sdy)), if (rr_ck_ci >= 1) 1 else evalue_rr(rr_ck_ci)))
schrijf(tab_D9g, "D9g_E_value")

## D9h. Bayesiaanse kans dat de klemtijd-helling bij kloppend hart gunstiger is (ITT, normale benadering)
res_D9h <- list()
for (sp in list(list(u = "LVEF (pp per 30 min)", m = m, gunst = 1), list(u = "CK (log-ratio per 30 min)", m = m2, gunst = -1))) {
  tt <- tidy(sp$m) %>% filter(term == "aox30:techkloppend_hart")
  priors <- c(vaag = 100, sceptisch = if (sp$gunst == 1) 2 else 0.15)
  for (pn in names(priors)) {
    bq <- bayes(tt$estimate, tt$std.error, priors[[pn]])
    pg <- if (sp$gunst == 1) 1 - bq[["p_kleiner_0"]] else bq[["p_kleiner_0"]]
    res_D9h[[length(res_D9h) + 1]] <- tibble(uitkomst = sp$u, prior = pn, prior_sd = priors[[pn]],
      posterior = bq[["post"]], cri_laag = bq[["laag"]], cri_hoog = bq[["hoog"]], P_helling_KH_gunstiger = pg)
  }
}
tab_D9h <- bind_rows(res_D9h); schrijf(tab_D9h, "D9h_bayes_interactie")

###############################################################################
# D10. ISCHEMIETIJD ALS BLOOTSTELLING (mechanisme)
#   Kloppend hart + CABG/klep = hybride: het CABG/klepdeel onder cardioplegie,
#   dus de klemtijd telt als ischemietijd (conservatief: bovengrens).
#   Kloppend hart, geïsoleerde boog, niet omgezet: geen ischemie (0 min).
#   Cardioplegie (incl. omgezette patiënten; as-treated): klemtijd = ischemietijd.
###############################################################################
cat("\n>> D10. Ischemietijd ...\n"); flush.console()
dc$strategie <- factor(with(dc, ifelse(is.na(tech_at) | is.na(bijk), NA,
  ifelse(tech_at == "cardioplegie", "cardioplegie",
  ifelse(bijk == 1, "KH_hybride", "KH_geisoleerd")))), levels = c("cardioplegie", "KH_hybride", "KH_geisoleerd"))
dc$isch_tijd <- with(dc, ifelse(is.na(strategie), NA, ifelse(strategie == "KH_geisoleerd", 0, aox_duur)))
dc$isch30 <- dc$isch_tijd / 30
dc$kh_at <- as.integer(dc$tech_at == "kloppend_hart")
# ITT (hoofdanalyse): strategie naar toewijzing; ischemietijd blijft de werkelijke (omgezette patiënten: klemtijd)
dc$strategie_itt <- factor(with(dc, ifelse(is.na(tech_itt) | is.na(bijk), NA,
  ifelse(tech_itt == "cardioplegie", "cardioplegie",
  ifelse(bijk == 1, "KH_hybride", "KH_geisoleerd")))), levels = c("cardioplegie", "KH_hybride", "KH_geisoleerd"))
dc$kh_itt <- as.integer(dc$tech_itt == "kloppend_hart")

tab_D10a <- bind_rows(
  dc %>% filter(!is.na(strategie_itt)) %>% mutate(definitie = "ITT", strategie = strategie_itt),
  dc %>% filter(!is.na(strategie)) %>% mutate(definitie = "AT"),
  dc %>% filter(!is.na(strategie), is.na(omgezet) | omgezet == 0) %>% mutate(definitie = "PP")) %>% group_by(definitie, strategie) %>%
  summarise(n = n(), omgezet = sum(omgezet, na.rm = TRUE), klemtijd = mq(aox_duur), ischemietijd = mq(isch_tijd),
            circ_arrest = mq(circ_arrest_duur), es2 = mq(es2), n_echopaar = sum(!is.na(delta_lvef)), .groups = "drop")
tab_D10a <- tab_D10a %>% arrange(match(definitie, c("ITT", "AT", "PP")))
schrijf(tab_D10a, "D10a_ischemietijd_per_strategie")

uitk <- list(
  list(u = "LVEF-verandering (pp)", y = "delta_lvef", x = c("pre_lvef", "tdub", "es2"), lg = FALSE),
  list(u = "piek CK (ratio)", y = "log_post_ck", x = "es2", lg = TRUE),
  list(u = "piek CK-MB (ratio)", y = "log_post_ck_mb", x = "es2", lg = TRUE))
res_D10b <- list(); res_D10c <- list()
for (sel in c("ITT", "AT", "PP")) for (s in uitk) {
  if (!s$y %in% names(dc)) next
  d0 <- dc
  if (sel == "ITT") { d0$strategie <- d0$strategie_itt; d0$kh_at <- d0$kh_itt }
  dd <- d0[complete.cases(d0[, c(s$y, s$x, "isch30", "strategie")]), ]
  if (sel == "PP") dd <- dd[is.na(dd$omgezet) | dd$omgezet == 0, ]   # PP: omgezette patiënten uitgesloten
  tf <- if (s$lg) exp else identity; cv <- paste(s$x, collapse = " + ")
  lab_s <- c(ITT = "ITT (hoofdanalyse)", AT = "as-treated", PP = "per-protocol (zonder omgezette patiënten)")[[sel]]
  # 1) totaal effect kloppend hart (zonder ischemietijd), 2) idem + ischemietijd, 3) gemeenschappelijke dosis-respons
  m1 <- lm(as.formula(paste(s$y, "~ kh_at +", cv)), dd)
  m2 <- lm(as.formula(paste(s$y, "~ kh_at + isch30 +", cv)), dd)
  t1 <- tidy(m1, conf.int = TRUE) %>% filter(term == "kh_at"); t2 <- tidy(m2, conf.int = TRUE)
  tk <- t2 %>% filter(term == "kh_at"); ti <- t2 %>% filter(term == "isch30")
  # 4) zelfde helling per 30 min ischemie bij cardioplegie en hybride? (alleen patiënten met ischemie > 0)
  d4 <- dd[dd$strategie != "KH_geisoleerd", ]; d4$hyb <- as.integer(d4$strategie == "KH_hybride")
  p_sl <- NA; sl_cp <- NA; sl_hy <- NA; ci_cp <- NA; ci_hy <- NA
  if (sum(d4$hyb) >= 5) {
    m4 <- lm(as.formula(paste(s$y, "~ isch30 * hyb +", cv)), d4); cf <- coef(m4); V <- vcov(m4)
    p_sl <- tidy(m4) %>% filter(term == "isch30:hyb") %>% pull(p.value)
    q <- qt(.975, df.residual(m4))
    e_cp <- cf[["isch30"]]; s_cp <- sqrt(V["isch30", "isch30"])
    e_hy <- cf[["isch30"]] + cf[["isch30:hyb"]]
    s_hy <- sqrt(V["isch30", "isch30"] + V["isch30:hyb", "isch30:hyb"] + 2 * V["isch30", "isch30:hyb"])
    sl_cp <- tf(e_cp); sl_hy <- tf(e_hy)
    ci_cp <- sprintf("%.2f tot %.2f", tf(e_cp - q * s_cp), tf(e_cp + q * s_cp))
    ci_hy <- sprintf("%.2f tot %.2f", tf(e_hy - q * s_hy), tf(e_hy + q * s_hy))
  }
  res_D10b[[length(res_D10b) + 1]] <- tibble(selectie = lab_s, uitkomst = s$u, n = nrow(dd),
    KH_effect_totaal = tf(t1$estimate), KH_totaal_ci = sprintf("%.2f tot %.2f", tf(t1$conf.low), tf(t1$conf.high)), KH_totaal_p = t1$p.value,
    KH_effect_na_ischemietijd = tf(tk$estimate), KH_na_isch_ci = sprintf("%.2f tot %.2f", tf(tk$conf.low), tf(tk$conf.high)), KH_na_isch_p = tk$p.value,
    per_30min_ischemie = tf(ti$estimate), isch_ci = sprintf("%.2f tot %.2f", tf(ti$conf.low), tf(ti$conf.high)), isch_p = ti$p.value,
    helling_cp = sl_cp, helling_cp_ci = ci_cp, helling_hybride = sl_hy, helling_hybride_ci = ci_hy, p_gelijke_helling = p_sl)
  # 5) drie strategieën naast elkaar (gecorrigeerd), t.o.v. cardioplegie
  m5 <- lm(as.formula(paste(s$y, "~ strategie +", cv)), dd)
  t5 <- tidy(m5, conf.int = TRUE) %>% filter(grepl("^strategie", term))
  nn <- table(dd$strategie)
  res_D10c[[length(res_D10c) + 1]] <- tibble(selectie = lab_s, uitkomst = s$u,
    vergelijking = sub("strategie", "", t5$term), n_groep = as.integer(nn[sub("strategie", "", t5$term)]),
    n_cardioplegie = as.integer(nn[["cardioplegie"]]),
    verschil_of_ratio_vs_cp = tf(t5$estimate), ci_laag = tf(t5$conf.low), ci_hoog = tf(t5$conf.high), p = t5$p.value)
}
tab_D10b <- bind_rows(res_D10b); tab_D10c <- bind_rows(res_D10c)
schrijf(tab_D10b, "D10b_ischemietijd_mechanisme"); schrijf(tab_D10c, "D10c_drie_strategieen")

# D10d. Figuur: uitkomst tegen ischemietijd, gekleurd per strategie, met één gezamenlijke lijn
ks <- c(cardioplegie = "#B2182B", KH_hybride = "#6A51A3", KH_geisoleerd = "#2166AC")
ls <- c(cardioplegie = "Cardioplegic arrest", KH_hybride = "Beating heart + concomitant (hybrid)",
        KH_geisoleerd = "Beating heart, isolated arch")
f10a <- ggplot(dc %>% filter(!is.na(strategie), !is.na(delta_lvef)), aes(isch_tijd, delta_lvef)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
  geom_smooth(method = "lm", formula = y ~ x, colour = "black", fill = "grey70") +
  geom_point(aes(colour = strategie), alpha = .75, size = 2) + scale_colour_manual(values = ks, labels = ls) +
  labs(x = "Myocardial ischaemic time (min)", y = "Change in LVEF (percentage points)", title = "A") +
  basis + guides(colour = guide_legend(nrow = 2))
f10b <- ggplot(dc %>% filter(!is.na(strategie), !is.na(post_ck), post_ck > 0), aes(isch_tijd, post_ck)) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "black", fill = "grey70") +
  geom_point(aes(colour = strategie), alpha = .75, size = 2) + scale_y_log10() +
  scale_colour_manual(values = ks, labels = ls) +
  labs(x = "Myocardial ischaemic time (min)", y = "Peak CK within 48 h (U/L, log scale)", title = "B") +
  basis + guides(colour = guide_legend(nrow = 2))
pdf(file.path(out_dir, "fig_D10_ischemietijd.pdf"), width = 7.5, height = 6); print(f10a); print(f10b); dev.off()
ggsave(file.path(out_dir, "fig_D10A_ischemietijd_LVEF.png"), f10a, width = 7.5, height = 6, dpi = 300)
ggsave(file.path(out_dir, "fig_D10B_ischemietijd_CK.png"), f10b, width = 7.5, height = 6, dpi = 300)

###############################################################################
# D11. LANGE / ZWARE OPERATIES (ITT = hoofdanalyse; as-treated en per-protocol = gevoeligheid)
#   A) cardioplegie met klemtijd > 150 min vs alle kloppend-hartpatiënten (vertekend: ter illustratie)
#   B) eerlijker: alleen het langste derde van de operaties op pomptijd (ECC-tijd, techniek-onafhankelijk)
###############################################################################
vergelijk <- function(dd, label, tv = "tech_itt") {
  dd$tech <- dd[[tv]]; dd <- dd[!is.na(dd$tech), ]
  cat("\n==================", label, "==================\n")
  besch <- as.data.frame(dd %>% group_by(tech) %>% summarise(n = n(), klemtijd = mq(aox_duur), pomptijd = mq(ecc_duur),
    es2 = mq(es2), bijkomend = sum(bijk, na.rm = TRUE), lvef_verandering = mq(delta_lvef), n_echo = sum(!is.na(delta_lvef)),
    piek_ck = mq(post_ck), piek_ckmb = mq(post_ck_mb), composiet = sum(composiet, na.rm = TRUE),
    dood30 = sum(dood30_i, na.rm = TRUE), .groups = "drop"))
  print(besch, row.names = FALSE)
  res <- list()
  d1 <- dd[complete.cases(dd[, c("delta_lvef", "pre_lvef", "tdub", "es2", "bijk")]), ]
  if (length(unique(d1$tech)) == 2 && min(table(d1$tech)) >= 5) {
    t <- tidy(lm(delta_lvef ~ tech + pre_lvef + tdub + es2 + bijk, d1), conf.int = TRUE) %>% filter(term == kk)
    res[[1]] <- tibble(vergelijking = label, uitkomst = "LVEF-verschil KH - CP (pp)", n = nrow(d1),
                       schatting = t$estimate, ci_laag = t$conf.low, ci_hoog = t$conf.high, p = t$p.value) }
  for (b in c("ck", "ck_mb")) { y <- paste0("log_post_", b); d2 <- dd[complete.cases(dd[, c(y, "es2", "bijk")]), ]
    if (length(unique(d2$tech)) == 2 && min(table(d2$tech)) >= 5) {
      t <- tidy(lm(as.formula(paste(y, "~ tech + es2 + bijk")), d2), conf.int = TRUE) %>% filter(term == kk)
      res[[length(res) + 1]] <- tibble(vergelijking = label, uitkomst = paste("piek", b, "ratio KH/CP"), n = nrow(d2),
        schatting = exp(t$estimate), ci_laag = exp(t$conf.low), ci_hoog = exp(t$conf.high), p = t$p.value) } }
  d3 <- dd[!is.na(dd$es2), ]
  if (length(unique(d3$tech)) == 2 && sum(d3$composiet) >= 3) {
    r <- firth(composiet ~ tech + es2, d3)
    res[[length(res) + 1]] <- tibble(vergelijking = label, uitkomst = "composiet (dysfunctie/ECMO/MI/dood) OR KH/CP", n = nrow(d3),
      schatting = exp(r$b[[kk]]), ci_laag = exp(r$ci_l[[kk]]), ci_hoog = exp(r$ci_h[[kk]]), p = r$p[[kk]]) }
  tb <- bind_rows(res); if (NROW(tb)) print(rond(tb[, -1]), row.names = FALSE)
  list(besch = besch, effect = tb)
}

###############################################################################
# D12. FOCUS: NEEMT HET VOORDEEL VAN KLOPPEND HART TOE MET DE DUUR/COMPLEXITEIT
#      VAN DE OPERATIE? (pomptijd = techniek-onafhankelijke maat voor complexiteit)
#   a) per derde van de pomptijd: verschil KH - CP
#   b) doorlopend: techniek x pomptijd (per 60 min), effect KH bij 180-360 min pomptijd
#   Correctie: ES2 + bijkomende procedure (+ pre-LVEF en tijd tot TTE voor LVEF).
#   Klemtijd/ischemietijd bewust NIET gecorrigeerd (dat is het mechanisme).
###############################################################################
cat("\n>> D12. Voordeel naar pomptijd ...\n"); flush.console()
dc$ecc60 <- dc$ecc_duur / 60
tgr <- quantile(dc$ecc_duur, c(1/3, 2/3), na.rm = TRUE)
dc$ecc_derde <- cut(dc$ecc_duur, c(-Inf, tgr, Inf),
  labels = c(sprintf("kortste derde (<%.0f min)", tgr[1]), sprintf("middelste derde (%.0f-%.0f min)", tgr[1], tgr[2]),
             sprintf("langste derde (>=%.0f min)", tgr[2])), right = FALSE)
d12_uitk <- list(
  list(u = "LVEF-verandering (pp)", y = "delta_lvef", x = c("pre_lvef", "tdub", "es2", "bijk"), lg = FALSE),
  list(u = "piek CK (ratio KH/CP)", y = "log_post_ck", x = c("es2", "bijk"), lg = TRUE),
  list(u = "piek CK-MB (ratio KH/CP)", y = "log_post_ck_mb", x = c("es2", "bijk"), lg = TRUE))
res_D12a <- list(); res_D12b <- list(); res_D12c <- list(); fig12 <- NULL
for (def in c("ITT", "AT", "PP")) {
  tv <- definities[[def]]
  # beschrijving per derde
  d0 <- dc[!is.na(dc[[tv]]) & !is.na(dc$ecc_derde), ]; d0$tech <- d0[[tv]]
  res_D12c[[def]] <- as.data.frame(d0 %>% group_by(ecc_derde, tech) %>% summarise(n = n(), pomptijd = mq(ecc_duur),
    klemtijd = mq(aox_duur), es2 = mq(es2), bijkomend = sum(bijk, na.rm = TRUE), n_echo = sum(!is.na(delta_lvef)),
    lvef_verandering = mq(delta_lvef), piek_ck = mq(post_ck), composiet = sum(composiet, na.rm = TRUE),
    dood30 = sum(dood30_i, na.rm = TRUE), .groups = "drop") %>% mutate(definitie = def, .before = 1))
  for (s in d12_uitk) {
    if (!s$y %in% names(dc)) next
    tf <- if (s$lg) exp else identity
    dd <- dc[complete.cases(dc[, c(s$y, s$x, "ecc60", "ecc_derde", tv)]), ]; dd$tech <- dd[[tv]]
    # a) per derde
    for (lv in levels(dd$ecc_derde)) {
      d1 <- dd[dd$ecc_derde == lv, ]; nt <- table(d1$tech)
      rij <- tibble(definitie = def, uitkomst = s$u, pomptijd = lv, n_cp = nt[["cardioplegie"]], n_kh = nt[["kloppend_hart"]],
                    effect_KH = NA_real_, ci_laag = NA_real_, ci_hoog = NA_real_, p = NA_real_)
      if (min(nt) >= 5) {
        t <- tidy(lm(as.formula(paste(s$y, "~ tech +", paste(s$x, collapse = " + "))), d1), conf.int = TRUE) %>% filter(term == kk)
        rij$effect_KH <- tf(t$estimate); rij$ci_laag <- tf(t$conf.low); rij$ci_hoog <- tf(t$conf.high); rij$p <- t$p.value }
      res_D12a[[length(res_D12a) + 1]] <- rij
    }
    # b) doorlopend: interactie techniek x pomptijd
    m <- lm(as.formula(paste(s$y, "~ tech * ecc60 +", paste(s$x, collapse = " + "))), dd)
    pint <- tidy(m) %>% filter(term == "techkloppend_hart:ecc60") %>% pull(p.value)
    rng <- range(dd$ecc60[dd$tech == "kloppend_hart"])
    pts <- c(3, 4, 5, 6); pts <- pts[pts >= rng[1] - 0.25 & pts <= rng[2] + 0.25]
    ct <- as.data.frame(summary(contrast(emmeans(m, ~ tech | ecc60, at = list(ecc60 = pts)), "revpairwise"), infer = TRUE))
    res_D12b[[length(res_D12b) + 1]] <- tibble(definitie = def, uitkomst = s$u, n = nrow(dd),
      pomptijd_min = ct$ecc60 * 60, effect_KH = tf(ct$estimate), ci_laag = tf(ct$lower.CL), ci_hoog = tf(ct$upper.CL),
      p = ct$p.value, p_interactie_techniek_x_pomptijd = pint)
    # figuurdata (ITT, LVEF en CK): effect KH over het hele bereik van pomptijd met KH-patiënten
    if (def == "ITT" && s$y %in% c("delta_lvef", "log_post_ck")) {
      g <- seq(rng[1], rng[2], length.out = 40)
      cg <- as.data.frame(summary(contrast(emmeans(m, ~ tech | ecc60, at = list(ecc60 = g)), "revpairwise"), infer = TRUE))
      fig12 <- bind_rows(fig12, tibble(uitkomst = s$u, pomptijd = cg$ecc60 * 60, effect = tf(cg$estimate),
                                       laag = tf(cg$lower.CL), hoog = tf(cg$upper.CL), log = s$lg, p_int = pint))
    }
  }
}
tab_D12a <- bind_rows(res_D12a); tab_D12b <- bind_rows(res_D12b); tab_D12c <- bind_rows(res_D12c)
schrijf(tab_D12a, "D12a_voordeel_per_derde_pomptijd"); schrijf(tab_D12b, "D12b_voordeel_vs_pomptijd_doorlopend")
schrijf(tab_D12c, "D12c_beschrijving_per_derde_pomptijd")
if (!is.null(fig12)) {
  mk <- function(u, ylab, ref, lg) {
    fd <- fig12 %>% filter(uitkomst == u)
    p <- ggplot(fd, aes(pomptijd, effect)) + geom_hline(yintercept = ref, linetype = 2, colour = "grey50") +
      geom_ribbon(aes(ymin = laag, ymax = hoog), fill = "#2166AC", alpha = .15) + geom_line(colour = "#2166AC", linewidth = 1) +
      geom_rug(data = dc %>% filter(!is.na(tech_itt), !is.na(ecc_duur)), aes(x = ecc_duur, colour = tech_itt), inherit.aes = FALSE,
               sides = "b", alpha = .6) + scale_colour_manual(values = kl, labels = lab) +
      labs(x = "Cardiopulmonary bypass time (min)", y = ylab,
           subtitle = sprintf("Interaction technique x bypass time: p = %.3f", fd$p_int[1])) + basis
    if (lg) p <- p + scale_y_log10()
    p }
  f12a <- mk("LVEF-verandering (pp)", "Adjusted difference in LVEF change,\nbeating heart minus cardioplegia (pp)", 0, FALSE) + labs(title = "A")
  f12b <- mk("piek CK (ratio KH/CP)", "Ratio of peak CK,\nbeating heart / cardioplegia (log scale)", 1, TRUE) + labs(title = "B")
  pdf(file.path(out_dir, "fig_D12_voordeel_vs_pomptijd.pdf"), width = 7, height = 5.5); print(f12a); print(f12b); dev.off()
  ggsave(file.path(out_dir, "fig_D12A_voordeel_LVEF_vs_pomptijd.png"), f12a, width = 7, height = 5.5, dpi = 300)
  ggsave(file.path(out_dir, "fig_D12B_voordeel_CK_vs_pomptijd.png"), f12b, width = 7, height = 5.5, dpi = 300)
}

###############################################################################
# D13. DREMPELS: verschil KH - CP bij klemtijd > 50/100/150/200 min en
#      pomptijd (CPB) > 50 ... 350 min (ITT, AT, PP). Alleen als beide groepen >= 5.
#   LVEF: + pre-LVEF, tijd tot TTE, ES2; CK/CK-MB: + ES2 (zelfde correctie als hoofdmodel)
###############################################################################
cat("\n>> D13. Drempels klemtijd en pomptijd ...\n"); flush.console()
d13_uitk <- list(
  list(u = "LVEF-verandering (pp)", y = "delta_lvef", x = c("pre_lvef", "tdub", "es2"), lg = FALSE),
  list(u = "piek CK (ratio KH/CP)", y = "log_post_ck", x = "es2", lg = TRUE),
  list(u = "piek CK-MB (ratio KH/CP)", y = "log_post_ck_mb", x = "es2", lg = TRUE),
  list(u = "GLS-verandering (pp; |GLS|, hoger = beter)", y = "delta_gls", x = c("pre_gls", "tdub", "es2"), lg = FALSE))
d13_drempels <- list(klemtijd = list(v = "aox_duur", g = c(50, 100, 150, 200)),
                     pomptijd = list(v = "ecc_duur", g = seq(50, 350, 50)))
res_D13 <- list()
for (dn in names(d13_drempels)) for (g in d13_drempels[[dn]]$g) for (def in c("ITT", "AT", "PP")) for (s in d13_uitk) {
  if (!s$y %in% names(dc)) next
  tv <- definities[[def]]; vv <- d13_drempels[[dn]]$v
  dd <- dc[!is.na(dc[[vv]]) & dc[[vv]] > g & !is.na(dc[[tv]]), ]; dd$tech <- dd[[tv]]
  dd <- dd[complete.cases(dd[, c(s$y, s$x)]), ]
  nt <- table(factor(dd$tech, levels = c("cardioplegie", "kloppend_hart")))
  rij <- tibble(maat = dn, drempel = paste0(">", g, " min"), definitie = def, uitkomst = s$u,
                n_cp = nt[["cardioplegie"]], n_kh = nt[["kloppend_hart"]],
                klemtijd_cp = mq(dd$aox_duur[dd$tech == "cardioplegie"]), klemtijd_kh = mq(dd$aox_duur[dd$tech == "kloppend_hart"]),
                effect_KH = NA_real_, ci_laag = NA_real_, ci_hoog = NA_real_, p = NA_real_)
  if (min(nt) >= 5) {
    tf <- if (s$lg) exp else identity
    t <- tidy(lm(as.formula(paste(s$y, "~ tech +", paste(s$x, collapse = " + "))), dd), conf.int = TRUE) %>% filter(term == kk)
    rij$effect_KH <- tf(t$estimate); rij$ci_laag <- tf(t$conf.low); rij$ci_hoog <- tf(t$conf.high); rij$p <- t$p.value }
  res_D13[[length(res_D13) + 1]] <- rij
}
tab_D13 <- bind_rows(res_D13) %>% filter(n_cp > 0 | n_kh > 0)
schrijf(tab_D13, "D13_drempels_klemtijd_pomptijd")

## D14. GLS (|GLS|, hoger = beter): verschil KH - CP en klemtijd x techniek (ITT, AT, PP)
res_D14 <- list()
if (all(c("delta_gls", "pre_gls") %in% names(dc))) for (def in c("ITT", "AT", "PP")) {
  tv <- definities[[def]]
  dd <- dc[complete.cases(dc[, c("delta_gls", "pre_gls", "tdub", "es2", "aox30", tv)]), ]; dd$tech <- dd[[tv]]
  nt <- table(dd$tech); if (min(nt) < 5) next
  m1 <- lm(delta_gls ~ tech + pre_gls + tdub + es2, dd)
  em <- as.data.frame(summary(emmeans(m1, ~ tech, at = list(pre_gls = mean(dd$pre_gls), tdub = ref_t))))
  t1 <- tidy(m1, conf.int = TRUE) %>% filter(term == kk)
  m2 <- lm(delta_gls ~ tech * aox30 + pre_gls + tdub + es2, dd)
  sl <- as.data.frame(summary(emtrends(m2, ~ tech, var = "aox30"), infer = TRUE))
  pint <- tidy(m2) %>% filter(term == "techkloppend_hart:aox30") %>% pull(p.value)
  res_D14[[length(res_D14) + 1]] <- tibble(definitie = def, n_cp = nt[["cardioplegie"]], n_kh = nt[["kloppend_hart"]],
    pre_cp = mean(dd$pre_gls[dd$tech == "cardioplegie"]), pre_kh = mean(dd$pre_gls[dd$tech == "kloppend_hart"]),
    delta_cp = em$emmean[1], cp_ci = sprintf("%.2f tot %.2f", em$lower.CL[1], em$upper.CL[1]),
    delta_kh = em$emmean[2], kh_ci = sprintf("%.2f tot %.2f", em$lower.CL[2], em$upper.CL[2]),
    verschil = t1$estimate, ci_laag = t1$conf.low, ci_hoog = t1$conf.high, p = t1$p.value,
    klem_cp = sl$aox30.trend[1], klem_cp_ci = sprintf("%.2f tot %.2f", sl$lower.CL[1], sl$upper.CL[1]),
    klem_kh = sl$aox30.trend[2], klem_kh_ci = sprintf("%.2f tot %.2f", sl$lower.CL[2], sl$upper.CL[2]), p_interactie = pint)
}
tab_D14 <- bind_rows(res_D14); schrijf(tab_D14, "D14_GLS")

###############################################################################
# TONEN
###############################################################################
toon(tab_M0, "D0. Omgezette patiënten vs kloppend hart zoals bedoeld")
toon(tab_D1, "D1. Tabel 1 per toegewezen techniek (ITT)")
toon(tab_D2, "D2. Piek-biomarkers (48 u) per techniek; ratio = kloppend hart / cardioplegie (alleen bij >= 10 metingen per groep)")
toon(tab_D3, "D3. Effect per 30 min klemtijd, per techniek")
toon(tab_D4, "D4. LVEF-verandering per techniek (procentpunten, TTE op ref-dag)")
toon(tab_D4b, "D4b. Nieuwe LV-dysfunctie (LVEF >=50 -> <50%)")
toon(tab_D5, "D5. Piek-biomarkers vs LVEF-verandering (Spearman rho; of procentpunten per verdubbeling)")
toon(tab_D5b, "D5b. Piek-biomarkers vs nieuwe LV-dysfunctie (OR per verdubbeling, Firth, ES2)")
toon(tab_D6, "D6. Gevoeligheidsanalyses LVEF (verschil KH-CP en klemtijd-helling per 30 min)")
toon(tab_D7, "D7. VERKENNEND: per subgroep pre-op LVEF (LVEF-verandering per techniek; klemtijd-helling per 30 min voor LVEF en CK)")
toon(tab_D7b, "D7b. Verschilt het techniekeffect bij lage vs normale pre-op LVEF? (interactie)")
cat("\nLET OP D7: kleine aantallen; alleen beschrijvend/hypothese-genererend.\n")
toon(tab_D8, "D8. Bijkomende procedures: gecorrigeerd, alleen geïsoleerde boog, alleen boog + CABG/klep (klemtijd-hellingen per 30 min; CK als ratio)")
toon(tab_D8b, "D8b. Interactie techniek x bijkomende procedure (verschilt het techniekeffect tussen geïsoleerde boog en boog + CABG/klep?)")
toon(tab_D8c, "D8c. Kloppend hart (ITT), geïsoleerde boog: per patiënt (gesorteerd op jaar en LVEF-verandering)")
toon(tab_D8d, "D8d. Kloppend hart (ITT): mediane LVEF-verandering per operatiejaar en bijkomende procedure (0 = geïsoleerde boog)")
toon(tab_D9a, "D9a. Trend in de tijd binnen elke techniek (ITT): geen trend binnen cardioplegie = periode-effect minder waarschijnlijk")
toon(tab_D9b, "D9b. Klemtijd x techniek binnen het overlappende klemtijdbereik (helling per 30 min; CK als ratio)")
toon(tab_D9c_bal, "D9c. Balans covariaten (gestandaardiseerd verschil; < 0.1 = goed)")
toon(tab_D9c, "D9c. Propensity-gewogen analyses (ITT; robuuste SE)")
toon(tab_D9d, "D9d. Patiënten met vs zonder LVEF-echopaar, per techniek")
toon(tab_D9d2, "D9d. Gevoeligheid ontbrekende echo's: IPOW en multiple imputation")
toon(tab_D9f, "D9f. Composiet klinische myocarduitkomst (Firth, ES2)")
toon(tab_D9g, "D9g. E-value bij 120 min klemtijd (benodigde sterkte onbekende confounder, RR-schaal)")
toon(tab_D9h, "D9h. Bayesiaanse kans dat de klemtijd-helling bij kloppend hart gunstiger is")
cat("\nFiguur D9e (voorspelde lijnen per techniek): fig_D9eA/B in de outputmap.\n")
toon(tab_D10a, "D10a. Ischemietijd per strategie (ITT = hoofdanalyse, AT/PP = gevoeligheid; hybride = KH + CABG/klep onder cardioplegie)")
toon(tab_D10b, "D10b. Mechanisme: effect kloppend hart zonder en met correctie voor ischemietijd; helling per 30 min ischemie")
toon(tab_D10c, "D10c. Drie strategieën vs cardioplegie (gecorrigeerd; LVEF in pp, CK/CK-MB als ratio)")
cat("\nFiguur D10 (uitkomst tegen ischemietijd): fig_D10A/B in de outputmap.\n")
grens_ecc <- quantile(dc$ecc_duur, 0.67, na.rm = TRUE)
r11 <- list()
for (tv in c("tech_itt", "tech_at", "tech_pp")) {
  dn <- c(tech_itt = "ITT, hoofdanalyse", tech_at = "as-treated, gevoeligheid", tech_pp = "per-protocol, gevoeligheid")[[tv]]
  d11_a <- dc[!is.na(dc[[tv]]) & (dc[[tv]] == "kloppend_hart" | (!is.na(dc$aox_duur) & dc$aox_duur > 150)), ]
  r11[[length(r11) + 1]] <- vergelijk(d11_a, paste0("D11A. Cardioplegie met klemtijd > 150 min vs alle kloppend-hartpatienten (", dn, "; vertekend, ter illustratie)"), tv)$effect
  d11_b <- dc[!is.na(dc[[tv]]) & !is.na(dc$ecc_duur) & dc$ecc_duur >= grens_ecc, ]
  r11[[length(r11) + 1]] <- vergelijk(d11_b, paste0("D11B. Langste derde van de operaties (pomptijd >= ", round(grens_ecc), " min; ", dn, ")"), tv)$effect
}
schrijf(bind_rows(r11), "D11_lange_operaties")
toon(tab_D12c, "D12c. FOCUS: beschrijving per derde van de pomptijd en techniek")
toon(tab_D12a, "D12a. FOCUS: effect kloppend hart per derde van de pomptijd (LVEF in pp; CK/CK-MB als ratio)")
toon(tab_D12b, "D12b. FOCUS: effect kloppend hart bij 180-360 min pomptijd + p-interactie techniek x pomptijd")
toon(tab_D13 %>% filter(maat == "klemtijd"), "D13a. Drempels KLEMTIJD: effect kloppend hart bij klemtijd > 50/100/150/200 min (LVEF in pp; CK/CK-MB als ratio; leeg = < 5 per groep)")
toon(tab_D13 %>% filter(maat == "pomptijd"), "D13b. Drempels POMPTIJD: effect kloppend hart bij pomptijd > 50 ... 350 min (LVEF in pp; CK/CK-MB als ratio; leeg = < 5 per groep)")
toon(tab_D14, "D14. GLS (|GLS|, hoger = beter): verandering per techniek (op ref-dag), verschil KH-CP en klemtijd-helling per 30 min")
cat("\nFiguur D12 (voordeel kloppend hart tegen pomptijd): fig_D12A/B in de outputmap.\n")
cat("\nAlle tabellen en figuren staan in:", out_pad, "\n")
