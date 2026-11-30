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
cat("\nAlle tabellen en figuren staan in:", out_pad, "\n")
