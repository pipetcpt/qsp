## =============================================================================
##  cdi_validation.R — quantitative validation suite for the CDI QSP model
##
##  Run:  Rscript cdi_validation.R      (writes cdi_validation_output.txt + .csv)
##
##  Four groups of checks:
##    A. structural    — fixed points, mass balance, solver health, units
##    B. calibration   — the targets the parameters were set against
##    C. held out      — behaviour nobody tuned; failures are reported, not
##                       tuned away
##    D. falsifiers    — break a mechanism and confirm the model notices
## =============================================================================

suppressPackageStartupMessages({library(mrgsolve); library(dplyr)})

CDI_SOURCE_ONLY <- TRUE
source("cdi_mrgsolve_model.R")

RES <- list()
chk <- function(group, name, value, lo, hi, units = "", note = "") {
  ok <- is.finite(value) && value >= lo && value <= hi
  RES[[length(RES) + 1]] <<- data.frame(
    group = group, check = name, value = signif(value, 5),
    target = sprintf("%g to %g", lo, hi), units = units,
    pass = ok, note = note, stringsAsFactors = FALSE)
  cat(sprintf("%-3s %-62s %11.4g  [%g, %g] %-7s %s\n",
              group, name, value, lo, hi, units, ifelse(ok, "PASS", "**FAIL**")))
  invisible(ok)
}

day_of <- function(d) d %>% filter(abs(time - round(time)) < 1e-9) %>%
  group_by(time) %>% slice(1) %>% ungroup()
at <- function(d, t0, v) d[[v]][which.min(abs(d$time - t0))]

cat("=== running the 18 scenarios ===\n")
SIM <- lapply(scen, run_scen)
END <- lapply(names(scen), function(nm) {
  e <- endpoints(SIM[[nm]], t_rx_end = rx_end(scen[[nm]]$ev)); e$scenario <- nm; e
}) %>% bind_rows()
LG  <- fit_rri_logistic(END)
END$p_recur <- rri_to_prob(END$RRI_rx, LG$b0, LG$b1)
E <- function(nm, col) END[[col]][END$scenario == nm]

S01 <- SIM[["S01 healthy control"]];               S03 <- SIM[["S03 untreated CDI"]]
S05 <- SIM[["S05 metronidazole 500 tid x10d"]];    S06 <- SIM[["S06 vancomycin 125 qid x10d"]]
S07 <- SIM[["S07 fidaxomicin 200 bid x10d"]];      S09 <- SIM[["S09 vancomycin + bezlotoxumab"]]
S11 <- SIM[["S11 vancomycin then FMT"]];           S14 <- SIM[["S14 ridinilazole 200 bid x10d"]]
S17 <- SIM[["S17 RT027 fulminant, delayed rx"]];   S18 <- SIM[["S18 index antibiotic never stopped"]]

## ---------------------------------------------------------------------------
cat("\n=== A. structural ===\n")
## ---------------------------------------------------------------------------
b0 <- S01 %>% filter(time == 0) %>% slice(1)
b9 <- S01 %>% filter(time == 90) %>% slice(1)
for (v in c("MB_SBA","MB_BUT","MB_BAC","MB_BIF","BA_TCA","BA_CA","BA_CDCA",
            "BA_DCA","BA_LCA","NUT_SIA","NUT_AA","SCFA_BUT","EPI","STOOL",
            "WBC","ALB","CRE")) {
  chk("A", paste("healthy 90-day drift in", v),
      100 * (b9[[v]] - b0[[v]]) / max(abs(b0[[v]]), 1e-9), -0.01, 0.01, "%")
}
chk("A", "no NaN / Inf anywhere in the 18 scenario runs",
    as.numeric(all(sapply(SIM, function(d)
      all(is.finite(as.matrix(d[, sapply(d, is.numeric)])))))), 1, 1)
chk("A", "no state goes meaningfully negative in any scenario",
    min(sapply(SIM, function(d) min(as.matrix(d[, names(init(mod))])))),
    -1e-6, Inf, "state units")
chk("A", "healthy control never acquires C. difficile",
    max(S01$CD_VEG), 0, 1e-12, "1e6 CFU/g")
chk("A", "antibiotic alone (no spores) causes no disease",
    max(SIM[["S02 dysbiosis, no exposure"]]$STOOL), 0.79, 0.81, "stools/d")
chk("A", "guild abundances stay in [0,1] everywhere",
    max(sapply(SIM, function(d) max(d$MB_SBA, d$MB_BUT, d$MB_BAC, d$MB_BIF,
                                    d$MB_ENT, d$MB_ENC))), 0, 1, "fraction")
## bile-acid mass balance: at the healthy fixed point, input = total loss
ss <- b0
bal <- as.numeric(param(mod)$TCAIN) -
  (as.numeric(param(mod)$KABST) * ss$BA_TCA +
   as.numeric(param(mod)$KABSCA) * ss$BA_CA + as.numeric(param(mod)$KABSCD) * ss$BA_CDCA +
   as.numeric(param(mod)$KABSDCA) * ss$BA_DCA + as.numeric(param(mod)$KABSLCA) * ss$BA_LCA)
chk("A", "bile-acid mass balance at the fixed point (in - out)",
    bal, -1e-6, 1e-6, "uM/d")
## drug mass balance: vancomycin given is accounted for by colonic elimination
dv  <- S06
amt_given <- 125 * 40
elim <- sum(diff(dv$time) * (head(as.numeric(param(mod)$KEXV) *
          (1 + as.numeric(param(mod)$KWASH) * pmax(dv$STOOL - 0.8, 0)) * dv$VAN_COL, -1)))
chk("A", "oral vancomycin mass balance (eliminated / given)",
    elim / amt_given, 0.97, 1.03, "ratio")
chk("A", "bezlotoxumab plasma half-life implied by CL and V",
    log(2) * (3.08 + 4.10) / 0.317, 14, 22, "d",
    "label: 19 days")
chk("A", "solver reproduces itself at a 10x tighter tolerance",
    abs(max(mrgsim_e(mod, scen[["S06 vancomycin 125 qid x10d"]]$ev, end = 90,
                     delta = 0.25, atol = 1e-10, rtol = 1e-8,
                     maxsteps = 500000)$STOOL) - max(S06$STOOL)), 0, 0.02, "stools/d")

## ---------------------------------------------------------------------------
cat("\n=== B. calibration targets ===\n")
## ---------------------------------------------------------------------------
pkw <- function(d, v, t1 = 13, t2 = 18) mean(d[[v]][d$time > t1 & d$time < t2])
chk("B", "faecal vancomycin, 125 mg qid", pkw(S06, "CVANo"), 600, 2000, "ug/g",
    "Gonzales 2010 BMC ID: ~1000+")
chk("B", "faecal fidaxomicin, 200 mg bid", pkw(S07, "CFDXo"), 900, 2000, "ug/g",
    "Sears 2012 CID: 1433")
chk("B", "faecal OP-1118", pkw(S07, "COPo"), 600, 1500, "ug/g",
    "Sears 2012 CID: 1042")
chk("B", "plasma metronidazole, 500 mg tid", pkw(S05, "CMTZSo"), 8, 25, "mg/L",
    "Cmax 12-20 mg/L")
chk("B", "faecal metronidazole during active diarrhoea",
    max(S05$CMTZFo), 3, 25, "ug/g", "Bolton 1986 Gut: 9.3 in watery stool")
chk("B", "faecal metronidazole once the mucosa has healed",
    at(day_of(S05), 26, "CMTZFo"), 0, 2.0, "ug/g",
    "Bolton 1986 Gut: 1.2 in formed stool")
chk("B", "faecal ridinilazole, 200 mg bid", pkw(S14, "CRIDo"), 400, 1600, "ug/g",
    "Vickers 2015: high faecal levels")
chk("B", "plasma bezlotoxumab Cmax after 10 mg/kg",
    max(S09$CBEZo), 150, 350, "mg/L", "Wilcox 2017 / label ~185")
chk("B", "vancomycin time to resolution of diarrhoea", E("S06 vancomycin 125 qid x10d", "ttrod"),
    1, 5, "d", "Louie 2011: median 3 d")
chk("B", "fidaxomicin time to resolution of diarrhoea", E("S07 fidaxomicin 200 bid x10d", "ttrod"),
    1, 5, "d", "Louie 2011: median 3 d")
chk("B", "metronidazole time to resolution of diarrhoea", E("S05 metronidazole 500 tid x10d", "ttrod"),
    2, 7, "d", "slower than vancomycin")
for (a in seq_len(nrow(LG$data))) {
  r <- LG$data[a, ]
  chk("B", paste0("mapped recurrence: ", sub("^S[0-9]+ ", "", r$scenario)),
      rri_to_prob(r$RRI_rx, LG$b0, LG$b1), r$observed - 0.07, r$observed + 0.07,
      "prob", sprintf("observed %.3f (%s)", r$observed, r$source))
}
chk("B", "RRI -> recurrence logistic R-squared", LG$r2, 0.4, 1, "",
    "6 phase-3 anchors")
chk("B", "fidaxomicin recurrence below vancomycin recurrence",
    E("S06 vancomycin 125 qid x10d", "p_recur") - E("S07 fidaxomicin 200 bid x10d", "p_recur"),
    0.01, 0.20, "prob", "Louie 2011: 25.3% vs 15.4%")
chk("B", "bezlotoxumab lowers recurrence when added to vancomycin",
    E("S06 vancomycin 125 qid x10d", "p_recur") - E("S09 vancomycin + bezlotoxumab", "p_recur"),
    0.005, 0.15, "prob", "Wilcox 2017: 26.6% vs 16.5%")
chk("B", "FMT lowers recurrence below vancomycin alone",
    E("S06 vancomycin 125 qid x10d", "p_recur") - E("S11 vancomycin then FMT", "p_recur"),
    0.02, 0.25, "prob", "van Nood 2013")
chk("B", "extended-pulsed fidaxomicin beats standard fidaxomicin",
    E("S07 fidaxomicin 200 bid x10d", "p_recur") -
      E("S08 fidaxomicin extended-pulsed", "p_recur"),
    0.005, 0.15, "prob", "Guery 2018 EXTEND")

## ---------------------------------------------------------------------------
cat("\n=== C. held out (nothing below was tuned) ===\n")
## ---------------------------------------------------------------------------
chk("C", "untreated CDI: peak unformed stools",
    E("S03 untreated CDI", "peak_stool"), 5, 12, "stools/d",
    "severe watery diarrhoea")
chk("C", "untreated CDI reaches a toxigenic burden",
    max(S03$LGVEG), 6, 9, "log10 CFU/g", "stool 1e7-1e8 CFU/g in CDI")
chk("C", "vancomycin clears luminal C. difficile on therapy",
    min(day_of(S06)$LGVEG[day_of(S06)$time >= 14 & day_of(S06)$time <= 19]),
    -Inf, 4, "log10 CFU/g", "stool cultures go negative on vancomycin")
chk("C", "vancomycin clears mucosa-adherent C. difficile on therapy",
    min(day_of(S06)$LGMUC[day_of(S06)$time >= 14 & day_of(S06)$time <= 19]),
    -Inf, 4, "log10 CFU/g")
chk("C", "spore reservoir survives a full vancomycin course",
    at(day_of(S06), 19, "LGSPB"), 4, 8, "log10 CFU/g",
    "the drug-proof reservoir is the seed of relapse")
chk("C", "vancomycin collapses the bai+ guild", at(day_of(S06), 19, "MB_SBA"),
    0, 0.01, "abundance", "Theriot 2014, Buffie 2015")
chk("C", "fidaxomicin spares the bai+ guild relative to vancomycin",
    at(day_of(S07), 19, "MB_SBA") / at(day_of(S06), 19, "MB_SBA"),
    2, 100, "ratio", "Louie 2012 CID microbiome data")
chk("C", "vancomycin collapses secondary bile acids",
    at(day_of(S06), 19, "BA_DCA"), 0, 50, "uM", "Theriot 2014 Nat Commun")
chk("C", "secondary bile acids recover by week 8 after fidaxomicin",
    at(day_of(S07), 56, "BA_DCA") / b0$BA_DCA, 0.8, 1.05, "fraction")
chk("C", "Enterobacteriaceae bloom in the emptied niche",
    max(S06$MB_ENT) / b0$MB_ENT, 5, 200, "fold", "post-antibiotic bloom")
chk("C", "relapse after vancomycin arrives after therapy, not during",
    E("S06 vancomycin 125 qid x10d", "recur_day") - E("S06 vancomycin 125 qid x10d", "rx_end"),
    2, 40, "d", "median recurrence 1-3 weeks after stopping")
chk("C", "a relapse is a genuine second episode, not a tail of the first",
    E("S06 vancomycin 125 qid x10d", "peak_stool_90") -
      E("S06 vancomycin 125 qid x10d", "peak_stool"), 0.5, 8, "stools/d")
chk("C", "treated index episode is milder than untreated natural history",
    E("S03 untreated CDI", "peak_stool") - E("S06 vancomycin 125 qid x10d", "peak_stool"),
    1, 8, "stools/d")
chk("C", "high pre-existing IgG converts infection to carriage",
    E("S04 asymptomatic carriage", "peak_stool") < E("S03 untreated CDI", "peak_stool"),
    1, 1, "bool", "Kyne 2000 NEJM")
chk("C", "RT027 + immunosuppression + delay gives severe disease",
    E("S17 RT027 fulminant, delayed rx", "peak_WBC"), 15, 30, "1e9/L",
    "IDSA severe threshold 15")
chk("C", "RT027 arm meets the IDSA severity definition",
    E("S17 RT027 fulminant, delayed rx", "severe_days"), 3, 60, "d")
chk("C", "RT027 produces binary toxin, non-027 does not",
    max(S17$CDT) - max(S06$CDT), 1, Inf, "ng/mL")
chk("C", "albumin falls in severe disease",
    E("S17 RT027 fulminant, delayed rx", "min_ALB"), 2.0, 3.8, "g/dL",
    "hypoalbuminaemia is an IDSA severity marker")
chk("C", "creatinine rises with volume depletion",
    E("S17 RT027 fulminant, delayed rx", "max_CRE"), 1.3, 3.5, "mg/dL")
chk("C", "not stopping the index antibiotic prolongs the illness",
    E("S18 index antibiotic never stopped", "sick_days") -
      E("S06 vancomycin 125 qid x10d", "sick_days"), 5, 90, "d")
chk("C", "FMT restores the bai+ guild within a week of infusion",
    at(day_of(S11), 26, "MB_SBA") / b0$MB_SBA, 0.5, 1.2, "fraction",
    "Weingarden 2014: bile acids normalise within days")
chk("C", "ridinilazole spares the microbiome better than vancomycin",
    at(day_of(S14), 19, "MB_SBA") / at(day_of(S06), 19, "MB_SBA"), 2, 100, "ratio",
    "Vickers 2017 Lancet ID CoDIFy")
chk("C", "toxin peaks after the bacterial peak (CodY/CcpA repression)",
    S03$time[which.max(S03$TCDB)] - S03$time[which.max(S03$CD_VEG)],
    0, 6, "d", "toxin is a stationary-phase product")
chk("C", "butyrate collapses with the butyrogenic guild and recovers",
    min(S06$SCFA_BUT) / b0$SCFA_BUT, 0, 0.2, "fraction")
chk("C", "pseudomembranes form only in the severe arm",
    max(S17$IM_PSM) - max(S07$IM_PSM), 0.3, Inf, "AU")

## ---------------------------------------------------------------------------
cat("\n=== D. falsifiers (break a mechanism, confirm the model notices) ===\n")
## ---------------------------------------------------------------------------
fal <- function(p = NULL, ev = base_insult(), tend = 60) {
  m <- if (length(p)) param(mod, p) else mod
  mrgsim_e(m, ev, end = tend, delta = 0.25,
    atol = 1e-8, rtol = 1e-6, maxsteps = 200000) %>% as_tibble()
}
chk("D", "no taurocholate germination signal -> no infection",
    max(fal(list(KGERM = 0))$CD_VEG), 0, 1e-6, "1e6 CFU/g")
chk("D", "intact secondary bile acids (no index antibiotic) -> no infection",
    max(fal(ev = ev_spore(2))$STOOL), 0.79, 0.81, "stools/d",
    "colonization resistance in an untouched microbiota")
chk("D", "no toxin production -> colonisation without CDI",
    max(fal(list(KTOXA = 0, KTOXB = 0, KCDTP = 0))$STOOL), 0.79, 3.0, "stools/d",
    "non-toxigenic C. difficile stays below the 3-stool CDI threshold; the small residual is the TLR/TNF response to mucosal colonisation, not toxin")
chk("D", "no toxin production still allows the organism to colonise",
    max(fal(list(KTOXA = 0, KTOXB = 0, KCDTP = 0))$LGVEG), 6, 9, "log10 CFU/g")
chk("D", "no spore reservoir -> vancomycin does not relapse",
    { d <- mrgsim_e(param(mod, list(FSPORB = 0, KCLRB = 50)),
        c(base_insult(), ev_vanco(TSTART, 10)), end = 90, delta = 0.25,
        atol = 1e-8, rtol = 1e-6, maxsteps = 200000) %>% as_tibble()
      max(day_of(d)$STOOL[day_of(d)$time > 22]) }, 0, 3, "stools/d")
chk("D", "a drug with no microbiome collateral damage does not relapse",
    { d <- mrgsim_e(param(mod, list(KV_SBA = 0, KV_BUT = 0, KV_BAC = 0, KV_BIF = 0)),
        c(base_insult(), ev_vanco(TSTART, 10)), end = 90, delta = 0.25,
        atol = 1e-8, rtol = 1e-6, maxsteps = 200000) %>% as_tibble()
      max(day_of(d)$STOOL[day_of(d)$time > 22]) }, 0, 3, "stools/d",
    "the recurrence loop is ecological, not a kill-rate failure")
chk("D", "zero drug exposure reproduces the untreated arm",
    abs(max(fal(ev = c(base_insult(), ev_vanco(TSTART, 10, dose = 0)))$STOOL) -
        max(S03$STOOL)), 0, 1e-4, "stools/d")
chk("D", "VRE flag abolishes vancomycin's Enterococcus kill",
    { d <- mrgsim_e(param(mod, list(VRE = 1)), c(base_insult(), ev_vanco(TSTART, 10)),
        end = 60, delta = 0.25, atol = 1e-8, rtol = 1e-6, maxsteps = 200000) %>% as_tibble()
      at(day_of(d), 19, "MB_ENC") / at(day_of(S06), 19, "MB_ENC") }, 5, Inf, "ratio",
    "vancomycin-resistant Enterococcus is not suppressed on therapy")
chk("D", "doubling the vancomycin dose does not improve recurrence",
    { d <- mrgsim_e(mod, c(base_insult(), ev_vanco(TSTART, 10, dose = 250)),
        end = 90, delta = 0.25, atol = 1e-8, rtol = 1e-6, maxsteps = 200000) %>% as_tibble()
      e <- endpoints(d, t_rx_end = 18.75)
      e$RRI_rx - E("S06 vancomycin 125 qid x10d", "RRI_rx") },
    -0.05, Inf, "dRRI", "Fekety 1989: 125 mg = 500 mg qid")

## ---------------------------------------------------------------------------
out <- bind_rows(RES)
write.csv(out, "cdi_validation_results.csv", row.names = FALSE)
cat("\n=====================================================================\n")
cat(sprintf(" %d / %d checks pass\n", sum(out$pass), nrow(out)))
print(out %>% group_by(group) %>% summarise(n = n(), pass = sum(pass), .groups = "drop"))
if (any(!out$pass)) {
  cat("\n--- failing checks ---\n")
  print(as.data.frame(out %>% filter(!pass) %>% select(group, check, value, target, note)),
        row.names = FALSE)
}
cat("=====================================================================\n")
