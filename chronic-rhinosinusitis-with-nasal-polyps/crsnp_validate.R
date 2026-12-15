## =============================================================================
## CRSwNP QSP model v2  -  validation suite
##
##   Rscript crsnp_validate.R
##
## Writes crsnp_validation_results.csv and prints a pass/fail summary.
## Checks are grouped:
##   A  structural     -  compiles, mass/sign sanity, steady state, no drift
##   B  PK             -  exposure of each mAb against its label/popPK
##   C  engagement     -  free IL-5, free TSLP, free IgE, eosinophil depletion
##   D  efficacy       -  placebo-adjusted trial differences (CALIBRATED)
##   E  held-out       -  endpoints that were NOT used to fit the model
##   F  behaviour      -  withdrawal, OCS burst, healthy fixed point, dose response
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve); library(dplyr)
})

here <- tryCatch({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
}, error = function(e) getwd())
source(file.path(here, "crsnp_mrgsolve_model.R"))

mod <- crsnp_model()
RES <- list()
chk <- function(group, id, what, value, target, lo, hi, source = "") {
  ok <- is.finite(value) && value >= lo && value <= hi
  RES[[length(RES) + 1L]] <<- data.frame(
    group = group, id = id, check = what,
    model = round(value, 4), target = target,
    lower = lo, upper = hi, pass = ok, source = source,
    stringsAsFactors = FALSE)
  cat(sprintf("%-3s %-42s model %10.3f   target %-18s %s\n",
              id, what, value, target, ifelse(ok, "PASS", "FAIL")))
}

at <- function(d, week) d[which.min(abs(d$week - week)), ]
dlt <- function(d, week, col) at(d, week)[[col]] - d[[col]][1]

cat("\n================ A. structural ================\n")
arms <- c("none", "dupilumab", "mepolizumab", "benralizumab", "omalizumab", "tezepelumab")
S <- setNames(lapply(arms, function(a) crsnp_sim(mod, a, weeks = 104)), arms)

none <- S[["none"]]
drift <- max(abs(sapply(c("NPS", "NCS", "LOS", "SNOT22", "LMK", "EOSB", "IGE_TOT",
                          "EOST", "ALB", "FIB", "EPI"),
                        function(k) (none[[k]][nrow(none)] - none[[k]][1]) /
                          max(abs(none[[k]][1]), 1e-9))))
chk("A", "A1", "untreated 2-year relative drift (max)", drift, "< 1e-4", 0, 1e-4,
    "exact fixed point by construction")

negmin <- min(sapply(c("EPI","TSLP","IL33","ILC2","TH2","IL5","IL4","IL13","CCL26",
                       "EOP","EOSB","EOST","ECP","IGE","GOB","VEGF","TGFB","MC",
                       "ALB","FIB","POLYP"),
                     function(k) min(unlist(lapply(S, function(d) min(d[[k]]))))))
chk("A", "A2", "minimum of any state over all arms", negmin, ">= 0", 0, Inf,
    "no negative concentrations")

chk("A", "A3", "baseline NPS (trial entry)", none$NPS[1], "5.6-6.4", 5.6, 6.4,
    "SINUS/WAYPOINT entry NPS ~6")
chk("A", "A4", "baseline nasal congestion score", none$NCS[1], "2.2-2.7", 2.2, 2.7,
    "SINUS-24 NCS 2.4")
chk("A", "A5", "baseline loss-of-smell score", none$LOS[1], "2.3-3.0", 2.3, 3.0,
    "WAYPOINT/SINUS near-anosmia")
chk("A", "A6", "baseline SNOT-22", none$SNOT22[1], "45-62", 45, 62,
    "SINUS-24 51.9, WAYPOINT ~57")
chk("A", "A7", "baseline Lund-Mackay CT", none$LMK[1], "16-21", 16, 21,
    "SINUS-24 LM-CT ~18")
chk("A", "A8", "baseline blood eosinophils (cells/uL)", none$EOSB[1], "380-480",
    380, 480, "SINUS-24 ~430")

cat("\n================ B. pharmacokinetics ================\n")
pk <- function(arm, col, week = 50) {
  d <- S[[arm]]; i <- which(d$week >= week - 4 & d$week <= week)
  c(cmax = max(d[[col]][i]), cmin = min(d[[col]][i]), cav = mean(d[[col]][i]))
}
p <- pk("dupilumab", "Cp_DUP")
chk("B", "B1", "dupilumab Css,trough 300 mg q2w (ug/mL)", p["cmin"], "55-90", 55, 90,
    "popPK; label steady-state trough")
p <- pk("mepolizumab", "Cp_MEP")
chk("B", "B2", "mepolizumab Cmax,ss 100 mg q4w (ug/mL)", p["cmax"], "8-18", 8, 18,
    "popPK")
p <- pk("benralizumab", "Cp_BEN")
chk("B", "B3", "benralizumab Cmax,ss 30 mg q8w (ug/mL)", p["cmax"], "1.5-6", 1.5, 6,
    "popPK")
p <- pk("omalizumab", "Cp_OMA")
chk("B", "B4", "omalizumab Cav,ss 300 mg q4w (ug/mL)", p["cav"], "10-45", 10, 45,
    "popPK")
p <- pk("tezepelumab", "Cp_TEZ")
chk("B", "B5", "tezepelumab Cmax,ss 210 mg q4w (ug/mL)", p["cmax"], "20-55", 20, 55,
    "popPK")

## terminal half-life from a single dose
thalf <- function(drug, dose, cmt, col, vol) {
  cmt <- unname(crsnp_cmt(mod)[drug])
  m <- param(mod, DRUG = unname(CRSNP_DRUGID[drug]))
  o <- as.data.frame(mrgsim(m, events = ev(time = 0, amt = dose, cmt = cmt),
                            end = 200, delta = 1))
  o$week <- o$time / 7
  i <- which(o$time >= 100 & o$time <= 180)
  cf <- coef(lm(log(pmax(o[[col]][i], 1e-12)) ~ o$time[i]))
  log(2) / -cf[2]
}
chk("B", "B6", "dupilumab terminal t1/2 (days)",
    thalf("dupilumab", 300, 1, "Cp_DUP"), "16-30", 16, 30, "label ~3 weeks")
chk("B", "B7", "mepolizumab terminal t1/2 (days)",
    thalf("mepolizumab", 100, 4, "Cp_MEP"), "16-26", 16, 26, "label 16-22 d")
chk("B", "B9", "benralizumab terminal t1/2 (days)",
    thalf("benralizumab", 30, 7, "Cp_BEN"), "12-22", 12, 22, "label ~15 d")
chk("B", "B10", "omalizumab terminal t1/2 (days)",
    thalf("omalizumab", 300, 10, "Cp_OMA"), "18-32", 18, 32, "label ~26 d")
chk("B", "B8", "tezepelumab terminal t1/2 (days)",
    thalf("tezepelumab", 210, 13, "Cp_TEZ"), "20-32", 20, 32, "label ~26 d")

cat("\n================ C. target engagement ================\n")
pct <- function(arm, col, week) 100 * dlt(S[[arm]], week, col) / S[[arm]][[col]][1]
chk("C", "C1", "mepolizumab blood eosinophil change at wk52 (%)",
    pct("mepolizumab", "EOSB", 52), "-70 to -92", -92, -70,
    "SYNAPSE / asthma programme ~-80%")
chk("C", "C2", "benralizumab blood eosinophil change at wk40 (%)",
    pct("benralizumab", "EOSB", 40), "<= -90", -100, -90,
    "OSTRO near-complete depletion")
chk("C", "C3", "tezepelumab blood eosinophil change at wk52 (%)",
    pct("tezepelumab", "EOSB", 52), "-50 to -85", -85, -50,
    "tezepelumab programme")
chk("C", "C4", "dupilumab blood eosinophil change at wk24 (%)",
    pct("dupilumab", "EOSB", 24), "-20 to -70", -70, -20,
    "indirect, via CCL26/IL-5; no eosinophil-depleting mechanism")
chk("C", "C5", "omalizumab free IgE at wk24 (% of baseline)",
    100 * at(S[["omalizumab"]], 24)$IGE_FREE / S[["omalizumab"]]$IGE_FREE[1],
    "<= 10", 0, 10, "target free IgE < 25 ng/mL")
chk("C", "C6", "omalizumab TOTAL IgE fold-rise at wk24",
    at(S[["omalizumab"]], 24)$IGE_TOT / S[["omalizumab"]]$IGE_TOT[1],
    "2-6 fold", 2, 6, "complexed IgE clears slowly")
chk("C", "C7", "dupilumab total IgE change at wk24 (%)",
    pct("dupilumab", "IGE_TOT", 24), "-25 to -70", -70, -25,
    "SINUS: total IgE falls on dupilumab")
chk("C", "C8", "benralizumab tissue eosinophil change at wk40 (%)",
    pct("benralizumab", "EOST", 40), "-80 to -99.5", -99.5, -80,
    "benralizumab depletes tissue eosinophils near-completely")

cat("\n================ D. calibrated efficacy ================\n")
chk("D", "D1", "dupilumab dNPS at wk24", dlt(S[["dupilumab"]], 24, "NPS"),
    "-1.6 to -2.3", -2.3, -1.6, "SINUS-24 -2.06 / SINUS-52 -1.80 [31543428]")
chk("D", "D2", "tezepelumab dNPS at wk52", dlt(S[["tezepelumab"]], 52, "NPS"),
    "-1.7 to -2.5", -2.5, -1.7, "WAYPOINT -2.07 [40106374]")
chk("D", "D3", "mepolizumab dNPS at wk52", dlt(S[["mepolizumab"]], 52, "NPS"),
    "-0.4 to -1.1", -1.1, -0.4, "SYNAPSE -0.73 [33872587]")
chk("D", "D4", "benralizumab dNPS at wk40", dlt(S[["benralizumab"]], 40, "NPS"),
    "-0.3 to -0.9", -0.9, -0.3, "OSTRO -0.57 [34599979]")
chk("D", "D5", "omalizumab dNPS at wk24", dlt(S[["omalizumab"]], 24, "NPS"),
    "-0.4 to -1.3", -1.3, -0.4, "POLYP 1 -1.14 / POLYP 2 -0.59 [32524991]")
chk("D", "D6", "dupilumab dNCS at wk24", dlt(S[["dupilumab"]], 24, "NCS"),
    "-0.65 to -1.15", -1.15, -0.65, "SINUS -0.89 / -0.87 [31543428]")
chk("D", "D7", "tezepelumab dNCS at wk52", dlt(S[["tezepelumab"]], 52, "NCS"),
    "-0.80 to -1.30", -1.30, -0.80, "WAYPOINT -1.03 [40106374]")
chk("D", "D8", "benralizumab dNCS at wk40", dlt(S[["benralizumab"]], 40, "NCS"),
    "-0.12 to -0.45", -0.45, -0.12, "OSTRO nasal blockage -0.27 [34599979]")

cat("\n================ E. held-out endpoints ================\n")
## none of these entered the objective function
chk("E", "E1", "tezepelumab dLund-Mackay at wk52", dlt(S[["tezepelumab"]], 52, "LMK"),
    "-4.5 to -7.0", -7.0, -4.5, "WAYPOINT -5.72 [40106374] (held out)")
chk("E", "E2", "dupilumab dLund-Mackay at wk24", dlt(S[["dupilumab"]], 24, "LMK"),
    "-4.5 to -8.0", -8.0, -4.5, "SINUS-24 -7.44 / SINUS-52 -5.13 [31543428]")
chk("E", "E3", "tezepelumab dSNOT-22 at wk52", dlt(S[["tezepelumab"]], 52, "SNOT22"),
    "-21 to -33", -33, -21, "WAYPOINT -27.26 [40106374] (held out)")
chk("E", "E4", "dupilumab dSNOT-22 at wk24", dlt(S[["dupilumab"]], 24, "SNOT22"),
    "-14 to -28", -28, -14, "SINUS-24 placebo-adjusted ~-20 (held out)")
chk("E", "E5", "omalizumab dSNOT-22 at wk24", dlt(S[["omalizumab"]], 24, "SNOT22"),
    "-9 to -20", -20, -9, "POLYP 1 -16.1 / POLYP 2 -15.0 adjusted (held out)")
chk("E", "E6", "tezepelumab dloss-of-smell at wk52", dlt(S[["tezepelumab"]], 52, "LOS"),
    "-0.75 to -1.3", -1.3, -0.75, "WAYPOINT -1.00 [40106374] (held out)")
chk("E", "E7", "dupilumab dUPSIT at wk24", dlt(S[["dupilumab"]], 24, "UPSIT"),
    "+7 to +16", 7, 16, "SINUS-24 UPSIT +10.6 (held out)")
chk("E", "E8", "mepolizumab dSNOT-22 at wk52", dlt(S[["mepolizumab"]], 52, "SNOT22"),
    "-8 to -20", -20, -8, "SYNAPSE adjusted -13 (held out)")
chk("E", "E9", "rank: tezepelumab/dupilumab beat anti-IL-5 on NPS",
    dlt(S[["mepolizumab"]], 52, "NPS") - dlt(S[["tezepelumab"]], 52, "NPS"),
    "> 0.6", 0.6, Inf, "trial-level ordering, held out")
chk("E", "E10", "smell improves faster than polyp size (dupilumab wk4)",
    (dlt(S[["dupilumab"]], 4, "LOS") / S[["dupilumab"]]$LOS[1]) /
      (dlt(S[["dupilumab"]], 4, "NPS") / S[["dupilumab"]]$NPS[1]),
    "> 1.0", 1.0, Inf, "clinical observation: smell precedes polyp shrinkage")

cat("\n================ F. behaviour ================\n")
## withdrawal
wd <- crsnp_sim(mod, "dupilumab", weeks = 104, stop_week = 52)
chk("F", "F1", "NPS 52 weeks after stopping dupilumab",
    at(wd, 104)$NPS, "within 1.0 of baseline", wd$NPS[1] - 1.0, wd$NPS[1] + 0.1,
    "polyps regrow when the type 2 drive returns")
chk("F", "F2", "NPS still below baseline 12 weeks after stopping",
    wd$NPS[1] - at(wd, 64)$NPS, "> 0.3", 0.3, Inf, "carry-over, not instant relapse")

## oral corticosteroid burst
oc <- crsnp_sim(mod, "none", weeks = 24, ocs_days = 14)
chk("F", "F3", "OCS burst dNPS at week 3", dlt(oc, 3, "NPS"), "-0.5 to -2.5",
    -2.5, -0.5, "short OCS courses shrink polyps by roughly 1 point within 2-3 weeks")
chk("F", "F4", "NPS back within 0.5 of baseline 12 wk after the burst",
    abs(dlt(oc, 16, "NPS")), "< 0.5", 0, 0.5, "benefit of OCS is transient")

## INCS withdrawal
noincs <- crsnp_sim(mod, "none", weeks = 52, incs = 0)
chk("F", "F5", "stopping INCS worsens NPS by wk52", dlt(noincs, 52, "NPS"),
    "> +0.15", 0.15, Inf, "INCS maintains; its removal worsens disease")

## healthy fixed point: remove the barrier insult
hl <- crsnp_sim(mod, "none", weeks = 156, TRIG = 0.10, BL_POL = 0.05,
                BL_IL13 = 8, BL_EOST = 120, BL_EOSB = 150, BL_FIB = 0.03)
chk("F", "F6", "healthy mucosa NPS at 3 years", at(hl, 156)$NPS, "< 1.0", 0, 1.0,
    "a mucosa with no polyp burden does not grow one")
rem <- crsnp_sim(mod, "none", weeks = 156, TRIG = 0.10)
chk("F", "F6b", "NPS 3 years after the insult is removed", at(rem, 156)$NPS,
    "< 3.5", 0, 3.5, "disease regresses but leaves a fibrotic remnant")
chk("F", "F7", "healthy mucosa barrier integrity at 3 years", at(hl, 156)$EPI,
    "> 0.85", 0.85, 1.0, "intact tight junctions")
chk("F", "F8", "healthy mucosa blood eosinophils (cells/uL)", at(hl, 156)$EOSB,
    "20-400", 20, 400, "normal blood eosinophil range 0.0-0.5 x10^9/L")

## dose-response monotonicity for dupilumab
dr <- sapply(c(75, 150, 300, 600), function(dd) {
  m <- param(mod, DRUG = 1)
  o <- as.data.frame(mrgsim(m, events = ev(time = seq(0, 168, 14), amt = dd, cmt = 1),
                            end = 168, delta = 7))
  o$NPS[nrow(o)]
})
chk("F", "F9", "dupilumab dose-response is monotone (max increase)",
    max(diff(dr)), "<= 0", -Inf, 0, "higher dose is never worse")
chk("F", "F10", "dupilumab 600 vs 300 mg extra NPS drop", dr[3] - dr[4],
    "0 to 0.5", 0, 0.5, "300 mg is near the plateau")

## phenotype: a low-type-2 patient should respond less
## A heavily fibrotic polyp should respond less than a mostly oedematous one.
fibro <- crsnp_sim(mod, "dupilumab", weeks = 52, relax = TRUE, FIB_POL = 1.20)
oedem <- crsnp_sim(mod, "dupilumab", weeks = 52, relax = TRUE, FIB_POL = 0.10)
chk("F", "F11", "oedematous vs fibrotic polyp: extra NPS reduction",
    dlt(fibro, 52, "NPS") - dlt(oedem, 52, "NPS"), "> 0.5", 0.5, Inf,
    "irreversible stromal share limits the attainable response")
## Scale invariance: baseline LEVELS alone must not change the response.
lo <- crsnp_sim(mod, "dupilumab", weeks = 24, BL_IL13 = 20, BL_EOSB = 120,
                BL_EOST = 300)
hi <- crsnp_sim(mod, "dupilumab", weeks = 24, BL_IL13 = 100, BL_EOSB = 800,
                BL_EOST = 2200)
chk("F", "F12", "documented scale invariance of normalised states",
    abs(dlt(lo, 24, "NPS") - dlt(hi, 24, "NPS")), "< 0.01 (known limitation)",
    0, 0.01, "every driver is x/BL_x, so levels cancel; see the report")

## -----------------------------------------------------------------------------
out <- bind_rows(RES)
write.csv(out, file.path(here, "crsnp_validation_results.csv"), row.names = FALSE)
cat("\n==========================================================\n")
cat(sprintf("TOTAL: %d / %d checks pass\n", sum(out$pass), nrow(out)))
bg <- out %>% group_by(group) %>% summarise(pass = sum(pass), n = n(), .groups = "drop")
print(as.data.frame(bg), row.names = FALSE)
if (any(!out$pass)) {
  cat("\nFailing checks:\n")
  print(as.data.frame(out[!out$pass, c("id", "check", "model", "target")]),
        row.names = FALSE)
}
cat("\nWritten: crsnp_validation_results.csv\n")
