## =============================================================================
##  ckd_validate.R — structural, PK, trial and cross-sectional checks for v2
##      Rscript ckd_validate.R
##  Writes ckd_validation_results.csv and exits non-zero if a structural check
##  fails. Trial / cross-sectional misses are reported, not hidden.
## =============================================================================
source("ckd_trials.R")
anch <- read.csv("ckd_validation_anchors.csv", stringsAsFactors = FALSE)
base <- ckd_build()
res <- list()
add <- function(id, quantity, value, lo, hi, role, target = NA) {
  pass <- !is.na(value) && value >= lo && value <= hi
  res[[length(res) + 1]] <<- data.frame(id = id, quantity = quantity, target = target, model = signif(value, 4),
                                        lo = lo, hi = hi, role = role, result = ifelse(pass, "PASS", "MISS"))
  cat(sprintf("%-4s %-58s model %9.4g  [%g, %g]  %s\n", id, substr(quantity, 1, 58), value, lo, hi,
              ifelse(pass, "PASS", "MISS")))
}
A <- function(id, value) { a <- anch[anch$id == id, ]; add(id, a$quantity, value, a$lo, a$hi, a$role, a$target) }

## ---------------- S: structure ------------------------------------------------
st_names <- names(init(base))
h <- ckd_equilibrate(ckd_healthy(base), 3000)
h0 <- unlist(as.list(init(h)))[st_names]
h1 <- as.data.frame(mrgsim(h, end = 3650, delta = 3650))[2, st_names]
rel <- abs(unlist(h1) - h0) / pmax(abs(h0), 1e-3); rel <- rel[!names(rel) %in% c("VC")]
add("S1", "Healthy kidney is a fixed point (max rel. drift over 10 y)", max(rel), 0, 1e-4, "structural")
add("S2", "Healthy eGFR (mL/min/1.73m2)", h0[["N"]] * h0[["H"]] * 100, 99.9, 100.1, "structural")
pt <- ckd_trial_patient(base, egfr = 50, uacr = 1700, sbp = 145, dm = 1)
p0 <- unlist(as.list(init(pt)))[st_names]
p1 <- as.data.frame(mrgsim(param(pt, FREEZE = 1), end = 365, delta = 365))[2, st_names]
rel <- abs(unlist(p1) - p0) / pmax(abs(p0), 1e-3); rel <- rel[!names(rel) %in% c("VC", "TESKD")]
add("S3", "Patient fast states at equilibrium (frozen N, max rel. drift 1 y)", max(rel), 0, 1e-4, "structural")
add("S4", "Patient baseline eGFR reproduces request (50)", p0[["N"]] * p0[["H"]] * 100, 49.9, 50.1, "structural")
add("S5", "Patient baseline UACR reproduces request (1700)", p0[["UACR"]], 1690, 1710, "structural")
nh <- ckd_sim(pt, list(), end = 10 * 365, delta = 30)
add("S6", "Untreated eGFR monotonic decline over 10 y (max rise)", max(diff(nh$eGFRo)), -Inf, 1e-6, "structural")
add("S7", "No negative state over 10 y untreated", min(as.matrix(nh[, st_names])), 0, Inf, "structural")
tr <- ckd_sim(pt, ckd_scenarios[["Ramipril + dapagliflozin + finerenone"]], end = 3 * 365, delta = 1)
add("S8", "No negative state, triple therapy 3 y", min(as.matrix(tr[, st_names])), -1e-9, Inf, "structural")

## ---------------- P: PK half-lives (healthy eGFR 100, single dose) --------------
thalf <- function(drug, amt, var, from, to) {
  m <-mrgsim_d(h, as.data.frame(ckd_dose(drug, amt, end = 0.5)) %>% mutate(ID = 1), end = 4, delta = 1 / 96)
  d <- as.data.frame(m); d <- d[d$time >= from & d$time <= to & d[[var]] > 0, ]
  log(2) / -coef(lm(log(d[[var]]) ~ d$time))[2] * 24
}
add("P1", "Ramiprilat elimination t1/2 at eGFR 100 (h; label 13-17)", thalf("ramipril", 10, "Cram_ngmL", 1, 3), 12, 18, "pk")
add("P2", "EXP3174 t1/2 (h; label 6-9)", thalf("losartan", 100, "Cexp_ngmL", 0.5, 2), 6, 9, "pk")
add("P3", "Finerenone t1/2 (h; label 2-3)", thalf("finerenone", 20, "Cfin_ngmL", 0.3, 0.8), 1.7, 3, "pk")
add("P4", "Dapagliflozin t1/2 (h; 1-cpt simplification of 12.9 h terminal)", thalf("dapagliflozin", 10, "Cdap_ngmL", 0.3, 1), 4, 13, "pk")
add("P5", "Roxadustat t1/2 (h; label 12-15 in CKD)", thalf("roxadustat", 100, "Crox_ugmL", 1, 3), 11, 16, "pk")
fin20 <- ckd_sim(h, list(finerenone = list(amt = 20)), end = 1, delta = 1 / 96)
add("P6", "Finerenone 20 mg Cmax (ng/mL; label ~160-250)", max(fin20$Cfin_ngmL), 100, 300, "pk")
ram <- ckd_sim(pt, list(ramipril = list(amt = 10)), end = 30, delta = 1 / 24)
add("P7", "Ramipril 10 mg trough ACE inhibition at steady state", min(ram$ACEinh[ram$time > 25]), 0.7, 0.99, "pk")

## ---------------- A/H: trials ---------------------------------------------------
dap <- trial_metrics(pt, "dapagliflozin", 10, years = 2.6, acute_day = 14, chronic_from = 14)
fin <- trial_metrics(pt, "finerenone", 20, years = 2.6, acute_day = 120, chronic_from = 120)
none <- trial_arm(pt, years = 2.6, background = list(), delta = 7)
A("A1", slope(none, 120, 2.6 * 365))
A("A2", fin$slope_pl)
A("A3", dap$acute); A("A4", dap$slope_diff); A("A5", dap$uacr_ratio)
A("A6", fin$acute); A("A7", fin$slope_diff); A("A8", fin$dK)
for (k in seq_along(c(7.5, 10, 15, 20))) {
  d <- c(7.5, 10, 15, 20)[k]
  r <- trial_metrics(pt, "finerenone", d, years = 0.3, acute_day = 90)
  A(paste0("A", 8 + k), (at(r$tx, 90, "UACR") / at(r$tx, 0, "UACR")) / (at(r$pl, 90, "UACR") / at(r$pl, 0, "UACR")))
}
los_pl <- trial_arm(pt, years = 0.4, background = list())
los <- trial_arm(pt, list(losartan = list(amt = 100)), years = 0.4, background = list())
A("A13", (at(los, 120, "UACR") / at(los, 0, "UACR")) / (at(los_pl, 120, "UACR") / at(los_pl, 0, "UACR")))
A("H1", fin$uacr_ratio)
A("H2", 100 * (1 - fin$slope_pl / slope(none, 120, 2.6 * 365)))
A("H3", 100 * ((at(los, 14) - at(los, 0)) - (at(los_pl, 14) - at(los_pl, 0))) / at(los, 0))
A("H4", dap$dSBP); A("H5", fin$dSBP)

## roxadustat: anaemic G4-5 patient (baseline Hb 8.9 as in Chen 2019: EPOcap 0.15), ramipril background
an <- ckd_trial_patient(param(base, EPOcap = 0.15), egfr = 17, uacr = 800, sbp = 140, dm = 0, epocap = 0.15)
rx_pl <- trial_arm(an, years = 8 * 7 / 365, delta = 1)
rx <- trial_arm(an, list(roxadustat = list(amt = 100, ii = 7 / 3)), years = 8 * 7 / 365, delta = 1)
cat(sprintf("     roxadustat patient: baseline Hb %.2f, eGFR %.1f\n", at(rx, 0, "HB"), at(rx, 0)))
A("H6", (at(rx, 56, "HB") - at(rx, 0, "HB")) - (at(rx_pl, 56, "HB") - at(rx_pl, 0, "HB")))
A("H7", (at(rx, 56, "HEPC") - at(rx, 0, "HEPC")) - (at(rx_pl, 56, "HEPC") - at(rx_pl, 0, "HEPC")))

## cross-sectional CKD-MBD / Hb (equilibria at UACR 300, SBP 135, T2D)
xs <- function(g) as.list(init(ckd_equilibrate(ckd_patient(base, egfr = g, uacr = 300, sbp = 135, dm = 1), 4000)))
x60 <- xs(60); x45 <- xs(45); x20 <- xs(20); x12 <- xs(12)
A("H8", as.numeric(x60$FGF23 / 60 > x60$PTH / 40))
A("H9", x45$PHOS); A("H10", x12$PHOS); A("H11", x45$PTH); A("H12", x12$PTH); A("H13", x20$CALC)
A("H14", x45$HB); A("H15", x20$HB)
A("H16", at(fin$pl, 0, "K"))

out <- do.call(rbind, res)
write.csv(out, "ckd_validation_results.csv", row.names = FALSE)
cat(sprintf("\nstructural/PK: %d/%d pass | fitted: %d/%d | held-out: %d/%d | total %d/%d\n",
            sum(out$result[out$role %in% c("structural", "pk")] == "PASS"), sum(out$role %in% c("structural", "pk")),
            sum(out$result[out$role == "fitted"] == "PASS"), sum(out$role == "fitted"),
            sum(out$result[out$role == "held-out"] == "PASS"), sum(out$role == "held-out"),
            sum(out$result == "PASS"), nrow(out)))
if (any(out$result[out$role == "structural"] != "PASS")) quit(status = 1)
