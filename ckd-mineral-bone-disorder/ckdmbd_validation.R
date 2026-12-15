## =============================================================================
##  ckdmbd_validation.R — quantitative validation suite for the CKD-MBD v2 model
##
##  Run:  Rscript ckdmbd_validation.R           (writes ckdmbd_validation_output.txt)
##
##  Three groups of checks:
##    A. structural    — conservation, fixed points, solver health, monotonicity
##    B. calibration   — targets the parameters were fitted to
##    C. held out      — behaviour nobody tuned; these are allowed to fail and
##                       the failures are reported, not tuned away
##    D. falsifiers    — break a mechanism and confirm the model notices
## =============================================================================

suppressPackageStartupMessages({library(mrgsolve); library(dplyr)})
source("ckdmbd_mrgsolve_model.R")

RES <- list()
chk <- function(group, name, value, lo, hi, units = "", note = "") {
  ok <- is.finite(value) && value >= lo && value <= hi
  RES[[length(RES)+1]] <<- data.frame(
    group = group, check = name, value = round(value, 4),
    target = sprintf("%g to %g", lo, hi), units = units,
    pass = ok, note = note, stringsAsFactors = FALSE)
  cat(sprintf("%-4s %-58s %10.3f  [%g, %g] %-8s %s\n",
              group, name, value, lo, hi, units, ifelse(ok, "PASS", "**FAIL**")))
  invisible(ok)
}

cat("=== building phenotypes ===\n")
st_hl  <- NORMAL_INIT
st_ckd <- ckdmbd_runin(covs = CKD5D_COVS, years = 6, vc0 = 120)
st_g4  <- ckdmbd_runin(covs = CKD4_COVS,  years = 6, vc0 = 40)
HL_COVS <- list(GFR = 90, HD = 0, PI_IN = 1000, D25_SUN = 1, DOSE_SEV = 0)

b_hl  <- ckdmbd_labs(st_hl,  HL_COVS)
b_g4  <- ckdmbd_labs(st_g4,  CKD4_COVS)
b_ckd <- ckdmbd_labs(st_ckd, CKD5D_COVS)

sev   <- modifyList(CKD5D_COVS, list(DOSE_SEV = 4800))
nob   <- modifyList(CKD5D_COVS, list(DOSE_SEV = 0))

yr <- function(state, covs = CKD5D_COVS, days = 365, ...)
  ckdmbd_predialysis(ckdmbd_run(state, days = days, covs = covs, ...), last = TRUE)

## ---------------------------------------------------------------------------
cat("\n=== A. structural ===\n")
## ---------------------------------------------------------------------------
o10 <- ckdmbd_run(NORMAL_INIT, days = 3650, delta = 240, covs = HL_COVS)
for (v in c("iPTH","sPi","sCa","s125D","s25D","sFGF23","sKL","BMDobs")) {
  drift <- 100*(o10[[v]][nrow(o10)]/o10[[v]][1] - 1)
  chk("A", paste0("healthy 10-year drift in ", v), drift, -0.01, 0.01, "%")
}
chk("A", "healthy subject accumulates no calcification",
    o10$VCsc[nrow(o10)], 0, 1e-9, "AU")
chk("A", "no NaN / Inf anywhere in the 10-year healthy run",
    as.numeric(all(is.finite(as.matrix(o10[, sapply(o10, is.numeric)])))), 1, 1)

## dialysis session actually removes phosphate, and phosphate rebounds
owk <- ckdmbd_run(st_ckd, days = 14, delta = 0.25, covs = CKD5D_COVS)
w2  <- owk[owk$time >= 7*24 & owk$time <= 9*24, ]
drop <- 100*(1 - min(w2$sPi)/max(w2$sPi))
chk("A", "intradialytic phosphate fall", drop, 35, 70, "%",
    "Spalding 2002 / Minutolo 2002: biphasic, ~40-60 % fall")
reb <- 100*(w2$sPi[which.min(w2$sPi) + 8]/min(w2$sPi) - 1)   # +2 h
chk("A", "2-hour post-dialysis phosphate rebound", reb, 5, 60, "%")

## monotone dose-response of the binder
pisev <- sapply(c(0, 1600, 3200, 4800, 6400), function(d)
  yr(st_ckd, modifyList(CKD5D_COVS, list(DOSE_SEV = d)), days = 56)$sPi)
chk("A", "sevelamer phosphate response is monotone",
    as.numeric(all(diff(pisev) < 0)), 1, 1)

## ---------------------------------------------------------------------------
cat("\n=== B. calibration targets ===\n")
## ---------------------------------------------------------------------------
chk("B", "CKD G5D baseline iPTH", b_ckd$iPTH, 300, 800, "pg/mL",
    "prevalent HD, enriched for SHPT")
chk("B", "CKD G5D baseline pre-dialysis phosphate", b_ckd$sPi, 5.5, 8.0, "mg/dL")
chk("B", "CKD G5D baseline corrected calcium", b_ckd$sCaCor, 8.8, 10.2, "mg/dL")
chk("B", "CKD G5D baseline 1,25(OH)2D", b_ckd$s125D, 5, 20, "pg/mL")
chk("B", "CKD G5D baseline 25(OH)D", b_ckd$s25D, 12, 25, "ng/mL")
chk("B", "CKD G5D baseline FGF23 (fold normal)", b_ckd$sFGF23/45, 15, 100, "x",
    "Isakova 2011; Gutierrez 2005")
chk("B", "CKD G5D soluble Klotho (fraction of normal)", b_ckd$sKL, 0.20, 0.50, "x")

p5 <- yr(st_ckd, sev, cin = 90)
chk("B", "cinacalcet 90 mg/d: iPTH change at 1 y",
    100*(p5$iPTH/b_ckd$iPTH - 1), -55, -33, "%", "Block 2004: -43 %")
p6 <- yr(st_ckd, sev, etel = 5)
chk("B", "etelcalcetide 5 mg 3x/wk: iPTH change at 1 y",
    100*(p6$iPTH/b_ckd$iPTH - 1), -62, -38, "%", "Block 2017: median -55 %")
chk("B", "etelcalcetide beats cinacalcet on iPTH",
    as.numeric(p6$iPTH < p5$iPTH), 1, 1, "", "Block 2017 head to head")
p7 <- yr(st_ckd, sev, par = 4)
chk("B", "paricalcitol 4 mcg 3x/wk: iPTH change at 1 y",
    100*(p7$iPTH/b_ckd$iPTH - 1), -58, -32, "%", "Sprague 2003: -40 to -50 %")
chk("B", "paricalcitol raises serum calcium", p7$sCaCor - b_ckd$sCaCor,
    0.05, 0.60, "mg/dL")

p3 <- yr(st_ckd, sev, days = 56)
p2 <- yr(st_ckd, nob, days = 56)
chk("B", "sevelamer 4800 vs no binder: phosphate difference at 8 wk",
    p3$sPi - p2$sPi, -3.0, -1.2, "mg/dL",
    "Treat-to-Goal / DCOR: 1.5-2.5 mg/dL")

cab <- modifyList(CKD5D_COVS, list(DOSE_SEV = 0, DOSE_CAB = 1200))
v_cab <- yr(st_ckd, cab)$VCsc / b_ckd$VCsc
v_sev <- yr(st_ckd, sev)$VCsc / b_ckd$VCsc
chk("B", "calcium-binder calcification progression at 1 y",
    100*(v_cab - 1), 15, 40, "%", "Chertow 2002 Treat-to-Goal: +25 %")
chk("B", "sevelamer calcification progression at 1 y",
    100*(v_sev - 1), 0, 10, "%", "Chertow 2002: no significant change")

p8 <- yr(st_ckd, sev, etel = 5, chol = 2000, days = 182)
chk("B", "cholecalciferol 2000 IU/d: 25(OH)D at 6 months", p8$s25D, 30, 50,
    "ng/mL", "about +10 ng/mL per 1000 IU/day")

p9 <- yr(st_ckd, sev, etel = 5, chol = 2000, den = 60)
p8y<- yr(st_ckd, sev, etel = 5, chol = 2000)
chk("B", "denosumab BMD gain over the same regimen without it",
    100*(p9$BMDobs/p8y$BMDobs - 1), 3.0, 9.0, "%",
    "Chen 2014 / Festuccia 2017: +5 to +9 %/yr lumbar spine")

## ---------------------------------------------------------------------------
cat("\n=== C. held-out behaviour (not fitted) ===\n")
## ---------------------------------------------------------------------------
## 1. The CKD biomarker sequence: FGF23 rises before phosphate (Isakova 2011)
seq_out <- ckdmbd_run(NORMAL_INIT, days = 3650, delta = 24,
                      covs = list(GFR = 30, HD = 0, PI_IN = 1200, D25_SUN = 0.8))
t_f <- seq_out$time[which(seq_out$sFGF23 > 2*45)[1]]/24
t_p <- seq_out$time[which(seq_out$sPi   > 4.5)[1]]/24
chk("C", "days to double FGF23 at GFR 30", t_f, 0, 60, "d")
chk("C", "FGF23 doubles before phosphate leaves the normal range",
    as.numeric(is.na(t_p) || t_f < t_p), 1, 1, "", "Isakova 2011 Kidney Int")
chk("C", "CKD G3b-4 FGF23 is elevated but below dialysis levels",
    b_g4$sFGF23, 150, 2500, "pg/mL")
chk("C", "CKD G4 iPTH", b_g4$iPTH, 100, 600, "pg/mL")
chk("C", "CKD G4 phosphate still near normal", b_g4$sPi, 3.5, 5.5, "mg/dL")

## 2. Adynamic bone from over-suppression
pov <- yr(st_ckd, sev, etel = 15, par = 8)
chk("C", "over-suppression drives iPTH below the KDIGO floor",
    pov$iPTH, 0, 130, "pg/mL")
chk("C", "and collapses bone turnover (CTX, fraction of baseline)",
    pov$CTX/b_ckd$CTX, 0, 0.55, "x", "adynamic bone disease")
chk("C", "while measured BMD does NOT fall (low turnover raises mineralisation)",
    100*(pov$BMDobs/b_ckd$BMDobs - 1), -1, 12, "%")

## 3. Dialysate calcium
lo_ca <- yr(st_ckd, modifyList(sev, list(CA_DIAL = 1.00)), days = 84)
hi_ca <- yr(st_ckd, modifyList(sev, list(CA_DIAL = 1.50)), days = 84)
chk("C", "dialysate calcium 1.0 vs 1.5 mmol/L: serum calcium difference",
    hi_ca$sCaCor - lo_ca$sCaCor, 0.3, 2.5, "mg/dL")
chk("C", "low dialysate calcium raises PTH",
    as.numeric(lo_ca$iPTH > hi_ca$iPTH), 1, 1)

## 4. Dietary phosphate
lo_pi <- yr(st_ckd, modifyList(sev, list(PI_IN = 700)),  days = 84)
hi_pi <- yr(st_ckd, modifyList(sev, list(PI_IN = 1600)), days = 84)
chk("C", "diet 700 vs 1600 mg P/day: pre-dialysis phosphate difference",
    hi_pi$sPi - lo_pi$sPi, 1.0, 4.0, "mg/dL")

## 5. Residual renal function
rrf <- yr(st_ckd, modifyList(sev, list(GFR = 8)), days = 84)
no_rrf <- yr(st_ckd, modifyList(sev, list(GFR = 0.5)), days = 84)
chk("C", "residual renal function lowers phosphate", no_rrf$sPi - rrf$sPi,
    0.2, 3.0, "mg/dL")

## 6. Transplant-like recovery of GFR reverses the phenotype
tx <- yr(st_ckd, list(GFR = 60, HD = 0, PI_IN = 1000, D25_SUN = 1,
                      DOSE_SEV = 0), days = 365)
chk("C", "restoring GFR to 60 normalises phosphate", tx$sPi, 2.5, 4.5, "mg/dL")
chk("C", "restoring GFR to 60 lowers FGF23 by more than 90 %",
    100*(1 - tx$sFGF23/b_ckd$sFGF23), 90, 100, "%")
chk("C", "but the parathyroid gland does not fully involute in a year",
    tx$PTGm, 1.3, 5.0, "x", "tertiary hyperparathyroidism after transplant")
chk("C", "and calcification does not regress",
    as.numeric(tx$VCsc >= as.numeric(st_ckd[["VC"]])), 1, 1)

## ---------------------------------------------------------------------------
cat("\n=== D. structural falsifiers ===\n")
## ---------------------------------------------------------------------------
## Remove the loss of renal FGF23 clearance -> most of the elevation goes
clf <- modifyList(CKD5D_COVS, list(CLF_MIN = 1.0))
st_clf <- ckdmbd_runin(covs = clf, years = 6, vc0 = 120)
chk("D", "restoring normal FGF23 clearance removes >50 % of the elevation",
    100*(1 - ckdmbd_labs(st_clf, clf)$sFGF23/b_ckd$sFGF23), 50, 100, "%",
    "in this model substrate + clearance, not Klotho, set the dialysis level")

## How much does Klotho resistance itself contribute? Reported, not asserted.
kl <- modifyList(CKD5D_COVS, list(PKL = 0.0))
st_kl <- ckdmbd_runin(covs = kl, years = 6, vc0 = 120)
chk("C", "contribution of Klotho loss to the FGF23 elevation",
    100*(1 - ckdmbd_labs(st_kl, kl)$sFGF23/b_ckd$sFGF23), 0, 100, "%",
    "small on dialysis: tubular phosphate reabsorption is already maximally off")

## Remove the phosphate drive on FGF23 -> FGF23 barely rises in CKD
f0 <- modifyList(CKD5D_COVS, list(EMAXF = 0))
st_f0 <- ckdmbd_runin(covs = f0, years = 6, vc0 = 120)
chk("D", "removing the phosphate drive leaves FGF23 under 5x normal",
    ckdmbd_labs(st_f0, f0)$sFGF23/45, 0, 5, "x")

## Remove parathyroid hyperplasia -> much milder SHPT
ph <- modifyList(CKD5D_COVS, list(KPROL = 0))
st_ph <- ckdmbd_runin(covs = ph, years = 6, vc0 = 120)
chk("D", "blocking gland hyperplasia cuts steady-state iPTH by >40 %",
    100*(1 - ckdmbd_labs(st_ph, ph)$iPTH/b_ckd$iPTH), 40, 100, "%")

## Remove the calcium load term -> calcium and sevelamer binders converge
cab0 <- modifyList(cab, list(BCA_VC = 0))
chk("D", "without the calcium-load term the two binders calcify alike",
    abs(100*(yr(st_ckd, cab0)$VCsc/b_ckd$VCsc - v_sev)), 0, 5, "%")

## Zero dialysis -> phosphate must run away
z <- ckdmbd_run(st_ckd, days = 28, covs = modifyList(CKD5D_COVS, list(HD = 0)))
chk("D", "stopping dialysis makes phosphate rise steeply",
    z$sPi[nrow(z)] - b_ckd$sPi, 3, 40, "mg/dL")

## ---------------------------------------------------------------------------
out <- bind_rows(RES)
cat("\n==================================================================\n")
cat(sprintf("TOTAL: %d/%d checks pass\n", sum(out$pass), nrow(out)))
by <- out %>% group_by(group) %>% summarise(pass = sum(pass), n = n())
print(as.data.frame(by), row.names = FALSE)
if (any(!out$pass)) {
  cat("\nFAILED CHECKS (reported, not tuned away):\n")
  print(as.data.frame(out[!out$pass, c("group","check","value","target","note")]),
        row.names = FALSE)
}
write.csv(out, "ckdmbd_validation_results.csv", row.names = FALSE)
cat("\nwritten: ckdmbd_validation_results.csv\n")
