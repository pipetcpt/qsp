## =====================================================================
##  cos_validation_check.R — regression check for the COS QSP model
##
##  WHY THIS FILE EXISTS
##  --------------------
##  `cos_reference_check.py` was written because the original build
##  environment had no R, so every number in README.md came from the
##  Python/scipy re-implementation and the mrgsolve model itself was
##  never compiled or run. When it was finally run (validation of
##  2026-12-16) it did not build at all, and once it built its driver
##  disagreed with the reference on the trigger day, the coasting rule,
##  the last antagonist dose and the simulation horizon.
##
##  This script closes that gap from the R side: it runs the mrgsolve
##  model and asserts, number by number, that it reproduces
##  `cos_reference_output.txt`. It needs no Python and no network.
##
##  Run:  Rscript cos_validation_check.R
##  Exit: 0 when every check passes, 1 otherwise.
## =====================================================================

suppressMessages({library(mrgsolve); library(dplyr)})

HERE <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) ".")
if (!file.exists(file.path(HERE, "cos_mrgsolve_model.R"))) HERE <- "."
src <- readLines(file.path(HERE, "cos_mrgsolve_model.R"))
k   <- grep("^if \\(interactive\\(\\)\\) \\{", src)
eval(parse(text = paste(src[1:(k - 1)], collapse = "\n")), envir = globalenv())

PASS <- 0L; FAIL <- 0L
chk <- function(label, got, want, tol) {
  ok <- is.finite(got) && abs(got - want) <= tol
  if (ok) PASS <<- PASS + 1L else FAIL <<- FAIL + 1L
  cat(sprintf("  [%s] %-46s %10.4g  (ref %.4g +/- %.3g)\n",
              if (ok) "ok" else "FAIL", label, got, want, tol))
  invisible(ok)
}

cat("=== 0. structure ===\n")
chk("ODE compartments", length(init(mod)), 65, 0)
chk("parameters",       length(param(mod)), 142, 0)

## ---------------------------------------------------------------------
## 1. the 22-arm scenario library, against cos_reference_output.txt
##    columns: dstim E2trg P4trg foll(>=11mm) OPU MII AUCveg Hct asc
## ---------------------------------------------------------------------
cat("\n=== 1. 22 scenario arms vs the python reference (tend = 34 d) ===\n")
REF <- list(
  list("S1  rFSH 150 + hCG",  PT_NORMAL,  cos_protocol(luteal_p4 = 600),
       c(11.4, 1615, 0.66,  9.3,  8.0,  6.3, 10.84, 39.3, 0.27)),
  list("S2  rFSH 100",        PT_NORMAL,  cos_protocol(fsh_dose = 100, luteal_p4 = 600),
       c(11.4, 1336, 0.55,  7.5,  6.8,  5.2, 10.84, 38.6, 0.11)),
  list("S3  AFC 25 + hCG",    PT_PCOS,    cos_protocol(luteal_p4 = 600),
       c(12.4, 3594, 1.31, 18.3, 15.7, 12.5,  9.87, 45.4, 1.56)),
  list("S4  AFC 25 agonist",  PT_PCOS,    cos_protocol(trigger = "ago", fresh = FALSE),
       c(12.4, 3594, 1.31, 18.3, 14.7, 11.5,  0.42, 38.2, 0.02)),
  list("S5  AFC 25 rFSH 75",  PT_PCOS,    cos_protocol(fsh_dose = 75, luteal_p4 = 600),
       c(12.4, 2416, 0.89, 12.5, 11.3,  8.7,  9.88, 41.7, 0.78)),
  list("S6  AFC 25 cabergoline", PT_PCOS, cos_protocol(cab = TRUE, luteal_p4 = 600),
       c(12.4, 3594, 1.31, 18.3, 15.7, 12.5,  9.87, 43.9, 1.29)),
  list("S7  AFC 25 coasting", PT_PCOS,    cos_protocol(fsh_stop = 8, luteal_p4 = 600),
       c( 9.4, 1503, 0.69, 14.7, 12.4,  8.1, 12.89, 39.0, 0.20)),
  list("S8  poor, rFSH 300",  PT_POOR,    cos_protocol(fsh_dose = 300, luteal_p4 = 600),
       c(12.4,  889, 0.35,  4.3,  3.7,  3.1,  9.86, 38.1, 0.01)),
  list("S9  poor + hMG LH",   PT_POOR,    cos_protocol(fsh_dose = 225, hmg_lh = 75, luteal_p4 = 600),
       c(12.4,  955, 0.33,  4.2,  3.6,  2.9,  9.87, 38.1, 0.01)),
  list("S10 corifollitropin", PT_NORMAL,  cos_protocol(cori = 150, luteal_p4 = 600),
       c(11.4, 2088, 0.84, 10.8,  9.4,  7.6, 10.83, 41.3, 0.71)),
  list("S11 no antagonist",   PT_NORMAL,  cos_protocol(ant_start = 0, luteal_p4 = 600),
       c(16.4,  139, 18.75, 0.0,  0.2,  0.0,  6.20, 38.1, 0.00)),
  list("S12 dual trigger",    PT_PCOS,    cos_protocol(trigger = "dual", luteal_p4 = 600),
       c(12.4, 3594, 1.31, 18.3, 14.7, 11.5,  5.85, 38.3, 0.05)),
  list("S13 agonist + fresh", PT_PCOS,    cos_protocol(trigger = "ago", fresh = TRUE, luteal_p4 = 600),
       c(12.4, 3594, 1.31, 18.3, 14.7, 11.5,  5.17, 38.2, 0.02)),
  list("S14 retrieval at 40 h", PT_NORMAL, cos_protocol(opu_delay = 40/24, luteal_p4 = 600),
       c(11.4, 1615, 0.66,  9.3,  7.6,  5.3, 10.66, 39.9, 0.40)),
  list("S15 age 41, AFC 8",   PT_OLDER,   cos_protocol(fsh_dose = 300, luteal_p4 = 600),
       c(11.4, 1305, 0.53,  7.0,  6.1,  4.9, 10.84, 38.5, 0.10)),
  list("S16 AFC 25 freeze-all", PT_PCOS,  cos_protocol(fresh = FALSE),
       c(12.4, 3594, 1.31, 18.3, 15.7, 12.5,  5.17, 45.5, 1.57)),
  list("S17 AFC 25 PPOS",     PT_PCOS,    cos_protocol(ppos = TRUE, ant_start = 0,
                                                       trigger = "ago", fresh = FALSE),
       c(12.4, 3866, 5.22, 18.2, 14.7, 11.4,  0.36, 38.1, 0.01)),
  list("S18 AFC 32 + hCG fresh", PT_EXTREME, cos_protocol(luteal_p4 = 600),
       c(12.4, 4026, 1.49, 20.7, 18.5, 14.4,  9.86, 46.2, 1.74)),
  list("S19 AFC 32 agonist",  PT_EXTREME, cos_protocol(trigger = "ago", fresh = FALSE),
       c(12.4, 4026, 1.49, 20.7, 17.1, 13.2,  0.42, 38.3, 0.04)),
  list("S20 AFC 32 cabergoline", PT_EXTREME, cos_protocol(cab = TRUE, fresh = FALSE),
       c(12.4, 4026, 1.49, 20.7, 18.5, 14.4,  5.16, 44.5, 1.44)),
  list("S21 AFC 32 freeze-all", PT_EXTREME, cos_protocol(fresh = FALSE),
       c(12.4, 4026, 1.49, 20.7, 18.5, 14.4,  5.16, 46.2, 1.74))
)
TOL <- c(0.05, 2.0, 0.02, 0.1, 0.1, 0.1, 0.02, 0.1, 0.015)
NMS <- c("dstim", "E2trg", "P4trg", "foll11", "OPU", "MII", "AUCveg", "Hct", "asc")
for (r in REF) {
  e <- cos_endpoints(run_cos(mod, r[[2]], r[[3]], tend = 34))
  got <- c(e$stim_days, e$E2_trig, e$P4_trig, e$foll11, e$oocytes, e$MII,
           e$AUC_vegf, e$HCT_max, e$ASC_max)
  for (j in seq_along(got)) chk(sprintf("%s %s", r[[1]], NMS[j]), got[j], r[[4]][j], TOL[j])
}

## ---------------------------------------------------------------------
## 2. sweep B — one ligand, three kernels (the model's central claim)
## ---------------------------------------------------------------------
cat("\n=== 2. trigger sweep in the AFC-32 patient (tend = 30 d) ===\n")
TRIG <- list(
  list("hCG 10000", cos_protocol(hcg_dose = 10000, fresh = FALSE), c(5.16, 6.21, 18.5, 14.4, 46.2, 1.74)),
  list("hCG  5000", cos_protocol(hcg_dose =  5000, fresh = FALSE), c(3.55, 4.75, 18.5, 14.3, 45.0, 1.36)),
  list("hCG  2500", cos_protocol(hcg_dose =  2500, fresh = FALSE), c(1.76, 3.12, 18.5, 13.7, 41.0, 0.57)),
  list("hCG  1500", cos_protocol(hcg_dose =  1500, fresh = FALSE), c(0.71, 1.59, 18.5, 12.2, 38.2, 0.02)),
  list("dual",      cos_protocol(trigger = "dual", fresh = FALSE), c(1.13, 1.97, 17.2, 13.2, 38.5, 0.09)),
  list("agonist",   cos_protocol(trigger = "ago",  fresh = FALSE), c(0.41, 0.52, 17.1, 13.2, 38.3, 0.04)))
for (r in TRIG) {
  e <- cos_endpoints(run_cos(mod, PT_EXTREME, r[[2]], tend = 30))
  got <- c(e$AUC_vegf, e$AUC_meiosis, e$oocytes, e$MII, e$HCT_max, e$ASC_max)
  tol <- c(0.02, 0.02, 0.1, 0.1, 0.1, 0.015)
  nms <- c("AUCveg", "AUCmat", "OPU", "MII", "Hct", "asc")
  for (j in seq_along(got)) chk(sprintf("%s %s", r[[1]], nms[j]), got[j], r[[3]][j], tol[j])
}

## ---------------------------------------------------------------------
## 3. sweep C — the 34-38 h retrieval window
## ---------------------------------------------------------------------
cat("\n=== 3. retrieval-timing sweep, AFC 12 (tend = 30 d) ===\n")
OPUREF <- list(c(28, 7.9, 5.2), c(32, 8.0, 5.9), c(34, 8.0, 6.1), c(36, 8.0, 6.3),
               c(38, 8.0, 6.3), c(40, 7.6, 5.3), c(44, 3.1, 0.8))
for (r in OPUREF) {
  e <- cos_endpoints(run_cos(mod, PT_NORMAL,
        cos_protocol(opu_delay = r[1]/24, luteal_p4 = 600), tend = 30))
  chk(sprintf("%2.0f h oocytes", r[1]), e$oocytes, r[2], 0.1)
  chk(sprintf("%2.0f h MII",     r[1]), e$MII,     r[3], 0.1)
}

## ---------------------------------------------------------------------
## 4. the unstimulated cycle is mono-ovulatory without being told so
## ---------------------------------------------------------------------
cat("\n=== 4. unstimulated cycle (no drug of any kind) ===\n")
nat <- run_cos(mod, PT_NORMAL, cos_protocol(fsh_dose = 0, ant_start = 0,
               trigger = "none", fresh = FALSE, name = "natural"), tend = 34)
nf <- function(d) max(sapply(seq_len(nrow(nat)), function(j)
        sum(sapply(1:10, function(i)
          (nat[[paste0("D", i)]][j] >= d) * (12/10) * nat[[paste0("V", i)]][j]))))
chk("follicles >= 16 mm (mono-ovulation)", nf(16),            1.19, 0.05)
chk("E2 peak (pg/mL)",                     max(nat$E2),     429.5, 2.0)
chk("day of the E2 peak (d)",              nat$time[which.max(nat$E2)], 10.90, 0.05)
chk("LH surge (IU/L)",                     max(nat$LH),      55.7, 0.5)
chk("day of the LH surge (d)",             nat$time[which.max(nat$LH)], 11.25, 0.05)
chk("dominant follicle diameter (mm)",     max(nat$D1),      16.90, 0.05)
chk("FSH early-follicular peak (IU/L)",    max(nat$FSHTOTAL[nat$time <= 6]), 7.82, 0.05)
chk("FSH nadir before ovulation (IU/L)",   min(nat$FSHTOTAL[nat$time < 13]),  2.56, 0.05)
chk("mid-luteal P4 peak (ng/mL)",          max(nat$P4),      12.49, 0.1)

## ---------------------------------------------------------------------
## 5. drug PK and the endocrine response of the standard arm
## ---------------------------------------------------------------------
cat("\n=== 5. PK / endocrine, antagonist + rFSH 150 + hCG 10 000 ===\n")
s1 <- run_cos(mod, PT_NORMAL, cos_protocol(luteal_p4 = 600), tend = 34)
tr <- s1$ttrig[1]
hlife <- function(o, col, t1, t2) {
  w <- o[o$time > t1 & o$time < t2, ]
  log(2)/((log(w[[col]][1]) - log(tail(w[[col]], 1)))/(tail(w$time, 1) - w$time[1])) * 24
}
chk("ganirelix Cmax, first dose (ng/mL)",
    max(s1$CANTOUT[s1$time >= 6 & s1$time <= 7]), 10.73, 0.1)
chk("ganirelix t1/2 (h)",             hlife(s1, "CANTOUT", 6.3, 7.0), 13.0, 0.5)
chk("LH suppression at the trigger (%)",
    100*(1 - approx(s1$time, s1$LH, tr)$y / max(s1$LH[s1$time >= 5 & s1$time <= 6])),
    81.5, 1.5)
chk("hCG peak (IU/L)",                max(s1$CHCGOUT), 197.5, 2.0)
chk("hCG terminal t1/2 (h)",          hlife(s1, "CHCGOUT", tr + 3, tr + 6), 34.8, 1.0)
chk("serum FSH at the trigger (IU/L)", approx(s1$time, s1$FSHTOTAL, tr)$y, 12.30, 0.1)
chk("endogenous FSH at the trigger (IU/L)", approx(s1$time, s1$FSHE, tr)$y, 0.41, 0.05)
chk("AMH fall during stimulation (%)",
    100*(1 - approx(s1$time, s1$AMH, tr)$y / s1$AMH[1]), 51.0, 1.0)
chk("inhibin B at the trigger (pg/mL)", approx(s1$time, s1$INHB, tr)$y, 195, 3)

## ---------------------------------------------------------------------
## 6. the agonist trigger: a high peak, almost no area, a luteal deficit
## ---------------------------------------------------------------------
cat("\n=== 6. agonist trigger (AFC 25, no luteal progesterone) ===\n")
ag <- run_cos(mod, PT_PCOS, cos_protocol(trigger = "ago", fresh = FALSE), tend = 34)
hc <- run_cos(mod, PT_PCOS, cos_protocol(trigger = "hcg", fresh = FALSE), tend = 34)
chk("agonist LH peak (IU/L)", max(ag$LH), 152.0, 1.0)
chk("hours to LH < 6 IU/L after the trigger",
    24*(ag$time[which(ag$LH < 6 & ag$time > ag$ttrig[1])][1] - ag$ttrig[1]), 18.0, 1.0)
chk("luteal day-7 P4, agonist (ng/mL)", approx(ag$time, ag$P4, ag$topu[1] + 7)$y, 21.88, 0.3)
chk("luteal day-7 P4, hCG (ng/mL)",     approx(hc$time, hc$P4, hc$topu[1] + 7)$y, 36.45, 0.3)

## ---------------------------------------------------------------------
cat(sprintf("\n==========  %d / %d checks passed  ==========\n", PASS, PASS + FAIL))
cat(if (FAIL == 0) "PASS\n" else sprintf("FAIL (%d)\n", FAIL))
quit(status = if (FAIL == 0) 0 else 1)
