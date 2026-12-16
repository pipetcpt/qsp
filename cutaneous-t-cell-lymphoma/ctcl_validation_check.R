## =============================================================================
##  ctcl_validation_check.R
##  Automated validation suite for the cutaneous T-cell lymphoma QSP model.
##
##  Written 2026-12-16 during the scheduled re-validation of this directory.
##  Run with:   Rscript ctcl_validation_check.R
##  Writes:     ctcl_validation_results.csv
##
##  Every check is a statement that can fail.  Nothing here is a self-report:
##  the calibration block re-runs the virtual trials and compares them with the
##  published rates, and the structure block re-derives the steady state.
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve); library(dplyr)
})
source("ctcl_mrgsolve_model.R")

RES <- list()
chk <- function(group, name, pass, detail = "") {
  RES[[length(RES) + 1]] <<- data.frame(
    group = group, check = name, result = if (isTRUE(pass)) "PASS" else "FAIL",
    detail = detail, stringsAsFactors = FALSE)
  cat(sprintf("%-4s [%-12s] %-58s %s\n",
              if (isTRUE(pass)) "PASS" else "FAIL", group, substr(name, 1, 58), detail))
}
near <- function(a, b, tol) isTRUE(abs(a - b) <= tol)

## -----------------------------------------------------------------------------
## 1. STRUCTURE — the model builds, every state has a derivative, nothing is dead
## -----------------------------------------------------------------------------
cm <- names(as.list(init(ctcl_mod)))
chk("structure", "model compiles and exposes its compartments", length(cm) >= 60,
    sprintf("%d compartments", length(cm)))
ode <- sub(".*\\$ODE", "", sub("\\$TABLE.*", "", paste(readLines("ctcl_mrgsolve_model.R"),
                                                       collapse = "\n")))
missing <- cm[!vapply(cm, function(k) grepl(paste0("dxdt_", k, "\\b"), ode), TRUE)]
chk("structure", "every compartment has a derivative", length(missing) == 0,
    if (length(missing)) paste(missing, collapse = ",") else "all 67")
olines <- strsplit(ode, "\n")[[1]]
locals <- sub("^\\s*double ([A-Za-z_0-9]+).*$", "\\1",
              grep("^\\s*double [A-Za-z_0-9]+", olines, value = TRUE))
locals <- unique(locals)
dead <- locals[vapply(locals, function(v)
  length(gregexpr(paste0("\\b", v, "\\b"), ode)[[1]]) <= 1, TRUE)]
chk("structure", "no local is computed and then never used", length(dead) == 0,
    if (length(dead)) paste(dead, collapse = ",") else "none")

## -----------------------------------------------------------------------------
## 2. BASELINE — a treatment-naive patient is a genuine steady state
## -----------------------------------------------------------------------------
p0 <- ctcl_patient("IIB", "MF", deficit = 0)
y  <- as.data.frame(mrgsim(p0$mod, end = 1825, delta = 1))
drift <- 100 * abs(y$MSWAT[nrow(y)] / y$MSWAT[1] - 1)
chk("baseline", "deficit = 0 is a steady state over 5 years (mSWAT drift < 2%)",
    drift < 2, sprintf("%.2f%%", drift))
cdrift <- 100 * abs(y$CLONET[nrow(y)] / y$CLONET[1] - 1)
chk("baseline", "total clone burden is stationary at deficit = 0 (< 15%)",
    cdrift < 15, sprintf("%.1f%%", cdrift))
chk("baseline", "hazard accumulators start at zero",
    y$HZD[1] == 0 && y$HZI[1] == 0 && y$SURV[1] == 1,
    sprintf("SURV(0) = %.4f", y$SURV[1]))

## -----------------------------------------------------------------------------
## 3. POSITIVITY — no cell count, concentration or score may go negative
## -----------------------------------------------------------------------------
arms <- list(untreated = NULL,
             mogamulizumab = ev_mogamulizumab(75, 546),
             brentuximab   = ev_brentuximab(75, 16),
             gemcitabine   = ev_gemcitabine(1.85, 6),
             `bex+IFN`     = c(ev_bexarotene(1.85, 546), ev_interferon(546)),
             alemtuzumab   = ev_alemtuzumab(180),
             TSEB          = ev_tseb(12, 8))
pt <- ctcl_patient("IVA1", "SS")
neg <- character(0)
for (nm in names(arms)) {
  x <- as.data.frame(if (is.null(arms[[nm]])) mrgsim(pt$mod, end = 730, delta = 1)
                     else mrgsim(pt$mod, events = arms[[nm]], end = 730, delta = 1))
  bad <- cm[vapply(cm, function(k)
    min(x[[k]]) < -1e-6 * max(1, max(abs(x[[k]]))), TRUE)]
  if (length(bad)) neg <- c(neg, paste0(nm, ":", paste(bad, collapse = "/")))
}
chk("positivity", "no state goes negative in any of 7 arms", length(neg) == 0,
    if (length(neg)) paste(neg, collapse = " ") else "7 arms clean")

## -----------------------------------------------------------------------------
## 4. BOUNDEDNESS — every pool respects its carrying capacity
## -----------------------------------------------------------------------------
pp <- as.list(param(ctcl_mod))
xx <- as.data.frame(mrgsim(ctcl_patient("IVB", "SS")$mod, end = 1825, delta = 1))
chk("bounded", "skin clone stays under its niche capacity KSK",
    max(xx$NSK + xx$NSKR + xx$NTR) <= pp$KSK * 1.02,
    sprintf("%.1f / %.0f", max(xx$NSK + xx$NSKR + xx$NTR), pp$KSK))
chk("bounded", "visceral pool stays under KVSC (v1 reached 6e7)",
    max(xx$NVS) <= pp$KVSC * 1.02, sprintf("%.2f / %.1f", max(xx$NVS), pp$KVSC))
chk("bounded", "node pool stays under KLNC",
    max(xx$NLN) <= pp$KLNC * 1.02, sprintf("%.2f / %.1f", max(xx$NLN), pp$KLNC))
chk("bounded", "mSWAT stays inside its 0-400 definition",
    min(xx$MSWAT) >= 0 && max(xx$MSWAT) <= 400,
    sprintf("%.0f-%.0f", min(xx$MSWAT), max(xx$MSWAT)))

## -----------------------------------------------------------------------------
## 5. STAGE — the built patient matches the TNMB stage it was asked for
## -----------------------------------------------------------------------------
stg <- function(s, k) {
  x <- as.data.frame(mrgsim(ctcl_patient(s, k)$mod, end = 1, delta = 1))
  list(B = x$BSCORE[1], N = x$NSCORE[1], M = x$MSCORE[1], ms = x$MSWAT[1],
       sz = x$SEZCT[1], nvs = x$NVS[1])
}
a <- stg("IA", "MF"); chk("stage", "IA MF is B0 / N0 / M0 (skin-limited)",
  a$B == 0 && a$N == 0 && a$M == 0, sprintf("B%d N%d M%d", a$B, a$N, a$M))
chk("stage", "IA MF carries no visceral disease (v1 built 3.3e9 cells)",
    a$nvs == 0, sprintf("NVS = %.3f", a$nvs))
b <- stg("IVA1", "SS"); chk("stage", "IVA1 Sezary is B2 (>=1000/uL), per Olsen 2007",
  b$B == 2, sprintf("%.0f cells/uL", b$sz))
cc <- stg("IIB", "MF"); chk("stage", "IIB MF is B0-B1, not leukaemic",
  cc$B <= 1, sprintf("%.0f cells/uL", cc$sz))
chk("stage", "IVB carries the M1 burden the stage table specifies",
    near(stg("IVB", "SS")$nvs, ctcl_stage_burden("IVB")$NVS, 1e-6),
    sprintf("NVS = %.2f", stg("IVB", "SS")$nvs))
sz_mf <- stg("IIIA", "MF")$sz; sz_ss <- stg("IIIA", "SS")$sz
chk("stage", "residency alone shifts the blood burden (SS > 2x MF at IIIA)",
    sz_ss > 2 * sz_mf, sprintf("MF %.0f vs SS %.0f /uL", sz_mf, sz_ss))

## -----------------------------------------------------------------------------
## 6. SURVIVAL — untreated 5-year OS reproduces Agar 2010 by stage
## -----------------------------------------------------------------------------
AGAR <- c(IA = 0.94, IB = 0.84, IIA = 0.78, IIB = 0.47, IIIA = 0.47,
          IIIB = 0.40, IVA1 = 0.37, IVA2 = 0.18, IVB = 0.18)
KIND <- c(IA = "MF", IB = "MF", IIA = "MF", IIB = "MF", IIIA = "MF",
          IIIB = "MF", IVA1 = "SS", IVA2 = "SS", IVB = "SS")
for (s in names(AGAR)) {
  o <- as.data.frame(mrgsim(ctcl_patient(s, KIND[[s]])$mod, end = 1825, delta = 365))
  got <- o$SURV[nrow(o)]
  chk("survival", sprintf("%s untreated 5-year OS = Agar 2010 (%.0f%%)", s, 100 * AGAR[[s]]),
      near(got, AGAR[[s]], 0.03), sprintf("model %.1f%%", 100 * got))
}

## -----------------------------------------------------------------------------
## 7. CALIBRATION — the virtual trials reproduce the published response rates
## -----------------------------------------------------------------------------
vp  <- ctcl_vpop(40); pop <- ctcl_build_vpop(vp)
pop_cd30 <- pop[vp$CD30 >= 0.10]; pop_lo <- pop[vp$CD30 < 0.10]
pop_ss   <- pop[vp$kind == "SS"]
cal <- function(nm, pp, ev, target, field = "skin_ORR", tol = 6) {
  r <- ctcl_trial(pp, ev = ev)[[field]]
  chk("calibration", nm, near(r, target, tol),
      sprintf("model %.1f%% vs %.1f%%", r, target))
  r
}
u <- ctcl_trial(pop, ev = NULL)
chk("calibration", "untreated control arm has a 0% response rate",
    u$skin_ORR == 0 && u$global_ORR == 0, sprintf("skin %.0f%%", u$skin_ORR))
cal("vorinostat skin ORR = MAVORIC 16%",        pop,      ev_vorinostat(546),          16.0)
cal("mogamulizumab global ORR = MAVORIC 28%",   pop,      ev_mogamulizumab(75, 546),   28.0, "global_ORR")
cal("brentuximab CD30+ ORR = ALCANZA 56.3%",    pop_cd30, ev_brentuximab(75, 16),      56.3)
cal("bexarotene ORR = Duvic 2001 45%",          pop,      ev_bexarotene(1.85, 546),    45.0)
cal("romidepsin ORR = Whittaker 2010 34%",      pop,      ev_romidepsin(1.85, 12),     34.0)
cal("gemcitabine ORR = Zinzani 2000 68%",       pop,      ev_gemcitabine(1.85, 6),     68.0)
cal("methotrexate ORR = Zackheim 1996 33%",     pop,      ev_methotrexate(546),        33.0)
cal("interferon ORR = Olsen 1989 45%",          pop,      ev_interferon(546),          45.0)
cal("alemtuzumab SS ORR = Bernengo 2007 86%",   pop_ss,   ev_alemtuzumab(180),         86.0, "skin_ORR", 8)
cal("TSEB 12 Gy skin ORR = Hoppe 2015 88%",     pop,      ev_tseb(12, 8),              88.0)
## predictions, not fits
cal("PREDICTION chlormethine ORR ~ Lessin 2013 58.5%", pop, ev_chlormethine(546),      58.5, "skin_ORR", 12)
cal("PREDICTION ECP monotherapy ORR ~ 33%",     pop,      ev_ecp(546),                 33.0, "skin_ORR", 12)
bv_hi <- ctcl_trial(pop_cd30, ev = ev_brentuximab(75, 16))$skin_ORR
bv_lo <- ctcl_trial(pop_lo,   ev = ev_brentuximab(75, 16))$skin_ORR
chk("calibration", "PREDICTION brentuximab works less well when CD30 is low",
    bv_lo < bv_hi - 15, sprintf("CD30+ %.0f%% vs CD30- %.0f%%", bv_hi, bv_lo))

## -----------------------------------------------------------------------------
## 8. STRUCTURAL CLAIMS — the experiments the file exists to run
## -----------------------------------------------------------------------------
e1 <- E1_effector_not_exposure()
chk("claim", "tripling the mogamulizumab dose does not move the skin response",
    abs(e1$best_mSWAT_drop_pct[2] - e1$best_mSWAT_drop_pct[1]) < 2,
    sprintf("%.1f%% vs %.1f%%", e1$best_mSWAT_drop_pct[1], e1$best_mSWAT_drop_pct[2]))
chk("claim", "skin CCR4 occupancy is already near-complete at 1 mg/kg",
    e1$skin_occupancy[1] > 0.8, sprintf("%.3f", e1$skin_occupancy[1]))

e3 <- E3_hdac_then_adc()
chk("claim", "an HDAC inhibitor raises CD30 before the ADC arrives",
    e3$CD30_max[2] > 2 * e3$CD30_max[1],
    sprintf("%.3f -> %.3f", e3$CD30_max[1], e3$CD30_max[2]))

e4 <- E4_superantigen()
chk("claim", "an anti-staphylococcal course clears the superantigen",
    e4$SAG_abx[3] < 0.4 * e4$SAG_no_abx[3],
    sprintf("SAG %.2f -> %.2f", e4$SAG_no_abx[3], e4$SAG_abx[3]))
chk("claim", "and moves mSWAT without touching the clone directly",
    e4$mSWAT_abx[3] < e4$mSWAT_no_abx[3] - 0.5,
    sprintf("%.1f vs %.1f at day %d", e4$mSWAT_abx[3], e4$mSWAT_no_abx[3], e4$day[3]))

e5 <- E5_tseb_paradox()
chk("claim", "TSEB clears the skin by day 30",
    e5$mSWAT[2] < 0.5 * e5$mSWAT[1], sprintf("%.1f -> %.1f", e5$mSWAT[1], e5$mSWAT[2]))
chk("claim", "and burns the skin-resident CD8 pool with it",
    e5$skin_CD8[2] < 0.5 * e5$skin_CD8[1],
    sprintf("%.2f -> %.2f", e5$skin_CD8[1], e5$skin_CD8[2]))

e6 <- E6_residency_sweep()
chk("claim", "lowering CD69 alone raises the blood burden monotonically",
    all(diff(e6$Sezary_per_uL) > 0),
    sprintf("%.0f -> %.0f /uL", e6$Sezary_per_uL[1], e6$Sezary_per_uL[nrow(e6)]))

## E2: how much was killed and how much surveillance survived are two states
e2  <- E2_orr_versus_ttnt()
gem <- e2[e2$arm == "gemcitabine x6", ]
tse <- e2[e2$arm == "TSEB 12 Gy", ]
imm <- e2[e2$arm %in% c("ECP + interferon", "mogamulizumab"), ]
chk("claim", "cytotoxic chemotherapy burns the CD8 surveillance pool",
    gem$surveillance_nadir < 0.75, sprintf("nadir %.2f of baseline", gem$surveillance_nadir))
chk("claim", "the immunological arms do not",
    all(imm$surveillance_nadir > 0.9),
    sprintf("nadir %s", paste(sprintf("%.2f", imm$surveillance_nadir), collapse = "/")))
chk("claim", "TSEB clears the most skin and burns the most surveillance",
    tse$best_skin_pct > gem$best_skin_pct &&
      tse$surveillance_nadir < gem$surveillance_nadir,
    sprintf("skin %.0f%% / nadir %.2f", tse$best_skin_pct, tse$surveillance_nadir))

## -----------------------------------------------------------------------------
## 9. SCENARIOS — all 24 run to completion and are scored
## -----------------------------------------------------------------------------
ok <- TRUE; err <- ""
sc <- ctcl_scenarios()
for (nm in names(sc)) {
  r <- try(ctcl_endpoints(ctcl_run(sc[[nm]])), silent = TRUE)
  if (inherits(r, "try-error") || !is.data.frame(r)) { ok <- FALSE; err <- nm; break }
}
chk("scenarios", "all 24 scenarios run and score without error", ok,
    if (ok) "24/24" else err)

## -----------------------------------------------------------------------------
out <- do.call(rbind, RES)
write.csv(out, "ctcl_validation_results.csv", row.names = FALSE)
np <- sum(out$result == "PASS")
cat(sprintf("\n==== %d / %d checks PASS ====\n", np, nrow(out)))
if (np < nrow(out)) print(out[out$result == "FAIL", c("group", "check", "detail")],
                          row.names = FALSE)
