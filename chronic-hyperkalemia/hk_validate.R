## =============================================================================
##  hk_validate.R -- validation harness for the chronic hyperkalaemia QSP model
##
##      Rscript hk_validate.R
##
##  Everything here runs the mrgsolve model in hk_mrgsolve_model.R.  Nothing is
##  copied from hk_reference_model.py or hk_model_report.txt; where the two
##  implementations are expected to agree, the agreement is CHECKED, not assumed.
##
##  Sections
##    1  build, structure, mass balance and steady-state drift
##    2  calibration anchors (the five quantities that were fitted)
##    3  held-out eGFR-potassium curve
##    4  external trial anchors (OPAL-HK, HARMONIZE, ZS-003, RALES, FIDELIO,
##       acute insulin / salbutamol / calcium, the deficit nomogram)
##    5  the structural results (thresholds, dietary ceiling, two patients)
##    6  agreement with the Python reference implementation
##  Writes hk_validation_anchors.csv.
## =============================================================================
suppressMessages({library(mrgsolve); library(dplyr)})
options(width = 120)

mod <- mread("hk_mrgsolve_model.R")
e   <- mod@envir
ANCH <- list()
anchor <- function(id, what, observed, model, ok, kind, source) {
  ANCH[[length(ANCH) + 1]] <<- data.frame(
    id = id, quantity = what, observed = observed, model = model,
    hit = ok, kind = kind, source = source)
  cat(sprintf("  %-4s %-52s obs %-22s model %-10s %s\n",
              id, substr(what, 1, 52), observed, model, ifelse(ok, "HIT", "MISS")))
}
near <- function(a, b, tol) abs(a - b) <= tol

hr <- function(t) cat("\n", strrep("=", 78), "\n ", t, "\n", strrep("=", 78), "\n", sep = "")

# =============================================================================
hr("1.  STRUCTURE, MASS BALANCE AND STEADY STATE")
# =============================================================================
cat("  compartments:", length(init(mod)), "  parameters:", length(param(mod)),
    "  captured outputs:", length(outvars(mod)$capture), "\n")

## --- mass balance: d(body K)/dt must equal intake absorbed - renal - colonic
ss <- e$sim_steady(mod, list(GFR_SET = 25, ACE_TGT = 20, MRA_TGT = 25))
o  <- mod %>% param(GFR_SET = 25, ACE_TGT = 20, MRA_TGT = 25) %>%
  mrgsim(end = 400, delta = 1, atol = 1e-10, rtol = 1e-10) %>% as.data.frame()
## 90 % of dietary K is absorbed in the small bowel (KA_GUT/(KA_GUT+KT_GUT));
## the remaining 10 % passes straight to the colon and is lost in stool.
f_abs <- with(as.list(param(mod)), KA_GUT/(KA_GUT + KT_GUT))
bal <- with(tail(o, 1), f_abs*80 - UK - COLK_EX)
dK <- diff(tail(o$KTOT, 2))
anchor("1.1", "mass balance: intake - renal - colonic vs d(K_total)/dt",
       sprintf("%.4f", bal), sprintf("%.4f", dK), near(bal, dK, 1e-2),
       "structural", "model identity")

## --- is the run-in a genuine steady state?  continue for 2 more years
o2 <- mod %>% param(GFR_SET = 25, ACE_TGT = 20, MRA_TGT = 25, SEED_IC = 0) %>%
  init(e$state_of(ss)) %>% mrgsim(end = 730, delta = 10) %>% as.data.frame()
drift <- max(abs(o2$K - o2$K[1]))
anchor("1.2", "2-year drift in serum K from the run-in state (mmol/L)",
       "< 0.01", sprintf("%.2e", drift), drift < 0.01, "structural",
       "steady-state requirement")

## --- the same for a patient on every therapy at once
ss3 <- e$sim_steady(mod, list(GFR_SET = 15, ACE_TGT = 20, MRA_TGT = 25,
                              PAT_RATE = 16.8, FUR_RATE = 40, BIC_RATE = 70,
                              SGLT2I = 1, INTAKE = 120))
o3 <- mod %>% param(GFR_SET = 15, ACE_TGT = 20, MRA_TGT = 25, PAT_RATE = 16.8,
                    FUR_RATE = 40, BIC_RATE = 70, SGLT2I = 1, INTAKE = 120,
                    SEED_IC = 0) %>%
  init(e$state_of(ss3)) %>% mrgsim(end = 730, delta = 10) %>% as.data.frame()
drift3 <- max(abs(o3$K - o3$K[1]))
anchor("1.3", "2-year drift, all therapies on, eGFR 15, diet 120",
       "< 0.01", sprintf("%.2e", drift3), drift3 < 0.01, "structural",
       "steady-state requirement")

## --- SEED_IC = 0 must actually hand the state back (the v1 defect)
probe <- e$state_of(ss); probe$KE <- probe$KE * 1.20
k_in <- (mod %>% param(SEED_IC = 0) %>% init(probe) %>%
           mrgsim(end = 0) %>% as.data.frame())$K[1]
anchor("1.4", "init() is honoured when SEED_IC = 0 (ECF K raised 20%)",
       sprintf("%.3f", 1.20 * ss$K), sprintf("%.3f", k_in),
       near(k_in, 1.20 * ss$K, 1e-6), "structural", "model identity")

# =============================================================================
hr("2.  CALIBRATION ANCHORS (fitted -- these must be hit, they are not tests)")
# =============================================================================
for (g in c(100, 20, 12)) {
  tgt <- c(`100` = 4.20, `20` = 5.00, `12` = 5.30)[as.character(g)]
  k <- e$sim_steady(mod, list(GFR_SET = g))$K
  anchor(paste0("2.", g), sprintf("steady-state serum K at eGFR %d (FITTED)", g),
         sprintf("%.2f", tgt), sprintf("%.2f", k), near(k, tgt, 0.02),
         "calibration", "CKD cohort means; S0/ADAPT_P/ADAPT_MX fitted here")
}
k_ref  <- e$sim_steady(mod, list(GFR_SET = 60, ACE_TGT = 20))$K
k_mra  <- e$sim_steady(mod, list(GFR_SET = 60, ACE_TGT = 20, MRA_TGT = 25))$K
anchor("2.M", "RALES: spironolactone 25 mg on an ACEi raises K (FITTED)",
       "+0.30", sprintf("%+.2f", k_mra - k_ref), near(k_mra - k_ref, 0.30, 0.03),
       "calibration", "Pitt 1999 NEJM / Juurlink 2004 NEJM; KI_MRA fitted here")
k18 <- e$sim_steady(mod, list(GFR_SET = 20, ACE_TGT = 20, HCO3_SET = 18))$K
k24 <- e$sim_steady(mod, list(GFR_SET = 20, ACE_TGT = 20, HCO3_SET = 24))$K
anchor("2.A", "alkali: correcting HCO3 18 -> 24 lowers K (FITTED)",
       "-0.30", sprintf("%+.2f", k24 - k18), near(k24 - k18, -0.30, 0.05),
       "calibration", "bicarbonate supplementation trials; N_HCO3 fitted here")

# =============================================================================
hr("3.  HELD-OUT eGFR-POTASSIUM CURVE (predictions)")
# =============================================================================
errs <- c()
for (g in c(60, 45, 30)) {
  tgt <- c(`60` = 4.40, `45` = 4.55, `30` = 4.75)[as.character(g)]
  k <- e$sim_steady(mod, list(GFR_SET = g))$K
  errs <- c(errs, abs(k - tgt))
  anchor(paste0("3.", g), sprintf("serum K at eGFR %d (HELD OUT)", g),
         sprintf("%.2f", tgt), sprintf("%.2f", k), near(k, tgt, 0.10),
         "held-out", "CKD stage cohort means")
}
cat(sprintf("\n  mean |error| over the held-out eGFRs: %.3f mmol/L\n", mean(errs)))

## FE_K must RISE as eGFR falls -- the model's central claim
fek <- vapply(c(100, 60, 30, 12), function(g) e$sim_steady(mod, list(GFR_SET = g))$FEK,
              numeric(1))
anchor("3.F", "fractional excretion of K rises as eGFR falls (10 -> >45 %)",
       "10 % -> 40-60 %", sprintf("%.0f -> %.0f %%", fek[1], fek[4]),
       fek[1] < 12 && fek[4] > 45 && all(diff(fek) > 0), "held-out",
       "Gennari/Segal; Kamel & Halperin FE_K physiology")

# =============================================================================
hr("4.  EXTERNAL TRIAL ANCHORS (nothing below was fitted)")
# =============================================================================
b <- e$scenario_binder(mod); bK <- attr(b, "baseline_K")
d_pat <- b$dK[b$drug == "patiromer" & b$dose == 16.8]
anchor("4.1", "OPAL-HK: patiromer 16.8 g/d, 4-week change from K 5.58",
       "-1.01 (overall)", sprintf("%+.2f", d_pat), near(d_pat, -1.01, 0.15),
       "external", "Weir 2015 NEJM 25415805")
for (i in seq_len(3)) {
  dz <- c(5, 10, 15)[i]; tgt <- c(4.8, 4.5, 4.4)[i]
  k <- b$K[b$drug == "SZC" & b$dose == dz]
  anchor(paste0("4.2", letters[i]),
         sprintf("HARMONIZE: SZC %g g/d, maintenance K (days 8-29)", dz),
         sprintf("%.1f", tgt), sprintf("%.2f", k), near(k, tgt, 0.17),
         "external", "Kosiborod 2014 JAMA 25402495")
}
ac <- e$scenario_acute(mod)
at <- function(a, h) { d <- ac[ac$arm == a, ]; d$K[which.min(abs(d$time - h/24))] }
k0 <- at("no treatment", 0)
anchor("4.3", "HARMONIZE open label: SZC 10 g TID, 48-h fall",
       "-1.1", sprintf("%+.2f", at("SZC 10 g TID", 48) - k0),
       at("SZC 10 g TID", 48) - k0 < -0.85, "external",
       "Kosiborod 2014 JAMA 25402495 (5.6 -> 4.5 at 48 h)")
ins <- ac[ac$arm == "insulin 10 U + D50 25 g", ]
nadir <- min(ins$K[ins$time <= 2/24]); tnad <- 24*60*ins$time[which.min(ins$K)]
anchor("4.4", "insulin 10 U + D50: nadir fall within 2 h (mmol/L)",
       "-0.6 to -1.0 at 30-60 min", sprintf("%+.2f at %.0f min", nadir - k0, tnad),
       (nadir - k0) <= -0.6 && (nadir - k0) >= -1.1, "external",
       "Allon 1990 / Harel 2015 insulin-dextrose meta-analyses")
sal <- ac[ac$arm == "salbutamol 20 mg neb", ]
anchor("4.5", "salbutamol 20 mg nebulised: maximum fall",
       "-0.6 to -1.0", sprintf("%+.2f", min(sal$K) - k0),
       (min(sal$K) - k0) <= -0.6 && (min(sal$K) - k0) >= -1.1, "external",
       "Allon 1989 / Mandelberg 1999")
rem <- sapply(c("calcium gluconate 1 g", "insulin 10 U + D50 25 g",
                "salbutamol 20 mg neb"), function(a) max(ac$KREM[ac$arm == a]))
anchor("4.6", "calcium / insulin / salbutamol remove ZERO potassium (mmol)",
       "0", sprintf("%.1f", max(rem)), max(rem) < 1e-6, "external",
       "mechanism; the point of the acute tab")
ecg0 <- e$scenario_ecg(mod, 6.8, 0); ecgCa <- e$scenario_ecg(mod, 6.8, 1)
ecgN  <- e$scenario_ecg(mod, 4.2, 0)
restored <- (ecgCa$GAP - ecg0$GAP)/(ecgN$GAP - ecg0$GAP)
anchor("4.7", "calcium 1 g restores part of the excitability gap at K 6.8",
       "partial, within ~1 min", sprintf("%.0f %%", 100*restored),
       restored > 0.15 && restored < 0.60, "external",
       "membrane physiology; calcium does not move Em")
anchor("4.8", "QRS widening from K 4.2 to 8.0 (ms)",
       "90 -> 120-150", sprintf("%.0f -> %.0f", ecgN$QRS,
                                e$scenario_ecg(mod, 8.0, 0)$QRS),
       e$scenario_ecg(mod, 8.0, 0)$QRS > 120, "external",
       "ECG series in severe hyperkalaemia")
tp <- e$scenario_two_patients(mod)
def3 <- tp$normal$KTOT - e$ktot_from_K(mod, 3.0, 1.0)
anchor("4.9", "deficit nomogram: whole-body deficit at a stable serum K of 3.0",
       "200-400 mmol", sprintf("%.0f", def3), def3 > 200 && def3 < 400,
       "external", "Sterns 1981 classical K deficit nomogram")
anchor("4.10", "acute buffer capacity (mmol per mmol/L, fast pool only)",
       "~50-70", sprintf("%.0f", tp$normal$BUF_ACU),
       tp$normal$BUF_ACU > 45 && tp$normal$BUF_ACU < 80, "external",
       "IV KCl dose-response; 40 mmol pushed fast is dangerous")
k_noace <- e$sim_steady(mod, list(GFR_SET = 45))$K
k_ace   <- e$sim_steady(mod, list(GFR_SET = 45, ACE_TGT = 20))$K
anchor("4.11", "ACE inhibitor alone raises serum K",
       "+0.1 to +0.4", sprintf("%+.2f", k_ace - k_noace),
       (k_ace - k_noace) >= 0.1 && (k_ace - k_noace) <= 0.4, "external",
       "RAASi potassium meta-analyses")
## FIDELIO: finerenone 20 mg modelled as 35 % of the spironolactone MR load
fin_ref <- e$sim_steady(mod, list(GFR_SET = 44, ACE_TGT = 20))$K
fin     <- e$sim_steady(mod, list(GFR_SET = 44, ACE_TGT = 20, MRA_TGT = 25*0.35))$K
anchor("4.12", "FIDELIO-DKD: finerenone 20 mg potassium cost",
       "+0.23", sprintf("%+.2f", fin - fin_ref), near(fin - fin_ref, 0.23, 0.06),
       "external", "Bakris 2020 NEJM; MR load assumption is unidentifiable")
## MRA cost across eGFR -- the model says FLAT, which was not the prior
mra_cost <- vapply(c(90, 60, 30, 15), function(g)
  e$sim_steady(mod, list(GFR_SET = g, ACE_TGT = 20, MRA_TGT = 25))$K -
  e$sim_steady(mod, list(GFR_SET = g, ACE_TGT = 20))$K, numeric(1))
anchor("4.13", "MRA potassium cost across eGFR 90 -> 15",
       "prior: steepens", sprintf("%+.2f to %+.2f", mra_cost[1], mra_cost[4]),
       FALSE, "discrepancy",
       "model gives a flat increment on a rising baseline (reported, not tuned)")

# =============================================================================
hr("5.  STRUCTURAL RESULTS")
# =============================================================================
th <- e$scenario_threshold(mod); print(th, row.names = FALSE)
anchor("5.1", "an MRA raises the eGFR at which K crosses 5.5 (mL/min/1.73)",
       "clinically: MRAs are avoided below ~30",
       sprintf("%.1f -> %.1f", th$threshold_eGFR[th$arm == "acei"],
               th$threshold_eGFR[th$arm == "acei_mra"]),
       th$threshold_eGFR[th$arm == "acei_mra"] >
         th$threshold_eGFR[th$arm == "acei"] + 5, "structural",
       "KDIGO / label contraindications below eGFR 30")
anchor("5.2", "a binder buys the threshold back",
       "qualitative", sprintf("%.1f", th$threshold_eGFR[th$arm == "plus_bind"]),
       th$threshold_eGFR[th$arm == "plus_bind"] <
         th$threshold_eGFR[th$arm == "none"], "structural",
       "DIAMOND / AMBER RAASi-enablement trials")
cat("\n")
print(e$scenario_diet(mod), row.names = FALSE, digits = 4)
cat("\n  two patients with the same laboratory number:\n")
print(tp$summary, row.names = FALSE, digits = 5)
anchor("5.3", "DKA patient: presenting K is normal although the pool is low",
       "normal or high presenting K, -400 mmol pool",
       sprintf("%.2f presenting, %.2f after correction",
               tp$partition_patient$K_presenting,
               tp$partition_patient$K_after_correction),
       tp$partition_patient$K_presenting > 4.3 &&
         tp$partition_patient$K_after_correction < 3.0, "structural",
       "DKA potassium physiology; the post-insulin arrest")

# =============================================================================
hr("6.  AGREEMENT WITH THE PYTHON REFERENCE (hk_model_report.txt)")
# =============================================================================
rep_path <- "hk_model_report.txt"
if (file.exists(rep_path)) {
  txt <- readLines(rep_path, warn = FALSE)
  grab <- function(pat, col) {
    ln <- grep(pat, txt, value = TRUE)[1]
    as.numeric(strsplit(trimws(ln), " +")[[1]][col])
  }
  pairs <- list(
    list("B 90 none",  "^ *90 ", 2, e$sim_steady(mod, list(GFR_SET = 90))$K),
    list("B 12 none",  "^ *12 +5\\.30 ", 2,
         e$sim_steady(mod, list(GFR_SET = 12))$K))
  for (p in pairs) {
    v <- grab(p[[2]], p[[3]])
    anchor(paste0("6.", substr(p[[1]], 3, 10)),
           paste("R vs Python:", p[[1]]), sprintf("%.2f", v),
           sprintf("%.2f", p[[4]]), near(v, p[[4]], 0.02), "cross-check",
           "hk_reference_model.py")
  }
} else cat("  (report not found, skipped)\n")

# =============================================================================
hr("SUMMARY")
# =============================================================================
A <- do.call(rbind, ANCH)
write.csv(A, "hk_validation_anchors.csv", row.names = FALSE)
tab <- A %>% group_by(kind) %>% summarise(n = n(), hit = sum(hit))
print(as.data.frame(tab), row.names = FALSE)
cat(sprintf("\n  TOTAL %d/%d anchors hit (held-out and external: %d/%d)\n",
            sum(A$hit), nrow(A),
            sum(A$hit[A$kind %in% c("held-out", "external", "cross-check")]),
            sum(A$kind %in% c("held-out", "external", "cross-check"))))
cat("  misses:\n")
for (i in which(!A$hit)) cat("   -", A$id[i], A$quantity[i], "\n")
