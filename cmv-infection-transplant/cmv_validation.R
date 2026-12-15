## ===========================================================================
##  cmv_validation.R — automated validation of the CMV-in-transplant QSP model
##  Run from this directory:  Rscript cmv_validation.R
##  Writes cmv_validation_output.txt (via sink by the caller) and
##  cmv_validation_results.csv
## ===========================================================================
suppressMessages({library(mrgsolve); library(dplyr)})
options(width = 160)

mod <- mread("cmv_mrgsolve_model.R", quiet = TRUE)
src <- readLines("cmv_mrgsolve_model.R")
a <- grep("^/\\*$", src); b <- grep("^\\*/$", src)
eval(parse(text = src[(max(a) + 1):(max(b) - 1)]))
p <- as.list(param(mod))

res <- list()
chk <- function(id, area, what, target, model, pass) {
  res[[length(res) + 1]] <<- data.frame(id = id, area = area, check = what,
    target = target, model = as.character(model), result = ifelse(pass, "PASS", "MISS"))
  cat(sprintf("[%s] %-4s %-62s target %-22s model %s\n",
              ifelse(pass, "PASS", "MISS"), id, what, target, model))
}
f2 <- function(x, d = 2) formatC(x, format = "f", digits = d)

cat("==== CMV QSP model validation ====\n")
cat("mrgsolve", as.character(packageVersion("mrgsolve")), "·", R.version.string, "\n\n")

## ---------------------------------------------------------------- A. code
cat("A. structure\n")
n_ode <- length(init(mod))
chk("A1", "code", "model compiles; number of ODE states >= 15", ">= 15", n_ode, n_ode >= 15)
r0 <- log(2) / p$DBL0; deli <- log(2) / p$THALFTX
kprod <- (r0 + deli) * (r0 + p$CVIR) / p$CVIR
es <- 1 - deli / kprod
## exact dominant eigenvalue of the drug-free (I, V) pair must equal r0
J <- matrix(c(-deli, kprod * p$CVIR / p$PVIR, p$PVIR, -p$CVIR), 2, byrow = TRUE)
lam <- max(Re(eigen(J)$values))
chk("A2", "ODE", "drug-free growth eigenvalue of (I,V) equals ln2/1.2 d", f2(r0, 4),
    f2(lam, 4), abs(lam - r0) < 1e-6)
chk("A2b", "ODE", "drug threshold e* = 1 - DELI/KPROD (eigenvalue = 0)", "0.65-0.70",
    f2(es, 3), es > 0.65 && es < 0.70)

## state is carried between driver windows (the v1 defect): a pure ODE run
## of 30 d must equal 120 chained 6-h windows
one  <- mod %>% mrgsim(end = 30, delta = 30) %>% as.data.frame() %>% tail(1)
yy <- as.list(init(mod))
for (k in 1:120) {
  o <- mod %>% init(unlist(yy)) %>% mrgsim(end = 0.25, delta = 0.25) %>% as.data.frame()
  for (nm in names(yy)) yy[[nm]] <- o[nrow(o), nm]
}
rel <- abs(log10(yy$VVW + yy$VLY) - log10(one$VVW + one$VLY))
chk("A3", "code", "chained 6-h windows == continuous run (log10 DNAemia, d30)", "< 0.01 log",
    f2(rel, 4), rel < 0.01)

## drug-free, CMV-free (D-/R-) host is at steady state at one year
s0 <- cmv_sim(mod, strategy = "none", sero = "D-/R-", tend = 365)$sim
y300 <- s0[which.min(abs(s0$time - 300)), ]; y365 <- tail(s0, 1)
drift <- max(abs(c(y365$ANC / y300$ANC, y365$GFR / y300$GFR, y365$TAC / y300$TAC) - 1))
chk("A4", "ODE", "D-/R- drug-free host: ANC/eGFR/TAC drift d300->d365", "< 1 %",
    paste0(f2(100 * drift, 3), " %"), drift < 0.01)
chk("A5", "ODE", "D-/R- host never becomes viraemic", "peak < 137 IU/mL",
    f2(max(s0$DNAEMIA), 3), max(s0$DNAEMIA) < 137)
ancss <- p$CIRC0 * (1 - p$EMPA)^(1 / p$GAM)
chk("A6", "ODE", "ANC on MMF alone equals analytic Friberg fixed point",
    f2(ancss), f2(y365$ANC), abs(y365$ANC / ancss - 1) < 0.02)

## ---------------------------------------------------------------- B. PK
cat("\nB. pharmacokinetics (steady state, analytic from the model's own PK)\n")
pkrun <- function(pp, tend = 20) {
  mod %>% param(pp) %>% init(ATGC = 0, IW = 0, LAT = 0) %>%
    mrgsim(end = tend, delta = 0.01) %>% as.data.frame()
}
## valganciclovir 900 mg od at CrCl 60 (Pescovitz 2000 SOT AUC24 46.3 +/- 15.2 mg.h/L)
o <- mod %>% param(RVGCV = 900 / p$MWVGCV * 1000, GFR0 = 60 / 1.1) %>%
  init(ATGC = 0, IW = 0, LAT = 0, GFR = 60 / 1.1) %>%
  mrgsim(end = 20, delta = 0.01) %>% as.data.frame()
last <- o %>% filter(time >= 19)
auc_gcv <- mean(last$GCV) * 24 * 255.2 / 1000
chk("B1", "PK", "valGCV 900 od, CrCl 60: GCV AUC24 (mg.h/L)", "46.3 (31-61)",
    f2(auc_gcv, 1), auc_gcv > 31 && auc_gcv < 61.5)
## letermovir 480 mg od (label popPK kidney transplant AUC 62.7 mg.h/L, no CsA)
o <- pkrun(list(RLTV = 480 / p$MWLTV * 1000))
auc_ltv <- mean(o$LTV[o$time >= 19]) * 24 * p$MWLTV / 1000
chk("B2", "PK", "letermovir 480 od, kidney Tx: AUC24 (mg.h/L)", "62.7 (+/-25 %)",
    f2(auc_ltv, 1), abs(auc_ltv / 62.7 - 1) < 0.25)
## tacrolimus exposure ratio with letermovir (label 2.42-fold AUC)
tacr <- tail(o$TAC, 1) / 9
chk("B3", "PK", "letermovir -> tacrolimus AUC ratio", "2.42 (1.9-3.0)",
    f2(tacr), tacr > 1.9 && tacr < 3.0)
## maribavir 400 mg BID (label AUC0-12 142 ug.h/mL; tacrolimus +51 %)
o <- pkrun(list(RMBV = 800 / p$MWMBV * 1000))
auc_mbv <- mean(o$MBV[o$time >= 19]) * 12 * p$MWMBV / 1000
chk("B4", "PK", "maribavir 400 BID: AUC0-12 (ug.h/mL)", "150 = 400/CL/F 2.67 (+/-25 %)",
    f2(auc_mbv, 1), abs(auc_mbv / 150 - 1) < 0.25)
tacm <- tail(o$TAC, 1) / 9
chk("B5", "PK", "maribavir -> tacrolimus AUC ratio", "1.51 (1.3-1.8)",
    f2(tacm), tacm > 1.3 && tacm < 1.8)

## ------------------------------------------------- C. scenario simulations
cat("\nC. running the 19 scenario arms ...\n")
t0 <- Sys.time()
RUNS <- lapply(names(CMV_SCENARIOS), function(id) cmv_scenario(mod, id))
names(RUNS) <- names(CMV_SCENARIOS)
SUM <- bind_rows(lapply(names(RUNS), function(id)
  cbind(arm = id, cmv_summary(RUNS[[id]]))))
cat(sprintf("   done in %.1f s\n\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
print(SUM %>% mutate(across(where(is.numeric), ~signif(.x, 3))), row.names = FALSE)
pd <- setNames(SUM$P_disease, SUM$arm)

cat("\nD. viral kinetics\n")
s1 <- RUNS$S1$sim
g  <- s1 %>% filter(DNAEMIA > 200, DNAEMIA < 2e4, time < 40)
td <- log10(2) / coef(lm(log10(DNAEMIA) ~ time, g))[2]
chk("D1", "kinetics", "untreated D+/R- DNAemia doubling time (d)", "1.2 (0.8-1.8)",
    f2(td), td > 0.8 && td < 1.8)
s2 <- RUNS$S2$sim
tstart <- s2$time[which.max(s2$LOG10VL)]
h <- s2 %>% filter(time > tstart + 2, time < tstart + 12)
thalf <- -log10(2) / coef(lm(LOG10VL ~ time, h))[2]
chk("D2", "kinetics", "on-valganciclovir DNAemia decline half-life (d)", "2.4 (1.5-4)",
    f2(thalf), thalf > 1.5 && thalf < 4)
chk("D3", "kinetics", "untreated D+/R- peak DNAemia (log10 IU/mL)", "4-6",
    f2(max(s1$LOG10VL)), max(s1$LOG10VL) > 4 && max(s1$LOG10VL) < 6)

cat("\nE. clinical calibration\n")
chk("E1", "clinical", "untreated D+/R- kidney: P(CMV disease) at 1 y [fitted]", "0.45-0.65",
    f2(pd["S1"]), pd["S1"] > 0.45 && pd["S1"] < 0.65)
chk("E2", "clinical", "IMPACT valGCV 100 d: P(disease) 12 mo [fitted]", "0.368 (+/-0.10)",
    f2(pd["S5"]), abs(pd["S5"] - 0.368) < 0.10)
chk("E3", "clinical", "IMPACT valGCV 200 d: P(disease) 12 mo [fitted]", "0.161 (+/-0.10)",
    f2(pd["S6"]), abs(pd["S6"] - 0.161) < 0.10)
chk("E4", "clinical", "IMPACT direction: 200 d < 100 d", "200 d < 100 d",
    paste(f2(pd["S6"]), "<", f2(pd["S5"])), pd["S6"] < pd["S5"])
chk("E5", "clinical", "Limaye 2023 letermovir 200 d: P(disease) wk 52", "0.104 (+/-0.05)",
    f2(pd["S8"]), abs(pd["S8"] - 0.104) < 0.05)
chk("E6", "clinical", "Limaye 2023 valganciclovir 200 d: P(disease) wk 52", "0.118 (+/-0.05)",
    f2(pd["S7"]), abs(pd["S7"] - 0.118) < 0.05)
chk("E7", "clinical", "Limaye 2023 non-inferiority: |LTV - VGCV| < 0.10", "< 0.10",
    f2(abs(pd["S8"] - pd["S7"])), abs(pd["S8"] - pd["S7"]) < 0.10)
ancp <- function(id) min(RUNS[[id]]$sim$ANC[RUNS[[id]]$sim$time <= 200])
chk("E8", "clinical", "Limaye 2023: neutropenia less on LTV than VGCV (ANC min d0-200)",
    "LTV > VGCV", paste(f2(ancp("S8")), "vs", f2(ancp("S7"))), ancp("S8") > ancp("S7"))
rc <- pd["S2"] / pd["S5"]
chk("E9", "clinical", "CAPSIL pre-emptive/prophylaxis disease ratio (9 %/19 %)", "0.47 (0.25-0.75)",
    f2(rc), rc > 0.25 && rc < 0.75)
chk("E10", "clinical", "CAPSIL absolute pre-emptive disease [fitted]", "0.09 (+/-0.05)",
    f2(pd["S2"]), abs(pd["S2"] - 0.09) < 0.05)
chk("E11", "clinical", "serostatus ordering D+/R- > D+/R+ > D-/R+ (pre-emptive)",
    "monotone", paste(f2(pd[c("S2", "S12", "S13")]), collapse = " > "),
    pd["S2"] > pd["S12"] && pd["S12"] > pd["S13"])
## phase-averaged: the first PCR is drawn at 0, 1/4, 1/2, 3/4 of the interval
## so the comparison is not decided by where day 14 falls on each grid
phase_pk <- function(dt) mean(sapply(c(0, .25, .5, .75) * dt, function(o)
  max(cmv_sim(mod, strategy = "preemptive", monitor_int = dt, first_pcr = o,
              tend = 120)$sim$LOG10VL)))
pk <- c(q3.5 = phase_pk(3.5), q7 = phase_pk(7), q14 = phase_pk(14))
chk("E12", "clinical", "longer PCR interval -> higher peak DNAemia (phase-averaged)",
    "q3.5 < q7 < q14", paste(f2(pk), collapse = " < "), pk[1] < pk[2] && pk[2] < pk[3])
chk("E13", "clinical", "late-onset CMV: rebound after prophylaxis stops (S6 peak day)",
    "> 200 d", f2(SUM$day_of_peak[SUM$arm == "S6"], 0),
    SUM$day_of_peak[SUM$arm == "S6"] > 200)
chk("E14", "clinical", "mTOR-inhibitor conversion lowers CMV disease (TRANSFORM)",
    "S15 < S7", paste(f2(pd["S15"]), "<", f2(pd["S7"])), pd["S15"] < pd["S7"])
tn <- setNames(SUM$days_ANC_lt1, SUM$arm)
chk("E15", "clinical", "omitting renal dose bands -> more neutropenia (CrCl 30)",
    "S11 > S10", paste(f2(tn["S11"], 1), ">", f2(tn["S10"], 1)), tn["S11"] > tn["S10"])
chk("E16", "clinical", "foscarnet salvage costs eGFR and Mg (S17 vs S16)",
    "lower", paste(f2(SUM$eGFR_nadir[SUM$arm == "S17"], 1), "/",
                   f2(SUM$Mg_nadir[SUM$arm == "S17"])),
    SUM$eGFR_nadir[SUM$arm == "S17"] < SUM$eGFR_nadir[SUM$arm == "S16"] &&
      SUM$Mg_nadir[SUM$arm == "S17"] < 1.5)

cat("\nF. pharmacodynamics and resistance (algebraic, model functions)\n")
gss <- function(mgd, crcl) {
  cl <- (p$CLGCV * (p$FRENGCV * crcl / 100 + (1 - p$FRENGCV))) * 24
  cav <- mgd / p$MWVGCV * 1000 * p$FVGCV / cl; p$KPHOS * cav / p$KDEGTP }
eg <- function(gtp, fk = 1) { x <- (gtp * fk / p$EC50GTP)^p$HGTP; x / (1 + x) }
ltvf <- 480 / p$MWLTV * 1000 * p$FLTV / (p$CLLTV * 24) * p$FULTV
mbvf <- 800 / p$MWMBV * 1000 * p$FMBV / (p$CLMBV * 24) * p$FUMBV
e_vgc  <- eg(gss(900, 95)); e_vgcA <- eg(gss(900, 95), p$FK_A)
e_ltv  <- ltvf / (ltvf + p$EC50LTV); e_ltvB <- ltvf / (ltvf + p$EC50LTV * p$RESBLTV)
e_mbv  <- mbvf / (mbvf + p$EC50MBV)
e_gcvT <- eg(gss(1800, 95)); e_comb <- 1 - (1 - eg(gss(1800, 95) / (1 + mbvf / p$KIMBVK))) * (1 - e_mbv)
chk("F1", "PD", "valGCV 900 od (WT) clears e*", paste(">", f2(es, 3)), f2(e_vgc, 3), e_vgc > es)
chk("F2", "PD", "letermovir 480 od (WT) clears e*", paste(">", f2(es, 3)), f2(e_ltv, 3), e_ltv > es)
chk("F3", "PD", "maribavir 400 BID (WT) clears e*", paste(">", f2(es, 3)), f2(e_mbv, 3), e_mbv > es)
chk("F4", "PD", "UL97 mutant defeats valGCV 900 od", paste("<", f2(es, 3)), f2(e_vgcA, 3), e_vgcA < es)
chk("F5", "PD", "UL56 C325Y abolishes letermovir", "< 0.1", f2(e_ltvB, 3), e_ltvB < 0.1)
chk("F6", "PD", "GCV + MBV antagonism (Chou & Marousek 2006): combo < GCV alone",
    "combo < GCV", paste(f2(e_comb, 3), "<", f2(e_gcvT, 3)), e_comb < e_gcvT)
## letermovir: no immediate DNAemia fall at a fixed infected-cell pool
vrel <- (1 * (1 - e_ltv) + p$RLYS * (1 + p$AMPPK * e_ltv)) / (1 + p$RLYS)
chk("F7", "PD", "letermovir: immediate DNAemia change at fixed infected pool",
    "< 0.3 log10", f2(-log10(vrel), 3), abs(log10(vrel)) < 0.3)

out <- bind_rows(res)
write.csv(out, "cmv_validation_results.csv", row.names = FALSE)
write.csv(SUM, "cmv_scenario_summary.csv", row.names = FALSE)
cat(sprintf("\n==== %d/%d checks PASS; misses: %s ====\n", sum(out$result == "PASS"),
            nrow(out), paste(out$id[out$result != "PASS"], collapse = ", ")))
