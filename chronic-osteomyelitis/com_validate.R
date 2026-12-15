## ============================================================================
##  com_validate.R — validation suite for the chronic osteomyelitis QSP model
##  (v1.1, 2026-12-15).  Rscript com_validate.R   (~2 min)
##  Writes com_validation_results.csv. Each check is tagged:
##    structural  - property of the equations (fixed points, mass balance)
##    PK          - compared with published pharmacokinetics (held-out)
##    clinical    - qualitative clinical behaviour stated in the references
##    trial-fit   - the ONE anchor used to fit a parameter (AIMP50)
##    trial-held  - trial anchors NOT used for fitting
## ============================================================================
suppressMessages(source("com_mrgsolve_model.R"))
suppressMessages(source("com_vp.R"))

res <- list()
chk <- function(id, type, what, value, target, pass, source = "") {
  res[[length(res) + 1]] <<- data.frame(id = id, type = type, check = what,
    value = as.character(value), target = target, pass = isTRUE(pass),
    source = source, stringsAsFactors = FALSE)
  cat(sprintf("[%s] %-5s %-52s %s (target %s)\n", if (isTRUE(pass)) "PASS" else "MISS",
              id, substr(what, 1, 52), value, target))
}
sim <- function(m, ev = ev_none(), end = 30, delta = 0.05) as.data.frame(run_scn(m, ev, end, delta))
approx <- function(...) stats::approx(..., ties = mean)
auc <- function(t, y) sum(diff(t) * (head(y, -1) + tail(y, -1)) / 2)
pk_only <- function(m) param(m, TABX0 = 0, TABX1 = 0)   # no-op bookkeeping

## ---------------------------------------------------------------- structural
chk("S1", "structural", "model compiles; number of ODE compartments",
    length(init(mod)), "47", length(init(mod)) == 47)

m0 <- param(set_drugs(mod, "vancomycin", "none"), TABX1 = 0)
o  <- sim(m0, end = 365, delta = 5)
st <- c("BPL","BBFA","BBFP","BIC","BRES","EPSM","NEU","MACR","IL1","IL6","TNFA",
        "CRP","ESR","OB","OC","RKL","OPG","BM","SEQ","PERF","PUS","PAIN")
drift <- max(abs(unlist(o[nrow(o), st]) / unlist(o[1, st]) - 1))
chk("S2", "structural", "untreated presentation is a fixed point: max |drift| over 1 y",
    sprintf("%.2e", drift), "< 0.5 %", drift < 0.005)

healthy <- list(BPL = 0, BBFA = 0, BBFP = 0, BIC = 0, BRES = 0, EPSM = 0, NEU = 1,
                MACR = 1, IL1 = 1, IL6 = 1, TNFA = 1, CRP = 6.9, ESR = 16.5, OB = 100,
                OC = 10, RKL = 1.4, OPG = 1, BM = 100, SEQ = 0, PERF = 1, PUS = 0,
                PAIN = 0.3)
mh <- do.call(init, c(list(m0), healthy))
oh <- sim(mh, end = 3000, delta = 50)
e  <- oh[nrow(oh), ]
chk("S3", "structural", "uninfected bone is a fixed point at BM = BM0 (v1: BM* = 50)",
    sprintf("BM %.2f, OB %.1f, CRP %.1f, PERF %.3f", e$BM, e$OB, e$CRP, e$PERF),
    "BM 99-101, PERF > 0.99", abs(e$BM - 100) < 1 && e$PERF > 0.99)

mv <- param(set_drugs(mod, "vancomycin", "none"), TABX1 = 0, ANEPHTOX = 0)
ov <- sim(mv, ev_iv(1000, 1, 1, "CENA"), end = 30, delta = 0.05)
mb <- tail(ov$AUCA, 1) * as.numeric(param(mv)$ACL)
chk("S4", "structural", "drug A mass balance: CL x AUC = dose (1000 mg IV)",
    sprintf("%.1f mg", mb), "990-1010", abs(mb - 1000) < 10)

mp <- do.call(init, c(list(param(mv, KPERF = 0)), list(PERF = 1)))
op <- sim(mp, ev_iv(1000, 0.5, 10, "CENA"), end = 12, delta = 0.02)
rbs <- auc(op$time, op$CBA) / auc(op$time, op$CAOBS)
chk("S5", "structural", "bone:plasma AUC ratio equals ARBS at full perfusion (vanco)",
    sprintf("%.3f", rbs), "0.15 +/- 5 %", abs(rbs / 0.15 - 1) < 0.05,
    "Landersdorfer 2009 PMID 19271782")

phi <- op$LEFFO[100] * sqrt(2.0 / 0.004)
chk("S6", "structural", "Thiele efficiency in $TABLE equals tanh(phi)/phi",
    sprintf("%.4f vs %.4f", op$ETAA[100], tanh(phi) / phi), "equal",
    abs(op$ETAA[100] - tanh(phi) / phi) < 1e-6)

## ------------------------------------------------------------------------ PK
ov <- sim(m0, ev_iv(1250, 0.5, 14, "CENA", inf_h = 1.5), end = 14, delta = 0.02)
a24 <- 24 * (approx(ov$time, ov$AUCA, 7)$y - approx(ov$time, ov$AUCA, 6)$y)
chk("P1", "PK", "vancomycin 1.25 g q12h: AUC24 at day 6-7 (mg*h/L)",
    round(a24), "400-700", a24 >= 400 && a24 <= 700, "Rybak 2020 PMID 32659787")

ml <- param(set_drugs(mod, "levofloxacin", "none"), TABX1 = 0)
ol <- sim(ml, ev_po(750, 1, 10, "GUTA"), end = 10, delta = 0.01)
a24 <- 24 * (approx(ol$time, ol$AUCA, 8)$y - approx(ol$time, ol$AUCA, 7)$y)
cmax <- max(ol$CAOBS[ol$time >= 7 & ol$time < 8])
chk("P2", "PK", "levofloxacin 750 mg qd: steady-state AUC24 / Cmax",
    sprintf("%.0f / %.1f", a24, cmax), "AUC 80-125, Cmax 7-13",
    a24 >= 80 && a24 <= 125 && cmax >= 7 && cmax <= 13, "Chow 2001 PMID 11408234")

mz  <- param(set_drugs(mod, "linezolid", "none"), TABX1 = 0)
oz  <- sim(mz, ev_po(600, 0.5, 15, "GUTA"), end = 15, delta = 0.01)
a24 <- 24 * (approx(oz$time, oz$AUCA, 14)$y - approx(oz$time, oz$AUCA, 13)$y)
cmin <- min(oz$CAOBS[oz$time >= 13 & oz$time < 14])
chk("P3", "PK", "linezolid 600 mg bid: steady-state AUC24 / Cmin",
    sprintf("%.0f / %.1f", a24, cmin), "AUC 150-300, Cmin 2-8",
    a24 >= 150 && a24 <= 300 && cmin >= 2 && cmin <= 8, "Stalker 2003 PMID 14531724")

mzr <- param(set_drugs(mod, "linezolid", "rifampicin"), TABX1 = 0)
ozr <- sim(mzr, ev_bind(ev_po(600, 0.5, 15, "GUTA"), ev_po(450, 0.5, 15, "GUTB")),
           end = 15, delta = 0.01)
r <- (approx(ozr$time, ozr$AUCA, 14)$y - approx(ozr$time, ozr$AUCA, 13)$y) / (a24 / 24)
chk("P4", "PK", "rifampicin lowers linezolid AUC (day 14 ratio)",
    sprintf("%.2f", r), "0.55-0.85", r >= 0.55 && r <= 0.85, "Bock 2023 PMID 37823408")

a1  <- approx(ozr$time, ozr$AUCB, 1)$y
a14 <- approx(ozr$time, ozr$AUCB, 14)$y - approx(ozr$time, ozr$AUCB, 13)$y
chk("P5", "PK", "rifampicin autoinduction: AUC day 14 / day 1",
    sprintf("%.2f", a14 / a1), "0.50-0.85", a14 / a1 >= 0.5 && a14 / a1 <= 0.85,
    "Smythe 2012 PMID 22252827")
cmx <- max(ozr$CBOBS[ozr$time < 1])
chk("P6", "PK", "rifampicin 450 mg: first-dose Cmax (mg/L)", sprintf("%.1f", cmx),
    "4-12", cmx >= 4 && cmx <= 12, "Smythe 2012 PMID 22252827")

## ------------------------------------------------------------------ clinical
b <- o[1, ]
chk("C1", "clinical", "untreated chronic OM: CRP (mg/L) / ESR (mm/h)",
    sprintf("%.0f / %.0f", b$CRP, b$ESR), "CRP 10-50, ESR 30-70 (v1: 85/80, not steady)",
    b$CRP >= 10 && b$CRP <= 50 && b$ESR >= 30 && b$ESR <= 70, "Lew 2004 PMID 15276398")

summ <- function(s) summarise_scn(s, verbose = FALSE)
s2 <- summ(scn02())
chk("C2", "clinical", "antibiotics without surgery do not cure (S2, end log10 CFU)",
    s2$summary$logB_end, "> 6", s2$summary$logB_end > 6, "Lew 2004 PMID 15276398")
s3 <- summ(scn03())
chk("C3", "clinical", "radical debridement + implant removal + 6 wk cures (S3)",
    s3$summary$logB_end, "< 0", s3$summary$logB_end < 0, "Zimmerli 2004 PMID 15483283")
s6 <- summ(scn06(FALSE)); f6 <- s6$sim[nrow(s6$sim), ]
fr <- 10^(f6$LBRES - f6$LBTOT)
chk("C4", "clinical", "rifampicin monotherapy -> rpoB mutant takes over (S6)",
    sprintf("resistant fraction %.2f", fr), "> 0.5", fr > 0.5, "Zimmerli 1998 PMID 9605897")
s4 <- summ(scn04())
chk("C5", "clinical", "partner drug prevents resistance (S4, end log10 rpoB)",
    s4$summary$logRes_tx, "< 0", s4$summary$logRes_tx < 0)
s7 <- summ(scn07())
chk("C6", "clinical", "local beads: wound fluid peak (mg/L) and outcome (S7)",
    sprintf("%.0f mg/L, end %.1f log", max(s7$sim$CLOC), s7$summary$logB_end),
    "peak > 200 and no cure", max(s7$sim$CLOC) > 200 && s7$summary$logB_end > 6)
t3 <- s3$sim
tcrp <- t3$time[which(t3$CRP < 10)[1]]
tesr <- t3$time[which(t3$ESR < 25)[1]]
chk("C7", "clinical", "after cure CRP normalises first, ESR lags (days)",
    sprintf("CRP<10 d%.0f, ESR<25 d%.0f", tcrp, tesr), "CRP < 42 d, ESR later",
    tcrp < 42 && tesr > tcrp, "Pepys 2003 PMID 12813013")
bm365 <- t3$BM[which.min(abs(t3$time - 365))]
chk("C8", "clinical", "viable bone recovers after cure (BM at 1 y; baseline 84)",
    sprintf("%.1f", bm365), "> 90", bm365 > 90)

## ------------------------------------------------------------------ toxicity
chk("T1", "clinical", "vancomycin AUC ~600 for 6 wk: max eGFR fall",
    sprintf("%.1f %%", 100 * (1 - s2$summary$eGFR_min / 90)), "< 15 %",
    s2$summary$eGFR_min > 76.5, "Rybak 2020 PMID 32659787")
mh2 <- scn02()$mod
o2g <- sim(mh2, ev_iv(2000, 0.5, 14, "CENA", inf_h = 2), end = 14, delta = 0.25)
chk("T2", "clinical", "vancomycin 2 g q12h (AUC > 1000): max eGFR fall",
    sprintf("%.1f %%", 100 * (1 - min(o2g$EGFRC) / 90)), "> 15 %",
    min(o2g$EGFRC) < 76.5, "Filippone 2017 PMID 28474732")
s5 <- summ(scn05())
chk("T3", "clinical", "linezolid 6 wk: platelet fall", sprintf("%.0f %%",
    100 * (1 - s5$summary$PLT_min / 250)), "10-40 %",
    s5$summary$PLT_min <= 225 && s5$summary$PLT_min >= 150, "Gerson 2002 PMID 12121967")
chk("T4", "clinical", "rifampicin: mean ALT stays < 1.5 x ULN (40 U/L)",
    s4$summary$ALT_max, "< 60", s4$summary$ALT_max < 60)

## -------------------------------------------------------------- trials (VP)
vt <- vp_trials(200)
chk("V1", "trial-fit", "Zimmerli 1998, DAIR + FQ alone: cure",
    sprintf("%.0f %%", 100 * vt$zimmerli[["norif_cure"]]), "45-70 % (obs 58 %, 7/12)",
    vt$zimmerli[["norif_cure"]] >= 0.45 && vt$zimmerli[["norif_cure"]] <= 0.70,
    "Zimmerli 1998 PMID 9605897")
chk("V2", "trial-held", "Zimmerli 1998, DAIR + FQ + rifampicin: cure",
    sprintf("%.0f %%", 100 * vt$zimmerli[["rif_cure"]]), ">= 85 % (obs 100 %, 12/12)",
    vt$zimmerli[["rif_cure"]] >= 0.85, "Zimmerli 1998 PMID 9605897")
d <- abs(vt$oviva[["oral_fail"]] - vt$oviva[["iv_fail"]])
chk("V3", "trial-held", "OVIVA: |oral - IV| failure difference",
    sprintf("%.1f pp", 100 * d), "< 7.5 pp (obs -1.4 pp)", d < 0.075,
    "Li 2019 PMID 30699315")
chk("V4", "trial-held", "OVIVA: 1-y failure in each arm",
    sprintf("IV %.1f %%, oral %.1f %%", 100 * vt$oviva[["iv_fail"]], 100 * vt$oviva[["oral_fail"]]),
    "8-22 % (obs 14.6 / 13.2 %)",
    all(vt$oviva >= 0.08 & vt$oviva <= 0.22), "Li 2019 PMID 30699315")
chk("V5", "trial-held", "DATIPO: 6-wk failure exceeds 12-wk failure",
    sprintf("6 wk %.1f %%, 12 wk %.1f %%", 100 * vt$datipo[["fail6"]], 100 * vt$datipo[["fail12"]]),
    "6 > 12 by >= 4 pp (obs 18.1 vs 9.4 %)",
    vt$datipo[["fail6"]] - vt$datipo[["fail12"]] >= 0.04, "Bernard 2021 PMID 34042388")
chk("V6", "trial-held", "diabetic foot OM with PAD: revascularisation lowers failure",
    sprintf("%.0f %% -> %.0f %%", 100 * vt$dfo[["norevasc_fail"]], 100 * vt$dfo[["revasc_fail"]]),
    "lower with revascularisation", vt$dfo[["revasc_fail"]] < vt$dfo[["norevasc_fail"]],
    "Lipsky 2012 IWGDF")

out <- do.call(rbind, res)
write.csv(out, "com_validation_results.csv", row.names = FALSE)
cat(sprintf("\n%d/%d checks pass\n", sum(out$pass), nrow(out)))
