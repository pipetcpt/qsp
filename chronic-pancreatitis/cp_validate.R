## ============================================================================
##  cp_validate.R — validation suite for the chronic pancreatitis QSP model v2
##  (2026-12-15).   Rscript cp_validate.R    (~1 min)
##  Writes cp_validation_results.csv. Each check is tagged:
##    structural  property of the equations / code
##    PK          compared with published pharmacokinetics (held-out)
##    clinical    natural history or qualitative clinical behaviour (held-out)
##    trial-fit   the anchor used to fit ONE parameter (EFFP, EPGB, PLAC, KREE, KBL)
##    trial-held  trial anchors NOT used for fitting
## ============================================================================
suppressMessages(source("cp_mrgsolve_model.R"))
suppressMessages(source("cp_vp.R"))

res <- list()
chk <- function(id, type, what, value, target, pass, source = "") {
  res[[length(res) + 1]] <<- data.frame(id = id, type = type, check = what,
    value = as.character(value), target = target, pass = isTRUE(pass),
    source = source, stringsAsFactors = FALSE)
  cat(sprintf("[%s] %-4s %-58s %s (target %s)\n", if (isTRUE(pass)) "PASS" else "MISS",
              id, substr(what, 1, 58), value, target))
}
auc <- function(t, y) sum(diff(t) * (head(y, -1) + tail(y, -1)) / 2)
f1 <- function(x, d = 1) formatC(x, format = "f", digits = d)

## ------------------------------------------------------------- structural
cm <- names(init(mod))
chk("S1", "structural", "model compiles; number of ODE compartments", length(cm), "27", length(cm) == 27)

drift <- function(m) {
  o <- as.data.frame(mrgsim(m, end = 50 * 365, delta = 50 * 365))
  max(abs(unlist(o[2, cm]) - unlist(o[1, cm])))
}
d1 <- drift(param(mod, ALC = 0, SMK = 0)); d2 <- drift(param(mod, ALC = 0, SMK = 0, AOX0 = 0.6))
chk("S2", "structural", "healthy pancreas is a fixed point (50 y, AOX0 = 1 and 0.6)",
    sprintf("%.1e / %.1e", d1, d2), "< 1e-8", max(d1, d2) < 1e-8)

o <- as.data.frame(mrgsim(mod, ev(cmt = "TGUT", amt = 100), end = 10, delta = 0.001))
mb <- param(mod)$CLT * auc(o$time, o$TCEN / param(mod)$VT)
chk("S3", "structural", "tramadol mass balance: CL x AUC = F x dose", sprintf("%.2f mg", mb),
    "75 +/- 0.5", abs(mb - 75) < 0.5)

p <- as.list(param(mod))
cfa_at <- function(L) 100 * (p$CFAMN + (p$CFAMX - p$CFAMN) * L^p$HC / (p$L50^p$HC + L^p$HC))
chk("S4", "structural", "steatorrhoea only below 10 % lipase output: CFA(10 %) / CFA(5 %)",
    sprintf("%.1f / %.1f", cfa_at(0.10), cfa_at(0.05)), ">= 93 / < 93",
    cfa_at(0.10) >= 93 && cfa_at(0.05) < 93, "DiMagno 1973")

st10 <- presenting_state(mod, 10); st20 <- presenting_state(mod, 20)
a <- as.data.frame(run_scn(mod, end = 30, delta = 30, init_state = st20))
b <- as.data.frame(run_scn(param(mod, PERTU = 75000), end = 30, delta = 30, init_state = st20))
chk("S5", "structural", "faecal elastase-1 is blind to PERT; CFA is not",
    sprintf("FE1 %.0f vs %.0f; CFA %.1f vs %.1f", a$FE1[2], b$FE1[2], a$CFA[2], b$CFA[2]),
    "FE1 equal, CFA up", abs(a$FE1[2] - b$FE1[2]) < 1e-6 && b$CFA[2] > a$CFA[2] + 2)
chk("S6", "structural", "PERT does not relieve pain", sprintf("NRS %.2f vs %.2f", a$NRS[2], b$NRS[2]),
    "equal", abs(a$NRS[2] - b$NRS[2]) < 1e-6, "Yaghoobi 2016")

a1 <- (7 * 18 * 1.1 + 46.7) / 28.7
chk("S7", "structural", "HbA1c at FPG 7.0 mmol/L (ADAG relation)", f1(a1, 2), "6.3-6.7",
    a1 > 6.3 && a1 < 6.7, "Nathan 2008")

nh <- as.data.frame(mrgsim(mod, end = 12 * 365, delta = 365))
cont <- as.data.frame(run_scn(mod, end = 2 * 365, delta = 730, init_state = st10))
dd <- max(abs(unlist(cont[2, cm]) - unlist(nh[nh$time == 12 * 365, cm])) / pmax(1e-3, abs(unlist(nh[nh$time == 12 * 365, cm]))))
chk("S8", "structural", "scenario from presenting state = continued natural history",
    sprintf("%.1e", dd), "< 1e-4 relative", dd < 1e-4, "guards the $MAIN-overrides-init bug")

m <- param(mod, TQALC = 100.5, TQSMK = 100.5)
x1 <- as.data.frame(run_scn(m, end = 400, delta = 50, init_state = st10))
x2 <- as.data.frame(run_scn(m, end = 400, delta = 0.5, init_state = st10))
dx <- abs(tail(x1$ACI, 1) - tail(x2$ACI, 1)) / tail(x2$ACI, 1)
chk("S9", "structural", "switch at day 100.5 seen regardless of output grid", sprintf("%.1e", dx),
    "< 1e-5", dx < 1e-5, "disc_times()")

## ------------------------------------------------------------------- PK
o <- as.data.frame(mrgsim(mod, ev(cmt = "TGUT", amt = 100), end = 2, delta = 0.002))
cmax <- max(o$CTng); m1 <- max(o$CMng)
th <- log(2) / (param(mod)$CLT / param(mod)$VT) * 24
chk("P1", "PK", "tramadol 100 mg: Cmax (ng/mL) / t1/2 (h)", sprintf("%.0f / %.1f", cmax, th),
    "250-400 / 5-7", cmax > 250 && cmax < 400 && th > 5 && th < 7, "Grond 2004")
chk("P2", "PK", "O-desmethyltramadol Cmax after 100 mg (ng/mL)", f1(m1, 0), "35-90",
    m1 > 35 && m1 < 90, "Grond 2004 (FM1 set from this; not held out)")
o <- as.data.frame(mrgsim(mod, dose_pregabalin(150, 2, days = 10), end = 10, delta = 0.002))
s <- o[o$time >= 9.5, ]; cav <- auc(s$time, s$CPt) / 0.5
tm <- (s$time[which.max(s$CPt)] - 9.5) * 24
chk("P3", "PK", "pregabalin 150 mg bid: Cavg (mg/L) / Tmax (h)", sprintf("%.2f / %.1f", cav, tm),
    "2.3-3.4 / 0.7-1.5", cav > 2.3 && cav < 3.4 && tm > 0.7 && tm < 1.5, "Bockbrader 2010")

## --------------------------------------------------- natural history (VP)
ma <- trial_malka()
chk("C1", "trial-fit", "Malka 2000: cumulative diabetes 25 y after onset (fits KBL)",
    f1(100 * ma$dm25, 0), "83 +/- 4 %", abs(ma$dm25 - 0.83) < 0.04, "Malka 2000")
chk("C2", "clinical", "alcoholic CP: median time to steatorrhoea (CFA < 93 %), y",
    f1(ma$epi_median), "5-15", ma$epi_median > 5 && ma$epi_median < 15, "Layer 1994; Lankisch 1993")
chk("C3", "clinical", "exocrine failure precedes diabetes in most patients",
    paste0(f1(100 * ma$epi_before_dm, 0), " %"), "> 50 %", ma$epi_before_dm > 0.5, "Layer 1994; Malka 2000")
sm <- trial_smoking()
chk("C4", "clinical", "smoking HR for calcification", f1(sm$hr_calc), "2.3-10.5 (obs 4.9)",
    sm$hr_calc > 2.3 && sm$hr_calc < 10.5, "Maisonneuve 2005")
chk("C5", "clinical", "smoking HR for diabetes", f1(sm$hr_dm), "1.2-4.2 (obs 2.3)",
    sm$hr_dm > 1.2 && sm$hr_dm < 4.2, "Maisonneuve 2005")

vp <- make_vp(300, 91)
nhv <- sim_nh(vp, 15, 30)
bo <- nhv %>% group_by(ID) %>% summarise(peak = max(NRS[time <= 5 * 365]),
  y12 = NRS[which.min(abs(time - 12 * 365))], fe = FE1[which.min(abs(time - 12 * 365))], .groups = "drop")
rel <- bo$y12 <= 0.5 * bo$peak
chk("C6", "clinical", "pain burn-out: NRS halved from 0-5 y peak by year 12 (alcoholic)",
    sprintf("%.0f %% (FE-1 %.0f vs %.0f)", 100 * mean(rel), median(bo$fe[rel]), median(bo$fe[!rel])),
    ">= 50 %, with worse function", mean(rel) >= 0.5 && median(bo$fe[rel]) < median(bo$fe[!rel]),
    "Ammann 1984 (85 % by median 4.5 y); contested by Mullady 2011")
ig <- trial_malka(make_vp(300, 12, type = "idiopathic"))
chk("C7", "clinical", "genetic/idiopathic CP progresses more slowly than alcoholic",
    sprintf("EPI %.1f vs %.1f y", ig$epi_median, ma$epi_median), "idiopathic later",
    ig$epi_median > ma$epi_median, "Layer 1994")
co <- states_at(make_vp(300, 92), 6)
q <- at_day(sim_tx(co, days = 1826, delta = 1826, TQALC = 0, TQSMK = 0), 1826)
c0 <- at_day(sim_tx(co, days = 1826, delta = 1826), 1826)
b0 <- at_day(sim_tx(co, days = 1, delta = 1), 0)
dfe_q <- median(q$FE1 - b0$FE1); dfe_c <- median(c0$FE1 - b0$FE1)
chk("C8", "clinical", "cessation slows exocrine decline over 5 y (FE-1 change)",
    sprintf("%+.0f vs %+.0f ug/g", dfe_q, dfe_c), "quitters better", dfe_q > dfe_c, "Gullo 1988")
chk("C9", "clinical", "cessation reduces pain at 5 y", sprintf("NRS %.1f vs %.1f", median(q$NRS), median(c0$NRS)),
    "lower in quitters", median(q$NRS) < median(c0$NRS), "Strum 1995")

## ------------------------------------------------------------ trials (VP)
ce <- epi_cohort()
w <- trial_pert(ce, 72000); tt <- trial_pert(ce, 80000)
chk("T1", "trial-fit", "Whitcomb 2010: CFA gain, 72,000 U/meal vs placebo (fits EFFP)",
    f1(w$diff), "23.2 +/- 1 pp", abs(w$diff - 23.2) < 1, "Whitcomb 2010")
chk("T2", "trial-held", "Thorat 2012: CFA gain, 80,000 U/meal vs placebo",
    f1(tt$diff), "10.3-18.5 pp (obs 14.4)", tt$diff > 10.3 && tt$diff < 18.5, "Thorat 2012")

cp <- pain_cohort(); ol <- trial_olesen(cp)
chk("T3", "trial-fit", "Olesen 2011: pain relief on pregabalin, 3 wk (fits EPGB)",
    paste0(f1(100 * ol$relief_pgb, 0), " %"), "36 +/- 2 %", abs(ol$relief_pgb - 0.36) < 0.02, "Olesen 2011")
chk("T4", "trial-fit", "Olesen 2011: pain relief on placebo (sets PLAC)",
    paste0(f1(100 * ol$relief_pbo, 0), " %"), "24 +/- 2 %", abs(ol$relief_pbo - 0.24) < 0.02, "Olesen 2011")

cd <- drainage_cohort(); ca <- trial_cahen(cd)
chk("T5", "trial-fit", "Cahen 2007: pain relief at 24 mo, endoscopy (fits KREE)",
    paste0(f1(100 * ca$relief_endo, 0), " %"), "32 +/- 3 %", abs(ca$relief_endo - 0.32) < 0.03, "Cahen 2007")
chk("T6", "trial-held", "Cahen 2007: pain relief at 24 mo, surgical drainage",
    paste0(f1(100 * ca$relief_surg, 0), " %"), "51-91 % (obs 75 %, 95 % CI)",
    ca$relief_surg > 0.51 && ca$relief_surg < 0.91, "Cahen 2007")
chk("T7", "trial-held", "Cahen 2007: mean pain score ratio surgery / endoscopy",
    f1(ca$izb_surg / ca$izb_endo, 2), "0.30-0.70 (obs 25/51 = 0.49)",
    ca$izb_surg / ca$izb_endo > 0.3 && ca$izb_surg / ca$izb_endo < 0.7, "Cahen 2007")
es <- trial_escape(cd)
chk("T8", "trial-held", "ESCAPE 2020: pain relief at 18 mo, early surgery",
    paste0(f1(100 * es$relief_surg, 0), " %"), "42-73 % (obs 58 %)",
    es$relief_surg > 0.42 && es$relief_surg < 0.73, "Issa 2020")
chk("T9", "trial-held", "ESCAPE 2020: pain relief at 18 mo, endoscopy-first",
    paste0(f1(100 * es$relief_endo, 0), " %"), "24-55 % (obs 39 %)",
    es$relief_endo > 0.24 && es$relief_endo < 0.55, "Issa 2020")
chk("T10", "trial-held", "ESCAPE 2020: integrated pain ratio early surgery / endoscopy-first",
    f1(es$izb_surg / es$izb_endo, 2), "0.60-0.95 (obs 37/49 = 0.76)",
    es$izb_surg / es$izb_endo > 0.6 && es$izb_surg / es$izb_endo < 0.95, "Issa 2020")

an <- trial_aox(pain_cohort(400, 71, aox_mean = 1.0))
chk("T11", "trial-held", "ANTICIPATE: NRS change antioxidant - placebo, 6 mo (replete, alcoholic)",
    f1(an$diff, 2), "-1.44 to 0.72 (obs -0.36)", an$diff > -1.44 && an$diff < 0.72, "Siriwardena 2012")
chk("T12", "trial-held", "ANTICIPATE: NRS change on placebo, 6 mo", f1(an$d_pbo, 2), "-3.0 to -1.0 (obs -1.97)",
    an$d_pbo > -3 && an$d_pbo < -1, "Siriwardena 2012")
bh <- trial_aox(pain_cohort(400, 81, type = "idiopathic", aox_mean = 0.6))
chk("T13", "trial-held", "Bhardwaj 2009: pain-free (NRS < 1) antioxidant - placebo, 6 mo",
    sprintf("%.0f vs %.0f %%", 100 * bh$painfree_aox, 100 * bh$painfree_pbo), ">= 8 pp (obs 32 vs 13 %)",
    bh$painfree_aox - bh$painfree_pbo >= 0.08, "Bhardwaj 2009")
chk("T14", "trial-held", "antioxidant benefit larger when antioxidant-deficient (Bhardwaj vs ANTICIPATE)",
    sprintf("%.2f vs %.2f NRS", bh$diff, an$diff), "deficient < replete", bh$diff < an$diff - 0.3,
    "Bhardwaj 2009; Siriwardena 2012")
rs <- trial_resection()
chk("T15", "trial-held", "Malka 2000: diabetes 5 y after distal pancreatectomy",
    paste0(f1(100 * rs$dm_dp, 0), " %"), "41-73 % (obs 57 +/- 8 %)", rs$dm_dp > 0.41 && rs$dm_dp < 0.73, "Malka 2000")
chk("T16", "trial-held", "Malka 2000: diabetes 5 y after pancreatic drainage",
    paste0(f1(100 * rs$dm_drain, 0), " %"), "10-62 % (obs 36 +/- 13 %)", rs$dm_drain > 0.10 && rs$dm_drain < 0.62, "Malka 2000")

out <- do.call(rbind, res)
write.csv(out, "cp_validation_results.csv", row.names = FALSE)
cat(sprintf("\n%d/%d checks pass (structural %d/%d, PK %d/%d, clinical %d/%d, trial-fit %d/%d, trial-held %d/%d)\n",
            sum(out$pass), nrow(out),
            sum(out$pass[out$type == "structural"]), sum(out$type == "structural"),
            sum(out$pass[out$type == "PK"]), sum(out$type == "PK"),
            sum(out$pass[out$type == "clinical"]), sum(out$type == "clinical"),
            sum(out$pass[out$type == "trial-fit"]), sum(out$type == "trial-fit"),
            sum(out$pass[out$type == "trial-held"]), sum(out$type == "trial-held")))
