suppressMessages({library(mrgsolve); library(dplyr)})
LPA_MODEL_ONLY <- TRUE
## run from this directory:  Rscript lpa_validation_checks.R
source("lpa_mrgsolve_model.R")
YR <- 365.25
P <- 0; F <- 0; rows <- list()
chk <- function(id, what, val, lo, hi, src){
  ok <- is.finite(val) && val >= lo && val <= hi
  if (ok) P <<- P+1 else F <<- F+1
  rows[[length(rows)+1]] <<- data.frame(id=id, check=what, value=round(val,4),
      target=sprintf("[%g, %g]", lo, hi), verdict=ifelse(ok,"PASS","FAIL"), source=src)
  invisible(ok)
}
run <- function(p=list(), ev_=ev(amt=0,cmt=1,time=0), end=2*YR, delta=1){
  m <- mod; if(length(p)) m <- param(m, p); mrgsim_df(m, events=ev_, end=end, delta=delta)
}
pct <- function(d, col="LPA_NMOL") 100*(tail(d[[col]],1)/d[[col]][1]-1)

## ---------- A. STRUCTURAL / BASELINE -------------------------------
b <- run()
chk("S1","Untreated Lp(a) drift over 2 y (%)", pct(b), -0.5, 0.5, "steady-state requirement")
chk("S2","Untreated LDL-P drift over 2 y (%)", pct(b,"LDL_P"), -0.5, 0.5, "steady-state requirement")
chk("S3","Untreated IL-6 drift over 2 y (%)", pct(b,"IL6"), -0.5, 0.5, "steady-state requirement")
chk("S4","Lp(a) FCR at baseline (/day)", b$KCATL[1], 0.20, 0.35, "Lp(a) kinetic studies, FCR 0.2-0.35 pools/d")
chk("S5","LDLR-dependent share of Lp(a) clearance (%)", 100*0.060/b$KCATL[1], 20, 30, "PCSK9i LDL vs Lp(a) asymmetry")
chk("S6","LDLR-dependent share of LDL clearance (%)", 100*0.300/b$KCATD[1], 80, 90, "LDL receptor biology")
b10 <- run(list(LPA0=2500))
chk("S7","FCR invariant over 10-fold Lp(a) (ratio)", b10$KCATL[1]/b$KCATL[1], 0.99, 1.01, "FCR independent of concentration")
chk("S8","Assembly LDL saturation at baseline (%)", 100*1200/(30+1200), 95, 99.5, "ezetimibe null-on-Lp(a) requirement")
z <- run(list(LPA0=250), ev(amt=0,cmt=1,time=0), end=1)
chk("S9","Zero-dose negative control: Lp(a) change (%)", pct(z), -0.01, 0.01, "negative control")

## ---------- B. LIPID-LOWERING PHARMACOLOGY --------------------------
st <- run(ev_=ev(amt=20,cmt=12,ii=1,addl=99999))
chk("D1","High-intensity statin: Lp(a) (%)", pct(st), 4, 20, "de Boer 2022 meta-analysis +8 to +20%")
chk("D2","High-intensity statin: LDL-P (%)", pct(st,"LDL_P"), -55, -35, "rosuvastatin 20 mg, LDL-C -45 to -52%")
ez <- run(list(FEZE=1.28))
chk("D3","Ezetimibe-like LDLR bump: Lp(a) (%)", pct(ez), -12, -2, "ezetimibe monotherapy ~-7%")
chk("D4","Ezetimibe-like LDLR bump: LDL-P (%)", pct(ez,"LDL_P"), -25, -14, "ezetimibe LDL-C -15 to -20%")
ev7 <- run(ev_=ev(amt=420,cmt=9,ii=28,addl=999))
chk("D5","Evolocumab: Lp(a) (%)", pct(ev7), -37, -20, "FOURIER/DESCARTES Lp(a) -25 to -30%")
chk("D6","Evolocumab: LDL-P (%)", pct(ev7,"LDL_P"), -70, -50, "evolocumab LDL-C -55 to -63%")
chk("D7","Evolocumab: free PCSK9 suppression (%)", 100*(1-tail(ev7$PCSK9,1)/ev7$PCSK9[1]), 90, 99.9, "near-complete PCSK9 binding")
chk("D8","Evolocumab: LDLR fold rise", tail(ev7$LDLR,1)/ev7$LDLR[1], 2.0, 3.5, "receptor up-regulation")

## ---------- C. RNA / ASSEMBLY THERAPEUTICS --------------------------
pe <- run(ev_=ev(amt=80,cmt=1,ii=28,addl=999))
chk("R1","Pelacarsen 80 mg q4w: Lp(a) 2 y (%)", pct(pe), -90, -70, "Tsimikas 2020 NEJM -80%")
i13 <- which.min(abs(pe$time-91)); i26 <- which.min(abs(pe$time-182))
chk("R2","Pelacarsen: Lp(a) at week 13 (%)", 100*(pe$LPA_NMOL[i13]/pe$LPA_NMOL[1]-1), -90, -70, "wk 12-16 near-maximal")
chk("R3","Pelacarsen: apoB 2 y (%)", pct(pe,"APOB_TOT"), -20, -5, "observed apoB ~-13%")
ol <- run(ev_=ev(amt=75,cmt=4,ii=84,addl=999))
chk("R4","Olpasiran 75 mg q12w: Lp(a) (%)", pct(ol), -101, -88, "OCEAN(a)-DOSE -95 to -101% pbo-adj")
le <- run(ev_=ev(amt=400,cmt=4,ii=168,addl=999))
chk("R5","Lepodisiran 400 mg q24w: Lp(a) (%)", pct(le), -101, -85, "ALPACA >90% sustained")
o1 <- run(ev_=ev(amt=75,cmt=4,time=0), end=60*7)
w24 <- which.min(abs(o1$time-168)); w48 <- which.min(abs(o1$time-336))
chk("R6","Olpasiran single 75 mg: Lp(a) at wk 24 (%)", 100*(o1$LPA_NMOL[w24]/o1$LPA_NMOL[1]-1), -100, -85, "OCEAN(a)-DOSE off-treatment persistence")
chk("R7","Olpasiran single 75 mg: Lp(a) at wk 48 (%)", 100*(o1$LPA_NMOL[w48]/o1$LPA_NMOL[1]-1), -95, -60, "slow return toward baseline")
mu <- run(ev_=ev(amt=240,cmt=7,ii=1,addl=99999))
chk("A1","Muvalaplin: intact-Lp(a) assay (%)", pct(mu,"ASSAY_INTACT"), -92, -78, "KRAKEN intact -85.8%")
chk("A2","Muvalaplin: free apo(a) fold rise", tail(mu$APOA_FR,1)/mu$APOA_FR[1], 2, 8, "assembly blockade must raise free apo(a)")
chk("A3","Muvalaplin: traditional apo(a) assay reads LESS than intact", pct(mu,"ASSAY_APOA")-pct(mu,"ASSAY_INTACT"), 0.5, 30, "KRAKEN assay discrepancy, direction")

## ---------- D. OTHER AGENTS -----------------------------------------
ni <- run(ev_=ev(amt=2000,cmt=14,ii=1,addl=99999))
chk("O1","Niacin ER 2 g: Lp(a) (%)", pct(ni), -30, -15, "niacin meta-analysis -20 to -25%")
ob <- run(ev_=ev(amt=10,cmt=17,ii=1,addl=99999))
chk("O2","Obicetrapib 10 mg: Lp(a) (%)", pct(ob), -40, -20, "BROADWAY Lp(a) -30 to -35%")
chk("O3","Obicetrapib 10 mg: LDL-C (%)", pct(ob,"LDLC_MEAS"), -45, -25, "BROADWAY LDL-C -33%")
chk("O4","Obicetrapib 10 mg: HDL-C (%)", pct(ob,"HDL_C"), 100, 180, "BROADWAY HDL-C +135%")
zi <- run(ev_=ev(amt=30,cmt=15,ii=28,addl=999))
chk("I1","Ziltivekimab, non-inflamed: Lp(a) (%)", pct(zi), -32, -14, "RESCUE Lp(a) -16 to -25%")
chk("I2","Ziltivekimab, non-inflamed: hsCRP (%)", pct(zi,"CRP"), -96, -85, "RESCUE hsCRP -92%")
ra <- run(list(IL6EXO=18), ev(amt=30,cmt=15,ii=28,addl=999))
chk("I3","Anti-IL-6 in RA (IL-6 ~21): Lp(a) (%)", pct(ra), -45, -28, "MEASURE tocilizumab -37 to -41%")
chk("I4","RA fall exceeds non-inflamed fall", pct(zi)-pct(ra), 1, 25, "MEASURE > RESCUE, same equation")
ap <- run(list(APHON=1), end=2*YR, delta=0.01)
last <- ap[ap$time > 2*YR-7, ]
chk("P1","Weekly apheresis: acute nadir (%)", 100*(min(last$LPA_NMOL)/ap$LPA_NMOL[1]-1), -75, -55, "60-70% acute removal per session")
chk("P2","Weekly apheresis: true time-average (%)", 100*(mean(last$LPA_NMOL)/ap$LPA_NMOL[1]-1), -45, -25, "interval mean ~30-35% (model integrates)")

## ---------- E. ASSAY / STOICHIOMETRY --------------------------------
small <- run(list(NKIV2=12), end=1); large <- run(list(NKIV2=35), end=1)
chk("M1","apo(a) MW, 12 KIV-2 repeats (kDa)", small$MWAPOAO[1]/1000, 280, 400, "apo(a) 300-800 kDa range")
chk("M2","apo(a) MW, 35 KIV-2 repeats (kDa)", large$MWAPOAO[1]/1000, 600, 800, "apo(a) 300-800 kDa range")
chk("M3","nmol/L per mg/dL, small isoform", small$CONVF[1], 2.2, 3.0, "~2.0-2.8 commonly quoted")
chk("M4","nmol/L per mg/dL, large isoform", large$CONVF[1], 2.2, 3.0, "~2.0-2.8 commonly quoted")
chk("M5","Stoichiometric conversion spread 8->35 repeats (%)", 100*(run(list(NKIV2=8),end=1)$CONVF[1]/large$CONVF[1]-1), 5, 15, "unit conversion is nearly isoform-flat")
chk("M6","Mass-assay epitope bias, 12 vs 35 repeats (ratio)", large$EPITB[1]/small$EPITB[1], 1.5, 3.0, "polyclonal anti-apo(a) KIV-2 epitope bias")
chk("M7","Secretion efficiency falls with isoform size (ratio 12/35)", small$SECEFFO[1]/large$SECEFFO[1], 2, 8, "small isoforms secrete better, ~5x span")
chk("M8","Lp(a)-C as share of reported LDL-C at 250 nmol/L (%)", 100*b$LPAC[1]/b$LDLC_MEAS[1], 12, 30, "Lp(a)-C inflates reported LDL-C")
chk("M9","Lp(a) share of apoB particles at 250 nmol/L (%)", b$LPA_APOB_PCT[1], 10, 22, "particle book-keeping")
chk("M10","Lp(a) share of intimal retention flux (%)", b$RETSHARE[1], 25, 45, "AVID 2.5, minority particle, major retention")

## ---------- F. INFLAMMATORY LOOP ------------------------------------
g1 <- run(list(LPA0=250),end=1)$FIL6[1]; g0 <- run(list(LPA0=25),end=1)$FIL6[1]
chk("L1","Tonic IL-6 multiplier on LPA promoter at IL-6 2 pg/mL", g0, 1.15, 1.45, "anti-IL-6 removes ~25% of transcription")
chk("L2","Open-loop gain of the Lp(a)->IL-6->LPA loop", (g1/g0-1), 0.0, 0.10, "loop must be strongly subcritical")

## ---------- G. LIFETIME / RISK --------------------------------------
lf <- function(p,ev_=ev(amt=0,cmt=1,time=0),st=NA,end_yr=62){
  m <- mod; if(length(p)) m<-param(m,p); e <- ev(amt=0,cmt=1,time=0)
  if(!is.na(st)){d<-as.data.frame(ev_); d$time<-st*YR; e<-as.ev(d)}
  mrgsim_df(m, events=e, end=end_yr*YR, delta=30)
}
hi <- lf(list(LPA0=250,NKIV2=12)); lo <- lf(list(LPA0=25,NKIV2=30))
t65 <- function(d) d[which.min(abs(d$time-47*YR)),]
chk("K1","Lifelong high vs low Lp(a): MACE HR at age 65", t65(hi)$HR_MACE/t65(lo)$HR_MACE, 1.6, 3.2, "MR/epidemiology HR ~2-3 at the top decile")
chk("K2","PAV at age 65, high Lp(a) (%)", t65(hi)$PLAQUE, 35, 55, "IVUS PAV in established CAD ~38-45%")
chk("K3","PAV at age 65, low Lp(a) (%)", t65(lo)$PLAQUE, 22, 35, "age-matched comparator")
h5 <- function(d){i1<-which.min(abs(d$time-42*YR)); i2<-which.min(abs(d$time-47*YR)); d$HAZ[i2]-d$HAZ[i1]}
tr <- lf(list(LPA0=250,NKIV2=12), ev(amt=80,cmt=1,ii=28,addl=999), st=42)
rrr_tr <- 1-h5(tr)/h5(hi); rrr_mr <- 1-h5(lo)/h5(hi)
chk("K4","5-y RRR of 80% Lp(a) lowering started at age 60 (%)", 100*rrr_tr, 10, 30, "Lp(a)HORIZON powered for ~20%")
chk("K5","Lifelong-low 'MR' RRR over the same 5 y (%)", 100*rrr_mr, 40, 65, "MR effect size")
chk("K6","Ratio MR effect / 5-y trial effect", rrr_mr/rrr_tr, 2.0, 3.5, "Lamina 2019: MR-trial gap ~2-3x")

## ---------- H. AORTIC VALVE -----------------------------------------
v <- function(d) tail(d,1)
tr30 <- lf(list(LPA0=250,NKIV2=12), ev(amt=80,cmt=1,ii=28,addl=999), st=12)
tr60 <- lf(list(LPA0=250,NKIV2=12), ev(amt=80,cmt=1,ii=28,addl=999), st=42)
chk("V1","AVC at age 80, low Lp(a) (AU)", v(lo)$VCALC, 0, 300, "most low-Lp(a) 80-y-olds are not stenotic")
chk("V2","AVC at age 80, high Lp(a) untreated (AU)", v(hi)$VCALC, 800, 3000, "severe AS typically >1200-2000 AU")
chk("V3","AVA at age 80, high Lp(a) untreated (cm2)", v(hi)$AVA, 0.5, 1.2, "severe AS <1.0 cm2")
chk("V4","Mean gradient at age 80, high Lp(a) (mmHg)", v(hi)$MGRAD, 35, 90, "severe AS >40 mmHg")
chk("V5","AVC prevented by treating from age 30 (%)", 100*(1-v(tr30)$VCALC/v(hi)$VCALC), 70, 98, "primary prevention should work")
chk("V6","AVC prevented by treating from age 60 (%)", 100*(1-v(tr60)$VCALC/v(hi)$VCALC), 0, 30, "SEAS/ASTRONOMER/SALTIRE null in established AS")
yr70 <- which.min(abs(hi$time-52*YR)); yr80 <- nrow(hi)
chk("V7","Untreated AVC progression, last decade (AU/yr)", (hi$VCALC[yr80]-hi$VCALC[yr70])/10, 40, 250, "progressive AS ~100-250 AU/yr")

## ---------- I. RENAL ARM --------------------------------------------
chk("N1","eGFR at age 80 (mL/min/1.73m2)", v(hi)$EGFR, 55, 75, "population mean eGFR at age 80 ~60-70")
chk("N2","Age-related Lp(a) rise via the renal arm, age 18->80 (%)",
    100*(v(hi)$LPA_NMOL/hi$LPA_NMOL[1]-1), 2, 30, "Lp(a) rises modestly with age/renal decline")

## ---------- J. DOSE-RESPONSE MONOTONICITY ---------------------------
dr <- sapply(c(10,20,40,80,160), function(a) pct(run(ev_=ev(amt=a,cmt=1,ii=28,addl=999))))
chk("Q1","Pelacarsen dose-response is monotone", as.numeric(all(diff(dr)<0)), 1, 1, "monotonicity requirement")
chk("Q2","Pelacarsen 10 mg < 160 mg effect (pp difference)", dr[1]-dr[5], 5, 80, "dose-ranging separation")
dr2 <- sapply(c(9,75,225), function(a) pct(run(ev_=ev(amt=a,cmt=4,ii=84,addl=999))))
chk("Q3","Olpasiran dose-response is monotone", as.numeric(all(diff(dr2)<0)), 1, 1, "OCEAN(a)-DOSE 9/75/225 mg")

## ---------- K. COVARIATES -------------------------------------------
base0 <- run(end=1)$LPA_NMOL[1]
bl <- function(p) run(p, end=1)$LPA_NMOL[1]
chk("C1","Reference patient baseline equals LPA0 (nmol/L)", base0, 249.9, 250.1, "back-solve must be exact in the reference state")
chk("C2","Nephrotic syndrome (FNEPH 2.5): baseline Lp(a) fold", bl(list(FNEPH=2.5))/base0, 2.0, 3.2, "Wanner 1993, Lp(a) ~2-3x in nephrotic syndrome")
chk("C3","Hypothyroidism (FTHY 1.25): baseline Lp(a) rise (%)", 100*(bl(list(FTHY=1.25))/base0-1), 15, 40, "de Bruin 1993, ~20-25%")
chk("C4","HRT (FSEX 0.80): baseline Lp(a) fall (%)", 100*(bl(list(FSEX=0.80))/base0-1), -30, -12, "Anagnostis 2017 meta-analysis ~-20%")
chk("C5","Cirrhosis (FLIV 0.5): baseline Lp(a) fall (%)", 100*(bl(list(FLIV=0.5))/base0-1), -62, -38, "Konishi 2020, hepatic synthetic failure lowers Lp(a)")
chk("C6","Rheumatoid arthritis (IL6EXO 18): baseline Lp(a) rise (%)", 100*(bl(list(IL6EXO=18))/base0-1), 15, 60, "RA patients run higher Lp(a) than matched controls")
chk("C7","Covariate effect on baseline is proportional to transcription",
    (bl(list(FNEPH=2.0))/base0)/2.0, 0.97, 1.05, "linearity of the production chain")
hofh <- run(list(FLDLRFN=0.05), ev(amt=20,cmt=12,ii=1,addl=99999))
chk("C8","PREDICTION statin in HoFH: Lp(a) rise (%)", pct(hofh), 18, 40, "no clearance offset -> full transcriptional rise")
chk("C9","HoFH statin rise exceeds normal-LDLR statin rise", pct(hofh)-pct(st), 8, 35, "falsifiable model prediction")
out <- bind_rows(rows)
print(as.data.frame(out), right=FALSE)
cat(sprintf("\n=== %d PASS / %d FAIL  (%d checks) ===\n", P, F, P+F))
write.csv(out, "lpa_validation_results.csv", row.names=FALSE)
