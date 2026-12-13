## =============================================================================
## C3 Glomerulopathy (C3G: C3 glomerulonephritis [C3GN] and dense deposit
## disease [DDD]) — mrgsolve QSP model, v2.0
## C3 신병증 QSP 모델 v2.0 — independent second build (cross-check)
## The canonical v2 is ../c3g_mrgsolve_model.R; this build was written in a
## parallel session without seeing it. See ../c3g_validation_report.md §6.
##
## v1 (2026, CCR) did not compile ($CMT/$INIT duplication, assignment to a
## state in $ODE). Patched, the "reference" patient went from eGFR 95 to 2
## within one year with UPCR pinned at its 6,000 mg/g cap, so iptacopan,
## pegcetacoplan and the C5 inhibitors could not change any outcome. Its
## pegcetacoplan concentrations were ~20x too low. v2 (2026-12-13) is a
## rebuild; see second_build/c3g_validation_report.md.
##
## TIME UNIT: day. Drug amounts in mg, concentrations in mg/L.
## Serum C3 in mg/dL (normal 90-180; reference 110), sC5b-9 in ng/mL,
## UPCR in g/g, eGFR in mL/min/1.73 m2. Glomerular deposit (GD) and activity
## (INF) are relative to a reference untreated patient (= 1).
##
## Parameter tags:  [LIT] literature value · [FIT Cn] fitted in c3g_fit.R to
## calibration target Cn · [ASSUMED] structural assumption, not calibrated.
##
## Structure
##   Autoantibody arm : autoreactive B-cell/plasmablast activity PB -> C3NeF
##                      titre NEF (IgG, t1/2 21 d); MMF/glucocorticoids lower PB.
##   Dysregulation    : D = DG (genetic, constant) + DA * NEF (autoantibody).
##   Fluid phase      : A = D (1 - I_FB)(1 - I_C3); serum C3 is a mass balance,
##                      synthesis K3*C3REF, catabolism K3*C3*(1 + KA3*A).
##   Glomerulus       : local C3 activation flux
##                        J = (C3/C3REF) A               (fluid-phase fragments)
##                          + LOC * GD (1-e_FB)(1-e_C3)  (surface amplification)
##                          + IC (1-e_C3)                (classical/lectin C3
##                                                        cleavage; not blocked
##                                                        by iptacopan)
##                      Deposits GD accrue from J and clear slowly (t1/2 ~200 d).
##                      Activity INF follows J through a C5-independent path
##                      (C3 fragments, C3a, CR3 leukocytes; share W3) and a C5
##                      path (MAC share WM, C5a share 1-WM; C5 inhibitors block
##                      both, avacopan blocks C5aR1 only).
##   Kidney           : UPCR follows INF, IF/TA and remnant-nephron load;
##                      RAAS blockade lowers it. Nephron loss is driven by
##                      INF, IF/TA and proteinuria. eGFR = GFRM * NEPH^0.8
##                      (hyperfiltration) with a reversible INF component.
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

c3g_code <- '
$PROB
C3 glomerulopathy QSP model v2.0 (days). 14 PK + 9 disease ODE states.

$PARAM @annotated
// ---- patient / phenotype ----------------------------------------------------
WT    : 70   : body weight (kg)
DGEN  : 0    : genetic AP dysregulation (constant part of D)
DAUT  : 1    : autoantibody-driven AP dysregulation at NEF = 1 (C3NeF)
SURF  : 0.5  : glomerular-surface AP dysregulation independent of fluid-phase C3 consumption (FH surface defects, FHRs) [ASSUMED]
KSN   : 0.5  : surface share of C3NeF-driven dysregulation [ASSUMED]
IC    : 0.10 : classical/lectin-pathway C3 cleavage in glomeruli (relative; C3G 0.1, IC-MPGN ~1) [ASSUMED]
W3    : 0.65 : share of glomerular injury that is C5-independent (C3 fragments, C3a, CR3) [ASSUMED; ACCOLADE/Le Quintrec]
WM    : 0.70 : share of the C5 path carried by MAC (rest by C5a-C5aR1) [ASSUMED]
UKI   : 2.6  : UPCR per unit activity before RAAS blockade (g/g) [FIT C5]
UKM   : 1    : between-patient multiplier on UKI
GFRM  : 110  : eGFR with a full nephron complement (mL/min/1.73m2) [LIT young adult]
KNM   : 1    : between-patient multiplier on nephron loss
C5N   : 1    : patient multiplier on terminal-pathway (sC5b-9) output (C5 nephritic factor)
RAAS  : 1    : 1 = on maximal RAAS blockade (supportive care)
ERAAS : 0.30 : proteinuria reduction by RAAS blockade [LIT ~30-40 %]
BG_B  : 0    : background (pre-existing, stable) immunosuppressive effect on PB (0-1)
BG_I  : 0    : background (pre-existing, stable) anti-inflammatory effect on INF (0-1)
TX    : 0    : 1 = start as a new kidney allograft (no deposits, full nephron mass)
TXIS  : 0.30 : transplant maintenance immunosuppression effect on PB [ASSUMED]
NEPH0 : 0.65 : nephron fraction at time 0 (ignored if TX = 1)
FIB0  : 0.20 : IF/TA fraction at time 0 (ignored if TX = 1)

// ---- complement: fluid phase -------------------------------------------------
C3REF : 110  : healthy serum C3 (mg/dL) [LIT normal 90-180]
K3    : 0.45 : healthy C3 fractional catabolic rate (1/d; ~1.9 %/h) [LIT Charlesworth 1974]
KA3   : 2.0  : extra C3 catabolism per unit AP dysregulation (x K3) [ASSUMED]
SC0   : 150  : healthy sC5b-9 (ng/mL) [LIT ULN ~244]
SCK   : 180  : sC5b-9 rise per unit fluid-phase AP flux (ng/mL) [ASSUMED]
KSC   : 3    : sC5b-9 turnover (1/d) [ASSUMED fast]

// ---- glomerulus ------------------------------------------------------------
KCLR  : 0.0035 : glomerular deposit clearance (1/d; t1/2 ~200 d) [LIT iptacopan phase 2 deposit scores]
LOCF  : 0.75 : share of deposit clearance offset by glomerular surface amplification (GBM lacks membrane regulators) [ASSUMED]
KI    : 0.10 : turnover of glomerular activity (1/d; t1/2 7 d) [ASSUMED]
DSC   : 8    : C3 deposit score (0-12) per unit GD [ASSUMED]
KUP   : 0.07 : proteinuria turnover (1/d; t1/2 10 d) [ASSUMED]
UN    : 0.08 : normal UPCR (g/g) [LIT]
UF    : 1.5  : UPCR per unit IF/TA (g/g) [ASSUMED]
KF    : 0.00035 : IF/TA accrual per unit activity (1/d) [ASSUMED]
WUP   : 0.25 : weight of proteinuria (per g/g) in IF/TA and nephron loss [ASSUMED]
KN    : 0.0004 : nephron loss per unit injury signal (1/d) [FIT C2]
WF    : 1.0  : weight of IF/TA in nephron loss [ASSUMED]
AI    : 0.15 : reversible eGFR reduction at high activity [ASSUMED]

// ---- autoantibody (C3NeF) ---------------------------------------------------
KPB   : 0.05 : autoreactive B-cell/plasmablast turnover (1/d) [ASSUMED]
KNEF  : 0.033: C3NeF IgG elimination (1/d; t1/2 21 d) [LIT IgG]

// ---- iptacopan (oral factor B inhibitor), label PK ----------------------------
KA_I  : 36   : absorption (1/d; Tmax ~2 h) [LIT]
CL_I  : 191  : CL/F (L/d; 7.96 L/h) [LIT label]
VC_I  : 40   : central V/F (L) [LIT Vss 288 L; split fitted to Cmax,ss 4.02 mg/L]
Q_I   : 100  : (L/d) [LIT, see VC_I]
VP_I  : 248  : (L) [LIT, see VC_I]
EC50_I: 0.25 : total plasma iptacopan for half factor-B blockade (mg/L; FB ~2 uM) [ASSUMED]
H_I   : 2    : Hill [ASSUMED]
EL_I  : 0.6  : glomerular (surface-convertase) efficacy of iptacopan [FIT C3]

// ---- pegcetacoplan (SC C3/C3b inhibitor), Crass 2024 popPK ------------------
KA_P  : 0.30 : absorption (1/d; Tmax 4.5-6 d) [LIT]
F_P   : 0.76 : bioavailability [LIT]
CL_P  : 0.36 : clearance (L/d) [LIT Css ~650 mg/L at 1080 mg twice weekly]
V_P   : 4.5  : volume (L; effective t1/2 8.6 d) [LIT]
EC50_P: 60   : plasma pegcetacoplan for half C3 blockade (mg/L; C3 ~5 uM) [ASSUMED]
EL_P  : 0.9  : glomerular efficacy of pegcetacoplan [FIT C4]

// ---- eculizumab / ravulizumab (C5) -----------------------------------------
CL_E  : 0.35 : eculizumab CL (L/d) [LIT label aHUS 14.6 mL/h]
V_E   : 6.14 : eculizumab V (L) [LIT label]
EC50_E: 15   : free-C5 blockade EC50 (mg/L; complete above 35) [LIT threshold]
CL_R  : 0.075: ravulizumab CL (L/d; t1/2 ~50 d) [LIT label]
V_R   : 5.3  : ravulizumab V (L) [LIT label Vc+Vp]
EC50_R: 50   : free-C5 blockade EC50 (mg/L; complete above 175) [LIT threshold]
H_C5  : 4    : Hill [ASSUMED]

// ---- avacopan (oral C5aR1 antagonist) -------------------------------------
KA_A  : 24   : (1/d) [ASSUMED]
CL_A  : 240  : CL/F (L/d) [ASSUMED]
V_A   : 345  : V/F (L) [LIT label]
EC50_A: 0.03 : C5aR1 blockade EC50 (mg/L) [ASSUMED]

// ---- mycophenolate (MMF -> MPA) and prednisone -----------------------------
KA_M  : 48   : (1/d) [LIT]
F_M   : 0.69 : MPA per mg MMF (0.94 x 0.739) [LIT]
CL_M  : 394  : MPA CL/F (L/d; AUC12 ~45 mg.h/L at 1 g BID) [LIT]
V_M   : 300  : (L) [LIT]
EC50_M: 2.0  : MPA for half-max B-cell suppression (mg/L) [ASSUMED]
EMAX_M: 0.85 : maximal B-cell suppression by MPA [ASSUMED]
EMI   : 0.5  : maximal MPA suppression of glomerular activity (leukocyte/mesangial proliferation) [ASSUMED; fit to Caravaca-Fontan 2020 not reachable, see report]
KA_G  : 36   : prednisone absorption (1/d) [LIT]
F_G   : 0.8  : as prednisolone [LIT]
CL_G  : 216  : prednisolone CL (L/d) [LIT]
V_G   : 42   : (L) [LIT]
KE0_G : 1.0  : genomic effect-site rate (1/d) [ASSUMED]
EC50_G: 0.07 : effect-site prednisolone for half-max (mg/L) [ASSUMED]
EGB   : 0.5  : maximal glucocorticoid suppression of PB [ASSUMED]
EGI   : 0.5  : maximal glucocorticoid suppression of glomerular activity [ASSUMED]

$CMT @annotated
IPT_GUT : iptacopan gut (mg)
IPT_C   : iptacopan central (mg)
IPT_P   : iptacopan peripheral (mg)
PEG_SC  : pegcetacoplan SC depot (mg)
PEG_C   : pegcetacoplan central (mg)
ECU_C   : eculizumab (mg)
RAV_C   : ravulizumab (mg)
AVA_GUT : avacopan gut (mg)
AVA_C   : avacopan central (mg)
MMF_GUT : MMF gut (mg)
MPA_C   : mycophenolic acid (mg)
PRD_GUT : prednisone gut (mg)
PRD_C   : prednisolone central (mg)
PRD_E   : prednisolone effect site (mg/L)
PB      : autoreactive B-cell/plasmablast activity (relative)
NEF     : C3 nephritic factor titre (relative)
C3      : serum C3 (mg/dL)
SC5B9   : soluble C5b-9 (ng/mL)
GD      : glomerular C3 deposit burden (relative)
INF     : glomerular activity (relative)
UP      : UPCR (g/g)
FIB     : interstitial fibrosis / tubular atrophy (fraction)
NEPH    : functioning nephron fraction

$GLOBAL
#define CP_I (IPT_C / VC_I)
#define CP_P (PEG_C / V_P)
#define CP_E (ECU_C / V_E)
#define CP_R (RAV_C / V_R)
#define CP_A (AVA_C / V_A)
#define CP_M (MPA_C / V_M)
#define CP_G (PRD_C / V_G)

$MAIN
// reference patient (D = 1, SURF = 0.5, IC = 0.10, no drug) defines the units of GD, INF
double FREF = 1.0 / (1.0 + KA3);              // C3/C3REF at D = 1
double KDEP = KCLR * (1.0 - LOCF) / (FREF * 1.5 + 0.10);
double LOC  = LOCF * KCLR / KDEP;
double JREF = (FREF * 1.5 + 0.10) + LOC * 1.0;

// background steady state at time 0 (no study drug)
double isb0 = 1.0 - (1.0 - BG_B) * (1.0 - TX * TXIS);
double pb0  = 1.0 - isb0;
double D0   = DGEN + DAUT * pb0;
double c30  = C3REF / (1.0 + KA3 * D0);
double ff0  = (c30 / C3REF) * (D0 + SURF + KSN * DAUT * pb0);
double gd0  = KDEP * (ff0 + IC) / (KCLR - KDEP * LOC);
double jj0   = ff0 + LOC * gd0 + IC;
double inf0 = (jj0 / JREF) * (1.0 - BG_I);
double nep0 = TX > 0.5 ? 1.0 : NEPH0;
double fib0 = TX > 0.5 ? 0.0 : FIB0;
double up0  = (UN + UKI * UKM * inf0 + UF * fib0) / sqrt(nep0) * (1.0 - ERAAS * RAAS);
if (TX > 0.5) { gd0 = 0; inf0 = 0; up0 = UN * (1.0 - ERAAS * RAAS); }

PB_0    = pb0;
NEF_0   = pb0;
C3_0    = c30;
SC5B9_0 = SC0 + SCK * C5N * (c30 / C3REF) * D0 / FREF;
GD_0    = gd0;
INF_0   = inf0;
UP_0    = up0;
FIB_0   = fib0;
NEPH_0  = nep0;

$ODE
// ---- drug effects ----
double occ_I = pow(CP_I, H_I) / (pow(EC50_I, H_I) + pow(CP_I, H_I) + 1e-12);   // factor B occupancy
double occ_P = CP_P / (EC50_P + CP_P + 1e-12);                               // C3 blockade
double occ_E = pow(CP_E, H_C5) / (pow(EC50_E, H_C5) + pow(CP_E, H_C5) + 1e-12);
double occ_R = pow(CP_R, H_C5) / (pow(EC50_R, H_C5) + pow(CP_R, H_C5) + 1e-12);
double I_C5  = 1.0 - (1.0 - occ_E) * (1.0 - occ_R);
double I_C5aR = CP_A / (EC50_A + CP_A + 1e-12);
double e_M   = EMAX_M * CP_M / (EC50_M + CP_M + 1e-12);
double e_G   = PRD_E / (EC50_G + PRD_E + 1e-12);
double isb   = 1.0 - (1.0 - BG_B) * (1.0 - TX * TXIS) * (1.0 - e_M) * (1.0 - EGB * e_G);
double isi   = 1.0 - (1.0 - BG_I) * (1.0 - EGI * e_G) * (1.0 - EMI * CP_M / (EC50_M + CP_M + 1e-12));

// ---- complement ----
double Dx   = DGEN + DAUT * NEF;
double A    = Dx * (1.0 - occ_I) * (1.0 - occ_P);
double FF   = (C3 / C3REF) * A;
double eFB  = EL_I * occ_I;
double eC3  = EL_P * occ_P;
double J    = FF + (C3 / C3REF) * (SURF + KSN * DAUT * NEF) * (1.0 - eFB) * (1.0 - eC3)
            + LOC * GD * (1.0 - eFB) * (1.0 - eC3) + IC * (1.0 - eC3);
double c5p  = (1.0 - I_C5) * (WM + (1.0 - WM) * (1.0 - I_C5aR));
double INFT = (J / JREF) * (W3 + (1.0 - W3) * c5p) * (1.0 - isi);

// ---- kidney ----
double NEPHF = NEPH > 0.05 ? NEPH : 0.05;   // remnant-load factor floored (dialysis range)
double UPT  = (UN + UKI * UKM * INF + UF * FIB) / sqrt(NEPHF) * (1.0 - ERAAS * RAAS);
double UPS  = UP < 8.0 ? UP : 8.0;            // proteinuric load saturates
double SIG  = INF + WF * FIB + WUP * UPS;

// ---- PK ----
dxdt_IPT_GUT = -KA_I * IPT_GUT;
dxdt_IPT_C   =  KA_I * IPT_GUT - (CL_I + Q_I) / VC_I * IPT_C + Q_I / VP_I * IPT_P;
dxdt_IPT_P   =  Q_I / VC_I * IPT_C - Q_I / VP_I * IPT_P;
dxdt_PEG_SC  = -KA_P * PEG_SC;
dxdt_PEG_C   =  F_P * KA_P * PEG_SC - CL_P / V_P * PEG_C;
dxdt_ECU_C   = -CL_E / V_E * ECU_C;
dxdt_RAV_C   = -CL_R / V_R * RAV_C;
dxdt_AVA_GUT = -KA_A * AVA_GUT;
dxdt_AVA_C   =  KA_A * AVA_GUT - CL_A / V_A * AVA_C;
dxdt_MMF_GUT = -KA_M * MMF_GUT;
dxdt_MPA_C   =  F_M * KA_M * MMF_GUT - CL_M / V_M * MPA_C;
dxdt_PRD_GUT = -KA_G * PRD_GUT;
dxdt_PRD_C   =  F_G * KA_G * PRD_GUT - CL_G / V_G * PRD_C;
dxdt_PRD_E   =  KE0_G * (CP_G - PRD_E);

// ---- disease ----
dxdt_PB    = KPB * ((1.0 - isb) - PB);
dxdt_NEF   = KNEF * (PB - NEF);
dxdt_C3    = K3 * C3REF - K3 * C3 * (1.0 + KA3 * A);
dxdt_SC5B9 = KSC * (SC0 + SCK * C5N * (FF / FREF) * (1.0 - I_C5) - SC5B9);
dxdt_GD    = KDEP * J - KCLR * GD;
dxdt_INF   = KI * (INFT - INF);
dxdt_UP    = KUP * (UPT - UP);
dxdt_FIB   = KF * (INF + WUP * UPS) * (1.0 - FIB);
dxdt_NEPH  = -KN * KNM * SIG * NEPH;

$TABLE
double CIPT  = CP_I;
double CPEG  = CP_P;
double CECU  = CP_E;
double CRAV  = CP_R;
double CAVA  = CP_A;
double CMPA  = CP_M;
double CPRD  = CP_G;
double IFB   = occ_I;
double IC3   = occ_P;
double IC5   = I_C5;
double IC5AR = I_C5aR;
double DRIVE = Dx;
double JN    = J / JREF;
double SCORE = DSC * GD; if (SCORE > 12) SCORE = 12;
double EGFR  = GFRM * pow(NEPH > 0 ? NEPH : 0, 0.8) * (1.0 - AI * INF / (1.0 + INF));
double ISB   = isb;

$CAPTURE CIPT CPEG CECU CRAV CAVA CMPA CPRD IFB IC3 IC5 IC5AR DRIVE JN SCORE EGFR ISB
'

## ---------------------------------------------------------------------------
## Build (fitted values from c3g_fit.R are read from c3g_fit.csv when present)
## ---------------------------------------------------------------------------
c3g_dir <- local({
  d <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) NULL)
  if (is.null(d) || !file.exists(file.path(d, "c3g_mrgsolve_model.R"))) {
    d <- if (file.exists("c3g_mrgsolve_model.R")) "." else "c3-glomerulopathy/second_build"
  }
  d
})

c3g_build <- function(use_fit = TRUE) {
  m <- mcode_cache("c3g_v2b", c3g_code, quiet = TRUE)
  m <- update(m, rtol = 1e-6, atol = 1e-8, maxsteps = 50000)
  f <- file.path(c3g_dir, "c3g_fit.csv")
  if (use_fit && file.exists(f)) {
    fit <- read.csv(f)
    fit <- fit[fit$param %in% names(param(m)), ]
    m <- param(m, setNames(as.list(fit$value), fit$param))
  }
  m
}
mod <- c3g_build()

## ---------------------------------------------------------------------------
## Regimens (time in days). Each returns an event data frame starting at t0.
## ---------------------------------------------------------------------------
c3g_regimens <- c("Supportive care (RAASi)", "Iptacopan 200 mg BID",
                  "Pegcetacoplan 1080 mg twice weekly", "Eculizumab (900 mg qw x4, 1200 mg q2w)",
                  "Ravulizumab (weight-based q8w)", "Avacopan 30 mg BID",
                  "MMF 1 g BID + prednisone taper", "Iptacopan + MMF/prednisone")

rep_dose <- function(cmt, amt, ii, t0, t1) {
  t <- seq(t0, t1 - 1e-9, by = ii)
  if (!length(t)) return(NULL)
  data.frame(time = t, amt = amt, cmt = cmt, evid = 1)
}
## prednisone 0.5 mg/kg/d for 8 weeks, then halved every 8 weeks to 5 mg/d (KDIGO-style)
pred_taper <- function(t0, t1, wt = 70, mgkg = 0.5) {
  t <- seq(t0, t1 - 1, by = 1); k <- floor((t - t0) / 56)
  dose <- pmax(5, round(mgkg * wt * 0.5^k / 2.5) * 2.5)
  data.frame(time = t, amt = dose, cmt = "PRD_GUT", evid = 1)
}
regimen_events <- function(reg, t0 = 0, t1 = 365, wt = 70, ipt_dose = 200) {
  ev <- switch(reg,
    "Supportive care (RAASi)" = NULL,
    "Iptacopan 200 mg BID" = rep_dose("IPT_GUT", ipt_dose, 0.5, t0, t1),
    "Pegcetacoplan 1080 mg twice weekly" = rep_dose("PEG_SC", 1080, 3.5, t0, t1),
    "Eculizumab (900 mg qw x4, 1200 mg q2w)" = rbind(
        rep_dose("ECU_C", 900, 7, t0, min(t1, t0 + 28)),
        rep_dose("ECU_C", 1200, 14, t0 + 28, t1)),
    "Ravulizumab (weight-based q8w)" = {
        ld <- if (wt < 60) 2400 else if (wt < 100) 2700 else 3000
        md <- if (wt < 60) 3000 else if (wt < 100) 3300 else 3600
        rbind(rep_dose("RAV_C", ld, 1e6, t0, t0 + 1), rep_dose("RAV_C", md, 56, t0 + 14, t1)) },
    "Avacopan 30 mg BID" = rep_dose("AVA_GUT", 30, 0.5, t0, t1),
    "MMF 1 g BID + prednisone taper" = rbind(rep_dose("MMF_GUT", 1000, 0.5, t0, t1),
                                             pred_taper(t0, t1, wt)),
    "Iptacopan + MMF/prednisone" = rbind(rep_dose("IPT_GUT", ipt_dose, 0.5, t0, t1),
                                         rep_dose("MMF_GUT", 1000, 0.5, t0, t1),
                                         pred_taper(t0, t1, wt)),
    stop("unknown regimen: ", reg))
  if (!is.null(ev)) ev <- ev[order(ev$time), ]
  ev
}

## Simulate one patient (named list of parameters) on one regimen
c3g_sim <- function(pars = list(), reg = "Supportive care (RAASi)", days = 365,
                    delta = 1, t0 = 0, stop_at = days, m = mod) {
  ev <- regimen_events(reg, t0 = t0, t1 = stop_at, wt = if (!is.null(pars$WT)) pars$WT else 70)
  if (length(pars)) m <- param(m, pars)
  if (is.null(ev)) out <- mrgsim(m, end = days, delta = delta)
  else out <- mrgsim(m, data = cbind(ID = 1, ev), end = days, delta = delta, obsonly = TRUE)
  as.data.frame(out)
}

## ---------------------------------------------------------------------------
## Example scenarios (run this file directly: Rscript c3g_mrgsolve_model.R)
## ---------------------------------------------------------------------------
c3g_scenarios <- list(
  "1 C3GN, C3NeF-driven, supportive care"   = list(pars = list(DAUT = 1.2, DGEN = 0),  reg = "Supportive care (RAASi)"),
  "2 DDD-like, high C3NeF, supportive care" = list(pars = list(DAUT = 2.5, DGEN = 0, W3 = 0.75), reg = "Supportive care (RAASi)"),
  "3 Genetic (CFH/CFI) C3GN + iptacopan"    = list(pars = list(DAUT = 0, DGEN = 1.3), reg = "Iptacopan 200 mg BID"),
  "4 C3NeF C3GN + pegcetacoplan"            = list(pars = list(DAUT = 1.2), reg = "Pegcetacoplan 1080 mg twice weekly"),
  "5 C3NeF C3GN + eculizumab"               = list(pars = list(DAUT = 1.2), reg = "Eculizumab (900 mg qw x4, 1200 mg q2w)"),
  "6 C3NeF C3GN + ravulizumab"              = list(pars = list(DAUT = 1.2), reg = "Ravulizumab (weight-based q8w)"),
  "7 C3NeF C3GN + avacopan"                 = list(pars = list(DAUT = 1.2), reg = "Avacopan 30 mg BID"),
  "8 C3NeF C3GN + MMF/prednisone"           = list(pars = list(DAUT = 1.2), reg = "MMF 1 g BID + prednisone taper"),
  "9 Genetic C3GN + MMF/prednisone"         = list(pars = list(DAUT = 0, DGEN = 1.2), reg = "MMF 1 g BID + prednisone taper"),
  "10 Allograft recurrence, untreated"      = list(pars = list(DAUT = 1.2, TX = 1, GFRM = 75), reg = "Supportive care (RAASi)")
)

if (sys.nframe() == 0) {
  res <- lapply(names(c3g_scenarios), function(nm) {
    s <- c3g_scenarios[[nm]]
    o <- c3g_sim(s$pars, s$reg, days = 730, delta = 30)
    b <- o[1, ]; e <- o[nrow(o), ]
    data.frame(scenario = nm, C3_0 = b$C3, C3_2y = e$C3, UPCR_0 = b$UP, UPCR_2y = e$UP,
               eGFR_0 = b$EGFR, eGFR_2y = e$EGFR, score_2y = e$SCORE)
  })
  print(do.call(rbind, res), digits = 3, row.names = FALSE)
}
