## =============================================================================
## C3 Glomerulopathy (C3G: C3GN and dense deposit disease) — mrgsolve QSP model v2.0
## C3 사구체병증 QSP 모델 v2.0
##
## v1 (2026, CCR) did not compile (every compartment declared in both $CMT and
## $INIT). Patched, every patient — untreated or on any drug — reached ESKD
## (eGFR 2) within one year, so no treatment differed from no treatment.
## v2 (2026-12-13) is a rebuild; see c3g_validation_report.md.
##
## TIME UNIT: day.  Drug amounts in mg, concentrations in mg/L.
## Disease read-outs: serum C3 (mg/dL), sC5b-9 (ng/mL), UPCR (g/g),
## eGFR (mL/min/1.73 m2).  Glomerular C3 deposit (GDEP), inflammation (GINF),
## barrier injury (BARR), fibrosis (FIB) and nephron fraction (NEPH) are
## dimensionless; GDEP = 1 is the deposit load of a typical presenting patient
## (about 2+ C3c immunofluorescence).
##
## Parameter tags:  [LIT] literature value · [FIT Cn] fitted in c3g_fit.R to
## calibration target Cn · [ASSUMED] structural assumption, not calibrated.
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

c3g_code <- '
$PROB
C3 glomerulopathy QSP model v2.0 (days). 17 PK/effect + 10 disease ODE states.

$PARAM @annotated
// ---- patient / disease drivers ---------------------------------------------
NEF0   : 6     : C3NeF convertase-stabilising gain at presentation (x tick-over) [ASSUMED pop]
GGEN   : 0     : gain from CFH/CFI/C3/CFB variants (x tick-over) [ASSUMED pop]
KW     : 0     : spontaneous waning of the C3NeF drive (1/d) [ASSUMED pop]
TOFF   : 0     : days since presentation at simulation start (for waning) 
C5NEF  : 1     : C5-convertase stabilisation multiplier on sC5b-9 (Marinozzi 2017) [ASSUMED]
FCP    : 0.10  : share of glomerular C3 cleavage initiated by immune complexes (CP/LP) [ASSUMED; IC-MPGN ~0.5]
WTRM   : 0.30  : weight of terminal (C5a + C5b-9) injury relative to C3-fragment injury [ASSUMED pop]
BS     : 1     : proteinuria per unit barrier injury, multiplier (podocyte susceptibility) [ASSUMED pop]
NEPH00 : 0.80  : nephron fraction at presentation [pop, from eGFR]
FIB00  : 0.15  : interstitial fibrosis (IF/TA fraction) at presentation [pop]
GFRMAX : 110   : eGFR with full nephron mass (age-adjusted) [ASSUMED]
RAAS   : 1     : RAAS inhibitor at maximal tolerated dose (1) or not (0)
RAAS0  : 1     : RAAS inhibitor already on at simulation start (0 = cohort from diagnosis)
TX     : 0     : 1 = new kidney allograft: starts free of deposits (GFRMAX then = allograft capacity)
WTKG   : 70    : body weight (kg)

// ---- complement: C3 turnover and alternative pathway (AP) ----------------------
C3N    : 120   : normal serum C3 (mg/dL) [LIT reference range 90-180]
FCR0   : 0.45  : normal C3 fractional catabolic rate (1/d; ~1.9 %/h) [LIT Charlesworth 1989]
FAP0   : 0.30  : share of normal C3 catabolism due to AP tick-over [FIT C3]
XREF   : 1.75  : AP C3b-flux excess of the reference patient (scales GDEP to 1) [ASSUMED]
AMP    : 0.70  : share of IC-initiated C3 cleavage that is AP amplification [ASSUMED; Harboe 2004]
KNEF   : 0.0116 : C3NeF titre turnover (1/d; t1/2 60 d, plasma-cell limited) [ASSUMED]
SCN    : 150   : normal sC5b-9 (ng/mL; ULN 244) [LIT ACCOLADE]
KSC    : 20    : sC5b-9 turnover (1/d; t1/2 ~1 h) [ASSUMED]

// ---- glomerular injury --------------------------------------------------------
KCLR   : 0.0231 : glomerular C3 deposit clearance (1/d; t1/2 30 d) [ASSUMED; checked vs biopsy data]
KI     : 0.07  : inflammation turnover (1/d; t1/2 10 d) [ASSUMED]
CA5    : 0.60  : C5a share of terminal injury (rest C5b-9) [ASSUMED]
KBR    : 0.02  : barrier recovery rate (1/d) [FIT C2]
BARR0  : 0.50  : barrier injury of the reference patient (sets KB = KBR*BARR0/(1-BARR0)) [ASSUMED]
UMAX   : 7.0   : UPCR at complete barrier injury, full nephron mass, no RAASi (g/g) [ASSUMED]
UHF    : 1.5   : UPCR from hyperfiltration per unit nephron loss (g/g) [ASSUMED]
RAASE  : 0.35  : RAASi proteinuria reduction [LIT KDIGO 2021 ~30-40 %]
KU     : 0.10  : UPCR equilibration (1/d) [ASSUMED]
KF     : 0.0002 : fibrosis accrual per unit (inflammation + proteinuria) (1/d) [FIT C1]
WPU    : 0.05  : proteinuria weight in fibrosis drive (per g/g) [ASSUMED]
KN1    : 0.0004 : nephron loss per unit inflammation (1/d) [FIT C1, ratio fixed]
KN2    : 0.0002 : nephron loss per unit fibrosis (1/d) [FIT C1, ratio fixed]
AGI    : 0.25  : acute, reversible eGFR loss at GINF = 1 [ASSUMED]
GEXP   : 0.75  : eGFR ~ NEPH^GEXP (single-nephron hyperfiltration) [ASSUMED]
KE     : 0.10  : eGFR equilibration (1/d) [ASSUMED]

// ---- iptacopan (oral factor B inhibitor) -------------------------------------
IPT_KA : 36    : absorption (1/d; Tmax 1-2 h) [LIT Kulmatycki 2026]
IPT_CL : 192   : CL/F (L/d) [ASSUMED magnitude; only t1/2 and the PD anchor matter]
IPT_V  : 242   : V/F (L) -> steady-state t1/2 21 h [LIT 18.4-25 h, Baltcheva 2026]
IPT_EC : 0.85  : total plasma conc for 50 % AP inhibition (mg/L) [FIT C0: 67 % at 24 h post-dose]
IPT_N  : 3     : Hill (target-mediated binding to factor B) [ASSUMED]

// ---- pegcetacoplan (SC C3/C3b inhibitor) ---------------------------------------
PEG_KA : 0.50  : SC absorption (1/d) [ASSUMED]
PEG_CL : 0.44  : CL/F (L/d) -> Css ~700 mg/L at 1080 mg twice weekly [LIT Crass 2024 >=600]
PEG_V  : 5.4   : V/F (L) -> t1/2 8.5 d [LIT 8.6 d, Crass 2024]
PEG_EC : 10    : conc for 50 % inhibition of C3 cleavage (mg/L) [ASSUMED]

// ---- eculizumab / ravulizumab (IV anti-C5) ------------------------------------
ECU_CL : 0.33  : CL (L/d) [ASSUMED; t1/2 ~13 d, Ter Avest 2025 range]
ECU_V1 : 3.6   : central V (L) [ASSUMED]
ECU_V2 : 3.0   : peripheral V (L) [ASSUMED]
ECU_Q  : 0.5   : intercompartmental CL (L/d) [ASSUMED]
RAV_CL : 0.075 : CL (L/d) -> t1/2 ~49 d [LIT 49.7 d, Peffault de Latour 2020]
RAV_V1 : 3.4   : central V (L) [ASSUMED]
RAV_V2 : 1.9   : peripheral V (L) [ASSUMED]
RAV_Q  : 0.6   : intercompartmental CL (L/d) [ASSUMED]
C5_EC  : 20    : anti-C5 conc for 50 % C5 blockade (mg/L) [ASSUMED; complete above ~35-50]
C5_N   : 4     : Hill [ASSUMED]

// ---- danicopan (oral factor D inhibitor) --------------------------------------
DAN_KA : 30    : absorption (1/d) [ASSUMED]
DAN_CL : 1800  : CL/F (L/d) [ASSUMED; trough meets PNH IC90 at 150 mg tid, Chen 2026]
DAN_V  : 866   : V/F (L) -> t1/2 8 h [ASSUMED]
DAN_IC : 0.012 : IC50 for AP inhibition at normal factor D (mg/L) [LIT Chen 2026: 12 ng/mL]
FDGFR  : 90    : factor D is renally cleared: level ~ (FDGFR/eGFR) [ASSUMED]

// ---- avacopan (oral C5aR1 antagonist) ------------------------------------------
AVA_KA : 12    : absorption (1/d) [ASSUMED]
AVA_CL : 300   : CL/F (L/d) [ASSUMED]
AVA_V  : 1300  : V/F (L) -> t1/2 3 d [ASSUMED]
AVA_IC : 0.010 : conc for 50 % C5aR1 blockade (mg/L) [ASSUMED]

// ---- immunosuppression: mycophenolate (as MPA) and prednisone ------------------
MPA_KA : 24    : absorption (1/d) [ASSUMED]
MPA_F  : 0.69  : MPA delivered per mg MMF (0.739 x F 0.94) [LIT]
MPA_CL : 432   : CL/F (L/d) -> AUC0-12 ~39 mg.h/L at 1 g bid [LIT target 30-60]
MPA_V  : 440   : V/F (L) [ASSUMED]
MPA_EC : 0.5   : MPA conc for half-maximal effect (mg/L) [ASSUMED]
PRD_KA : 30    : absorption (1/d) [ASSUMED]
PRD_F  : 0.80  : prednisone -> prednisolone [LIT]
PRD_CL : 216   : prednisolone CL (L/d; 9 L/h) [LIT]
PRD_V  : 42    : V (L) -> t1/2 3.2 h [LIT]
PRD_EC : 0.05  : prednisolone effect-site conc for half-maximal effect (mg/L) [ASSUMED]
KE0    : 1.0   : glucocorticoid effect-site (genomic) equilibration (1/d) [ASSUMED]
EISI   : 0.70  : maximal suppression of glomerular inflammation by MMF + steroid [FIT C3]
EISB   : 0.85  : maximal suppression of C3NeF production by MMF + steroid [ASSUMED]

$CMT @annotated
IPTG  : iptacopan gut (mg)
IPTC  : iptacopan central (mg)
PEGSC : pegcetacoplan SC depot (mg)
PEGC  : pegcetacoplan central (mg)
ECUC  : eculizumab central (mg)
ECUP  : eculizumab peripheral (mg)
RAVC  : ravulizumab central (mg)
RAVP  : ravulizumab peripheral (mg)
DANG  : danicopan gut (mg)
DANC  : danicopan central (mg)
AVAG  : avacopan gut (mg)
AVAC  : avacopan central (mg)
MPAG  : mycophenolate gut (mg MMF)
MPAC  : mycophenolic acid central (mg MPA)
PRDG  : prednisone gut (mg)
PRDC  : prednisolone central (mg)
GCE   : glucocorticoid effect site (mg/L prednisolone)
NEF   : C3NeF convertase-stabilising gain (x tick-over)
C3    : serum C3 (mg/dL)
SC5   : soluble C5b-9 (ng/mL)
GDEP  : glomerular C3 deposit load (1 = reference)
GINF  : glomerular inflammation / activity (1 = reference)
BARR  : filtration-barrier injury (0-1)
UPCR  : urine protein:creatinine ratio (g/g)
NEPH  : functioning nephron fraction (0-1)
FIB   : interstitial fibrosis / chronicity (0-1)
EGFR  : eGFR (mL/min/1.73 m2)

$MAIN
// ---- presenting quasi-steady state (no drug, no immunosuppression) -----------
double NEFP  = NEF0*exp(-KW*TOFF);
double G0    = 1.0 + NEFP + GGEN;
double C3ss  = FCR0*C3N/(FCR0*(1.0-FAP0) + FCR0*FAP0*G0);
double FLX0  = G0*C3ss/C3N;
double DAP0  = (FLX0 > 1.0 ? FLX0 - 1.0 : 0.0)/XREF;
double DIC0  = FCP/(1.0-FCP)*DAP0;
double GD0   = DAP0 + DIC0;
double KB    = KBR*BARR0/(1.0-BARR0);
double B0    = KB*GD0/(KB*GD0 + KBR);
double RF    = 1.0 - RAASE*RAAS;
double RF0   = 1.0 - RAASE*RAAS0;
double U0    = RF0*(0.05 + UMAX*BS*B0 + UHF*(1.0-NEPH00));
NEF_0  = NEFP;
C3_0   = C3ss;
SC5_0  = SCN*(0.5 + 0.5*FLX0*C5NEF);
GDEP_0 = GD0;
GINF_0 = GD0;
BARR_0 = B0;
UPCR_0 = U0;
NEPH_0 = NEPH00;
FIB_0  = FIB00;
EGFR_0 = GFRMAX*pow(NEPH00, GEXP)*(1.0 - AGI*GD0);
if (TX > 0.5) {            // new allograft: no deposits, inflammation or barrier injury yet
  GDEP_0 = 0; GINF_0 = 0; BARR_0 = 0;
  UPCR_0 = RF*(0.05 + UHF*(1.0 - NEPH00));
  EGFR_0 = GFRMAX*pow(NEPH00, GEXP);
}

$ODE
// ---- concentrations ----------------------------------------------------------------
double Cipt = IPTC/IPT_V;
double Cpeg = PEGC/PEG_V;
double Cecu = ECUC/ECU_V1;
double Crav = RAVC/RAV_V1;
double Cdan = DANC/DAN_V;
double Cava = AVAC/AVA_V;
double Cmpa = MPAC/MPA_V;
double Cprd = PRDC/PRD_V;

// ---- drug effects --------------------------------------------------------------------
double iFB  = pow(Cipt, IPT_N)/(pow(Cipt, IPT_N) + pow(IPT_EC, IPT_N) + 1e-12);
double FDrel = FDGFR/(EGFR > 5.0 ? EGFR : 5.0);
if (FDrel < 1.0) FDrel = 1.0;
double iFD  = Cdan/(Cdan + DAN_IC*FDrel + 1e-12);
double iPG  = Cpeg/(Cpeg + PEG_EC + 1e-12);
double Cc5  = Cecu + Crav;
double iC5  = pow(Cc5, C5_N)/(pow(Cc5, C5_N) + pow(C5_EC, C5_N) + 1e-12);
double iAVA = Cava/(Cava + AVA_IC + 1e-12);
double eMPA = Cmpa/(Cmpa + MPA_EC);
double eGC  = GCE/(GCE + PRD_EC);
double eIS  = 1.0 - (1.0 - eMPA)*(1.0 - eGC);
double ISI  = EISI*eIS;
double ISB  = EISB*eIS;
double AI   = 1.0 - (1.0 - iFB)*(1.0 - iFD);   // AP (proximal) inhibition

// ---- complement --------------------------------------------------------------------------
double G    = 1.0 + NEF + GGEN;
double Aact = G*(1.0 - AI);                       // AP convertase activity (x healthy)
double FLX  = Aact*(1.0 - iPG)*C3/C3N;            // fluid-phase C3b generation (x healthy)
dxdt_NEF = KNEF*(NEF0*exp(-KW*(SOLVERTIME + TOFF))*(1.0 - ISB) - NEF);
dxdt_C3  = FCR0*C3N - FCR0*C3*((1.0 - FAP0) + FAP0*Aact*(1.0 - iPG));
double SCt = SCN*(0.5 + 0.5*FLX*C5NEF)*(1.0 - iC5);
dxdt_SC5 = KSC*(SCt - SC5);

// ---- glomerulus ----------------------------------------------------------------------------
double DAP  = (FLX > 1.0 ? FLX - 1.0 : 0.0)/XREF;
double DIC  = DIC0*(1.0 - iPG)*(1.0 - AMP*AI);
dxdt_GDEP = KCLR*(DAP + DIC - GDEP);
double ITG  = GDEP*(1.0 + WTRM*(1.0 - iC5)*(1.0 - CA5*iAVA))/(1.0 + WTRM);
dxdt_GINF = KI*(ITG*(1.0 - ISI) - GINF);
dxdt_BARR = KB*GINF*(1.0 - BARR) - KBR*BARR;
double UT   = RF*(0.05 + UMAX*BS*BARR + UHF*(1.0 - NEPH));
dxdt_UPCR = KU*(UT - UPCR);
dxdt_FIB  = KF*(GINF + WPU*UPCR)*(1.0 - FIB);
dxdt_NEPH = -NEPH*(KN1*GINF + KN2*FIB);
double ET   = GFRMAX*pow(NEPH > 0 ? NEPH : 0, GEXP)*(1.0 - AGI*GINF);
dxdt_EGFR = KE*(ET - EGFR);

// ---- PK ------------------------------------------------------------------------------------------
dxdt_IPTG  = -IPT_KA*IPTG;
dxdt_IPTC  =  IPT_KA*IPTG - IPT_CL/IPT_V*IPTC;
dxdt_PEGSC = -PEG_KA*PEGSC;
dxdt_PEGC  =  PEG_KA*PEGSC - PEG_CL/PEG_V*PEGC;
dxdt_ECUC  = -ECU_CL/ECU_V1*ECUC - ECU_Q/ECU_V1*ECUC + ECU_Q/ECU_V2*ECUP;
dxdt_ECUP  =  ECU_Q/ECU_V1*ECUC - ECU_Q/ECU_V2*ECUP;
dxdt_RAVC  = -RAV_CL/RAV_V1*RAVC - RAV_Q/RAV_V1*RAVC + RAV_Q/RAV_V2*RAVP;
dxdt_RAVP  =  RAV_Q/RAV_V1*RAVC - RAV_Q/RAV_V2*RAVP;
dxdt_DANG  = -DAN_KA*DANG;
dxdt_DANC  =  DAN_KA*DANG - DAN_CL/DAN_V*DANC;
dxdt_AVAG  = -AVA_KA*AVAG;
dxdt_AVAC  =  AVA_KA*AVAG - AVA_CL/AVA_V*AVAC;
dxdt_MPAG  = -MPA_KA*MPAG;
dxdt_MPAC  =  MPA_KA*MPA_F*MPAG - MPA_CL/MPA_V*MPAC;
dxdt_PRDG  = -PRD_KA*PRDG;
dxdt_PRDC  =  PRD_KA*PRD_F*PRDG - PRD_CL/PRD_V*PRDC;
dxdt_GCE   =  KE0*(Cprd - GCE);

$TABLE
double Cipt_t = IPTC/IPT_V;
double Cpeg_t = PEGC/PEG_V;
double Cecu_t = ECUC/ECU_V1;
double Crav_t = RAVC/RAV_V1;
double Cdan_t = DANC/DAN_V;
double Cava_t = AVAC/AVA_V;
double Cmpa_t = MPAC/MPA_V;
double Cprd_t = PRDC/PRD_V;
double iFB_t  = pow(Cipt_t, IPT_N)/(pow(Cipt_t, IPT_N) + pow(IPT_EC, IPT_N) + 1e-12);
double FDr_t  = FDGFR/(EGFR > 5.0 ? EGFR : 5.0); if (FDr_t < 1.0) FDr_t = 1.0;
double iFD_t  = Cdan_t/(Cdan_t + DAN_IC*FDr_t + 1e-12);
double iPG_t  = Cpeg_t/(Cpeg_t + PEG_EC + 1e-12);
double Cc5_t  = Cecu_t + Crav_t;
double iC5_t  = pow(Cc5_t, C5_N)/(pow(Cc5_t, C5_N) + pow(C5_EC, C5_N) + 1e-12);
double AI_t   = 1.0 - (1.0 - iFB_t)*(1.0 - iFD_t);
double APACT  = (1.0 + NEF + GGEN)*(1.0 - AI_t)*(1.0 - iPG_t);
double IPT  = Cipt_t;
double PEG = Cpeg_t;
double ECU = Cecu_t;
double RAV = Crav_t;
double DAN = Cdan_t*1000.0;
double AVA  = Cava_t*1000.0;
double MPA = Cmpa_t;
double PRD = Cprd_t*1000.0;
double APINH = 1.0 - (1.0 - AI_t)*(1.0 - iPG_t);
double C5BLK = iC5_t;
double ESKD  = EGFR < 15.0 ? 1.0 : 0.0;

$CAPTURE IPT PEG ECU RAV DAN AVA MPA PRD APINH C5BLK APACT ESKD
'

## ---------------------------------------------------------------------------
## Fitted values (c3g_fit.R writes c3g_fit.csv; the model reads it when present)
## ---------------------------------------------------------------------------
c3g_dir <- local({
  of <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  d <- c(".", "c3-glomerulopathy", if (!is.null(of)) dirname(of))
  d[file.exists(file.path(d, "c3g_mrgsolve_model.R"))][1]
})

c3g_build <- function(use_fit = TRUE) {
  m <- mcode_cache("c3g_v2", c3g_code, quiet = TRUE)
  f <- file.path(c3g_dir, "c3g_fit.csv")
  if (use_fit && file.exists(f)) {
    fit <- read.csv(f, stringsAsFactors = FALSE)
    m <- param(m, setNames(as.list(fit$value), fit$param))
  }
  m <- update(m, rtol = 1e-6, atol = 1e-8, maxsteps = 50000)
  m
}
mod <- c3g_build()

## ---------------------------------------------------------------------------
## Regimens (time in days). Each returns an ev object; combine with c().
## ---------------------------------------------------------------------------
ipt_ev  <- function(days = 365, start = 0, dose = 200)
  ev(cmt = "IPTG", amt = dose, ii = 0.5, addl = 2*days - 1, time = start)
peg_ev  <- function(days = 365, start = 0, dose = 1080)       # twice weekly
  ev(cmt = "PEGSC", amt = dose, ii = 3.5, addl = floor(days/3.5) - 1, time = start)
ecu_ev  <- function(days = 365, start = 0) {                   # aHUS adult regimen
  ind <- ev(cmt = "ECUC", amt = 900, ii = 7, addl = 3, time = start)
  mnt <- ev(cmt = "ECUC", amt = 1200, ii = 14, addl = max(0, floor((days - 28)/14)), time = start + 28)
  c(ind, mnt)
}
rav_ev  <- function(days = 365, start = 0, wt = 70) {          # weight-based q8w
  ld <- if (wt < 60) 2400 else if (wt < 100) 2700 else 3000
  md <- if (wt < 60) 3000 else if (wt < 100) 3300 else 3600
  c(ev(cmt = "RAVC", amt = ld, time = start),
    ev(cmt = "RAVC", amt = md, ii = 56, addl = max(0, floor((days - 14)/56)), time = start + 14))
}
dan_ev  <- function(days = 365, start = 0, dose = 150)         # tid
  ev(cmt = "DANG", amt = dose, ii = 1/3, addl = 3*days - 1, time = start)
ava_ev  <- function(days = 365, start = 0)                     # 30 mg bid
  ev(cmt = "AVAG", amt = 30, ii = 0.5, addl = 2*days - 1, time = start)
mmf_ev  <- function(days = 365, start = 0, dose = 1000)        # bid
  ev(cmt = "MPAG", amt = dose, ii = 0.5, addl = 2*days - 1, time = start)
## prednisone 0.5 mg/kg/d (max 40) for 4 weeks, then taper to 5 mg/d by month 6
pred_ev <- function(days = 365, start = 0, wt = 70, maint = 5) {
  d0 <- min(40, round(0.5*wt/5)*5)
  t  <- 0:(days - 1)
  dose <- ifelse(t < 28, d0, pmax(maint, d0 - (d0 - maint)*(t - 28)/(182 - 28)))
  ev(cmt = "PRDG", amt = round(dose, 1), time = start + t)
}
mmf_cs_ev <- function(days = 365, start = 0, wt = 70) c(mmf_ev(days, start), pred_ev(days, start, wt))

c3g_scenarios <- function(days = 3650, wt = 70) list(
  "Supportive care (RAASi)"            = NULL,
  "MMF 1 g bid + prednisone taper"     = mmf_cs_ev(days, wt = wt),
  "Iptacopan 200 mg bid"               = ipt_ev(days),
  "Pegcetacoplan 1080 mg twice weekly" = peg_ev(days),
  "Eculizumab (aHUS regimen)"          = ecu_ev(days),
  "Ravulizumab q8w"                    = rav_ev(days, wt = wt),
  "Danicopan 150 mg tid"               = dan_ev(days),
  "Avacopan 30 mg bid"                 = ava_ev(days),
  "Iptacopan, stopped at 2 years"      = ipt_ev(730),
  "MMF + steroid, then iptacopan add-on at 1 year" = c(mmf_cs_ev(days, wt = wt), ipt_ev(days - 365, start = 365))
)

run_c3g <- function(events = NULL, end = 3650, delta = 7, m = mod, ...) {
  p <- list(...); if (length(p)) m <- param(m, p)
  if (is.null(events)) mrgsim_df(m, end = end, delta = delta, obsonly = TRUE)
  else mrgsim_df(m, events = events, end = end, delta = delta, obsonly = TRUE)
}

## ---------------------------------------------------------------------------
## Virtual population of presenting patients
##  type: "C3G" (adult C3GN/DDD) or "ICMPGN" (immune-complex MPGN)
## ---------------------------------------------------------------------------
c3g_population <- function(n, seed = 1, type = "C3G", egfr_mean = 75, egfr_sd = 28,
                           age = c(18, 60)) {
  set.seed(seed)
  nef_pos <- runif(n) < if (type == "C3G") 0.55 else 0.25     # Servais 2012: 48-65 %
  gen_pos <- runif(n) < if (type == "C3G") 0.25 else 0.15     # Bomback 2018: 24 %
  ## C3NeF-negative patients carry other acquired drives (anti-FH/FB, C4NeF; Welsh 2025)
  NEF0  <- ifelse(nef_pos, rlnorm(n, log(6), 0.8), rlnorm(n, log(1), 0.7))
  GGEN  <- ifelse(gen_pos, rlnorm(n, log(5), 0.7), rlnorm(n, log(0.3), 0.5))
  FCP   <- if (type == "C3G") pmin(0.4, rbeta(n, 2, 18)) else pmin(0.85, rbeta(n, 10, 10))
  WTRM  <- rlnorm(n, log(0.3), 1.0)
  C5NEF <- ifelse(nef_pos & runif(n) < 0.5, rlnorm(n, log(2.5), 0.4), 1)
  KW    <- rlnorm(n, log(log(2)/(4*365)), 1.2)               # acquired-drive half-life, median 4 y
  BS    <- rlnorm(n, 0, 0.8)
  AGE   <- runif(n, age[1], age[2])
  GFRMAX <- pmax(80, 125 - 0.8*pmax(0, AGE - 30))
  egfr  <- pmin(GFRMAX*0.95, pmax(12, rnorm(n, egfr_mean, egfr_sd)))
  NEPH00 <- pmin(0.98, (egfr/(GFRMAX*0.85))^(1/0.75))
  FIB00  <- pmin(0.7, pmax(0.02, 0.6*(1 - NEPH00) + rnorm(n, 0, 0.05)))
  data.frame(ID = seq_len(n), NEF0, GGEN, KW, TOFF = 0, FCP, WTRM, C5NEF, BS, AGE, GFRMAX, NEPH00, FIB00,
             WTKG = rlnorm(n, log(72), 0.2), NEFPOS = as.integer(nef_pos), GENPOS = as.integer(gen_pos))
}

if (sys.nframe() == 0) {
  sc <- c3g_scenarios(3650)
  res <- bind_rows(lapply(names(sc), function(s) run_c3g(sc[[s]], end = 3650, delta = 365) %>%
                            mutate(scenario = s)))
  print(res %>% filter(time %in% c(0, 365, 1825, 3650)) %>%
          select(scenario, time, C3, SC5, GDEP, UPCR, EGFR, NEPH, APINH, C5BLK) %>%
          mutate(across(where(is.numeric), ~ signif(.x, 3))) %>% as.data.frame())
}
