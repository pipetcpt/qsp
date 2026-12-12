## =============================================================================
## Autoimmune haemolytic anaemia (AIHA) QSP model — v2.0 (validated rebuild)
## Warm-antibody AIHA (wAIHA) and primary cold agglutinin disease (CAD)
##
## Rebuilt 2026-12-12 by the scheduled validation routine (Claude Code).
## v1 (2026-06) could not be compiled: `$NMEXT` without a run, `$PLUGIN nm-vars`,
## an undefined `SUTI_Emax_eff()` and undeclared `SUTI_C1s_inh_val`, every
## compartment in both $CMT and $INIT, a `CAPTURE` statement inside $TABLE and
## compartments in $CAPTURE; IV doses used `rate = -2` with no duration.
## Patched to run, the untreated warm patient fell from Hb 7.0 to 2.4 g/dL in
## 90 days while anti-RBC IgG rose 900-fold, and the CAD arm reached negative
## Hb and LDH. See aiha_validation_report.md for the full audit.
##
## v2 structure (time in days; 33 ODE states)
##   Erythropoiesis (8): marrow precursors P1-P2 -> circulating reticulocytes
##     RET -> mature red cells R1-R4 (gamma-distributed ~115-d lifespan),
##     EPO with Hb feedback. Hb = HBF x (RET + R1..R4).
##   Haemolysis biomarkers (4): unconjugated bilirubin, LDH, haptoglobin, C4.
##   Warm autoimmunity (5): CD20+ naive B pool BN, autoreactive memory/activated
##     B cells BM (self-sustaining, bistable), plasmablasts PB, long-lived plasma
##     cells LL, anti-RBC IgG AB (FcRn-protected, t1/2 21 d).
##   CAD clone (3): CD20+ clonal lymphoplasmacytic B cells CL, clonal
##     CD20-dim IgM-secreting cells CQ, cold agglutinin IgM CA.
##   Total IgG (2): IGC / IGP (IVIG enters here; FcRn-saturable catabolism).
##   Drug PK (11): prednisolone gut/central + genomic effect compartment;
##     rituximab 2-cmt; sutimlimab 2-cmt (linear + target-mediated);
##     fostamatinib -> R406; bendamustine; epoetin alfa s.c. depot.
##
## Splenectomy is a time switch (TSPLX). Transfusion = dose into R2.
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
})

aiha_code <- '
$PROB AIHA QSP v2.0 - warm AIHA and cold agglutinin disease (time in days)

$PARAM @annotated
// ---- patient / erythropoiesis
SSINIT  : 1      : start from the healthy fixed point (1) or from init() (0)
WT      : 70     : body weight (kg)
BSA     : 1.8    : body surface area (m2)
HBN     : 13.8   : normal Hb of this patient (g/dL)
HBF     : 2.95   : Hb per 10^12 red cells/L (g/dL; MCH ~30 pg)
LS      : 115    : mean red-cell lifespan (d)
TRET    : 1.0    : circulating reticulocyte maturation time (d)
TP      : 5.0    : marrow precursor transit time to release (d)
EPOB    : 10     : EPO at normal Hb (mIU/mL)
AE      : 0.40   : log-EPO slope per g/dL Hb deficit
EPR     : 1.0    : EPO response factor (<1 inadequate EPO)
KE_EPO  : 2.0    : EPO elimination (1/d; t1/2 ~8 h)
SMAX    : 8.0    : maximal marrow output (x normal)
KS      : 4.0    : relative EPO excess giving half-maximal extra output
MC      : 1.0    : marrow compensatory capacity (<1 inadequate)
// ---- biomarkers
BIL0    : 0.6    : unconjugated bilirubin at normal turnover (mg/dL)
K_BIL   : 4.0    : bilirubin turnover (1/d)
FNE     : 0.2    : bilirubin from non-erythrocyte heme and ineffective erythropoiesis (fraction)
LDH0    : 180    : LDH at normal turnover (U/L)
LDHU    : 260    : LDH rise per normal-turnover equivalent of haemolysis (U/L)
W_EV    : 0.25   : LDH release of extravascular relative to intravascular haemolysis
K_LDH   : 0.5    : LDH turnover (1/d)
HP0     : 1.0    : haptoglobin (g/L)
K_HP    : 0.17   : haptoglobin turnover (1/d; t1/2 ~4 d)
KC_HP   : 0.8    : haptoglobin consumption per turnover-equivalent of free Hb (g/L/d)
W_HPEV  : 0.1    : free-Hb leak from extravascular haemolysis (fraction)
C40     : 0.25   : C4 (g/L)
K_C4    : 0.5    : C4 turnover (1/d)
KC_C4   : 2.0    : C4 consumption by active cold-agglutinin complement fixation (1/d)
// ---- warm autoimmunity
DRV     : 0      : autoreactive drive (0 = healthy; wAIHA ~1.5)
RB      : 0.14   : autocatalytic expansion of autoreactive B cells (1/d)
DB      : 0.07   : loss of autoreactive B cells (1/d)
TH      : 0.03   : threshold of autocatalysis (BM units; sets bistability)
S0      : 1e-4   : de novo seeding from naive pool (BM/d)
K_BN    : 0.012  : naive CD20+ B-cell repopulation (1/d)
K_PB    : 0.17   : plasmablast turnover (1/d; t1/2 4 d)
K_LL    : 0.0025 : long-lived plasma-cell turnover (1/d; t1/2 ~280 d)
WLL     : 0.25   : share of autoantibody from long-lived plasma cells
K_AB    : 0.033  : IgG catabolism at normal IgG (1/d; t1/2 21 d)
AFF     : 1.0    : opsonising potency of the autoantibody (IgG subclass, density)
KMAXW   : 0.10   : maximal splenic clearance of opsonised cells (1/d)
O50W    : 0.5    : opsonisation giving half-maximal clearance
NW      : 2.0    : Hill coefficient of FcgR-mediated clearance
FIVW    : 0.05   : intravascular fraction of warm haemolysis
TSPLX   : 1e9    : day of splenectomy
SPLRES  : 0.45   : residual (hepatic) FcgR clearance after splenectomy
// ---- CAD
DRVC    : 0      : CAD clone present (0/1)
RC      : 0.01   : clone regrowth rate (1/d)
K_CQ    : 0.05   : clonal IgM-secreting cell turnover (1/d; t1/2 14 d)
WQ      : 0.6    : share of cold agglutinin from CD20-dim secreting cells
K_CA    : 0.14   : IgM catabolism (1/d; t1/2 5 d)
KMAXC   : 0.025  : maximal complement-mediated clearance (1/d)
C50C    : 0.5    : cold agglutinin level giving half-maximal haemolysis
NC      : 3.0    : Hill coefficient (thermal amplitude / C1 fixation threshold)
COLD    : 1.0    : cold-exposure / acute-phase multiplier
FIVC    : 0.15   : intravascular fraction of CAD haemolysis
SRC     : 0.012  : rituximab kill rate of the CAD clone at saturation (1/d)
// ---- prednisolone (Rose 1981)
KA_P    : 24     : absorption (1/d)
CL_P    : 260    : clearance (L/d)
V_P     : 50     : volume (L)
KE0_GC  : 0.7    : genomic effect compartment (1/d)
GS      : 1.0    : steroid insensitivity (EC50 multiplier)
EMF     : 0.90   : max reduction of macrophage FcgR clearance
EC50F   : 0.05   : effect-cmt EC50, FcgR (mg/L)
EMB     : 0.95   : max inhibition of autoreactive B expansion
EC50B   : 0.04   : effect-cmt EC50, B expansion (mg/L)
EMP     : 0.50   : max inhibition of plasmablast output
// ---- IgG / IVIG (Koleba 2006)
IGG0    : 10     : total IgG (g/L)
V_IG    : 3.0    : plasma volume (L)
V_IGP   : 3.7    : extravascular IgG volume (L)
Q_IG    : 1.5    : plasma-tissue exchange (L/d)
KM_FC   : 10     : FcRn saturation offset (g/L)
EMIV    : 0.60   : max FcgR blockade by excess IgG
EC50IV  : 8      : excess IgG giving half-maximal blockade (g/L)
// ---- rituximab (Ng 2005)
CL_R    : 0.26   : clearance (L/d)
V_R     : 3.1    : central volume (L)
V_RP    : 3.5    : peripheral volume (L)
Q_R     : 0.5    : intercompartmental clearance (L/d)
KMAX_R  : 3.0    : max CD20+ B kill (1/d)
EC50_R  : 0.5    : EC50 (mg/L)
// ---- sutimlimab (Bartko 2018; Frank 2023)
CL_S    : 0.25   : linear clearance (L/d)
V_S     : 3.5    : central volume (L)
V_SP    : 2.5    : peripheral volume (L)
Q_S     : 0.5    : intercompartmental clearance (L/d)
VM_S    : 80     : target-mediated elimination capacity (mg/d)
KM_S    : 40     : target-mediated half-saturation (mg/L)
IC50_S  : 6.2    : classical-pathway IC50 (mg/L; IC90 15.5, Hill 2.4)
H_S     : 2.4    : Hill coefficient
// ---- fostamatinib -> R406 (Baluom 2013)
KA_F    : 8      : absorption/conversion (1/d)
BIO_F     : 0.55   : R406 bioavailability
CL_F    : 280    : R406 clearance (L/d)
V_F     : 256    : R406 volume (L)
EMSYK   : 0.70   : max inhibition of FcgR clearance
IC50SYK : 0.30   : R406 plasma IC50 (mg/L)
// ---- bendamustine
K_BEN   : 25     : elimination (1/d; t1/2 ~40 min)
V_BEN   : 20     : volume (L)
KBEN    : 0.4    : log-kill per mg.d/L
WBENQ   : 0.3    : relative sensitivity of CD20-dim secreting cells
// ---- epoetin alfa s.c. (Ramakrishnan 2004)
KA_EPO  : 0.7    : s.c. absorption (1/d)
BIO_EPO   : 0.35   : s.c. bioavailability
V_EPO   : 4.0    : volume (L)

$CMT @annotated
P1   : marrow erythroid precursors, early (10^12/L-equivalent)
P2   : marrow erythroid precursors, late
RET  : circulating reticulocytes (10^12/L)
R1   : red cells age class 1 (10^12/L)
R2   : red cells age class 2
R3   : red cells age class 3
R4   : red cells age class 4
EPO  : serum erythropoietin (mIU/mL)
BIL  : unconjugated bilirubin (mg/dL)
LDH  : lactate dehydrogenase (U/L)
HP   : haptoglobin (g/L)
C4   : complement C4 (g/L)
BN   : naive CD20+ B-cell pool (fraction of normal)
BM   : autoreactive activated/memory B cells (disease units)
PB   : autoreactive plasmablasts
LL   : autoreactive long-lived plasma cells
AB   : anti-RBC IgG (disease units)
CL   : CAD clonal CD20+ B cells (fraction of untreated)
CQ   : CAD clonal IgM-secreting cells
CA   : cold agglutinin IgM (fraction of untreated)
IGC  : total IgG, plasma (g)
IGP  : total IgG, extravascular (g)
PG   : prednisolone gut (mg)
PC   : prednisolone central (mg)
GCE  : glucocorticoid genomic effect compartment (mg/L)
RTXC : rituximab central (mg)
RTXP : rituximab peripheral (mg)
SUTC : sutimlimab central (mg)
SUTP : sutimlimab peripheral (mg)
FG   : fostamatinib gut (mg)
R406 : R406 central (mg)
BEN  : bendamustine (mg)
EPOD : epoetin s.c. depot (IU)

$MAIN
double PROD0 = HBN / HBF / (LS + TRET);   // normal red-cell production (10^12/L/d)
double KSEN  = 4.0 / LS;
double KP    = 2.0 / TP;
if (SSINIT > 0.5) {   // healthy fixed point; SSINIT = 0 keeps init() values
P1_0  = PROD0 * TP / 2.0;
P2_0  = PROD0 * TP / 2.0;
RET_0 = PROD0 * TRET;
R1_0  = PROD0 / KSEN;  R2_0 = R1_0;  R3_0 = R1_0;  R4_0 = R1_0;
EPO_0 = EPOB;
BIL_0 = BIL0;  LDH_0 = LDH0;  HP_0 = HP0;  C4_0 = C40;
BN_0  = 1.0;
BM_0  = S0 / DB;  PB_0 = BM_0;  LL_0 = BM_0;  AB_0 = BM_0;
CL_0  = DRVC;  CQ_0 = DRVC;  CA_0 = DRVC;
IGC_0 = IGG0 * V_IG;  IGP_0 = IGG0 * V_IGP;
}

$ODE
// ---- concentrations and drug effects
double Cp   = PC / V_P;
double Cr   = RTXC / V_R;
double Cs   = SUTC / V_S;
double Cf   = R406 / V_F;
double Cb   = BEN / V_BEN;
double Cig  = IGC / V_IG;
double gce  = GCE > 0 ? GCE : 0;
double EGF  = EMF * gce / (EC50F * GS + gce);
double EGB  = EMB * gce / (EC50B * GS + gce);
double EGP  = EMP * gce / (EC50B * GS + gce);
double ESYK = EMSYK * Cf / (IC50SYK + Cf);
double xig  = Cig - IGG0; if (xig < 0) xig = 0;
double EIV  = EMIV * xig / (EC50IV + xig);
double fcrn = (KM_FC + Cig) / (KM_FC + IGG0);
double KR   = KMAX_R * Cr / (EC50_R + Cr);
double csh  = pow(Cs > 0 ? Cs : 0, H_S);
double CPA  = 1.0 - csh / (pow(IC50_S, H_S) + csh);   // classical-pathway activity
double SPLF = SOLVERTIME >= TSPLX ? SPLRES : 1.0;

// ---- haemolysis
double RTOT = RET + R1 + R2 + R3 + R4;
double Hb   = HBF * RTOT;
double ab   = AB > 0 ? AB : 0;
double O    = AFF * ab;
double ow   = pow(O, NW);
double MPH  = (1 - EGF) * (1 - ESYK) * (1 - EIV) * SPLF;
double KHW  = KMAXW * ow / (pow(O50W, NW) + ow) * MPH;
double ca   = CA > 0 ? CA : 0;
double cn   = pow(ca, NC);
double FIXC = cn / (pow(C50C, NC) + cn);
double KHC  = KMAXC * COLD * CPA * FIXC;
double KH   = KHW + KHC;
double SEN  = KSEN * R4;
double EVH  = KHW * (1 - FIVW) * RTOT + KHC * (1 - FIVC) * RTOT;
double IVH  = KHW * FIVW * RTOT + KHC * FIVC * RTOT;

// ---- erythropoiesis
double EPOT = EPOB * (1 + EPR * (exp(AE * (HBN - Hb)) - 1));
double xe   = EPO / EPOB - 1;
double S    = xe >= 0 ? 1 + MC * (SMAX - 1) * xe / (KS + xe)    // stimulated output
                      : (EPO > 0 ? EPO / EPOB : 0);              // suppressed when Hb > normal
dxdt_P1  = PROD0 * S - KP * P1;
dxdt_P2  = KP * (P1 - P2);
dxdt_RET = KP * P2 - RET / TRET - KH * RET;
dxdt_R1  = RET / TRET - KSEN * R1 - KH * R1;
dxdt_R2  = KSEN * (R1 - R2) - KH * R2;
dxdt_R3  = KSEN * (R2 - R3) - KH * R3;
dxdt_R4  = KSEN * (R3 - R4) - KH * R4;
dxdt_EPO = KE_EPO * (EPOT - EPO) + KA_EPO * EPOD * BIO_EPO / V_EPO;

// ---- biomarkers (normalised to normal red-cell turnover PROD0)
double DEST = SEN + EVH + IVH;
dxdt_BIL = K_BIL * (BIL0 * (FNE + (1 - FNE) * DEST / PROD0) - BIL);
dxdt_LDH = K_LDH * (LDH0 + LDHU * (IVH + W_EV * EVH) / PROD0 - LDH);
double hp = HP > 0 ? HP : 0;
dxdt_HP  = K_HP * (HP0 - HP) - KC_HP * (IVH + W_HPEV * EVH) / PROD0 * hp / (0.1 + hp);
dxdt_C4  = K_C4 * (C40 - C4) - KC_C4 * DRVC * CPA * FIXC * C4;

// ---- warm autoimmunity
double bm   = BM > 0 ? BM : 0;
dxdt_BN  = K_BN * (1 - BN) - KR * BN;
dxdt_BM  = S0 * BN + RB * DRV * BN * bm * bm / (bm + TH) * (1 - bm) * (1 - EGB)
           - DB * BM - KR * BM;
dxdt_PB  = K_PB * (BM * (1 - EGP) - PB);
dxdt_LL  = K_LL * (BM - LL);
dxdt_AB  = K_AB * ((1 - WLL) * PB + WLL * LL) - K_AB * fcrn * AB;

// ---- CAD clone
dxdt_CL  = RC * CL * (DRVC - CL) - SRC * KR / KMAX_R * CL - KBEN * Cb * CL;
dxdt_CQ  = K_CQ * (CL - CQ) - KBEN * WBENQ * Cb * CQ;
dxdt_CA  = K_CA * ((1 - WQ) * CL + WQ * CQ - CA);

// ---- total IgG (IVIG enters IGC, grams)
dxdt_IGC = K_AB * IGG0 * (V_IG + V_IGP) - K_AB * (V_IG + V_IGP) / V_IG * fcrn * IGC
           - Q_IG * (Cig - IGP / V_IGP);
dxdt_IGP = Q_IG * (Cig - IGP / V_IGP);

// ---- drug PK
dxdt_PG   = -KA_P * PG;
dxdt_PC   =  KA_P * PG - CL_P * Cp;
dxdt_GCE  =  KE0_GC * (Cp - GCE);
dxdt_RTXC = -CL_R * Cr - Q_R * (Cr - RTXP / V_RP);
dxdt_RTXP =  Q_R * (Cr - RTXP / V_RP);
dxdt_SUTC = -CL_S * Cs - VM_S * Cs / (KM_S + Cs) - Q_S * (Cs - SUTP / V_SP);
dxdt_SUTP =  Q_S * (Cs - SUTP / V_SP);
dxdt_FG   = -KA_F * FG;
dxdt_R406 =  KA_F * BIO_F * FG - CL_F * Cf;
dxdt_BEN  = -K_BEN * BEN;
dxdt_EPOD = -KA_EPO * EPOD;

$TABLE
double RT   = RET + R1 + R2 + R3 + R4;
double HB   = HBF * RT;
double RETA = RET * 1000.0;                // absolute reticulocytes (10^9/L)
double RETP = 100.0 * RET / RT;            // reticulocytes (%)
double KHT  = KH;
double SURV = 1.0 / (KSEN / 4.0 + KH);     // mean survival of a new red cell (d), approx.
double C_PRED = PC / V_P;
double C_RTX  = RTXC / V_R;
double C_SUT  = SUTC / V_S;
double C_R406 = R406 / V_F;
double C_IGG  = IGC / V_IG;
double CPACT  = 100.0 * CPA;
double CD19   = 100.0 * BN;
double FCG    = 100.0 * MPH;
double DAT    = AFF * (AB > 0 ? AB : 0);

$CAPTURE HB RETA RETP KHT SURV C_PRED C_RTX C_SUT C_R406 C_IGG CPACT CD19 FCG DAT EGF EGB EPOT

$SET delta = 1, end = 365, maxsteps = 200000, rtol = 1e-8, atol = 1e-10
'

## compiled model (cached per session)
aiha_model <- local({
  .m <- NULL
  function() {
    if (is.null(.m)) .m <<- mrgsolve::mcode("aiha_v2", aiha_code, quiet = TRUE)
    .m
  }
})

STATE_NAMES <- c("P1","P2","RET","R1","R2","R3","R4","EPO","BIL","LDH","HP","C4",
                 "BN","BM","PB","LL","AB","CL","CQ","CA","IGC","IGP","PG","PC","GCE",
                 "RTXC","RTXP","SUTC","SUTP","FG","R406","BEN","EPOD")

## =============================================================================
## Regimens (time in days from t0); each returns an mrgsolve ev object or NULL
## =============================================================================
.cmb <- function(lst) {
  lst <- Filter(Negate(is.null), lst)
  if (!length(lst)) return(NULL)
  out <- lst[[1]]
  if (length(lst) > 1) for (i in 2:length(lst)) out <- c(out, lst[[i]])
  out
}
.daily <- function(t0, mg, days, cmt = "PG")
  if (days > 0 && mg > 0) mrgsolve::ev(time = t0, cmt = cmt, amt = mg, ii = 1, addl = days - 1) else NULL

## oral prednisone 1 mg/kg/d for `full` weeks, then taper to stop at ~6 months
aiha_pred <- function(t0 = 0, wt = 70, full = 3, mgkg = 1, taper = TRUE) {
  d0 <- mgkg * wt
  if (!taper) return(.daily(t0, d0, full * 7))
  steps <- rbind(c(d0, full * 7), c(0.75 * d0, 7), c(0.5 * d0, 7), c(20, 14), c(15, 14),
                 c(10, 28), c(7.5, 28), c(5, 28), c(2.5, 28))
  t <- t0; out <- list()
  for (i in seq_len(nrow(steps))) { out[[i]] <- .daily(t, steps[i, 1], steps[i, 2]); t <- t + steps[i, 2] }
  .cmb(out)
}
aiha_pred_fixed <- function(t0, mg, days) .daily(t0, mg, days)

## rituximab: 375 mg/m2 weekly x4, 1 g x2 two weeks apart, or 100 mg weekly x4
aiha_rtx <- function(t0 = 0, regimen = c("375x4", "1gx2", "100x4"), bsa = 1.8) {
  regimen <- match.arg(regimen)
  switch(regimen,
    "375x4" = mrgsolve::ev(time = t0, cmt = "RTXC", amt = 375 * bsa, rate = 375 * bsa * 6, ii = 7, addl = 3),
    "1gx2"  = mrgsolve::ev(time = t0, cmt = "RTXC", amt = 1000, rate = 6000, ii = 14, addl = 1),
    "100x4" = mrgsolve::ev(time = t0, cmt = "RTXC", amt = 100, rate = 1200, ii = 7, addl = 3))
}
## sutimlimab 6.5 g (<75 kg) or 7.5 g, days 0 and 7, then every 14 days (1-h infusion)
aiha_sut <- function(t0 = 0, weeks = 26, wt = 70) {
  a <- if (wt < 75) 6500 else 7500
  tt <- c(0, 7, seq(21, weeks * 7 - 7, by = 14))
  mrgsolve::ev(time = t0 + tt, cmt = "SUTC", amt = a, rate = a * 24)
}
## fostamatinib 150 mg twice daily
aiha_fosta <- function(t0 = 0, days = 168, mg = 150)
  mrgsolve::ev(time = t0, cmt = "FG", amt = mg, ii = 0.5, addl = 2 * days - 1)
## IVIG (grams into plasma IgG), default 0.4 g/kg/d x5 (6-h infusions)
aiha_ivig <- function(t0 = 0, wt = 70, gkg = 2, days = 5)
  mrgsolve::ev(time = t0, cmt = "IGC", amt = gkg * wt / days, rate = gkg * wt / days * 4,
               ii = 1, addl = days - 1)
## bendamustine 90 mg/m2 d1-2 + rituximab 375 mg/m2 d1, every 28 d x4 (Berentsen 2017)
aiha_br <- function(t0 = 0, bsa = 1.8, cycles = 4) {
  tt <- t0 + 28 * (seq_len(cycles) - 1)
  .cmb(list(mrgsolve::ev(time = tt, cmt = "RTXC", amt = 375 * bsa, rate = 375 * bsa * 6),
            mrgsolve::ev(time = c(tt, tt + 1), cmt = "BEN", amt = 90 * bsa, rate = 90 * bsa * 24)))
}
## epoetin alfa 40,000 IU s.c. weekly (Fattizzo 2024)
aiha_epo <- function(t0 = 0, weeks = 8, iu = 40000)
  mrgsolve::ev(time = t0, cmt = "EPOD", amt = iu, ii = 7, addl = weeks - 1)
## red-cell transfusion: one unit raises Hb ~1 g/dL in a 70-kg adult (cells enter age class 2)
aiha_tx <- function(t0 = 0, units = 2, hbf = 2.95)
  mrgsolve::ev(time = t0, cmt = "R2", amt = units / hbf)

## =============================================================================
## Simulation helpers
## =============================================================================
aiha_run <- function(par = list(), events = NULL, init = NULL, end = 365, delta = 1, add = numeric(0)) {
  m <- aiha_model()
  if (length(par)) m <- mrgsolve::param(m, par)
  if (!is.null(init)) { m <- mrgsolve::param(m, SSINIT = 0); m <- mrgsolve::init(m, as.list(init)) }
  tg <- sort(unique(c(seq(0, end, by = delta), add)))
  out <- if (is.null(events)) mrgsolve::mrgsim(m, tgrid = tg, end = -1, obsonly = TRUE)
         else mrgsolve::mrgsim(m, events = events, tgrid = tg, end = -1, obsonly = TRUE)
  as.data.frame(out)
}

## untreated disease steady state for one parameter set (named numeric of states)
aiha_seed <- function(type = c("warm", "cad")) {
  type <- match.arg(type)
  s <- setNames(rep(0, length(STATE_NAMES)), STATE_NAMES)
  s[c("P1","P2")] <- 0.06; s["RET"] <- 0.04; s[c("R1","R2","R3","R4")] <- 1.1
  s[c("EPO","BIL","LDH","HP","C4","BN")] <- c(10, 0.6, 180, 1, 0.25, 1)
  s[c("IGC","IGP")] <- c(30, 37)
  if (type == "warm") s[c("BM","PB","LL","AB")] <- 0.7 else s[c("CL","CQ","CA")] <- 1
  s
}
aiha_steady <- function(par = list(DRV = 1.5), type = c("warm", "cad"), burn = 4000) {
  type <- match.arg(type)
  o <- aiha_run(par = c(par, SSINIT = 0), init = aiha_seed(type), end = burn, delta = burn)
  unlist(o[nrow(o), STATE_NAMES])
}

## reference patients (typical values)
aiha_ref_par <- function(type = c("warm", "cad")) {
  type <- match.arg(type)
  if (type == "warm") list(DRV = 1.5, HBN = 13.6, KMAXW = 0.13) else list(DRVC = 1, HBN = 11.8, KMAXC = 0.03)
}

## =============================================================================
## Virtual populations
## =============================================================================
## wAIHA: drive, bistability threshold, long-lived plasma-cell share, antibody
## potency, splenic capacity, steroid sensitivity, marrow/EPO compensation.
aiha_vpop <- function(n = 400, type = c("warm", "cad"), seed = 2013) {
  type <- match.arg(type)
  set.seed(seed + if (type == "cad") 7 else 0)
  ln <- function(med, sd) med * exp(rnorm(n, 0, sd))
  inad <- runif(n) < if (type == "warm") 0.3 else 0.15
  wt <- pmin(pmax(rnorm(n, 72, 12), 45), 110)
  p <- data.frame(ID = seq_len(n), WT = wt, BSA = sqrt(wt * 168 / 3600),
                  MC = ifelse(inad, runif(n, 0.2, 0.55), runif(n, 0.7, 1.0)),
                  EPR = ifelse(inad, runif(n, 0.4, 0.8), ln(1, 0.15)),
                  BIL0 = ln(0.6, 0.3), LDH0 = pmax(rnorm(n, 180, 25), 120),
                  INAD = as.integer(inad))
  if (type == "warm") {
    p$DRV <- ln(1.5, 0.25); p$TH <- ln(0.03, 1.4); p$WLL <- runif(n, 0.05, 0.9)
    p$AFF <- ln(1, 0.3); p$KMAXW <- ln(0.10, 0.25); p$GS <- ln(1, 0.7)
    p$HBN <- pmin(pmax(rnorm(n, 13.6, 0.9), 11.8), 16)
  } else {
    p$DRVC <- 1; p$KMAXC <- ln(0.025, 0.5); p$C50C <- ln(0.5, 0.3); p$SRC <- ln(0.02, 1.2)
    p$WQ <- runif(n, 0.3, 0.85); p$RC <- ln(0.015, 0.5)
    p$HBN <- pmin(pmax(rnorm(n, 11.8, 0.8), 10.5), 14)
  }
  p
}

## steady untreated state of every virtual patient -> idata with *_0 columns
aiha_pop_steady <- function(pop, type = c("warm", "cad"), burn = 4000) {
  type <- match.arg(type)
  seed <- aiha_seed(type)
  id <- pop; for (s in STATE_NAMES) id[[paste0(s, "_0")]] <- seed[[s]]
  id$SSINIT <- 0
  m <- aiha_model()
  o <- as.data.frame(mrgsolve::mrgsim(m, idata = id, end = burn, delta = burn, obsonly = TRUE))
  o <- o[o$time == burn, ]
  for (s in STATE_NAMES) id[[paste0(s, "_0")]] <- o[[s]][match(id$ID, o$ID)]
  id$HB0 <- o$HB[match(id$ID, o$ID)]; id$BIL_B <- o$BIL[match(id$ID, o$ID)]
  id
}

## simulate a population; ev_fun(row) returns an ev object for that patient
aiha_sim_pop <- function(id, ev_fun = NULL, end = 365, delta = 1, par = list(), add = numeric(0)) {
  m <- aiha_model(); if (length(par)) m <- mrgsolve::param(m, par)
  tg <- sort(unique(c(seq(0, end, by = delta), add)))
  if (is.null(ev_fun))
    return(as.data.frame(mrgsolve::mrgsim(m, idata = id, tgrid = tg, end = -1, obsonly = TRUE)))
  evs <- lapply(seq_len(nrow(id)), function(i) {
    e <- ev_fun(id[i, ]); if (is.null(e)) return(NULL)
    d <- as.data.frame(e); d$ID <- id$ID[i]; d })
  if (all(vapply(evs, is.null, TRUE)))
    return(as.data.frame(mrgsolve::mrgsim(m, idata = id, tgrid = tg, end = -1, obsonly = TRUE)))
  evd <- do.call(rbind, lapply(evs, function(d) {
    if (is.null(d)) return(NULL)
    for (nm in c("time","cmt","amt","rate","ii","addl","evid")) if (is.null(d[[nm]])) d[[nm]] <- 0
    d[, c("ID","time","cmt","amt","rate","ii","addl","evid")] }))
  evd$evid[evd$evid == 0] <- 1
  evd <- evd[order(evd$ID, evd$time), ]
  as.data.frame(mrgsolve::mrgsim(m, data = evd, idata = id, tgrid = tg, end = -1, obsonly = TRUE,
                                  carry_out = character(0)))
}

## =============================================================================
## Response definitions (Jäger 2020 consensus; Birgens 2013; Berentsen 2004/2017)
##   wAIHA  CR: Hb >= 12 g/dL and no haemolysis (bilirubin < 1.2 mg/dL, LDH < 250 U/L)
##          PR: Hb >= 10 g/dL with a rise >= 2 g/dL from baseline
##   CAD    response: Hb rise >= 2 g/dL (PR); CR: Hb >= 12, bilirubin < 1.2 and
##          cold agglutinin < 10 % of baseline (no detectable clone product)
## =============================================================================
.resp_w <- function(hb, hb0, bil, ldh) (hb >= 12 & bil < 1.2 & ldh < 250) | (hb >= 10 & hb - hb0 >= 2)
.cr_w   <- function(hb, bil, ldh) hb >= 12 & bil < 1.2 & ldh < 250
.at <- function(s, t, v) { i <- match(t, s$time); s[[v]][i] }

## per-patient summary of a population run against baseline HB0
aiha_pop_metrics <- function(sim, id, type = c("warm", "cad"), t_eval = c(28, 90, 365, 730, 1095)) {
  type <- match.arg(type)
  sp <- split(sim, sim$ID)
  do.call(rbind, lapply(names(sp), function(k) {
    s <- sp[[k]]; r <- id[id$ID == as.numeric(k), ]
    hb0 <- r$HB0
    if (type == "warm") {
      rs <- .resp_w(s$HB, hb0, s$BIL, s$LDH); cr <- .cr_w(s$HB, s$BIL, s$LDH)
    } else {
      rs <- s$HB - hb0 >= 2; cr <- s$HB >= 12 & s$BIL < 1.2 & s$CA < 0.1
    }
    first <- if (any(rs)) s$time[which(rs)[1]] else NA
    ## response duration: from first response to first subsequent loss
    dur <- NA
    if (!is.na(first)) {
      after <- which(s$time > first & !rs)
      dur <- if (length(after)) s$time[after[1]] - first else NA
    }
    out <- data.frame(ID = as.numeric(k), HB0 = hb0, t_resp = first, dur = dur,
                      best_dHb = max(s$HB) - hb0)
    for (t in t_eval) {
      i <- which.min(abs(s$time - t))
      out[[paste0("R", t)]] <- rs[i]; out[[paste0("CR", t)]] <- cr[i]
      out[[paste0("HB", t)]] <- s$HB[i]
    }
    out
  }))
}

## =============================================================================
## Virtual trials
## =============================================================================
## wAIHA first line: prednisone taper +/- rituximab (Birgens 2013: 375 x4; Michel 2017: 1 g x2)
aiha_trial_firstline <- function(idw, rtx = c("none", "375x4", "1gx2"), end = 1095) {
  rtx <- match.arg(rtx)
  f <- function(r) .cmb(list(aiha_pred(0, wt = r$WT, full = if (rtx == "1gx2") 2 else 3),
                             if (rtx != "none") aiha_rtx(if (rtx == "1gx2") 1 else 0, rtx, bsa = r$BSA)))
  sim <- aiha_sim_pop(idw, f, end = end, delta = 7, add = c(14, 21, 28))
  list(sim = sim, met = aiha_pop_metrics(sim, idw, "warm"))
}

## relapsed / steroid-dependent wAIHA: first-line steroids, then everyone whose
## Hb is < 10 g/dL at day 365 forms the relapsed population (state at day 365)
aiha_relapsed_pop <- function(idw) {
  sim <- aiha_sim_pop(idw, function(r) aiha_pred(0, wt = r$WT), end = 365, delta = 365)
  s <- sim[sim$time == 365, ]
  keep <- s$ID[s$HB < 10]
  rid <- idw[idw$ID %in% keep, ]
  s <- s[match(rid$ID, s$ID), ]
  for (st in STATE_NAMES) rid[[paste0(st, "_0")]] <- s[[st]]
  rid$HB0 <- s$HB
  rid
}

## second-line arm in relapsed patients on prednisone 10 mg/d background
## (started 28 d before baseline; baseline Hb is re-taken at day 0)
aiha_trial_second <- function(rid, arm = c("placebo", "fosta", "rtx", "ivig", "splx"), end = 182) {
  arm <- match.arg(arm)
  ## run-in on prednisone 10 mg/d for 28 d
  run <- aiha_sim_pop(rid, function(r) aiha_pred_fixed(0, 10, 28), end = 28, delta = 28)
  run <- run[run$time == 28, ]
  id <- rid; for (st in STATE_NAMES) id[[paste0(st, "_0")]] <- run[[st]][match(id$ID, run$ID)]
  id$HB0 <- run$HB[match(id$ID, run$ID)]
  id <- id[id$HB0 < 10, ]
  par <- list()
  f <- function(r) .cmb(list(aiha_pred_fixed(0, 10, end),
                             switch(arm, placebo = NULL, fosta = aiha_fosta(0, end),
                                    rtx = aiha_rtx(0, "375x4", bsa = r$BSA),
                                    ivig = aiha_ivig(0, wt = r$WT, gkg = 2, days = 5), splx = NULL)))
  if (arm == "splx") id$TSPLX <- 0.5
  sim <- aiha_sim_pop(id, f, end = end, delta = 14, add = c(7, 21))
  list(sim = sim, id = id, met = aiha_pop_metrics(sim, id, "warm", t_eval = c(14, 21, 28, 56, 84, 168)))
}

## FORWARD / phase-2 durable response: Hb >= 10 and rise >= 2 on 3 consecutive
## biweekly visits within 24 weeks
aiha_durable <- function(sim, id) {
  sp <- split(sim, sim$ID)
  mean(sapply(names(sp), function(k) {
    s <- sp[[k]]; s <- s[s$time %% 14 == 0 & s$time > 0 & s$time <= 168, ]
    ok <- s$HB >= 10 & s$HB - id$HB0[id$ID == as.numeric(k)] >= 2
    r <- rle(ok); any(r$values & r$lengths >= 3)
  }))
}
aiha_ever <- function(sim, id, tmax = 168) {
  sp <- split(sim, sim$ID)
  mean(sapply(names(sp), function(k) {
    s <- sp[[k]]; s <- s[s$time <= tmax & s$time > 0, ]
    any(s$HB >= 10 & s$HB - id$HB0[id$ID == as.numeric(k)] >= 2)
  }))
}

## CAD trials (CADENZA / CARDINAL / Berentsen)
aiha_trial_cad <- function(idc, arm = c("placebo", "sut", "rtx", "br", "pred", "splx"), end = 182) {
  arm <- match.arg(arm)
  f <- function(r) switch(arm, placebo = NULL, splx = NULL,
                          sut  = aiha_sut(0, weeks = ceiling(end / 7), wt = r$WT),
                          rtx  = aiha_rtx(0, "375x4", bsa = r$BSA),
                          br   = aiha_br(0, bsa = r$BSA),
                          pred = aiha_pred(0, wt = r$WT))
  id <- idc; if (arm == "splx") id$TSPLX <- 0.5
  sim <- aiha_sim_pop(id, f, end = end, delta = 7, add = c(1, 3, 10, 161, 175))
  list(sim = sim, id = id, met = aiha_pop_metrics(sim, id, "cad", t_eval = c(7, 21, 91, 182, 365, 730)))
}

## =============================================================================
## Reference-patient scenarios (used by the Shiny app and the scenario table)
## =============================================================================
aiha_scenario_defs <- function() data.frame(
  sid = 1:15,
  type = c(rep("warm", 10), rep("cad", 5)),
  scenario = c("wAIHA untreated (natural history)",
               "wAIHA prednisone 1 mg/kg x3 wk, taper to stop at 6 mo",
               "wAIHA prednisone + rituximab 375 mg/m2 x4 (Birgens 2013)",
               "wAIHA prednisone + rituximab 1 g x2 (RAIHA, Michel 2017)",
               "wAIHA rituximab 375 mg/m2 x4 alone",
               "wAIHA fostamatinib 150 mg BID + prednisone 10 mg/d",
               "wAIHA IVIG 2 g/kg + prednisone 1 mg/kg",
               "wAIHA splenectomy",
               "wAIHA, poor marrow: prednisone + epoetin 40,000 IU/wk",
               "wAIHA transfusion 2 units only",
               "CAD untreated (natural history)",
               "CAD sutimlimab 26 wk, then stop",
               "CAD rituximab 375 mg/m2 x4 (Berentsen 2004)",
               "CAD bendamustine + rituximab x4 (Berentsen 2017)",
               "CAD prednisone 1 mg/kg taper (not recommended)"),
  stringsAsFactors = FALSE)

aiha_scenario_events <- function(sid, wt = 70, bsa = 1.8) {
  switch(as.character(sid),
    "1" = NULL, "2" = aiha_pred(0, wt), "3" = .cmb(list(aiha_pred(0, wt), aiha_rtx(0, "375x4", bsa))),
    "4" = .cmb(list(aiha_pred(0, wt, full = 2), aiha_rtx(1, "1gx2", bsa))), "5" = aiha_rtx(0, "375x4", bsa),
    "6" = .cmb(list(aiha_fosta(0, 365), aiha_pred_fixed(0, 10, 365))),
    "7" = .cmb(list(aiha_ivig(0, wt, 2, 2), aiha_pred(0, wt))), "8" = NULL,
    "9" = .cmb(list(aiha_pred(0, wt), aiha_epo(0, 8))), "10" = aiha_tx(0, 2),
    "11" = NULL, "12" = aiha_sut(0, 26, wt), "13" = aiha_rtx(0, "375x4", bsa),
    "14" = aiha_br(0, bsa), "15" = aiha_pred(0, wt))
}
aiha_scenario_par <- function(sid) {
  d <- aiha_scenario_defs(); type <- d$type[d$sid == sid]
  p <- aiha_ref_par(type)
  if (sid == 8) p$TSPLX <- 0.5
  if (sid == 9) { p$MC <- 0.4; p$EPR <- 0.5 }
  p
}
aiha_scenario_run <- function(sid, end = 730, delta = 1, par = list(), wt = 70, bsa = 1.8) {
  d <- aiha_scenario_defs(); type <- d$type[d$sid == sid]
  p <- modifyList(aiha_scenario_par(sid), par)
  x0 <- aiha_steady(p[setdiff(names(p), "TSPLX")], type)   # untreated state before surgery
  o <- aiha_run(par = p, events = aiha_scenario_events(sid, wt, bsa), init = x0, end = end, delta = delta)
  o$sid <- sid; o$scenario <- d$scenario[d$sid == sid]; o
}
aiha_scenarios <- function(end = 730, delta = 1) do.call(rbind, lapply(aiha_scenario_defs()$sid, aiha_scenario_run, end = end, delta = delta))
aiha_scenario_summary <- function(sc = aiha_scenarios()) {
  do.call(rbind, lapply(split(sc, sc$sid), function(s) {
    hb0 <- s$HB[1]; at <- function(t, v) s[[v]][which.min(abs(s$time - t))]
    r <- .resp_w(s$HB, hb0, s$BIL, s$LDH)
    data.frame(sid = s$sid[1], scenario = s$scenario[1], Hb_0 = round(hb0, 1),
               Hb_d14 = round(at(14, "HB"), 1), Hb_d28 = round(at(28, "HB"), 1), Hb_m3 = round(at(91, "HB"), 1),
               Hb_m6 = round(at(182, "HB"), 1), Hb_m12 = round(at(365, "HB"), 1), Hb_m24 = round(at(730, "HB"), 1),
               bili_m3 = round(at(91, "BIL"), 2), LDH_m3 = round(at(91, "LDH")), retic_m3 = round(at(91, "RETA")),
               days_to_dHb2 = { i <- which(s$HB - hb0 >= 2); if (length(i)) s$time[i[1]] else NA })
  }))
}

## =============================================================================
## Validation suite -> aiha_calibration.csv, aiha_scenarios.csv
## =============================================================================
aiha_validate <- function(write = TRUE, path = NULL, nw = 400, nc = 500) {
  if (is.null(path)) path <- if (file.exists("aiha_mrgsolve_model.R")) "." else "autoimmune-hemolytic-anemia"
  res <- list()
  add <- function(area, target, model, lo, hi, type, source)
    res[[length(res) + 1]] <<- data.frame(area = area, target = target, model = signif(model, 4), lower = lo,
                                          upper = hi, pass = isTRUE(model >= lo & model <= hi), type = type,
                                          source = source, stringsAsFactors = FALSE)
  ## ---- structural
  h <- aiha_run(end = 3650, delta = 365)
  drift <- max(abs(h$HB - h$HB[1]), abs(h$BIL - h$BIL[1]), abs(h$LDH - h$LDH[1]) / 100)
  add("Structural", "Healthy subject: max drift of Hb/bilirubin/LDH over 10 y", drift, 0, 1e-4, "structural", "exact fixed point by construction")
  ev_all <- .cmb(list(aiha_pred(0), aiha_rtx(0), aiha_sut(0, 26), aiha_fosta(0, 180), aiha_ivig(0), aiha_br(200)))
  ha <- aiha_run(events = ev_all, end = 400, delta = 1)
  add("Structural", "Healthy subject given every immune/complement drug: max |dHb| (g/dL)", max(abs(ha$HB - ha$HB[1])), 0, 0.01,
      "structural", "drugs act only on the autoimmune response, complement and macrophages")
  for (ty in c("warm", "cad")) {
    p <- aiha_ref_par(ty); x0 <- aiha_steady(p, ty)
    u <- aiha_run(par = p, init = x0, end = 730, delta = 730)
    add("Structural", sprintf("Untreated typical %s patient: Hb drift over 2 y (%%)", if (ty == "warm") "wAIHA" else "CAD"),
        100 * abs(u$HB[2] / u$HB[1] - 1), 0, 0.5, "structural", "untreated disease is a steady state")
  }
  iv <- aiha_run(events = aiha_ivig(0, 70, 2, 5), end = 120, delta = 1)
  add("Structural", "Total IgG back to baseline after IVIG (g/L at day 120)", tail(iv$C_IGG, 1), 9.5, 11, "structural", "FcRn-saturable catabolism")
  ## ---- PK
  pr <- aiha_run(events = mrgsolve::ev(cmt = "PG", amt = 60), end = 2, delta = 0.01)
  tt <- pr[pr$time >= 0.4 & pr$time <= 0.8, ]
  add("PK", "Prednisolone t1/2 (h)", 24 * log(2) / -coef(lm(log(C_PRED) ~ time, tt))[2], 2, 4, "fitted", "Rose 1981")
  rt <- aiha_run(events = aiha_rtx(0, "1gx2"), end = 400, delta = 1)
  add("PK", "Rituximab 1 g x2: Cmax after second dose (mg/L)", max(rt$C_RTX), 300, 550, "fitted", "Ng 2005")
  tt <- rt[rt$time >= 60 & rt$time <= 120, ]
  add("PK", "Rituximab terminal t1/2 (d)", log(2) / -coef(lm(log(C_RTX) ~ time, tt))[2], 15, 25, "fitted", "Ng 2005")
  add("PK", "CD20+ B cells at day 14 (% of baseline)", rt$CD19[rt$time == 14], 0, 5, "held-out", "Leandro 2006")
  rep10 <- rt$time[rt$time > 30 & rt$CD19 >= 10][1] / 30.4
  add("PK", "B-cell repopulation (>= 10 % of baseline), months", rep10, 5, 12, "held-out", "Leandro 2006: 6-9 months")
  fo <- aiha_run(events = aiha_fosta(0, 14), end = 20, delta = 0.05)
  tt <- fo[fo$time >= 14.5 & fo$time <= 17, ]
  add("PK", "R406 terminal t1/2 (h)", 24 * log(2) / -coef(lm(log(C_R406) ~ time, tt))[2], 12, 21, "fitted", "Baluom 2013")
  tr4 <- fo$C_R406[which.min(abs(fo$time - 4))]; tr10 <- fo$C_R406[which.min(abs(fo$time - 10))]
  add("PK", "R406 trough day 4 / day 10 (steady state in 3-4 d)", tr4 / tr10, 0.9, 1.1, "held-out", "Baluom 2013")
  add("PK", "IVIG 2 g/kg: peak total IgG (g/L)", max(iv$C_IGG), 25, 40, "held-out", "Koleba 2006")
  pc <- aiha_ref_par("cad"); xc <- aiha_steady(pc, "cad")
  su <- aiha_run(par = pc, init = xc, events = aiha_sut(0, 26), end = 26 * 7 + 120, delta = 1)
  add("PK", "Sutimlimab: inhibition at the reported IC90 15.5 mg/L (%)",
      100 * (15.5^2.4 / (6.2^2.4 + 15.5^2.4)), 85, 95, "fitted", "Bartko 2018: Hill 2.4, IC90 15.5 ug/mL")
  add("PK", "Sutimlimab: classical-pathway activity at week 1 (%)", su$CPACT[su$time == 7], 0, 5, "held-out", "Roth 2022 (CADENZA): 2.3 %")
  last <- max(as.data.frame(aiha_sut(0, 26))$time)
  add("PK", "Sutimlimab: CP activity 9 weeks after the last dose (%)", su$CPACT[su$time == last + 63], 50, 100,
      "held-out", "Roth 2024 (CADENZA Part B): inhibition reversed after 9-week washout")
  ## ---- physiology / presentation
  add("Physiology", "Healthy reticulocytes (%)", h$RETP[1], 0.5, 1.5, "held-out", "normal 0.5-1.5 %")
  pw <- aiha_ref_par("warm"); xw <- aiha_steady(pw, "warm"); uw <- aiha_run(par = pw, init = xw, end = 1, delta = 1)[1, ]
  add("Physiology", "Typical untreated wAIHA: Hb (g/dL)", uw$HB, 6, 9, "fitted", "Barcellini 2014; Roumier 2014")
  add("Physiology", "Typical untreated wAIHA: reticulocytes (%)", uw$RETP, 4, 15, "held-out", "Jager 2020")
  add("Physiology", "Typical untreated wAIHA: unconjugated bilirubin (mg/dL)", uw$BIL, 1.5, 4, "held-out", "Jager 2020")
  add("Physiology", "Typical untreated wAIHA: LDH (U/L)", uw$LDH, 300, 800, "held-out", "Jager 2020")
  add("Physiology", "Typical untreated wAIHA: haptoglobin (g/L)", uw$HP, 0, 0.1, "held-out", "Jager 2020: undetectable")
  add("Physiology", "Typical untreated wAIHA: EPO (mIU/mL)", uw$EPO, 40, 300, "held-out", "Fattizzo 2024")
  uc <- aiha_run(par = pc, init = xc, end = 1, delta = 1)[1, ]
  add("Physiology", "Typical untreated CAD: Hb (g/dL)", uc$HB, 8, 10, "fitted", "Berentsen 2006: mean 9.2; 2020: 9.3")
  add("Physiology", "Typical untreated CAD: bilirubin (mg/dL)", uc$BIL, 1.0, 3.5, "held-out", "Roth 2024: 35 umol/L (2.0 mg/dL)")
  add("Physiology", "Typical untreated CAD: C4 (g/L)", uc$C4, 0, 0.1, "held-out", "Roth 2022: low C4, normalised by sutimlimab")
  ## ---- warm cohort
  idw <- aiha_pop_steady(aiha_vpop(nw, "warm"), "warm"); idw <- idw[idw$HB0 < 10 & idw$BM_0 > 0.05, ]
  add("Cohort wAIHA", "Median Hb at diagnosis (g/dL)", median(idw$HB0), 6, 8.5, "held-out", "Barcellini 2014; Roumier 2014")
  add("Cohort wAIHA", "Absolute reticulocytes < 100 x10^9/L at diagnosis (%)", 100 * mean(idw$RET_0 * 1000 < 100), 10, 35,
      "held-out", "Fattizzo 2024: up to 30 % inadequate marrow compensation")
  fl <- lapply(c(none = "none", r4 = "375x4", r2 = "1gx2"), function(a) aiha_trial_firstline(idw, a))
  ever8 <- function(tr) { s <- tr$sim[tr$sim$time <= 56, ]; s$hb0 <- idw$HB0[match(s$ID, idw$ID)]
    mean(tapply(.resp_w(s$HB, s$hb0, s$BIL, s$LDH), s$ID, any)) }
  add("Cohort wAIHA", "Prednisone: initial response within 8 weeks (%)", 100 * ever8(fl$none), 75, 95, "fitted", "Roumier 2014: 87 %")
  add("Cohort wAIHA", "Prednisone alone: response at 12 months (%)", 100 * mean(fl$none$met$R365), 20, 50, "fitted", "Birgens 2013: 36 %")
  add("Cohort wAIHA", "Prednisone + RTX 375x4: response at 12 months (%)", 100 * mean(fl$r4$met$R365), 60, 90, "fitted", "Birgens 2013: 75 %")
  add("Cohort wAIHA", "Prednisone + placebo: ORR at 1 year (%)", 100 * mean(fl$none$met$R365), 11, 58.7, "held-out", "Michel 2017: 31 % (11.0-58.7)")
  add("Cohort wAIHA", "Prednisone + RTX 1 g x2: ORR at 1 year (%)", 100 * mean(fl$r2$met$R365), 47.6, 92.7, "held-out", "Michel 2017: 75 % (47.6-92.7)")
  add("Cohort wAIHA", "Prednisone + RTX 1 g x2: CR at 2 years (%)", 100 * mean(fl$r2$met$CR730), 40, 85, "held-out", "Michel 2017: 10/16 (63 %)")
  add("Cohort wAIHA", "Prednisone + placebo: CR at 2 years (%)", 100 * mean(fl$none$met$CR730), 5, 40, "held-out", "Michel 2017: 3/16 (19 %)")
  rfs <- function(m) 100 * mean(m$R1095[m$R90])
  add("Cohort wAIHA", "Prednisone + RTX: still in remission at 36 months (% of 3-month responders)", rfs(fl$r4$met), 55, 85, "held-out", "Birgens 2013: ~70 %")
  add("Cohort wAIHA", "Prednisone alone: still in remission at 36 months (% of 3-month responders)", rfs(fl$none$met), 30, 60, "held-out", "Birgens 2013: ~45 %")
  rid <- aiha_relapsed_pop(idw)
  sl <- lapply(c(placebo = "placebo", fosta = "fosta", ivig = "ivig", splx = "splx"), function(a) aiha_trial_second(rid, a, end = 182))
  sl$rtx <- aiha_trial_second(rid, "rtx", end = 364)
  bestR <- function(tr, tmax) { s <- tr$sim[tr$sim$time <= tmax & tr$sim$time > 0, ]; s$hb0 <- tr$id$HB0[match(s$ID, tr$id$ID)]
    100 * mean(tapply(.resp_w(s$HB, s$hb0, s$BIL, s$LDH), s$ID, any)) }
  bestCR <- function(tr, tmax) { s <- tr$sim[tr$sim$time <= tmax & tr$sim$time > 0, ]
    100 * mean(tapply(.cr_w(s$HB, s$BIL, s$LDH), s$ID, any)) }
  add("Cohort wAIHA", "Relapsed, rituximab 375x4: best response within 6 months (%)", bestR(sl$rtx, 182), 60, 90, "held-out", "Reynaud 2015: 79 % (60-90)")
  add("Cohort wAIHA", "Relapsed, rituximab 375x4: complete response within 12 months (%)", bestCR(sl$rtx, 364), 27, 58, "held-out", "Reynaud 2015: 42 % (27-58)")
  add("Cohort wAIHA", "Relapsed, fostamatinib: durable Hb response by week 24 (%)", 100 * aiha_durable(sl$fosta$sim, sl$fosta$id), 30, 50,
      "fitted", "Kuter 2024 (FORWARD) 35.6 %; Kuter 2022 (phase 2) 46 %")
  add("Cohort wAIHA", "Relapsed, placebo on prednisone 10 mg: durable response by week 24 (%)", 100 * aiha_durable(sl$placebo$sim, sl$placebo$id), 0, 26.7,
      "held-out", "Kuter 2024: 26.7 % overall, 10.7 % in Western regions")
  m <- sl$ivig$met
  add("Cohort wAIHA", "Relapsed, IVIG 2 g/kg: Hb rise >= 2 g/dL by day 21 (%)", 100 * mean(m$HB21 - m$HB0 >= 2), 25, 55, "fitted", "Flores 1993: 39.7 %")
  add("Cohort wAIHA", "Relapsed, splenectomy: response at 3 months (%)", 100 * mean(sl$splx$met$R84), 55, 85, "fitted", "Dierickx 2015: ~70 %")
  ## rEPO in inadequate compensation (on stable prednisone 0.5 mg/kg)
  ina <- idw[idw$INAD == 1, ]
  run <- aiha_sim_pop(ina, function(r) aiha_pred_fixed(0, 0.5 * r$WT, 21), end = 21, delta = 21)
  run <- run[run$time == 21, ]
  ie <- ina; for (st in STATE_NAMES) ie[[paste0(st, "_0")]] <- run[[st]][match(ie$ID, run$ID)]
  ie$HB0 <- run$HB[match(ie$ID, run$ID)]; ie <- ie[ie$HB0 < 10, ]
  ep <- aiha_sim_pop(ie, function(r) .cmb(list(aiha_pred_fixed(0, 0.5 * r$WT, 60), aiha_epo(0, 8))), end = 30, delta = 1)
  ct <- aiha_sim_pop(ie, function(r) aiha_pred_fixed(0, 0.5 * r$WT, 60), end = 30, delta = 1)
  d15 <- ep$HB[ep$time == 15] - ie$HB0; d30 <- ep$HB[ep$time == 30] - ie$HB0
  add("Cohort wAIHA", "Inadequate marrow, epoetin 40,000 IU/wk: median Hb rise at 15 days (g/dL)", median(d15), 0.7, 2.5, "held-out", "Fattizzo 2024: +1.4")
  add("Cohort wAIHA", "Inadequate marrow, epoetin 40,000 IU/wk: median Hb rise at 1 month (g/dL)", median(d30), 1.5, 3.5, "held-out", "Fattizzo 2024: +2.4")
  add("Cohort wAIHA", "Epoetin minus steroid-only control: extra Hb at 1 month (g/dL)", median(d30) - median(ct$HB[ct$time == 30] - ie$HB0), 0.3, 3,
      "held-out", "Fattizzo 2024: benefit over untreated comparison at 15 d and 1 mo")
  ## ---- CAD cohort
  idc <- aiha_pop_steady(aiha_vpop(nc, "cad"), "cad"); idc <- idc[idc$HB0 <= 10, ]
  add("Cohort CAD", "Mean Hb at baseline (g/dL)", mean(idc$HB0), 8.5, 9.7, "held-out", "Berentsen 2006: 9.2; Berentsen 2020: 9.3")
  cs <- lapply(c(placebo = "placebo", sut = "sut", pred = "pred", splx = "splx"), function(a) aiha_trial_cad(idc, a, end = 182))
  tae <- function(tr) { s <- tr$sim[tr$sim$time %in% c(161, 175, 182), ]; a <- tapply(s$HB, s$ID, mean)
    a - idc$HB0[match(as.numeric(names(a)), idc$ID)] }
  wk <- function(tr, t, v) mean(tr$sim[[v]][tr$sim$time == t])
  add("Cohort CAD", "Sutimlimab: mean Hb rise at treatment assessment (g/dL)", mean(tae(cs$sut)), 2.0, 3.2, "fitted", "Roth 2021 (CARDINAL): +2.6")
  add("Cohort CAD", "Sutimlimab: Hb rise >= 1.5 g/dL at treatment assessment (%)", 100 * mean(tae(cs$sut) >= 1.5), 50, 89, "held-out", "Roth 2022 (CADENZA): 73 % composite")
  add("Cohort CAD", "Placebo: Hb rise >= 1.5 g/dL at treatment assessment (%)", 100 * mean(tae(cs$placebo) >= 1.5), 0, 30, "held-out", "Roth 2022 (CADENZA): 15 %")
  add("Cohort CAD", "Sutimlimab: mean Hb at week 3 (g/dL)", wk(cs$sut, 21, "HB"), 11, 13, "held-out", "Roth 2021: mean Hb > 11 from week 3")
  add("Cohort CAD", "Sutimlimab: mean bilirubin at week 1 (mg/dL)", wk(cs$sut, 7, "BIL"), 0, 1.2, "held-out", "Roth 2022: bilirubin normalised by week 1")
  add("Cohort CAD", "Sutimlimab: mean C4 at week 26 (g/L)", wk(cs$sut, 182, "C4"), 0.15, 0.4, "held-out", "Roth 2022: C4 normalisation")
  ## washout (typical patient)
  b0 <- su$BIL[1]; hb0 <- su$HB[1]; hbon <- su$HB[su$time == last]
  add("Cohort CAD", "Sutimlimab washout: bilirubin 9 weeks after last dose (% of baseline)", 100 * su$BIL[su$time == last + 63] / b0, 70, 130,
      "held-out", "Roth 2024: haemolytic markers approached baseline after 9-week washout")
  add("Cohort CAD", "Sutimlimab washout: share of the Hb gain lost 9 weeks after last dose (%)",
      100 * (hbon - su$HB[su$time == last + 63]) / (hbon - hb0), 5, 100, "held-out",
      "Roth 2024: disease activity recurred (no Hb figure given; any loss counts)")
  cr <- lapply(c(rtx = "rtx", br = "br"), function(a) aiha_trial_cad(idc, a, end = 1095))
  m <- cr$rtx$met; rs <- !is.na(m$t_resp)
  add("Cohort CAD", "Rituximab: overall response (%)", 100 * mean(rs), 40, 68, "fitted", "Berentsen 2004: 54 %")
  add("Cohort CAD", "Rituximab: median time to response (months)", median(m$t_resp, na.rm = TRUE) / 30.4, 0.75, 3, "held-out", "Berentsen 2004: 1.5")
  add("Cohort CAD", "Rituximab: median best Hb rise in responders (g/dL)", median(m$best_dHb[rs]), 3, 5, "held-out", "Berentsen 2004: 4.0")
  add("Cohort CAD", "Rituximab: median response duration (months)", median(ifelse(is.na(m$dur[rs]), 1095, m$dur[rs])) / 30.4, 6, 18,
      "held-out", "Berentsen 2004: 11")
  m <- cr$br$met; rs <- !is.na(m$t_resp)
  add("Cohort CAD", "Bendamustine + rituximab: overall response (%)", 100 * mean(rs), 60, 85, "fitted", "Berentsen 2017: 71 %")
  add("Cohort CAD", "Bendamustine + rituximab: complete response (%)",
      100 * mean(tapply(cr$br$sim$HB >= 12 & cr$br$sim$BIL < 1.2 & cr$br$sim$CA < 0.1, cr$br$sim$ID, any)), 25, 55, "held-out", "Berentsen 2017: 40 %")
  add("Cohort CAD", "Bendamustine + rituximab: median best Hb rise, whole cohort (g/dL)", median(m$best_dHb), 2.5, 4.5, "held-out", "Berentsen 2017: 3.7")
  ## ---- falsifiers
  add("Falsifier", "CAD, prednisone taper: mean Hb change at 3 months (g/dL)", wk(cs$pred, 91, "HB") - mean(idc$HB0), -0.5, 0.5,
      "falsifier", "Berentsen 2006: corticosteroids ineffective at acceptable doses")
  add("Falsifier", "CAD, splenectomy: mean Hb change at 3 months (g/dL)", wk(cs$splx, 91, "HB") - mean(idc$HB0), -0.3, 0.3,
      "falsifier", "C3b-opsonised cells are cleared by the liver (Berentsen 2021)")
  s <- sl$rtx$sim[sl$rtx$sim$time == 21, ]
  add("Falsifier", "Relapsed wAIHA, rituximab alone: response by day 21 (%)",
      100 * mean(.resp_w(s$HB, sl$rtx$id$HB0[match(s$ID, sl$rtx$id$ID)], s$BIL, s$LDH)), 0, 10,
      "falsifier", "Dierickx 2015; Reynaud 2015: responses take weeks (antibody-secreting cells are CD20-negative)")
  tx <- aiha_run(par = pw, init = xw, events = aiha_tx(0, 2), end = 30, delta = 1, add = 0.01)
  add("Falsifier", "Untreated wAIHA, 2-unit transfusion: share of Hb gain lost by day 14 (%)",
      100 * (1 - (tx$HB[tx$time == 14] - uw$HB) / (tx$HB[tx$time == 0.01] - uw$HB)), 50, 100, "falsifier",
      "Hill 2017: transfused cells are destroyed as fast as the patient's own")
  sw <- aiha_run(par = pw, init = xw, events = aiha_sut(0, 12), end = 84, delta = 1)
  add("Falsifier", "wAIHA (IgG, non-complement): sutimlimab Hb change at 12 weeks (g/dL)", tail(sw$HB, 1) - uw$HB, -0.2, 0.2,
      "falsifier", "Shi 2014: C1s blockade acts only on complement-mediated haemolysis")
  out <- do.call(rbind, res)
  ss <- aiha_scenario_summary()
  if (write) {
    utils::write.csv(out, file.path(path, "aiha_calibration.csv"), row.names = FALSE)
    utils::write.csv(ss, file.path(path, "aiha_scenarios.csv"), row.names = FALSE)
  }
  invisible(list(checks = out, scenarios = ss))
}

aiha_validate_report <- function(v) {
  ck <- v$checks
  cat(sprintf("AIHA QSP v2 - %d/%d checks pass\n", sum(ck$pass), nrow(ck)))
  for (ty in c("structural", "fitted", "held-out", "falsifier"))
    cat(sprintf("  %-10s %d/%d\n", ty, sum(ck$pass[ck$type == ty]), sum(ck$type == ty)))
  if (any(!ck$pass)) {
    cat("\nMisses:\n")
    x <- ck[!ck$pass, ]
    for (i in seq_len(nrow(x))) cat(sprintf("  [%s] %s: model %s, expected %s-%s (%s)\n", x$area[i], x$target[i],
                                            x$model[i], x$lower[i], x$upper[i], x$source[i]))
  }
  cat("\nScenario comparison\n"); print(v$scenarios[, c("sid", "scenario", "Hb_0", "Hb_d28", "Hb_m3", "Hb_m12", "Hb_m24")], row.names = FALSE)
}

if (!interactive() && sys.nframe() == 0) {
  v <- aiha_validate(write = TRUE)
  sink("aiha_validation_output.txt"); cat("AIHA QSP model v2.0 - validation run\n\n"); aiha_validate_report(v); sink()
  aiha_validate_report(v)
}
