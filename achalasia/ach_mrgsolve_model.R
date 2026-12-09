## ============================================================================
## Achalasia (식도이완불능증) QSP Model — mrgsolve
## ============================================================================
## Version 2.0 (validated rewrite, 2026-12-09). See ../validation.md and
## ach_validation_report.md for what was changed and why.
##
## Model structure (24 ODE compartments, time unit = HOURS throughout)
##   PK (10): isosorbide dinitrate SL (IDEP ICEN), nifedipine SL/PO (NDEP NCEN),
##            sildenafil PO (SDEP SCEN), tadalafil PO (TDEP TCEN),
##            intra-LES botulinum toxin A: free local toxin BONT (U) and the
##            fraction of LES cholinergic terminals with cleaved SNAP-25 (SNAP)
##   Disease (14): myenteric ganglionitis activity INFL, inhibitory (nNOS/VIP)
##            neuron fraction INH, active LES tone TONE (mmHg), procedural
##            disruption of the sphincter by dilation DIL (heals) and by
##            myotomy MYO (near-permanent), length of myotomy across the
##            spastic distal body SPCUT, fundoplication flag FUNDO,
##            retained oesophageal volume RET (mL), reversible and fixed
##            oesophageal dilatation DREV/DIRR (cm), smoothed symptom index
##            SYM (dysphagia + regurgitation + chest pain, 0-9), body weight
##            BW (kg), oesophageal acid-exposure time AET (%), vasodilator
##            adverse-effect index VASO (0-1)
##
## Core idea
##   Loss of inhibitory myenteric neurons (INH) removes the tonic NO/VIP brake
##   on the LES and the deglutitive relaxation.  Resting tone and IRP rise;
##   outflow conductance through the EGJ falls steeply once IRP exceeds ~15
##   mmHg (the Chicago v4.0 cut-off is 15 mmHg); food and saliva are retained
##   (RET), and the Eckardt items are functions of retention, EGJ obstruction,
##   distal spasm (type III) and the weight deficit.  Every therapy acts on
##   one of three terms:
##     tone      : nitrate / PDE5 inhibitor (cGMP, shared Emax), nifedipine
##                 (L-type Ca2+), botulinum toxin (cholinergic share of tone)
##     structure : disruption = 1 - exp(-EFF*(DIL + MYO)); pneumatic dilation
##                 adds DIL that heals (individual half-life), LHM/POEM add MYO
##     body      : myotomy length across the spastic segment (SPCUT);
##                 POEM cuts longer than LHM, PD cuts none
##   Post-myotomy reflux comes from the low LES pressure; a Dor fundoplication
##   (LHM) halves the acid-exposure drive.
##
## Calibration targets (verified against the PubMed abstracts; numbers are
## reproduced by the virtual-population block at the end of this file)
##   - Untreated type II: LESP ~40, IRP ~28 mmHg, Eckardt ~8, TBE5 ~10 cm
##   - ISDN 5 mg SL: max LESP fall 63.5 % at 10 min; nifedipine 20 mg SL:
##     46.7 % at 30 min (Gelfond 1982, PMID 6288509)
##   - Sildenafil 50 mg: max ~-50 %, lasting < 1 h (Bortolotti 2000,
##     PMID 10648452)
##   - Botulinum toxin 80 U: LESP -33 % at 1 wk (Pasricha 1995, PMID 7862180);
##     12-mo remission 32 % vs PD 70 % (Vaezi 1999, PMID 9895383);
##     2-y symptom-free 34 % vs LHM 87.5 % (Zaninotto 2004, PMID 15075653)
##   - European Achalasia Trial (Boeckxstaens 2011, PMID 21561346):
##     2-y success PD 86 % (re-dilation allowed) vs LHM 90 %; LESP at 2 y
##     12 vs 10 mmHg; abnormal acid exposure 15 % vs 23 %.
##     5-y: PD 82 % vs LHM 84 %, 25 % of PD re-dilated (Moonen 2016,
##     PMID 26614104)
##   - Ponds 2019 (PMID 31287522): 2-y success POEM 92 % vs PD 54 % (single
##     series, re-treatment = failure); IRP 9.9 vs 12.6 mmHg; reflux
##     oesophagitis 41 % vs 7 %
##   - Werner 2019 (PMID 31800987): 2-y success POEM 83.0 % vs LHM+Dor 81.7 %;
##     oesophagitis at 24 mo 44 % vs 29 %
##   - Subtype (Rohof 2013, PMID 23277105): 2-y success II 96 %, I 81 %,
##     III 66 %; type III PD 40 % vs LHM 86 %
##   - Abnormal pH-metry after POEM 39 % vs LHM 16.8 % (Repici 2018,
##     PMID 29102729)
##   - Oesophageal diameter -19 % after LHM vs -5 % after BoNT at 6 mo
##     (Zaninotto 2004)
## ============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
  library(tidyr)
})

ach_code <- '
$PROB Achalasia QSP v2.0 (time unit: hours)

$PARAM @annotated
// ---------- patient / disease ------------------------------------------------
SUBTYPE  : 2      : Chicago v4.0 subtype (1, 2, 3)
INH0     : 0.15   : Residual inhibitory neuron fraction at t = 0 (type II)
DUR      : 3      : Symptom duration before t = 0 (years)
BW0      : 70     : Premorbid body weight (kg)
EFF      : 1.0    : Individual procedural disruption efficacy (-)
THPD     : 6.0    : Half-life of dilation-induced disruption (years)
THMY     : 20     : Half-life of myotomy-induced disruption (years)
SYMG     : 1.0    : Individual symptom-perception gain (-)
AETSUS   : 1.0    : Individual reflux susceptibility (-)
WACH     : 0.55   : Cholinergic share of LES tone (botulinum target)
THBR     : 365    : Recovery half-life of BoNT-blocked terminals (days)

// ---------- LES physiology ---------------------------------------------------
P0       : 40.5   : LES tone with no inhibitory neurons (mmHg, type II/III)
ANO      : 0.58   : Fraction of tone removed by a full inhibitory network
RMAX     : 0.976  : Maximal deglutitive relaxation fraction
R50      : 0.302  : INH giving half-maximal deglutitive relaxation
PCRUS    : 3.0    : Crural / passive EGJ pressure (mmHg)
KTONE    : 10     : Tone equilibration rate (1/h)
TINFL    : 5      : Half-life of myenteric ganglionitis activity (years)
KLOSS    : 0.05   : Inhibitory neuron loss per unit inflammation (1/year)

// ---------- bolus transit / retention ----------------------------------------
QIN      : 50     : Time-averaged food + saliva entry (mL/h)
KE0      : 4.0    : Maximal oesophageal emptying rate (1/h)
KEMIN    : 0.08   : Gravity drainage with closed EGJ (1/h)
IRP50    : 15     : IRP at half-maximal EGJ conductance (mmHg)
NG       : 5      : Steepness of EGJ conductance vs IRP
KBAR     : 70     : Barium/meal emptying-rate ratio (timed barium swallow)

// ---------- symptoms / weight / diameter ------------------------------------
RD50     : 60     : Retention giving dysphagia item 1.5 (mL)
RR50     : 120    : Retention giving regurgitation item 1.5 (mL)
CPOBS    : 1.0    : Chest-pain item from EGJ obstruction (max)
CPSP     : 2.0    : Chest-pain item from distal spasm (type III, max)
CPGERD   : 0.8    : Chest-pain item from acid exposure (max)
KSYM     : 0.00595: Symptom smoothing rate (1/h; tau 7 d)
WLOSS    : 0.12   : Fractional weight loss at maximal dysphagia
KBW      : 0.000926: Weight equilibration rate (1/h; tau 45 d)
DN       : 2.0    : Normal oesophageal diameter (cm)
DREVMAX  : 1.0    : Max reversible dilatation from retention (cm)
KDREV    : 0.000694: Reversible dilatation rate (1/h; tau 60 d)
KDIRR    : 0.10   : Fixed dilatation growth at saturating retention (cm/year)

// ---------- reflux -----------------------------------------------------------
AETN     : 1.5    : Normal acid-exposure time (%)
AETMAX   : 9.0    : Additional AET with an incompetent LES (%)
LESPAET  : 11     : LESP at half-maximal reflux drive (mmHg)
FUNDOF   : 0.50   : Fraction of reflux drive left after Dor fundoplication
PDREF    : 0.40   : Reflux drive of dilation-type vs myotomy-type disruption
KAET     : 0.00139: AET equilibration (1/h; tau 30 d)

// ---------- PK ---------------------------------------------------------------
IF       : 0.45   : ISDN sublingual bioavailability
IKA      : 15     : ISDN SL absorption (1/h)
ICL      : 140    : ISDN clearance (L/h)
IV       : 140    : ISDN volume (L)
NF       : 0.50   : Nifedipine bioavailability (bite/SL capsule)
NKA      : 2.0    : Nifedipine absorption (1/h)
NCL      : 30     : Nifedipine clearance (L/h)
NV       : 75     : Nifedipine volume (L)
SF       : 0.41   : Sildenafil bioavailability
SKA      : 3.0    : Sildenafil absorption (1/h)
SCL      : 41     : Sildenafil clearance (L/h)
SV       : 105    : Sildenafil volume (L)
TF       : 1.0    : Tadalafil F (apparent CL/F, V/F used)
TKA      : 1.0    : Tadalafil absorption (1/h)
TCL      : 2.48   : Tadalafil CL/F (L/h)
TV       : 62.6   : Tadalafil V/F (L)
CYP3A    : 1.0    : CYP3A activity multiplier (nifedipine, PDE5 inhibitors)
BKEL     : 0.115  : Local BoNT loss from LES (1/h; t1/2 6 h)
BKSN     : 0.30   : SNAP-25 cleavage rate at saturating toxin (1/h)
BEC50    : 10     : Local toxin giving half-maximal cleavage (U)

// ---------- PD ---------------------------------------------------------------
EMAXNO   : 0.75   : Max tone reduction through cGMP (nitrate, PDE5i)
ECISDN   : 1.5    : ISDN EC50 (ng/mL)
ECSIL    : 70     : Sildenafil EC50 (ng/mL, total)
ECTAD    : 55     : Tadalafil EC50 (ng/mL, total; unbound-potency scaled)
EMAXCA   : 0.60   : Max tone reduction through L-type Ca2+ blockade
ECNIF    : 25     : Nifedipine EC50 (ng/mL)
VISDN    : 4      : ISDN conc. giving half-max vasodilator AE (ng/mL)
VNIF     : 80     : Nifedipine conc. giving half-max vasodilator AE (ng/mL)
VSIL     : 250    : Sildenafil conc. giving half-max vasodilator AE (ng/mL)
VTAD     : 300    : Tadalafil conc. giving half-max vasodilator AE (ng/mL)

$CMT @annotated
IDEP  : ISDN sublingual depot (mg)
ICEN  : ISDN central (mg)
NDEP  : Nifedipine depot (mg)
NCEN  : Nifedipine central (mg)
SDEP  : Sildenafil gut (mg)
SCEN  : Sildenafil central (mg)
TDEP  : Tadalafil gut (mg)
TCEN  : Tadalafil central (mg)
BONT  : Free botulinum toxin in LES (U)
SNAP  : Fraction of LES cholinergic terminals blocked (-)
INFL  : Myenteric ganglionitis activity (-)
INH   : Inhibitory neuron fraction of normal (-)
TONE  : Active LES tone (mmHg)
DIL   : Dilation disruption units (-)
MYO   : Myotomy disruption units (-)
SPCUT : Myotomy across spastic distal body (units)
FUNDO : Fundoplication present (0/1)
RET   : Retained oesophageal volume (mL)
DREV  : Reversible dilatation (cm)
DIRR  : Fixed dilatation (cm)
SYM   : Smoothed dysphagia+regurgitation+chest pain (0-9)
BW    : Body weight (kg)
AET   : Acid-exposure time (%)
VASO  : Vasodilator adverse-effect index (0-1)

$MAIN
double YR = 8766.0;
double PSUB  = (SUBTYPE < 1.5 ? 0.75 : 1.0) * P0;           // type I: atrophic LES muscle
double PERI0 = (SUBTYPE < 1.5 ? 0.35 : 1.0);                // type I: no pressurisation
double SPAS0 = (SUBTYPE > 2.5 ? 1.0 : 0.0);                  // type III: spastic body

double tone0 = PSUB * (1.0 - ANO * INH0);
double relax0 = RMAX * INH0 / (INH0 + R50);
double irp0 = tone0 * (1.0 - relax0) + PCRUS;
double g0 = 1.0 / (1.0 + pow(irp0 / IRP50, NG));
double peri0 = PERI0 * (1.0 - 0.5 * SPAS0);
double ret0 = QIN / (KE0 * peri0 * g0 + KEMIN);
double dys0 = 3.0 * ret0 * ret0 / (ret0 * ret0 + RD50 * RD50);
double reg0 = 3.0 * ret0 * ret0 / (ret0 * ret0 + RR50 * RR50);
double cp0  = CPOBS * (1.0 - g0) + CPSP * SPAS0;
double lesp0 = tone0 + PCRUS;
double aet0 = AETN + AETMAX * AETSUS / (1.0 + exp((lesp0 - LESPAET) / 2.0));

INFL_0  = 1.0;
INH_0   = INH0;
TONE_0  = tone0;
RET_0   = ret0;
DREV_0  = DREVMAX * ret0 / (ret0 + 100.0);
DIRR_0  = KDIRR * DUR * ret0 / (ret0 + 100.0) + (SUBTYPE < 1.5 ? 1.0 : 0.0);
SYM_0   = SYMG * (dys0 + reg0 + cp0);
BW_0    = BW0 * (1.0 - WLOSS * dys0 / 3.0);
AET_0   = aet0;

$ODE
// ---------- PK (mg, h) ------------------------------------------------------
dxdt_IDEP = -IKA * IDEP;
dxdt_ICEN =  IKA * IF * IDEP - ICL / IV * ICEN;
dxdt_NDEP = -NKA * NDEP;
dxdt_NCEN =  NKA * NF * NDEP - NCL * CYP3A / NV * NCEN;
dxdt_SDEP = -SKA * SDEP;
dxdt_SCEN =  SKA * SF * SDEP - SCL * CYP3A / SV * SCEN;
dxdt_TDEP = -TKA * TDEP;
dxdt_TCEN =  TKA * TF * TDEP - TCL * CYP3A / TV * TCEN;
double CISDN = ICEN / IV * 1000.0;   // ng/mL
double CNIF  = NCEN / NV * 1000.0;
double CSIL  = SCEN / SV * 1000.0;
double CTAD  = TCEN / TV * 1000.0;

// botulinum toxin: local loss + saturable SNAP-25 cleavage, slow recovery
double KBR = log(2.0) / (THBR * 24.0);
dxdt_BONT = -BKEL * BONT;
dxdt_SNAP = BKSN * BONT / (BONT + BEC50) * (1.0 - SNAP) - KBR * SNAP;

// ---------- disease process -------------------------------------------------
double YRS = 1.0 / YR;
dxdt_INFL = -log(2.0) / (TINFL * YR) * INFL;
dxdt_INH  = -KLOSS * YRS * INFL * INH;

// ---------- LES tone and pharmacology ---------------------------------------
double SNO = CISDN / ECISDN + CSIL / ECSIL + CTAD / ECTAD;     // shared cGMP axis
double ENO = EMAXNO * SNO / (1.0 + SNO);
double ECA = EMAXCA * CNIF / (CNIF + ECNIF);
double EACH = WACH * SNAP;
double ERELAX = 1.0 - (1.0 - ENO) * (1.0 - ECA) * (1.0 - EACH);
double TSTAR = PSUB * (1.0 - ANO * INH) * (1.0 - ERELAX);
dxdt_TONE = KTONE * (TSTAR - TONE);

// ---------- procedures (bolus doses into DIL / MYO / SPCUT / FUNDO) ---------
dxdt_DIL   = -log(2.0) / (THPD * YR) * DIL;
dxdt_MYO   = -log(2.0) / (THMY * YR) * MYO;
dxdt_SPCUT = 0.0;
dxdt_FUNDO = 0.0;
double DISR  = 1.0 - exp(-EFF * (DIL + MYO));
double LESP  = TONE * (1.0 - DISR) + PCRUS;
double RELAX = RMAX * INH / (INH + R50);
double IRP   = (LESP - PCRUS) * (1.0 - RELAX) + PCRUS;

// ---------- bolus transit and retention -------------------------------------
double SPREM = SPAS0 * exp(-SPCUT);
double PERI  = PERI0 * (1.0 - 0.5 * SPREM);
double GEGJ  = 1.0 / (1.0 + pow(IRP / IRP50, NG));
double KEMP  = KE0 * PERI * GEGJ + KEMIN;
dxdt_RET = QIN - KEMP * RET;

// ---------- oesophageal diameter -------------------------------------------
double RETF = RET / (RET + 100.0);
dxdt_DREV = KDREV * (DREVMAX * RETF - DREV);
dxdt_DIRR = KDIRR * YRS * RETF;

// ---------- reflux ----------------------------------------------------------
double FF = (FUNDO > 0.5 ? FUNDOF : 1.0);
double WPD = (DIL + MYO > 1e-9 ? DIL / (DIL + MYO) : 0.0);  // dilation keeps the
FF = FF * (1.0 - WPD * (1.0 - PDREF));                          // His angle / crura intact
double AETT = AETN + AETMAX * AETSUS * FF / (1.0 + exp((LESP - LESPAET) / 2.0));
dxdt_AET = KAET * (AETT - AET);

// ---------- symptoms and weight --------------------------------------------
double DYS = 3.0 * RET * RET / (RET * RET + RD50 * RD50);
double REG = 3.0 * RET * RET / (RET * RET + RR50 * RR50);
double CP  = CPOBS * (1.0 - GEGJ) + CPSP * SPREM + CPGERD * (AET - AETN) / (AET - AETN + 6.0);
if (CP > 3.0) CP = 3.0;
dxdt_SYM = KSYM * (SYMG * (DYS + REG + CP) - SYM);
dxdt_BW  = KBW * (BW0 * (1.0 - WLOSS * DYS / 3.0) - BW);

// ---------- vasodilator adverse effects -------------------------------------
double SV2 = CISDN / VISDN + CNIF / VNIF + CSIL / VSIL + CTAD / VTAD;
dxdt_VASO = 2.0 * (SV2 / (1.0 + SV2) - VASO);

$TABLE
double WL = BW0 - BW; if (WL < 0) WL = 0;
double WITEM = 3.0 * WL * WL / (WL * WL + 49.0);
double ECK = SYM + WITEM; if (ECK > 12) ECK = 12;
double DIAM = DN + DREV + DIRR;
double KB = KBAR * KEMP / 12.0;                 // per 5 min
double TBE5 = 200.0 * exp(-KB) / (3.14159 * DIAM * DIAM / 4.0);
double SUCCESS = (ECK <= 3.0 ? 1 : 0);
double GERDAB = (AET > 6.0 ? 1 : 0);

$CAPTURE CISDN CNIF CSIL CTAD LESP IRP DISR GEGJ DYS REG CP WITEM ECK DIAM TBE5
         SUCCESS GERDAB ERELAX ENO ECA EACH SUBTYPE
'

ach_mod <- mcode("achalasia_qsp_v2", ach_code, quiet = TRUE)

## ---------------------------------------------------------------------------
## Subtype defaults and helpers
## ---------------------------------------------------------------------------
ach_subtype_param <- function(subtype) {
  list(SUBTYPE = subtype,
       INH0 = c(0.06, 0.15, 0.30)[subtype],
       DUR  = c(6, 3, 2)[subtype])
}

H_DAY <- 24; H_YR <- 8766
MEALS <- c(7, 12, 18)        # meal clock times; drugs are taken 15 min before

## procedure "doses": disruption units into DIL/MYO, myotomy length into SPCUT
ach_proc <- function(proc, time = 0) {
  switch(proc,
    PD30  = ev(time = time, cmt = "DIL", amt = 0.9),
    PD35  = ev(time = time, cmt = "DIL", amt = 0.7),
    PDRE  = ev(time = time, cmt = "DIL", amt = 1.2),
    PD    = c(ev(time = time, cmt = "DIL", amt = 0.9),
              ev(time = time + 21 * H_DAY, cmt = "DIL", amt = 0.7)),
    LHM   = c(ev(time = time, cmt = "MYO", amt = 1.6),
              ev(time = time, cmt = "SPCUT", amt = 0.7),
              ev(time = time, cmt = "FUNDO", amt = 1)),
    POEM  = c(ev(time = time, cmt = "MYO", amt = 1.6),
              ev(time = time, cmt = "SPCUT", amt = 2.0)),
    BOTOX = ev(time = time, cmt = "BONT", amt = 100),
    stop("unknown procedure ", proc))
}

## drug regimens taken 15 min before each meal (or once daily for tadalafil)
ach_drug <- function(drug, days = 28, dose = NULL) {
  pre <- MEALS - 0.25
  mk <- function(cmt, amt, times) {
    Reduce(c, lapply(times, function(t) ev(time = t, cmt = cmt, amt = amt,
                                           ii = H_DAY, addl = days - 1)))
  }
  switch(drug,
    ISDN = mk("IDEP", ifelse(is.null(dose), 5, dose), pre),
    NIF  = mk("NDEP", ifelse(is.null(dose), 20, dose), pre),
    SIL  = mk("SDEP", ifelse(is.null(dose), 50, dose), pre),
    TAD  = mk("TDEP", ifelse(is.null(dose), 20, dose), 7),
    stop("unknown drug ", drug))
}

## named scenarios (>= 5 required; 11 provided)
ach_scenarios <- list(
  "No treatment"                 = list(),
  "ISDN 5 mg SL before meals"    = list(drug = "ISDN"),
  "Nifedipine 20 mg SL before meals" = list(drug = "NIF"),
  "Sildenafil 50 mg before meals"    = list(drug = "SIL"),
  "Tadalafil 20 mg daily (exploratory)" = list(drug = "TAD"),
  "Botulinum toxin 100 U"        = list(proc = "BOTOX"),
  "Botulinum toxin 100 U x2 (day 0, 30)" = list(proc = c("BOTOX", "BOTOX"), at = c(0, 30)),
  "Pneumatic dilation 30 + 35 mm" = list(proc = "PD"),
  "Laparoscopic Heller myotomy + Dor" = list(proc = "LHM"),
  "POEM"                         = list(proc = "POEM"),
  "Botulinum toxin then POEM at 6 mo" = list(proc = c("BOTOX", "POEM"), at = c(0, 182))
)

ach_events <- function(scn, days = 730) {
  evs <- list()
  if (!is.null(scn$drug)) evs <- c(evs, list(ach_drug(scn$drug, days = min(days, 3650))))
  if (!is.null(scn$proc)) {
    at <- if (is.null(scn$at)) rep(0, length(scn$proc)) else scn$at
    for (i in seq_along(scn$proc)) evs <- c(evs, list(ach_proc(scn$proc[i], at[i] * H_DAY)))
  }
  if (!length(evs)) return(NULL)
  as.data.frame(Reduce(c, evs))
}

## single-patient simulation (time output in days)
ach_simulate <- function(scn = list(), days = 730, subtype = 2, par = list(),
                         delta_h = NULL, mod = ach_mod) {
  p <- modifyList(ach_subtype_param(subtype), par)
  m <- param(mod, p)
  if (is.null(delta_h)) delta_h <- if (!is.null(scn$drug) && days <= 60) 0.25 else 24
  e <- ach_events(scn, days)
  out <- if (is.null(e)) mrgsim_df(m, end = days * H_DAY, delta = delta_h)
         else mrgsim_df(m, data = transform(e, ID = 1), end = days * H_DAY,
                        delta = delta_h, recsort = 3)
  out$day <- out$time / H_DAY
  out
}

## ---------------------------------------------------------------------------
## Virtual population (inter-individual variability) and trial replays
## ---------------------------------------------------------------------------
## inter-individual variability (log-normal SDs); medians/SDs were tuned so that
## the trial replays below land on EAT, Moonen, Werner and Vaezi (see report)
ach_iiv <- list(EFF_sd = 0.45, THPD_med = 6.0, THPD_sd = 1.6, THMY_med = 20,
                THMY_sd = 1.3, SYMG_sd = 0.35, AETSUS_sd = 0.6, WACH_med = 0.55,
                WACH_sd = 0.35, THBR_med = 365, THBR_sd = 0.8)
ach_vpop <- function(n = 400, subtype_mix = c(0.25, 0.65, 0.10), seed = 1,
                     iiv = ach_iiv) {
  set.seed(seed)
  st <- sample(1:3, n, TRUE, subtype_mix)
  inh_med <- c(0.06, 0.15, 0.30)[st]
  data.frame(
    ID = seq_len(n), SUBTYPE = st,
    INH0 = pmin(0.6, inh_med * exp(rnorm(n, 0, 0.3))),
    DUR = c(6, 3, 2)[st] * exp(rnorm(n, 0, 0.5)),
    EFF = exp(rnorm(n, 0, iiv$EFF_sd)),
    THPD = iiv$THPD_med * exp(rnorm(n, 0, iiv$THPD_sd)),
    THMY = iiv$THMY_med * exp(rnorm(n, 0, iiv$THMY_sd)),
    SYMG = exp(rnorm(n, 0, iiv$SYMG_sd)),
    AETSUS = exp(rnorm(n, 0, iiv$AETSUS_sd)),
    WACH = pmin(0.8, iiv$WACH_med * exp(rnorm(n, 0, iiv$WACH_sd))),
    THBR = iiv$THBR_med * exp(rnorm(n, 0, iiv$THBR_sd)),
    BW0 = 70 * exp(rnorm(n, 0, 0.15)))
}

## population trial: success = Eckardt <= 3 at the assessment time(s);
## optional on-demand re-dilation (EAT protocol) checked every 3 months
ach_trial <- function(vp, proc, years = 2, redilate = 0, mod = ach_mod) {
  ids <- vp$ID
  base <- lapply(ids, function(i) transform(as.data.frame(ach_proc(proc)), ID = i))
  ev_df <- do.call(rbind, base)
  nre <- setNames(rep(0, length(ids)), ids)
  checks <- seq(0.25, years, by = 0.25) * H_YR
  run <- function(evd) mrgsim_df(mod, data = evd[order(evd$ID, evd$time), ],
                                 idata = vp, end = years * H_YR, delta = H_YR / 4,
                                 recsort = 3, obsonly = TRUE)
  out <- run(ev_df)
  if (redilate > 0) {
    for (tc in checks[-length(checks)]) {
      at <- out[abs(out$time - tc) < 1, ]
      need <- at$ID[at$ECK > 3 & nre[as.character(at$ID)] < redilate]
      if (!length(need)) next
      ev_df <- rbind(ev_df, do.call(rbind, lapply(need, function(i)
        transform(as.data.frame(ach_proc("PDRE", tc + 24)), ID = i))))
      nre[as.character(need)] <- nre[as.character(need)] + 1
      out <- run(ev_df)
    }
  }
  attr(out, "redilated") <- mean(nre > 0)
  out
}

ach_success <- function(out, year) {
  mean(out$ECK[abs(out$time - year * H_YR) < 1] <= 3)
}

## ===========================================================================
## Verification block (runs when the file is executed directly)
## ===========================================================================
if (!exists("ACH_SOURCE_ONLY") || !isTRUE(ACH_SOURCE_ONLY)) {
  cat("\n== 1. Untreated baseline (quasi-steady initialisation) ==\n")
  for (s in 1:3) {
    o <- ach_simulate(list(), days = 365, subtype = s)
    f <- o[c(1, which.min(abs(o$day - 7)), nrow(o)), c("day", "LESP", "IRP", "RET", "ECK", "TBE5", "DIAM")]
    cat("Type", s, "\n"); print(round(f, 2))
  }
  ## fast states must not move in the first week (no start-up transient)
  m0 <- param(ach_mod, KLOSS = 0, TINFL = 1e6, KDIRR = 0)
  o0 <- mrgsim_df(m0, end = 2 * H_YR, delta = 24)
  drift <- sapply(c("TONE", "RET", "SYM", "BW", "AET", "DREV"), function(v)
    max(abs(o0[[v]] - o0[[v]][1])) / abs(o0[[v]][1]))
  cat("\nMax relative drift over 2 y with progression frozen:\n"); print(signif(drift, 2))

  cat("\n== 2. Single-dose LES pharmacology (type II) ==\n")
  pk <- function(cmt, amt, h = 6) {
    o <- mrgsim_df(ach_mod, events = ev(cmt = cmt, amt = amt), end = h, delta = 1 / 60)
    i <- which.min(o$LESP)
    c(nadir_pct = round(100 * (1 - o$LESP[i] / o$LESP[1]), 1),
      t_nadir_min = round(60 * o$time[i]), dur_gt25pct_min =
        round(60 * sum(o$LESP < 0.75 * o$LESP[1]) / 60),
      Cmax = round(max(o$CISDN + o$CNIF + o$CSIL + o$CTAD), 1))
  }
  print(rbind(ISDN_5mg_SL = pk("IDEP", 5), Nifedipine_20mg = pk("NDEP", 20),
              Sildenafil_50mg = pk("SDEP", 50), Tadalafil_20mg = pk("TDEP", 20, 48)))
  ob <- mrgsim_df(ach_mod, events = ev(cmt = "BONT", amt = 80), end = 7 * 24, delta = 24)
  cat(sprintf("BoNT 80 U: LESP change at 1 wk = %.1f %% (Pasricha 1995: -33 %%)\n",
              100 * (ob$LESP[8] / ob$LESP[1] - 1)))

  cat("\n== 3. Virtual-population trial replays (n = 400, Eckardt <= 3) ==\n")
  vp <- ach_vpop(400)
  r_pd1  <- ach_trial(vp, "PD", 2)
  r_pdre <- ach_trial(vp, "PD", 5, redilate = 2)
  r_lhm  <- ach_trial(vp, "LHM", 5)
  r_poem <- ach_trial(vp, "POEM", 2)
  r_bot  <- ach_trial(vp, "BOTOX", 2)
  at2 <- function(o, y = 2) o[abs(o$time - y * H_YR) < 1, ]
  cal <- data.frame(
    endpoint = c("PD single series, 2 y (Ponds)", "POEM, 2 y (Ponds / Werner)",
                 "PD + re-dilation, 2 y (EAT)", "PD + re-dilation, 5 y (Moonen)",
                 "LHM + Dor, 2 y (EAT / Werner)", "LHM + Dor, 5 y (Moonen)",
                 "BoNT 100 U, 1 y (Vaezi)", "BoNT 100 U single, 2 y (Zaninotto: 2 inj.)",
                 "PD patients re-dilated by 5 y (Moonen)"),
    model = round(100 * c(ach_success(r_pd1, 2), ach_success(r_poem, 2),
                          ach_success(r_pdre, 2), ach_success(r_pdre, 5),
                          ach_success(r_lhm, 2), ach_success(r_lhm, 5),
                          ach_success(r_bot, 1), ach_success(r_bot, 2),
                          attr(r_pdre, "redilated")), 1),
    observed = c("54", "92 / 83", "86", "82", "90 / 81.7", "84", "32", "34", "25"))
  print(cal, row.names = FALSE)

  sub <- function(o) tapply(at2(o)$ECK <= 3, at2(o)$SUBTYPE, mean)
  cat("\nSuccess by subtype at 2 y (I, II, III):\n")
  print(round(100 * rbind(PD_redil = sub(r_pdre), LHM = sub(r_lhm), POEM = sub(r_poem)), 0))
  cat("Rohof 2013: II 96 %, I 81 %, III 66 %; type III PD 40 % vs LHM 86 %\n")

  cat("\nPhysiology at 2 y (median):\n")
  phys <- sapply(list(PD = r_pdre, LHM = r_lhm, POEM = r_poem), function(o) {
    a <- at2(o); c(LESP = median(a$LESP), IRP = median(a$IRP), TBE5 = median(a$TBE5),
                   AET_abnormal_pct = 100 * mean(a$AET > 6))})
  print(round(phys, 1))
  cat("EAT: LESP LHM 10, PD 12 mmHg; abnormal acid 23 % vs 15 %.  Ponds: IRP POEM 9.9, PD 12.6.\n")
  cat("Repici 2018: abnormal pH-metry POEM 39 %, LHM 16.8 %.\n")

  cat("\n== 4. Scenario summary (type II, 2 y) ==\n")
  summ <- do.call(rbind, lapply(names(ach_scenarios), function(nm) {
    d <- if (!is.null(ach_scenarios[[nm]]$drug)) 28 else 730
    o <- ach_simulate(ach_scenarios[[nm]], days = d)
    e <- o[nrow(o), ]
    data.frame(scenario = nm, horizon_d = d, LESP_min = round(min(o$LESP), 1),
               IRP_end = round(e$IRP, 1), Eckardt_end = round(e$ECK, 2),
               TBE5_end = round(e$TBE5, 1), AET_end = round(e$AET, 1))
  }))
  print(summ, row.names = FALSE)
}
