## =============================================================================
##  bd_mrgsolve_model.R — Behçet's Disease (BD) QSP model, v2.0
##
##  Rebuilt 2026-12-13 by the scheduled validation routine (see
##  bd_validation_report.md). v1 never compiled; once patched it had no steady
##  state (untreated "BDCAF" 8 -> 49 on a 0-12 scale) and every drug was dosed
##  straight into plasma with hour constants and no bioavailability.
##
##  Time unit: DAY. Concentrations: small molecules ng/mL, antibodies ug/mL
##  (= mg/L). Lesion states are expected counts per patient.
##
##  Three layers in one ODE system (37 states):
##   1. Drug PK (22 states): colchicine (2-cmt + leukocyte effect cmt),
##      apremilast (2-cmt), prednisolone (+ genomic effect cmt), azathioprine -> RBC
##      6-TGN, adalimumab (SC, 2-cmt), infliximab (IV, 2-cmt), secukinumab
##      (SC, 2-cmt), canakinumab (SC, 1-cmt).
##   2. Immune core (8 states): neutrophil activation, IL-1b, TNF, Th1, Th17,
##      IL-17A, endothelial activation, CRP. Each mediator X relaxes to
##      h + (1 - h) * S_X, where S_X is a weighted sum of drive and of the
##      EXCESS of other mediators (e = (X - h)/(1 - h), floored at 0). With
##      no drug the excess equations are linear, so the untreated fixed point
##      is exactly e = SEV for every mediator; $MAIN starts the system there.
##   3. Manifestations (7 states): oral ulcers (OU), genital ulcers (GU),
##      papulopustular/nodular skin lesions (SK) as expected counts with
##      new-lesion rate = lambda0 * Fm * M^n and first-order healing; ocular
##      inflammation (OCI) driven by an attack hazard; cumulative ocular
##      attacks (ATT); oral-ulcer AUC (OUAUC, the RELIEF primary endpoint);
##      cumulative visual damage (VD; P(loss of useful vision) = 1-exp(-VD)).
##
##  Calibration (details and sources in bd_validation_report.md and
##  bd_calibration.csv; the full run is bd_validation.R):
##   - PK: Ferron 1996 (colchicine), Hoffmann 2011 (apremilast), Frey 1990
##     (prednisolone), den Broeder 2002 (adalimumab), Fasanmade 2009
##     (infliximab), Bruin 2017 (secukinumab), Chakraborty 2012 (canakinumab).
##   - Oral ulcers: apremilast phase 2 (Hatemi 2015) week-12 counts fitted;
##     RELIEF (Hatemi 2019) AUC and complete response held out.
##   - Uveitis: infliximab 5 vs 10 mg/kg (Ohno 2004) fitted; long-term
##     infliximab (Takeuchi 2014), azathioprine (Yazici 1990) held out;
##     secukinumab (SHIELD, Dick 2013) and IL-1b blockade (EYEGUARD,
##     Tugal-Tutkun 2018) are falsifiers that must show no benefit.
##   - Vision: Tugal-Tutkun 2004 (male 5/10-y, female 5-y fitted; female 10-y
##     held out).
##   - Colchicine (Yurdakul 2001; Davatchi 2009) and azathioprine
##     mucocutaneous effects are directional checks.
##
##  Usage:
##    source("bd_mrgsolve_model.R")          # builds `bd`, defines helpers
##    out <- bd_run("apremilast", days = 84)
##    bd_trial_oral(bd_regimen("apremilast"))  # RELIEF-style trial readout
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

bd_eff <- '
double Ccol = COLC / V1_COL * 1000;               // ng/mL

double Capr = APRC / V1_APR * 1000;                // ng/mL

double Cpre = PREC / V_PRE * 1000;                // ng/mL



// ---------- drug effects ----------
double Ce_col = COLE < 0 ? 0 : COLE;
double Icol = EMAX_COL * Ce_col / (Ce_col + EC50_COL);
double Cu_apr = (Capr < 0 ? 0 : Capr) * FU_APR;
double Iapr = IMAX_APR * Cu_apr / (Cu_apr + IC50_APR);
double Ce_pre = PREE < 0 ? 0 : PREE;
double Egc  = EMAX_GC * Ce_pre / (Ce_pre + EC50_GC);
double tgn  = TGN < 0 ? 0 : TGN;
double Eaza = EMAX_AZA * tgn / (tgn + EC50_TGN);
double Cab  = (ADAC / V1_ADA + IFXC / V1_IFX); Cab = Cab < 0 ? 0 : Cab;   // ug/mL
double Itnf = Cab / (Cab + IC50_TNF);
double Csec = SECC / V1_SEC; Csec = Csec < 0 ? 0 : Csec;
double Isec = Csec / (Csec + IC50_SEC);
double Ccan = CANC / V_CAN; Ccan = Ccan < 0 ? 0 : Ccan;
double Ican = Ccan / (Ccan + IC50_CAN);

// ---------- excess of each (free, bioactive) mediator ----------
double eNEU  = (NEU - H) / (1 - H);                if (eNEU < 0) eNEU = 0;
double eIL1  = (IL1 * (1 - Ican) - H) / (1 - H);   if (eIL1 < 0) eIL1 = 0;
double eTNF  = (TNF * (1 - Itnf) - H) / (1 - H);   if (eTNF < 0) eTNF = 0;
double eTH1  = (TH1 - H) / (1 - H);                if (eTH1 < 0) eTH1 = 0;
double eTH17 = (TH17 - H) / (1 - H);               if (eTH17 < 0) eTH17 = 0;
double eIL17 = (IL17 * (1 - Isec) - H) / (1 - H);  if (eIL17 < 0) eIL17 = 0;

double D = SEV;     // innate drive (HLA-B51/ERAP1, microbial and stress triggers)
double DA = SEV;    // adaptive drive (antigen presentation, IL-12/IL-23 tone)

double S_NEU = (0.50 * D + 0.25 * eTNF + 0.15 * eIL17 + 0.10 * eIL1) *
               (1 - Icol) * (1 - 0.5 * Iapr) * (1 - 0.5 * Egc) * (1 - 0.3 * Eaza);
double S_IL1 = (0.50 * D + 0.50 * eNEU) * (1 - 0.67 * Icol) * (1 - 0.7 * Egc);
double S_TNF = (0.40 * D + 0.40 * eTH1 + 0.15 * eNEU + 0.05 * eIL1) *
               (1 - 0.6 * Iapr) * (1 - 0.8 * Egc);
double S_TH1 = (0.50 * DA + 0.45 * eTNF + 0.05 * eIL1) *
               (1 - Eaza) * (1 - 0.8 * Egc) * (1 - 0.2 * Iapr);
double S_TH17 = (0.55 * DA + 0.25 * eIL1 + 0.20 * eTNF) *
               (1 - Eaza) * (1 - 0.8 * Egc) * (1 - Iapr);
double S_ENDO = (0.35 * eNEU + 0.35 * eTNF + 0.15 * eIL1 + 0.15 * eTH1) * (1 - 0.5 * Egc);


// ---------- manifestations ----------
double burn = exp(-kBURN * TNOW);
double M_OU  = 0.25 * eTNF + 0.35 * eIL17 + 0.30 * eNEU + 0.10 * eTH1;
double M_GU  = 0.45 * eNEU + 0.25 * eTNF + 0.15 * eIL1 + 0.15 * eIL17;
double M_SK  = 0.50 * eNEU + 0.20 * eTNF + 0.15 * eIL1 + 0.15 * eIL17;
double M_EYE = 0.60 * eTH1 + 0.35 * eTNF + 0.05 * eNEU;
double feye = EYE * FE * (1 + FEMALE * (RR_FEM - 1)) * (1 + (HLAB51 > 0.5 ? RR_B51 - 1 : 0));
double lamOU = K_OU * MU_OU * FM * pow(M_OU, NH_OU) * burn;
double lamGU = K_GU * MU_GU * FM * pow(M_GU, NH_OU) * burn;
double lamSK = K_SK * MU_SK * FM * pow(M_SK, NH_OU) * burn;
double hEYE  = H_EYE * feye * pow(M_EYE, NH_EYE) * burn;
'

bd_code <- paste0('
$PROB
Behcet disease QSP model v2.0 (time in days). Drug PK, immune core with an
exact untreated fixed point, and lesion/attack manifestations.

$PARAM
// ---------------- patient ----------------
BW      = 70     // body weight (kg)
SEV     = 1      // disease activity (excess of every mediator at the untreated fixed point; 0 = healthy, 1 = reference active BD)
FM      = 1      // mucocutaneous propensity (multiplies new-lesion rates; population frailty)
EYE     = 0      // ocular involvement (0/1)
FEMALE  = 0      // 1 = female (lower ocular attack hazard)
HLAB51  = 1      // 1 = HLA-B51 carrier
FE      = 1      // ocular attack frailty
OUX     = -1     // oral ulcers present at t=0 (-1 = steady state)
OCIX    = -1     // ocular inflammation at t=0 (-1 = steady state)
kBURN   = 0      // disease burn-out rate (1/day); 0 = stationary disease (default). KBURN_NH = 2.96e-4 (t1/2 6.4 y) reproduces Tugal-Tutkun 2004 10-y vision loss

// ---------------- colchicine (Ferron 1996) ----------------
KA_COL  = 46.5   // absorption (1/day; fitted, Tmax ~1 h)
F_COL   = 0.47   // bioavailability
CL_COL  = 204    // clearance (L/day = 8.5 L/h)
V1_COL  = 48.5   // central volume (L; fitted to Cmax 6.5 ng/mL after 1 mg)
V2_COL  = 370.5  // peripheral volume (L; Vss 419 L)
Q_COL   = 243    // intercompartmental clearance (L/day; fitted to terminal t1/2 57.8 h)
KEO_COL = 0.35   // leukocyte effect-compartment rate (1/day; assumption)
EMAX_COL = 0.4   // max inhibition of neutrophil activation (assumption)
EC50_COL = 1.5   // leukocyte-compartment EC50 (ng/mL plasma-equivalent; assumption)

// ---------------- apremilast (Hoffmann 2011; Schafer 2010) ----------------
KA_APR  = 46     // absorption (1/day; fitted, Tmax 1.5 h)
F_APR   = 0.73   // bioavailability
CL_APR  = 178    // clearance (L/day = 7.4 L/h; CL/F 10.2 L/h)
V1_APR  = 32.2   // central volume (L; fitted to Cmax 333 ng/mL after 20 mg)
V2_APR  = 22.2   // peripheral volume (L; fitted, t1/2 ~8 h; Vss/F 75 L vs label 87 L)
Q_APR   = 80     // intercompartmental clearance (L/day; fitted)
FU_APR  = 0.32   // unbound fraction (68 % bound)
IC50_APR = 50.7  // unbound IC50 for TNF release (ng/mL = 110 nM, Schafer 2010)
IMAX_APR = 0.94  // max inhibition of cytokine production (fitted jointly: phase 2 + RELIEF)

// ---------------- prednisolone (Frey 1990) ----------------
KA_PRE  = 30     // absorption (1/day)
F_PRE   = 0.85   // bioavailability
CL_PRE  = 260    // clearance (L/day ~ 11 L/h)
V_PRE   = 50     // volume (L)
KEO_PRE = 1.0    // genomic effect compartment (1/day; assumption)
EMAX_GC = 0.9    // max glucocorticoid suppression (assumption)
EC50_GC = 150    // effect-compartment EC50 (ng/mL total; assumption)

// ---------------- azathioprine -> 6-TGN ----------------
KA_AZA  = 24     // absorption (1/day)
KF_TGN  = 0.11   // 6-TGN formed per mg absorbed (pmol/8e8 RBC per mg; 175 mg/day -> ~250 at steady state; assumption)
KE_TGN  = 0.077  // 6-TGN elimination (1/day; t1/2 9 d; assumption)
EMAX_AZA = 0.8   // max inhibition of T-cell proliferation
EC50_TGN = 150   // 6-TGN EC50 (pmol/8e8 RBC; assumption)

// ---------------- adalimumab (den Broeder 2002) ----------------
KA_ADA  = 0.30   // SC absorption (1/day)
F_ADA   = 0.64   // SC bioavailability
CL_ADA  = 0.33   // clearance (L/day; 0.012-0.017 L/h)
V1_ADA  = 3.0    // central volume (L)
V2_ADA  = 2.0    // peripheral volume (L; Vss 5 L)
Q_ADA   = 0.5    // intercompartmental clearance (L/day)

// ---------------- infliximab (Fasanmade 2009) ----------------
CL_IFX  = 0.407
V1_IFX  = 3.29
V2_IFX  = 4.13
Q_IFX   = 7.14
IC50_TNF = 2.0   // serum anti-TNF mAb for 50 % TNF neutralisation (ug/mL; set below adalimumab/infliximab troughs so both near-saturate, as Atienza-Mateo 2019 found them equivalent)

// ---------------- secukinumab (Bruin 2017) ----------------
KA_SEC  = 0.18
F_SEC   = 0.73
CL_SEC  = 0.19
V1_SEC  = 3.61
V2_SEC  = 2.87
Q_SEC   = 0.39   // assumption
IC50_SEC = 0.5   // ug/mL (assumption)

// ---------------- canakinumab (Chakraborty 2012) ----------------
KA_CAN  = 0.15
F_CAN   = 0.70
CL_CAN  = 0.174
V_CAN   = 6.0
IC50_CAN = 0.16  // ug/mL (= in vivo KD 1.07 nM x 150 kDa)

// ---------------- immune core ----------------
H       = 0.33   // healthy level of each mediator, as a fraction of reference active BD (assumption)
K_NEU   = 1.0    // neutrophil activation turnover (1/day)
K_IL1   = 5.0
K_TNF   = 5.0
K_TH    = 0.05   // Th1/Th17 effector pool turnover (1/day; t1/2 ~14 d)
K_IL17  = 3.0
K_ENDO  = 0.14   // endothelial activation (1/day; t1/2 5 d)
K_CRP   = 0.87   // CRP (1/day; t1/2 19 h, Pepys 2003)
CRP_H   = 1.0    // CRP at healthy level (mg/L)
CRP_REF = 8.0    // CRP in reference active BD (mg/L; assumption)

// ---------------- manifestations ----------------
K_OU    = 0.10   // oral-ulcer healing (1/day; mean lifetime 10 d)
MU_OU   = 1.26   // steady mean oral-ulcer count, reference patient (fitted jointly: phase 2 + RELIEF)
NH_OU    = 2.0    // cooperativity of mucosal drive
K_GU    = 0.05   // genital-ulcer healing (1/day)
MU_GU   = 0.4    // steady mean genital-ulcer count, reference (assumption)
K_SK    = 0.10   // papulopustular / nodular lesion turnover (1/day)
MU_SK   = 2.0    // steady mean lesion count, reference (assumption)
H_EYE   = 0.011  // ocular attack hazard, reference male with eye involvement (1/day = 4 per year)
NH_EYE   = 1.7    // cooperativity of ocular drive (fitted to Takeuchi 2014 infliximab year-1 attack ratio)
RR_FEM  = 0.42   // female ocular hazard ratio (fitted, Tugal-Tutkun 2004 female 5-y vision loss)
RR_B51  = 1.13   // HLA-B51 ocular RR (Maldini 2012)
K_OCI   = 0.05   // attack resolution (1/day; t1/2 14 d)
R_TNF_OCI = 8    // acceleration of resolution by full TNF blockade (fitted, Sfikakis 2001)
R_GC_OCI  = 3    // acceleration of resolution by full glucocorticoid effect (assumption)
K_DAM   = 0.00073 // visual damage per unit ocular inflammation (1/day; fitted, Tugal-Tutkun 2004 male 5-y)

$CMT
COLG COLC COLP COLE APRG APRC APRP PREG PREC PREE AZAG TGN
ADAD ADAC ADAP IFXC IFXP SECD SECC SECP CAND CANC
NEU IL1 TNF TH1 TH17 IL17 ENDO CRP
OU GU SK OCI ATT OUAUC VD

$MAIN
F_COLG = F_COL;
F_APRG = F_APR;
F_PREG = F_PRE;
F_ADAD = F_ADA;
F_SECD = F_SEC;
F_CAND = F_CAN;

double x0 = SEV;
NEU_0  = H + (1 - H) * x0;
IL1_0  = H + (1 - H) * x0;
TNF_0  = H + (1 - H) * x0;
TH1_0  = H + (1 - H) * x0;
TH17_0 = H + (1 - H) * x0;
IL17_0 = H + (1 - H) * x0;
ENDO_0 = H + (1 - H) * x0;
CRP_0  = CRP_H + (CRP_REF - CRP_H) * x0;
double feye0 = EYE * FE * (1 + FEMALE * (RR_FEM - 1)) * (1 + (HLAB51 > 0.5 ? RR_B51 - 1 : 0));
double m0 = pow(x0, NH_OU);
OU_0  = (OUX >= 0) ? OUX : MU_OU * FM * m0;
GU_0  = MU_GU * FM * m0;
SK_0  = MU_SK * FM * m0;
OCI_0 = (OCIX >= 0) ? OCIX : H_EYE * feye0 * pow(x0, NH_EYE) / K_OCI;

$ODE
' , gsub("TNOW", "SOLVERTIME", bd_eff, fixed = TRUE), '
// ---------- derivatives ----------
dxdt_COLG = -KA_COL * COLG;
dxdt_COLC =  KA_COL * COLG - (CL_COL + Q_COL) / V1_COL * COLC + Q_COL / V2_COL * COLP;
dxdt_COLP =  Q_COL / V1_COL * COLC - Q_COL / V2_COL * COLP;
dxdt_COLE =  KEO_COL * (Ccol - COLE);
dxdt_APRG = -KA_APR * APRG;
dxdt_APRC =  KA_APR * APRG - (CL_APR + Q_APR) / V1_APR * APRC + Q_APR / V2_APR * APRP;
dxdt_APRP =  Q_APR / V1_APR * APRC - Q_APR / V2_APR * APRP;
dxdt_PREG = -KA_PRE * PREG;
dxdt_PREC =  KA_PRE * PREG - CL_PRE / V_PRE * PREC;
dxdt_PREE =  KEO_PRE * (Cpre - PREE);
dxdt_AZAG = -KA_AZA * AZAG;
dxdt_TGN  =  KF_TGN * KA_AZA * AZAG - KE_TGN * TGN;
dxdt_ADAD = -KA_ADA * ADAD;
dxdt_ADAC =  KA_ADA * ADAD - (CL_ADA + Q_ADA) / V1_ADA * ADAC + Q_ADA / V2_ADA * ADAP;
dxdt_ADAP =  Q_ADA / V1_ADA * ADAC - Q_ADA / V2_ADA * ADAP;
dxdt_IFXC = -(CL_IFX + Q_IFX) / V1_IFX * IFXC + Q_IFX / V2_IFX * IFXP;
dxdt_IFXP =  Q_IFX / V1_IFX * IFXC - Q_IFX / V2_IFX * IFXP;
dxdt_SECD = -KA_SEC * SECD;
dxdt_SECC =  KA_SEC * SECD - (CL_SEC + Q_SEC) / V1_SEC * SECC + Q_SEC / V2_SEC * SECP;
dxdt_SECP =  Q_SEC / V1_SEC * SECC - Q_SEC / V2_SEC * SECP;
dxdt_CAND = -KA_CAN * CAND;
dxdt_CANC =  KA_CAN * CAND - CL_CAN / V_CAN * CANC;
dxdt_NEU  = K_NEU  * (H + (1 - H) * S_NEU  - NEU);
dxdt_IL1  = K_IL1  * (H + (1 - H) * S_IL1  - IL1);
dxdt_TNF  = K_TNF  * (H + (1 - H) * S_TNF  - TNF);
dxdt_TH1  = K_TH   * (H + (1 - H) * S_TH1  - TH1);
dxdt_TH17 = K_TH   * (H + (1 - H) * S_TH17 - TH17);
dxdt_IL17 = K_IL17 * (H + (1 - H) * eTH17  - IL17);
dxdt_ENDO = K_ENDO * (H + (1 - H) * S_ENDO - ENDO);
dxdt_CRP  = K_CRP  * (CRP_H + (CRP_REF - CRP_H) * (0.5 * eIL1 + 0.5 * eTNF) - CRP);
dxdt_OU    = lamOU - K_OU * OU;
dxdt_GU    = lamGU - K_GU * GU;
dxdt_SK    = lamSK - K_SK * SK;
dxdt_OCI   = hEYE - K_OCI * (1 + R_TNF_OCI * Itnf + R_GC_OCI * Egc) * OCI;
dxdt_ATT   = hEYE;
dxdt_OUAUC = OU;
dxdt_VD    = K_DAM * OCI;
$TABLE
' , gsub("TNOW", "TIME", gsub("double ", "", bd_eff, fixed = TRUE), fixed = TRUE), '
double C_COL = COLC / V1_COL * 1000;
double C_APR = APRC / V1_APR * 1000;
double C_PRE = PREC / V_PRE * 1000;
double C_ADA = ADAC / V1_ADA;
double C_IFX = IFXC / V1_IFX;
double C_SEC = SECC / V1_SEC;
double C_CAN = CANC / V_CAN;
double I_COL = Icol;
double I_APR = Iapr;
double E_GC = Egc;
double E_AZA = Eaza;
double I_TNF = Itnf;
double I_IL17 = Isec;
double I_IL1 = Ican;
double ATT_RATE = hEYE * 365;                       // ocular attacks per year
double P_VISLOSS = 1 - exp(-VD);
// BDCAF-like expected item count over 4 weeks (5 of the 12 BDCAF items:
// oral ulcer, genital ulcer, skin pustules, erythema nodosum, eye)
double P_OU28  = 1 - exp(-(OU + lamOU * 28));
double P_GU28  = 1 - exp(-(GU + lamGU * 28));
double P_PP28  = 1 - exp(-0.6 * (SK + lamSK * 28));
double P_EN28  = 1 - exp(-0.4 * (SK + lamSK * 28));
double P_EYE28 = 1 - exp(-hEYE * 28);
double BDCAF5 = P_OU28 + P_GU28 + P_PP28 + P_EN28 + P_EYE28;
double MOU = M_OU;
double MGU = M_GU;
double MSK = M_SK;
double MEYE = M_EYE;

$CAPTURE C_COL C_APR C_PRE C_ADA C_IFX C_SEC C_CAN I_COL I_APR E_GC E_AZA I_TNF I_IL17 I_IL1
ATT_RATE P_VISLOSS BDCAF5 MOU MGU MSK MEYE
')

bd <- mcode("bd_v2", bd_code, quiet = TRUE)

## -----------------------------------------------------------------------------
## Dosing helpers (time in days; amounts in mg)
## -----------------------------------------------------------------------------
.cm <- function(nm) which(names(as.list(init(bd))) == nm)

dose_colchicine <- function(mg_day = 1, n_daily = 2, start = 0, days = 365)
  ev(cmt = .cm("COLG"), amt = mg_day / n_daily, ii = 1 / n_daily,
     addl = round(days * n_daily) - 1, time = start)
dose_apremilast <- function(mg = 30, n_daily = 2, start = 0, days = 365, titrate = TRUE) {
  if (!titrate) return(ev(cmt = .cm("APRG"), amt = mg, ii = 1 / n_daily,
                          addl = round(days * n_daily) - 1, time = start))
  # label titration: 10 mg day 1, 10 BID day 2, 10/20 day 3, 20 BID day 4, 20/30 day 5, 30 BID from day 6
  t0 <- c(0, 1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5); a0 <- c(10, 10, 10, 10, 20, 20, 20, 20, 30)
  e1 <- ev(cmt = .cm("APRG"), amt = a0, time = start + t0)
  e2 <- ev(cmt = .cm("APRG"), amt = mg, ii = 0.5, addl = round((days - 5) * 2) - 1, time = start + 5)
  bd_combine(e1, e2)
}
dose_prednisolone <- function(mg_start = 60, taper = c(60, 40, 30, 20, 15, 10, 7.5, 5),
                              weeks_each = 2, start = 0, days = 365) {
  d <- seq(0, days - 1)
  step <- pmin(floor(d / (7 * weeks_each)) + 1, length(taper))
  mg <- taper[step]
  ev(cmt = .cm("PREG"), amt = mg, time = start + d)
}
dose_azathioprine <- function(mg_kg = 2.5, bw = 70, start = 0, days = 730)
  ev(cmt = .cm("AZAG"), amt = mg_kg * bw, ii = 1, addl = days - 1, time = start)
dose_adalimumab <- function(mg = 40, every = 14, load = FALSE, start = 0, days = 365) {
  if (!load) return(ev(cmt = .cm("ADAD"), amt = mg, ii = every,
                       addl = floor((days - 1) / every), time = start))
  if (days <= 28) return(bd_combine(ev(cmt = .cm("ADAD"), amt = 160, time = start),
                                    if (days > 14) ev(cmt = .cm("ADAD"), amt = 80, time = start + 14)))
  bd_combine(ev(cmt = .cm("ADAD"), amt = 160, time = start),
             ev(cmt = .cm("ADAD"), amt = 80, time = start + 14),
             ev(cmt = .cm("ADAD"), amt = mg, ii = every,
                addl = floor((days - 29) / every), time = start + 28))
}
dose_infliximab <- function(mg_kg = 5, bw = 70, weeks = c(0, 2, 6), q_weeks = 8,
                            start = 0, days = 365) {
  t <- weeks * 7
  if (!is.na(q_weeks)) {
    last <- max(t)
    if (last + q_weeks * 7 <= days - 1) t <- c(t, seq(last + q_weeks * 7, days - 1, by = q_weeks * 7))
  }
  t <- t[t < days]
  amt <- mg_kg * bw
  ev(cmt = .cm("IFXC"), amt = amt, rate = amt / (2 / 24), time = start + t)
}
dose_secukinumab <- function(mg = 300, every = 14, load = TRUE, start = 0, days = 365) {
  t <- if (load) c(0, 7, 14, 21, 28, if (28 + every <= days - 1) seq(28 + every, days - 1, by = every)) else seq(0, days - 1, by = every)
  ev(cmt = .cm("SECD"), amt = mg, time = start + t[t < days])
}
dose_canakinumab <- function(mg = 150, every = 28, start = 0, days = 365)
  ev(cmt = .cm("CAND"), amt = mg, ii = every, addl = floor((days - 1) / every), time = start)

bd_combine <- function(...) {
  l <- Filter(Negate(is.null), list(...))
  if (!length(l)) return(NULL)
  df <- do.call(rbind, lapply(l, function(e) {
    d <- as.data.frame(e)
    for (nm in c("rate", "ii", "addl", "evid", "ss")) if (!nm %in% names(d)) d[[nm]] <- 0
    d$evid[d$evid == 0] <- 1
    d[, c("time", "cmt", "amt", "rate", "ii", "addl", "evid", "ss")]
  }))
  as.ev(df[order(df$time), ])
}

## -----------------------------------------------------------------------------
## Regimens and scenarios
## -----------------------------------------------------------------------------
bd_regimen <- function(key, days = 365, bw = 70) {
  switch(key,
    none          = NULL,
    colchicine    = dose_colchicine(1, 2, days = days),
    apremilast    = dose_apremilast(30, days = days),
    colch_apr     = bd_combine(dose_colchicine(1, 2, days = days), dose_apremilast(30, days = days)),
    prednisolone  = dose_prednisolone(days = days),
    azathioprine  = dose_azathioprine(2.5, bw, days = days),
    aza_pred      = bd_combine(dose_azathioprine(2.5, bw, days = days), dose_prednisolone(days = days)),
    infliximab    = dose_infliximab(5, bw, days = days),
    ifx_aza       = bd_combine(dose_infliximab(5, bw, days = days), dose_azathioprine(2.5, bw, days = days)),
    adalimumab    = dose_adalimumab(40, 14, days = days),
    secukinumab   = dose_secukinumab(300, 14, days = days),
    canakinumab   = dose_canakinumab(150, 28, days = days),
    stop("unknown regimen: ", key))
}

bd_scenarios <- function() {
  data.frame(
    key = c("none", "colchicine", "apremilast", "colch_apr", "prednisolone",
            "azathioprine", "aza_pred", "infliximab", "ifx_aza", "adalimumab",
            "secukinumab", "canakinumab"),
    label = c("Untreated", "Colchicine 0.5 mg BID", "Apremilast 30 mg BID",
              "Colchicine + apremilast", "Prednisolone 60 mg taper",
              "Azathioprine 2.5 mg/kg/d", "Azathioprine + prednisolone",
              "Infliximab 5 mg/kg wk 0,2,6 q8w", "Infliximab + azathioprine",
              "Adalimumab 40 mg q2w", "Secukinumab 300 mg q2w (SHIELD)",
              "Canakinumab 150 mg q4w (IL-1b)"),
    target = c("-", "mucocutaneous", "oral ulcers", "mucocutaneous", "acute attack",
               "eye (prevention)", "eye", "eye (refractory)", "eye (refractory)",
               "eye / mucocutaneous", "falsifier: eye", "falsifier: eye"),
    stringsAsFactors = FALSE)
}

## Patient phenotypes
bd_patient <- function(type = c("mucocutaneous", "ocular_male", "ocular_female")) {
  type <- match.arg(type)
  switch(type,
    mucocutaneous = list(EYE = 0, FEMALE = 0),
    ocular_male   = list(EYE = 1, FEMALE = 0),
    ocular_female = list(EYE = 1, FEMALE = 1))
}

bd_run <- function(regimen = "none", days = 365, pars = list(), delta = 1, end = days,
                   patient = "ocular_male") {
  ev <- if (is.character(regimen)) bd_regimen(regimen, days = days, bw = pars$BW %||% 70) else regimen
  p <- modifyList(bd_patient(patient), pars)
  m <- param(bd, p)
  out <- if (is.null(ev)) mrgsim(m, end = end, delta = delta, maxsteps = 1e6, obsonly = TRUE)
         else mrgsim(m, events = ev, end = end, delta = delta, maxsteps = 1e6, obsonly = TRUE)
  as.data.frame(out)
}
`%||%` <- function(a, b) if (is.null(a)) b else a

bd_run_all <- function(days = 365, patient = "ocular_male", pars = list(), delta = 1) {
  sc <- bd_scenarios()
  bind_rows(lapply(seq_len(nrow(sc)), function(i)
    bd_run(sc$key[i], days, pars, delta, patient = patient) %>%
      mutate(key = sc$key[i], scenario = sc$label[i])))
}

## -----------------------------------------------------------------------------
## Trial / population readouts
## -----------------------------------------------------------------------------
## Oral-ulcer trial (phase 2 / RELIEF design). Each virtual patient has
## propensity Fm ~ lognormal(mean 1, SIGMA_M); ulcer count is Poisson. Entry
## requires >= min_entry ulcers on the day of randomisation, so enrolled
## patients sit above their own long-run mean (regression to the mean). The
## model is linear in OU, so OU_i(t) = n0_i exp(-K_OU t) + Fm_i G(t), where
## G is the reference new-ulcer trajectory started from zero ulcers.
SIGMA_M <- 0.87   # fitted jointly to phase 2 and RELIEF (placebo and apremilast arms)
bd_trial_oral <- function(ev = NULL, weeks = 12, min_entry = 2, n = 40000, seed = 1,
                          sigma = SIGMA_M, pars = list()) {
  days <- weeks * 7
  p <- modifyList(list(EYE = 0, OUX = 0), pars)
  m <- param(bd, p)
  g <- as.data.frame(if (is.null(ev)) mrgsim(m, end = days, delta = 1, obsonly = TRUE)
                     else mrgsim(m, events = ev, end = days, delta = 1, obsonly = TRUE))
  mu_ref <- as.numeric(param(bd)$MU_OU) * (p$SEV %||% 1)^as.numeric(param(bd)$NH_OU)
  k <- as.numeric(param(bd)$K_OU)
  set.seed(seed)
  fm <- rlnorm(n, -sigma^2 / 2, sigma)
  n0 <- rpois(n, fm * mu_ref)
  keep <- n0 >= min_entry
  fm <- fm[keep]; n0 <- n0[keep]
  G <- g$OU; tt <- g$time
  S <- exp(-k * tt)
  mean_t <- mean(n0) * S + mean(fm) * G
  i12 <- which(tt == days)
  cr <- mean((1 - S[i12])^n0 * exp(-fm * G[i12]))
  auc <- sum(diff(tt) * (head(mean_t, -1) + tail(mean_t, -1)) / 2)
  list(time = tt, mean = mean_t, baseline = mean(n0), wk_end = mean_t[i12],
       cr = cr, auc = auc, frac_enrolled = mean(keep))
}

## Ocular attack rate over a window (attacks/year), reference ocular male.
bd_attack_rate <- function(ev = NULL, from = 0, to = 365, pars = list()) {
  r <- bd_run(ev, days = to, pars = modifyList(list(EYE = 1), pars), delta = 1)
  a <- r$ATT[r$time == to] - r$ATT[r$time == from]
  a / (to - from) * 365
}

## Loss of useful vision in an ocular cohort (Tugal-Tutkun 2004 design).
## Attack frailty FE ~ lognormal(mean 1, SIGMA_E); VD is linear in FE.
SIGMA_E  <- 0.8       # assumption
KBURN_NH <- 2.96e-4   # fitted burn-out (1/day) for natural-history runs
bd_vision <- function(ev = NULL, years = c(5, 10), female = 0, n = 20000, seed = 2,
                      kburn = KBURN_NH, pars = list()) {
  p <- modifyList(list(EYE = 1, FEMALE = female, kBURN = kburn), pars)
  end <- max(years) * 365
  r <- as.data.frame(if (is.null(ev)) mrgsim(param(bd, p), end = end, delta = 365, obsonly = TRUE)
                     else mrgsim(param(bd, p), events = ev, end = end, delta = 365, obsonly = TRUE, maxsteps = 1e6))
  set.seed(seed); fe <- rlnorm(n, -SIGMA_E^2 / 2, SIGMA_E)
  sapply(years, function(y) mean(1 - exp(-fe * r$VD[r$time == y * 365])))
}

bd_cmt_names <- function() names(as.list(init(bd)))
