################################################################################
## Epilepsy (뇌전증) QSP Model — mrgsolve ODE implementation
## Version 2.0 | 2026-12-18 (validation rebuild; v1.0 2026-06-21 did not run)
##
## Time unit: hours. Concentrations: mg/L (VPA, LEV, CBZ, CBZ-E, LTG),
## ug/L = ng/mL (lorazepam, everolimus). Seizure rates: per 28 days.
##
## 25 ODE states
##   VPA     : VPA_GUT, VPA_C                (1-cmt, saturable albumin binding,
##                                            unbound clearance, CYP/UGT induction)
##   LEV     : LEV_GUT, LEV_C, LEV_P, LEV_E   (2-cmt renal; brain effect site)
##   CBZ     : CBZ_GUT, CBZ_C, CBZE_C, ENZ    (CYP3A4/UGT induction state drives
##                                            CBZ autoinduction and LTG/VPA DDI)
##   LTG     : LTG_GUT, LTG_C                 (UGT; VPA inhibition, inducer DDI)
##   LZP     : LZP_C, LZP_P, LZP_E            (IV lorazepam, status epilepticus)
##   EVE     : EVE_GUT, EVE_C, MTOR           (everolimus, mTORC1 activity in TSC)
##   PD      : VEFF (slow VPA GABAergic effect), PGP (BBB P-gp, seizure-induced),
##             PLAC (trial placebo response), CUMSZ (expected seizures),
##             CUMSUDEP (cumulative SUDEP hazard), GABAA (synaptic GABA-A
##             receptor fraction during SE), SEON (probability SE ongoing)
##
## Seizure hazard (chronic epilepsy)
##   lambda(t) = LAM0 * exp(-DTH(t)/SIG) * [(1-FMT) + FMT*MTOR] * (1 - PLAC)
##   DTH = A_NAV*M_NAV*E_NAV + A_SV2A*M_SV2A*E_SV2A + A_GABA*M_GABA*VEFF
##   SIG = patient "intrinsic severity" (Rogawski & Johnson 2008): one factor
##   shared by every drug, which is what makes response to the 2nd and 3rd drug
##   fall (Kwan & Brodie 2000).  M_k = mechanism-specific sensitivity.
##   The untreated patient is an exact fixed point: every state starts at its
##   steady state and lambda = LAM0.  There is deliberately no "kindling" or
##   disease-modifying term: early vs deferred treatment does not change long-term
##   remission (MESS, Marson 2005), and stopping a drug returns lambda to LAM0.
##
## Status epilepticus (SE_MODE = 1, time 0 = SE onset)
##   dSEON/dt = -(h_spont + h_drug) * SEON
##   h_drug = HMAX / (1 + exp(-(DTH_SE - THSE)/WSE))
##   DTH_SE = A_BZD * Occ_LZP * GABAA + A_SV2A_SE * E_SV2A
##   GABAA internalises while SE continues (Naylor 2005; Kapur & Macdonald 1997),
##   so benzodiazepines lose efficacy with treatment delay.
##
## Calibration (details: epi_validation_report.md, epi_validation_results.txt)
##   Fitted: VPA binding (Cramer 1986), VPA unbound CL, induction exponents,
##   sigma distribution and A_NAV (Kwan 2000 first drug 47% seizure-free),
##   A_SV2A (Cereghino 2000 LEV 1000 mg 33.0%), LTG EC50 (Matsuo 1993 500 mg
##   median -36%), A_GABA (Mattson 1992 VPA/CBZ seizure-rate ratio 2.4),
##   placebo PMAX (Cereghino placebo 10.8%), FMT (EXIST-3 low exposure 28.2%),
##   SE spontaneous termination (Alldredge 2001 placebo 21.1%) and A_BZD
##   (Alldredge lorazepam 59.1%).
##   Predicted (not fitted): LEV 3000 mg, Shorvon 2000, Ben-Menachem 2000,
##   Matsuo 300 mg, Brodie 1995 LTG vs CBZ, Brodie 2007 LEV vs CBZ, Kwan 2nd drug,
##   EXIST-3 high exposure, ESETT levetiracetam, Finnema 2019 SV2A occupancy,
##   Gidal 2003 VPA-LTG dose-response, LTG half-lives, CBZ autoinduction,
##   Ramael 2006 IV LEV.
################################################################################

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

epi_code <- '
$PROB Epilepsy QSP model v2.0 (hours; mg/L; seizures per 28 days)

$PARAM @annotated
// ---------- valproate (VPA) ----------
KA_VPA   : 0.60   : VPA absorption rate, delayed-release (1/h)
F_VPA    : 1.00   : VPA bioavailability
V_VPA    : 8.50   : VPA volume, total drug (L) ~0.12 L/kg
CLU_VPA  : 3.80   : VPA unbound clearance (L/h): total CL ~0.5 L/h (7 mL/h/kg) at fu 0.13
BMAX_VPA : 170    : albumin binding capacity for VPA (mg/L), fitted Cramer 1986
KD_VPA   : 17.6   : VPA binding dissociation constant (mg/L), fitted Cramer 1986
XI_VPA   : 0.37   : exponent of enzyme induction on VPA clearance
// ---------- levetiracetam (LEV) ----------
KA_LEV   : 2.00   : LEV absorption rate (1/h), tmax ~1 h
F_LEV    : 1.00   : LEV bioavailability
V1_LEV   : 26.0   : LEV central volume (L), Ramael 2006 IV Cmax
V2_LEV   : 16.0   : LEV peripheral volume (L), Vss 0.6 L/kg
Q_LEV    : 15.0   : LEV intercompartmental clearance (L/h)
CL_LEV   : 3.80   : LEV renal clearance (L/h) at CrCl 100 mL/min
CRCL     : 100    : creatinine clearance (mL/min)
KEO_LEV  : 2.10   : LEV brain equilibration (1/h), Finnema 2019 corrected t1/2 20 min
IC50_SV2A: 4.02   : plasma LEV for 50% SV2A occupancy (mg/L), Finnema 2019
// ---------- carbamazepine (CBZ) ----------
KA_CBZ   : 0.30   : CBZ absorption rate (1/h)
F_CBZ    : 0.80   : CBZ bioavailability
V_CBZ    : 70.0   : CBZ volume (L) ~1 L/kg
CL0_CBZ  : 1.39   : CBZ clearance before induction (L/h): single-dose t1/2 35 h
FM_E     : 0.40   : fraction of CBZ clearance forming CBZ-10,11-epoxide
V_CBZE   : 55.0   : CBZ-E volume (L)
CL_CBZE  : 5.90   : CBZ-E clearance (L/h), t1/2 ~6.5 h
EMAX_IND : 2.00   : maximal fold-increase of CYP3A4/UGT by CBZ
EC50_IND : 2.00   : CBZ total concentration for half-maximal induction (mg/L)
KENZ     : 0.0050 : enzyme turnover rate (1/h), t1/2 ~6 days
FU_CBZ   : 0.25   : CBZ unbound fraction
FU_CBZE  : 0.50   : CBZ-E unbound fraction
// ---------- lamotrigine (LTG) ----------
KA_LTG   : 1.50   : LTG absorption rate (1/h)
F_LTG    : 0.98   : LTG bioavailability
V_LTG    : 77.0   : LTG volume (L) 1.1 L/kg
CL0_LTG  : 1.84   : LTG clearance, monotherapy (L/h): t1/2 29 h
XI_LTG   : 0.75   : exponent of enzyme induction on LTG clearance (inducers x2)
IMAX_VL  : 0.65   : maximal VPA inhibition of LTG clearance, Gidal 2003
EC50_VL  : 5.60   : VPA total concentration for half inhibition (mg/L), Gidal 2003
FU_LTG   : 0.45   : LTG unbound fraction
// ---------- lorazepam (LZP, IV) ----------
V1_LZP   : 30.0   : LZP central volume (L)
V2_LZP   : 61.0   : LZP peripheral volume (L), Vss 1.3 L/kg
Q_LZP    : 30.0   : LZP distribution clearance (L/h)
CL_LZP   : 4.60   : LZP clearance (L/h), 1.1 mL/min/kg, t1/2 ~14 h
KEO_LZP  : 6.00   : LZP brain equilibration (1/h)
EC50_LZP : 15.0   : LZP plasma concentration for 50% GABA-A potentiation (ug/L)
// ---------- everolimus (EVE) ----------
KA_EVE   : 1.50   : EVE absorption rate (1/h)
V_EVE    : 300    : EVE apparent volume (L)
CL_EVE   : 10.0   : EVE apparent clearance (L/h), t1/2 ~21 h
KMT      : 0.050  : mTORC1 activity turnover (1/h)
IMAX_EVE : 0.95   : maximal mTORC1 inhibition
IC50_EVE : 3.00   : EVE blood concentration for half inhibition (ug/L)
// ---------- target engagement ----------
EC50_NAV_CBZ : 1.50 : unbound CBZ(+CBZ-E) for 50% Nav use-dependent block (mg/L)
EC50_NAV_LTG : 1.00 : unbound LTG for 50% Nav block (mg/L), fitted Brodie 1995 LTG~CBZ
REL_CBZE : 1.00   : CBZ-E potency relative to CBZ
KVE      : 0.020  : VPA effect onset rate (1/h), t1/2 ~35 h
EC50_VPA : 8.00   : unbound VPA for half-maximal effect (mg/L)
N_VPA    : 1.50   : Hill coefficient VPA effect
// ---------- threshold weights (common currency DTH) ----------
A_NAV    : 4.12   : weight of Nav block, fitted Kwan 2000
A_SV2A   : 1.72   : weight of SV2A occupancy, fitted Cereghino 2000
A_GABA   : 2.55   : weight of VPA effect, fitted Mattson 1992 (median ratio)
// ---------- BBB P-glycoprotein ----------
PGP0     : 1.00   : patient baseline P-gp expression (relative)
KPG      : 0.0021 : P-gp turnover (1/h), t1/2 ~14 days
GPG      : 0.15   : seizure-rate sensitivity of P-gp expression
PG_CBZ   : 0.30   : P-gp substrate coefficient CBZ (assumption)
PG_LTG   : 0.30   : P-gp substrate coefficient LTG (assumption)
PG_LEV   : 0.10   : P-gp substrate coefficient LEV (assumption)
PG_VPA   : 0.20   : P-gp substrate coefficient VPA (assumption)
// ---------- patient disease parameters ----------
LAM0     : 2.00   : untreated seizure rate (per 28 days)
SIG      : 1.00   : intrinsic severity (threshold scale)
M_NAV    : 1.00   : patient sensitivity to Nav block
M_SV2A   : 1.00   : patient sensitivity to SV2A modulation
M_GABA   : 1.00   : patient sensitivity to VPA
FMT      : 0.00   : fraction of seizure drive that is mTORC1-dependent (TSC > 0)
FGTC     : 0.20   : fraction of seizures that are (focal to bilateral) tonic-clonic
// ---------- placebo ----------
PMAX     : 0.00   : patient maximal placebo reduction
KPL      : 0.0030 : placebo onset rate (1/h), t1/2 ~10 days
TPLAC    : 1e9    : time trial starts (h)
// ---------- SUDEP (illustrative, Harden 2017) ----------
HS0      : 0.30   : SUDEP rate without GTCS (per 1000 patient-years)
HS1      : 1.50   : SUDEP log-GTCS slope (per 1000 patient-years)
// ---------- status epilepticus ----------
SE_MODE  : 0      : 1 = simulate an SE episode starting at time 0
H0_SE    : 2.25   : spontaneous SE termination hazard at onset (1/h), fitted Alldredge placebo
TAU_SE   : 0.50   : decay time of spontaneous termination (h)
HMAX_SE  : 6.00   : termination hazard when drug effect exceeds threshold (1/h)
THSE     : 1.00   : patient SE threshold
WSE      : 0.10   : width of the termination sigmoid
A_BZD    : 1.55   : weight of GABA-A potentiation in SE, fitted Alldredge 2001
A_SV2A_SE: 0.75   : weight of SV2A occupancy in SE (fitted ESETT; = A_SV2A is the common-currency hypothesis)
KINT     : 0.70   : GABA-A internalisation rate during SE (1/h)
KREC     : 0.20   : GABA-A recovery rate after SE (1/h)

$CMT @annotated
VPA_GUT  : VPA gut (mg)
VPA_C    : VPA central, total (mg)
LEV_GUT  : LEV gut (mg)
LEV_C    : LEV central (mg)
LEV_P    : LEV peripheral (mg)
LEV_E    : LEV brain effect site (mg/L)
CBZ_GUT  : CBZ gut (mg)
CBZ_C    : CBZ central (mg)
CBZE_C   : CBZ-10,11-epoxide (mg)
ENZ      : CYP3A4/UGT induction (fold)
LTG_GUT  : LTG gut (mg)
LTG_C    : LTG central (mg)
LZP_C    : lorazepam central (mg)
LZP_P    : lorazepam peripheral (mg)
LZP_E    : lorazepam effect site (ug/L)
EVE_GUT  : everolimus gut (mg)
EVE_C    : everolimus central (mg)
MTOR     : mTORC1 activity (relative)
VEFF     : VPA GABAergic effect (0-1)
PGP      : BBB P-glycoprotein (relative)
PLAC     : placebo reduction (0-1)
CUMSZ    : expected cumulative seizures
CUMSUDEP : cumulative SUDEP hazard
GABAA    : synaptic GABA-A receptor fraction
SEON     : probability SE ongoing

$MAIN
F_VPA_GUT = F_VPA;
F_LEV_GUT = F_LEV;
F_CBZ_GUT = F_CBZ;
F_LTG_GUT = F_LTG;
ENZ_0  = 1.0;
MTOR_0 = 1.0;
PGP_0  = PGP0;
GABAA_0 = 1.0;
SEON_0 = (SE_MODE > 0.5) ? 1.0 : 0.0;

$ODE
// ---- plasma concentrations ----
double oC_VPA  = VPA_C / V_VPA;
double bq     = KD_VPA + BMAX_VPA - oC_VPA;
double oCU_VPA = 0.5 * (-bq + sqrt(bq*bq + 4.0*oC_VPA*KD_VPA));
if (oCU_VPA < 0) oCU_VPA = 0;
double oC_LEV  = LEV_C / V1_LEV;
double oC_CBZ  = CBZ_C / V_CBZ;
double oC_CBZE = CBZE_C / V_CBZE;
double oC_LTG  = LTG_C / V_LTG;
double oC_LZP  = 1000.0 * LZP_C / V1_LZP;
double oC_EVE  = 1000.0 * EVE_C / V_EVE;
double ENZp   = ENZ > 0 ? ENZ : 0;

// ---- clearances with interactions ----
double CLU_V  = CLU_VPA * pow(ENZp, XI_VPA);
double CL_C   = CL0_CBZ * ENZp;
double CL_E   = CL_CBZE * (1.0 - 0.5 * oC_VPA/(oC_VPA + 30.0));   // VPA inhibits epoxide hydrolase
double CL_L   = CL0_LTG * pow(ENZp, XI_LTG) * (1.0 - IMAX_VL * oC_VPA/(EC50_VL + oC_VPA));
double CL_LV  = CL_LEV * CRCL / 100.0;
double IND    = 1.0 + EMAX_IND * oC_CBZ/(EC50_IND + oC_CBZ);

// ---- BBB P-gp partition ----
double PGPp   = PGP > 0 ? PGP : 0;
double KP_CBZ = 1.0/(1.0 + PG_CBZ*(PGPp - 1.0));
double KP_LTG = 1.0/(1.0 + PG_LTG*(PGPp - 1.0));
double KP_LEV = 1.0/(1.0 + PG_LEV*(PGPp - 1.0));
double KP_VPA = 1.0/(1.0 + PG_VPA*(PGPp - 1.0));

// ---- target engagement ----
double CB_NC  = KP_CBZ * (FU_CBZ*oC_CBZ + REL_CBZE*FU_CBZE*oC_CBZE);
double CB_NL  = KP_LTG * FU_LTG * oC_LTG;
double E_NC   = CB_NC/(EC50_NAV_CBZ + CB_NC);
double E_NL   = CB_NL/(EC50_NAV_LTG + CB_NL);
double oE_NAV  = 1.0 - (1.0 - E_NC)*(1.0 - E_NL);
double CB_LEV = KP_LEV * (LEV_E > 0 ? LEV_E : 0);
double oE_SV2A = CB_LEV/(IC50_SV2A + CB_LEV);
double CB_VPA = KP_VPA * oCU_VPA;
double vp     = pow(CB_VPA, N_VPA);
double VTGT   = vp/(pow(EC50_VPA, N_VPA) + vp);
double OCC_LZP= (LZP_E > 0 ? LZP_E : 0)/(EC50_LZP + (LZP_E > 0 ? LZP_E : 0));
double INH_MT = IMAX_EVE * oC_EVE/(IC50_EVE + oC_EVE);

// ---- seizure hazard ----
double DTH    = A_NAV*M_NAV*oE_NAV + A_SV2A*M_SV2A*oE_SV2A + A_GABA*M_GABA*VEFF;
double MTF    = (1.0 - FMT) + FMT*MTOR;
double RATEB  = LAM0 * exp(-DTH/SIG) * MTF;            // per 28 d, biological
double RATE   = RATEB * (1.0 - PLAC);                   // per 28 d, observed
double TRIAL  = (SOLVERTIME >= TPLAC) ? 1.0 : 0.0;
double GTCYR  = FGTC * RATE * 365.25/28.0;
double HSUD   = (HS0 + HS1*log(1.0 + GTCYR)) / 1000.0 / 8766.0;   // per h

// ---- status epilepticus ----
double DTH_SE = A_BZD*OCC_LZP*GABAA + A_SV2A_SE*oE_SV2A;
double H_SP   = H0_SE * exp(-SOLVERTIME/TAU_SE);
double H_DR   = HMAX_SE/(1.0 + exp(-(DTH_SE - THSE)/WSE));

// ---- PK ----
dxdt_VPA_GUT = -KA_VPA*VPA_GUT;
dxdt_VPA_C   =  KA_VPA*VPA_GUT - CLU_V*oCU_VPA;

dxdt_LEV_GUT = -KA_LEV*LEV_GUT;
dxdt_LEV_C   =  KA_LEV*LEV_GUT - (CL_LV/V1_LEV)*LEV_C - (Q_LEV/V1_LEV)*LEV_C + (Q_LEV/V2_LEV)*LEV_P;
dxdt_LEV_P   =  (Q_LEV/V1_LEV)*LEV_C - (Q_LEV/V2_LEV)*LEV_P;
dxdt_LEV_E   =  KEO_LEV*(oC_LEV - LEV_E);

dxdt_CBZ_GUT = -KA_CBZ*CBZ_GUT;
dxdt_CBZ_C   =  KA_CBZ*CBZ_GUT - CL_C*oC_CBZ;
dxdt_CBZE_C  =  FM_E*CL_C*oC_CBZ - CL_E*oC_CBZE;
dxdt_ENZ     =  KENZ*(IND - ENZ);

dxdt_LTG_GUT = -KA_LTG*LTG_GUT;
dxdt_LTG_C   =  KA_LTG*LTG_GUT - CL_L*oC_LTG;

dxdt_LZP_C   = -(CL_LZP/V1_LZP)*LZP_C - (Q_LZP/V1_LZP)*LZP_C + (Q_LZP/V2_LZP)*LZP_P;
dxdt_LZP_P   =  (Q_LZP/V1_LZP)*LZP_C - (Q_LZP/V2_LZP)*LZP_P;
dxdt_LZP_E   =  KEO_LZP*(oC_LZP - LZP_E);

dxdt_EVE_GUT = -KA_EVE*EVE_GUT;
dxdt_EVE_C   =  KA_EVE*EVE_GUT - (CL_EVE/V_EVE)*EVE_C;
dxdt_MTOR    =  KMT*((1.0 - INH_MT) - MTOR);

// ---- PD ----
dxdt_VEFF    =  KVE*(VTGT - VEFF);
dxdt_PGP     =  KPG*(PGP0*pow(RATEB/LAM0, GPG) - PGP);
dxdt_PLAC    =  KPL*(PMAX*TRIAL - PLAC);
dxdt_CUMSZ   =  RATE/(28.0*24.0);
dxdt_CUMSUDEP=  HSUD;
dxdt_GABAA   =  SE_MODE*(-KINT*SEON*GABAA + KREC*(1.0 - GABAA)*(1.0 - SEON));
dxdt_SEON    = -SE_MODE*(H_SP + H_DR)*SEON;

$TABLE
double Cvpa  = VPA_C / V_VPA;
double bq2   = KD_VPA + BMAX_VPA - Cvpa;
double Cuvpa = 0.5 * (-bq2 + sqrt(bq2*bq2 + 4.0*Cvpa*KD_VPA));
double Ccbz  = CBZ_C / V_CBZ;
double Ccbze = CBZE_C / V_CBZE;
double Cltg  = LTG_C / V_LTG;
double Clev  = LEV_C / V1_LEV;
double Clzp  = 1000.0 * LZP_C / V1_LZP;
double Ceve  = 1000.0 * EVE_C / V_EVE;
double kpc = 1.0/(1.0 + PG_CBZ*(PGP - 1.0));
double kpl = 1.0/(1.0 + PG_LTG*(PGP - 1.0));
double kpv = 1.0/(1.0 + PG_LEV*(PGP - 1.0));
double cnc = kpc*(FU_CBZ*Ccbz + REL_CBZE*FU_CBZE*Ccbze);
double cnl = kpl*FU_LTG*Cltg;
double enav = 1.0 - (1.0 - cnc/(EC50_NAV_CBZ + cnc))*(1.0 - cnl/(EC50_NAV_LTG + cnl));
double clev = kpv*(LEV_E > 0 ? LEV_E : 0);
double esv  = clev/(IC50_SV2A + clev);
double dth  = A_NAV*M_NAV*enav + A_SV2A*M_SV2A*esv + A_GABA*M_GABA*VEFF;
double rateb = LAM0*exp(-dth/SIG)*((1.0 - FMT) + FMT*MTOR);
double rate  = rateb*(1.0 - PLAC);
double cle = CL_CBZE * (1.0 - 0.5*Cvpa/(Cvpa + 30.0));
double cll = CL0_LTG * pow(ENZ, XI_LTG) * (1.0 - IMAX_VL*Cvpa/(EC50_VL + Cvpa));
double occ = (LZP_E > 0 ? LZP_E : 0)/(EC50_LZP + (LZP_E > 0 ? LZP_E : 0));
capture C_VPA = Cvpa;
capture CU_VPA = Cuvpa;
capture FU_VPA = (Cvpa > 1e-9) ? Cuvpa/Cvpa : KD_VPA/(KD_VPA + BMAX_VPA);
capture C_LEV = Clev;
capture C_CBZ = Ccbz;
capture C_CBZE = Ccbze;
capture C_LTG = Cltg;
capture C_LZP = Clzp;
capture C_EVE = Ceve;
capture CLLTG = cll;
capture CLCBZ = CL0_CBZ*ENZ;
capture E_NAV = enav;
capture E_SV2A = esv;
capture E_VPA = VEFF;
capture OCC_BZD = occ;
capture DTHR = dth;
capture RATE_BIO = rateb;
capture SZ28 = rate;
capture PCT_RED = 100.0*(1.0 - rate/LAM0);
capture SUDEP_1000PY = (HS0 + HS1*log(1.0 + FGTC*rate*365.25/28.0));
'

epi_mod <- function() {
  mcode_cache("epilepsy_qsp_v2", epi_code, quiet = TRUE, soloc = file.path(tempdir(), "epi_so"))
}
mod <- epi_mod()

# ─── Dosing helpers ───────────────────────────────────────────────────────────
## Oral maintenance regimen: total daily dose split BID from `start` (days).
oral <- function(drug, daily, start = 0, days = 365, per_day = 2) {
  if (daily <= 0) return(NULL)
  cmt <- c(VPA = "VPA_GUT", LEV = "LEV_GUT", CBZ = "CBZ_GUT", LTG = "LTG_GUT", EVE = "EVE_GUT")[[drug]]
  n <- round(days * per_day)
  data.frame(time = start * 24, cmt = cmt, amt = daily / per_day, ii = 24 / per_day,
             addl = n - 1, evid = 1, rate = 0)
}

## Lamotrigine titration per label: context "mono", "vpa" (with valproate) or "ind" (with inducer).
ltg_titration <- function(target, context = c("mono", "vpa", "ind"), start = 0, days = 365) {
  context <- match.arg(context)
  steps <- switch(context,
    mono = list(c(25, 14), c(50, 14)),
    vpa  = list(c(12.5, 14), c(25, 14)),
    ind  = list(c(50, 14), c(100, 14)))
  inc <- switch(context, mono = 50, vpa = 25, ind = 100)
  d <- steps[[2]][1]
  while (d < target) { d <- min(target, d + inc); steps[[length(steps) + 1]] <- c(d, 7) }
  steps[[length(steps)]][2] <- 0
  out <- list(); t <- start
  for (s in steps) {
    dur <- if (s[2] > 0) s[2] else (start + days - t)
    if (dur <= 0) break
    out[[length(out) + 1]] <- oral("LTG", s[1], start = t, days = dur)
    t <- t + dur
  }
  do.call(rbind, out)
}

## Carbamazepine titration (200 mg/d steps every 4 days to target).
cbz_titration <- function(target, start = 0, days = 365) {
  out <- list(); t <- start; d <- 200
  while (d < target) { out[[length(out) + 1]] <- oral("CBZ", d, start = t, days = 4); t <- t + 4; d <- d + 200 }
  out[[length(out) + 1]] <- oral("CBZ", target, start = t, days = start + days - t)
  do.call(rbind, out)
}

## IV bolus/infusion. LZP and LEV IV (time in hours from SE onset or day*24).
iv <- function(drug, amt, time_h, dur_h = 0) {
  cmt <- c(LZP = "LZP_C", LEV = "LEV_C")[[drug]]
  data.frame(time = time_h, cmt = cmt, amt = amt, ii = 0, addl = 0, evid = 1,
             rate = if (dur_h > 0) amt / dur_h else 0)
}

## Combine event pieces and run one patient.
regimen <- function(...) {
  p <- Filter(Negate(is.null), list(...))
  if (!length(p)) return(NULL)
  e <- do.call(rbind, p); e$ID <- 1
  e[order(e$time), ]
}

sim1 <- function(events = NULL, days = 365, delta = 24, param = list(), m = mod, end = NULL) {
  if (length(param)) m <- update(m, param = param)
  end <- if (is.null(end)) days * 24 else end
  out <- if (is.null(events)) mrgsim_df(m, end = end, delta = delta, obsonly = TRUE)
         else mrgsim_df(m, data = events, end = end, delta = delta, obsonly = TRUE)
  out$day <- out$time / 24
  out
}

# ─── Virtual populations ──────────────────────────────────────────────────────
## Shared disease distribution. Each population differs only in how patients are
## selected (inclusion on baseline counts), mirroring the trials.
POP <- list(
  lam_med = 1.6,  lam_sd = 1.80,      # newly diagnosed untreated rate per 28 d
  sig_sd  = 1.68, rho = 0.45,         # intrinsic severity (log-SD) and corr with log LAM0
  m_sd    = 0.86,                     # mechanism-specific sensitivity (log-SD)
  pgp_sd  = 0.25,                     # baseline P-gp (log-SD)
  pl_a    = 0.25, pl_b = 3.2,         # placebo PMAX ~ Beta(a, b)
  fmt_a   = 1.0,  fmt_b = 2.0,        # TSC mTOR-dependent fraction ~ Beta(a, b)
  knb     = 20,                       # negative-binomial size for seizure counts
  pk_cv   = 0.25)                     # IIV on clearances

epi_vpop <- function(n, seed = 1, pop = POP, tsc = FALSE) {
  pr <- as.list(param(mod))
  set.seed(seed)
  z1 <- rnorm(n); z2 <- rnorm(n)
  data.frame(
    ID = seq_len(n),
    LAM0 = pop$lam_med * exp(pop$lam_sd * z1),
    SIG  = exp(pop$sig_sd * (pop$rho * z1 + sqrt(1 - pop$rho^2) * z2)),
    M_NAV = exp(pop$m_sd * rnorm(n)), M_SV2A = exp(pop$m_sd * rnorm(n)),
    M_GABA = exp(pop$m_sd * rnorm(n)),
    PGP0 = exp(pop$pgp_sd * rnorm(n)),
    PMAX = rbeta(n, pop$pl_a, pop$pl_b),
    FMT  = if (tsc) rbeta(n, pop$fmt_a, pop$fmt_b) else 0,
    CLU_VPA = pr$CLU_VPA * exp(pop$pk_cv * rnorm(n)),
    CL_LEV  = pr$CL_LEV * exp(pop$pk_cv * rnorm(n)),
    CL0_CBZ = pr$CL0_CBZ * exp(pop$pk_cv * rnorm(n)),
    CL0_LTG = pr$CL0_LTG * exp(pop$pk_cv * rnorm(n)),
    CL_EVE  = pr$CL_EVE * exp(pop$pk_cv * rnorm(n)))
}

## Run a population on one regimen. Events are replicated per ID.
sim_pop <- function(idata, events, end_days, delta = 24, param = list(), m = mod) {
  if (length(param)) m <- update(m, param = param)
  if (is.null(events)) {
    return(mrgsim_df(m, idata = idata, end = end_days * 24, delta = delta, obsonly = TRUE))
  }
  ev <- do.call(rbind, lapply(idata$ID, function(i) transform(events, ID = i)))
  ev <- ev[order(ev$ID, ev$time), ]
  d <- left_join(ev, idata, by = "ID")
  mrgsim_df(m, data = d, end = end_days * 24, delta = delta, obsonly = TRUE)
}

## Expected seizure count between two days for each ID.
win_count <- function(out, d1, d2) {
  a <- out[abs(out$time - d1 * 24) < 1e-6, c("ID", "CUMSZ")]
  b <- out[abs(out$time - d2 * 24) < 1e-6, c("ID", "CUMSZ")]
  m <- merge(a, b, by = "ID"); setNames(m$CUMSZ.y - m$CUMSZ.x, m$ID)[as.character(sort(m$ID))]
}
rnb <- function(mu, k = POP$knb) rnbinom(length(mu), size = k, mu = pmax(mu, 1e-12))

# ─── Adjunctive-therapy RCT engine (refractory focal epilepsy) ────────────────
## Background: CBZ (an inducer, as in the 1990s trials). Screening uses typical-PK
## background exposure; included patients are then simulated in full.
epi_trial <- function(arms, n_screen = 20000, n_max = 500, base_wk = 12, min_base = 12,
                      treat_days = 126, eval_from = 0, bg_cbz = 800, tsc = FALSE, seed = 11,
                      pop = POP) {
  vp <- epi_vpop(n_screen, seed = seed, pop = pop, tsc = tsc)
  run_in <- 56; t0 <- run_in + base_wk * 7
  bg <- if (bg_cbz > 0) cbz_titration(bg_cbz, start = 0, days = t0 + treat_days + 1) else NULL
  typ <- sim1(regimen(bg), days = t0, param = list())
  ss <- typ[nrow(typ), ]
  dth_bg <- with(ss, c(nav = E_NAV, sv = E_SV2A, v = E_VPA))
  pr <- as.list(param(mod))
  lam_bg <- with(vp, LAM0 * exp(-(pr$A_NAV * M_NAV * dth_bg[["nav"]] + pr$A_SV2A * M_SV2A * dth_bg[["sv"]] +
                                  pr$A_GABA * M_GABA * dth_bg[["v"]]) / SIG))
  set.seed(seed + 1)
  base_cnt <- rnb(lam_bg * base_wk / 4)
  keep <- which(base_cnt >= min_base)
  if (length(keep) > n_max) keep <- keep[seq_len(n_max)]
  inc <- vp[keep, ]; inc$ID <- seq_len(nrow(inc)); base <- base_cnt[keep]
  res <- list()
  for (nm in names(arms)) {
    a <- arms[[nm]]
    ev_add <- a$events(t0)
    ev <- regimen(bg, ev_add)
    out <- sim_pop(inc, ev, end_days = t0 + treat_days, param = c(list(TPLAC = t0 * 24), a$param))
    mu <- win_count(out, t0 + eval_from, t0 + treat_days)
    set.seed(seed + 100 + match(nm, names(arms)))
    cnt <- rnb(mu)
    r_base <- base / (base_wk * 7) * 28
    r_trt  <- cnt / (treat_days - eval_from) * 28
    red <- 100 * (1 - r_trt / r_base)
    res[[nm]] <- data.frame(arm = nm, ID = inc$ID, base28 = r_base, trt28 = r_trt, red = red,
                            resp = red >= 50, sfree = cnt == 0)
  }
  list(res = do.call(rbind, res), n = nrow(inc), screen = n_screen)
}

trial_summary <- function(tr) {
  tr$res %>% group_by(arm) %>%
    summarise(n = n(), responder = 100 * mean(resp), median_red = median(red),
              seizure_free = 100 * mean(sfree), .groups = "drop")
}

# ─── Newly diagnosed epilepsy: seizure freedom on successive drugs ───────────
## sf_window: 12 months after a 3-month titration/adjustment period.
epi_newdx <- function(drug1, drug2 = NULL, n = 1000, seed = 21, pop = POP,
                      sf_from = 90, sf_days = 365, param = list()) {
  vp <- epi_vpop(n, seed = seed, pop = pop)
  end1 <- sf_from + sf_days
  o1 <- sim_pop(vp, drug1(0, end1), end_days = end1, param = param)
  set.seed(seed + 1)
  c1 <- rnb(win_count(o1, sf_from, end1))
  sf1 <- c1 == 0
  out <- list(sf1 = mean(sf1), n = n)
  if (!is.null(drug2)) {
    fail <- vp[!sf1, ]
    o2 <- sim_pop(fail, drug2(0, end1), end_days = end1, param = param)
    set.seed(seed + 2)
    c2 <- rnb(win_count(o2, sf_from, end1))
    out$sf2_among_fail <- mean(c2 == 0)
    out$sf_cum <- mean(sf1) + (1 - mean(sf1)) * out$sf2_among_fail
  }
  out$detail <- data.frame(vp, sf1 = sf1)
  out
}

# ─── Status epilepticus engine ────────────────────────────────────────────────
## Returns the population survival S(t) = mean P(SE ongoing) and mean target engagement.
## Termination among patients still seizing at treatment time t_tx, assessed at t_ev:
## 1 - S(t_ev)/S(t_tx)  (se_cond).
SEPOP <- list(th_med = 1.0, th_sd = 0.9)
epi_se <- function(events, n = 400, end_h = 3, seed = 31, sepop = SEPOP, param = list()) {
  set.seed(seed)
  pr <- as.list(param(mod))
  id <- data.frame(ID = seq_len(n), THSE = sepop$th_med * exp(sepop$th_sd * rnorm(n)),
                   CL_LEV = pr$CL_LEV * exp(POP$pk_cv * rnorm(n)),
                   CL_LZP = pr$CL_LZP * exp(POP$pk_cv * rnorm(n)))
  p <- c(list(SE_MODE = 1), param)
  out <- sim_pop(id, events, end_days = end_h / 24, delta = 1/60, param = p)
  out %>% group_by(time) %>% summarise(S = mean(SEON), occ = mean(OCC_BZD), gabaa = mean(GABAA),
                                       esv = mean(E_SV2A), lzp = mean(C_LZP), lev = mean(C_LEV),
                                       .groups = "drop") %>% mutate(p_term = 1 - S)
}
se_at <- function(se, t) se$p_term[which.min(abs(se$time - t))]
se_cond <- function(se, t_tx, t_ev) {
  S <- function(t) se$S[which.min(abs(se$time - t))]
  1 - S(t_ev) / S(t_tx)
}

# ─── Ten treatment scenarios for one typical patient ─────────────────────────
## Typical newly diagnosed focal epilepsy patient: LAM0 4/28 d, SIG 1.
epi_scenarios <- function(days = 365, lam0 = 4) {
  p0 <- list(LAM0 = lam0)
  sc <- list(
    "1 Untreated"              = list(ev = NULL, p = p0),
    "2 CBZ 600 mg/d"           = list(ev = regimen(cbz_titration(600, days = days)), p = p0),
    "3 LTG 200 mg/d"           = list(ev = regimen(ltg_titration(200, "mono", days = days)), p = p0),
    "4 LEV 2000 mg/d"          = list(ev = regimen(oral("LEV", 2000, days = days)), p = p0),
    "5 VPA 1000 mg/d"          = list(ev = regimen(oral("VPA", 1000, days = days)), p = p0),
    "6 VPA 1000 + LTG 100"     = list(ev = regimen(oral("VPA", 1000, days = days), ltg_titration(100, "vpa", days = days)), p = p0),
    "7 CBZ 800 + LTG 400"      = list(ev = regimen(cbz_titration(800, days = days), ltg_titration(400, "ind", days = days)), p = p0),
    "8 Refractory: CBZ + LEV 3000" = list(ev = regimen(cbz_titration(800, days = days), oral("LEV", 3000, days = days)),
                                         p = list(LAM0 = 12, SIG = 2.5, PGP0 = 1.5)),
    "9 TSC: CBZ + everolimus 5 mg" = list(ev = regimen(cbz_titration(800, days = days), oral("EVE", 5, days = days, per_day = 1)),
                                         p = list(LAM0 = 12, SIG = 2.5, FMT = 0.6)),
    "10 TSC: CBZ alone"        = list(ev = regimen(cbz_titration(800, days = days)),
                                      p = list(LAM0 = 12, SIG = 2.5, FMT = 0.6)))
  do.call(rbind, lapply(names(sc), function(nm) {
    o <- sim1(sc[[nm]]$ev, days = days, delta = 6, param = sc[[nm]]$p)
    o$scenario <- nm; o
  }))
}

## Status epilepticus protocol scenario (time in hours from onset).
epi_se_protocol <- function(t_bzd = 0.5, lzp_mg = 4, t_lev = 1.0, lev_mgkg = 60, wt = 70, end_h = 3, n = 400) {
  ev <- regimen(if (lzp_mg > 0) iv("LZP", lzp_mg, t_bzd) else NULL,
                if (lev_mgkg > 0) iv("LEV", min(4500, lev_mgkg * wt), t_lev, dur_h = 10/60) else NULL)
  epi_se(ev, n = n, end_h = end_h)
}

# ─── Script entry point ───────────────────────────────────────────────────────
if (sys.nframe() == 0L) {
  out <- epi_scenarios()
  last <- out %>% group_by(scenario) %>% filter(day >= 300) %>%
    summarise(seiz_28d = mean(SZ28), pct_red = mean(PCT_RED),
              CBZ = mean(C_CBZ), LTG = mean(C_LTG), LEV = mean(C_LEV), VPA = mean(C_VPA),
              E_NAV = mean(E_NAV), E_SV2A = mean(E_SV2A), E_VPA = mean(E_VPA),
              MTOR = mean(MTOR), PGP = mean(PGP), .groups = "drop")
  print(as.data.frame(last), digits = 3)
  se <- epi_se_protocol()
  cat(sprintf("\nSE: lorazepam 4 mg at 30 min, LEV 60 mg/kg at 60 min -> of patients seizing at 30 min, %.0f%% stopped by 60 min and %.0f%% by 120 min\n",
              100 * se_cond(se, 0.5, 1.0), 100 * se_cond(se, 0.5, 2.0)))
}
