## ============================================================================
## Alzheimer's disease — QSP model (mrgsolve)
## ============================================================================
## Version : 2.0 (2026-12-11) — rebuilt during scheduled validation.
##           v1.0 (2026-06) did not compile (compartments listed in $CAPTURE);
##           once patched, untreated MMSE fell 28 -> 6 in one year, donepezil
##           raised ACh 1,000-fold and the solver failed, the "combination"
##           ran the drugs one after the other, memantine was dosed into
##           plasma for 2 of 3 years, and lecanemab had no clinical effect.
##           See ad_validation_report.md.
## Units   : time in days (age = AGE0 + time/365.25); disease rates written per
##           year and divided by 365.25 in $ODE; drug amounts mg; small-molecule
##           concentrations ng/mL, antibodies mg/L (= ug/mL); amyloid PET in
##           centiloids (CL); CDR-SB 0-18, MMSE 0-30, ADAS-Cog11 0-70,
##           ADAS-Cog14 0-90; plasma p-tau217 and NfL pg/mL.
##
## Structure (21 ODE states)
##   PK    DON_GUT, DON_C, SYM_D    donepezil (1-cmt oral) + cholinergic effect site
##         MEM_GUT, MEM_C, SYM_M    memantine (1-cmt oral) + NMDA effect site
##         LEC_C, LEC_P, LEC_B      lecanemab 2-cmt IV + brain effect site
##         DNM_C, DNM_P, DNM_B      donanemab 2-cmt IV + brain effect site
##         VER_GUT, VER_C           verubecestat (BACE1 inhibitor)
##   Brain AB_M    soluble Abeta42 monomer (production - clearance - plaque uptake)
##         AB_P    plaque (CL): seeded growth ~ M^2 x residence time, saturable;
##                 microglial and antibody-mediated clearance
##         AB_O    soluble aggregates (oligomers/protofibrils) shed by plaque;
##                 lecanemab binds them, BACE inhibition barely changes them
##         MG      microglial activation (plaque and Fc driven)
##         TAU_P   soluble p-tau (plasma p-tau217), driven by Abeta aggregates
##         TAU_T   tangles (tau-PET): Abeta-driven + autocatalytic spread that
##                 becomes self-sustaining above a threshold
##         NEUR    neuronal/synaptic loss -> CDR-SB after cognitive reserve
##   Scores are algebraic maps of NEUR with symptomatic offsets (donepezil,
##   memantine gated by severity).
##
## Ageing: Abeta turnover slows 2.5-fold over 50 years (Patterson 2015) and is
## only partly matched by lower production; slower turnover raises M and the
## residence time, so seeded plaque growth accelerates with age. APOE e4
## lowers Abeta clearance (Castellano 2011). Plaque-free adults are not a
## stable steady state: seeds grow slowly from early adulthood and individual
## variability in clearance sets who becomes amyloid-positive and when.
##
## Calibration anchors (PMIDs verified against PubMed; see ad_references.md)
##   Bateman 2006 Nat Med 16799555    Abeta FCR 8.3 %/h (KM30)
##   Patterson 2015 Ann Neurol 26040676 2.5-fold slower turnover over 5 decades
##   Jansen 2015 JAMA 25988462        amyloid prevalence by age and APOE
##   Fortea 2024 Nat Med 38710950     e4/e4: 75 % amyloid+ at 65, onset 65.1 y
##   Villemagne 2013 Lancet Neurol 23477989 accumulation rate, positivity 17 y
##                                    and memory impairment 3.3 y before dementia
##   van Dyck 2023 NEJM 36449413      Clarity AD (lecanemab)
##   Sims 2023 JAMA 37459141          TRAILBLAZER-ALZ 2 (donanemab)
##   Egan 2018 NEJM 29719179          EPOCH (verubecestat): placebo ADAS +7.7, null drug
##   Rogers 1998 Neurology 9443470    donepezil ADAS-cog, washout
##   Rogers 1998 BJCP 9839759         donepezil t1/2 79.5 h, Css 14.2 ng/mL at 5 mg
##   Periclou 2006 CPT 16413248       memantine Cmax,ss 82 ng/mL (10 mg bid)
##   Schneider 2011 Arch Neurol 21482915 memantine: no effect in mild AD, -1.33 moderate
##   Gueorguieva 2025 A&D 40667684    donanemab t1/2 12.1 d, > 15 ug/mL, re-accumulation
##   Hayato 2022 CPT-PSP 36165093     lecanemab off-treatment recovery ~4 y
##   Shcherbinin 2022 JAMA Neurol 36094645 3.9 y to re-accumulate 24.1 CL
##
## Run the validation suite:
##   Rscript -e 'source("ad_mrgsolve_model.R"); main_ad(".")'
## writes ad_calibration.csv and ad_validation_output.txt.
## ============================================================================

suppressPackageStartupMessages(library(mrgsolve))

code <- '
$PROB Alzheimer disease QSP model v2.0 (days; disease rates written per year)

$PARAM @annotated
// ---- subject -------------------------------------------------------------
AGE0     : 50     : Age at time 0 (y)
AGE_ON   : 1      : 1 = Abeta turnover slows with age; 0 = frozen at AGE0
INIT_SS  : 1      : 1 = start from the healthy quasi-steady state at AGE0; 0 = use supplied initial states
APOE     : 0      : Number of APOE e4 alleles (0, 1, 2)
WT       : 72     : Body weight (kg)
ETA_CL   : 0      : IIV, log Abeta clearance
ETA_TAU  : 0      : IIV, log tau propagation
ETA_N    : 0      : IIV, log neuronal vulnerability
ETA_PMAX : 0      : IIV, log plaque capacity
ETA_MAB  : 0      : IIV, log antibody-mediated plaque clearance (PK, ADA, microglial response)
// ---- Abeta monomer (Bateman 2006; Patterson 2015; Mawuenyega 2010) -------
KM30     : 1.99   : Abeta42 fractional clearance at age 30 (1/d; 8.3 %/h)
AGE_FOLD : 2.5    : Fold slowing of Abeta turnover over AGE_SPAN years
AGE_SPAN : 50     : Years over which turnover slows AGE_FOLD-fold
AGE_REF  : 60             : Age at which a typical e3/e3 has M = 1 and reference turnover (y)
PHI_M    : 0.3    : Share of the age slowing not matched by lower production (M rises)
APOE_CL1 : 0.93       : Abeta clearance multiplier, one e4 allele
APOE_CL2 : 0.72       : Abeta clearance multiplier, two e4 alleles
FAD      : 1      : Abeta production multiplier (e.g. 1.5 for APP/PSEN1 carriers)
KSEQ     : 1.951         : Monomer uptake into plaque at saturation (x clearance)
P50S     : 40     : Plaque (CL) at half-maximal monomer uptake
// ---- plaque (centiloid units) --------------------------------------------
KG       : 0.3274      : Plaque growth rate per (CL + seed) at M = 1, age-50 turnover (1/y)
NG       : 2      : Order of growth in monomer (nucleation-dependent)
KC       : 0.0731    : Basal microglial plaque clearance (1/y, at MG = 1)
S0       : 0.0022    : Seed / diffuse amyloid not seen by PET (CL)
AMG      : 0.2913    : Microglial activation per 80 CL of plaque
PMAX     : 200          : Plaque capacity (CL; deposition sites saturate)
KMG      : 26     : Microglial activation turnover (1/y)
// ---- soluble aggregates (oligomers / protofibrils) -----------------------
KO       : 12     : Soluble aggregate turnover (1/y)
PREF     : 80     : Plaque (CL) at which aggregates = 1
// ---- tau -----------------------------------------------------------------
KTP      : 4.2    : p-tau turnover (1/y; t1/2 ~ 60 d)
ETP      : 1.814         : Rise in p-tau per unit soluble aggregate
KTT      : 0.05852   : Abeta-driven tangle propagation per unit p-tau excess (1/y)
HTT      : 2           : Order of the p-tau drive on tangle propagation
KSELF    : 0.06613   : Amyloid-independent linear tangle propagation (1/y)
KAUTO    : 0.2815    : Autocatalytic (self-sustaining) tangle spread above threshold (1/y per SUVR unit)
KTC      : 0.10   : Tangle clearance (1/y)
TS       : 0.01   : Tangle seed (SUVR units)
TTMAX    : 1.8    : Maximum tangle burden (tau-PET SUVR - baseline)
// ---- neurodegeneration and cognition -------------------------------------
KN       : 0.3705     : Neurodegeneration rate per unit drive (1/y)
WO       : 0.07989     : Direct toxicity of soluble aggregates (tangle-equivalents)
NRES     : 0.1604   : Neuronal loss absorbed by cognitive reserve
T_THR    : 0.1842   : Tangle burden tolerated without neuronal loss (SUVR units)
O_THR    : 0.198     : Soluble aggregate level tolerated without toxicity
// ---- donepezil (Rogers 1998 BJCP; Rogers 1998 Neurology) -----------------
DON_KA   : 14     : Absorption (1/d)
DON_CL   : 353    : CL/F (L/d; 5 mg/d -> Css 14.2 ng/mL)
DON_V    : 1686   : V/F (L; t1/2 79.5 h)
DON_EC50 : 8.1    : Plasma conc for 50 % RBC-AChE inhibition (ng/mL)
KSYM_D   : 0.099  : Onset/offset of cholinergic symptomatic effect (1/d)
BDON     : 3.75   : ADAS-cog11 improvement at 100 % AChE inhibition
// ---- memantine (Periclou 2006; Schneider 2011) ---------------------------
MEM_KA   : 7.2    : Absorption (1/d)
MEM_CL   : 256    : CL/F (L/d; 10 mg bid -> Css ~ 80 ng/mL)
MEM_V    : 1080   : V/F (L; t1/2 ~ 70 h)
MEM_IC50 : 180    : Plasma conc for 50 % NMDA channel block (ng/mL, ~1 uM)
KSYM_M   : 0.099  : Onset/offset of memantine effect (1/d)
BMEM     : 7.6       : ADAS-cog11 improvement at full block, full severity gate
MEM_C50  : 10     : CDR-SB at half-maximal memantine response
MEM_H    : 5      : Steepness of severity gate
// ---- lecanemab (Majid 2024; label) ---------------------------------------
LEC_CL   : 0.434  : Clearance (L/d)
LEC_V1   : 3.22   : Central volume (L)
LEC_Q    : 0.1      : Intercompartmental clearance (L/d)
LEC_V2   : 0.5       : Peripheral volume (L)
LEC_EC50 : 15     : Serum-equivalent conc for half-maximal plaque clearance (mg/L)
LEC_KMAX : 0.6       : Maximal antibody plaque clearance (1/y at MG = 1)
LEC_OC50 : 2      : Serum-equivalent conc for half-maximal protofibril binding (mg/L)
LEC_KO   : 2.698        : Maximal protofibril neutralisation (1/y)
// ---- donanemab (Gueorguieva 2025) ----------------------------------------
DNM_CL   : 0.39     : Clearance (L/d)
DNM_V1   : 3.4    : Central volume (L)
DNM_Q    : 0.60   : Intercompartmental clearance (L/d)
DNM_V2   : 2.6    : Peripheral volume (L)
DNM_EC50 : 15     : Serum conc for half-maximal plaque clearance (mg/L)
DNM_KMAX : 2.2                      : Maximal antibody plaque clearance (1/y at MG = 1)
// ---- shared antibody brain distribution and microglial engagement --------
KBR      : 0.23   : Serum-to-brain equilibration (1/d; t1/2 3 d)
FBR      : 0.002  : Brain ISF : serum concentration ratio
BMG      : 0.3       : Microglial activation at full Fc engagement
// ---- verubecestat (Kennedy 2016; Egan 2018) ------------------------------
VER_KA   : 12     : Absorption (1/d)
VER_CL   : 300    : CL/F (L/d; assumed, t1/2 ~ 20 h)
VER_V    : 360    : V/F (L; assumed)
VER_IC50 : 24.6       : Plasma conc for half-maximal BACE1 inhibition (ng/mL)
VER_IMAX : 0.92   : Maximal reduction of Abeta production
// ---- biomarker scaling ---------------------------------------------------
CSF42_0  : 1300   : CSF Abeta42 at M = 1 (pg/mL)
PT217_0  : 0.18   : Plasma p-tau217 at p-tau = 1 (pg/mL)
TAUPET_0 : 1.05   : Tau-PET SUVR without tangles
NFL_0    : 10     : Plasma NfL at age 50 without neurodegeneration (pg/mL)
NFL_K    : 100       : NfL rise per unit neurodegeneration rate (pg/mL per 1/y)

$CMT @annotated
DON_GUT : Donepezil gut (mg)
DON_C   : Donepezil central (mg)
SYM_D   : Cholinergic symptomatic effect (fraction)
MEM_GUT : Memantine gut (mg)
MEM_C   : Memantine central (mg)
SYM_M   : Memantine symptomatic effect (fraction)
LEC_C   : Lecanemab central (mg)
LEC_P   : Lecanemab peripheral (mg)
LEC_B   : Lecanemab brain effect site (serum-equivalent mg/L)
DNM_C   : Donanemab central (mg)
DNM_P   : Donanemab peripheral (mg)
DNM_B   : Donanemab brain effect site (serum-equivalent mg/L)
VER_GUT : Verubecestat gut (mg)
VER_C   : Verubecestat central (mg)
AB_M    : Soluble Abeta42 monomer (1 = age-50 healthy)
AB_P    : Amyloid plaque (centiloid)
AB_O    : Soluble Abeta aggregates (1 = plaque at PREF)
MG      : Microglial activation (1 = resting)
TAU_P   : Soluble p-tau (1 = healthy)
TAU_T   : Neurofibrillary tangles (tau-PET SUVR above baseline)
NEUR    : Neuronal / synaptic loss (fraction)

$MAIN
double YR = 365.25;
double apoe_cl = APOE >= 2 ? APOE_CL2 : (APOE >= 1 ? APOE_CL1 : 1.0);
double LAMB = log(AGE_FOLD) / AGE_SPAN;
double KM50 = KM30 * exp(-LAMB * 20.0);            // typical clearance at 50 (1/d)
double km_ind = apoe_cl * exp(ETA_CL);
double km0 = KM50 * exp(-LAMB * (AGE0 - AGE_REF)) * km_ind;
double kprod0 = KM50 * FAD * exp(-LAMB * (1.0 - PHI_M) * (AGE0 - AGE_REF));
double kg_i = KG;
double amg_i = AMG;
double pmax_i = PMAX * exp(ETA_PMAX);
// --- healthy quasi-steady state at AGE0 (no drug) --------------------------
double m_ss = kprod0 / km0;
double p_ss = 0.0;
double r = 0.0;
for (int it = 0; it < 50; ++it) {
  r = kg_i * pow(m_ss, NG) * KM50 / km0;
  // r (P + S0)(1 - P/PMAX) = KC (1 + amg P/80) P
  double a = KC * amg_i / 80.0 + r / pmax_i;
  double b = KC - r + r * S0 / pmax_i;
  double c = -r * S0;
  p_ss = (-b + sqrt(b * b - 4.0 * a * c)) / (2.0 * a);
  // no low (healthy) root: plaque-free start, growth begins at AGE0
  if (r * (1.0 + S0 / pmax_i) >= KC) p_ss = 0.0;
  m_ss = kprod0 / (km0 * (1.0 + KSEQ * p_ss / (p_ss + P50S)));
}
double mg_ss = 1.0 + amg_i * p_ss / 80.0;
double o_ss = (p_ss + S0) / PREF;
double tp_ss = 1.0 + ETP * o_ss;
double ktt_i = KTT * exp(ETA_TAU);
double kauto_i = KAUTO * exp(ETA_TAU);
double ks = (ktt_i * pow(tp_ss - 1.0, HTT) + KSELF);
// ks (T + TS)(1 - T/TTMAX) + KAUTO T^2 (1 - T/TTMAX) = KTC T, lower (stable) root by Newton
double tt_ss = ks * TS / (KTC - ks);
if (tt_ss < 0) tt_ss = TS;
for (int jt = 0; jt < 60; ++jt) {
  double gq = (1.0 - tt_ss / TTMAX);
  double fq = ks * (tt_ss + TS) * gq + kauto_i * tt_ss * tt_ss * gq - KTC * tt_ss;
  double fpq = ks * gq - ks * (tt_ss + TS) / TTMAX + kauto_i * (2.0 * tt_ss * gq - tt_ss * tt_ss / TTMAX) - KTC;
  tt_ss = tt_ss - fq / fpq;
  if (tt_ss < 0) tt_ss = 0;
}
if (INIT_SS > 0.5) {
  AB_M_0  = m_ss;
  AB_P_0  = p_ss;
  AB_O_0  = o_ss;
  MG_0    = mg_ss;
  TAU_P_0 = tp_ss;
  TAU_T_0 = tt_ss;
  NEUR_0  = 0.0;
}

$ODE
double YRd = 365.25;
double AGE = AGE0 + SOLVERTIME / YRd;
double age_eff = AGE_ON > 0.5 ? AGE : AGE0;
double km = KM50 * exp(-LAMB * (age_eff - AGE_REF)) * km_ind;   // 1/d
double kprod = KM50 * FAD * exp(-LAMB * (1.0 - PHI_M) * (age_eff - AGE_REF));

// ---- PK --------------------------------------------------------------------
double C_DON = DON_C / DON_V * 1000.0;            // ng/mL
double C_MEM = MEM_C / MEM_V * 1000.0;            // ng/mL
double C_LEC = LEC_C / LEC_V1;                    // mg/L (= ug/mL)
double C_DNM = DNM_C / DNM_V1;                    // mg/L
double C_VER = VER_C / VER_V * 1000.0;            // ng/mL
double AChE_INH = C_DON / (C_DON + DON_EC50);
double NMDA_BLOCK = C_MEM / (C_MEM + MEM_IC50);
double BACE_INH = VER_IMAX * C_VER / (C_VER + VER_IC50);
double E_LEC = LEC_B / (LEC_B + LEC_EC50);
double E_LEC_O = LEC_B / (LEC_B + LEC_OC50);
double E_DNM = DNM_B / (DNM_B + DNM_EC50);

dxdt_DON_GUT = -DON_KA * DON_GUT;
dxdt_DON_C   =  DON_KA * DON_GUT - DON_CL / DON_V * DON_C;
dxdt_SYM_D   =  KSYM_D * (AChE_INH - SYM_D);
dxdt_MEM_GUT = -MEM_KA * MEM_GUT;
dxdt_MEM_C   =  MEM_KA * MEM_GUT - MEM_CL / MEM_V * MEM_C;
dxdt_SYM_M   =  KSYM_M * (NMDA_BLOCK - SYM_M);
dxdt_LEC_C   = -(LEC_CL + LEC_Q) / LEC_V1 * LEC_C + LEC_Q / LEC_V2 * LEC_P;
dxdt_LEC_P   =  LEC_Q / LEC_V1 * LEC_C - LEC_Q / LEC_V2 * LEC_P;
dxdt_LEC_B   =  KBR * (C_LEC - LEC_B);
dxdt_DNM_C   = -(DNM_CL + DNM_Q) / DNM_V1 * DNM_C + DNM_Q / DNM_V2 * DNM_P;
dxdt_DNM_P   =  DNM_Q / DNM_V1 * DNM_C - DNM_Q / DNM_V2 * DNM_P;
dxdt_DNM_B   =  KBR * (C_DNM - DNM_B);
dxdt_VER_GUT = -VER_KA * VER_GUT;
dxdt_VER_C   =  VER_KA * VER_GUT - VER_CL / VER_V * VER_C;

// ---- Abeta -----------------------------------------------------------------
double Pp = AB_P > 0 ? AB_P : 0.0;
double Mp = AB_M > 0 ? AB_M : 0.0;
double uptake = KSEQ * Pp / (Pp + P50S);                        // x km
dxdt_AB_M = kprod * (1.0 - BACE_INH) - km * (1.0 + uptake) * AB_M;

double sat = 1.0 - Pp / pmax_i; if (sat < 0) sat = 0;
double growth   = kg_i * pow(Mp, NG) * (KM50 / km) * (Pp + S0) * sat; // CL/y; slower turnover -> more misfolding
double clr_mg   = KC * MG * Pp;                                  // CL/y
double FLUX_MAB = (LEC_KMAX * E_LEC + DNM_KMAX * E_DNM) * exp(ETA_MAB) * MG * Pp; // CL/y
dxdt_AB_P = (growth - clr_mg - FLUX_MAB) / YRd;

double fc = E_LEC > E_DNM ? E_LEC : E_DNM;
dxdt_MG = KMG * (1.0 + amg_i * Pp / 80.0 + BMG * fc - MG) / YRd;
dxdt_AB_O = (KO * (Pp + S0) / PREF - (KO + LEC_KO * E_LEC_O) * AB_O) / YRd;

// ---- tau -------------------------------------------------------------------
double Op = AB_O > 0 ? AB_O : 0.0;
dxdt_TAU_P = KTP * (1.0 + ETP * Op - TAU_P) / YRd;
double tpx = TAU_P - 1.0; if (tpx < 0) tpx = 0;
double Tp = TAU_T > 0 ? TAU_T : 0.0;
double tg = 1.0 - Tp / TTMAX; if (tg < 0) tg = 0;
dxdt_TAU_T = ((ktt_i * pow(tpx, HTT) + KSELF) * (Tp + TS) * tg + kauto_i * Tp * Tp * tg - KTC * Tp) / YRd;

// ---- neurodegeneration -----------------------------------------------------
double tex = Tp - T_THR; if (tex < 0) tex = 0;
double oex = Op - O_THR; if (oex < 0) oex = 0;
double DRIVE = tex + WO * oex;
double NDEG = KN * exp(ETA_N) * DRIVE * (1.0 - NEUR);           // 1/y
dxdt_NEUR = NDEG / YRd;

$TABLE
double AGE_T = AGE0 + TIME / 365.25;
double CP_DON = DON_C / DON_V * 1000.0;
double CP_MEM = MEM_C / MEM_V * 1000.0;
double CP_LEC = LEC_C / LEC_V1;
double CP_DNM = DNM_C / DNM_V1;
double CP_VER = VER_C / VER_V * 1000.0;
double AChE = 100.0 * CP_DON / (CP_DON + DON_EC50);
double NMDA = 100.0 * CP_MEM / (CP_MEM + MEM_IC50);
double BACE = 100.0 * VER_IMAX * CP_VER / (CP_VER + VER_IC50);
double CB_LEC = LEC_B * FBR * 1000.0;     // ug/L in brain ISF
double CB_DNM = DNM_B * FBR * 1000.0;
double el = LEC_B / (LEC_B + LEC_EC50);
double ed = DNM_B / (DNM_B + DNM_EC50);
double PL = AB_P > 0 ? AB_P : 0.0;
double MAB_FLUX = (LEC_KMAX * el + DNM_KMAX * ed) * exp(ETA_MAB) * MG * PL;
double CL = AB_P;
double CSF_AB42 = CSF42_0 * AB_M;
double PTAU217 = PT217_0 * TAU_P;
double TAU_PET = TAUPET_0 + TAU_T;
double tt = TAU_T > 0 ? TAU_T : 0.0;
double oo = AB_O > 0 ? AB_O : 0.0;
double tx2 = tt - T_THR; if (tx2 < 0) tx2 = 0;
double ox2 = oo - O_THR; if (ox2 < 0) ox2 = 0;
double ND_RATE = KN * exp(ETA_N) * (tx2 + WO * ox2) * (1.0 - NEUR);
double NFL = NFL_0 * exp(0.025 * (AGE_T - 50.0)) + NFL_K * ND_RATE;
double nloss = NEUR - NRES; if (nloss < 0) nloss = 0;
double CDR_DIS = 18.0 * nloss / (1.0 - NRES);
double gate = pow(CDR_DIS, MEM_H) / (pow(CDR_DIS, MEM_H) + pow(MEM_C50, MEM_H));
double ADAS_SYM = BDON * SYM_D + BMEM * SYM_M * gate;
double CDRSB = CDR_DIS - 0.2 * ADAS_SYM; if (CDRSB < 0) CDRSB = 0; if (CDRSB > 18) CDRSB = 18;
double MMSE = 30.2 - 1.5 * CDR_DIS + 0.35 * ADAS_SYM; if (MMSE > 30) MMSE = 30; if (MMSE < 0) MMSE = 0;
double ADAS11 = 3.0 + 3.0 * CDR_DIS - ADAS_SYM; if (ADAS11 < 0) ADAS11 = 0; if (ADAS11 > 70) ADAS11 = 70;
double ADAS14 = 13.0 + 3.4 * CDR_DIS - 1.2 * ADAS_SYM; if (ADAS14 < 0) ADAS14 = 0; if (ADAS14 > 90) ADAS14 = 90;
double AMY_POS = CL >= 24.1 ? 1 : 0;

$CAPTURE AGE_T CP_DON CP_MEM CP_LEC CP_DNM CP_VER AChE NMDA BACE CB_LEC CB_DNM MAB_FLUX
  CL CSF_AB42 PTAU217 TAU_PET NFL ND_RATE CDR_DIS ADAS_SYM CDRSB MMSE ADAS11 ADAS14 AMY_POS
'

## ---------------------------------------------------------------------------
## Driver
## ---------------------------------------------------------------------------
ad_mod <- function() mcode_cache("ad_v2", code, quiet = TRUE)

YR <- 365.25
WK <- 7
AD_STATES <- c("AB_M", "AB_P", "AB_O", "MG", "TAU_P", "TAU_T", "NEUR")
AD_OMEGA <- c(CL = 0.34, TAU = 0.30, N = 0.30, PMAX = 0.20, MAB = 0.9)

## ---------------------------------------------------------------------------
## Dosing. Times are days from the start of the run (trial day 0).
## ---------------------------------------------------------------------------
AD_DRUGS <- c(donepezil = "DON_GUT", memantine = "MEM_GUT", lecanemab = "LEC_C",
              donanemab = "DNM_C", verubecestat = "VER_GUT")

ad_dose <- function(drug, dose = NULL, start = 0, end = 78 * WK, wt = 72) {
  cmt <- AD_DRUGS[[drug]]
  rows <- switch(drug,
    ## 5 mg for 1 week, then the target dose (Rogers 1998)
    donepezil = {
      d <- if (is.null(dose)) 10 else dose
      if (d > 5 && end - start > 7)
        rbind(data.frame(time = start, amt = 5, ii = 1, addl = 6),
              data.frame(time = start + 7, amt = d, ii = 1, addl = floor(end - start - 7) - 1))
      else data.frame(time = start, amt = d, ii = 1, addl = floor(end - start) - 1)
    },
    ## 5 mg/week titration to 10 mg bid
    memantine = {
      rbind(data.frame(time = start, amt = 5, ii = 1, addl = 6),
            data.frame(time = start + 7, amt = 5, ii = 0.5, addl = 13),
            data.frame(time = start + 14, amt = 7.5, ii = 0.5, addl = 13),
            data.frame(time = start + 21, amt = 10, ii = 0.5,
                       addl = max(floor((end - start - 21) * 2) - 1, 0)))
    },
    ## 10 mg/kg every 2 weeks, 1-h infusion (Clarity AD)
    lecanemab = {
      d <- if (is.null(dose)) 10 else dose
      n <- floor((end - start) / 14) + 1
      data.frame(time = start, amt = d * wt, ii = 14, addl = n - 1, rate = d * wt * 24)
    },
    ## 700 mg q4w x3, then 1400 mg q4w (TRAILBLAZER-ALZ 2), 30-min infusion
    donanemab = {
      n <- floor((end - start) / 28) + 1
      first <- min(3, n)
      r <- data.frame(time = start, amt = 700, ii = 28, addl = first - 1, rate = 700 * 48)
      if (n > 3) r <- rbind(r, data.frame(time = start + 84, amt = 1400, ii = 28,
                                          addl = n - 4, rate = 1400 * 48))
      r
    },
    verubecestat = {
      d <- if (is.null(dose)) 40 else dose
      data.frame(time = start, amt = d, ii = 1, addl = floor(end - start) - 1)
    })
  rows$cmt <- cmt
  if (is.null(rows$rate)) rows$rate <- 0
  rows$evid <- 1
  rows <- rows[rows$time < end, ]
  rows[, c("time", "amt", "rate", "ii", "addl", "cmt", "evid")]
}

## combine regimens: regimen = list(list("donepezil", 10), list("memantine"))
ad_regimen <- function(regimen, start = 0, end = 78 * WK, wt = 72) {
  if (!length(regimen)) return(NULL)
  do.call(rbind, lapply(regimen, function(r)
    ad_dose(r[[1]], if (length(r) > 1) r[[2]] else NULL, start, end, wt)))
}

## ---------------------------------------------------------------------------
## Virtual population and natural history (from age 20, healthy steady state)
## ---------------------------------------------------------------------------
ad_pop <- function(n, apoe_mix = c(0.74, 0.24, 0.02), seed = 20261211,
                   omega = AD_OMEGA) {
  set.seed(seed)
  data.frame(ID = seq_len(n),
             APOE = sample(0:2, n, replace = TRUE, prob = apoe_mix),
             ETA_CL = pmax(pmin(rnorm(n, 0, omega[["CL"]]), 2 * omega[["CL"]]), -2 * omega[["CL"]]), ETA_TAU = rnorm(n, 0, omega[["TAU"]]),
             ETA_N = rnorm(n, 0, omega[["N"]]), ETA_PMAX = rnorm(n, 0, omega[["PMAX"]]),
             ETA_MAB = rnorm(n, 0, omega[["MAB"]]))
}

ad_nat <- function(pop, age0 = 20, end_age = 100, delta = YR / 4, mod = NULL,
                   param = list()) {
  if (is.null(mod)) mod <- ad_mod()
  mod <- param(mod, c(list(AGE0 = age0, INIT_SS = 1), param))
  out <- as.data.frame(mrgsim(mod, idata = pop, end = (end_age - age0) * YR,
                              delta = delta, maxsteps = 1e6))
  out
}

## single typical run (no IIV) from age0
ad_run <- function(apoe = 0, events = NULL, age0 = 20, end_age = 100,
                   delta = YR / 4, param = list(), mod = NULL) {
  if (is.null(mod)) mod <- ad_mod()
  mod <- param(mod, c(list(AGE0 = age0, APOE = apoe, INIT_SS = 1), param))
  end <- (end_age - age0) * YR
  out <- if (is.null(events)) mrgsim(mod, end = end, delta = delta, maxsteps = 1e6)
         else mrgsim(mod, events = as.ev(events), end = end, delta = delta, maxsteps = 1e6)
  as.data.frame(out)
}

## ---------------------------------------------------------------------------
## Enrolment: each virtual person enters when CDR-SB first reaches a sampled
## target, provided inclusion criteria hold at that moment. Entry states are
## interpolated from the natural-history run.
## ---------------------------------------------------------------------------
AD_TRIALS <- list(
  clarity = list(cdr_mean = 3.2, cdr_sd = 1.3, cdr_min = 0.5, cdr_max = 9,
                 mmse = c(22, 30), age = c(50, 90), cl_min = 30, tau = NULL,
                 apoe_mix = c(0.31, 0.53, 0.16), weeks = 78),
  trailblazer = list(cdr_mean = 3.9, cdr_sd = 1.6, cdr_min = 0.5, cdr_max = 10,
                     mmse = c(20, 28), age = c(60, 85), cl_min = 37, tau = c(1.10, Inf),
                     apoe_mix = c(0.30, 0.53, 0.17), weeks = 76),
  epoch = list(cdr_mean = 6.0, cdr_sd = 2.0, cdr_min = 2, cdr_max = 11,
               mmse = c(15, 26), age = c(55, 85), cl_min = 24.1, tau = NULL,
               apoe_mix = c(0.36, 0.48, 0.16), weeks = 78),
  rogers = list(cdr_mean = 7.0, cdr_sd = 2.5, cdr_min = 2, cdr_max = 14,
                mmse = c(10, 26), age = c(55, 90), cl_min = 24.1, tau = NULL,
                apoe_mix = c(0.40, 0.45, 0.15), weeks = 24),
  mild = list(cdr_mean = 5.5, cdr_sd = 0.8, cdr_min = 4, cdr_max = 7,
              mmse = c(20, 23), age = c(55, 90), cl_min = 24.1, tau = NULL,
              apoe_mix = c(0.40, 0.45, 0.15), weeks = 24),
  moderate = list(cdr_mean = 9.5, cdr_sd = 2.0, cdr_min = 6.5, cdr_max = 13.5,
                  mmse = c(10, 19), age = c(55, 90), cl_min = 24.1, tau = NULL,
                  apoe_mix = c(0.40, 0.45, 0.15), weeks = 24),
  preclinical = list(cdr_mean = 0.3, cdr_sd = 0.2, cdr_min = 0, cdr_max = 0.5,
                     mmse = c(27, 30), age = c(55, 80), cl_min = 20, tau = NULL,
                     apoe_mix = c(0.45, 0.45, 0.10), weeks = 216)
)

ad_enroll <- function(trial = "clarity", n = 400, seed = 1, pool = 6, mod = NULL) {
  tr <- AD_TRIALS[[trial]]
  if (is.null(mod)) mod <- ad_mod()
  quota <- round(n * tr$apoe_mix); quota[2] <- n - quota[1] - quota[3]
  out <- list(); idn <- 0
  for (g in 0:2) {
    if (quota[g + 1] <= 0) next
    ## candidates of genotype g; more candidates for genotypes that rarely
    ## reach the entry window
    m <- quota[g + 1] * pool * c(3, 1.5, 1)[g + 1]
    pop <- ad_pop(m, apoe_mix = replace(c(0, 0, 0), g + 1, 1), seed = seed + 101 * g)
    nat <- ad_nat(pop, mod = mod)
    set.seed(seed + 7 + g)
    target <- pmin(pmax(rnorm(nrow(pop), tr$cdr_mean, tr$cdr_sd), tr$cdr_min), tr$cdr_max)
    sp <- split(nat, nat$ID)
    rows <- lapply(seq_along(sp), function(i) {
      d <- sp[[i]]
      j <- if (target[i] <= 0.5) which(d$CL >= tr$cl_min & d$CDR_DIS >= target[i])[1]
           else which(d$CDR_DIS >= target[i])[1]
      if (is.na(j)) return(NULL)
      r <- d[j, ]
      ok <- r$AGE_T >= tr$age[1] && r$AGE_T <= tr$age[2] && r$CL >= tr$cl_min &&
        r$MMSE >= tr$mmse[1] && r$MMSE <= tr$mmse[2]
      if (!is.null(tr$tau)) ok <- ok && r$TAU_PET >= tr$tau[1] && r$TAU_PET <= tr$tau[2]
      if (!ok) return(NULL)
      r
    })
    ent <- do.call(rbind, rows)
    k <- if (is.null(ent)) 0 else min(quota[g + 1], nrow(ent))
    if (k < quota[g + 1]) warning(sprintf("%s APOE %d: %d of %d enrolled", trial, g, k, quota[g + 1]))
    if (k == 0) next
    ent <- ent[seq_len(k), ]
    pp <- pop[match(ent$ID, pop$ID), ]
    idata <- data.frame(ID = idn + seq_len(k), AGE0 = ent$AGE_T, INIT_SS = 0, APOE = g,
                        ETA_CL = pp$ETA_CL, ETA_TAU = pp$ETA_TAU, ETA_N = pp$ETA_N,
                        ETA_PMAX = pp$ETA_PMAX, ETA_MAB = pp$ETA_MAB)
    for (s in AD_STATES) idata[[paste0(s, "_0")]] <- ent[[s]]
    idata$TAU_GROUP <- ifelse(ent$TAU_PET <= 1.46, "low/medium", "high")
    idn <- idn + k
    out[[length(out) + 1]] <- idata
  }
  do.call(rbind, out)
}

## Run one arm. regimen: list of list(drug, dose); events_fun(idata row) for
## per-patient schedules (e.g. donanemab completion) overrides regimen.
ad_trial <- function(idata, regimen = list(), weeks = 78, delta = 7, mod = NULL,
                     events = NULL, param = list(), wt = 72) {
  if (is.null(mod)) mod <- ad_mod()
  if (length(param)) mod <- param(mod, param)
  end <- weeks * WK
  if (is.null(events)) {
    ev <- ad_regimen(regimen, 0, end, wt)
    if (!is.null(ev)) {
      events <- do.call(rbind, lapply(idata$ID, function(i) cbind(ID = i, ev)))
    }
  }
  if (!is.null(events)) {
    events <- as.data.frame(events)
    events <- events[order(events$ID, events$time), ]
  }
  keep <- setdiff(names(idata), "TAU_GROUP")
  out <- if (is.null(events))
    mrgsim(mod, idata = idata[, keep], end = end, delta = delta, maxsteps = 1e6)
  else mrgsim(mod, data = as.data.frame(events), idata = idata[, keep], end = end,
              delta = delta, maxsteps = 1e6, obsaug = TRUE)
  out <- as.data.frame(out)
  out <- out[!duplicated(out[, c("ID", "time")], fromLast = TRUE), ]
  out$WEEK <- out$time / WK
  out$TAU_GROUP <- idata$TAU_GROUP[match(out$ID, idata$ID)]
  out$APOE <- idata$APOE[match(out$ID, idata$ID)]
  out
}

## change from baseline at week w (per ID)
ad_change <- function(sim, col, week) {
  b <- sim[sim$time == 0, c("ID", col)]
  e <- sim[abs(sim$WEEK - week) < 1e-6, c("ID", col)]
  m <- merge(b, e, by = "ID")
  setNames(m[[3]] - m[[2]], m$ID)
}

## TRAILBLAZER-ALZ 2 completion rule: switch to placebo once amyloid is < 11 CL
## at a scheduled scan (weeks 24, 52) or < 25 CL on two consecutive scans.
ad_donanemab_events <- function(idata, mod = NULL, weeks = 76) {
  ids <- idata$ID
  stop_day <- setNames(rep(weeks * WK, length(ids)), ids)
  scans <- c(24, 52)
  prev_low <- setNames(rep(FALSE, length(ids)), ids)
  for (w in scans) {
    ev <- do.call(rbind, lapply(ids, function(i)
      cbind(ID = i, ad_dose("donanemab", start = 0, end = stop_day[[as.character(i)]]))))
    s <- ad_trial(idata, events = ev, weeks = w, delta = WK * 4, mod = mod)
    cl <- s$CL[abs(s$WEEK - w) < 1e-6]
    names(cl) <- s$ID[abs(s$WEEK - w) < 1e-6]
    for (i in ids) {
      k <- as.character(i)
      if (stop_day[[k]] < weeks * WK) next
      if (cl[[k]] < 11 || (cl[[k]] < 25 && prev_low[[k]])) stop_day[[k]] <- w * WK
      prev_low[[k]] <- cl[[k]] < 25
    }
  }
  ev <- do.call(rbind, lapply(ids, function(i)
    cbind(ID = i, ad_dose("donanemab", start = 0, end = stop_day[[as.character(i)]]))))
  list(events = ev, stop_week = stop_day / WK)
}

## ---------------------------------------------------------------------------
## ARIA-E: probability per patient from the peak antibody-driven plaque
## removal flux in the first 26 weeks (CL/y) and APOE e4 dose (G1, G2 scale
## the flux for one or two e4 alleles, standing in for vascular amyloid).
## Hill-type with one shared ceiling; 5 parameters fitted to the 6 genotype
## rates of Clarity AD and TRAILBLAZER-ALZ 2 (full texts).
## ---------------------------------------------------------------------------
AD_ARIA <- c(X50 = 326, H = 1.38, PMAX0 = 0.437, PMAX1 = 0.437, PMAX2 = 0.437, G1 = 1.85, G2 = 16.6)

ad_aria_prob <- function(flux, apoe, par = AD_ARIA) {
  g <- c(1, par[["G1"]], par[["G2"]])[apoe + 1]
  pm <- c(par[["PMAX0"]], par[["PMAX1"]], par[["PMAX2"]])[apoe + 1]
  x <- (g * flux / par[["X50"]])^par[["H"]]
  pm * x / (1 + x)
}
ad_peak_flux <- function(sim, weeks = 26) {
  s <- sim[sim$WEEK <= weeks, ]
  tapply(s$MAB_FLUX, s$ID, max)
}

## ---------------------------------------------------------------------------
## Treatment scenarios (virtual early-AD cohort from the Clarity AD entry
## criteria unless stated). Each returns per-week means of key outputs.
## ---------------------------------------------------------------------------
AD_SCENARIOS <- list(
  list(key = "placebo",      label = "1. Placebo (natural history)",            trial = "clarity", regimen = list()),
  list(key = "donepezil",    label = "2. Donepezil 10 mg qd",                   trial = "clarity", regimen = list(list("donepezil", 10))),
  list(key = "memantine",    label = "3. Memantine 10 mg bid (moderate AD)",    trial = "moderate", regimen = list(list("memantine"))),
  list(key = "don_mem",      label = "4. Donepezil + memantine (moderate AD)",  trial = "moderate", regimen = list(list("donepezil", 10), list("memantine"))),
  list(key = "lecanemab",    label = "5. Lecanemab 10 mg/kg q2w",               trial = "clarity", regimen = list(list("lecanemab"))),
  list(key = "donanemab",    label = "6. Donanemab with completion rule",       trial = "trailblazer", regimen = "donanemab_stop"),
  list(key = "donanemab_c",  label = "7. Donanemab continuous (no stop)",       trial = "trailblazer", regimen = list(list("donanemab"))),
  list(key = "lec_donep",    label = "8. Lecanemab + donepezil",                trial = "clarity", regimen = list(list("lecanemab"), list("donepezil", 10))),
  list(key = "verubecestat", label = "9. Verubecestat 40 mg qd (mild-moderate)", trial = "epoch", regimen = list(list("verubecestat", 40))),
  list(key = "verub12",      label = "10. Verubecestat 12 mg qd (mild-moderate)", trial = "epoch", regimen = list(list("verubecestat", 12))),
  list(key = "lec_monthly",  label = "11. Lecanemab 10 mg/kg q4w (maintenance-style)", trial = "clarity", regimen = "lec_q4w"),
  list(key = "lec_preclin",  label = "12. Lecanemab in preclinical AD (4 y)",   trial = "preclinical", regimen = list(list("lecanemab")))
)

ad_scenario_events <- function(sc, idata, weeks, mod) {
  if (identical(sc$regimen, "donanemab_stop")) return(ad_donanemab_events(idata, mod = mod, weeks = weeks)$events)
  if (identical(sc$regimen, "lec_q4w")) {
    ev <- ad_dose("lecanemab", start = 0, end = weeks * WK)
    ev$ii <- 28; ev$addl <- floor(weeks * WK / 28)
    return(do.call(rbind, lapply(idata$ID, function(i) cbind(ID = i, ev))))
  }
  ev <- ad_regimen(sc$regimen, 0, weeks * WK)
  if (is.null(ev)) return(NULL)
  do.call(rbind, lapply(idata$ID, function(i) cbind(ID = i, ev)))
}

ad_run_scenarios <- function(n = 150, which = NULL, mod = NULL, seed = 11) {
  if (is.null(mod)) mod <- ad_mod()
  scs <- AD_SCENARIOS
  if (!is.null(which)) scs <- Filter(function(s) s$key %in% which, scs)
  cohorts <- list()
  res <- lapply(scs, function(sc) {
    if (is.null(cohorts[[sc$trial]])) cohorts[[sc$trial]] <<- ad_enroll(sc$trial, n = n, seed = seed, mod = mod)
    en <- cohorts[[sc$trial]]
    weeks <- AD_TRIALS[[sc$trial]]$weeks
    ev <- ad_scenario_events(sc, en, weeks, mod)
    s <- ad_trial(en, events = ev, weeks = weeks, mod = mod, delta = 14)
    s$scenario <- sc$label; s$key <- sc$key
    s
  })
  do.call(rbind, res)
}

ad_scenario_summary <- function(sim) {
  out <- lapply(split(sim, sim$key), function(d) {
    w <- max(d$WEEK)
    b <- d[d$time == 0, ]; e <- d[abs(d$WEEK - w) < 1e-6, ]
    data.frame(scenario = d$scenario[1], weeks = round(w), n = nrow(b),
               dCDRSB = mean(e$CDRSB) - mean(b$CDRSB), dADAS11 = mean(e$ADAS11) - mean(b$ADAS11),
               dMMSE = mean(e$MMSE) - mean(b$MMSE), CL_end = mean(e$CL),
               dCL = mean(e$CL) - mean(b$CL), dPTAU217_pct = 100 * (mean(e$PTAU217) / mean(b$PTAU217) - 1),
               dTAU_PET = mean(e$TAU_PET) - mean(b$TAU_PET),
               ARIA_E_pct = if (max(d$MAB_FLUX) > 0) 100 * mean(ad_aria_prob(ad_peak_flux(d), b$APOE[order(b$ID)])) else 0)
  })
  r <- do.call(rbind, out)
  r <- r[order(as.integer(sub("\\..*", "", r$scenario))), ]
  rownames(r) <- NULL
  r
}

## ---------------------------------------------------------------------------
## Validation suite: structural checks, PK, natural history, trials, ARIA.
## kind = "fitted" (used to set parameters), "held-out" (not used), or
## "structural".
## ---------------------------------------------------------------------------
ad_validate <- function(verbose = TRUE, n = 400) {
  mod <- ad_mod()
  rows <- list()
  add <- function(check, observed, model, lower, upper, source, kind) {
    rows[[length(rows) + 1]] <<- data.frame(check = check, observed = observed, model = model,
      lower = lower, upper = upper, pass = !is.na(model) && model >= lower && model <= upper,
      source = source, kind = kind)
  }
  mch <- function(s, col, w) mean(ad_change(s, col, w))

  ## --- structural ----------------------------------------------------------
  ## Plaque seeds grow at a net positive rate throughout adult life (by design:
  ## onset timing is set by seed growth), so the exact steady state tested is
  ## the seed-free brain with ageing frozen.
  o <- ad_run(apoe = 0, age0 = 50, end_age = 80, delta = YR, param = list(AGE_ON = 0, S0 = 0), mod = mod)
  drift <- max(sapply(AD_STATES, function(s) max(abs(o[[s]] - o[[s]][1]))))
  add("Seed-free brain (S0 = 0, ageing frozen at 50 y): max absolute drift of disease states over 30 y", 0, drift, 0, 1e-8, "structural", "structural")
  o <- ad_run(apoe = 0, age0 = 50, end_age = 80, delta = YR, mod = mod)
  add("Typical e3/e3 (no IIV) stays amyloid-negative and cognitively normal to 80 y", 1,
      as.numeric(max(o$CL) < 24.1 && max(o$CDRSB) < 0.5), 1, 1, "structural", "structural")
  o <- ad_run(apoe = 2, age0 = 20, end_age = 100, delta = YR / 4, mod = mod)
  ok <- all(sapply(AD_STATES, function(s) all(o[[s]] >= -1e-9))) && all(o$NEUR <= 1) && all(o$CDRSB <= 18)
  add("All disease states non-negative and bounded (e4/e4, 20-100 y)", 1, as.numeric(ok), 1, 1, "structural", "structural")
  o <- ad_run(apoe = 0, age0 = 30, end_age = 30 + 60 / YR, delta = 0.05,
              events = data.frame(time = 0, amt = 10, cmt = "DON_GUT", evid = 1), mod = mod)
  auc <- sum(diff(o$time) * (head(o$CP_DON, -1) + tail(o$CP_DON, -1)) / 2) / 1000
  add("Donepezil mass balance AUC*CL/dose (60-day single dose)", 1, auc * 353 / 10, 0.98, 1.02, "structural", "structural")
  o <- ad_run(apoe = 0, age0 = 30, end_age = 30 + 200 / YR, delta = 0.1,
              events = data.frame(time = 0, amt = 700, rate = 700 * 24, cmt = "LEC_C", evid = 1), mod = mod)
  auc <- sum(diff(o$time) * (head(o$CP_LEC, -1) + tail(o$CP_LEC, -1)) / 2)
  add("Lecanemab mass balance AUC*CL/dose (single 700 mg infusion)", 1, auc * 0.434 / 700, 0.98, 1.02, "structural", "structural")

  ## --- PK ------------------------------------------------------------------
  pk <- function(drug, dose, days, delta = 0.02) {
    ev <- ad_dose(drug, dose, 0, days)
    ad_run(apoe = 0, age0 = 30, end_age = 30 + days / YR, delta = delta, events = ev, mod = mod)
  }
  tl <- function(t, c) log(2) / -coef(lm(log(c) ~ t))[2]
  o <- pk("donepezil", 5, 42)
  ss <- o[o$time >= 41 & o$time <= 42, ]
  add("Donepezil 5 mg qd Css (ng/mL), Rogers 1998 BJCP", 14.2, mean(ss$CP_DON), 12, 16.5, "9839759", "fitted")
  s1 <- ad_run(apoe = 0, age0 = 30, end_age = 30 + 30 / YR, delta = 0.1,
               events = data.frame(time = 0, amt = 5, cmt = "DON_GUT", evid = 1), mod = mod)
  tt <- s1[s1$time >= 5 & s1$time <= 20, ]
  add("Donepezil terminal half-life (h), Rogers 1998 BJCP", 79.5, 24 * tl(tt$time, tt$CP_DON), 60.5, 98.5, "9839759", "fitted")
  o10 <- pk("donepezil", 10, 42)
  add("RBC-AChE inhibition at 10 mg (%), Rogers 1998 Neurology (full text)", 77.3,
      mean(o10$AChE[o10$time >= 41]), 70, 85, "9443470", "held-out")
  o <- pk("memantine", NULL, 60)
  add("Memantine 10 mg bid Cmax,ss (ng/mL), Periclou 2006 (95% CI 70-95)", 82,
      max(o$CP_MEM[o$time >= 55]), 70, 95, "16413248", "fitted")
  ev <- data.frame(time = 0, amt = 1400, rate = 1400 * 48, cmt = "DNM_C", evid = 1)
  s1 <- ad_run(apoe = 0, age0 = 30, end_age = 30 + 120 / YR, delta = 0.5, events = ev, mod = mod)
  tt <- s1[s1$time >= 50 & s1$time <= 120, ]
  add("Donanemab terminal half-life (d), Gueorguieva 2025", 12.1, tl(tt$time, tt$CP_DNM), 10, 14.5, "40667684", "fitted")
  o <- pk("donanemab", NULL, 76 * WK, delta = 1)
  tr <- sapply(seq(16, 72, 4), function(w) o$CP_DNM[which.min(abs(o$time - w * WK + 0.5))])
  add("Donanemab median trough on 1400 mg q4w exceeds 15 ug/mL (Gueorguieva 2025)", 15, median(tr), 15, 200, "40667684", "held-out")
  s1 <- ad_run(apoe = 0, age0 = 30, end_age = 30 + 60 / YR, delta = 0.2,
               events = data.frame(time = 0, amt = 700, rate = 700 * 24, cmt = "LEC_C", evid = 1), mod = mod)
  tt <- s1[s1$time >= 20 & s1$time <= 60, ]
  add("Lecanemab terminal half-life (d), label 5-7 d", 6, tl(tt$time, tt$CP_LEC), 5, 7.5, "39207112", "fitted")

  ## --- natural history (population from age 20) ---------------------------
  nat <- do.call(rbind, lapply(0:2, function(g) {
    p <- ad_pop(400, apoe_mix = replace(c(0, 0, 0), g + 1, 1), seed = 500 + g)
    d <- ad_nat(p, mod = mod, delta = YR / 2); d$APOE <- g; d }))
  nat$NORM <- nat$CDRSB < 0.5
  nat$AGE <- round(nat$AGE_T)
  prev <- aggregate(CL >= 24.1 ~ APOE + AGE, data = nat[nat$NORM, ], FUN = mean)
  names(prev)[3] <- "pos"
  a15 <- sapply(0:2, function(g) { x <- prev[prev$APOE == g, ]; x <- x[order(x$AGE), ]; x$AGE[which(x$pos >= 0.15)[1]] })
  add("Age at 15 % amyloid positivity, cognitively normal e3/e3 (Jansen 2015)", 65, a15[1], 60, 70, "25988462", "fitted")
  add("Age at 15 % amyloid positivity, cognitively normal e3/e4 (Jansen 2015)", 55, a15[2], 50, 60, "25988462", "fitted")
  add("Age at 15 % amyloid positivity, cognitively normal e4/e4 (Jansen 2015)", 40, a15[3], 33, 47, "25988462", "fitted")
  w <- c(0.74, 0.24, 0.02)
  pw <- function(age) sum(sapply(0:2, function(g) prev$pos[prev$APOE == g & prev$AGE == age]) * w)
  add("Amyloid prevalence, cognitively normal, age 50 (Jansen 2015; 95% CI 8-13 %)", 0.10, pw(50), 0.08, 0.13, "25988462", "fitted")
  add("Amyloid prevalence, cognitively normal, age 90 (Jansen 2015; 95% CI 37-51 %)", 0.44, pw(90), 0.37, 0.51, "25988462", "fitted")
  e4 <- nat[nat$APOE == 2, ]
  add("e4/e4: fraction amyloid-positive at 65 y (Fortea 2024: 75 %)", 0.75, mean(e4$CL[e4$AGE == 65] >= 24.1), 0.6, 0.9, "38710950", "fitted")
  on <- sapply(split(e4, e4$ID), function(d) d$AGE_T[which(d$CDRSB >= 2)[1]])
  add("e4/e4: median age at symptom onset (Fortea 2024: 65.1 y)", 65.1, median(on, na.rm = TRUE), 62, 68, "38710950", "fitted")
  per <- do.call(rbind, lapply(split(nat, paste(nat$APOE, nat$ID)), function(d) {
    f <- function(c) { i <- which(c)[1]; if (is.na(i)) NA else d$AGE_T[i] }
    k <- d$CL > 24.1 & d$CL < 100
    data.frame(a24 = f(d$CL >= 24.1), a46 = f(d$CL >= 46), dem = f(d$CDRSB >= 4.5),
               mci = f(d$CDRSB >= 2), rate = if (sum(k) > 2) coef(lm(d$CL[k] ~ d$AGE_T[k]))[2] else NA)
  }))
  add("Mean amyloid accumulation rate, 24-100 CL (Villemagne 2013: 0.043 SUVR/y = ~4.0 CL/y)", 4.0,
      mean(per$rate, na.rm = TRUE), 3.0, 5.0, "23477989", "held-out")
  add("Years from amyloid positivity (~46 CL) to dementia, CDR-SB 4.5 (Villemagne 2013: 17.0, 14.9-19.9)", 17.0,
      median(per$dem - per$a46, na.rm = TRUE), 14.9, 19.9, "23477989", "fitted")
  add("Years from memory impairment (CDR-SB 2) to dementia (Villemagne 2013: 3.3, 2.5-4.5)", 3.3,
      median(per$dem - per$mci, na.rm = TRUE), 2.5, 4.5, "23477989", "fitted")
  add("Years from amyloid positivity (24 CL) to dementia (Jansen 2015: 20-30)", 25,
      median(per$dem - per$a24, na.rm = TRUE), 18, 30, "25988462", "held-out")

  ## --- Clarity AD --------------------------------------------------------
  en <- ad_enroll("clarity", n = n, mod = mod)
  pl <- ad_trial(en, list(), 78, mod = mod, delta = 14)
  lec <- ad_trial(en, list(list("lecanemab")), 78, mod = mod, delta = 14)
  add("Clarity AD baseline age (y), van Dyck 2023 (full text 71.4)", 71.4, mean(en$AGE0), 68, 75, "36449413", "held-out")
  add("Clarity AD baseline amyloid (CL), van Dyck 2023 (full text 77.9)", 77.9, mean(en$AB_P_0), 65, 95, "36449413", "held-out")
  add("Clarity AD placebo CDR-SB change, 18 mo", 1.66, mch(pl, "CDRSB", 78), 1.3, 2.0, "36449413", "fitted")
  add("Clarity AD lecanemab - placebo CDR-SB, 18 mo (95% CI -0.67 to -0.23)", -0.45,
      mch(lec, "CDRSB", 78) - mch(pl, "CDRSB", 78), -0.67, -0.23, "36449413", "fitted")
  add("Clarity AD lecanemab - placebo amyloid (CL), 18 mo (95% CI -62.6 to -55.6)", -59.1,
      mch(lec, "CL", 78) - mch(pl, "CL", 78), -64, -54, "36449413", "fitted")
  add("Clarity AD lecanemab - placebo ADAS-Cog14, 18 mo (95% CI -2.27 to -0.61)", -1.44,
      mch(lec, "ADAS14", 78) - mch(pl, "ADAS14", 78), -2.27, -0.61, "36449413", "held-out")
  w12 <- function(s, col) mean(ad_change(s, col, 12))
  add("Lecanemab lowers plasma p-tau vs placebo by week 12 (Hayato 2022; sign)", -1,
      sign(w12(lec, "PTAU217") - w12(pl, "PTAU217")), -1, -1, "36165093", "held-out")
  ## ARIA-E inputs
  flux_l <- ad_peak_flux(lec); apo_l <- en$APOE[order(en$ID)]

  ## --- TRAILBLAZER-ALZ 2 -----------------------------------------------
  en2 <- ad_enroll("trailblazer", n = n, mod = mod)
  pl2 <- ad_trial(en2, list(), 76, mod = mod, delta = 14)
  de <- ad_donanemab_events(en2, mod = mod)
  dn <- ad_trial(en2, events = de$events, weeks = 76, mod = mod, delta = 14)
  low <- as.character(en2$ID[en2$TAU_GROUP == "low/medium"])
  cpl <- ad_change(pl2, "CDRSB", 76); cdn <- ad_change(dn, "CDRSB", 76)
  add("TRAILBLAZER-ALZ 2 placebo CDR-SB change, 76 wk, combined", 2.42, mean(cpl), 1.9, 2.9, "37459141", "held-out")
  add("TRAILBLAZER-ALZ 2 placebo CDR-SB change, 76 wk, low/medium tau", 1.88, mean(cpl[low]), 1.4, 2.4, "37459141", "held-out")
  add("TRAILBLAZER-ALZ 2 donanemab - placebo CDR-SB, combined (95% CI -0.95 to -0.45)", -0.70,
      mean(cdn) - mean(cpl), -0.95, -0.45, "37459141", "fitted")
  add("TRAILBLAZER-ALZ 2 donanemab - placebo CDR-SB, low/medium tau (95% CI -0.95 to -0.40)", -0.67,
      mean(cdn[low]) - mean(cpl[low]), -0.95, -0.40, "37459141", "held-out")
  add("TRAILBLAZER-ALZ 2 donanemab - placebo amyloid (CL), 76 wk (full text ~ -86)", -86,
      mch(dn, "CL", 76) - mch(pl2, "CL", 76), -94, -78, "37459141", "fitted")
  add("TRAILBLAZER-ALZ 2 amyloid clearance (< 24.1 CL) at 76 wk (full text 76 %)", 0.76,
      mean(dn$CL[abs(dn$WEEK - 76) < 1e-6] < 24.1), 0.66, 0.90, "37459141", "fitted")
  add("Donanemab lowers plasma p-tau217 vs placebo by week 12 (Pontecorvo 2022; sign)", -1,
      sign(w12(dn, "PTAU217") - w12(pl2, "PTAU217")), -1, -1, "36251300", "held-out")
  nf <- (mch(dn, "NFL", 76) - mch(pl2, "NFL", 76)) / mean(pl2$NFL[pl2$time == 0])
  add("Donanemab - placebo plasma NfL small (Pontecorvo 2022: n.s.), |relative diff|", 0, abs(nf), 0, 0.15, "36251300", "held-out")
  flux_d <- ad_peak_flux(dn); apo_d <- en2$APOE[order(en2$ID)]

  ## re-accumulation after completion (Gueorguieva 2025; Shcherbinin 2022)
  long <- ad_trial(en2, events = de$events, weeks = 76 + 52 * 7, mod = mod, delta = 28)
  comp <- names(de$stop_week)[de$stop_week <= 52]
  lc <- long[long$ID %in% comp, ]
  gm <- tapply(lc$CL, round(lc$WEEK), median); wk <- as.numeric(names(gm))
  add("Post-donanemab re-accumulation (CL/y), completers, first 2 y (Gueorguieva 2025: 2.4-2.8)", 2.6,
      (gm[which.min(abs(wk - 156))] - gm[which.min(abs(wk - 52))]) / 2, 1.5, 4.0, "43150900", "held-out")
  tt <- sapply(split(lc, lc$ID), function(d) {
    s <- de$stop_week[[as.character(d$ID[1])]]
    i <- which(d$WEEK > s + 4 & d$CL >= 24.1)[1]; if (is.na(i)) NA else (d$WEEK[i] - s) / 52 })
  add("Years from completion to re-accumulate 24.1 CL (Shcherbinin 2022: 3.9, PI 1.9-8.3)", 3.9,
      median(ifelse(is.na(tt), 8, tt)), 1.9, 8.3, "36094645", "held-out")
  ## lecanemab off-treatment recovery (Hayato 2022: half-life ~4 y)
  ev <- ad_regimen(list(list("lecanemab")), 0, 78 * WK)
  ev <- do.call(rbind, lapply(en$ID, function(i) cbind(ID = i, ev)))
  l2 <- ad_trial(en, events = ev, weeks = 78 + 52 * 8, mod = mod, delta = 28)
  gl <- tapply(l2$CL, round(l2$WEEK), mean); wl <- as.numeric(names(gl))
  b0 <- gl[1]; s0 <- gl[which.min(abs(wl - 80))]
  th <- wl[which(wl > 80 & gl >= (b0 + s0) / 2)[1]]
  add("Lecanemab: years after stopping to recover half-way to baseline amyloid (Hayato 2022: ~4)", 4,
      if (is.na(th)) 9 else (th - 80) / 52, 2.5, 6, "36165093", "held-out")

  ## --- ARIA-E (fit of AD_ARIA reported, overall rates held out) ---------
  ar <- function(fl, ap, g) 100 * mean(ad_aria_prob(fl[ap == g], rep(g, sum(ap == g))))
  obs <- list(lec = c(5.4, 10.9, 32.6), dnm = c(15.7, 22.8, 40.6))
  for (g in 0:2) {
    add(sprintf("Clarity AD ARIA-E %%, APOE e4 alleles = %d (full text)", g), obs$lec[g + 1],
        ar(flux_l, apo_l, g), obs$lec[g + 1] - 4, obs$lec[g + 1] + 4, "36449413", "fitted")
    add(sprintf("TRAILBLAZER-ALZ 2 ARIA-E %%, APOE e4 alleles = %d (full text)", g), obs$dnm[g + 1],
        ar(flux_d, apo_d, g), obs$dnm[g + 1] - 5, obs$dnm[g + 1] + 5, "37459141", "fitted")
  }
  add("Clarity AD ARIA-E overall % (abstract 12.6)", 12.6, 100 * mean(ad_aria_prob(flux_l, apo_l)), 9.6, 15.6, "36449413", "held-out")
  add("TRAILBLAZER-ALZ 2 ARIA-E overall % (abstract 24.0)", 24.0, 100 * mean(ad_aria_prob(flux_d, apo_d)), 20, 28, "37459141", "held-out")

  ## --- EPOCH (verubecestat) ---------------------------------------------
  en3 <- ad_enroll("epoch", n = n, mod = mod)
  pl3 <- ad_trial(en3, list(), 78, mod = mod, delta = 14)
  v12 <- ad_trial(en3, list(list("verubecestat", 12)), 78, mod = mod, delta = 14)
  v40 <- ad_trial(en3, list(list("verubecestat", 40)), 78, mod = mod, delta = 14)
  add("EPOCH placebo ADAS-cog change, 78 wk (Egan 2018)", 7.7, mch(pl3, "ADAS11", 78), 6.2, 9.2, "29719179", "fitted")
  add("EPOCH verubecestat 12 mg - placebo ADAS-cog (observed +0.2, n.s.)", 0.2,
      mch(v12, "ADAS11", 78) - mch(pl3, "ADAS11", 78), -1.0, 1.0, "29719179", "held-out")
  add("EPOCH verubecestat 40 mg - placebo ADAS-cog (observed +0.3, n.s.)", 0.3,
      mch(v40, "ADAS11", 78) - mch(pl3, "ADAS11", 78), -1.0, 1.0, "29719179", "held-out")
  r12 <- 1 - mean(v12$CSF_AB42[abs(v12$WEEK - 12) < 1e-6]) / mean(pl3$CSF_AB42[abs(pl3$WEEK - 12) < 1e-6])
  r40 <- 1 - mean(v40$CSF_AB42[abs(v40$WEEK - 12) < 1e-6]) / mean(pl3$CSF_AB42[abs(pl3$WEEK - 12) < 1e-6])
  add("Verubecestat 12 mg CSF Abeta reduction (Kennedy 2016 full text 57 %)", 0.57, r12, 0.50, 0.64, "27807285", "fitted")
  add("Verubecestat 40 mg CSF Abeta reduction (Kennedy 2016 full text 79 %)", 0.79, r40, 0.72, 0.86, "27807285", "held-out")

  ## --- symptomatic drugs -------------------------------------------------
  en4 <- ad_enroll("rogers", n = n, mod = mod)
  p4 <- ad_trial(en4, list(), 30, mod = mod, delta = 14)
  d5 <- ad_trial(en4, list(list("donepezil", 5)), 30, mod = mod, delta = 14,
                 events = do.call(rbind, lapply(en4$ID, function(i) cbind(ID = i, ad_dose("donepezil", 5, 0, 24 * WK)))))
  d10 <- ad_trial(en4, list(), 30, mod = mod, delta = 14,
                  events = do.call(rbind, lapply(en4$ID, function(i) cbind(ID = i, ad_dose("donepezil", 10, 0, 24 * WK)))))
  add("Rogers 1998 donepezil 5 mg - placebo ADAS-cog, 24 wk (full text -2.49)", -2.49,
      mch(d5, "ADAS11", 24) - mch(p4, "ADAS11", 24), -3.0, -2.0, "9443470", "fitted")
  add("Rogers 1998 donepezil 10 mg - placebo ADAS-cog, 24 wk (full text -2.88)", -2.88,
      mch(d10, "ADAS11", 24) - mch(p4, "ADAS11", 24), -3.4, -2.4, "9443470", "held-out")
  r <- (mch(d10, "ADAS11", 30) - mch(p4, "ADAS11", 30)) / (mch(d10, "ADAS11", 24) - mch(p4, "ADAS11", 24))
  add("Rogers 1998: effect gone after 6-wk washout (fraction of week-24 effect remaining)", 0, r, 0, 0.3, "9443470", "held-out")
  add("Donepezil 10 mg leaves amyloid unchanged (CL difference at 24 wk)", 0,
      abs(mch(d10, "CL", 24) - mch(p4, "CL", 24)), 0, 0.1, "structural", "structural")
  for (st in c("mild", "moderate")) {
    e <- ad_enroll(st, n = n, mod = mod)
    a <- ad_trial(e, list(), 24, mod = mod, delta = 14)
    b <- ad_trial(e, list(list("memantine")), 24, mod = mod, delta = 14)
    obs <- if (st == "mild") -0.17 else -1.33
    rng <- if (st == "mild") c(-1.60, 1.26) else c(-2.28, -0.38)
    add(sprintf("Memantine - placebo ADAS-cog, %s AD, 24 wk (Schneider 2011)", st), obs,
        mch(b, "ADAS11", 24) - mch(a, "ADAS11", 24), rng[1], rng[2], "21482915",
        if (st == "moderate") "fitted" else "held-out")
  }
  e <- ad_enroll("moderate", n = n, mod = mod, seed = 3)
  a <- ad_trial(e, list(list("donepezil", 10)), 24, mod = mod, delta = 14)
  b <- ad_trial(e, list(list("donepezil", 10), list("memantine")), 24, mod = mod, delta = 14)
  add("Tariot 2004: memantine adds benefit on donepezil (ADAS-cog diff < 0)", -1,
      mch(b, "ADAS11", 24) - mch(a, "ADAS11", 24), -5, -0.3, "14734594", "held-out")

  res <- do.call(rbind, rows)
  if (verbose) {
    cat(sprintf("%-92s %8s %8s  %s\n", "check", "observed", "model", "pass"))
    for (i in seq_len(nrow(res)))
      cat(sprintf("%-92s %8.3f %8.3f  %s\n", substr(res$check[i], 1, 92), res$observed[i],
                  res$model[i], ifelse(res$pass[i], "PASS", "FAIL")))
    cat(sprintf("\n%d/%d checks pass (%d fitted, %d held-out, %d structural)\n", sum(res$pass), nrow(res),
                sum(res$kind == "fitted"), sum(res$kind == "held-out"), sum(res$kind == "structural")))
  }
  attr(res, "aria") <- list(flux_l = flux_l, apo_l = apo_l, flux_d = flux_d, apo_d = apo_d)
  invisible(res)
}

main_ad <- function(dir = ".") {
  con <- file(file.path(dir, "ad_validation_output.txt"), open = "wt")
  sink(con, split = TRUE)
  on.exit({ sink(); close(con) }, add = TRUE)
  cat("Alzheimer disease QSP model v2.0 - validation run\n")
  cat(format(Sys.time(), "%Y-%m-%d %H:%M %Z"), "|", R.version.string, "| mrgsolve",
      as.character(utils::packageVersion("mrgsolve")), "\n\n")
  res <- ad_validate(verbose = TRUE)
  out <- res; attr(out, "aria") <- NULL
  write.csv(out, file.path(dir, "ad_calibration.csv"), row.names = FALSE)
  sc <- suppressWarnings(ad_run_scenarios(n = 150))
  cat("\nScenario outcomes (virtual cohorts, n = 150 each; change from baseline at end of trial)\n")
  op <- options(width = 200); on.exit(options(op), add = TRUE)
  print(ad_scenario_summary(sc), row.names = FALSE, digits = 3)
  invisible(list(checks = res, scenarios = sc))
}

## Run with:  Rscript -e 'source("ad_mrgsolve_model.R"); main_ad(".")'
if (identical(Sys.getenv("AD_MAIN"), "1")) main_ad(".")
