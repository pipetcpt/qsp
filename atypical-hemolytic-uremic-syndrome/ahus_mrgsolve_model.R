## =============================================================================
## Atypical haemolytic uraemic syndrome (aHUS) — QSP model, v2.0
## 비정형 용혈성 요독 증후군 정량적 시스템 약리 모델 (재검증판)
##
## v1 (2026-06-27) did not load (18 compartments repeated in $CAPTURE), did not
## compile once that was fixed, and once patched the untreated patient's
## platelets rose to 4,635 x10^9/L and haemoglobin to 76 g/dL by day 365, the
## GFR of every arm returned to 90 mL/min with or without drug, and the dose
## response was flat from 300 to 1,800 mg. See ahus_validation_report.md.
##
## v2 is a rebuild. Time is in DAYS. 22 ODE states:
##   PK      ECU, RAV (IV anti-C5 mAbs), IPG/IPC (oral iptacopan)
##   Complement  C3, C3B (AP convertase activity), C5, MAC, SC59 (sC5b-9)
##   Regulation  FHS (supplemented/plasma-derived factor H), ABF (anti-FH IgG)
##   Trigger TRG
##   TMA     ENDO, VWF, MT (microthrombi), PLT, HGB, SCH, LDH, HPT
##   Kidney  FAC (acute functional loss), FCH (chronic nephron loss)
##   Counter CUMT (cumulative TMA exposure)
##
## Conventions
##   * The healthy, fully regulated subject is an exact fixed point: every
##     production rate is solved in $MAIN from the target steady state, so a
##     normal subject simulated for 10 years does not drift (checked in
##     ahus_validate(), structural check 1).
##   * Drug effects act on mechanisms (free C5 by tight binding, factor B
##     turnover for iptacopan), never on the clinical readouts directly.
##   * [FIT]      calibrated here against the cited trial
##     [LIT]      taken from the cited publication
##     [ASSUMED]  modelling assumption, not identifiable from the data used
##
## Key sources (full list in ahus_references.md):
##   Ter Avest 2023 NDT 38:362   — eculizumab popPK-PD (CL, V, Vmax, Km, CP Emax)
##   Le Tilly 2024 BJCP 90:1312  — eculizumab non-linear elimination
##   Volokhina 2017 CPT 102:671  — >=50 ug/mL gives complete blockade
##   Legendre 2013 NEJM 368:2169 — C08-002 / C08-003 phase 2
##   Fakhouri 2016 AJKD 68:84    — adult single-arm phase 2
##   Greenbaum 2016 KI 89:701    — paediatric phase 2
##   Rondeau 2020 KI 97:1287     — ravulizumab 311 (adults)
##   Ariceta 2021 KI 100:225     — ravulizumab 312 (children)
##   Fakhouri 2017 CJASN 12:50; Fakhouri 2021 Blood 137:2438 — discontinuation
##   Fremeaux-Bacchi 2013 CJASN 8:554; Noris 2010 CJASN 5:1844 — natural history
##   Baltcheva 2026 BJP 183:2874 — iptacopan phase 1 PK/PD
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

ahus_code <- '
$PARAM @annotated
// ── Eculizumab PK (1-cmt, parallel linear + Michaelis-Menten) ────────────────
WT      : 70    : Body weight (kg)
CLE     : 0.163 : Eculizumab linear clearance at 70 kg (L/day) [Ter Avest 2023]
VE      : 6.42  : Eculizumab volume of distribution at 70 kg (L) [Ter Avest 2023]
VMAXE   : 29.6  : Eculizumab maximal non-linear elimination (mg/day) [Ter Avest 2023]
KME     : 37.9  : Eculizumab concentration at half VMAX (mg/L) [Ter Avest 2023]
// ── Ravulizumab PK (1-cmt linear; t1/2 ~50 d) ────────────────────────────────
CLR     : 0.0785: Ravulizumab clearance at 70 kg (L/day) [Rondeau 2020 label]
VR      : 5.60  : Ravulizumab volume at 70 kg (L)
// ── Iptacopan PK (oral, 1-cmt first order) ───────────────────────────────────
KAI     : 60.0  : Iptacopan absorption rate (1/day) [Tmax 1-2 h]
CLI     : 200   : Iptacopan apparent clearance CL/F (L/day) [Baltcheva 2026]
VI      : 231   : Iptacopan apparent volume V/F (L) [t1/2 ~19 h]
IC50I   : 0.50  : Iptacopan concentration for 50% factor B block (mg/L) [FIT]
HILLI   : 1.4   : Hill coefficient, iptacopan AP inhibition [FIT]
// ── Anti-C5 binding ──────────────────────────────────────────────────────────
MWE     : 148   : Eculizumab molecular weight (kDa)
MWR     : 148   : Ravulizumab molecular weight (kDa)
KDE     : 0.12  : Eculizumab-C5 dissociation constant (nM) [Rother 2007]
KDR     : 0.12  : Ravulizumab-C5 dissociation constant (nM) [Sheridan 2018]
STOICH  : 1.0   : C5 molecules bound per antibody [ASSUMED 1:1]
// ── Complement turnover ──────────────────────────────────────────────────────
C30     : 6500  : Plasma C3 at steady state (nM) [1.2 g/L / 185 kDa]
TC3     : 2.5   : C3 plasma half-life (days)
C50     : 395   : Plasma C5 at steady state (nM) [75 ug/mL / 190 kDa]
TC5     : 2.9   : C5 plasma half-life (days)
KTICK   : 0.004 : AP tick-over rate (1/day, fraction of C3 entering the loop)
KAMP    : 8.4   : AP amplification rate constant (1/day) [FIT]
KDEC    : 10.0  : Regulated decay/inactivation of C3b (1/day) [FIT]
C3BMAX  : 260   : Saturation of surface C3b/convertase (nM) [FIT]
KC5CLV  : 0.65  : C5 cleavage rate per unit normalised convertase (1/day) [FIT]
KMACC   : 2.2   : Endothelial MAC turnover (1/day) [ASSUMED, t1/2 ~8 h]
CD59    : 0.55  : Fraction of MAC neutralised by CD59 on endothelium [ASSUMED]
KS59F   : 120   : sC5b-9 rise per fold increase in C5 cleavage (ng/mL) [FIT]
KS59SAT : 50    : Fold cleavage at which the sC5b-9 rise is half-saturated [FIT]
KS59C   : 1.4   : sC5b-9 equilibration (1/day) [ASSUMED, t1/2 ~12 h]
SC59B   : 110   : Normal plasma sC5b-9 (ng/mL) [normal < 244]
// ── Regulator function (genotype) ────────────────────────────────────────────
FH      : 1.00  : Factor H function (1 = normal, 0.5 = heterozygous CFH loss)
MCP     : 1.00  : MCP/CD46 function
CFI     : 1.00  : Factor I function
C3GF    : 0.00  : C3/CFB gain of function (0 = none, 1 = maximal convertase stabilisation)
WFH     : 0.50  : Weight of factor H in fluid-phase C3b regulation [ASSUMED]
WMCP    : 0.20  : Weight of MCP in fluid-phase C3b regulation [ASSUMED]
WCFI    : 0.30  : Weight of factor I in fluid-phase C3b regulation [ASSUMED]
SPFH    : 0.40  : Weight of factor H in endothelial surface protection [ASSUMED]
SPMCP   : 0.35  : Weight of MCP in endothelial surface protection [ASSUMED]
SPCFI   : 0.25  : Weight of factor I in endothelial surface protection [ASSUMED]
KFHS    : 0.116 : Decay of infused/plasma-exchanged factor H (1/day) [t1/2 6 d]
ABF0    : 0.0   : Anti-factor-H antibody titre (0 = none, 1 = blocks all FH)
KABF    : 0.012 : Spontaneous anti-FH antibody decline (1/day) [ASSUMED]
// ── Trigger (infection, pregnancy, transplant) ───────────────────────────────
TRG0    : 0     : Trigger intensity at time 0 (0-1)
KTRG    : 0.10  : Trigger decay (1/day) [ASSUMED, t1/2 ~7 d]
TRGAMP  : 0.15  : Extra fluid-phase AP amplification at trigger = 1 [FIT]
TRGSP   : 0.45  : Loss of endothelial surface protection at trigger = 1 [FIT]
// ── Endothelium and microthrombi ─────────────────────────────────────────────
CF50    : 2.60    : Fold increase in C5 cleavage giving half-maximal injury [FIT]
HILLC   : 8.0     : Steepness of the sublytic-MAC injury threshold [FIT]
KEI     : 0.60   : Endothelial injury rate at maximal MAC drive (1/day) [FIT]
EXINJ   : 0.00  : Complement-independent endothelial injury (secondary TMA, 0-1)
KER     : 0.25  : Endothelial repair rate (1/day) [FIT]
KVWF    : 2.0   : ULVWF release per unit injured endothelium (1/day) [ASSUMED]
KVWFC   : 2.6   : ULVWF cleavage/clearance by ADAMTS13 (1/day) [ASSUMED]
KMT     : 3.00  : Microthrombus formation rate (1/day) [FIT]
KMTC    : 0.42  : Microthrombus clearance rate (1/day) [FIT]
// ── Haematology ──────────────────────────────────────────────────────────────
PLT0    : 250   : Platelet count in health (10^9/L)
TPLT    : 9.0   : Platelet lifespan (days)
PLTMAXF : 2.2   : Maximal thrombopoietic compensation (x baseline) [ASSUMED]
PLT50   : 120   : Platelet count at half-maximal TPO drive (10^9/L) [ASSUMED]
KTPO    : 0.22  : Lag of thrombopoietic drive (1/day) [ASSUMED, ~4-5 d maturation]
KPC     : 0.46   : Platelet consumption per unit microthrombus (1/day) [FIT]
HGB0    : 14.0  : Haemoglobin in health (g/dL)
TRBC    : 100   : Red cell lifespan (days)
KHL     : 0.027 : Fragmentation haemolysis per unit microthrombus (1/day) [FIT]
TRANSF  : 1     : Red-cell transfusion support (1 = given when Hb < HGBT)
HGBT    : 7.5   : Transfusion threshold/target haemoglobin (g/dL) [KDIGO practice]
KTRANSF : 0.50  : Rate at which transfusion restores Hb to HGBT (1/day) [ASSUMED]
EPOMAX  : 3.0   : Maximal erythropoietic compensation (x baseline) [ASSUMED]
HGB50   : 9.0   : Haemoglobin at half-maximal EPO drive (g/dL) [ASSUMED]
EPOCKD  : 0.75  : Fraction of EPO drive lost at zero GFR [ASSUMED]
SCH0    : 0.2   : Schistocytes in health (%)
KSCHF   : 2.00    : Schistocyte formation per unit microthrombus (%/day) [FIT]
KSCHC   : 0.9   : Schistocyte clearance (1/day) [ASSUMED]
LDH0    : 180   : LDH in health (U/L)
LDHULN  : 250   : LDH upper limit of normal (U/L)
KLDHH   : 600   : LDH released per unit haemolysis rate (U/L per g/dL/day) [FIT]
KLDHI   : 150   : LDH released per unit renal/tissue ischaemia (U/L/day) [FIT]
KLDHC   : 0.46  : LDH elimination (1/day) [t1/2 ~36 h]
HPT0    : 1.30  : Haptoglobin in health (g/L)
KHPTS   : 0.26  : Haptoglobin synthesis (g/L/day) [t1/2 ~5 d]
KHPTC   : 3.6   : Haptoglobin consumed per unit free haemoglobin (1/day) [FIT]
// ── Kidney ───────────────────────────────────────────────────────────────────
GFRN    : 100   : Age/sex-normal GFR without aHUS damage (mL/min/1.73m2)
KFAC    : 0.35  : Acute GFR loss per unit renal microthrombus (1/day) [FIT]
KFACR   : 0.055 : Recovery of the fast component of renal injury (1/day) [FIT]
KSLOWF  : 0.60  : Share of the renal injury that recovers slowly [FIT]
KFASR   : 0.007 : Recovery of the slow component (1/day) [t1/2 ~100 d] [FIT]
FASMAX  : 0.50  : Largest share of GFR that the slow component can take [FIT]
FIBTHR  : 0.80  : Total acute GFR loss above which irreversible scarring starts [FIT]
KFCH    : 0.045 : Irreversible nephron loss per unit sustained injury (1/day) [FIT]
RENTROP : 1.25  : Renal tropism of TMA relative to systemic [ASSUMED]
FCH00   : 0.00  : Chronic nephron loss already present at t0 (fraction)
SCRK    : 85    : Creatinine production constant (umol/min/1.73m2 x mL) [scaling]
// ── Numerical ────────────────────────────────────────────────────────────────
EPSF    : 1e-9  : Numerical floor
INITSS  : 1     : 1 = set the healthy steady state at t0; 0 = use supplied inits

$CMT @annotated
ECU  : Eculizumab in plasma (mg)
RAV  : Ravulizumab in plasma (mg)
IPG  : Iptacopan in gut (mg)
IPC  : Iptacopan in plasma (mg)
C3   : Plasma C3 (nM)
C3B  : AP convertase activity, C3b equivalents (nM)
C5   : Total plasma C5 (nM)
MAC  : Endothelial MAC burden (normalised)
SC59 : Plasma sC5b-9 (ng/mL)
FHS  : Supplemented factor H activity (fraction of normal)
ABF  : Anti-factor-H antibody titre (0-1)
TRG  : Trigger intensity (0-1)
ENDO : Injured endothelium (fraction 0-1)
VWF  : Circulating ULVWF multimers (normalised)
MT   : Microthrombus burden (normalised)
PLT  : Platelet count (10^9/L)
HGB  : Haemoglobin (g/dL)
SCH  : Schistocytes (%)
LDH  : LDH (U/L)
HPT  : Haptoglobin (g/L)
FAC  : Fast-recovering renal functional loss (fraction 0-1)
FAS  : Slowly recovering renal functional loss (fraction 0-1)
FCH  : Chronic nephron loss (fraction 0-1)
CUMT : Cumulative TMA burden (microthrombus-days)
TPOD : Thrombopoietic drive (relative to health, lagged)

$MAIN
// ── Allometry ────────────────────────────────────────────────────────────────
double wr   = WT / 70.0;
double cle  = CLE  * pow(wr, 0.75);
double ve   = VE   * wr;
double vmxe = VMAXE* pow(wr, 0.75);
double clr  = CLR  * pow(wr, 0.75);
double vr   = VR   * wr;

// ── Steady-state initial conditions ──────────────────────────────────────────
// Health is an exact fixed point: the fully regulated chain below is solved
// analytically, and every injury term is driven by microthrombi IN EXCESS of
// that healthy value, so a normal subject does not drift.
if (NEWIND <= 1 && INITSS > 0.5) {
  ECU_0  = 0; RAV_0 = 0; IPG_0 = 0; IPC_0 = 0;
  C3_0   = C30;
  C5_0   = C50;
  C3B_0  = hC3B(KTICK, C30, KDEC, KAMP, C3BMAX);
  MAC_0  = 1.0;                                  // fold of the healthy value
  SC59_0 = SC59B;
  FHS_0  = 0;
  ABF_0  = ABF0;
  TRG_0  = TRG0;
  ENDO_0 = hENDO(KEI, KER, CD59, CF50, HILLC);
  VWF_0  = KVWF * ENDO_0 / KVWFC;
  MT_0   = KMT * VWF_0 * ENDO_0 / KMTC;
  PLT_0  = PLT0;
  HGB_0  = HGB0;
  SCH_0  = SCH0;
  LDH_0  = LDH0;
  HPT_0  = HPT0;
  FAC_0  = 0;
  FAS_0  = 0;
  FCH_0  = FCH00;
  CUMT_0 = 0;
  TPOD_0 = 1.0;
}

$GLOBAL
// Healthy (fully regulated) AP convertase fixed point
double hC3B(double ktick, double c30, double kdec, double kamp, double c3bmax) {
  // KTICK*C30 + KAMP*x*(1 - x/C3BMAX) - KDEC*x = 0  (healthy: reg = 1)
  double a = -kamp / c3bmax;
  double b = kamp - kdec;
  double c = ktick * c30;
  if (fabs(a) < 1e-12) return c / (kdec - kamp);
  double disc = b * b - 4.0 * a * c;
  if (disc < 0) disc = 0;
  return (-b - sqrt(disc)) / (2.0 * a);
}
// Healthy microthrombus burden implied by that fixed point
double hENDO(double kei, double ker, double cd59, double cf50, double hillc) {
  double drive = 1.0 / (1.0 + pow(cf50, hillc));      // MAC = 1, sp = 1, TRG = 0
  double k = kei * drive * (1.0 - cd59);
  return k / (ker + k);
}
double hMT(double kei, double ker, double cd59, double cf50, double hillc,
           double kvwf, double kvwfc, double kmt, double kmtc) {
  double endo = hENDO(kei, ker, cd59, cf50, hillc);
  double vwf = kvwf * endo / kvwfc;
  return kmt * vwf * endo / kmtc;
}
// Smooth positive part, so the right-hand side stays differentiable
double softpos(double x) { return 0.5 * (x + sqrt(x * x + 1e-12)); }
// Tight-binding (quadratic) free ligand with 1:1 stoichiometry
double freeC5(double ctot, double ltot, double kd) {
  double b = ctot - ltot + kd;
  double disc = b * b + 4.0 * kd * ltot;
  if (disc < 0) disc = 0;
  double f = 0.5 * (-b + sqrt(disc));
  if (f < 0) f = 0;
  if (f > ltot) f = ltot;
  return f;
}

$ODE
// ── Drug concentrations ──────────────────────────────────────────────────────
double wr_   = WT / 70.0;
double cle_  = CLE  * pow(wr_, 0.75);
double ve_   = VE   * wr_;
double vmxe_ = VMAXE* pow(wr_, 0.75);
double clr_  = CLR  * pow(wr_, 0.75);
double vr_   = VR   * wr_;

double Cecu = ECU / ve_;                       // mg/L
double Crav = RAV / vr_;                       // mg/L
double Cipt = IPC / VI;                        // mg/L

// anti-C5 antibody in nM (1 mg/L of a 148 kDa IgG = 6.757 nM)
double abnM = STOICH * (Cecu * 1000.0 / MWE + Crav * 1000.0 / MWR);

// ── Free C5 (tight binding to the anti-C5 pool) ──────────────────────────────
double kd_eff = (Cecu + Crav > 1e-8)
                ? (KDE * Cecu + KDR * Crav) / (Cecu + Crav + EPSF)
                : KDE;
double C5f = freeC5(abnM, C5, kd_eff);
double c5block = 1.0 - C5f / (C5 + EPSF);      // fractional C5 blockade

// ── Iptacopan: factor B inhibition of the amplification loop ─────────────────
double ipt_eff = pow(Cipt, HILLI) / (pow(IC50I, HILLI) + pow(Cipt, HILLI) + EPSF);

// ── Regulation ───────────────────────────────────────────────────────────────
// FHS is the pool of plasma-derived regulators supplied by plasma exchange or
// infusion: it restores factor H and factor I, but not membrane-bound MCP,
// which is why MCP patients do not benefit from plasma therapy.
double fh_eff = FH * (1.0 - ABF) + FHS;
if (fh_eff > 1.0) fh_eff = 1.0;
if (fh_eff < 0.0) fh_eff = 0.0;
double cfi_eff = CFI + FHS;
if (cfi_eff > 1.0) cfi_eff = 1.0;
double reg = WFH * fh_eff + WMCP * MCP + WCFI * cfi_eff;  // 1.0 when all normal
if (reg < 0.02) reg = 0.02;
// surface (glycocalyx/membrane) protection of the endothelium itself
double sp = SPFH * fh_eff + SPMCP * MCP + SPCFI * cfi_eff; // 1.0 when normal
if (sp < 0.05) sp = 0.05;

// ── Drug disposition ─────────────────────────────────────────────────────────
dxdt_ECU = -(cle_ / ve_) * ECU - vmxe_ * Cecu / (KME + Cecu);
dxdt_RAV = -(clr_ / vr_) * RAV;
dxdt_IPG = -KAI * IPG;
dxdt_IPC =  KAI * IPG - (CLI / VI) * IPC;

// ── Alternative pathway ──────────────────────────────────────────────────────
double amp_gain = KAMP * (1.0 + TRGAMP * TRG) * (1.0 + 0.9 * C3GF) * (1.0 - ipt_eff);
double tick     = KTICK * C3 * (1.0 - ipt_eff);
double amp      = amp_gain * C3B * (C3 / C30) * (1.0 - C3B / C3BMAX);
double dec      = KDEC * reg * (1.0 - 0.45 * C3GF) * C3B;

dxdt_C3B = tick + amp - dec;
// C3 synthesis balances catabolism AND the healthy tick-over consumption
double c3b_h = hC3B(KTICK, C30, KDEC, KAMP, C3BMAX);
dxdt_C3  = C30 * log(2.0) / TC3 + KDEC * c3b_h - log(2.0) / TC3 * C3 - (tick + amp);

// ── Terminal pathway ─────────────────────────────────────────────────────────
double cleave = KC5CLV * (C3B / C3BMAX) * C5f;        // nM/day of C5 cleaved
double cl0    = KC5CLV * (c3b_h / C3BMAX) * C50;      // healthy C5 cleavage
double cfold  = cleave / (cl0 + EPSF);                // fold of healthy
dxdt_C5   = C50 * log(2.0) / TC5 + cl0 - log(2.0) / TC5 * C5 - cleave;
// MAC deposited on endothelium, in multiples of the healthy burden; CD59
// neutralises a fixed fraction of the pores that form
dxdt_MAC  = KMACC * (cfold - MAC);
double s59t = SC59B + KS59F * (cfold - 1.0) / (1.0 + (cfold - 1.0) / KS59SAT);
if (s59t < 0) s59t = 0;
dxdt_SC59 = KS59C * (s59t - SC59);

// ── Regulator supply and autoantibody ────────────────────────────────────────
dxdt_FHS = -KFHS * FHS;
dxdt_ABF = -KABF * ABF;
dxdt_TRG = -KTRG * TRG;

// ── Endothelium, VWF, microthrombi ───────────────────────────────────────────
// Sublytic MAC has to exceed a threshold before the endothelium is injured;
// surface regulators (FH on the glycocalyx, MCP on the membrane) raise it.
// The MAC burden a cell tolerates before it is injured is set by its own
// surface regulators (FH on the glycocalyx, MCP on the membrane), which a
// trigger (infection, pregnancy, transplantation) transiently degrades. A
// normal endothelium is protected even at a maximal trigger, because its MAC
// burden never rises: this is what makes aHUS a two-hit disease.
double sp_eff = sp * (1.0 - TRGSP * TRG);
if (sp_eff < 0.05) sp_eff = 0.05;
double thr   = CF50 * sp_eff;
double drive = pow(MAC, HILLC) / (pow(MAC, HILLC) + pow(thr, HILLC));
// a TMA that is not complement-mediated (secondary TMA, drug-induced, DGKE)
// injures the endothelium whatever the C5 blockade does [ASSUMED]
drive = drive + EXINJ * (1.0 - drive);
double hit   = drive * (1.0 - CD59);
dxdt_ENDO = KEI * hit * (1.0 - ENDO) - KER * ENDO;
dxdt_VWF  = KVWF * ENDO - KVWFC * VWF;
dxdt_MT   = KMT * VWF * ENDO - KMTC * MT;
dxdt_CUMT = MT;

// ── Injury is driven by microthrombi IN EXCESS of the healthy fixed point ────
double mt0 = hMT(KEI, KER, CD59, CF50, HILLC, KVWF, KVWFC, KMT, KMTC);
double MTx = softpos(MT - mt0);

// ── Platelets ────────────────────────────────────────────────────────────────
// thrombopoietic drive follows the platelet count with a maturation lag, so
// the platelet count overshoots during recovery (reactive thrombocytosis)
double tpo_t = (1.0 + (PLTMAXF - 1.0) * (PLT50 / (PLT50 + PLT))) /
               (1.0 + (PLTMAXF - 1.0) * (PLT50 / (PLT50 + PLT0)));
dxdt_TPOD   = KTPO * (tpo_t - TPOD);
dxdt_PLT    = PLT0 / TPLT * TPOD - PLT / TPLT - KPC * MTx * PLT;

// ── Red cells and haemolysis ─────────────────────────────────────────────────
double gfr_now = GFRN * (1.0 - FCH) * (1.0 - FAC) * (1.0 - FAS);
double anaemia = softpos(HGB0 - HGB);
double epo  = 1.0 + (EPOMAX - 1.0) * anaemia * anaemia /
              (anaemia * anaemia + (HGB0 - HGB50) * (HGB0 - HGB50));
double epo_ckd = 1.0 - EPOCKD * (1.0 - gfr_now / GFRN);
double hemol = KHL * MTx * HGB;                       // g/dL/day destroyed
double transf = (TRANSF > 0.5) ? KTRANSF * softpos(HGBT - HGB) : 0.0;
dxdt_HGB = HGB0 / TRBC * epo * epo_ckd - HGB / TRBC - hemol + transf;

// ── Fragmentation markers ────────────────────────────────────────────────────
dxdt_SCH = KSCHF * MTx + KSCHC * SCH0 - KSCHC * SCH;
double ischaemia = MTx * RENTROP * (1.0 - FCH);
dxdt_LDH = KLDHH * hemol + KLDHI * ischaemia + KLDHC * LDH0 - KLDHC * LDH;
dxdt_HPT = KHPTS - KHPTS / HPT0 * HPT - KHPTC * hemol * HPT / (HPT + 0.02);

// ── Kidney ───────────────────────────────────────────────────────────────────
// Renal injury has three components: a fast one (tubular injury, resolving
// over weeks), a slow one (glomerular remodelling, resolving over months) and
// irreversible scarring, which only accumulates while the slow component is
// high. This is why late treatment leaves permanent damage.
double rmt = MTx * RENTROP;
dxdt_FAC = KFAC * (1.0 - KSLOWF) * rmt * (1.0 - FAC) - KFACR * FAC;
dxdt_FAS = KFAC * KSLOWF * rmt * (FASMAX - FAS) - KFASR * FAS;
// Scarring needs both a severely injured kidney and ongoing microthrombosis:
// once the TMA stops, the remaining injury resolves instead of scarring.
double fib = softpos(FAC + FAS - FIBTHR) * ((rmt > 1.0) ? 1.0 : rmt);
dxdt_FCH = KFCH * fib * (1.0 - FCH);

$TABLE
double wrT   = WT / 70.0;
double CECU  = ECU / (VE * wrT);                      // mg/L (= ug/mL)
double CRAV  = RAV / (VR * wrT);
double CIPT  = IPC / VI;
double abnMT = STOICH * (CECU * 1000.0 / MWE + CRAV * 1000.0 / MWR);
double kdT   = (CECU + CRAV > 1e-8)
               ? (KDE * CECU + KDR * CRAV) / (CECU + CRAV + EPSF) : KDE;
double C5FREE = freeC5(abnMT, C5, kdT);
double C5BLOCK = 100.0 * (1.0 - C5FREE / (C5 + EPSF));
// Classical-pathway (CH50-type) activity: free C5 limits the terminal pathway
double CPACT = 100.0 * pow(C5FREE / C50, 1.0);
double GFR   = GFRN * (1.0 - FCH) * (1.0 - FAC) * (1.0 - FAS);
if (GFR < 1.0) GFR = 1.0;
double SCR   = SCRK / GFR;                            // umol/L
double DIAL  = (GFR < 12.0) ? 1.0 : 0.0;
double LDHX  = LDH / LDHULN;
double TMA   = ((PLT < 150.0) && (LDH > LDHULN)) ? 1.0 : 0.0;
double HNORM = ((PLT >= 150.0) && (LDH <= LDHULN)) ? 1.0 : 0.0;
double APACT = 100.0 * (C3B / hC3B(KTICK, C30, KDEC, KAMP, C3BMAX));   // % of healthy C3b

$CAPTURE CECU CRAV CIPT C5FREE C5BLOCK CPACT GFR SCR DIAL LDHX TMA HNORM APACT
'

ahus_model <- local({
  m <- try(mrgsolve::mcode("ahus_qsp_v2", ahus_code, quiet = TRUE), silent = TRUE)
  if (inherits(m, "try-error")) stop(m)
  m
})

## =============================================================================
## Genotypes 유전형
## =============================================================================

ahus_genotypes <- function() {
  list(
    CFH      = list(FH = 0.42, MCP = 1, CFI = 1, C3GF = 0,    label = "CFH loss of function"),
    MCP      = list(FH = 1,    MCP = 0.30, CFI = 1, C3GF = 0, label = "MCP/CD46"),
    CFI      = list(FH = 1,    MCP = 1, CFI = 0.20, C3GF = 0, label = "CFI"),
    C3GF     = list(FH = 1,    MCP = 1, CFI = 1, C3GF = 0.80, label = "C3 / CFB gain of function"),
    ANTIFH   = list(FH = 1,    MCP = 1, CFI = 1, C3GF = 0, ABF0 = 0.62,
                    label = "anti-factor-H antibody"),
    NONE     = list(FH = 0.78, MCP = 1, CFI = 1, C3GF = 0,
                    label = "no rare variant identified"),
    NORMAL   = list(FH = 1, MCP = 1, CFI = 1, C3GF = 0, label = "healthy control")
  )
}

## =============================================================================
## Dosing 용법
## =============================================================================

# Eculizumab, label regimen for patients >= 40 kg:
#   900 mg weekly x4, then 1200 mg at week 5 and every 2 weeks
ahus_ecu_regimen <- function(start = 0, weeks = 26, wt = 70) {
  if (wt >= 40)      { ind <- 900;  mnt <- 1200; ii <- 14 }
  else if (wt >= 30) { ind <- 600;  mnt <- 900;  ii <- 14 }
  else if (wt >= 20) { ind <- 600;  mnt <- 600;  ii <- 14 }
  else if (wt >= 10) { ind <- 600;  mnt <- 300;  ii <- 21 }
  else               { ind <- 300;  mnt <- 300;  ii <- 21 }
  nind <- if (wt >= 30) 4 else if (wt >= 10) 2 else 1
  d <- data.frame(time = start + seq(0, by = 7, length.out = nind),
                  amt = ind, cmt = 1, evid = 1)
  t0 <- start + 7 * nind
  n  <- max(0, floor((weeks * 7 - (t0 - start)) / ii) + 1)
  if (n > 0) d <- rbind(d, data.frame(time = t0 + seq(0, by = ii, length.out = n),
                                      amt = mnt, cmt = 1, evid = 1))
  d
}

# Ravulizumab, label regimen (adult >= 60 kg: 2700 mg load, 3300 mg q8w)
ahus_rav_regimen <- function(start = 0, weeks = 26, wt = 70) {
  tb <- data.frame(
    lo  = c(5, 10, 20, 30, 40, 60, 100),
    hi  = c(10, 20, 30, 40, 60, 100, 1000),
    ld  = c(600, 600, 900, 1200, 2400, 2700, 3000),
    mt  = c(300, 600, 2100, 2700, 3000, 3300, 3600),
    ii  = c(28, 28, 56, 56, 56, 56, 56))
  r <- tb[wt >= tb$lo & wt < tb$hi, ][1, ]
  d <- data.frame(time = start, amt = r$ld, cmt = 2, evid = 1)
  t0 <- start + 14
  n  <- max(0, floor((weeks * 7 - 14) / r$ii) + 1)
  if (n > 0) d <- rbind(d, data.frame(time = t0 + seq(0, by = r$ii, length.out = n),
                                      amt = r$mt, cmt = 2, evid = 1))
  d
}

# Iptacopan 200 mg twice daily (oral)
ahus_ipt_regimen <- function(start = 0, weeks = 26, mg = 200) {
  n <- weeks * 7 * 2
  data.frame(time = start + seq(0, by = 0.5, length.out = n),
             amt = mg, cmt = 3, evid = 1)
}

# Plasma exchange: 1.5 plasma volumes replaces regulators and removes anti-FH IgG
ahus_pex_regimen <- function(days, fh_gain = 0.55, ab_removal = 0.33) {
  data.frame(time = days, fh_gain = fh_gain, ab_removal = ab_removal)
}

## =============================================================================
## Simulation 실행
## =============================================================================

ahus_params <- function(geno = "CFH", trigger = 1.0, wt = 70, age = 40,
                        gfrn = NULL, extra = list()) {
  g <- ahus_genotypes()[[geno]]
  if (is.null(g)) stop("unknown genotype: ", geno)
  if (is.null(gfrn)) gfrn <- if (age < 18) 110 else max(70, 120 - 0.6 * age)
  p <- list(FH = g$FH, MCP = g$MCP, CFI = g$CFI, C3GF = g$C3GF,
            ABF0 = if (is.null(g$ABF0)) 0 else g$ABF0,
            TRG0 = trigger, WT = wt, GFRN = gfrn)
  modifyList(p, extra)
}

# Plasma exchange is applied between simulation segments (it is a procedure, not
# a dose): each session raises FHS and removes a fraction of the anti-FH IgG.
ahus_run <- function(par = list(), ecu = NULL, rav = NULL, ipt = NULL,
                     pex = NULL, days = 182, delta = 1, trigger_at = NULL,
                     trigger_amt = 1) {
  m  <- mrgsolve::param(ahus_model, par)
  ev <- do.call(rbind, Filter(Negate(is.null), list(ecu, rav, ipt)))
  if (!is.null(ev) && nrow(ev)) {
    ev <- ev[order(ev$time), , drop = FALSE]
    ev$ii <- 0; ev$addl <- 0
  } else ev <- NULL

  # events that change the STATE rather than giving a dose: plasma exchange
  # (adds factor H, removes anti-FH IgG) and a new trigger (infection)
  jumps <- NULL
  if (!is.null(pex) && nrow(pex))
    jumps <- data.frame(time = pex$time, fh_gain = pex$fh_gain,
                        ab_rem = pex$ab_removal, trg = NA_real_)
  if (!is.null(trigger_at) && length(trigger_at) && !all(is.na(trigger_at)))
    jumps <- rbind(jumps, data.frame(time = trigger_at[!is.na(trigger_at)],
                                     fh_gain = 0, ab_rem = 0,
                                     trg = rep_len(trigger_amt,
                                            sum(!is.na(trigger_at)))))
  if (!is.null(jumps)) jumps <- jumps[jumps$time > 0 & jumps$time < days, , drop = FALSE]

  sim1 <- function(mod, evs, end) {
    mod |>
      (\(x) if (is.null(evs) || !nrow(evs)) x else mrgsolve::ev(x, evs))() |>
      mrgsolve::mrgsim(end = end, delta = delta, maxsteps = 5e5, hmax = 0.5) |>
      as.data.frame()
  }
  if (is.null(jumps) || !nrow(jumps)) return(sim1(m, ev, days))

  cmts <- c("ECU","RAV","IPG","IPC","C3","C3B","C5","MAC","SC59","FHS","ABF","TRG",
            "ENDO","VWF","MT","PLT","HGB","SCH","LDH","HPT","FAC","FAS","FCH",
            "CUMT","TPOD")
  brks <- sort(unique(c(0, jumps$time, days)))
  init <- NULL; res <- list()
  for (i in seq_len(length(brks) - 1)) {
    t0 <- brks[i]; t1 <- brks[i + 1]
    mm <- m
    if (!is.null(init)) mm <- mrgsolve::init(mrgsolve::param(mm, INITSS = 0), as.list(init))
    evs <- if (is.null(ev)) NULL else ev[ev$time >= t0 & ev$time < t1, , drop = FALSE]
    if (!is.null(evs) && nrow(evs)) evs$time <- evs$time - t0
    o <- sim1(mm, evs, t1 - t0)
    o$time <- o$time + t0
    res[[i]] <- if (i == 1) o else o[o$time > t0, , drop = FALSE]
    init <- unlist(o[nrow(o), cmts])
    k <- which(abs(jumps$time - t1) < 1e-9)
    for (kk in k) {
      init["FHS"] <- min(1, init["FHS"] + jumps$fh_gain[kk])
      init["ABF"] <- init["ABF"] * (1 - jumps$ab_rem[kk])
      if (!is.na(jumps$trg[kk])) init["TRG"] <- jumps$trg[kk]
    }
  }
  do.call(rbind, res)
}

ahus_scenario_defs <- function() {
  data.frame(
    id = 1:8,
    name = c("Natural history (untreated CFH aHUS)",
             "Plasma exchange only (8 weeks)",
             "Eculizumab from day 10, label regimen",
             "Ravulizumab from day 10, label regimen",
             "Iptacopan 200 mg bd from day 10",
             "Eculizumab started 28 days later (day 38)",
             "Eculizumab stopped at 6 months (CFH)",
             "Eculizumab stopped at 6 months (no rare variant)"),
    stringsAsFactors = FALSE)
}

ahus_scenarios <- function(days = 365, delta = 1, lead = 10) {
  # every arm starts from the same untreated acute episode; treatment begins
  # `lead` days after onset, as in the trials (median 10-14 days)
  P <- function(...) ahus_params(...)
  wk <- function(d) ceiling((d - lead) / 7)
  out <- list()
  out[[1]] <- ahus_run(P("CFH"), days = days, delta = delta)
  out[[2]] <- ahus_run(P("CFH"),
                       pex = ahus_pex_regimen(lead + c(0:4, seq(7, 56, by = 7))),
                       days = days, delta = delta)
  out[[3]] <- ahus_run(P("CFH"), ecu = ahus_ecu_regimen(lead, wk(days)),
                       days = days, delta = delta)
  out[[4]] <- ahus_run(P("CFH"), rav = ahus_rav_regimen(lead, wk(days)),
                       days = days, delta = delta)
  out[[5]] <- ahus_run(P("CFH"), ipt = ahus_ipt_regimen(lead, wk(days)),
                       days = days, delta = delta)
  out[[6]] <- ahus_run(P("CFH"), ecu = ahus_ecu_regimen(lead + 28, wk(days)),
                       days = days, delta = delta)
  out[[7]] <- ahus_run(P("CFH"), ecu = ahus_ecu_regimen(lead, 26),
                       days = days, delta = delta)
  out[[8]] <- ahus_run(P("NONE"), ecu = ahus_ecu_regimen(lead, 26),
                       days = days, delta = delta)
  defs <- ahus_scenario_defs()
  for (i in seq_along(out)) { out[[i]]$scenario <- defs$name[i]; out[[i]]$sid <- i }
  d <- do.call(rbind, out)
  d$scenario <- factor(d$scenario, levels = defs$name)
  d
}

ahus_scenario_summary <- function(sc = NULL, at = c(26 * 7, 365)) {
  if (is.null(sc)) sc <- ahus_scenarios()
  sc |>
    dplyr::filter(.data$time %in% at) |>
    dplyr::group_by(.data$sid, .data$scenario, .data$time) |>
    dplyr::summarise(PLT = round(mean(.data$PLT)), HGB = round(mean(.data$HGB), 1),
                     LDHx = round(mean(.data$LDHX), 2), GFR = round(mean(.data$GFR)),
                     sC5b9 = round(mean(.data$SC59)), C5block = round(mean(.data$C5BLOCK), 1),
                     .groups = "drop") |>
    as.data.frame()
}

## =============================================================================
## Virtual populations and trial emulation 가상 환자군과 임상시험 재현
## =============================================================================

# Genotype frequencies differ between children and adults (Fremeaux-Bacchi 2013,
# Noris 2010): CFH is commoner in adults, MCP and anti-FH antibodies in children.
ahus_geno_freq <- function(adult = TRUE) {
  if (adult) c(CFH = 0.28, MCP = 0.05, CFI = 0.09, C3GF = 0.10,
               ANTIFH = 0.02, NONE = 0.46)
  else       c(CFH = 0.22, MCP = 0.16, CFI = 0.06, C3GF = 0.07,
               ANTIFH = 0.10, NONE = 0.39)
}

# Within a genotype the residual regulator activity varies between patients
# (different variants, penetrance, second hits).
ahus_sample_function <- function(geno, n) {
  u <- runif(n)
  out <- data.frame(FH = 1, MCP = 1, CFI = 1, C3GF = 0, ABF0 = 0)
  out <- out[rep(1, n), ]
  for (i in seq_len(n)) {
    g <- geno[i]
    if (g == "CFH")    out$FH[i]   <- 0.28 + 0.42 * u[i]
    if (g == "MCP")    out$MCP[i]  <- 0.15 + 0.45 * u[i]
    if (g == "CFI")    out$CFI[i]  <- 0.10 + 0.30 * u[i]
    if (g == "C3GF")   out$C3GF[i] <- 0.45 + 0.50 * u[i]
    if (g == "ANTIFH") out$ABF0[i] <- 0.40 + 0.45 * u[i]
    if (g == "NONE")   out$FH[i]   <- 0.84 + 0.14 * u[i]
  }
  rownames(out) <- NULL
  out
}

#' Virtual population
#' @param n patients
#' @param adult TRUE for an adult trial, FALSE for a paediatric trial
#' @param lead_med median days from TMA onset to the first dose
#' @param ckd_p probability of pre-existing chronic kidney damage
ahus_vpop <- function(n = 60, adult = TRUE, seed = 1, lead_med = 12,
                      lead_cv = 0.85, ckd_p = 0.35, ckd_max = 0.45,
                      geno_freq = NULL, exinj_p = NULL) {
  set.seed(seed)
  fr <- if (is.null(geno_freq)) ahus_geno_freq(adult) else geno_freq
  g  <- sample(names(fr), n, replace = TRUE, prob = fr)
  fn <- ahus_sample_function(g, n)
  if (adult) {
    wt  <- round(pmax(45, rnorm(n, 72, 14)), 1)
    age <- round(pmax(18, pmin(80, rnorm(n, 40, 15))))
  } else {
    age <- round(pmax(0.5, pmin(17, rgamma(n, 2.0, 0.28))), 1)
    wt  <- round(pmax(5, 3.3 + 2.3 * age + rnorm(n, 0, 2)), 1)
  }
  data.frame(
    id = seq_len(n), geno = g, FH = round(fn$FH, 3), MCP = round(fn$MCP, 3),
    CFI = round(fn$CFI, 3), C3GF = round(fn$C3GF, 3), ABF0 = round(fn$ABF0, 3),
    wt = wt, age = age,
    lead = round(pmax(2, rlnorm(n, log(lead_med), lead_cv))),
    trig = round(runif(n, 0.35, 1.0), 2),
    # triggers differ in strength and in how long they last (an infection
    # clears in days, pregnancy or a transplant takes weeks)
    ktrg = round(runif(n, 0.035, 0.120), 4),
    # renal susceptibility and repair capacity vary between patients; repair
    # declines with age [ASSUMED, needed to reproduce the adult/child split]
    kfacr = round(0.055 * exp(-0.011 * (pmin(age, 70) - 10)) * exp(rnorm(n, 0, 0.25)), 5),
    kfch  = round(0.045 * exp(0.009 * (pmin(age, 70) - 10)) * exp(rnorm(n, 0, 0.55)), 5),
    # a minority of patients enrolled in aHUS trials have a TMA that is not
    # complement-mediated and cannot respond to C5 blockade [ASSUMED]
    exinj = round(ifelse(runif(n) < (if (!is.null(exinj_p)) exinj_p
                                     else if (adult) 0.12 else 0.05),
                         runif(n, 0.30, 0.65), 0), 3),
    fch0  = round(ifelse(runif(n) < ckd_p, runif(n, 0.05, ckd_max), 0), 3),
    stringsAsFactors = FALSE)
}

ahus_patient_par <- function(row) {
  list(FH = row$FH, MCP = row$MCP, CFI = row$CFI, C3GF = row$C3GF,
       ABF0 = row$ABF0, TRG0 = row$trig, WT = row$wt,
       GFRN = if (row$age < 18) 110 else max(70, 120 - 0.6 * row$age),
       KFACR = row$kfacr, KFCH = row$kfch, FCH00 = row$fch0,
       KTRG = row$ktrg, EXINJ = row$exinj)
}

# Run one virtual patient: the TMA runs untreated for `lead` days, then the
# drug (or plasma exchange) starts.
ahus_run_patient <- function(row, drug = c("none","ecu","rav","ipt","pex"),
                             weeks = 26, days = NULL, stop_day = NULL,
                             relapse_trigger = NULL, relapse_amt = 1) {
  drug <- match.arg(drug)
  if (is.null(days)) days <- row$lead + weeks * 7
  par <- ahus_patient_par(row)
  st  <- row$lead
  wk  <- if (is.null(stop_day)) weeks else max(1, ceiling((stop_day - st) / 7))
  ecu <- rav <- ipt <- pex <- NULL
  if (drug == "ecu") ecu <- ahus_ecu_regimen(st, wk, row$wt)
  if (drug == "rav") rav <- ahus_rav_regimen(st, wk, row$wt)
  if (drug == "ipt") ipt <- ahus_ipt_regimen(st, wk)
  # maintenance plasma therapy: daily for 5 days, then weekly for the whole
  # observation period (the French registry practice before eculizumab)
  if (drug == "pex") pex <- ahus_pex_regimen(st + c(0:4, seq(7, weeks * 7, by = 7)),
                                             fh_gain = runif(1, 0.40, 0.70))
  o <- ahus_run(par, ecu = ecu, rav = rav, ipt = ipt, pex = pex,
                days = days, delta = 1, trigger_at = relapse_trigger,
                trigger_amt = relapse_amt)
  o$id <- row$id; o$geno <- row$geno; o$lead <- st
  o$rel <- o$time - st
  o
}

ahus_run_trial <- function(pop, drug = "ecu", weeks = 26, stop_day = NULL,
                           days = NULL, relapse_trigger = NULL,
                           relapse_amt = 1) {
  res <- lapply(seq_len(nrow(pop)), function(i)
    ahus_run_patient(pop[i, ], drug = drug, weeks = weeks, days = days,
                     stop_day = stop_day,
                     relapse_trigger = if (is.null(relapse_trigger)) NULL
                                       else relapse_trigger[i],
                     relapse_amt = rep_len(relapse_amt, nrow(pop))[i]))
  do.call(rbind, res)
}

# Trial entry criteria, applied to the untreated run at the moment of enrolment
# (Fakhouri 2016: platelets < 150, LDH >= 1.5 x ULN, creatinine >= ULN)
ahus_screen <- function(pop, plt_max = 150, ldhx_min = 1.5, gfr_max = 90,
                        plt_min = 0) {
  keep <- logical(nrow(pop))
  for (i in seq_len(nrow(pop))) {
    o <- ahus_run(ahus_patient_par(pop[i, ]), days = pop$lead[i], delta = 1)
    e <- o[nrow(o), ]
    keep[i] <- e$PLT < plt_max && e$PLT >= plt_min &&
               e$LDHX >= ldhx_min && e$GFR < gfr_max
  }
  pop[keep, , drop = FALSE]
}

# Trial-matched populations (baseline characteristics from each publication)
ahus_trial_pop <- function(trial, n = NULL, seed = NULL) {
  spec <- list(
    C08    = list(adult = TRUE,  n = 37, lead = 20, ckd_p = 0.55, ckd_max = 0.55,
                  seed = 101, plt_min = 75),
    FAKH16 = list(adult = TRUE,  n = 41, lead = 14, ckd_p = 0.40, ckd_max = 0.50, seed = 102),
    GREEN16= list(adult = FALSE, n = 22, lead = 26, ckd_p = 0.50, ckd_max = 0.60,
                  seed = 103, exinj_p = 0.12),
    ROND20 = list(adult = TRUE,  n = 56, lead = 26, ckd_p = 0.50, ckd_max = 0.55, seed = 104),
    ARIC21 = list(adult = FALSE, n = 18, lead = 7,  ckd_p = 0.15, ckd_max = 0.30, seed = 105),
    FAKH21 = list(adult = TRUE,  n = 55, lead = 12, ckd_p = 0.35, ckd_max = 0.40,
                  seed = 106,
                  # genotypes as published: MCP 22 %, CFH 11 %, CFI 10 %, none 49 %
                  # patients were enrolled in remission on eculizumab, not
                  # during an acute TMA, so no entry screening is applied
                  screen = FALSE,
                  geno = c(CFH = 0.11, MCP = 0.22, CFI = 0.10, C3GF = 0.06,
                           ANTIFH = 0.02, NONE = 0.49)),
    NATHX  = list(adult = TRUE,  n = 80, lead = 14, ckd_p = 0.30, ckd_max = 0.40, seed = 107),
    NATHXC = list(adult = FALSE, n = 80, lead = 12, ckd_p = 0.20, ckd_max = 0.35, seed = 108))
  sp <- spec[[trial]]
  if (is.null(sp)) stop("unknown trial: ", trial)
  if (!is.null(n)) sp$n <- n
  if (!is.null(seed)) sp$seed <- seed
  # over-sample, then screen to the entry criteria, then take the trial size
  pop <- ahus_vpop(ceiling(sp$n * 2.6), adult = sp$adult, seed = sp$seed,
                   lead_med = sp$lead, ckd_p = sp$ckd_p, ckd_max = sp$ckd_max,
                   geno_freq = sp$geno, exinj_p = sp$exinj_p)
  if (is.null(sp$screen) || isTRUE(sp$screen))
    pop <- ahus_screen(pop, plt_min = if (is.null(sp$plt_min)) 0 else sp$plt_min)
  pop <- utils::head(pop, sp$n)
  pop$id <- seq_len(nrow(pop))
  pop
}

# Trial endpoints, defined as in the aHUS trials: complete TMA response =
# platelet normalisation + LDH normalisation + >= 25 % fall in serum creatinine,
# each confirmed by measurements >= 28 days apart.
ahus_endpoints <- function(sim, window = 26 * 7) {
  ids <- unique(sim$id)
  out <- lapply(ids, function(i) {
    d <- sim[sim$id == i & sim$rel >= 0 & sim$rel <= window, ]
    if (!nrow(d)) return(NULL)
    base <- d[1, ]
    sust <- function(flag) { r <- rle(as.logical(flag)); any(r$values & r$lengths >= 28) }
    hn   <- sust(d$PLT >= 150 & d$LDH <= 250)
    dial_end <- d$DIAL[nrow(d)] > 0
    # the creatinine endpoint cannot be met while the patient is still on
    # dialysis, as in the trial definitions
    cr25 <- sust(d$SCR <= 0.75 * base$SCR) && !dial_end
    data.frame(id = i, geno = base$geno,
      plt_norm = sust(d$PLT >= 150), ldh_norm = sust(d$LDH <= 250),
      hemat_norm = hn, hn_any = any(d$PLT >= 150 & d$LDH <= 250),
      scr25 = cr25, ctma = hn && cr25,
      plt_rise = d$PLT[nrow(d)] - base$PLT, plt_peak_rise = max(d$PLT) - base$PLT,
      gfr_base = base$GFR, gfr_end = d$GFR[nrow(d)],
      gfr_gain = d$GFR[nrow(d)] - base$GFR,
      gfr_stage_up = (d$GFR[nrow(d)] >= 15 && base$GFR < 15) ||
                     (d$GFR[nrow(d)] >= 30 && base$GFR < 30) ||
                     (d$GFR[nrow(d)] >= 45 && base$GFR < 45) ||
                     (d$GFR[nrow(d)] >= 60 && base$GFR < 60) ||
                     (d$GFR[nrow(d)] >= 90 && base$GFR < 90),
      dial_base = base$DIAL > 0, dial_end = dial_end,
      tma_days = sum(d$TMA), stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}

## =============================================================================
## Validation 검증
## =============================================================================

ahus_validate <- function(write = TRUE, quick = FALSE, path = NULL) {
  rows <- list()
  add <- function(area, target, model, lo, hi, type, source) {
    model <- suppressWarnings(as.numeric(model)[1])
    rows[[length(rows) + 1]] <<- data.frame(
      area = area, target = target, model = round(model, 4),
      lower = lo, upper = hi,
      pass = isTRUE(!is.na(model) && model >= lo && model <= hi),
      type = type, source = source, stringsAsFactors = FALSE)
  }
  nsc <- function(x) if (quick) max(8, round(x / 3)) else x
  pc  <- function(x) 100 * mean(x)

  ## ── 1. Structural ──────────────────────────────────────────────────────────
  h <- ahus_run(ahus_params("NORMAL", trigger = 0), days = 3650, delta = 30)
  add("Structural", "Healthy platelet drift over 10 y (10^9/L)",
      max(abs(h$PLT - 250)), 0, 1e-3, "structural", "fixed point by construction")
  add("Structural", "Healthy haemoglobin drift over 10 y (g/dL)",
      max(abs(h$HGB - 14)), 0, 1e-3, "structural", "fixed point by construction")
  add("Structural", "Healthy GFR drift over 10 y (mL/min)",
      max(abs(h$GFR - h$GFR[1])), 0, 1e-2, "structural", "fixed point by construction")
  add("Structural", "Healthy sC5b-9 (ng/mL)", mean(h$SC59), 50, 244,
      "structural", "normal plasma sC5b-9 < 244 ng/mL")
  add("Structural", "Healthy C3 (nM)", mean(h$C3), 6000, 7000,
      "structural", "plasma C3 1.1-1.3 g/L")
  nh <- ahus_run(ahus_params("CFH"), days = 365, delta = 1)
  add("Structural", "Platelet nadir reached within 30 days (day)",
      which.min(nh$PLT[1:120]) - 1, 1, 30, "structural", "acute TMA onset")
  c3g <- ahus_run(ahus_params("C3GF"), days = 120, delta = 1)
  add("Complement", "C3 at day 30, C3 gain-of-function (% of normal)",
      100 * c3g$C3[31] / 6500, 50, 85, "held-out",
      "C3 consumption is the rule in C3/CFB gain-of-function aHUS")
  add("Complement", "C3 at day 30, CFH genotype (% of normal)",
      100 * nh$C3[31] / 6500, 70, 100, "held-out",
      "Noris 2010: C3 is low in only 30-50 % of aHUS patients")

  ## ── 2. Eculizumab PK and PD ───────────────────────────────────────────────
  pk <- ahus_run(ahus_params("CFH", wt = 70), ecu = ahus_ecu_regimen(weeks = 26),
                 days = 182, delta = 0.25)
  add("PK", "Eculizumab trough at day 28, 70 kg (mg/L)",
      pk$CECU[pk$time == 28], 100, 450, "fitted",
      "Ter Avest 2023 / Le Tilly 2024: trough target > 100 mg/L")
  add("PK", "Eculizumab maintenance peak, 70 kg (mg/L)",
      max(pk$CECU[pk$time > 35]), 250, 800, "held-out",
      "Volokhina 2017: concentrations up to 772 mg/L on label dosing")
  add("PK", "Eculizumab trough at steady state, 70 kg (mg/L)",
      pk$CECU[pk$time == 168], 150, 600, "held-out",
      "Volokhina 2017; Ter Avest 2023 predicts over-exposure on fixed dosing")
  wo <- ahus_run(ahus_params("CFH", wt = 70), ecu = ahus_ecu_regimen(weeks = 26),
                 days = 320, delta = 1)
  add("PK", "Eculizumab terminal half-life (days)",
      30 * log(2) / log(wo$CECU[wo$time == 190] / wo$CECU[wo$time == 220]),
      8, 16, "held-out", "label: 11.3 days")
  add("PD", "Free C5 at the day-28 eculizumab trough (% of total)",
      100 * pk$C5FREE[pk$time == 28] / pk$C5[pk$time == 28], 0, 1, "fitted",
      "Volokhina 2017: complete blockade at >= 50 mg/L")
  cc <- sapply(c(0, 25, 50, 100), function(C) {
    ab <- C * 1000 / 148; c5 <- 395; kd <- 0.12
    b <- ab - c5 + kd
    100 * (1 - (0.5 * (-b + sqrt(b * b + 4 * kd * c5))) / c5)
  })
  add("PD", "C5 blockade at 25 mg/L eculizumab (%)", cc[2], 25, 48, "held-out",
      "molar stoichiometry: 25 mg/L = 169 nM against C5 395 nM")
  add("PD", "C5 blockade at 50 mg/L eculizumab (%)", cc[3], 80, 95, "fitted",
      "Volokhina 2017: >= 50 mg/L gives adequate blockade")
  add("PD", "C5 blockade at 100 mg/L eculizumab (%)", cc[4], 99, 100, "fitted",
      "Volokhina 2017 / Ter Avest 2023")
  add("PD", "C5 blockade without drug (%)", cc[1], 0, 1e-3, "structural", "-")

  ## ── 3. Ravulizumab PK ─────────────────────────────────────────────────────
  rp <- ahus_run(ahus_params("CFH", wt = 80), rav = ahus_rav_regimen(weeks = 52, wt = 80),
                 days = 365, delta = 1)
  add("PK", "Ravulizumab trough at day 70, 80 kg (mg/L)", rp$CRAV[rp$time == 70],
      175, 600, "fitted", "Rondeau 2020: Ctrough target >= 175 mg/L")
  add("PK", "Ravulizumab trough at steady state, 80 kg (mg/L)",
      rp$CRAV[rp$time == 350], 175, 600, "fitted", "Barbour 2021")
  add("PK", "Ravulizumab terminal half-life (days)",
      50 * log(2) / log(rp$CRAV[rp$time == 300] / rp$CRAV[rp$time == 350]),
      40, 60, "held-out", "label: 51.8 days")
  pr <- ahus_run(ahus_params("CFH", wt = 25, age = 8),
                 rav = ahus_rav_regimen(weeks = 52, wt = 25), days = 365, delta = 1)
  add("PK", "Ravulizumab trough in a 25 kg child (mg/L)",
      min(pr$CRAV[pr$time > 60]), 175, 700, "held-out",
      "Nunez 2026: paediatric troughs mean 399 mg/L, all above 175")

  ## ── 4. Iptacopan PK/PD ────────────────────────────────────────────────────
  ip <- ahus_run(ahus_params("CFH"), ipt = ahus_ipt_regimen(weeks = 2),
                 days = 20, delta = 1/48)
  d7 <- ip[ip$time >= 7 & ip$time <= 7.5, ]
  add("PK", "Iptacopan Tmax after a dose (h)",
      (d7$time[which.max(d7$CIPT)] - 7) * 24, 0.5, 2.5, "held-out",
      "Baltcheva 2026: Tmax 1-2 h")
  add("PK", "Iptacopan terminal half-life (h)",
      24 * log(2) / log(ip$CIPT[abs(ip$time - 14.5) < 1e-6] /
                        ip$CIPT[abs(ip$time - 15.5) < 1e-6]),
      16, 28, "held-out", "Baltcheva 2026: 18.4-25.0 h")
  add("PD", "AP inhibition 24 h after the last iptacopan dose (%)",
      100 - ip$APACT[abs(ip$time - 15) < 1e-6], 50, 85, "fitted",
      "Baltcheva 2026: ~67 % AP inhibition 24 h after 200 mg bd")
  add("PD", "AP inhibition at the iptacopan steady-state trough (%)",
      100 - min(ip$APACT[ip$time > 5 & ip$time < 14]), 80, 100, "held-out",
      "Baltcheva 2026: near-complete AP inhibition on 200 mg bd")

  ## ── 5. Genotype-specific natural history ──────────────────────────────────
  add("Natural history", "Untreated platelet nadir, CFH (10^9/L)", min(nh$PLT), 20, 90,
      "fitted", "trial entry criterion < 150; typical nadir 30-60")
  add("Natural history", "Untreated LDH peak, CFH (x ULN)", max(nh$LDHX), 1.5, 8,
      "fitted", "trial entry criterion >= 1.5 x ULN")
  add("Natural history", "Untreated haptoglobin nadir (g/L)", min(nh$HPT), 0, 0.2,
      "held-out", "haptoglobin is undetectable in intravascular haemolysis")
  add("Natural history", "Untreated schistocytes peak (%)", max(nh$SCH), 1, 10,
      "held-out", "> 1 % defines microangiopathic haemolysis")
  add("Natural history", "Untreated GFR at day 30, CFH (mL/min)", nh$GFR[31], 1, 25,
      "fitted", "Rondeau 2020 baseline eGFR ~10; Ariceta 2021 22")
  add("Natural history", "Untreated sC5b-9 peak (ng/mL)", max(nh$SC59), 300, 2000,
      "held-out", "sC5b-9 is raised in active aHUS")
  mcp <- ahus_run(ahus_params("MCP"), days = 365, delta = 1)
  add("Natural history", "MCP genotype: GFR at 1 year without treatment (mL/min)",
      mcp$GFR[366], 20, 110, "held-out",
      "Noris 2010: MCP has the best prognosis and rarely reaches ESRD, but an untreated episode still leaves CKD")
  add("Natural history", "CFH genotype: GFR at 1 year without treatment (mL/min)",
      nh$GFR[366], 1, 15, "held-out",
      "Noris 2010: CFH carries the highest risk of ESRD and death")
  add("Natural history", "Days with active TMA in 1 year, MCP vs CFH (ratio)",
      sum(mcp$TMA) / max(1, sum(nh$TMA)), 0, 0.5, "held-out",
      "MCP episodes remit, CFH disease is continuous")

  ## ── 6. Natural history in a virtual cohort ────────────────────────────────
  pna <- ahus_trial_pop("NATHX",  n = nsc(80))
  ena <- ahus_endpoints(ahus_run_trial(pna, drug = "none", weeks = 26))
  add("Natural history", "ESRD at 6 months with no therapy at all, adults (%)",
      pc(ena$dial_end), 50, 90, "fitted",
      "Noris 2010: death or ESRD within 3 years in 50-70 % of CFH/THBD patients, before complement blockade")
  pnc <- ahus_trial_pop("NATHXC", n = nsc(80))
  enc <- ahus_endpoints(ahus_run_trial(pnc, drug = "none", weeks = 26))
  add("Natural history", "ESRD at 6 months with no therapy at all, children (%)",
      pc(enc$dial_end), 25, 70, "held-out",
      "children fare better than adults (Fremeaux-Bacchi 2013), but untreated aHUS is still a renal-loss disease")
  add("Natural history", "Children do better than adults without treatment",
      as.numeric(mean(enc$dial_end) < mean(ena$dial_end)), 1, 1, "structural",
      "Fremeaux-Bacchi 2013")

  ## ── 7. Plasma exchange ────────────────────────────────────────────────────
  epe <- ahus_endpoints(ahus_run_trial(pna, drug = "pex", weeks = 26))
  add("Plasma exchange", "Haematological remission during plasma exchange (%)",
      pc(epe$hn_any), 45, 85, "fitted",
      "Noris 2010: plasma therapy induced remission in 55-80 % of episodes")
  add("Plasma exchange", "ESRD at 6 months on plasma therapy, adults (%)",
      pc(epe$dial_end), 31, 61, "fitted",
      "Fremeaux-Bacchi 2013 (plasma era): ESRD after the first episode in 46 % of adults")
  epec <- ahus_endpoints(ahus_run_trial(pnc, drug = "pex", weeks = 26))
  add("Plasma exchange", "ESRD at 6 months on plasma therapy, children (%)",
      pc(epec$dial_end), 6, 36, "held-out",
      "Fremeaux-Bacchi 2013 (plasma era): 16 % of children")
  add("Plasma exchange", "Plasma exchange is worse than C5 blockade (ESRD points)",
      pc(epe$dial_end) - pc(ahus_endpoints(ahus_run_trial(pna, drug = "ecu",
         weeks = 26))$dial_end), 10, 70, "held-out",
      "Legendre 2013 / Fakhouri 2016 vs historical plasma-therapy cohorts")

  ## ── 8. Eculizumab: Fakhouri 2016 (adults) ─────────────────────────────────
  pf  <- ahus_trial_pop("FAKH16", n = nsc(41))
  ef  <- ahus_endpoints(ahus_run_trial(pf, drug = "ecu", weeks = 26))
  add("Eculizumab", "Complete TMA response at 26 w, adults (%)", pc(ef$ctma),
      58, 88, "fitted", "Fakhouri 2016: 30/41 = 73 %")
  add("Eculizumab", "Platelet normalisation at 26 w, adults (%)", pc(ef$plt_norm),
      75, 100, "held-out", "Legendre 2013: 13/17 and 18/20 normalised")
  add("Eculizumab", "Dialysis discontinued by 26 w, adults (%)",
      100 * mean(ef$dial_base & !ef$dial_end) / max(1e-9, mean(ef$dial_base)),
      64, 94, "fitted", "Fakhouri 2016: 15/19 = 79 %")
  add("Eculizumab", "eGFR gain by 26 w, adults (mL/min)", mean(ef$gfr_gain),
      15, 50, "held-out", "Fakhouri 2016 / Legendre 2013: eGFR rises ~30 mL/min")
  pl  <- ahus_trial_pop("C08", n = nsc(37))
  el  <- ahus_endpoints(ahus_run_trial(pl, drug = "ecu", weeks = 26))
  add("Eculizumab", "Platelet rise at 26 w, C08-002 (10^9/L)", mean(el$plt_rise),
      45, 115, "fitted", "Legendre 2013 trial 1: +73 x10^9/L")
  add("Eculizumab", "Haematological normalisation at 26 w, C08 (%)",
      pc(el$hemat_norm), 65, 97, "held-out",
      "Legendre 2013: 76 % (trial 1) and 90 % (trial 2)")
  el2 <- ahus_endpoints(ahus_run_trial(pl, drug = "ecu", weeks = 104),
                        window = 104 * 7)
  add("Eculizumab", "Haematological normalisation at 2 y (%)", pc(el2$hemat_norm),
      80, 100, "held-out", "Licht 2015: 15/17 and 18/20 at 2 years")
  add("Eculizumab", "Further eGFR gain between 26 w and 2 y (mL/min)",
      mean(el2$gfr_end) - mean(el$gfr_end), 1, 30, "held-out",
      "Licht 2015: eGFR keeps improving after the first 6 months")

  ## ── 9. Eculizumab: Greenbaum 2016 (children) ──────────────────────────────
  pg <- ahus_trial_pop("GREEN16", n = nsc(22))
  eg <- ahus_endpoints(ahus_run_trial(pg, drug = "ecu", weeks = 26))
  add("Eculizumab", "Complete TMA response at 26 w, children (%)", pc(eg$ctma),
      49, 79, "fitted", "Greenbaum 2016: 14/22 = 64 %")
  add("Eculizumab", "Haematological normalisation at 26 w, children (%)",
      pc(eg$hemat_norm), 67, 97, "held-out", "Greenbaum 2016: 18/22 = 82 %")
  add("Eculizumab", "Creatinine fall >= 25 % at 26 w, children (%)", pc(eg$scr25),
      58, 88, "held-out", "Greenbaum 2016: 16/22 = 73 %")
  add("Eculizumab", "Dialysis discontinued by 26 w, children (%)",
      100 * mean(eg$dial_base & !eg$dial_end) / max(1e-9, mean(eg$dial_base)),
      67, 97, "held-out", "Greenbaum 2016: 9/11 = 82 %")

  ## ── 10. Early versus late treatment ───────────────────────────────────────
  pe1 <- pf; pe1$lead <- 3
  pe2 <- pf; pe2$lead <- 45
  ge <- mean(ahus_endpoints(ahus_run_trial(pe1, drug = "ecu", weeks = 26))$gfr_end)
  gl <- mean(ahus_endpoints(ahus_run_trial(pe2, drug = "ecu", weeks = 26))$gfr_end)
  add("Eculizumab", "eGFR advantage of an early over a late start (mL/min)",
      ge - gl, 10, 60, "fitted",
      "Legendre 2013: earlier intervention gave a greater eGFR improvement")
  add("Eculizumab", "Complete TMA response with a 45-day delay (%)",
      pc(ahus_endpoints(ahus_run_trial(pe2, drug = "ecu", weeks = 26))$ctma),
      20, 75, "held-out",
      "haematological response is still achieved, renal recovery is not")

  ## ── 11. Ravulizumab: Rondeau 2020 and Ariceta 2021 ────────────────────────
  prd <- ahus_trial_pop("ROND20", n = nsc(56))
  erd <- ahus_endpoints(ahus_run_trial(prd, drug = "rav", weeks = 26))
  add("Ravulizumab", "Complete TMA response at 26 w, adults (%)", pc(erd$ctma),
      40, 70, "fitted", "Rondeau 2020: 53.6 %")
  add("Ravulizumab", "Platelet normalisation at 26 w, adults (%)", pc(erd$plt_norm),
      70, 97, "fitted", "Rondeau 2020: 83.9 %")
  add("Ravulizumab", "LDH normalisation at 26 w, adults (%)", pc(erd$ldh_norm),
      62, 92, "fitted", "Rondeau 2020: 76.8 %")
  add("Ravulizumab", "Creatinine fall >= 25 % at 26 w, adults (%)", pc(erd$scr25),
      44, 74, "held-out", "Rondeau 2020: 58.9 %")
  add("Ravulizumab", "eGFR stage improvement at 26 w, adults (%)",
      pc(erd$gfr_stage_up), 53, 83, "held-out", "Rondeau 2020: 68.1 %")
  pra <- ahus_trial_pop("ARIC21", n = nsc(18))
  era <- ahus_endpoints(ahus_run_trial(pra, drug = "rav", weeks = 26))
  add("Ravulizumab", "Complete TMA response at 26 w, children (%)", pc(era$ctma),
      63, 93, "fitted", "Ariceta 2021: 77.8 %")
  add("Ravulizumab", "Platelet normalisation at 26 w, children (%)", pc(era$plt_norm),
      80, 100, "held-out", "Ariceta 2021: 94.4 %")
  add("Ravulizumab", "LDH normalisation at 26 w, children (%)", pc(era$ldh_norm),
      74, 100, "held-out", "Ariceta 2021: 88.9 %")
  add("Ravulizumab", "Median peak platelet rise at 26 w, children (10^9/L)",
      median(era$plt_peak_rise), 170, 320, "held-out", "Ariceta 2021: 246")
  add("Ravulizumab", "Median eGFR gain at 26 w, children (mL/min)",
      median(era$gfr_gain), 55, 105, "held-out",
      "Ariceta 2021: +80 mL/min from a baseline of 22")
  era50 <- ahus_endpoints(ahus_run_trial(pra, drug = "rav", weeks = 50),
                          window = 50 * 7)
  add("Ravulizumab", "Complete TMA response at 50 w, children (%)", pc(era50$ctma),
      80, 100, "held-out", "Ariceta 2021: 94.4 % by week 50")
  erv_ecu <- ahus_endpoints(ahus_run_trial(prd, drug = "ecu", weeks = 26))
  add("Ravulizumab", "Ravulizumab minus eculizumab in the same population (points)",
      pc(erd$ctma) - pc(erv_ecu$ctma), -10, 10, "falsifier",
      "Lee 2019 (301 study): ravulizumab is non-inferior to eculizumab")

  ## ── 12. Iptacopan ─────────────────────────────────────────────────────────
  eip <- ahus_endpoints(ahus_run_trial(pf, drug = "ipt", weeks = 26))
  add("Iptacopan", "Haematological normalisation at 26 w (%)", pc(eip$hn_any),
      60, 100, "held-out",
      "proximal AP inhibition controls complement-mediated TMA (APPELHUS)")
  ipr <- ahus_run_trial(pf[1:min(5, nrow(pf)), ], drug = "ipt", weeks = 26)
  add("Iptacopan", "C3 preserved above 60 % of normal at 26 w (% of patients)",
      100 * mean(tapply(ipr$C3, ipr$id, function(x) tail(x, 1) > 0.6 * 6500)),
      100, 100, "held-out", "factor B blockade stops C3 consumption")

  ## ── 13. Discontinuation ───────────────────────────────────────────────────
  # after stopping, patients meet new triggers (infections) at random times
  relapse <- function(geno, n, seed, months = 12) {
    set.seed(seed)
    pop <- ahus_vpop(n, adult = TRUE, seed = seed, lead_med = 10, ckd_p = 0.2)
    pop$geno <- geno
    fn <- ahus_sample_function(rep(geno, n), n)
    pop[, c("FH","MCP","CFI","C3GF","ABF0")] <- fn
    pop$exinj <- 0
    stop_day <- 10 + 500
    # triggers met after discontinuation are ordinary infections, milder than
    # the one that precipitated the first episode
    trig <- ifelse(runif(n) < 0.6, stop_day + runif(n, 20, months * 30), NA)
    amt  <- runif(n, 0.15, 0.55)
    s <- ahus_run_trial(pop, drug = "ecu", weeks = 100, stop_day = stop_day,
                        days = stop_day + months * 30, relapse_trigger = trig,
                        relapse_amt = amt)
    s <- s[s$time > stop_day + 20, ]
    mean(tapply(s$TMA, s$id, function(x) any(x > 0)))
  }
  nrl <- nsc(14)
  add("Discontinuation", "Relapse after stopping eculizumab, CFH (%)",
      100 * relapse("CFH", nrl, 21), 55, 95, "fitted",
      "Fakhouri 2017: 8/11 = 72 %")
  add("Discontinuation", "Relapse after stopping eculizumab, MCP (%)",
      100 * relapse("MCP", nrl, 22), 20, 80, "held-out",
      "Fakhouri 2017: 4/8 = 50 %")
  add("Discontinuation", "Relapse after stopping eculizumab, no rare variant (%)",
      100 * relapse("NONE", nrl, 23), 0, 25, "fitted",
      "Fakhouri 2017: 0/16")
  pdc <- ahus_trial_pop("FAKH21", n = nsc(55))
  pdc$exinj <- 0
  set.seed(5); trg <- ifelse(runif(nrow(pdc)) < 0.6,
                             10 + 500 + runif(nrow(pdc), 20, 360), NA)
  sdc <- ahus_run_trial(pdc, drug = "ecu", weeks = 100, stop_day = 10 + 500,
                        days = 10 + 500 + 360, relapse_trigger = trg,
                        relapse_amt = runif(nrow(pdc), 0.15, 0.55))
  sdc <- sdc[sdc$time > 530, ]
  add("Discontinuation", "Relapse in a mixed cohort after stopping (%)",
      100 * mean(tapply(sdc$TMA, sdc$id, function(x) any(x > 0))), 12, 40,
      "fitted", "Fakhouri 2021: 13/55 = 23 %")
  # restarting the drug at relapse restores the platelet count within a week
  rs <- ahus_run(ahus_params("CFH"), ecu = rbind(ahus_ecu_regimen(10, 20),
                 ahus_ecu_regimen(250, 20)), days = 400, delta = 1)
  rlp <- which(rs$time > 160 & rs$PLT < 150)
  rec <- which(rs$time > 250 & rs$PLT >= 150)
  add("Discontinuation", "Days from restarting eculizumab to platelets >= 150",
      if (length(rec)) rs$time[rec[1]] - 250 else NA, 1, 14, "held-out",
      "Fakhouri 2017: haematological remission within 7 days of restarting")
  add("Discontinuation", "The platelet count falls again after stopping (10^9/L)",
      if (length(rlp)) 250 - min(rs$PLT[rlp]) else 0, 100, 240, "structural",
      "relapse must be visible before the restart is tested")

  ## ── 14. Falsifiers ────────────────────────────────────────────────────────
  hc <- ahus_run(ahus_params("NORMAL", trigger = 1), days = 180, delta = 1)
  add("Falsifier", "A trigger alone, without a regulator defect, causes no TMA",
      max(hc$TMA), 0, 0, "falsifier",
      "incomplete penetrance: aHUS needs both a defect and a trigger")
  low <- ahus_run(ahus_params("CFH"),
                  ecu = transform(ahus_ecu_regimen(10, 26), amt = amt / 20),
                  days = 182, delta = 1)
  add("Falsifier", "One twentieth of the eculizumab dose leaves active TMA (days)",
      sum(low$TMA[low$time > 40]), 20, 182, "falsifier",
      "sub-stoichiometric anti-C5 cannot block C5; Volokhina 2017")
  add("Falsifier", "Free C5 on one twentieth of the dose (% of total)",
      100 * mean(low$C5FREE[low$time > 40] / low$C5[low$time > 40]), 5, 100,
      "falsifier", "molar stoichiometry")

  out <- do.call(rbind, rows)
  if (write) {
    if (is.null(path)) {
      d <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) ".")
      path <- file.path(if (dir.exists(d)) d else ".", "ahus_calibration.csv")
    }
    utils::write.csv(out, path, row.names = FALSE)
  }
  out
}

ahus_validate_report <- function(v = NULL) {
  if (is.null(v)) v <- ahus_validate(write = TRUE)
  cat(sprintf("\naHUS QSP v2 — %d/%d checks pass\n", sum(v$pass), nrow(v)))
  for (ty in unique(v$type)) {
    s <- v[v$type == ty, ]
    cat(sprintf("  %-12s %d/%d\n", ty, sum(s$pass), nrow(s)))
  }
  cat("\nMisses:\n")
  m <- v[!v$pass, ]
  if (!nrow(m)) cat("  (none)\n") else
    for (i in seq_len(nrow(m)))
      cat(sprintf("  [%s] %s: model %s, expected %s-%s (%s)\n", m$area[i], m$target[i],
                  m$model[i], m$lower[i], m$upper[i], m$source[i]))
  invisible(v)
}

## =============================================================================
## Script entry point 스크립트 실행
## =============================================================================

if (!interactive() && sys.nframe() == 0) {
  cat("aHUS QSP model v2.0 - validation run\n")
  v  <- ahus_validate(write = TRUE)
  ahus_validate_report(v)
  sc <- ahus_scenarios(days = 365)
  ss <- ahus_scenario_summary(sc)
  cat("\nScenario comparison (day 182 and day 365)\n")
  print(ss, row.names = FALSE)
  d <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) ".")
  utils::write.csv(ss, file.path(if (dir.exists(d)) d else ".",
                                 "ahus_scenarios.csv"), row.names = FALSE)
  cat("\nWrote ahus_calibration.csv and ahus_scenarios.csv\n")
}
