################################################################################
# Atypical Haemolytic Uraemic Syndrome (aHUS) — QSP model, version 2
#
# Rebuilt 2026-12-12 during the scheduled validation of this QSP library.
# See ./ahus_validation_report.md for what v1 got wrong and how v2 was checked.
#
# Structure — 26 ODE states, time in DAYS
#   Complement : C3, surface alternative-pathway convertase (C3b/Bb), free C5,
#                C5-mAb complex, endothelial MAC, soluble C5b-9
#   Drugs      : anti-C5 mAb, 2 compartments with full target-mediated
#                disposition (eculizumab or ravulizumab through its parameter
#                set); oral iptacopan (factor B) and danicopan (factor D) with
#                gut + central compartments; plasma-exchange factor-H repletion
#   Disease    : trigger, endothelial injury, microvascular thrombosis,
#                platelets, haemoglobin, free plasma haemoglobin, haptoglobin,
#                LDH, schistocytes, acute glomerular injury, irreversible
#                scarring, serum creatinine (mass balance), cumulative TMA days
#
# The healthy fixed point is imposed algebraically in $MAIN: every synthesis
# rate is computed from its steady-state constraint, so an untriggered subject
# with normal regulators does not drift. aHUS arises from lowering regulator
# activity (FH_ACT / FI_ACT / MCP_ACT) and applying a trigger — not from
# overwriting initial conditions. Drugs act only through their own
# compartments; there is no scenario switch inside the ODEs.
#
# Usage
#   source("ahus_mrgsolve_model.R")   # model + dosing helpers, nothing runs
#   Rscript ahus_mrgsolve_model.R     # scenarios + calibration + CSV output
################################################################################

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

ahus_code <- '
$PARAM @annotated
// ── Anti-C5 monoclonal antibody (eculizumab defaults) ───────────────────────
CL     : 0.31  : Linear clearance of the anti-C5 mAb (L/day)
V1     : 3.60  : Central volume of the anti-C5 mAb (L)
Q      : 0.22  : Intercompartmental clearance (L/day)
V2     : 2.90  : Peripheral volume (L)
MWAB   : 148.0 : Molecular weight of the anti-C5 mAb (kDa = ug/nmol)
KON    : 1.00  : C5-mAb association rate (1/nM/day)
KOFF   : 0.12  : C5-mAb dissociation rate (1/day)
KINT   : 0.10  : Elimination of the C5-mAb complex (1/day)
STOICH : 2.00  : C5 molecules bound per antibody (eculizumab is bivalent)
FREC   : 0.00  : Antibody recycled from the internalised complex (0-1)

// ── Oral proximal complement inhibitors ─────────────────────────────────────
KA_IPT  : 24.0 : Iptacopan absorption rate (1/day)
CLF_IPT : 168. : Iptacopan apparent clearance (L/day)
VF_IPT  : 150. : Iptacopan apparent volume (L)
IC50_FB : 0.35 : Iptacopan concentration for half-maximal factor-B block (mg/L)
IMAX_FB : 0.97 : Maximum factor-B block by iptacopan (fraction)
KA_DAN  : 18.0 : Danicopan absorption rate (1/day)
CLF_DAN : 300. : Danicopan apparent clearance (L/day)
VF_DAN  : 220. : Danicopan apparent volume (L)
IC50_FD : 0.30 : Danicopan concentration for half-maximal factor-D block (mg/L)
IMAX_FD : 0.85 : Maximum factor-D block by danicopan (fraction)

// ── Complement: C3 and the alternative-pathway convertase ───────────────────
C3REF   : 6500 : Healthy plasma C3 (nM; 1.2 g/L at 185 kDa)
KC3DEG  : 0.55 : C3 catabolic rate constant (1/day)
KTICK   : 0.020: C3 tickover / AP initiation rate constant (1/day)
KAMP    : 6.00 : AP amplification rate constant (1/day)
KSAT    : 200. : Convertase density at which amplification saturates (nM)
KDEC    : 1.00 : Intrinsic convertase decay (1/day)
KREG    : 12.0 : Regulator-driven convertase decay at full regulation (1/day)
FH_ACT  : 1.00 : Factor H activity (1 normal, 0 absent)
FI_ACT  : 1.00 : Factor I activity (1 normal)
MCP_ACT : 1.00 : MCP/CD46 surface cofactor activity (1 normal)
C3GOF   : 1.00 : C3 or factor-B gain-of-function multiplier on amplification
EREGLOSS: 0.70 : Loss of surface regulation at full endothelial injury

// ── Complement: C5, MAC and sC5b-9 ──────────────────────────────────────────
C5REF   : 395. : Healthy plasma C5 (nM; 75 ug/mL at 190 kDa)
KC5DEG  : 0.25 : C5 catabolic rate constant (1/day; t1/2 ~2.8 d)
KC5CAT  : 0.90 : Maximum C5 cleavage rate by the C5 convertase (1/day)
KM_C5   : 400. : Convertase density giving half-maximal C5 cleavage (nM)
HILL_C5 : 3.00 : Hill coefficient of C5-convertase assembly
CD59    : 1.00 : CD59 protection against MAC insertion (1 = normal)
KMACOFF : 2.00 : Endothelial MAC turnover (1/day)
KMAC50  : 300. : Endothelial MAC load giving half-maximal injury (x healthy)
HILL_MAC: 2.00 : Steepness of the sublytic-to-lytic MAC threshold
FSC5B9  : 24.0 : sC5b-9 formed per unit of C5 cleaved (ng/mL per nM/day)
KSC5B9  : 1.20 : sC5b-9 clearance (1/day)
SC59REF : 120. : Healthy sC5b-9 (ng/mL; assay normal <244)

// ── Trigger and endothelium ─────────────────────────────────────────────────
KTRIG   : 0.25 : Trigger decay rate (1/day)
TRIGAMP : 1.20 : Extra C3 tickover per unit trigger (fraction)
TRIGEND : 0.35 : Extra endothelial susceptibility per unit trigger (fraction)
KINJ    : 1.50 : Maximum endothelial injury rate (1/day)
KREP    : 0.12 : Endothelial repair rate (1/day)
KMT     : 1.10 : Maximum microthrombus formation rate (1/day)
E50_MT  : 0.55 : Endothelial injury giving half-maximal thrombus formation
HILL_MT : 4.00 : Steepness of the thrombosis threshold
KMTLYS  : 0.22 : Microthrombus resolution rate (1/day)

// ── Haematology ─────────────────────────────────────────────────────────────
PLTREF  : 250. : Healthy platelet count (10^9/L)
KPLTDEG : 0.10 : Platelet turnover (1/day; lifespan ~10 d)
KPLTCONS: 0.50 : Platelet consumption per unit microthrombosis (1/day)
HGBREF  : 14.0 : Healthy haemoglobin (g/dL)
KRBCDEG : 0.00833 : Red-cell turnover (1/day; lifespan 120 d)
KFRAG   : 0.022: Red-cell fragmentation per unit microthrombosis (1/day)
EPOSENS : 0.70 : Erythropoietic compensation lost per unit GFR loss (fraction)
KFHBCLR : 6.00 : Free plasma haemoglobin clearance (1/day)
FHBCONV : 1000.: Free haemoglobin per g/dL of fragmented Hb (mg/dL per g/dL)
HPTREF  : 1.20 : Healthy haptoglobin (g/L)
KHPTDEG : 0.17 : Haptoglobin turnover (1/day)
KHPTCONS: 0.120: Haptoglobin consumption per mg/dL of free haemoglobin (1/day)
LDHREF  : 180. : Healthy LDH (U/L)
KLDHCLR : 0.46 : LDH clearance (1/day)
KLDHREL : 4200.: LDH released per g/dL/day of fragmented haemoglobin (U/L)
KSCHF   : 3.00 : Schistocyte formation per unit microthrombosis (%/day)
KSCHCLR : 0.60 : Schistocyte clearance (1/day)

// ── Kidney ──────────────────────────────────────────────────────────────────
GFRREF  : 95.0 : Healthy GFR (mL/min/1.73m2)
CKDBASE : 0.00 : Pre-existing irreversible nephron loss (fraction)
KKINJ   : 0.450: Glomerular injury rate per unit microthrombosis (1/day)
KKREP   : 0.060: Glomerular recovery rate (1/day)
KSCAR   : 0.030: Conversion of sustained acute injury into scarring (1/day)
TXTHR   : 7.00 : Haemoglobin threshold for transfusion support (g/dL)
TXRATE  : 0.15 : Haemoglobin gain from transfusion support (g/dL/day)
DIALGFR : 10.0 : Clearance provided by renal replacement therapy (mL/min)
DIALTHR : 10.0 : eGFR at which renal replacement therapy is started (mL/min)
CRGEN   : 1150.: Creatinine generation (mg/day)
VCR     : 42.0 : Creatinine distribution volume (L)

// ── Plasma exchange ─────────────────────────────────────────────────────────
KPEXDEG : 0.115: Decay of exchanged factor-H activity (1/day)
PEXMAX  : 0.30 : Maximum regulator activity restored by plasma exchange
PEXK    : 0.50 : Exchanged factor-H level giving half the maximum effect

$CMT @annotated
AB_C   : Anti-C5 mAb, central (nmol)
AB_P   : Anti-C5 mAb, peripheral (nmol)
CPX    : C5-mAb complex (nM)
C5     : Free plasma C5 (nM)
C3     : Plasma C3 (nM)
C3BS   : Surface alternative-pathway convertase (nM equivalent)
MAC    : Endothelial membrane attack complex (relative units)
SC5B9  : Soluble C5b-9 (ng/mL)
IPT_G  : Iptacopan, gut (mg)
IPT_C  : Iptacopan, central (mg)
DAN_G  : Danicopan, gut (mg)
DAN_C  : Danicopan, central (mg)
TRIG   : Complement-activating trigger (relative units)
PEX    : Exchanged factor-H activity (fraction)
EINJ   : Endothelial injury (0-1)
MT     : Microvascular thrombosis (0-1)
PLT    : Platelet count (10^9/L)
HGB    : Haemoglobin (g/dL)
FHB    : Free plasma haemoglobin (mg/dL)
HPT    : Haptoglobin (g/L)
LDH    : Lactate dehydrogenase (U/L)
SCHIS  : Schistocytes (%)
KINJA  : Acute glomerular injury (fraction of nephrons)
SCAR   : Irreversible nephron loss (fraction)
SCR    : Serum creatinine (mg/dL)
CUMTMA : Cumulative days with active TMA (days)

$SET end=365, delta=1, maxsteps=500000, rtol=1e-8, atol=1e-10

$GLOBAL
#define MTFORM(e) (KMT * pow((e), HILL_MT) / (pow(E50_MT, HILL_MT) + pow((e), HILL_MT)))
// Steady-state constants, computed once per individual in $MAIN and reused in
// $ODE so that production terms and initial conditions can never disagree.
double S_C3, S_C5, S_SC59, S_PLT, S_HGB, S_HPT, S_LDH;
double C3BSH, VC5H, EINJH, MTH, FRAGH, FHBH, SCHISH, KINJH;

$MAIN
C3BSH = KTICK * C3REF / (KDEC + KREG - KAMP);
double FORMH = KTICK * C3REF + KAMP * C3BSH / (1.0 + C3BSH / KSAT);
S_C3  = KC3DEG * C3REF + FORMH;

double HILLH = pow(C3BSH, HILL_C5) / (pow(KM_C5, HILL_C5) + pow(C3BSH, HILL_C5));
VC5H   = KC5CAT * HILLH * C5REF;
S_C5   = KC5DEG * C5REF + VC5H;
S_SC59 = KSC5B9 * SC59REF - FSC5B9 * VC5H;

// healthy endothelial MAC load is 1 by construction
double DRIVEH = KINJ * pow(1.0 / CD59, HILL_MAC)
                / (pow(KMAC50, HILL_MAC) + pow(1.0 / CD59, HILL_MAC));
EINJH  = DRIVEH / (DRIVEH + KREP);
MTH    = MTFORM(EINJH) / (MTFORM(EINJH) + KMTLYS);
S_PLT  = PLTREF * (KPLTDEG + KPLTCONS * MTH);
FRAGH  = KFRAG * MTH * HGBREF;
S_HGB  = KRBCDEG * HGBREF + FRAGH;
FHBH   = FHBCONV * FRAGH / KFHBCLR;
S_HPT  = KHPTDEG * HPTREF + KHPTCONS * FHBH * HPTREF;
S_LDH  = KLDHCLR * LDHREF - KLDHREL * FRAGH;
SCHISH = KSCHF * MTH / KSCHCLR;
KINJH  = KKINJ * MTH / (KKINJ * MTH + KKREP);

if(NEWIND <= 1) {
  C3_0    = C3REF;
  C5_0    = C5REF;
  C3BS_0  = C3BSH;
  MAC_0   = 1.0;
  SC5B9_0 = SC59REF;
  PLT_0   = PLTREF;
  HGB_0   = HGBREF;
  HPT_0   = HPTREF;
  LDH_0   = LDHREF;
  EINJ_0  = EINJH;
  MT_0    = MTH;
  FHB_0   = FHBH;
  SCHIS_0 = SCHISH;
  KINJA_0 = KINJH;
  SCAR_0  = CKDBASE;
  double FUNCH = 1.0 - KINJH - CKDBASE;
if(FUNCH < 0.02) FUNCH = 0.02;
  SCR_0   = CRGEN / (GFRREF * FUNCH * 1.44 * 10.0);
}

$ODE
// ── Drug concentrations and proximal inhibition ─────────────────────────────
double AB_free = AB_C / V1;
double C_IPT   = IPT_C / VF_IPT;
double C_DAN   = DAN_C / VF_DAN;
double I_FB    = IMAX_FB * C_IPT / (IC50_FB + C_IPT);
double I_FD    = IMAX_FD * C_DAN / (IC50_FD + C_DAN);
double PROX    = (1.0 - I_FB) * (1.0 - I_FD);

// ── Regulation available at the endothelial surface ─────────────────────────
double REG = FH_ACT * FI_ACT * MCP_ACT + PEXMAX * PEX / (PEXK + PEX);
if(REG > 1.0) REG = 1.0;
// regulation is lost only once injury is substantial, so the quiescent state
// of a carrier is robust while a full-blown flare is self-sustaining
double REG_SURF = REG * (1.0 - EREGLOSS * EINJ * EINJ * EINJ)
                      * (1.0 - TRIGEND * TRIG);
if(REG_SURF < 0.0) REG_SURF = 0.0;

// ── Alternative pathway ─────────────────────────────────────────────────────
double INIT_FLUX = KTICK * C3 * (1.0 + TRIGAMP * TRIG);
double AMP_FLUX  = KAMP * C3GOF * C3BS / (1.0 + C3BS / KSAT) * (C3 / C3REF);
double FORM      = (INIT_FLUX + AMP_FLUX) * PROX;
double DECAY     = (KDEC + KREG * REG_SURF) * C3BS;

dxdt_C3   = S_C3 - KC3DEG * C3 - FORM;
dxdt_C3BS = FORM - DECAY;

// ── C5 cleavage, antibody binding, MAC, sC5b-9 ──────────────────────────────
double HILLC = pow(C3BS, HILL_C5) / (pow(KM_C5, HILL_C5) + pow(C3BS, HILL_C5));
double VC5   = KC5CAT * HILLC * C5;
double BIND  = KON * (STOICH * AB_free) * C5 - KOFF * CPX;  // nM C5 bound/day

dxdt_C5    = S_C5 - KC5DEG * C5 - VC5 - BIND;
dxdt_CPX   = BIND - KINT * CPX;
dxdt_AB_C  = -(CL / V1) * AB_C - (Q / V1) * AB_C + (Q / V2) * AB_P
             - (BIND / STOICH) * V1 + FREC * KINT * CPX / STOICH * V1;
dxdt_AB_P  =  (Q / V1) * AB_C - (Q / V2) * AB_P;
dxdt_MAC   = KMACOFF * (VC5 / VC5H - MAC);   // MAC in multiples of healthy
dxdt_SC5B9 = S_SC59 + FSC5B9 * VC5 - KSC5B9 * SC5B9;

// ── Oral drugs ──────────────────────────────────────────────────────────────
dxdt_IPT_G = -KA_IPT * IPT_G;
dxdt_IPT_C =  KA_IPT * IPT_G - (CLF_IPT / VF_IPT) * IPT_C;
dxdt_DAN_G = -KA_DAN * DAN_G;
dxdt_DAN_C =  KA_DAN * DAN_G - (CLF_DAN / VF_DAN) * DAN_C;

// ── Trigger and plasma exchange ─────────────────────────────────────────────
dxdt_TRIG = -KTRIG * TRIG;
dxdt_PEX  = -KPEXDEG * PEX;

// ── Endothelium and microvascular thrombosis ────────────────────────────────
double SUSC   = 1.0 + TRIGEND * TRIG;
double MACEFF = MAC / CD59;                  // CD59 loss lowers the threshold
double DRIVE  = KINJ * pow(MACEFF, HILL_MAC)
                / (pow(KMAC50, HILL_MAC) + pow(MACEFF, HILL_MAC));
dxdt_EINJ = DRIVE * SUSC * (1.0 - EINJ) - KREP * EINJ;
dxdt_MT   = MTFORM(EINJ) * (1.0 - MT) - KMTLYS * MT;

// ── Haematology ─────────────────────────────────────────────────────────────
dxdt_PLT = S_PLT - KPLTDEG * PLT - KPLTCONS * MT * PLT;

double FUNC    = 1.0 - KINJA - SCAR;            // functioning nephron mass
if(FUNC < 0.02) FUNC = 0.02;
double GFR_NOW = GFRREF * FUNC;
double EPO_F   = 1.0 - EPOSENS * (1.0 - FUNC);
if(EPO_F < 0.1) EPO_F = 0.1;
double FRAG    = KFRAG * MT * HGB;

// transfusion support, switched on smoothly below the threshold so that the
// right-hand side stays differentiable for the solver
double TX = TXRATE / (1.0 + exp((HGB - TXTHR) / 0.20));
dxdt_HGB = S_HGB * EPO_F + TX - KRBCDEG * HGB - FRAG;
dxdt_FHB = FHBCONV * FRAG - KFHBCLR * FHB;
dxdt_HPT = S_HPT - KHPTDEG * HPT - KHPTCONS * FHB * HPT;
dxdt_LDH = S_LDH + KLDHREL * FRAG - KLDHCLR * LDH;
dxdt_SCHIS = KSCHF * MT - KSCHCLR * SCHIS;

// ── Kidney ──────────────────────────────────────────────────────────────────
dxdt_KINJA = KKINJ * MT * (1.0 - KINJA - SCAR) - KKREP * KINJA;
// scarring is driven by the fraction of the SURVIVING nephrons that are
// acutely injured, so sustained TMA keeps destroying what is left
double FRACINJ = KINJA / ((1.0 - SCAR) < 0.02 ? 0.02 : (1.0 - SCAR));
dxdt_SCAR  = KSCAR * FRACINJ * FRACINJ * (1.0 - SCAR);
// renal replacement therapy is started below DIALTHR (smooth switch)
double CLEFF = GFR_NOW + DIALGFR / (1.0 + exp((GFR_NOW - DIALTHR) / 1.0));
dxdt_SCR   = (CRGEN - CLEFF * 1.44 * SCR * 10.0) / (VCR * 10.0);

// ── Cumulative TMA burden ───────────────────────────────────────────────────
dxdt_CUMTMA = 1.0 / (1.0 + exp((PLT - 150.0) / 5.0))
              * 1.0 / (1.0 + exp((1.5 * LDHREF - LDH) / 15.0));

$TABLE
capture ABug   = AB_C / V1 * MWAB / 1000.0;
capture ABtot  = (AB_C / V1 + CPX / STOICH) * MWAB / 1000.0;
capture C5ug   = C5 * 190.0 / 1000.0;
capture C5tot  = (C5 + CPX) * 190.0 / 1000.0;
capture C5blk  = 1.0 - C5 / C5REF;
capture CH50   = 100.0 * pow(C5 / C5REF, 1.8);
capture C3gL   = C3 * 185.0 / 1e6;
capture IPTmg  = IPT_C / VF_IPT;
capture DANmg  = DAN_C / VF_DAN;
capture MACrel = MAC;
capture eGFR   = GFRREF * ((1.0 - KINJA - SCAR) < 0.02 ? 0.02 : (1.0 - KINJA - SCAR));
capture LDHuln = LDH / LDHREF;
capture TMA    = (PLT < 150.0 && LDH > 1.5 * LDHREF) ? 1.0 : 0.0;
capture DIAL   = (GFRREF * (1.0 - KINJA - SCAR) < 15.0) ? 1.0 : 0.0;
capture HEMNRM = (PLT >= 150.0 && LDH <= LDHREF) ? 1.0 : 0.0;
'

#' Compile the aHUS v2 model
ahus_model <- function() mcode("ahus_qsp_v2", ahus_code, quiet = TRUE)

################################################################################
# Dosing helpers — time in days
################################################################################

AHUS_CMT <- c(AB = 1, IPT_G = 9, DAN_G = 11, TRIG = 13, PEX = 14)

#' Eculizumab, adult label: 900 mg weekly x 4, then 1200 mg every 2 weeks.
#' Amounts are given in nmol (1200 mg / 148 kDa = 8108 nmol).
ev_eculizumab <- function(start = 0, weeks = 52) {
  n_maint <- max(1, floor((weeks * 7 - (start + 28)) / 14) + 1)
  ev(time = start, amt = 900 / 148 * 1000, cmt = AHUS_CMT[["AB"]],
     ii = 7, addl = 3) +
    ev(time = start + 28, amt = 1200 / 148 * 1000, cmt = AHUS_CMT[["AB"]],
       ii = 14, addl = n_maint - 1)
}

#' Eculizumab, paediatric weight-band label
ev_eculizumab_ped <- function(wt, start = 0, weeks = 52) {
  b <- if (wt >= 40) c(600, 900, 7, 2, 14) else
       if (wt >= 30) c(600, 900, 7, 2, 14) else
       if (wt >= 20) c(600, 600, 7, 2, 14) else
       if (wt >= 10) c(600, 300, 7, 1, 21) else c(300, 300, 7, 1, 21)
  if (wt >= 40) b <- c(900, 1200, 7, 4, 14)
  n_ind <- b[4]; ii_m <- b[5]
  t_m <- start + n_ind * 7
  n_m <- max(1, floor((weeks * 7 - t_m) / ii_m) + 1)
  ev(time = start, amt = b[1] / 148 * 1000, cmt = AHUS_CMT[["AB"]],
     ii = 7, addl = n_ind - 1) +
    ev(time = t_m, amt = b[2] / 148 * 1000, cmt = AHUS_CMT[["AB"]],
       ii = ii_m, addl = n_m - 1)
}

#' Ravulizumab, adult weight-based label (loading, then every 8 weeks)
ev_ravulizumab <- function(start = 0, weeks = 52, wt = 70) {
  load  <- if (wt >= 100) 3000 else if (wt >= 60) 2700 else 2400
  maint <- if (wt >= 100) 3600 else if (wt >= 60) 3300 else 3000
  n <- max(1, floor((weeks * 7 - (start + 15)) / 56) + 1)
  ev(time = start, amt = load / 148 * 1000, cmt = AHUS_CMT[["AB"]]) +
    ev(time = start + 15, amt = maint / 148 * 1000, cmt = AHUS_CMT[["AB"]],
       ii = 56, addl = n - 1)
}

#' Ravulizumab PK parameter set (Fc-engineered: slower clearance, same target)
ravulizumab_param <- list(CL = 0.067, V1 = 5.00, Q = 0.20, V2 = 3.00,
                          KON = 1.00, KOFF = 0.12, KINT = 0.25, FREC = 0.75)

ev_iptacopan <- function(start = 0, weeks = 52, dose = 200) {
  ev(time = start, amt = dose, cmt = AHUS_CMT[["IPT_G"]],
     ii = 0.5, addl = weeks * 14 - 1)
}

ev_danicopan <- function(start = 0, weeks = 52, dose = 150) {
  ev(time = start, amt = dose, cmt = AHUS_CMT[["DAN_G"]],
     ii = 1 / 3, addl = weeks * 21 - 1)
}

#' Plasma exchange, 1.5 plasma volumes: daily x5, then 5 sessions a week
ev_pex <- function(start = 0, n_daily = 5, weeks = 2, potency = 0.75) {
  d <- ev(time = start, amt = potency, cmt = AHUS_CMT[["PEX"]],
          ii = 1, addl = n_daily - 1)
  if (weeks > 0) {
    d <- d + ev(time = start + n_daily, amt = potency,
                cmt = AHUS_CMT[["PEX"]], ii = 7 / 5, addl = weeks * 5 - 1)
  }
  d
}

ev_trigger <- function(time = 0, size = 1) {
  ev(time = time, amt = size, cmt = AHUS_CMT[["TRIG"]])
}

#' A patient with a complement-regulator defect
ahus_patient <- function(mod, FH = 0.35, FI = 1, MCP = 1, CKD = 0, GOF = 1) {
  param(mod, FH_ACT = FH, FI_ACT = FI, MCP_ACT = MCP,
        CKDBASE = CKD, C3GOF = GOF)
}

################################################################################
# Scenario library
################################################################################

#' The ten reference scenarios. Each returns a data frame of model output.
ahus_scenarios <- function(mod, end = 365, delta = 0.5) {
  base <- function(m, e, ...) {
    mrgsim(m, events = e, end = end, delta = delta, ...) %>% as.data.frame()
  }
  pt  <- function(...) ahus_patient(mod, ...)
  trg <- ev_trigger(0, 1)

  list(
    "Healthy control" =
      mrgsim(mod, end = end, delta = delta) %>% as.data.frame(),
    "aHUS flare, untreated" =
      base(pt(), trg),
    "Plasma exchange only" =
      base(pt(), trg + ev_pex(1)),
    "Eculizumab, day 2" =
      base(pt(), trg + ev_eculizumab(2, weeks = ceiling(end / 7))),
    "Eculizumab, day 14 (delayed)" =
      base(pt(), trg + ev_eculizumab(14, weeks = ceiling(end / 7))),
    "Eculizumab, paediatric 25 kg" =
      base(pt(CKD = 0), trg + ev_eculizumab_ped(25, 2, ceiling(end / 7))),
    "Ravulizumab, day 2" =
      base(do.call(param, c(list(pt()), ravulizumab_param)),
           trg + ev_ravulizumab(2, weeks = ceiling(end / 7))),
    "Iptacopan monotherapy" =
      base(pt(), trg + ev_iptacopan(2, weeks = ceiling(end / 7))),
    "Eculizumab + danicopan" =
      base(pt(), trg + ev_eculizumab(2, weeks = ceiling(end / 7)) +
             ev_danicopan(2, weeks = ceiling(end / 7))),
    "Eculizumab stopped at month 6 (CFH)" =
      base(pt(FH = 0.35), trg + ev_eculizumab(2, weeks = 26))
  )
}

################################################################################
# Virtual population and trial emulation
################################################################################

#' Build a virtual aHUS population presenting with an acute TMA episode.
#'
#' Each patient has a complement-regulator defect, a trigger of random size,
#' some pre-existing nephron loss and a random diagnostic delay before therapy
#' starts. Patients are screened on the trial entry criteria at the day
#' treatment would start, exactly as in the single-arm trials.
ahus_population <- function(n = 200, seed = 20261212,
                            fh_meanlog = log(0.47), fh_sdlog = 0.30,
                            trig_meanlog = log(1.0), trig_sdlog = 0.35,
                            ckd_max = 0.45, delay_meanlog = log(18),
                            delay_sdlog = 1.00, pex_frac = 0.85,
                            paediatric = FALSE) {
  set.seed(seed)
  fh <- pmin(0.80, pmax(0.12, rlnorm(n, fh_meanlog, fh_sdlog)))
  data.frame(
    ID       = seq_len(n),
    FH_ACT   = fh,
    TRIGSIZE = pmin(3, rlnorm(n, trig_meanlog, trig_sdlog)),
    CKDBASE  = runif(n, 0, ckd_max),
    KPLTCONS = exp(rnorm(n, log(0.50), 0.35)),
    KKREP    = exp(rnorm(n, log(0.060), 0.30)),
    KSCAR    = exp(rnorm(n, log(0.030), 0.50)),
    START    = pmin(150, pmax(4, round(rlnorm(n, delay_meanlog, delay_sdlog)))),
    PEXPRE   = as.integer(runif(n) < pex_frac),
    WT       = if (paediatric) runif(n, 6, 38) else rep(70, n)
  )
}

#' Simulate a single-arm trial of a C5 inhibitor in that population.
#'
#' drug: "eculizumab", "ravulizumab", "none" or "iptacopan"
#' Returns one row per patient with the trial endpoints at `weeks`.
ahus_trial <- function(mod, pop, drug = "eculizumab", weeks = 26,
                       paediatric = FALSE, stop_day = NULL, h_death = 0.0055) {
  end <- max(pop$START) + weeks * 7 + 1
  idata <- pop[, c("ID", "FH_ACT", "CKDBASE", "KPLTCONS", "KKREP", "KSCAR")]
  if (paediatric) {
    idata$CL <- 0.31 * (pop$WT / 70)^0.75
    idata$V1 <- 3.60 * (pop$WT / 70)
    idata$V2 <- 2.90 * (pop$WT / 70)
    idata$Q  <- 0.22 * (pop$WT / 70)^0.75
    idata$CRGEN <- 1150 * (pop$WT / 70)^0.75
    idata$VCR   <- 42 * (pop$WT / 70)
  }
  if (drug == "ravulizumab") {
    for (nm in names(ravulizumab_param)) idata[[nm]] <- ravulizumab_param[[nm]]
  }

  dose <- do.call(rbind, lapply(seq_len(nrow(pop)), function(i) {
    p  <- pop[i, ]
    tw <- ceiling((p$START + weeks * 7 + 10) / 7)
    e  <- ev_trigger(0, p$TRIGSIZE)
    if (isTRUE(p$PEXPRE == 1L) && p$START > 6) {
      e <- e + ev_pex(3, n_daily = 5,
                      weeks = max(0, floor((p$START - 8) / 7)))
    }
    if (drug == "eculizumab") {
      e <- e + (if (paediatric) ev_eculizumab_ped(p$WT, p$START, tw)
                else ev_eculizumab(p$START, tw))
    } else if (drug == "ravulizumab") {
      e <- e + ev_ravulizumab(p$START, tw, p$WT)
    } else if (drug == "iptacopan") {
      e <- e + ev_iptacopan(p$START, tw)
    }
    d <- as.data.frame(e)
    if (!is.null(stop_day)) d <- d[d$time <= stop_day | d$cmt == AHUS_CMT[["TRIG"]], ]
    d$ID <- p$ID
    d
  }))

  out <- mrgsim(mod, data = dose, idata = idata, end = end, delta = 1,
                recover = "ID") %>% as.data.frame()

  # observation model: the trials read scheduled laboratory values, with assay
  # and biological variability, and require normalisation to be confirmed on
  # two measurements at least four weeks apart (Fakhouri 2016, Rondeau 2020)
  set.seed(9001)
  res <- do.call(rbind, lapply(seq_len(nrow(pop)), function(i) {
    p <- pop[i, ]
    o <- out[out$ID == p$ID, ]
    b <- o[o$time == p$START, ][1, ]          # baseline = day therapy starts
    w <- o[o$time == p$START + weeks * 7, ][1, ]
    win <- o[o$time >= p$START & o$time <= p$START + weeks * 7, ]
    vis <- p$START + seq(28, weeks * 7, by = 14)
    ov  <- o[o$time %in% vis, ]
    plt_obs <- ov$PLT * exp(rnorm(nrow(ov), 0, 0.17))
    ldh_obs <- ov$LDH * exp(rnorm(nrow(ov), 0, 0.13))
    norm_v  <- plt_obs >= 150 & ldh_obs <= 180 * 1.1
    confirmed <- any(norm_v[-length(norm_v)] & norm_v[-1])   # 4 weeks apart
    scr_obs_b <- b$SCR * exp(rnorm(1, 0, 0.07))
    scr_obs_w <- w$SCR * exp(rnorm(1, 0, 0.07))
    # death or withdrawal before the endpoint: hazard rises with the thrombotic
    # burden and with dialysis dependence; such patients are non-responders
    haz <- sum(h_death * win$MT * (1 + 1.5 * (win$eGFR < 15)))
    alive <- runif(1) > (1 - exp(-haz))
    data.frame(
      ID = p$ID, FH = p$FH_ACT, START = p$START,
      PLT0 = b$PLT, LDH0 = b$LDH, SCR0 = b$SCR, GFR0 = b$eGFR, HGB0 = b$HGB,
      PLTw = w$PLT, LDHw = w$LDH, SCRw = w$SCR, GFRw = w$eGFR, HGBw = w$HGB,
      # trial entry criteria (Fakhouri 2016 / Rondeau 2020)
      eligible = b$PLT < 150 & b$LDH >= 1.5 * 180 & b$SCR > 1.1 & b$HGB < 13.5,
      dialysis0 = b$eGFR < 15,
      dialysisw = !alive | w$eGFR < 15,
      alive     = alive,
      plt_norm  = alive && any(plt_obs >= 150),
      ldh_norm  = alive && any(ldh_obs <= 180 * 1.1),
      hem_confirmed = alive && confirmed,
      scr25     = (scr_obs_b - scr_obs_w) / scr_obs_b >= 0.25,
      scr_stable = (scr_obs_w - scr_obs_b) / scr_obs_b < 0.25,
      gfr_gain  = w$eGFR - b$eGFR,
      plt_gain  = w$PLT - b$PLT,
      tma_days  = max(win$CUMTMA) - min(win$CUMTMA)
    )
  }))
  res$complete_tma <- res$hem_confirmed & res$scr25
  res$complete_tma_fak <- res$hem_confirmed & res$scr_stable
  res$hem_norm <- res$hem_confirmed
  res
}

#' Relapse after stopping a C5 inhibitor: fraction with a new TMA episode
ahus_relapse <- function(mod, pop, treat_days = 365, follow_days = 450) {
  end <- treat_days + follow_days
  idata <- pop[, c("ID", "FH_ACT", "CKDBASE", "KPLTCONS", "KKREP", "KSCAR")]
  dose <- do.call(rbind, lapply(seq_len(nrow(pop)), function(i) {
    p <- pop[i, ]
    e <- ev_trigger(0, p$TRIGSIZE) +
      ev_eculizumab(p$START, ceiling(treat_days / 7))
    # new environmental triggers arrive during follow-up
    set.seed(p$ID * 7 + 1)
    nt <- rpois(1, (follow_days / 365) * 0.9)
    if (nt > 0) {
      tt <- sort(runif(nt, treat_days + 10, end - 30))
      e <- e + ev(time = tt, amt = pmin(2, rlnorm(nt, log(0.40), 0.45)),
                  cmt = AHUS_CMT[["TRIG"]])
    }
    d <- as.data.frame(e)
    d <- d[!(d$cmt == AHUS_CMT[["AB"]] & d$time > treat_days), ]
    d$ID <- p$ID
    d
  }))
  out <- mrgsim(mod, data = dose, idata = idata, end = end, delta = 1,
                recover = "ID") %>% as.data.frame()
  do.call(rbind, lapply(seq_len(nrow(pop)), function(i) {
    o <- out[out$ID == pop$ID[i] & out$time > treat_days + 14, ]
    data.frame(ID = pop$ID[i], FH = pop$FH_ACT[i],
               relapse = any(o$PLT < 150 & o$LDH > 1.5 * 180))
  }))
}

################################################################################
# Calibration / validation harness
################################################################################

.chk <- function(area, check, value, lo, hi, type, source) {
  value <- value[1]   # dose records can duplicate a time point
  data.frame(area = area, check = check, value = round(value, 4),
             lo = lo, hi = hi,
             result = ifelse(is.finite(value) & value >= lo & value <= hi,
                             "PASS", "MISS"),
             type = type, source = source, stringsAsFactors = FALSE)
}

#' Run every calibration check and return the table
ahus_validate <- function(mod = ahus_model(), n_pop = 150, quiet = FALSE) {
  say <- function(...) if (!quiet) cat(..., "\n")
  R <- list()

  ## ── Structural ───────────────────────────────────────────────────────────
  say("structural checks")
  dedup <- function(x) { x <- as.data.frame(x); x[!duplicated(x$time), ] }
  h <- dedup(mrgsim(mod, end = 365, delta = 1))
  v <- c("C3", "C5", "PLT", "HGB", "LDH", "HPT", "eGFR", "SC5B9")
  drift <- max(abs(sapply(v, function(k) (h[[k]][366] - h[[k]][1]) / h[[k]][1])))
  R[[1]] <- .chk("Structural",
                 "Healthy subject, 1 year: largest relative drift of any observable",
                 drift, 0, 0.01, "structural", "fixed point by construction")
  R[[2]] <- .chk("Structural", "Healthy eGFR (mL/min/1.73m2)", h$eGFR[1],
                 90, 95, "structural", "GFRREF with baseline injury removed")
  R[[3]] <- .chk("Structural", "Healthy CH50 (% of normal)", h$CH50[1],
                 99, 101, "structural", "no complement consumption at baseline")
  cr <- h[366, ]
  R[[4]] <- .chk("Structural",
                 "Creatinine mass balance: generation / (eGFR x serum creatinine)",
                 1150 / (cr$eGFR * 1.44 * cr$SCR * 10), 0.98, 1.02,
                 "structural", "steady-state mass balance")
  carrier <- dedup(mrgsim(ahus_patient(mod, FH = 0.5), end = 730, delta = 1))
  R[[5]] <- .chk("Structural",
                 "CFH carrier with no trigger, 2 years: platelet count (10^9/L)",
                 carrier$PLT[731], 200, 250, "structural",
                 "incomplete penetrance: a trigger is required")
  R[[6]] <- .chk("Structural",
                 "CFH carrier with no trigger, 2 years: eGFR (mL/min/1.73m2)",
                 carrier$eGFR[731], 80, 95, "structural",
                 "incomplete penetrance: a trigger is required")

  ## ── PK / PD ──────────────────────────────────────────────────────────────
  say("PK and PD checks")
  pt <- ahus_patient(mod, FH = 0.35)
  e  <- dedup(mrgsim(pt, events = ev_trigger(0, 1) +
                               ev_eculizumab(2, weeks = 60), end = 420, delta = 1))
  tr_days <- seq(169, 351, 14)   # pre-dose, maintenance doses fall on 30+14k
  R[[7]] <- .chk("PK", "Eculizumab 1200 mg q2w: free drug trough (ug/mL)",
                 mean(e$ABug[e$time %in% tr_days]), 50, 150, "fitted",
                 "Peffault de Latour 2015: free eculizumab >50 ug/mL blocks CH50")
  R[[8]] <- .chk("PK", "Eculizumab trough: free C5 (ug/mL)",
                 mean(e$C5ug[e$time %in% tr_days]), 0, 0.5, "held-out",
                 "complete blockade defined as free C5 <0.5 ug/mL")
  R[[9]] <- .chk("PK", "Eculizumab trough: CH50 (% of normal)",
                 mean(e$CH50[e$time %in% tr_days]), 0, 10, "held-out",
                 "Peffault de Latour 2015: CH50 <=10 % of normal")
  R[[10]] <- .chk("PK", "Eculizumab: total C5 accumulation (x baseline)",
                  e$C5tot[e$time == 350] / e$C5tot[e$time == 0], 2, 5,
                  "held-out", "C5 is retained in the complex, total C5 rises")
  off <- dedup(mrgsim(pt, events = ev_trigger(0, 1) +
                                ev_eculizumab(2, weeks = 26), end = 420, delta = 1))
  i1 <- which(off$time == 190); i2 <- which(off$time == 210)
  R[[11]] <- .chk("PK", "Eculizumab: terminal half-life after the last dose (days)",
                  log(2) * 20 / log(off$ABtot[i1] / off$ABtot[i2]), 7, 16,
                  "held-out", "reported mean terminal half-life ~11 days")
  rv <- dedup(mrgsim(do.call(param, c(list(pt), ravulizumab_param)),
                             events = ev_trigger(0, 1) +
                               ev_ravulizumab(2, weeks = 60), end = 420, delta = 1))
  R[[12]] <- .chk("PK", "Ravulizumab 3300 mg q8w: free drug trough (ug/mL)",
                  mean(rv$ABug[rv$time %in% c(240, 296)]), 175, 600, "fitted",
                  "label target trough >=175 ug/mL")
  R[[13]] <- .chk("PK", "Ravulizumab trough: free C5 (ug/mL)",
                  mean(rv$C5ug[rv$time %in% c(240, 296)]), 0, 0.5, "held-out",
                  "Rondeau 2020: immediate, complete and sustained C5 inhibition")
  ip <- dedup(mrgsim(pt, events = ev_iptacopan(0, weeks = 6),
                             end = 42, delta = 0.1))
  w <- ip$time > 28
  R[[14]] <- .chk("PK", "Iptacopan 200 mg bid: Cmax at steady state (mg/L)",
                  max(ip$IPTmg[w]), 1, 6, "fitted",
                  "assumption: 200 mg bid gives low-mg/L peaks")
  R[[15]] <- .chk("PK", "Iptacopan 200 mg bid: Ctrough at steady state (mg/L)",
                  min(ip$IPTmg[w]), 0.3, 3, "fitted", "assumption, same source")
  dn <- dedup(mrgsim(pt, events = ev_danicopan(0, weeks = 6),
                             end = 42, delta = 0.1))
  R[[16]] <- .chk("PK", "Danicopan 150 mg tid: average concentration (mg/L)",
                  mean(dn$DANmg[dn$time > 28]), 0.3, 4, "assumption",
                  "assumption: add-on factor-D inhibitor exposure")

  ## ── Complement ───────────────────────────────────────────────────────────
  say("complement checks")
  R[[17]] <- .chk("Complement", "Healthy plasma C3 (g/L)", h$C3gL[1],
                  0.9, 1.8, "fitted", "reference range 0.9-1.8 g/L")
  R[[18]] <- .chk("Complement", "Healthy plasma C5 (ug/mL)", h$C5ug[1],
                  60, 90, "fitted", "reference ~75 ug/mL")
  R[[19]] <- .chk("Complement", "Healthy sC5b-9 (ng/mL)", h$SC5B9[1],
                  0, 244, "fitted", "assay normal range <244 ng/mL")
  nat <- dedup(mrgsim(pt, events = ev_trigger(0, 1), end = 120, delta = 1))
  R[[20]] <- .chk("Complement", "Untreated aHUS flare, day 14: plasma C3 (g/L)",
                  nat$C3gL[15], 0.5, 1.1, "held-out",
                  "C3 is low in roughly half of aHUS patients")
  R[[21]] <- .chk("Complement", "Untreated aHUS flare, day 14: sC5b-9 (ng/mL)",
                  nat$SC5B9[15], 300, 2000, "held-out",
                  "Noris 2014: sC5b-9 raised in active aHUS")
  R[[22]] <- .chk("Complement", "Eculizumab: sC5b-9 after 8 weeks (ng/mL)",
                  e$SC5B9[e$time == 56], 0, 244, "held-out",
                  "Noris 2014: sC5b-9 normalises on eculizumab")
  ipf <- dedup(mrgsim(pt, events = ev_trigger(0, 1) +
                                ev_iptacopan(2, weeks = 20), end = 140, delta = 1))
  R[[23]] <- .chk("Complement", "Iptacopan: CH50 at week 8 (% of normal)",
                  ipf$CH50[ipf$time == 56], 80, 105, "held-out",
                  "proximal inhibition spares the terminal pathway")

  ## ── Untreated presentation ───────────────────────────────────────────────
  say("presentation checks")
  R[[24]] <- .chk("Presentation", "Untreated flare, day 14: platelets (10^9/L)",
                  nat$PLT[15], 20, 90, "fitted",
                  "Fakhouri 2016 entry criterion: platelets <150")
  R[[25]] <- .chk("Presentation", "Untreated flare, day 14: LDH (x ULN)",
                  nat$LDHuln[15], 3, 15, "fitted",
                  "Fakhouri 2016 entry criterion: LDH >=1.5 x ULN")
  R[[26]] <- .chk("Presentation", "Untreated flare, day 14: haptoglobin (g/L)",
                  nat$HPT[15], 0, 0.15, "held-out",
                  "haptoglobin is consumed in intravascular haemolysis")
  R[[27]] <- .chk("Presentation", "Untreated flare, day 14: schistocytes (%)",
                  nat$SCHIS[15], 1, 8, "held-out",
                  "schistocytes >1 % define microangiopathic haemolysis")
  R[[28]] <- .chk("Presentation", "Untreated flare, day 14: eGFR (mL/min/1.73m2)",
                  nat$eGFR[15], 3, 30, "held-out",
                  "most patients present with acute kidney injury")
  R[[29]] <- .chk("Presentation", "Untreated flare, day 28: haemoglobin (g/dL)",
                  nat$HGB[29], 6, 10, "held-out",
                  "Fakhouri 2016 entry criterion: Hb below normal")
  R[[30]] <- .chk("Presentation",
                  "Untreated / plasma-therapy only: ESRD by 1 year (%)",
                  100 * mean(nat$eGFR[121] < 15), 50, 100, "held-out",
                  "Noris 2010: poor prognosis of untreated CFH-aHUS")

  ## ── Trial emulations ─────────────────────────────────────────────────────
  say("trial emulations (this takes a minute)")
  pop <- ahus_population(n_pop)
  ecu <- ahus_trial(mod, pop, "eculizumab", 26); ecu <- ecu[ecu$eligible, ]
  rav <- ahus_trial(mod, pop, "ravulizumab", 26); rav <- rav[rav$eligible, ]
  ped_pop <- ahus_population(n_pop, seed = 77, paediatric = TRUE)
  ped <- ahus_trial(mod, ped_pop, "eculizumab", 26, paediatric = TRUE)
  ped <- ped[ped$eligible, ]

  R[[31]] <- .chk("Trial", "Fakhouri 2016: complete TMA response at 26 weeks (%)",
                  100 * mean(ecu$complete_tma_fak), 58, 88, "held-out",
                  "Fakhouri 2016: 30/41 (73 %)")
  R[[32]] <- .chk("Trial", "Fakhouri 2016: platelet normalisation at 26 weeks (%)",
                  100 * mean(ecu$plt_norm), 80, 100, "fitted",
                  "Fakhouri 2016: platelet counts increased in all")
  R[[33]] <- .chk("Trial", "Fakhouri 2016: dialysis discontinued by 26 weeks (%)",
                  100 * mean(!ecu$dialysisw[ecu$dialysis0]), 60, 95, "fitted",
                  "Fakhouri 2016: 15/19 (79 %)")
  R[[34]] <- .chk("Trial", "Legendre 2013 trial 1: mean platelet rise at 26 weeks",
                  mean(ecu$plt_gain), 50, 110, "held-out",
                  "Legendre 2013: +73 x10^9/L")
  R[[35]] <- .chk("Trial", "Rondeau 2020: complete TMA response at 26 weeks (%)",
                  100 * mean(rav$complete_tma), 42, 66, "held-out",
                  "Rondeau 2020: 53.6 %")
  R[[36]] <- .chk("Trial", "Rondeau 2020: platelet normalisation (%)",
                  100 * mean(rav$plt_norm), 72, 95, "held-out",
                  "Rondeau 2020: 83.9 %")
  R[[37]] <- .chk("Trial", "Rondeau 2020: LDH normalisation (%)",
                  100 * mean(rav$ldh_norm), 65, 88, "held-out",
                  "Rondeau 2020: 76.8 %")
  R[[38]] <- .chk("Trial", "Rondeau 2020: creatinine improved >=25 % (%)",
                  100 * mean(rav$scr25), 47, 71, "held-out",
                  "Rondeau 2020: 58.9 %")
  R[[39]] <- .chk("Trial", "Greenbaum 2016 (paediatric): complete TMA response (%)",
                  100 * mean(ped$complete_tma_fak), 48, 80, "held-out",
                  "Greenbaum 2016: 14/22 (64 %)")
  R[[40]] <- .chk("Trial", "Greenbaum 2016: haematologic normalisation (%)",
                  100 * mean(ped$hem_norm), 68, 96, "held-out",
                  "Greenbaum 2016: 18/22 (82 %)")
  R[[45]] <- .chk("Trial", "Death or withdrawal before week 26 (%)",
                  100 * mean(!ecu$alive), 2, 12, "fitted",
                  "Rondeau 2020: 4 deaths among 58; Fakhouri 2016: 3/41 did not complete")
  R[[41]] <- .chk("Trial", "Greenbaum 2016: dialysis discontinued (%)",
                  100 * mean(!ped$dialysisw[ped$dialysis0]), 60, 96, "held-out",
                  "Greenbaum 2016: 9/11 (82 %)")
  early <- ecu$START <= median(ecu$START)
  R[[42]] <- .chk("Trial",
                  "Legendre 2013: week-26 eGFR, early minus late treatment (mL/min)",
                  mean(ecu$GFRw[early]) - mean(ecu$GFRw[!early]),
                  5, 60, "held-out",
                  "Legendre 2013: earlier eculizumab gave greater eGFR gain")

  say("discontinuation")
  rel <- ahus_relapse(mod, ahus_population(n_pop, seed = 404))
  R[[43]] <- .chk("Trial", "Fakhouri 2021 / Ariceta 2021: relapse after stopping (%)",
                  100 * mean(rel$relapse), 12, 34, "held-out",
                  "Fakhouri 2021: 13/55 (23 %); Ariceta 2021: 33/151 (22 %)")
  hi <- rel$FH <= quantile(rel$FH, 0.4)
  R[[44]] <- .chk("Trial",
                  "Relapse after stopping: severe vs mild regulator defect (ratio)",
                  mean(rel$relapse[hi]) / max(1e-6, mean(rel$relapse[!hi])),
                  1.3, 20, "held-out",
                  "Fakhouri 2021: a rare complement variant predicts relapse")

  out <- do.call(rbind, R)
  attr(out, "trials") <- list(eculizumab = ecu, ravulizumab = rav,
                              paediatric = ped, relapse = rel)
  out
}

################################################################################
# Script entry point
################################################################################

if (!interactive() && identical(environment(), globalenv()) &&
    sys.nframe() == 0L) {
  mod <- ahus_model()

  cat("\n=== aHUS QSP v2: reference scenarios ===\n")
  sc <- ahus_scenarios(mod, end = 365, delta = 1)
  tab <- do.call(rbind, lapply(names(sc), function(nm) {
    o <- sc[[nm]]
    o <- o[!duplicated(o$time), ]   # dose records duplicate the time grid
    data.frame(scenario = nm,
               day = c(14, 28, 90, 182, 365),
               PLT = round(approx(o$time, o$PLT, c(14, 28, 90, 182, 365))$y),
               LDH = round(approx(o$time, o$LDH, c(14, 28, 90, 182, 365))$y),
               HGB = round(approx(o$time, o$HGB, c(14, 28, 90, 182, 365))$y, 1),
               eGFR = round(approx(o$time, o$eGFR, c(14, 28, 90, 182, 365))$y),
               SCr = round(approx(o$time, o$SCR, c(14, 28, 90, 182, 365))$y, 2),
               sC5b9 = round(approx(o$time, o$SC5B9, c(14, 28, 90, 182, 365))$y),
               CH50 = round(approx(o$time, o$CH50, c(14, 28, 90, 182, 365))$y, 1),
               TMAdays = round(approx(o$time, o$CUMTMA,
                                      c(14, 28, 90, 182, 365))$y))
  }))
  print(tab, row.names = FALSE)
  write.csv(tab, "ahus_scenarios.csv", row.names = FALSE)

  cat("\n=== aHUS QSP v2: calibration ===\n")
  cal <- ahus_validate(mod)
  print(cal[, c("area", "check", "value", "lo", "hi", "result", "type")],
        row.names = FALSE)
  write.csv(cal, "ahus_calibration.csv", row.names = FALSE)
  cat(sprintf("\n%d/%d checks pass (%d/%d fitted, %d/%d held out, %d/%d structural)\n",
              sum(cal$result == "PASS"), nrow(cal),
              sum(cal$result == "PASS" & cal$type == "fitted"),
              sum(cal$type == "fitted"),
              sum(cal$result == "PASS" & cal$type == "held-out"),
              sum(cal$type == "held-out"),
              sum(cal$result == "PASS" & cal$type == "structural"),
              sum(cal$type == "structural")))
}
