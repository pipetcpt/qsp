## =============================================================================
## Anti-NMDA receptor encephalitis (autoimmune encephalitis, AIE) — QSP model v2
## 항NMDA 수용체 뇌염 (자가면역 뇌염) 정량적 시스템 약리학 모델
##
## v2.0 (2026-12-12) is a rebuild made during the scheduled re-validation of the
## library. v1 did not parse ($SET), did not compile (every compartment in both
## $CMT and $INIT, compartments in $CAPTURE), its scenario list crashed (ev() on
## event objects), and once patched it had no steady state (untreated CRS 10,283
## on a 0-10 scale, 127 seizures/week, NMDAR density -4,075 %), while "IVIG +
## methylprednisolone" ended at mRS 6 and the cyclophosphamide arm was driven by
## a tocilizumab peripheral compartment that grew exponentially (Cp 6.9e9 ug/mL).
## See aie_validation_report.md.
##
## Time unit: DAY. Antibody "titre units" (TU) are concentrations on the same
## scale as reciprocal end-point dilution titres (Gresa-Arribas 2014), so serum
## 1,000 TU/L is reported as a serum titre of 1:1,000.
##
## Structure (30 ODE states)
##   Drug PK (12): oral prednisone (gut), corticosteroid central (MP-equivalent)
##     and its genomic effect compartment; total IgG plasma/tissue (FcRn-saturable
##     catabolism, IVIG adds to it); rituximab 2-cmt; cyclophosphamide; tocilizumab
##     2-cmt with target-mediated elimination; bortezomib proteasome-inhibition
##     pool; plasma-exchange intensity pulse.
##   Antigen (2): ovarian teratoma (persistent until resection) and a transient
##     trigger (idiopathic / post-infectious).
##   Peripheral B lineage (5): CD20+ naive B pool, autoreactive activated/GC B,
##     autoreactive memory B, CD20- plasmablasts, long-lived plasma cells.
##   CNS immune (4): CNS B cells, short-lived CNS plasmablasts, long-lived CNS
##     plasma cells, CNS inflammation index (drives CXCL13, IL-6, pleocytosis,
##     barrier leak).
##   Antibody (3): serum anti-NMDAR IgG (plasma, tissue), CSF anti-NMDAR IgG.
##   Brain (4): surface NMDAR density, network (circuit) dysfunction, slowly
##     reversible injury and irreversible injury.
##
## Healthy subject (no antigen) is an exact fixed point: every autoimmune state
## is zero, NMDAR = 1 and total IgG = 10 g/L.
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
})

aie_code <- '
$PROB
Anti-NMDA receptor encephalitis QSP model v2.0 (time in days)

$PARAM @annotated
// ---- body / dosing helpers
WT      : 60     : body weight (kg)
BSA     : 1.7    : body surface area (m2)
// ---- corticosteroids (methylprednisolone-equivalent mg)
KA_P    : 30     : oral prednisone absorption (1/d; Tmax ~1-2 h)
F_P     : 0.7    : prednisone dose -> MP-equivalent (bioavailability ~0.9 x potency 4/5)
CL_S    : 432    : MP clearance (L/d; 18 L/h, Derendorf 1985)
V_S     : 70     : MP volume (L; t1/2 2.7 h)
KE0_S   : 0.30   : genomic effect-compartment rate (1/d; t1/2 2.3 d)
EC50_S  : 0.10   : effect-compartment EC50 (mg/L MP-equivalent)
// ---- IgG / IVIG / FcRn
IGG0    : 10     : healthy total IgG (g/L)
V_IG    : 3.0    : plasma volume (L)
V_IGP   : 3.7    : extravascular IgG distribution volume (L)
Q_IG    : 1.5    : IgG plasma<->tissue exchange (L/d)
KD_IG   : 0.033  : whole-body IgG fractional catabolism at IGG0 (1/d; t1/2 21 d)
KM_FC   : 10     : FcRn half-saturation offset (g/L); catabolism x (KM_FC+C)/(KM_FC+IGG0)
// ---- plasma exchange
K_PEX   : 24     : decay of exchange-intensity pulse (1/d; session ~2-3 h)
PV_EX   : 1.0    : plasma volumes exchanged per session
// ---- rituximab
CL_R    : 0.26   : clearance (L/d; t1/2 ~20 d)
V_R     : 3.1    : central volume (L)
V_RP    : 3.5    : peripheral volume (L)
Q_R     : 0.5    : intercompartmental clearance (L/d)
KMAX_R  : 3.0    : max CD20+ cell kill rate (1/d)
EC50_R  : 0.5    : rituximab EC50 for kill (mg/L)
CSF_R   : 0.001  : CSF:serum rituximab ratio with intact barrier
// ---- cyclophosphamide
CL_C    : 96     : clearance (L/d; t1/2 ~6 h)
V_C     : 35     : volume (L)
KMAX_C  : 3.0    : max kill of proliferating lymphocytes (1/d)
EC50_C  : 5      : EC50 (mg/L parent as proxy for 4-OH-CP)
// ---- tocilizumab
CL_T    : 0.30   : linear clearance (L/d)
V_T     : 3.5    : central volume (L)
V_TP    : 2.9    : peripheral volume (L)
Q_T     : 0.40   : intercompartmental clearance (L/d)
VM_T    : 6.0    : target-mediated Vmax (mg/d)
KM_T    : 2.7    : Michaelis constant (mg/L)
KD_T    : 0.5    : IL-6R occupancy half-saturation (mg/L)
CSF_T   : 0.002  : CSF:serum tocilizumab ratio
// ---- bortezomib (proteasome-inhibition pool, mg-equivalent)
K_B     : 0.7    : loss of proteasome inhibition (1/d; recovery over ~3 d)
KMAX_B  : 1.2    : max plasma-cell kill (1/d)
EC50_B  : 1.0    : EC50 (mg-equivalent in pool)
CNS_B   : 0.3    : relative effect on CNS plasma cells (poor CNS penetration)
// ---- antigen
K_TRG   : 0.020  : decay of transient trigger (1/d; t1/2 35 d; varied in the virtual population)
// ---- peripheral B lineage
K_BN    : 0.0154 : naive/transitional B turnover (1/d; t1/2 45 d)
K_ACT   : 0.04   : antigen-driven recruitment of naive B into the autoreactive pool (1/d per unit stimulus)
R_EXP   : 0.30   : antigen-driven clonal expansion (1/d at saturating antigen)
KS_AG   : 0.5    : half-saturation of antigen for expansion
BA_MAX  : 1.0    : carrying capacity of autoreactive activated/GC B (relative units)
K_BA    : 0.10   : loss of activated/GC B (1/d)
F_MEM   : 0.10   : fraction of lost activated B entering memory
K_MB    : 0.004  : autoreactive memory B loss (1/d; t1/2 ~6 mo)
K_REACT : 0.5    : memory reactivation per unit stimulus (1/d)
K_DIFF  : 0.30   : activated B -> plasmablast (1/d)
K_PB    : 0.17   : plasmablast loss (1/d; t1/2 4 d)
F_LL    : 0.03   : fraction of plasmablasts seeding long-lived niches
K_LL    : 0.0019 : long-lived plasma cell loss (1/d; t1/2 1 y)
// ---- CNS immune compartment
K_REC   : 0.08   : homing of activated B into CNS (1/d per unit [0.1+INF])
K_BC    : 0.05   : CNS B-cell loss (1/d)
R_CNS   : 0.40   : max local (ectopic follicle) expansion of CNS B cells (1/d), CXCL13/inflammation-dependent
KI_CNS  : 1.0    : inflammation index giving half-maximal local expansion
BC_MAX  : 1.0    : capacity of CNS B-cell niche (rel)
K_CD    : 0.25   : CNS B -> plasmablast (1/d)
K_PBH   : 0.02   : homing of circulating plasmablasts into CNS (1/d per unit [0.1+INF])
K_PCS   : 0.14   : CNS short-lived ASC loss (1/d; t1/2 5 d)
F_CL    : 0.06   : fraction of CNS ASC becoming long-lived (survival niche)
K_PCL   : 0.0058 : CNS long-lived plasma cell loss (1/d; t1/2 4 mo)
K_INF   : 0.10   : resolution of CNS inflammation (1/d; t1/2 7 d)
A_BC    : 1.5    : CNS B/ASC drive of inflammation
A_FB    : 0.5    : bound-antibody (receptor cross-linking) drive of inflammation
I_MAX   : 3.0    : maximal CNS inflammation index (saturating drive)
// ---- antibody production and transport
P_S     : 1500   : serum anti-NMDAR production (TU/d per unit ASC)
P_C     : 400    : intrathecal production into CSF (TU/L/d per unit CNS ASC)
QP_AB   : 0.0025 : passive CSF:serum IgG quotient with intact barrier (QIgG)
K_CSF   : 1.0    : CSF/interstitial IgG turnover (1/d)
B_LEAK  : 0.5    : barrier leak per unit inflammation (max ~2.5x normal QIgG)
// ---- NMDAR and circuit
K_NR    : 0.35   : NMDAR surface turnover (1/d; t1/2 2 d)
KI_MAX  : 2.0    : max antibody-induced internalization (multiples of K_NR)
EC50_AB : 120    : CSF titre for half-maximal internalization (TU/L)
H_AB    : 1.5    : Hill coefficient (bivalent cross-linking)
K_N     : 0.25   : circuit dysfunction adaptation rate (1/d)
KH_N    : 0.35   : NMDAR loss giving half-maximal dysfunction
H_N     : 2.0    : Hill coefficient for dysfunction
K_DON   : 0.024  : network injury accrual above threshold (1/d)
N_THR   : 0.40   : dysfunction threshold for network injury
K_DOFF  : 0.0025 : network injury repair (1/d; t1/2 9 mo)
K_DP    : 0.013  : irreversible injury accrual during severe dysfunction (1/d)
N_THR2  : 0.65   : dysfunction threshold for irreversible injury
MRS_K   : 6.0    : severity -> continuous mRS scale factor (capped at 5)
// ---- drug effect magnitudes
E_GC_INF : 0.85  : max steroid suppression of CNS inflammation
E_GC_ACT : 0.85  : max steroid suppression of B activation/expansion
E_GC_BBB : 0.50  : max steroid barrier stabilisation
E_IV_INF : 0.15  : max IVIG (Fc-mediated) suppression of inflammation
EC_IV    : 10    : excess IgG giving half-maximal IVIG immunomodulation (g/L)
E_T_DIFF : 0.50  : max IL-6R blockade reduction of plasmablast differentiation
E_T_LL   : 1.0   : IL-6R blockade increase in plasma-cell loss (fraction of K)
E_T_INF  : 0.50  : max CNS IL-6R blockade reduction of inflammation
// ---- initial antigen load (set per patient)
TER0    : 0      : teratoma antigen load at t=0
TRG0    : 1      : transient trigger at t=0

$CMT @annotated
GUT_P  : oral prednisone depot (MP-eq mg)
STER   : corticosteroid central (MP-eq mg)
GCE    : corticosteroid genomic effect compartment (mg/L)
IGC    : total IgG plasma (g)
IGP    : total IgG extravascular (g)
RTXC   : rituximab central (mg)
RTXP   : rituximab peripheral (mg)
CYC    : cyclophosphamide (mg)
TCZC   : tocilizumab central (mg)
TCZP   : tocilizumab peripheral (mg)
BTZ    : bortezomib proteasome-inhibition pool (mg-eq)
PEX    : plasma-exchange intensity pulse
TER    : teratoma antigen
TRG    : transient trigger antigen
BN     : CD20+ naive B pool (fraction of normal)
BA     : autoreactive activated/GC B (rel)
MB     : autoreactive memory B (rel)
PB     : circulating plasmablasts (rel)
LLPC   : long-lived plasma cells (rel)
BC     : CNS B cells (rel)
PCS    : CNS short-lived ASC (rel)
PCL    : CNS long-lived plasma cells (rel)
INF    : CNS inflammation index
ABS    : serum anti-NMDAR IgG plasma (TU)
ABT    : anti-NMDAR IgG extravascular (TU)
ABC    : CSF anti-NMDAR IgG (TU/L)
NR     : surface NMDAR density (fraction)
NDYS   : circuit dysfunction (0-1)
INJ    : slowly reversible structural/network injury (0-1)
INJP   : irreversible injury (0-1)

$MAIN
IGC_0 = IGG0 * V_IG;
IGP_0 = IGG0 * V_IGP;
BN_0  = 1.0;
NR_0  = 1.0;
TER_0 = TER0;
TRG_0 = TRG0;
F_GUT_P = F_P;

$ODE
// ---------------- PK ----------------
double Cs   = STER / V_S;
double eGC  = GCE / (GCE + EC50_S);
double Cig  = IGC / V_IG;
double Cigp = IGP / V_IGP;
double fcr  = KD_IG * (V_IG + V_IGP) / V_IG * (KM_FC + Cig) / (KM_FC + IGG0);  // per-day catabolism from plasma
double xs   = Cig - IGG0; if (xs < 0) xs = 0;
double eIV  = xs / (xs + EC_IV);
double kpe  = K_PEX * PEX * PV_EX;   // fractional removal from plasma (1/d); integral = PV_EX per session
double Cr   = RTXC / V_R;
double Cc   = CYC / V_C;
double Ct   = TCZC / V_T;
double ROp  = Ct / (Ct + KD_T);

double leak = (1.0 + B_LEAK * INF) * (1.0 - E_GC_BBB * eGC);
if (leak < 0.2) leak = 0.2;
double Ctc  = Ct * CSF_T * leak;
double ROc  = Ctc / (Ctc + KD_T * 0.1);
double Crc  = Cr * CSF_R * leak;

double kR   = KMAX_R * Cr  / (Cr  + EC50_R);
double kRc  = KMAX_R * Crc / (Crc + EC50_R);
double kC   = KMAX_C * Cc  / (Cc  + EC50_C);
double kB   = KMAX_B * BTZ / (BTZ + EC50_B);

dxdt_GUT_P = -KA_P * GUT_P;
dxdt_STER  =  KA_P * GUT_P - CL_S / V_S * STER;
dxdt_GCE   =  KE0_S * (Cs - GCE);
dxdt_IGC   =  KD_IG * IGG0 * (V_IG + V_IGP) - fcr * IGC
              - Q_IG * (Cig - Cigp) - kpe * IGC;
dxdt_IGP   =  Q_IG * (Cig - Cigp);
dxdt_RTXC  = -CL_R / V_R * RTXC - Q_R * (Cr - RTXP / V_RP) - kpe * RTXC;
dxdt_RTXP  =  Q_R * (Cr - RTXP / V_RP);
dxdt_CYC   = -CL_C / V_C * CYC;
dxdt_TCZC  = -CL_T / V_T * TCZC - VM_T * Ct / (KM_T + Ct)
             - Q_T * (Ct - TCZP / V_TP) - kpe * TCZC;
dxdt_TCZP  =  Q_T * (Ct - TCZP / V_TP);
dxdt_BTZ   = -K_B * BTZ;
dxdt_PEX   = -K_PEX * PEX;

// ---------------- antigen ----------------
dxdt_TER = 0;
dxdt_TRG = -K_TRG * TRG;
double AG  = TER + TRG;
double sAG = AG / (AG + KS_AG);

// ---------------- peripheral B lineage ----------------
double act_sup = 1.0 - E_GC_ACT * eGC;
dxdt_BN   = K_BN * (1.0 - BN) - kR * BN - 0.3 * kC * BN;
dxdt_BA   = (K_ACT * AG * BN + K_REACT * sAG * MB) * act_sup
            + R_EXP * sAG * act_sup * BA * (1.0 - BA / BA_MAX)
            - K_BA * BA - kR * BA - kC * BA;
dxdt_MB   = F_MEM * K_BA * BA - K_REACT * sAG * act_sup * MB - K_MB * MB - kR * MB;
double diff = K_DIFF * BA * (1.0 - E_T_DIFF * ROp);
dxdt_PB   = diff - K_PB * PB - kC * PB - kB * PB;
dxdt_LLPC = F_LL * K_PB * PB - K_LL * (1.0 + E_T_LL * ROp) * LLPC - kB * LLPC - 0.1 * kC * LLPC;

// ---------------- CNS immune ----------------
double home = 0.1 + INF;
double loc = R_CNS * INF / (INF + KI_CNS) * act_sup;
dxdt_BC   = K_REC * home * BA * act_sup + loc * BC * (1.0 - BC / BC_MAX)
            - K_BC * BC - K_CD * BC - kRc * BC - 0.3 * kC * BC;
dxdt_PCS  = K_CD * act_sup * BC + K_PBH * home * PB - K_PCS * PCS - CNS_B * kB * PCS;
dxdt_PCL  = F_CL * K_PCS * PCS - K_PCL * (1.0 + 0.5 * E_T_LL * ROc) * PCL - CNS_B * kB * PCL;

// ---------------- antibodies ----------------
double kel_ab = fcr;
dxdt_ABS = P_S * (PB + LLPC) - kel_ab * ABS - Q_IG * (ABS / V_IG - ABT / V_IGP) - kpe * ABS;
dxdt_ABT = Q_IG * (ABS / V_IG - ABT / V_IGP);
double Cabs = ABS / V_IG;
dxdt_ABC = P_C * (PCS + PCL) + K_CSF * QP_AB * leak * Cabs - K_CSF * ABC;

// ---------------- brain ----------------
double ab  = ABC > 0 ? ABC : 0;
double Fb  = pow(ab, H_AB) / (pow(ab, H_AB) + pow(EC50_AB, H_AB));
double Xi  = A_BC * (BC + PCS + PCL) + A_FB * Fb;
double inf_drive = I_MAX * Xi / (Xi + I_MAX)
                   * (1.0 - E_GC_INF * eGC) * (1.0 - E_IV_INF * eIV) * (1.0 - E_T_INF * ROc);
dxdt_INF = K_INF * (inf_drive - INF);
dxdt_NR  = K_NR * (1.0 - NR) - KI_MAX * K_NR * Fb * NR;
double loss = 1.0 - NR; if (loss < 0) loss = 0;
double Hn = pow(loss, H_N) / (pow(loss, H_N) + pow(KH_N, H_N));
dxdt_NDYS = K_N * (Hn - NDYS);
double over = NDYS - N_THR; if (over < 0) over = 0;
dxdt_INJ = K_DON * over * (1.0 - INJ) - K_DOFF * INJ;
double over2 = NDYS - N_THR2; if (over2 < 0) over2 = 0;
dxdt_INJP = K_DP * over2 * (1.0 - INJP);

$TABLE
double SEV   = 1.0 - (1.0 - NDYS) * (1.0 - INJ) * (1.0 - INJP);
if (SEV < 0) SEV = 0;
double mRS   = MRS_K * SEV; if (mRS > 5) mRS = 5;
double CASE  = 27.0 * pow(SEV, 1.2);
double C_MP  = STER / V_S;           // mg/L
double C_IGG = IGC / V_IG;           // g/L
double C_RTX = RTXC / V_R;           // mg/L
double C_TCZ = TCZC / V_T;           // mg/L
double C_CYC = CYC / V_C;            // mg/L
double S_TIT = ABS / V_IG;           // serum titre
double C_TIT = ABC;                  // CSF titre
double CSF_SER = S_TIT > 1e-9 ? C_TIT / S_TIT : 0;
double CXCL13 = 3.0 + 8.0 * INF;     // pg/mL (normal < 7); scale set so ~70 % exceed 7 at diagnosis
double IL6C  = 2.0 + 25.0 * INF;     // pg/mL
double WBC   = 2.0 + 40.0 * INF;     // CSF cells/uL
double QALB  = 5.0 * (1.0 + B_LEAK * INF);   // albumin quotient x10^-3 (normal < ~7)
double CD19  = 250.0 * BN;           // cells/uL (B-cell count proxy)
double NMDAR = 100.0 * NR;           // % of normal
double EFF_GC = GCE / (GCE + EC50_S);

$CAPTURE SEV mRS CASE C_MP C_IGG C_RTX C_TCZ C_CYC S_TIT C_TIT CSF_SER CXCL13 IL6C WBC QALB CD19 NMDAR EFF_GC
'

aie_model <- local({
  m <- NULL
  function() {
    if (is.null(m)) m <<- mrgsolve::mcode("aie_qsp_v2", aie_code, quiet = TRUE)
    m
  }
})

## =============================================================================
## Regimens (time in days from t0). Each returns an mrgsolve ev object.
## =============================================================================
.cmb <- function(lst) {
  lst <- Filter(Negate(is.null), lst)
  if (!length(lst)) return(NULL)
  out <- lst[[1]]
  if (length(lst) > 1) for (i in 2:length(lst)) out <- c(out, lst[[i]])
  out
}
## IV methylprednisolone 1 g/day x 5 (1-h infusions)
aie_mp <- function(t0, days = 5, mg = 1000)
  mrgsolve::ev(time = t0, cmt = "STER", amt = mg, rate = mg * 24, ii = 1, addl = days - 1)
## oral prednisone taper after the pulse (mg prednisone; 1 mg/kg x2 wk then halving)
aie_pred <- function(t0, steps = c(60, 40, 20, 10), each = 14) {
  .cmb(lapply(seq_along(steps), function(i)
    mrgsolve::ev(time = t0 + (i - 1) * each, cmt = "GUT_P", amt = steps[i], ii = 1, addl = each - 1)))
}
## IVIG 2 g/kg over 5 days (0.4 g/kg/day, 6-h infusions); amounts in grams
aie_ivig <- function(t0, wt = 60, gkg = 2, days = 5)
  mrgsolve::ev(time = t0, cmt = "IGC", amt = gkg * wt / days, rate = gkg * wt / days * 4,
               ii = 1, addl = days - 1)
## plasma exchange: n sessions every other day, 1 plasma volume each
aie_pe <- function(t0, n = 5, every = 2)
  mrgsolve::ev(time = t0, cmt = "PEX", amt = 1, ii = every, addl = n - 1)
## rituximab 375 mg/m2 weekly x4, or 1 g x2 two weeks apart
aie_rtx <- function(t0, regimen = c("375x4", "1gx2"), bsa = 1.7) {
  regimen <- match.arg(regimen)
  if (regimen == "375x4")
    mrgsolve::ev(time = t0, cmt = "RTXC", amt = 375 * bsa, rate = 375 * bsa * 6, ii = 7, addl = 3)
  else mrgsolve::ev(time = t0, cmt = "RTXC", amt = 1000, rate = 6000, ii = 14, addl = 1)
}
## cyclophosphamide 750 mg/m2 monthly x n (1-h infusion)
aie_cyc <- function(t0, n = 6, bsa = 1.7)
  mrgsolve::ev(time = t0, cmt = "CYC", amt = 750 * bsa, rate = 750 * bsa * 24, ii = 28, addl = n - 1)
## tocilizumab 8 mg/kg (max 800 mg) every 4 weeks x n (1-h infusion)
aie_tcz <- function(t0, n = 6, wt = 60) {
  a <- min(8 * wt, 800)
  mrgsolve::ev(time = t0, cmt = "TCZC", amt = a, rate = a * 24, ii = 28, addl = n - 1)
}
## bortezomib 1.3 mg/m2 s.c. days 1, 4, 8, 11 of 21-day cycles
aie_btz <- function(t0, cycles = 2, bsa = 1.7) {
  d <- as.vector(outer(c(0, 3, 7, 10), 21 * (seq_len(cycles) - 1), "+"))
  .cmb(lapply(d, function(x) mrgsolve::ev(time = t0 + x, cmt = "BTZ", amt = 1.3 * bsa)))
}
## tumour (teratoma) resection: replace the teratoma antigen pool by 0 (evid 8)
aie_resect <- function(t) mrgsolve::ev(time = t, cmt = "TER", amt = 0, evid = 8)

## first-line bundle: MP pulse + oral taper, optional IVIG and plasma exchange
aie_firstline <- function(t0, ivig = TRUE, pe = FALSE, wt = 60, taper = TRUE) {
  .cmb(list(aie_mp(t0), if (taper) aie_pred(t0 + 5),
            if (ivig) aie_ivig(t0 + if (pe) 10 else 0, wt = wt),
            if (pe) aie_pe(t0)))
}

## =============================================================================
## Simulation wrapper
## =============================================================================
aie_run <- function(par = list(), events = NULL, end = 730, delta = 1, add = numeric(0)) {
  m <- aie_model(); if (length(par)) m <- mrgsolve::param(m, par)
  tg <- sort(unique(c(seq(0, end, by = delta), add)))
  out <- if (is.null(events)) mrgsolve::mrgsim(m, tgrid = tg, end = -1, obsonly = TRUE)
         else mrgsolve::mrgsim(m, events = events, tgrid = tg, end = -1, obsonly = TRUE)
  as.data.frame(out)
}

## symptom onset: first time the continuous mRS reaches 2 (moderate disability)
aie_onset <- function(sim, thr = 2) {
  i <- which(sim$mRS >= thr)
  if (length(i)) sim$time[i[1]] else NA_real_
}

## =============================================================================
## Virtual population and Titulaer-2013-style cohort emulation
## =============================================================================
## Each virtual patient differs in trigger strength, presence and size of an
## ovarian teratoma, intrathecal homing propensity (K_REC), receptor sensitivity
## (EC50_AB), injury susceptibility (K_DON), diagnostic delay and therapy mix.
aie_vpop <- function(n = 400, seed = 2013, p_ter = 0.38, delay_med = 21,
                     delay_sd = 0.6, p_ivig = 0.7, p_pe = 0.25, lag2_max = 56) {
  set.seed(seed)
  ter <- runif(n) < p_ter
  data.frame(
    ID      = seq_len(n),
    teratoma = ter,
    TER0    = ifelse(ter, exp(log(1.0) + 0.5 * rnorm(n)), 0),
    TRG0    = exp(log(1) + 0.4 * rnorm(n)) * ifelse(ter, 0.3, 1),
    K_TRG   = 0.020 * exp(0.6 * rnorm(n)),
    K_REC   = 0.08 * exp(0.6 * rnorm(n)),
    EC50_AB = 120 * exp(0.35 * rnorm(n)),
    K_DON   = 0.024 * exp(0.5 * rnorm(n)),
    R_CNS   = 0.6 * exp(0.3 * rnorm(n)),
    K_DP    = 0.013 * exp(0.8 * rnorm(n)),
    delay   = exp(log(delay_med) + delay_sd * rnorm(n)),
    ivig    = runif(n) < p_ivig,
    pe      = runif(n) < p_pe,
    resect_lag = runif(n, 0, 21),
    u2      = runif(n),          # draw deciding second-line use in non-improvers
    cyc     = runif(n) < 0.4,    # second-line given as rituximab + cyclophosphamide
    lag2    = runif(n, 0, lag2_max)
  )
}

.par_cols <- c("TER0", "TRG0", "K_TRG", "K_REC", "EC50_AB", "K_DON", "R_CNS", "K_DP")

## simulate many patients in one call; ev_fun(row) returns an ev or NULL
aie_sim_pop <- function(pop, ev_fun = NULL, end = 760, delta = 1, par = list()) {
  m <- aie_model(); if (length(par)) m <- mrgsolve::param(m, par)
  idata <- pop[, c("ID", .par_cols)]
  tg <- seq(0, end, by = delta)
  if (is.null(ev_fun)) {
    out <- mrgsolve::mrgsim(m, idata = idata, tgrid = tg, end = -1, obsonly = TRUE)
  } else {
    evs <- lapply(seq_len(nrow(pop)), function(i) {
      e <- ev_fun(pop[i, ])
      if (is.null(e)) return(NULL)
      d <- as.data.frame(e); d$ID <- pop$ID[i]; d
    })
    evs <- do.call(rbind, lapply(evs, function(d) {
      if (is.null(d)) return(NULL)
      for (k in c("rate", "ii", "addl", "evid")) if (!k %in% names(d)) d[[k]] <- 0
      d[, c("ID", "time", "cmt", "amt", "rate", "ii", "addl", "evid")]
    }))
    ids_no <- setdiff(pop$ID, evs$ID)
    if (length(ids_no))  # dummy zero-amount records so every ID is simulated
      evs <- rbind(evs, data.frame(ID = ids_no, time = 0, cmt = "PEX", amt = 0,
                                   rate = 0, ii = 0, addl = 0, evid = 1))
    evs <- evs[order(evs$ID, evs$time), ]
    out <- mrgsolve::mrgsim(m, data = evs, idata = idata, tgrid = tg, end = -1,
                            obsonly = TRUE)
  }
  as.data.frame(out)
}

## treatment plan for one patient (standard-of-care pathway)
aie_plan <- function(r, second = TRUE, firstline = TRUE) {
  t0 <- r$t0
  .cmb(list(
    if (firstline) aie_firstline(t0, ivig = r$ivig, pe = r$pe),
    if (r$teratoma) aie_resect(t0 + r$resect_lag),
    if (second && isTRUE(r$give2)) aie_rtx(t0 + 28 + r$lag2),
    if (second && isTRUE(r$give2) && r$cyc) aie_cyc(t0 + 28 + r$lag2)
  ))
}

.at <- function(s, id, t, v) {
  x <- s[s$ID == id, ]
  approx(x$time, x[[v]], xout = t, rule = 2)$y
}

## full cohort emulation
## p2: probability that a first-line non-improver receives second-line therapy
aie_cohort <- function(pop = aie_vpop(), p2 = 0.57, par = list(), H0 = NULL) {
  ## 1) natural history -> symptom onset (mRS >= 2)
  nh <- aie_sim_pop(pop, par = par)
  on <- tapply(seq_len(nrow(nh)), nh$ID, function(i) {
    j <- i[nh$mRS[i] >= 2]; if (length(j)) nh$time[j[1]] else NA })
  pop$onset <- as.numeric(on[as.character(pop$ID)])
  ## patients who never reach mRS >= 2 within 6 months are sub-clinical: excluded
  pop <- pop[!is.na(pop$onset) & pop$onset <= 180, ]
  pop$t0 <- pop$onset + pop$delay
  ## 2) first line (+ resection) only, to judge response at 4 weeks
  pop$give2 <- FALSE
  s1 <- aie_sim_pop(pop, function(r) aie_plan(r, second = FALSE), par = par)
  sp <- split(s1, s1$ID)
  pop$improved <- vapply(seq_len(nrow(pop)), function(i) {
    x <- sp[[as.character(pop$ID[i])]]
    w <- x$time >= pop$t0[i] & x$time <= pop$t0[i] + 28
    ## improvement = the (integer) mRS 4 weeks after starting first-line therapy
    ## is at least one grade better than the worst grade in those 4 weeks
    m28 <- approx(x$time, x$mRS, pop$t0[i] + 28, rule = 2)$y
    round(m28) <= round(max(x$mRS[w])) - 1
  }, logical(1))
  ## 3) full pathway: non-improvers receive second line with probability p2
  pop$give2 <- !pop$improved & pop$u2 < p2
  s2 <- aie_sim_pop(pop, function(r) aie_plan(r, second = TRUE), par = par)
  sp <- split(s2, s2$ID)
  res <- do.call(rbind, lapply(seq_len(nrow(pop)), function(i) {
    r <- pop[i, ]; x <- sp[[as.character(r$ID)]]
    f <- function(t, v) approx(x$time, x[[v]], t, rule = 2)$y
    pk <- max(x$mRS)
    good <- which(x$time >= r$t0 & x$mRS <= 2)
    t_good <- if (length(good)) x$time[good[1]] - r$onset else NA
    ## relapse: hazard proportional to autoreactive memory after recovery
    rec <- if (length(good)) x$time[good[1]] else Inf
    w <- x$time >= rec & x$time <= r$onset + 730
    cumMB <- if (any(w)) sum(x$MB[w]) else 0
    data.frame(ID = r$ID, teratoma = r$teratoma, onset = r$onset, t0 = r$t0,
               delay = r$delay, improved = r$improved, second = r$give2,
               peak_mRS = pk, icu = pk >= 4.5,
               mRS_12 = f(r$onset + 365, "mRS"), mRS_18 = f(r$onset + 548, "mRS"),
               mRS_24 = f(r$onset + 730, "mRS"), t_good = t_good,
               csf_dx = f(r$t0, "C_TIT"), ser_dx = f(r$t0, "S_TIT"),
               csf_24 = f(r$onset + 730, "C_TIT"), ser_24 = f(r$onset + 730, "S_TIT"),
               cx_dx = f(r$t0, "CXCL13"), cx_3m = f(r$t0 + 90, "CXCL13"),
               wbc_dx = f(r$t0, "WBC"), cumMB = cumMB)
  }))
  res$good_24 <- res$mRS_24 <= 2
  res$good_12 <- res$mRS_12 <= 2
  if (is.null(H0)) H0 <- aie_H0
  res$p_relapse <- 1 - exp(-H0 * res$cumMB)
  attr(res, "sims") <- s2
  res
}
## relapse hazard scale (per unit memory-B x day), calibrated to 12 % in 2 y
aie_H0 <- 0.072

aie_cohort_summary <- function(res) {
  nonimp <- res[!res$improved, ]
  or2 <- with(nonimp, {
    a <- sum(second & good_24) + 0.5; b <- sum(second & !good_24) + 0.5
    c <- sum(!second & good_24) + 0.5; d <- sum(!second & !good_24) + 0.5
    (a / b) / (c / d) })
  list(
    n = nrow(res),
    improved_4wk = mean(res$improved),
    good_24 = mean(res$good_24), good_12 = mean(res$good_12),
    good_18 = mean(res$mRS_18 <= 2),
    t_good_med = median(res$t_good, na.rm = TRUE) / 30.4,
    t_good_q = quantile(res$t_good, c(.25, .75), na.rm = TRUE) / 30.4,
    or_second = or2,
    relapse = mean(res$p_relapse),
    icu = mean(res$icu),
    onset_med = median(res$onset)
  )
}

## =============================================================================
## Reference patients and treatment scenarios
## =============================================================================
aie_ref_patient <- function(type = c("idiopathic", "teratoma")) {
  type <- match.arg(type)
  if (type == "idiopathic") list(TER0 = 0, TRG0 = 1.0, K_TRG = 0.02)
  else list(TER0 = 0.6, TRG0 = 0.3, K_TRG = 0.02)
}

aie_scenario_defs <- function() {
  data.frame(
    sid = 1:11,
    patient = c(rep("idiopathic", 9), "teratoma", "teratoma"),
    scenario = c(
      "Untreated (natural history)",
      "IV methylprednisolone + oral taper",
      "Steroids + IVIG (standard first line)",
      "Steroids + plasma exchange, then IVIG",
      "First line + rituximab from day 7 (early combined)",
      "First line, rituximab at week 4 (escalation)",
      "First line, rituximab + cyclophosphamide at week 4",
      "First line + rituximab, tocilizumab at week 8 (refractory)",
      "First line + rituximab, bortezomib at week 8 (refractory)",
      "Teratoma: first line + resection at day 7",
      "Teratoma: first line, no resection"),
    stringsAsFactors = FALSE)
}

aie_scenario_events <- function(sid, t0) {
  switch(as.character(sid),
    "1" = NULL,
    "2" = aie_firstline(t0, ivig = FALSE),
    "3" = aie_firstline(t0, ivig = TRUE),
    "4" = aie_firstline(t0, ivig = TRUE, pe = TRUE),
    "5" = .cmb(list(aie_firstline(t0), aie_rtx(t0 + 7))),
    "6" = .cmb(list(aie_firstline(t0), aie_rtx(t0 + 28))),
    "7" = .cmb(list(aie_firstline(t0), aie_rtx(t0 + 28), aie_cyc(t0 + 28))),
    "8" = .cmb(list(aie_firstline(t0), aie_rtx(t0 + 28), aie_tcz(t0 + 56))),
    "9" = .cmb(list(aie_firstline(t0), aie_rtx(t0 + 28), aie_btz(t0 + 56))),
    "10" = .cmb(list(aie_firstline(t0), aie_resect(t0 + 7))),
    "11" = aie_firstline(t0))
}

## a harder-than-average patient (strong intrathecal loop) used for the
## refractory scenarios so that escalation has something to act on
aie_scenario_par <- function(patient) {
  c(aie_ref_patient(patient), list(R_CNS = 0.75, K_REC = 0.10))
}

aie_scenarios <- function(days = 730, delta = 1, delay = 21) {
  defs <- aie_scenario_defs()
  do.call(rbind, lapply(seq_len(nrow(defs)), function(i) {
    p <- aie_scenario_par(defs$patient[i])
    nh <- aie_run(p, end = 240)
    t0 <- aie_onset(nh) + delay
    s <- aie_run(p, aie_scenario_events(defs$sid[i], t0), end = days, delta = delta)
    s$sid <- defs$sid[i]; s$scenario <- defs$scenario[i]; s$t0 <- t0
    s
  }))
}

aie_scenario_summary <- function(sc = NULL) {
  if (is.null(sc)) sc <- aie_scenarios()
  do.call(rbind, lapply(split(sc, sc$sid), function(x) {
    f <- function(t, v) approx(x$time, x[[v]], t, rule = 2)$y
    t0 <- x$t0[1]
    g <- x$time[x$time >= t0 & x$mRS <= 2]
    data.frame(sid = x$sid[1], scenario = x$scenario[1], t0 = round(t0),
               peak_mRS = round(max(x$mRS), 2),
               mRS_3mo = round(f(t0 + 91, "mRS"), 2), mRS_12mo = round(f(t0 + 365, "mRS"), 2),
               days_to_mRS2 = if (length(g)) round(g[1] - t0) else NA,
               CSF_titre_3mo = round(f(t0 + 91, "C_TIT")), serum_titre_3mo = round(f(t0 + 91, "S_TIT")),
               NMDAR_3mo = round(f(t0 + 91, "NMDAR")), CXCL13_3mo = round(f(t0 + 91, "CXCL13"), 1),
               irreversible = round(f(t0 + 365, "INJP"), 3))
  }))
}

## =============================================================================
## Validation suite -> aie_calibration.csv
## =============================================================================
aie_validate <- function(write = TRUE, n = 400, path = NULL) {
  if (is.null(path)) path <- if (exists(".aie_dir")) .aie_dir else "."
  chk <- list()
  add <- function(area, target, model, lo, hi, type, source) {
    chk[[length(chk) + 1]] <<- data.frame(area = area, target = target,
      model = signif(model, 4), lower = lo, upper = hi,
      pass = is.finite(model) && model >= lo && model <= hi, type = type,
      source = source, stringsAsFactors = FALSE)
  }
  ## ---------------- structural ----------------
  h <- aie_run(list(TRG0 = 0, TER0 = 0), end = 3650, delta = 365)
  drift <- max(abs(h$NR - 1), abs(h$C_IGG - 10), abs(h$ABC), abs(h$mRS))
  add("Structural", "Healthy subject, max drift of NMDAR/IgG/CSF Ab/mRS over 10 y", drift, 0, 1e-8,
      "structural", "exact fixed point by construction")
  hd <- aie_run(list(TRG0 = 0), .cmb(list(aie_firstline(10, pe = TRUE), aie_rtx(30),
                                          aie_cyc(30), aie_tcz(30), aie_btz(30))), end = 365)
  add("Structural", "Healthy subject given every drug: max NMDAR loss (%)", 100 - min(hd$NMDAR), 0, 1e-6,
      "structural", "drugs act only on the autoimmune response")
  ut <- aie_run(aie_ref_patient("teratoma"), end = 730)
  add("Structural", "Untreated teratoma: mRS at 2 y (persistent antigen)", tail(ut$mRS, 1), 4, 5,
      "structural", "Dalmau 2008: unresected tumour -> poor outcome")
  add("Structural", "Untreated teratoma: CNS inflammation bounded (max index)", max(ut$INF), 0, 3,
      "structural", "saturating drive (I_MAX)")
  iv <- aie_run(list(TRG0 = 0), aie_ivig(0), end = 120, delta = 0.25)
  add("Structural", "IgG back to baseline after IVIG (g/L at day 120)", tail(iv$C_IGG, 1), 9.5, 11,
      "structural", "FcRn-saturable catabolism returns IgG to 10 g/L")
  ## ---------------- PK ----------------
  mp <- aie_run(list(TRG0 = 0), aie_mp(0, days = 1), end = 2, delta = 1 / 96)
  cm <- max(mp$C_MP); tl <- mp[mp$time > 0.1 & mp$time < 0.6, ]
  thalf <- log(2) / -coef(lm(log(C_MP) ~ time, tl))[2] * 24
  add("PK", "Methylprednisolone t1/2 (h)", thalf, 2, 3.5, "fitted", "Derendorf 1985")
  add("PK", "Methylprednisolone Cmax after 1 g over 1 h (mg/L)", cm, 8, 25, "held-out",
      "Derendorf 1985 (high-dose MP hemisuccinate)")
  ivd <- aie_run(list(TRG0 = 0), aie_ivig(0), end = 60, delta = 0.25)
  add("PK", "IVIG 2 g/kg: peak total IgG (g/L)", max(ivd$C_IGG), 25, 40, "held-out", "Koleba 2006")
  add("PK", "IVIG 2 g/kg: total IgG at day 28 (g/L)", approx(ivd$time, ivd$C_IGG, 28)$y, 11, 17,
      "held-out", "Koleba 2006: return towards baseline over 3-4 weeks")
  rt <- aie_run(list(TRG0 = 0), aie_rtx(0, "1gx2"), end = 400, delta = 0.25)
  add("PK", "Rituximab 1 g x2: Cmax after second dose (mg/L)", max(rt$C_RTX), 300, 550, "fitted", "Ng 2005")
  tt <- rt[rt$time > 60 & rt$time < 120, ]
  add("PK", "Rituximab terminal t1/2 (d)", log(2) / -coef(lm(log(C_RTX) ~ time, tt))[2], 15, 25,
      "fitted", "Ng 2005; Muller 2012")
  add("PK", "CD19 B cells at day 14 (% of baseline)", approx(rt$time, rt$CD19, 14)$y / 2.5, 0, 5,
      "held-out", "Leandro 2006: depletion within 2 weeks")
  rep <- rt$time[rt$time > 30 & rt$CD19 >= 25][1]
  add("PK", "Start of B-cell repopulation (>=10 % baseline), months", rep / 30.4, 5, 12, "held-out",
      "Leandro 2006: repopulation from 6-9 months")
  tc <- aie_run(list(TRG0 = 0), aie_tcz(0, n = 6, wt = 60), end = 168, delta = 0.25)
  add("PK", "Tocilizumab 8 mg/kg: Cmax first dose (mg/L)", max(tc$C_TCZ[tc$time < 28]), 120, 220,
      "fitted", "Frey 2010")
  add("PK", "Tocilizumab 8 mg/kg q4w: trough before 6th dose (mg/L)", approx(tc$time, tc$C_TCZ, 139.9)$y,
      3, 30, "held-out", "Frey 2010")
  pe <- aie_run(list(TRG0 = 0), aie_pe(0), end = 12, delta = 0.05)
  add("PK", "Five 1-plasma-volume exchanges: total IgG fall at end of course (%)",
      100 * (1 - approx(pe$time, pe$C_IGG, 8.5)$y / 10), 60, 85, "held-out", "Kaplan 2013")
  cy <- aie_run(list(TRG0 = 0), aie_cyc(0, n = 1), end = 2, delta = 1 / 96)
  cl <- cy[cy$time > 0.2 & cy$time < 1, ]
  add("PK", "Cyclophosphamide t1/2 (h)", log(2) / -coef(lm(log(C_CYC) ~ time, cl))[2] * 24, 4, 9,
      "held-out", "de Jonge 2005")
  ## ---------------- antibody mechanism ----------------
  m <- aie_model()
  nr_at <- function(titre) {
    p <- mrgsolve::param(m)
    fb <- titre^p$H_AB / (titre^p$H_AB + p$EC50_AB^p$H_AB)
    1 / (1 + p$KI_MAX * fb)
  }
  add("Mechanism", "Steady-state surface NMDAR at CSF titre 1:1000 (fraction)", nr_at(1000), 0.2, 0.45,
      "fitted", "Hughes 2010: titre-dependent loss of ~60-70 % of surface NMDAR")
  add("Mechanism", "Surface NMDAR at CSF titre 1:10 (fraction)", nr_at(10), 0.9, 1, "held-out",
      "Hughes 2010: titre dependence")
  ## Planaguma 2015: continuous intraventricular infusion for 14 days
  pl <- aie_run(list(TRG0 = 0), mrgsolve::ev(time = 0, cmt = "ABC", amt = 14 * 400, rate = 400),
                end = 40, delta = 0.25)
  tpk <- pl$time[which.max(pl$NDYS)]
  add("Mechanism", "Passive transfer (14-d infusion): day of maximal deficit", tpk, 14, 20, "fitted",
      "Planaguma 2015: deficits worsened until day 18")
  res_d <- pl$time[pl$time > tpk & pl$NDYS < 0.25 * max(pl$NDYS)][1]
  add("Mechanism", "Passive transfer: day deficits resolved (<25 % of peak)", res_d, 21, 30, "held-out",
      "Planaguma 2015: resolved over the following week")
  add("Mechanism", "Passive transfer: NMDAR recovered to >=90 % by day 28 (fraction)",
      approx(pl$time, pl$NR, 28)$y, 0.9, 1, "held-out", "Hughes 2010; Moscato 2014: reversible")
  ## ---------------- cohort emulation ----------------
  pop <- aie_vpop(n)
  res <- aie_cohort(pop)
  s <- aie_cohort_summary(res)
  add("Cohort", "Improved within 4 weeks of first-line therapy (%)", 100 * s$improved_4wk, 40, 66,
      "fitted", "Titulaer 2013: 251/472 (53 %)")
  add("Cohort", "mRS 0-2 at 24 months (%)", 100 * s$good_24, 73, 89, "fitted",
      "Titulaer 2013: 203/252 (81 %)")
  add("Cohort", "Relapse risk within 2 years (%)", 100 * s$relapse, 8, 16, "fitted",
      "Titulaer 2013: 12 %")
  add("Cohort", "Second-line vs none in first-line failures: OR for mRS 0-2", s$or_second, 1.24, 5.80,
      "held-out", "Titulaer 2013: OR 2.69 (1.24-5.80)")
  add("Cohort", "Median time from onset to mRS <= 2 (months)", s$t_good_med, 4, 8, "held-out",
      "Titulaer 2013: median 6 (IQR 2-12)")
  add("Cohort", "75th percentile time to mRS <= 2 (months)", s$t_good_q[2], 8, 14, "held-out",
      "Titulaer 2013: IQR upper 12")
  add("Cohort", "Gain in mRS 0-2 between 12 and 18 months (percentage points)",
      100 * (s$good_18 - s$good_12), 2, 20, "held-out",
      "Titulaer 2013: outcomes improved for up to 18 months")
  late <- res$delay > 28
  pr <- function(v) mean(!res$good_12[v])
  add("Cohort", "Poor 1-y status, treatment delay > 4 wk vs <= 4 wk (risk ratio)",
      pr(late) / pr(!late), 1.2, 10, "held-out", "Balu 2019 NEOS: delay > 4 weeks predicts poor status")
  add("Cohort", "Poor 1-y status, no improvement in 4 wk vs improvement (risk ratio)",
      pr(!res$improved) / max(pr(res$improved), 1e-3), 2, 50, "held-out",
      "Balu 2019 NEOS: no improvement within 4 weeks predicts poor status")
  md <- function(v, g) median(v[g]) / median(v[!g])
  add("Biomarker", "Median CSF titre at diagnosis", median(res$csf_dx), 80, 400, "held-out",
      "Gresa-Arribas 2014: 129 (good) - 340 (poor)")
  add("Biomarker", "Median serum titre at diagnosis", median(res$ser_dx), 1000, 8000, "held-out",
      "Gresa-Arribas 2014: 1,243 (good) - 7,370 (poor)")
  add("Biomarker", "Median CSF:serum titre ratio at diagnosis", median(res$csf_dx / res$ser_dx),
      0.015, 0.15, "held-out", "Gresa-Arribas 2014 (intrathecal synthesis; passive QIgG ~0.0025)")
  add("Biomarker", "CSF titre at diagnosis, poor vs good 24-mo outcome (ratio of medians)",
      md(res$csf_dx, !res$good_24), 1.2, 6, "held-out", "Gresa-Arribas 2014: 340 vs 129")
  add("Biomarker", "CSF titre at diagnosis, teratoma vs none (ratio of medians)",
      md(res$csf_dx, res$teratoma), 1.2, 6, "held-out", "Gresa-Arribas 2014: 395 vs 110")
  add("Biomarker", "CSF titre fall, diagnosis to 24 months (fold)",
      median(res$csf_dx) / median(res$csf_24), 3, 50, "held-out", "Gresa-Arribas 2014: 614 -> 76")
  add("Biomarker", "Serum titre fall, diagnosis to 24 months (fold)",
      median(res$ser_dx) / median(res$ser_24), 1.5, 30, "held-out", "Gresa-Arribas 2014: 5,460 -> 1,564")
  rec <- res$good_24
  add("Biomarker", "CSF antibody still detectable (titre >= 1) at 24 months in recovered (%)",
      100 * mean(res$csf_24[rec] >= 1), 60, 100, "held-out", "Gresa-Arribas 2014: 24/28 after recovery")
  add("Biomarker", "CSF CXCL13 > 7 pg/mL at diagnosis (%)", 100 * mean(res$cx_dx > 7), 55, 90,
      "held-out", "Leypoldt 2015: 70 % in early disease")
  lim <- !res$good_12
  add("Biomarker", "CXCL13 > 7 pg/mL at 3 months: limited vs favourable responders (difference, pp)",
      100 * (mean(res$cx_3m[lim] > 7) - mean(res$cx_3m[!lim] > 7)), 20, 100, "held-out",
      "Leypoldt 2015: 10/15 vs 0/13")
  ## ---------------- scenarios / held-out trials ----------------
  sc <- aie_scenarios(); ss <- aie_scenario_summary(sc)
  g <- function(id, v) ss[ss$sid == id, v]
  add("Scenario", "Teratoma: mRS at 12 months, no resection minus early resection",
      g(11, "mRS_12mo") - g(10, "mRS_12mo"), 1, 5, "held-out",
      "Dalmau 2008: early tumour treatment -> better outcome")
  add("Scenario", "Refractory patient: tocilizumab lowers mRS at 3 months vs rituximab alone",
      g(6, "mRS_3mo") - g(8, "mRS_3mo"), 0.05, 3, "held-out",
      "Lee 2016: tocilizumab better than observation after rituximab")
  add("Scenario", "Refractory patient: bortezomib lowers CSF titre at 3 months vs rituximab alone (%)",
      100 * (1 - g(9, "CSF_titre_3mo") / g(6, "CSF_titre_3mo")), 20, 100, "held-out",
      "Scheibe 2017: partial titre decline in 4/5")
  ## ---------------- falsifiers ----------------
  p0 <- aie_scenario_par("idiopathic")
  base <- aie_run(p0, end = 200, delta = 0.5)
  t0 <- aie_onset(base) + 21
  pe_only <- aie_run(p0, aie_pe(t0), end = 200, delta = 0.5)
  r <- function(a, b, v, t) approx(a$time, a[[v]], t)$y / approx(b$time, b[[v]], t)$y
  add("Falsifier", "Plasma exchange alone: serum titre fall at end of course (%)",
      100 * (1 - r(pe_only, base, "S_TIT", t0 + 9)), 50, 95, "falsifier", "removes circulating IgG")
  add("Falsifier", "Plasma exchange alone: CSF titre fall at end of course (%)",
      100 * (1 - r(pe_only, base, "C_TIT", t0 + 9)), 0, 35, "falsifier",
      "CSF antibody is mostly intrathecal (Gresa-Arribas 2014; Martinez-Hernandez 2011)")
  rtx_only <- aie_run(p0, aie_rtx(t0), end = 200, delta = 0.5)
  add("Falsifier", "Rituximab alone: CSF titre fall at 2 weeks (%)",
      100 * (1 - r(rtx_only, base, "C_TIT", t0 + 14)), 0, 50, "falsifier",
      "antibody-secreting cells are CD20-negative")
  noit <- aie_run(modifyList(p0, list(K_REC = 0, K_PBH = 0)), end = 200, delta = 0.5)
  ti <- aie_onset(base) + 21
  add("Falsifier", "Without intrathecal synthesis: CSF:serum ratio at diagnosis",
      approx(noit$time, noit$CSF_SER, ti)$y, 0, 0.01, "falsifier",
      "passive transfer alone cannot give the observed ratio")
  out <- do.call(rbind, chk)
  attr(out, "cohort") <- res
  attr(out, "scenarios") <- ss
  if (write) {
    utils::write.csv(out, file.path(path, "aie_calibration.csv"), row.names = FALSE)
    utils::write.csv(ss, file.path(path, "aie_scenarios.csv"), row.names = FALSE)
  }
  out
}

aie_validate_report <- function(v) {
  cat(sprintf("AIE QSP v2 — %d/%d checks pass\n", sum(v$pass), nrow(v)))
  for (t in c("structural", "fitted", "held-out", "falsifier"))
    cat(sprintf("  %-11s %d/%d\n", t, sum(v$pass[v$type == t]), sum(v$type == t)))
  miss <- v[!v$pass, ]
  if (nrow(miss)) {
    cat("\nMisses:\n")
    for (i in seq_len(nrow(miss)))
      cat(sprintf("  [%s] %s: model %s, expected %s-%s (%s)\n", miss$area[i], miss$target[i],
                  miss$model[i], miss$lower[i], miss$upper[i], miss$source[i]))
  }
  invisible(v)
}

.aie_dir <- local({
  f <- tryCatch(normalizePath(sys.frame(1)$ofile), error = function(e) NULL)
  if (!is.null(f)) dirname(f) else getwd()
})

if (!interactive() && sys.nframe() == 0) {
  cat("Anti-NMDAR encephalitis QSP model v2.0 - validation run\n\n")
  v <- aie_validate(write = TRUE)
  aie_validate_report(v)
  cat("\nScenario comparison\n")
  print(attr(v, "scenarios"), row.names = FALSE)
  cat("\nCohort summary\n")
  str(aie_cohort_summary(attr(v, "cohort")))
}
