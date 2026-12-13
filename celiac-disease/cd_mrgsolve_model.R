# ==============================================================================
# Celiac Disease (CeD) — Quantitative Systems Pharmacology model, v2.0
# mrgsolve (R). Time unit: DAY. Gluten in g/day. Drug doses in mg.
# ==============================================================================
# v2.0 (2026-12-13) rebuilt during the scheduled validation (see
# cd_validation_report.md). v1 did not compile (compartments in $CAPTURE), and
# once patched its anti-tTG grew without bound (2e7 U/mL at 2 y untreated), iron
# stores and BMD rose every year in a healthy subject, and every treatment arm
# started from a healthy gut, so no arm could show recovery.
#
# Parameter tags:  [LIT] literature value · [FIT] fitted in cd_fit.R to one
# published number · [ASM] assumption · [COV] patient covariate
#
# Structure (24 ODE states)
#   PK      : LZ (larazotide, luminal), ZG (ZED1227, mucosal), AD/AC (AMG 714 SC)
#   Antigen : L (luminal immunogenic gluten peptide), P (native peptide in lamina
#             propria), D (deamidated peptide, DGP), IP (paracellular permeability),
#             TG2 (active transglutaminase 2)
#   Immune  : TM (gluten-specific memory CD4 pool, recall expansion), TE (activated
#             effector CD4), IFN (IFN-gamma, relative), IL15 (epithelial IL-15,
#             relative), IEL (CD3+ IEL /100 enterocytes), B (TG2-specific B help),
#             PC (anti-TG2 plasma cells), ATTG (serum anti-tTG IgA, x ULN)
#   Tissue  : VH (villus height, um), CRD (crypt depth, um), RM (chronic mucosal
#             remodelling 0-1, slow)
#   Sequelae: FE (storage iron, mg), HB (haemoglobin, g/dL), BMD (lumbar T-score),
#             SYM (GI symptom score, 0-10)
# ==============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

.cd_dir <- local({
  d <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) NULL)   # source()
  if (is.null(d)) {                                                                      # Rscript file
    f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
    if (length(f)) d <- dirname(normalizePath(f[1]))
  }
  if (is.null(d) || !file.exists(file.path(d, "cd_mrgsolve_model.R"))) d <- getwd()
  d
})

cd_code <- '
$PROB Celiac disease QSP v2.0 (days; gluten g/d; doses mg)

$PARAM
// ---- diet schedule: GLU_A until T_B, GLU_B until T_C, then GLU_C [g gluten/day]
GLU_A = 10, GLU_B = 10, GLU_C = 10, T_B = 1e9, T_C = 1e9
// ---- antigen handling [ASM, fast processes; only ratios matter]
KL = 24       // 1/d luminal clearance of immunogenic peptide (digestion/transit)
KTR = 0.24    // 1/d paracellular translocation at IP = 1 (1 % of luminal pool)
KP = 12       // 1/d clearance of native peptide from lamina propria
KDEAM = 12    // 1/d TG2 deamidation at TG2 = 1
KDG = 12      // 1/d clearance of DGP
SCL = 2400    // scales D to "g/d-equivalent" antigen (S = G at IP = TG2 = 1)
PHI_NAT = 0.15 // [FIT] T-cell potency of native vs deamidated peptide
// ---- permeability and TG2
KIP = 0.5, AIP = 1.0      // [ASM] IP relaxes to 1 + AIP*IFN (LAMA ~2x in active CeD)
KTG = 0.5, ATG = 1.0      // [ASM] TG2 t1/2 ~1.4 d; IFN-driven up-regulation to ~2x
// ---- T-cell recall
S50 = 0.08, HS = 2.0      // [FIT] antigen sensitivity (g/d-equivalent), Hill
KTMU = 0.12               // [FIT] 1/d antigen-driven expansion of memory pool
KTMD = 0.0038             // [ASM] 1/d contraction on GFD (t1/2 ~6 mo; clonotypes persist: Risnes 2018)
TMF = 0.25                // [ASM] memory floor on strict GFD (fraction of untreated)
KTE = 0.35                // [ASM] 1/d effector activation/decay (blood T-cell peak ~day 6)
KIFN = 5                  // [ASM] 1/d IFN-gamma turnover
// ---- IL-15 / IEL
K15 = 0.5, A15 = 3.2, A15G = 0.3, L50 = 0.05 // [ASM] IL-15 ~4-5x in active CeD
KPIEL = 0.12              // [FIT] 1/d IL-15-driven IEL proliferation
I15_50 = 1.0              // [ASM] IL-15 excess for half-max IEL proliferation (Hill 2)
KDIEL = 0.0058            // [ASM] 1/d IEL contraction (t1/2 ~4 mo; IEL stay high for years)
IELH = 20, IELMAX = 70    // [LIT] /100 EC: controls 22 (Catassi 2007); active CeD ~50-60
WC = 0.15                 // [ASM] weight of IL-15-licensed IEL cytotoxicity in injury
// ---- villus / crypt / remodelling
VH0 = 450, CD0 = 150      // [LIT] healthy VH:CrD ~3 (controls 2.87, Catassi 2007)
KR = 0.5                  // [ASM] 1/d villus restitution (epithelial renewal 3-5 d; only KDV/KR is identifiable)
KDV = 0.09                // [FIT] 1/d per unit injury
GC = 1.22                 // [ASM] crypt hyperplasia per unit villus loss (untreated CrD ~280 um)
KC = 0.15                 // [ASM] 1/d crypt adaptation
RU = 0.40, RMAX = 0.60    // [ASM] remodelling in long-standing untreated disease
RRES = 0.14               // [ASM] residual remodelling after long-standing disease (treated VH:CrD 2.2: Catassi 2007, Leffler 2013; complete recovery rare: Lanzini 2009)
KRD = 0.00055             // [FIT] 1/d remodelling resolution (adult mucosal recovery, Rubio-Tapia 2010)
// ---- humoral
KB = 0.15                 // [ASM] 1/d TG2-specific B-cell help
KPCD = 0.0045             // [FIT] 1/d anti-TG2 plasma-cell decay (serology normalisation)
WPB = 0.3                 // [ASM] share of titre from short-lived plasmablasts (tracks B)
KATTG = 0.115             // [LIT] 1/d serum IgA turnover (t1/2 ~6 d)
ATTG_U = 15, ATTG_F = 0.3 // [COV] titre scale (x ULN; untreated steady state ~14x); floor on strict GFD
// ---- iron / haemoglobin / bone
AMIN = 0.30               // [ASM] residual absorptive capacity at total atrophy
FEABS = 2.4               // [FIT] mg/d max iron absorption (Annibale 2001 Hb recovery)
FELOSS = 1.5              // [LIT] mg/d obligatory + menstrual loss, premenopausal woman
HBN = 13.5, HBMIN = 7, KSHB = 60, SREF = 300 // [ASM] g/dL
KHB = 0.025               // [LIT] 1/d (RBC lifespan ~120 d)
FEHB = 170                // [LIT] mg iron per 1 g/dL Hb (5 L blood x 3.4 mg/g)
KBMD = 0.0011, GBMD = 3.0 // [ASM] T-score target = -GBMD*(1-A); +~0.4 SD in first GFD year
// ---- symptoms
KSY = 0.7, SYB = 1.0, SYT = 5.0, SYI = 1.5 // [ASM] 0-10 score
// ---- larazotide (luminal peptide, TID)
KLZ = 12                  // [ASM] 1/d luminal loss (t1/2 ~1.4 h)
ELMAX = 0.6, EC50L = 0.3  // [FIT] max inhibition of paracellular gluten uptake; mg luminal
// ---- ZED1227 (oral covalent TG2 inhibitor, QD)
KZ = 16                   // [ASM] 1/d mucosal loss (t1/2 ~1 h)
KINACT = 0.6              // [FIT] 1/(mg d) covalent TG2 inactivation
// ---- AMG 714 (anti-IL-15 IgG1, SC q2w)
F_AMG = 0.7, KA_AMG = 0.25, CL_AMG = 0.2, V_AMG = 5 // [ASM] typical IgG1 (t1/2 ~17 d)
EAMAX = 0.6, EC50A = 20   // [FIT] tissue IL-15 neutralisation (trans-presented IL-15), ug/mL

$CMT LZ ZG AD AC L P D IP TG2 TM TE IFN IL15 IEL VH CRD RM B PC ATTG FE HB BMD SYM

$MAIN
F_AD = F_AMG;
double KRU = KRD * (RU - RRES) / (RMAX - RU);
double KFE = SREF / (FEABS / FELOSS - 1.0);   // iron balance exact at healthy stores
double APC = ATTG_U - ATTG_F;

$ODE
double t = SOLVERTIME;
double G = GLU_A;
if (t >= T_B) G = GLU_B;
if (t >= T_C) G = GLU_C;

double E_L = ELMAX * LZ / (LZ + EC50L);
double C_A = AC / V_AMG;                         // ug/mL (mg/L)
double E_A = EAMAX * C_A / (C_A + EC50A);

double ftr = KTR * IP * (1.0 - E_L);
double S = SCL * (D + PHI_NAT * P);              // g/d-equivalent antigen signal
double fS = pow(S, HS) / (pow(S, HS) + pow(S50, HS));
double fL = (L * KL) / (L * KL + L50);           // innate (luminal) gliadin signal
double IL15f = IL15 * (1.0 - E_A);
double ex15 = IL15f - 1.0; if (ex15 < 0) ex15 = 0;
double gI = ex15 * ex15 / (ex15 * ex15 + I15_50 * I15_50);
double Inj = IFN + WC * IL15f / 4.0 * (IEL - IELH) / (IELMAX - IELH);
double InjN = Inj; if (InjN < 0) InjN = 0;
double A = AMIN + (1.0 - AMIN) * VH / VH0;
double HBt = HBMIN + (HBN - HBMIN) * (1.0 + KSHB / SREF) * FE / (FE + KSHB);
double dHBg = KHB * (HBt - HB);

dxdt_LZ = -KLZ * LZ;
dxdt_ZG = -KZ * ZG;
dxdt_AD = -KA_AMG * AD;
dxdt_AC = KA_AMG * AD - CL_AMG / V_AMG * AC;

dxdt_L = G - (KL + ftr) * L;
dxdt_P = ftr * L - (KP + KDEAM * TG2) * P;
dxdt_D = KDEAM * TG2 * P - KDG * D;
dxdt_IP = KIP * (1.0 + AIP * IFN - IP);
dxdt_TG2 = KTG * (1.0 + ATG * IFN) - KTG * TG2 - KINACT * ZG * TG2;

dxdt_TM = KTMU * fS * (1.0 - TM) - KTMD * (TM - TMF);
dxdt_TE = KTE * (fS * TM - TE);
dxdt_IFN = KIFN * (TE - IFN);
dxdt_IL15 = K15 * (1.0 + A15 * IFN + A15G * fL - IL15);
dxdt_IEL = KPIEL * gI * IEL * (1.0 - IEL / IELMAX) - KDIEL * (IEL - IELH);

dxdt_VH = KR * (VH0 * (1.0 - RM) - VH) - KDV * Inj * VH;
dxdt_CRD = KC * (CD0 * (1.0 + GC * (1.0 - VH / VH0)) - CRD);
double rex = RM - RRES; if (rex < 0) rex = 0;   // residual scar does not resolve
dxdt_RM = KRU * InjN * (RMAX - RM) - KRD * rex;

dxdt_B = KB * (TE * TG2 / 2.0 - B);
dxdt_PC = KPCD * (B - PC);
dxdt_ATTG = KATTG * (ATTG_F + APC * ((1.0 - WPB) * PC + WPB * B) - ATTG);

dxdt_FE = FEABS * A / (1.0 + FE / KFE) - FELOSS * HB / HBN - FEHB * dHBg;
dxdt_HB = dHBg;
dxdt_BMD = KBMD * (-GBMD * (1.0 - A) - BMD);
dxdt_SYM = KSY * (SYB + SYT * TE + SYI * fL * (1.0 - TMF + TM) / 2.0 - SYM);

$TABLE
double GLU = GLU_A;
if (TIME >= T_B) GLU = GLU_B;
if (TIME >= T_C) GLU = GLU_C;
double VHCD = VH / CRD;
double MARSH = 0;
if (IEL > 25) MARSH = 1;
if (IEL > 25 && CRD > 1.25 * CD0) MARSH = 2;
if (VHCD < 2.0) MARSH = 3;
double ATROPHY = VHCD < 2.0 ? 1 : 0;
double SERO_POS = ATTG > 1.0 ? 1 : 0;
double FERRITIN = FE / 8.0;
double C_AMG = AC / V_AMG;
double TG2_INH = 1.0 - TG2 / (1.0 + ATG * IFN);
double LZ_E = ELMAX * LZ / (LZ + EC50L);
double ABSORB = AMIN + (1.0 - AMIN) * VH / VH0;
double ANTIGEN = SCL * (D + PHI_NAT * P);

$CAPTURE GLU VHCD MARSH ATROPHY SERO_POS FERRITIN C_AMG TG2_INH LZ_E ABSORB ANTIGEN
'

cd_mod <- mcode("cd_qsp_v2", cd_code, quiet = TRUE)

# ---- fitted values (cd_fit.R writes cd_fit.csv; hard-coded defaults above) ----
.fitfile <- file.path(.cd_dir, "cd_fit.csv")
if (file.exists(.fitfile)) {
  .fit <- read.csv(.fitfile)
  cd_mod <- param(cd_mod, setNames(as.list(.fit$value), .fit$parameter))
}

# ==============================================================================
# Helpers
# ==============================================================================
CD_STATES <- c("LZ","ZG","AD","AC","L","P","D","IP","TG2","TM","TE","IFN","IL15",
               "IEL","VH","CRD","RM","B","PC","ATTG","FE","HB","BMD","SYM")

# Steady state at a constant gluten intake (no drug), by long integration from
# a healthy start; returns a named list usable with init().
cd_steady <- function(mod = cd_mod, glu = 10, years = 120, start = NULL) {
  m <- param(mod, GLU_A = glu, GLU_B = glu, GLU_C = glu, T_B = 1e9, T_C = 1e9)
  if (!is.null(start)) m <- init(m, start) else
    m <- init(m, list(IP = 1, TG2 = 1, TM = param(mod)$TMF, IEL = 20, VH = 450 * 0.99,
                       CRD = 150, FE = 300, HB = 13.5, SYM = 1, PC = 0, ATTG = 0.3))
  o <- mrgsim(m, end = years * 365, delta = years * 365, maxsteps = 1e6, rtol = 1e-10, atol = 1e-12)
  s <- as.data.frame(o)[2, CD_STATES]
  as.list(s)
}

# Untreated diagnosis state: long-standing disease at an unrestricted diet
# (exact fixed point of the drug-free system; see cd_validation.R check S1).
cd_diagnosis <- function(mod = cd_mod, glu = 10) cd_steady(mod, glu)

# Treated state: diagnosis -> GFD with background exposure `bg` g/d for `years`.
cd_treated <- function(mod = cd_mod, years = 5, bg = 0.005, s0 = NULL) {
  if (is.null(s0)) s0 <- cd_diagnosis(mod)
  m <- init(param(mod, GLU_A = bg, GLU_B = bg, GLU_C = bg), s0)
  o <- mrgsim(m, end = years * 365, delta = years * 365, maxsteps = 1e6)
  as.list(as.data.frame(o)[2, CD_STATES])
}

# Dosing records
cd_dose <- function(drug = c("none", "larazotide", "zed1227", "amg714"), mg = 0,
                    start = 0, days = 42) {
  drug <- match.arg(drug)
  if (drug == "none" || mg <= 0) return(NULL)
  switch(drug,
    larazotide = ev(time = start + 1/24 * 7, amt = mg, cmt = "LZ", ii = 1/3, addl = days * 3 - 1),
    zed1227    = ev(time = start + 1/24 * 7, amt = mg, cmt = "ZG", ii = 1, addl = days - 1),
    amg714     = ev(time = start, amt = mg, cmt = "AD", ii = 14, addl = max(0, ceiling(days / 14) - 1)))
}

# Run one arm from state s0 with a diet schedule (g/d) and an optional drug.
cd_run <- function(s0, glu = c(0.005, 3, 0.005), t_switch = c(0, 14), end = 28,
                   drug = "none", mg = 0, drug_start = 0, drug_days = end,
                   delta = 0.25, mod = cd_mod, pars = list()) {
  glu <- rep(glu, length.out = 3)
  ts <- c(t_switch, 1e9, 1e9)[1:2]
  m <- param(mod, GLU_A = glu[1], GLU_B = glu[2], GLU_C = glu[3], T_B = ts[1], T_C = ts[2])
  if (length(pars)) m <- param(m, pars)
  m <- init(m, s0)
  e <- cd_dose(drug, mg, drug_start, drug_days)
  o <- if (is.null(e)) mrgsim(m, end = end, delta = delta, maxsteps = 1e6) else
       mrgsim(m, events = e, end = end, delta = delta, maxsteps = 1e6)
  as.data.frame(o)
}

# ==============================================================================
# Treatment scenarios (all start from the same diagnosis or treated state)
# ==============================================================================
cd_scenarios <- function(mod = cd_mod) {
  dx <- cd_diagnosis(mod)
  tr <- cd_treated(mod, 5, 0.005, dx)
  yr <- 365
  list(
    S1_untreated      = list(label = "Untreated, unrestricted diet (10 g/d)", s0 = dx, glu = c(10, 10, 10), ts = c(1e9, 1e9), end = 3 * yr),
    S2_strict_GFD     = list(label = "Strict GFD from diagnosis (5 mg/d background)", s0 = dx, glu = c(0.005, 0.005, 0.005), ts = c(1e9, 1e9), end = 3 * yr),
    S3_realworld_GFD  = list(label = "Real-world GFD (150 mg/d inadvertent, Syage 2018 median)", s0 = dx, glu = c(0.15, 0.15, 0.15), ts = c(1e9, 1e9), end = 3 * yr),
    S4_poor_adherence = list(label = "Poor adherence (1 g/d)", s0 = dx, glu = c(1, 1, 1), ts = c(1e9, 1e9), end = 3 * yr),
    S5_challenge_3g   = list(label = "Gluten challenge 3 g/d x 14 d (Leffler 2013)", s0 = tr, glu = c(3, 0.005, 0.005), ts = c(14, 1e9), end = 42),
    S6_micro_50mg     = list(label = "Microchallenge 50 mg/d x 90 d (Catassi 2007)", s0 = tr, glu = c(0.055, 0.005, 0.005), ts = c(90, 1e9), end = 120),
    S7_ZED_100mg      = list(label = "3 g/d x 6 wk + ZED1227 100 mg QD (CEC-3)", s0 = tr, glu = c(3, 0.005, 0.005), ts = c(42, 1e9), end = 56, drug = "zed1227", mg = 100, days = 42),
    S8_AMG_300mg      = list(label = "3 g/d wk 2-12 + AMG 714 300 mg q2w (Lahdeaho 2019)", s0 = tr, glu = c(0.005, 3, 0.005), ts = c(14, 84), end = 84, drug = "amg714", mg = 300, days = 70),
    S9_lara_1mg       = list(label = "2.7 g/d x 6 wk + larazotide 1 mg TID (Kelly 2013)", s0 = tr, glu = c(2.7, 0.005, 0.005), ts = c(42, 1e9), end = 42, drug = "larazotide", mg = 1, days = 42)
  )
}

cd_run_scenarios <- function(mod = cd_mod, delta = 1) {
  sc <- cd_scenarios(mod)
  bind_rows(lapply(names(sc), function(n) {
    s <- sc[[n]]
    o <- cd_run(s$s0, s$glu, s$ts, s$end, drug = if (is.null(s$drug)) "none" else s$drug,
                mg = if (is.null(s$mg)) 0 else s$mg, drug_days = if (is.null(s$days)) s$end else s$days,
                delta = delta, mod = mod)
    o$scenario <- n; o$label <- s$label
    o
  }))
}

if (sys.nframe() == 0) {
  res <- cd_run_scenarios()
  tab <- res %>% group_by(scenario, label) %>% slice_tail(n = 1) %>%
    transmute(day = time, VHCD = round(VHCD, 2), IEL = round(IEL, 1), aTTG_xULN = round(ATTG, 2),
              Hb = round(HB, 1), ferritin = round(FERRITIN, 1), BMD_T = round(BMD, 2), SYM = round(SYM, 1))
  print(as.data.frame(tab), row.names = FALSE)
}
