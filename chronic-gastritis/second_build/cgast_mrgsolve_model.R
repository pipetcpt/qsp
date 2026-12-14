## ============================================================================
## Chronic Gastritis (H. pylori) QSP model -- v2 (re-validated 2026-12-14)
## 만성 위염 (헬리코박터 파일로리) QSP 모델 v2
##
## Time unit: HOURS throughout (PK, bacteria, mucosa and the Correa cascade).
## v1 (22 "ODEs") did not compile; patched, it mixed per-day and per-hour rates,
## its untreated baseline was not a steady state, atrophy and IM reached their
## maximum within 1 year, and every eradication regimen failed because the
## log10 bacterial load was driven to -22 and then regrew. See
## cgast_validation_report.md.
##
## 28 compartments
##   PPI PK/PD   : PGUT PCEN PUMP              (omeprazole-equivalent, CYP2C19)
##   Vonoprazan  : VGUT VCEN VEFF              (P-CAB, reversible, effect cmt)
##   Antibiotics : AGUT ACEN (amoxicillin)  CGUT CCEN (clarithromycin)
##                 MGUT MCEN (metronidazole) TGUT TCEN (tetracycline)
##                 BIS (luminal bismuth)
##   Bacteria    : HPL  (log10 H. pylori per stomach; absorbing extinction < 0)
##   Mucosa      : IL8 ACT IL1B TREG TH1 MNC  (fold / index)
##   Physiology  : GAS (serum gastrin, pg/mL), PGI, PGII (ng/mL)
##   Correa      : ATR (atrophy fraction 0-1), IM (metaplasia fraction 0-1)
##   Outcome     : CUMGC (cumulative gastric-cancer hazard)
##
## Fitted parameters (cgast_calibrate.R): KINACT, IC50V, NH (Kagami 2016 pH),
##   GI (el-Omar 1993 gastrin), KMA + PHREP (Furuta 1998 dual), KMC (PHALCON-HP
##   LPZ triple, non-resistant), KMM (Pylera PP), KATR (Kuipers 1995),
##   KREG (Kodama 2012), HGC + RIM (de Vries 2008). Everything else is fixed
##   a priori and annotated below.
## ============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

cgast_code <- '
$PROB Chronic gastritis / H. pylori QSP v2 (time in hours)

$PARAM @annotated
// ---- patient covariates (set per ID through idata) ----
INF    : 1     : infected with H. pylori (1/0)
CYPM   : 1     : PPI clearance multiplier for CYP2C19 genotype/agent (set in R)
CLRR   : 0     : clarithromycin-resistant strain (1/0)
MTZR   : 0     : metronidazole-resistant strain (1/0)
CAGA   : 1     : cagA-positive strain (1/0)
IL1G   : 1     : IL-1beta production factor (1 normal; 2 high producer, IL1B-511T)
LMAXI  : 8     : log10 carrying capacity, bacteria per stomach
SUS    : 1     : individual antibiotic susceptibility / exposure multiplier
KATRI  : 1     : individual multiplier on atrophy progression
AGE0   : 50    : age at time 0 (y)
ATR0   : 0     : atrophy fraction at time 0
IM0    : 0     : metaplasia fraction at time 0
// ---- PPI (omeprazole-equivalent) PK and irreversible pump inhibition ----
KAP    : 1.5   : absorption (1/h), enteric coated
FPPI   : 0.6   : bioavailability (repeated dosing)
VP     : 20    : volume (L) ~0.3 L/kg
CLP    : 15    : clearance in CYP2C19 extensive metabolisers (L/h); t1/2 0.9 h
KTURN  : 0.0193: pump turnover (1/h), t1/2 36 h (Shin 2002; Gedda 1995)
KINACT : 43.26    : pump inactivation (1/h per mg/L) -- fitted, Kagami 2016
// ---- vonoprazan PK/PD (apparent oral parameters) ----
KAV    : 1.0   : absorption (1/h); Tmax <= 2 h (Jenkins 2015)
VV     : 990   : V/F (L)
CLV    : 89    : CL/F (L/h); t1/2 7.7 h (Jenkins 2015: up to 9 h)
KE0V   : 0.1   : canalicular effect-compartment rate (1/h), assumption
IC50V  : 0.06208   : effect-site IC50 (ng/mL) -- fitted, Kagami 2016
// ---- antibiotic PK (labels / standard references) ----
KAA    : 1.2   : amoxicillin ka (1/h)
FAMX   : 0.8   : amoxicillin F
VA     : 27    : amoxicillin V (L)
CLA    : 16    : amoxicillin CL (L/h), t1/2 1.2 h
KAC    : 0.8   : clarithromycin ka (1/h)
FCLR   : 0.55  : clarithromycin F
VC     : 130   : clarithromycin V (L)
CLC    : 17    : clarithromycin CL (L/h), t1/2 5.3 h; 500 bid Css,max ~2 mg/L
KAM    : 1.5   : metronidazole ka (1/h)
FMTZ   : 1.0   : metronidazole F
VM     : 45    : metronidazole V (L)
CLM    : 4.0   : metronidazole CL (L/h), t1/2 7.8 h
KAT    : 0.8   : tetracycline ka (1/h)
FTET   : 0.75  : tetracycline F
VT     : 100   : tetracycline V (L)
CLT    : 8     : tetracycline CL (L/h), t1/2 8.7 h
KBIS   : 0.35  : luminal bismuth loss (1/h), gastric emptying of mucosal coat
// ---- antibacterial pharmacodynamics (kill in 1/h, natural-log units) ----
KMA    : 0.2266 : amoxicillin max kill, growth-dependent -- fitted, Furuta 1998
ECA    : 0.10  : amoxicillin EC50 (mg/L plasma) ~3x MIC90 0.03
KMC    : 0.1101 : clarithromycin max kill, growth-dependent -- fitted, PHALCON-HP
ECC    : 0.15  : clarithromycin EC50 (mg/L plasma, susceptible strain)
KMM    : 0.1358 : metronidazole max kill (growth-independent) -- fitted, Pylera PP
ECM    : 1.0   : metronidazole EC50 (mg/L) for susceptible strain
MTZRF  : 8     : EC50 fold for metronidazole-resistant strain (partial resistance)
KMT    : 0.2266 : tetracycline max kill (= KMA, assumption)
ECT    : 0.25  : tetracycline EC50 (mg/L)
KMB    : 0.02  : bismuth max kill (growth-independent), assumption
ECB    : 50    : bismuth EC50 (mg in stomach), assumption
RHP    : 0.087 : H. pylori max growth (1/h), doubling 8 h at neutral pH
FREP0  : 0.10  : replicating fraction at very acidic pH
PHREP  : 5.274    : intragastric pH giving half-maximal replication -- fitted, Furuta 1998
SREP   : 0.5   : slope of replication vs pH
// ---- acid secretion and intragastric pH ----
AOMAX  : 55    : maximal gastrin-driven acid output (mmol/h) -> Hp- 5.5 mmol/h
G0     : 60    : uninfected gastrin set-point (pg/mL) (el-Omar 1993, Hp- 60 ng/L)
G50    : 180   : gastrin at half-maximal acid drive (pg/mL), assumption (3 x G0)
GI     : 1.457   : gastrin rise per unit antral activity -- fitted, el-Omar 1993
GPH    : 3.0   : max gastrin rise from luminal alkalinisation (feedback), assumption
PHG50  : 4.5   : pH at half-maximal gastrin feedback, assumption
IILMAX : 0.6   : max IL-1beta inhibition of parietal cells, assumption
IIL50  : 18    : IL-1beta fold-rise for half inhibition, assumption
PH0    : 1.6   : mean intragastric pH at reference (uninfected) acid output
NH     : 3.0   : steepness of pH vs suppressed acid output (see phx), fixed a priori (not identifiable with KINACT, IC50V)
SPH    : 1.2   : SD of within-day pH around its mean, assumption
// ---- mucosal inflammation (fold over uninfected = 1, indices 0-1) ----
CAGN   : 0.6   : relative inflammatory drive of cagA-negative strains
E8     : 9     : IL-8 max fold rise (10-fold in infected mucosa)
K8     : 0.0578: IL-8 turnover (1/h), t1/2 12 h
SACT   : 0.67  : neutrophil activity index at full drive (Sydney 2/3)
KACT   : 0.0058: activity turnover (1/h), t1/2 5 d
E1     : 9     : IL-1beta max fold rise
K1     : 0.0578: IL-1beta turnover (1/h)
TRB    : 0.1   : basal Treg index
RT     : 0.5   : Treg rise at full drive
KR     : 0.0014: Treg turnover (1/h), t1/2 21 d
QT     : 1.0   : Treg suppression of Th1
KT     : 0.0021: Th1 turnover (1/h), t1/2 14 d
MNCB   : 0.1   : basal mononuclear index
SM     : 0.6   : mononuclear index rise per Th1
KM     : 0.00032: mononuclear turnover (1/h), t1/2 90 d (resolution over ~1 y)
// ---- pepsinogens (assumptions; tested against Furuta 1997, Gisbert 1999) ----
PGI0   : 50    : uninfected PG I (ng/mL)
PGII0  : 8     : uninfected PG II (ng/mL)
PIM    : 0.4   : PG I rise per unit mononuclear inflammation
P2A    : 1.0   : PG II rise per unit neutrophil activity
P2M    : 0.2   : PG II rise per unit mononuclear inflammation
PGG    : 0.3   : trophic exponent of gastrin on pepsinogen secretion
KPG    : 0.029 : serum PG turnover (1/h), t1/2 24 h
// ---- Correa cascade (per hour; 8766 h = 1 y) ----
KATR   : 9.043e-7: atrophy progression per unit damage -- fitted, Kuipers 1995
KREG   : 1.094e-5: regeneration of non-metaplastic atrophy -- fitted, Kodama 2012
RGQ    : 20    : damage level that halves regeneration (1/x)
GATR   : 0.05  : age acceleration of atrophy progression (1/y, centred at 45 y), assumption
KIM    : 1.5e-6: metaplastic conversion of atrophic mucosa (~1.3 %/y under infection), assumption
Q0IM   : 0.2   : damage-independent IM drive (point of no return), assumption
KIMR   : 4.0e-7: IM regression rate (very slow), assumption
// ---- gastric cancer hazard ----
HGC    : 1.486e-7: hazard per unit lesion (1/h) at age 60 -- fitted, de Vries 2008
RIM    : 1.962    : relative weight of IM vs atrophy -- fitted, de Vries 2008
RINF   : 1.0   : relative hazard increase at full active inflammation, assumption
GAGE   : 0.05  : age slope of hazard (1/y), assumption

$CMT @annotated
PGUT : PPI gut (mg)
PCEN : PPI central (mg)
PUMP : active H+/K+-ATPase fraction
VGUT : vonoprazan gut (mg)
VCEN : vonoprazan central (mg)
VEFF : vonoprazan effect site (ng/mL)
AGUT : amoxicillin gut (mg)
ACEN : amoxicillin central (mg)
CGUT : clarithromycin gut (mg)
CCEN : clarithromycin central (mg)
MGUT : metronidazole gut (mg)
MCEN : metronidazole central (mg)
TGUT : tetracycline gut (mg)
TCEN : tetracycline central (mg)
BIS  : bismuth in stomach (mg)
HPL  : log10 H. pylori per stomach
IL8  : mucosal IL-8 (fold)
ACT  : neutrophil activity index
IL1B : mucosal IL-1beta (fold)
TREG : Treg index
TH1  : Th1 / IFN-gamma index
MNC  : mononuclear (chronic) inflammation index
GAS  : serum gastrin (pg/mL)
PGI  : serum pepsinogen I (ng/mL)
PGII : serum pepsinogen II (ng/mL)
ATR  : atrophy fraction (0-1; OLGA-like score = 3 x ATR)
IM   : intestinal metaplasia fraction (0-1)
CUMGC: cumulative gastric cancer hazard

$GLOBAL
double gdrive(double g, double g50) { return g * g / (g * g + g50 * g50); }
// [H+] relative to reference as a smooth function of relative acid output:
// exponent NH when acid is suppressed (buffering by food/mucus makes pH rise
// steeply), exponent 1 when acid output exceeds the reference.
double phx(double r, double nh) { return pow(r, 1.0 + (nh - 1.0) / (1.0 + pow(r, 4))); }

$MAIN
F_PGUT = FPPI;
F_AGUT = FAMX;
F_CGUT = FCLR;
F_MGUT = FMTZ;
F_TGUT = FTET;
double CAGF = (CAGA > 0.5) ? 1.0 : CAGN;
double D00  = INF * CAGF;
// --- reference (uninfected, drug-free) acid output ---
// at the reference state pH = PH0 by definition, so gastrin = G0
double aoref = AOMAX * gdrive(G0, G50);
// --- steady state of the fast mucosal states for this patient ---
double il8s  = 1.0 + E8 * D00;
double acts  = SACT * (il8s - 1.0) / E8;
double il1s  = 1.0 + E1 * IL1G * D00;
double tregs = TRB + RT * D00;
double th1s  = D00 / (1.0 + QT * (tregs - TRB));
double mncs  = MNCB + SM * th1s;
double iil   = IILMAX * (il1s - 1.0) / (il1s - 1.0 + IIL50);
double gs = G0;
double phs = PH0;
double aos = aoref;
for (int i = 0; i < 200; ++i) {
  aos = AOMAX * (1.0 - ATR0) * gdrive(gs, G50) * (1.0 - iil);
  double rr0 = aos / aoref;
  phs = -log10(pow(10.0, -PH0) * phx(rr0, NH) + 1e-7);
  double gn = G0 * (1.0 + GI * acts / SACT) *
              (1.0 + GPH * pow(phs, 4) / (pow(phs, 4) + pow(PHG50, 4))) /
              (1.0 + GPH * pow(PH0, 4) / (pow(PH0, 4) + pow(PHG50, 4)));
  gs = 0.5 * gs + 0.5 * gn;
}
double mncn0 = (mncs - MNCB) / SM;
PUMP_0 = 1.0;
HPL_0  = (INF > 0.5) ? LMAXI : -1.0;
IL8_0 = il8s;
ACT_0 = acts;
IL1B_0 = il1s;
TREG_0 = tregs;
TH1_0 = th1s;
MNC_0 = mncs;
GAS_0 = gs;
PGI_0  = PGI0 * (1.0 - ATR0) * (1.0 + PIM * mncn0) * pow(gs / G0, PGG);
PGII_0 = PGII0 * (1.0 + P2A * acts / SACT + P2M * mncn0) * pow(gs / G0, PGG);
ATR_0 = ATR0;
IM_0 = IM0;
double AOREF = aoref;

$ODE
// ---------------- drugs ----------------
double CP  = PCEN / VP;                    // mg/L
double CVE = VEFF;                         // ng/mL
double CA = ACEN / VA;
double CC = CCEN / VC;
double CM = MCEN / VM;
double CT = TCEN / VT;
dxdt_PGUT = -KAP * PGUT;
dxdt_PCEN =  KAP * PGUT - CLP * CYPM / VP * PCEN;
dxdt_PUMP =  KTURN * (1.0 - PUMP) - KINACT * CP * PUMP;
dxdt_VGUT = -KAV * VGUT;
dxdt_VCEN =  KAV * VGUT - CLV / VV * VCEN;
dxdt_VEFF =  KE0V * (VCEN / VV * 1000.0 - VEFF);
dxdt_AGUT = -KAA * AGUT;
dxdt_ACEN = KAA * AGUT - CLA / VA * ACEN;
dxdt_CGUT = -KAC * CGUT;
dxdt_CCEN = KAC * CGUT - CLC / VC * CCEN;
dxdt_MGUT = -KAM * MGUT;
dxdt_MCEN = KAM * MGUT - CLM / VM * MCEN;
dxdt_TGUT = -KAT * TGUT;
dxdt_TCEN = KAT * TGUT - CLT / VT * TCEN;
dxdt_BIS  = -KBIS * BIS;

// ---------------- acid, pH ----------------
double IVPZ = CVE / (CVE + IC50V);
double iilt = IILMAX * (IL1B - 1.0) / (IL1B - 1.0 + IIL50);
double AO   = AOMAX * (1.0 - ATR) * PUMP * (1.0 - IVPZ) * gdrive(GAS, G50) * (1.0 - iilt);
double rr   = AO / AOREF;
double PH   = -log10(pow(10.0, -PH0) * phx(rr, NH) + 1e-7);
double FREP = FREP0 + (1.0 - FREP0) / (1.0 + exp(-(PH - PHREP) / SREP));

// ---------------- bacteria ----------------
double CAGFt = (CAGA > 0.5) ? 1.0 : CAGN;
double kA = KMA * CA / (CA + ECA);
double kC = KMC * (1.0 - CLRR) * CC / (CC + ECC);
double ecm = ECM * ((MTZR > 0.5) ? MTZRF : 1.0);
double kM = KMM * CM / (CM + ecm);
double kT = KMT * CT / (CT + ECT);
double kB = KMB * BIS / (BIS + ECB);
double KILL = SUS * ((kA + kC + kT) * FREP + kM + kB);
// growth needs at least one viable organism: switched off smoothly below
// log10 = 0 (absorbing extinction = eradication); killing continues while
// drug is present, so the boundary is crossed once without chattering.
double ALIVE = 1.0 / (1.0 + exp(-HPL / 0.02));
double GROW = RHP * FREP * (1.0 - pow(10.0, HPL - LMAXI)) * ALIVE;
double FLOOR = 1.0 / (1.0 + exp(-(HPL + 2.0) / 0.2));   // numerical floor near log10 = -2
dxdt_HPL = (GROW - KILL * FLOOR * (INF > 0.5 ? 1.0 : 0.0)) / log(10.0);
double HFR  = (HPL > 0.0) ? pow(10.0, HPL - LMAXI) : 0.0;
double DRV  = INF * HFR * CAGFt;

// ---------------- mucosal inflammation ----------------
dxdt_IL8  = K8 * (1.0 + E8 * DRV - IL8);
dxdt_ACT  = KACT * (SACT * (IL8 - 1.0) / E8 - ACT);
dxdt_IL1B = K1 * (1.0 + E1 * IL1G * DRV - IL1B);
dxdt_TREG = KR * (TRB + RT * DRV - TREG);
dxdt_TH1  = KT * (DRV / (1.0 + QT * (TREG - TRB)) - TH1);
dxdt_MNC  = KM * (MNCB + SM * TH1 - MNC);

// ---------------- gastrin, pepsinogens ----------------
double fbk  = (1.0 + GPH * pow(PH, 4) / (pow(PH, 4) + pow(PHG50, 4))) /
              (1.0 + GPH * pow(PH0, 4) / (pow(PH0, 4) + pow(PHG50, 4)));
double GSS  = G0 * (1.0 + GI * ACT / SACT) * fbk;
dxdt_GAS  = 0.0144 * (GSS - GAS);                 // G-cell adaptation t1/2 48 h
double MNCN = (MNC - MNCB) / SM;
double gtro = pow(GAS / G0, PGG);
dxdt_PGI  = KPG * (PGI0 * (1.0 - ATR) * (1.0 + PIM * MNCN) * gtro - PGI);
dxdt_PGII = KPG * (PGII0 * (1.0 + P2A * ACT / SACT + P2M * MNCN) * gtro - PGII);

// ---------------- Correa cascade ----------------
double AGEQ = AGE0 + SOLVERTIME / 8766.0;
double Q   = TH1 * IL1B / (1.0 + E1) * KATRI;    // chronic damage (1 at full drive)
double RG  = 1.0 / (1.0 + RGQ * Q);              // regeneration permitted when damage stops
dxdt_ATR = KATR * exp(GATR * (AGEQ - 45.0)) * Q * (1.0 - ATR) - KREG * RG * (ATR - IM);
dxdt_IM  = KIM * (ATR - IM) * (Q + Q0IM) - KIMR * RG * IM;

// ---------------- gastric cancer hazard ----------------
double AGE  = AGE0 + SOLVERTIME / 8766.0;
double QN   = TH1 * IL1B / (1.0 + E1);
dxdt_CUMGC = HGC * exp(GAGE * (AGE - 60.0)) * (ATR + RIM * IM) * (1.0 + RINF * (QN > 1 ? 1 : QN));

$TABLE
double CPPI  = PCEN / VP;
double CVPZ  = VCEN / VV * 1000.0;
double CAMX = ACEN / VA;
double CCLR = CCEN / VC;
double CMTZ = MCEN / VM;
double CTET = TCEN / VT;
double ivpz  = VEFF / (VEFF + IC50V);
double iil2  = IILMAX * (IL1B - 1.0) / (IL1B - 1.0 + IIL50);
double ACID  = AOMAX * (1.0 - ATR) * PUMP * (1.0 - ivpz) * gdrive(GAS, G50) * (1.0 - iil2);
double rrt   = ACID / AOREF;
double PHM   = -log10(pow(10.0, -PH0) * phx(rrt, NH) + 1e-7);
double HTR4  = 0.5 * erfc(-(PHM - 4.0) / SPH / sqrt(2.0));
double HTR5  = 0.5 * erfc(-(PHM - 5.0) / SPH / sqrt(2.0));
double ERAD  = (INF > 0.5 && HPL <= 0.0) ? 1.0 : 0.0;
double PGR   = PGI / PGII;
double OLGA  = 3.0 * ATR;
double PGC   = 1.0 - exp(-CUMGC);
double AGEY  = AGE0 + TIME / 8766.0;

$CAPTURE CPPI CVPZ CAMX CCLR CMTZ CTET ACID PHM HTR4 HTR5 ERAD PGR OLGA PGC AGEY
'

## ---------------------------------------------------------------------------
## Model object (compiled once per R session, cached on disk)
## ---------------------------------------------------------------------------
cgast_model <- function() {
  mcode_cache("cgast_v2", cgast_code, quiet = TRUE) %>%
    update(atol = 1e-10, rtol = 1e-8, maxsteps = 1e6)
}

## ---------------------------------------------------------------------------
## Acid suppressants: omeprazole-equivalent PK per agent and CYP2C19 genotype.
## CYPM multiplies CLP (15 L/h). AUC fold vs EM omeprazole = 1/CYPM x dose/20.
## Omeprazole PM/EM AUC ~6-7x; lansoprazole ~4-5x; esomeprazole ~2.5-3x
## (Furuta 1998/2001; Padol 2006). Lansoprazole 30 mg ~ omeprazole 20 mg.
## ---------------------------------------------------------------------------
ppi_table <- data.frame(
  agent = c("omeprazole", "lansoprazole", "esomeprazole"),
  eq_per_mg = c(1, 20 / 30, 1),
  cyp_EM = c(1, 1, 0.62), cyp_IM = c(0.40, 0.45, 0.42), cyp_PM = c(0.15, 0.22, 0.22))

cyp_mult <- function(agent, geno) {
  r <- ppi_table[ppi_table$agent == agent, ]
  unname(c(EM = r$cyp_EM, IM = r$cyp_IM, PM = r$cyp_PM)[geno])
}

## ---------------------------------------------------------------------------
## Regimen -> event object. Each element: list(dose mg, times per day).
## days = treatment duration. Example:
##   regimen(ppi = "lansoprazole", ppi_dose = 30, ppi_freq = 2,
##           amx = c(1000, 2), clr = c(500, 2), days = 14)
## ---------------------------------------------------------------------------
regimen <- function(ppi = NULL, ppi_dose = 20, ppi_freq = 2, vpz = NULL,
                    amx = NULL, clr = NULL, mtz = NULL, tet = NULL, bis = NULL,
                    days = 14) {
  mk <- function(cmt, d, f) {
    if (is.null(d)) return(NULL)
    ev(cmt = cmt, amt = d[1], ii = 24 / d[2], addl = days * d[2] - 1)
  }
  e <- list()
  if (!is.null(ppi)) {
    eqd <- ppi_dose * ppi_table$eq_per_mg[ppi_table$agent == ppi]
    e$p <- ev(cmt = "PGUT", amt = eqd, ii = 24 / ppi_freq, addl = days * ppi_freq - 1)
  }
  e$v <- mk("VGUT", vpz); e$a <- mk("AGUT", amx); e$c <- mk("CGUT", clr)
  e$m <- mk("MGUT", mtz); e$t <- mk("TGUT", tet); e$b <- mk("BIS", bis)
  e <- Filter(Negate(is.null), e)
  if (length(e) == 0) return(NULL)
  do.call(c, unname(e))
}

## ---------------------------------------------------------------------------
## Virtual population for eradication trials.
##   region: "west" (CYP2C19 EM/IM/PM 0.70/0.27/0.03; cagA+ 60 %)
##           "japan" (0.35/0.47/0.18; cagA+ 95 %)
##   p_clr / p_mtz: resistance prevalence (or force with clr_r = 0/1)
##   SUS: lognormal, SD 0.45 (MIC spread, mucosal penetration, adherence). Wider
##        spreads (needed for the weak clinical 7- vs 14-day effect) erase the
##        CYP2C19 contrast of Furuta 1998 -- see validation report section 4.
##   LMAXI: N(8, 0.5) log10 bacteria per stomach
## ---------------------------------------------------------------------------
cgast_vpop <- function(n, region = "west", p_clr = 0.18, p_mtz = 0.35,
                       clr_r = NULL, mtz_r = NULL, geno = NULL, ppi = "omeprazole",
                       seed = 1) {
  set.seed(seed)
  pg <- if (region == "japan") c(EM = 0.35, IM = 0.47, PM = 0.18) else c(EM = 0.70, IM = 0.27, PM = 0.03)
  g <- if (is.null(geno)) sample(names(pg), n, TRUE, prob = pg) else rep(geno, n)
  data.frame(
    ID = seq_len(n), INF = 1, GENO = g,
    CYPM = sapply(g, function(x) cyp_mult(ppi, x)),
    CLRR = if (is.null(clr_r)) rbinom(n, 1, p_clr) else clr_r,
    MTZR = if (is.null(mtz_r)) rbinom(n, 1, p_mtz) else mtz_r,
    CAGA = rbinom(n, 1, if (region == "japan") 0.95 else 0.60),
    LMAXI = rnorm(n, 8, 0.5),
    SUS = exp(rnorm(n, 0, 0.45)),
    row.names = NULL)
}

## Eradication fraction: simulate treatment + 6 weeks, test at the end.
## ploss = fraction lost / non-adherent counted as failure (ITT/mITT); 0 = per protocol.
cgast_erad <- function(mod, pop, reg, days = 14, ploss = 0.05, detail = FALSE) {
  end <- (days + 42) * 24
  if (is.null(reg)) {
    out <- mrgsim_i(mod, pop, end = end, delta = end, output = "df")
  } else {
    out <- mrgsim_ei(mod, reg, pop, end = end, delta = end, output = "df",
                     carry_out = character(0))
  }
  last <- out[out$time == end, ]
  if (detail) return(merge(pop, last[, c("ID", "ERAD", "HPL")], by = "ID"))
  mean(last$ERAD) * (1 - ploss)
}

## ---------------------------------------------------------------------------
## Natural-history population: infected in childhood (age 5), then lifelong
## infection. KATRI lognormal (SD 0.5) x IL-1B high producer (30 %, x2 drive via
## IL1G) x cagA status. Returns the patient covariates.
## ---------------------------------------------------------------------------
cgast_nhpop <- function(n, region = "west", seed = 7, infected = TRUE) {
  set.seed(seed)
  data.frame(ID = seq_len(n), INF = as.numeric(infected),
             CAGA = rbinom(n, 1, if (region == "japan") 0.95 else 0.60),
             IL1G = ifelse(runif(n) < 0.30, 2, 1),
             KATRI = exp(rnorm(n, 0, 0.5)),
             LMAXI = 8, AGE0 = 5, ATR0 = 0, IM0 = 0)
}

## Simulate natural history from AGE0 for `years`, output every `step` years.
cgast_history <- function(mod, pop, years, step = 1) {
  mrgsim_i(mod, pop, end = years * 8766, delta = step * 8766, output = "df")
}

## Take a snapshot at age `age` from a history and return idata to restart there
## (fast states re-equilibrate within weeks; slow states carried over).
cgast_restart <- function(hist, pop, age) {
  s <- hist[abs(hist$AGEY - age) < 1e-6, c("ID", "ATR", "IM")]
  p <- merge(pop, s, by = "ID")
  p$ATR0 <- p$ATR; p$IM0 <- p$IM; p$AGE0 <- age
  p[, setdiff(names(p), c("ATR", "IM"))]
}

## ---------------------------------------------------------------------------
## Named scenarios (single typical patient, West, CYP2C19 EM, cagA+)
## ---------------------------------------------------------------------------
cgast_scenarios <- list(
  "1. Untreated natural history"     = NULL,
  "2. PPI monotherapy (OME 20 bid, 8 wk)" = list(reg = quote(regimen(ppi = "omeprazole", days = 56)), days = 56),
  "3. Standard triple (OME+AMX+CLR, 14 d)" =
    list(reg = quote(regimen(ppi = "omeprazole", amx = c(1000, 2), clr = c(500, 2), days = 14)), days = 14),
  "4. Bismuth quadruple (OME+BIS+MTZ+TET, 10 d)" =
    list(reg = quote(regimen(ppi = "omeprazole", bis = c(420, 4), mtz = c(375, 4), tet = c(375, 4), days = 10)), days = 10),
  "5. Concomitant (OME+AMX+CLR+MTZ, 14 d)" =
    list(reg = quote(regimen(ppi = "omeprazole", amx = c(1000, 2), clr = c(500, 2), mtz = c(500, 2), days = 14)), days = 14),
  "6. Vonoprazan triple (VPZ+AMX+CLR, 14 d)" =
    list(reg = quote(regimen(vpz = c(20, 2), amx = c(1000, 2), clr = c(500, 2), days = 14)), days = 14),
  "7. Vonoprazan dual (VPZ 20 bid + AMX 1 g tid, 14 d)" =
    list(reg = quote(regimen(vpz = c(20, 2), amx = c(1000, 3), days = 14)), days = 14)
)

if (sys.nframe() == 0) {
  mod <- cgast_model()
  pop <- cgast_vpop(300, "west")
  for (nm in names(cgast_scenarios)) {
    s <- cgast_scenarios[[nm]]
    if (is.null(s)) { cat(sprintf("%-55s eradication  0.0 %%\n", nm)); next }
    e <- cgast_erad(mod, pop, eval(s$reg), days = s$days, ploss = 0)
    cat(sprintf("%-55s eradication %5.1f %% (per protocol, West, CLR-R 18 %%, MTZ-R 35 %%)\n", nm, 100 * e))
  }
}
