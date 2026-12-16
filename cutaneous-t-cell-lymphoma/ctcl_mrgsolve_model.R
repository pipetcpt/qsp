## =============================================================================
##  ctcl_mrgsolve_model.R  —  v2 (validated rebuild, 2026-12-16)
##  Cutaneous T-cell lymphoma — mycosis fungoides (MF) and Sézary syndrome (SS)
##  Quantitative Systems Pharmacology model for mrgsolve
##
##  66 ODE states.  Time unit = DAYS throughout (PK and PD).
##
##  Run:  Rscript ctcl_mrgsolve_model.R            (scenario summary)
##        Rscript ctcl_validation_check.R          (all validation checks)
##
##  ---------------------------------------------------------------------------
##  STRUCTURE (kept from v1, equations rebuilt)
##  ---------------------------------------------------------------------------
##  (1) ONE CLONE, THREE COMPARTMENTS.  MF and SS share every equation.  They
##      differ only in two residency covariates: CD69 (skin retention, S1PR1
##      internalisation) and CCR7 (central-memory recirculation).  MF = CD69
##      0.85 / CCR7 0.10; SS = CD69 0.20 / CCR7 0.85.  The blood burden is
##      computed from them, not declared.
##  (2) KILL AND SURVEILLANCE ARE SEPARATE STATES.  Clone pools (NSK, NSKR,
##      NTR, NBL, NBLR, NLN, NVS) carry the response rate; the host CD8 / NK /
##      Treg / DC states carry durability.
##  (3) A STABLE SET POINT PLUS SLOW CLONAL EVOLUTION.  With KEVO = 0 every
##      stage is an exact, stable fixed point of all 66 states (checked to a
##      relative drift < 1e-6 per year).  Natural progression comes from one
##      slow state, EVO (clonal fitness), that expands the niche capacity at a
##      rate proportional to the clone burden.  Treatment perturbs the set
##      point; after treatment the clone regrows toward it, which is what sets
##      time to next treatment.
##  (4) DRUG-RESISTANT SUBCLONES ARE NEUTRAL WITHOUT DRUG.  Sensitive and
##      resistant cells share growth and trafficking, so any resistant
##      fraction FRES is a fixed point; drug pressure selects and converts.
##
##  ---------------------------------------------------------------------------
##  WHAT CHANGED FROM v1 (see ctcl_validation_report.md)
##  ---------------------------------------------------------------------------
##  * v1 never ran: `mrgsolve::cmt()` does not exist.
##  * v1 had no steady state (its "deficit = 0" patient drifted 50%/year), the
##    cumulative hazard states carried 1,200 days of pre-equilibration and the
##    visceral clone grew exponentially (cumulative hazard 1e17, stage IA 10-y
##    survival 0%).
##  * MMAE Cmax was 0.35 ng/mL at day 13 (observed ~5 ng/mL at day 1-3);
##    interferon was dosed in an undefined "MU x 5" unit; romidepsin was a bolus.
##  * Stage IVA1 Sézary had 959 cells/uL (B1, not B2).
##  * v1's response predictions missed (vorinostat in SS -92% mSWAT; TSEB -26%;
##    interferon 0%; methotrexate 1%; antibiotics no effect) and its claimed
##    fitted mogamulizumab blood ORR was not reproduced.
##
##  ---------------------------------------------------------------------------
##  CALIBRATION — fitted vs predicted (all reproduced by ctcl_validation_check.R)
##  ---------------------------------------------------------------------------
##  Each drug potency was fitted to ONE published response rate in a virtual
##  population (VP) scored by the Olsen 2011 conjunction:
##      EVOR    vorinostat     MAVORIC vorinostat skin ORR           16%
##      KADCC   mogamulizumab  MAVORIC mogamulizumab blood ORR       68%
##      KBVKILL brentuximab    ALCANZA ORR4 (CD30 >= 10%)           56%
##      EROM    romidepsin     Whittaker 2010 global ORR             34%
##      EBEX    bexarotene     Duvic 2001 (advanced) ORR             45%
##      EIFNK   interferon     Olsen 2003 review, ORR (early stage)  ~50%
##      ETSEBK  TSEB 12 Gy     Hoppe 2015 skin ORR                   88%
##      EUVB    nbUVB          early-stage CR+PR                     ~75%
##      EMTX    methotrexate   Zackheim 2003 ORR                     33%
##      EGEM    gemcitabine    Duvic 2006 ORR                        ~68%
##      KMARP   mog rash       MAVORIC drug-eruption incidence       24%
##      chlormethine / ECP exposure amplitudes (arbitrary units):
##              Lessin 2013 mSWAT ORR 47%; Scarisbrick 2008 SS ORR ~55%
##      KTRMOG  Treg-mediated CD8 release by mogamulizumab: fitted to the
##              MAVORIC skin ORR, but the fit ran to its floor (0.01) - the
##              skin ORR stays above target with no Treg effect at all (see
##              ctcl_validation_report.md, recorded miss).
##  HELD-OUT predictions (not fitted): MAVORIC mogamulizumab skin ORR, global
##  ORR for both arms, MF-vs-SS ORR split, PFS medians; ALCANZA physician's
##  choice arm; BV response in CD30 < 10%; mogamulizumab rash incidence; TSEB
##  durability; natural history (Agar 2010 5-y OS/DSS by stage); PK checks.
##  Natural history: KEVO and HDIS fitted to Agar 2010 IB and IIB 5-y DSS.
##
##  DISCLAIMER.  Educational / research model.  Not validated for clinical or
##  regulatory use.
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

ctcl_code <- '
$PROB
# Cutaneous T-cell lymphoma (MF / Sezary syndrome) QSP model, v2
# One clone in three compartments; kill and surveillance as separate states.
# Time unit: day.

$PARAM @annotated
// ------------------------------------------------ PK: mogamulizumab (Mukai 2020)
VM1    : 3.6    : Mogamulizumab central volume (L)
VM2    : 3.1    : Mogamulizumab peripheral volume (L)
QM     : 0.42   : Mogamulizumab intercompartmental clearance (L/day)
CLM    : 0.30   : Mogamulizumab clearance (L/day); terminal t1/2 ~17-18 d
KDMOG  : 0.02   : Mogamulizumab K50 for CCR4 occupancy (ug/mL)
HBMOG  : 0.40     : Maximum blockade of CCR4-dependent skin homing by mogamulizumab
// --------------------------------- PK: brentuximab vedotin + MMAE (Suri 2018)
VB1    : 4.3    : ADC central volume (L)
VB2    : 3.9    : ADC peripheral volume (L)
QB     : 0.75   : ADC intercompartmental clearance (L/day)
CLB    : 1.56   : ADC total clearance (L/day)
FMMAE  : 0.0188 : mg MMAE per mg ADC (DAR 4, MW 718 / 153000)
FRMM   : 0.55   : Fraction of ADC clearance that liberates free MMAE
VMM    : 60.0   : MMAE apparent volume (L)
CLMM   : 51.0   : MMAE clearance (L/day); formation-rate-limited profile
KDBV   : 0.30   : ADC binding K50 (ug/mL)
// -------------------------------------------------- PK: alemtuzumab (low-dose SC)
VA     : 13.5   : Alemtuzumab volume (L)
CLAL   : 1.56   : Alemtuzumab clearance (L/day); t1/2 ~6 d
KDALEM : 0.05   : Alemtuzumab occupancy K50 (ug/mL)
// -------------------------------------------------------- PK: small molecules
VR     : 36.0   : Romidepsin volume (L) (Woo 2009)
CLR    : 400.   : Romidepsin clearance (L/day); AUC ~1.5 ug.h/mL at 14 mg/m2
KAV    : 36.0   : Vorinostat absorption rate (1/day) (Kelly 2005)
FV     : 0.43   : Vorinostat bioavailability
VV     : 310.   : Vorinostat volume (L)
CLV    : 2600.  : Vorinostat clearance (L/day); CL/F ~250 L/h
KAX    : 24.0   : Bexarotene absorption rate (1/day)
FX     : 0.60   : Bexarotene bioavailability (assumed)
VX     : 200.   : Bexarotene volume (L) (assumed)
CLX    : 475.   : Bexarotene clearance (L/day) (assumed; t1/2 ~7 h)
KAI    : 3.0    : Interferon alfa SC absorption rate (1/day)
VI     : 30.0   : Interferon volume (L)
CLI    : 216.   : Interferon clearance (L/day); t1/2 ~2.3 h
KAT    : 24.0   : Methotrexate absorption rate (1/day)
FT     : 0.70   : Methotrexate bioavailability
VT     : 35.0   : Methotrexate volume (L)
CLT    : 83.0   : Methotrexate clearance (L/day)
KE0T   : 0.15   : Methotrexate polyglutamate (effect-site) equilibration (1/day)
VG     : 50.0   : Gemcitabine dFdCTP surrogate volume (L)
CLG    : 23.0   : Gemcitabine surrogate clearance (L/day)
KSDT   : 0.35   : Skin-directed exposure decay (1/day)
KTSEB  : 0.10   : TSEB sublethal-damage decay (1/day)
KSTER  : 1.2    : Corticosteroid exposure decay (1/day)
KABX   : 0.8    : Antibiotic exposure decay (1/day)
KECP   : 0.12   : ECP signal decay (1/day)
// ------------------------------- structural constants that were NOT fitted
ABCSK  : 0.157  : Antibody biodistribution coefficient, skin (Shah & Betts 2013)
ABCLN  : 0.085  : Antibody biodistribution coefficient, lymph node
NKRSK  : 0.12   : NK density in lesional skin relative to blood
// ---------------------------------------------------------- clone kinetics
GSK    : 0.030  : Skin clone gross proliferation (1/day)
GBL    : 0.012  : Blood clone gross proliferation (1/day)
GLN    : 0.004  : Node clone gross proliferation (1/day)
GVS    : 0.020  : Visceral clone gross proliferation (1/day)
GTR    : 0.012  : Transformed subclone gross proliferation (1/day)
FTRC   : 0.50   : Transformed-subclone niche (tumour nodules) as a fraction of the skin niche
KSK    : 20.0   : Skin niche carrying capacity (1e9 cells)
KBL    : 300.0  : Blood carrying capacity (1e9 cells)
KLNC   : 8.0    : Node carrying capacity (1e9 cells)
KVSC   : 5.0    : Visceral carrying capacity (1e9 cells)
KHOME  : 0.25   : Blood-to-skin homing rate constant (1/day); blood residence of days
KEGR   : 0.27   : Skin-to-blood egress rate constant (1/day)
KNODE  : 0.002  : Blood-to-node rate (1/day)
KNOUT  : 0.006  : Node-to-blood rate (1/day)
KVIS   : 0.0010 : Node-to-viscera rate (1/day)
KTRANS : 2.0e-5 : Large-cell transformation rate (1/day)
CLADH  : 0.90   : CLA-dependent adhesion efficiency
RESK   : 0.12   : Residual cell-intrinsic drug kill on the resistant subclone
RESI   : 1.00   : CTL kill on the resistant subclone (drug resistance does not protect from CTL; keeps the untreated state neutral)
RESE   : 0.85   : Residual ADCC kill on the resistant subclone
KCONV  : 0.030  : Drug-pressure-driven conversion to resistance (per unit kill)
// ------------------------------------------------- clonal evolution (progression)
KEVO   : 0.000316: Clonal fitness gain rate at high burden (1/day)
KEVO50 : 4.0    : Clone burden at half-maximal evolution rate (1e9 cells)
EVOMAX : 6.0    : Maximum niche expansion factor
// ------------------------------------------------------ immune surveillance
KIMM   : 0.025  : Skin CTL kill rate constant (1/day)
KIMB   : 0.008  : Blood CTL kill rate constant (1/day)
KIMTR  : 1.20   : Surveillance sensitivity of the transformed subclone
KIMESC : 0.04   : Th2-driven loss of surveillance efficiency
KDE8   : 0.030  : CD8 effector turnover (1/day)
KTREG50: 1.4    : Treg suppression K50
KIL1050: 2.2    : IL-10 suppression K50
KDC    : 0.085  : DC activation turnover (1/day)
KDCAG  : 0.80   : Antigen-driven DC priming gain
KDCAGK : 6.0    : Antigen load at half-maximal DC priming (1e9 cells)
KECPD  : 0.90   : ECP gain on DC activation
KIFNDC : 1.10   : Interferon gain on DC activation
KDCSDT : 0.35   : Phototherapy gain on DC activation (immunogenic cell death)
KNK    : 0.25   : NK production (1/day)
KNKD   : 0.25   : NK turnover (1/day)
KTREGP : 0.030  : Treg production (1/day)
KTREGD : 0.030  : Treg turnover (1/day)
KTRMOG : 0.01       : Treg depletion by mogamulizumab relative to clone ADCC (CCR4-high Tregs) [fitted]
// -------------------------------------------------------------- drug effect
KADCC  : 0.0701   : Maximum ADCC kill rate at full occupancy (1/day) [fitted]
KADCA  : 0.200  : Maximum alemtuzumab kill rate (1/day)
ETSAT  : 3.0    : Effector-to-target saturation constant
KINT   : 0.55   : ADC internalisation efficiency
KBVKILL: 0.624     : ADC payload kill rate constant (1/day) [fitted]
KBYST  : 0.010  : MMAE bystander kill rate constant (1/day)
KMMAE50: 0.0020 : MMAE K50 (ug/mL)
EROM   : 0.27      : Romidepsin maximum kill rate (1/day) [fitted]
CROM50 : 0.050  : Romidepsin K50 (ug/mL)
EVOR   : 0.0185    : Vorinostat maximum kill rate (1/day) [fitted]
CVOR50 : 0.040  : Vorinostat K50 (ug/mL)
EBEX   : 0.0213   : Bexarotene maximum kill rate (1/day) [fitted]
CBEX50 : 0.300  : Bexarotene K50 (ug/mL)
EMTX   : 0.0409   : Methotrexate maximum kill rate (1/day) [fitted]
CMTX50 : 0.010  : Methotrexate effect-site K50 (ug/mL)
EGEM   : 0.149     : Gemcitabine maximum kill rate (1/day) [fitted]
CGEM50 : 8.0    : Gemcitabine surrogate K50 (ug/mL)
ESTER  : 0.065  : Topical corticosteroid maximum kill rate (1/day)
ISTER  : 0.60   : Corticosteroid immunosuppression factor
EUVB   : 0.022    : Skin-directed maximum kill rate (1/day) [fitted]
ETSEBK : 0.0885   : TSEB kill rate per unit damage (1/day per Gy) [fitted]
DEPTHP : 0.45   : Skin-directed penetration into plaque
DEPTHT : 0.12   : Skin-directed penetration into tumour
EIFNK  : 0.001     : Interferon direct kill (1/day) [fitted]
CIFN50 : 0.010  : Interferon K50 (MU/L = 1000 IU/mL)
EIFNTH2: 0.55   : Interferon Th2 suppression
EECP   : 0.030  : ECP direct apoptotic kill of circulating clone (1/day)
KCD30I : 0.55   : HDAC-inhibitor induction of CD30
KCD30O : 0.10   : CD30 expression turnover (1/day)
KSELC  : 0.30   : CCR4 antigen-loss selection strength
KSELD  : 0.35   : CD30 antigen-loss selection strength
// ------------------------------------------------- cytokines and biomarkers
KTH2   : 0.16 : Th2 tone turnover (1/day)
TH2SK  : 1.20 : Skin burden gain on Th2
TH2BL  : 0.80 : Blood burden gain on Th2
TH2K   : 6.0  : Burden at half-maximal Th2 gain
KIL31  : 0.20 : IL-31 turnover (1/day)
I31SK  : 1.40 : Skin burden gain on IL-31
I31BL  : 1.30 : Blood burden gain on IL-31
I31K   : 5.0  : Burden at half-maximal IL-31 gain
KIL10  : 0.16 : IL-10 turnover (1/day)
I10SK  : 0.50 : Treg-dependent IL-10 gain
I10K   : 6.0  : Burden at half-maximal IL-10 gain
KIFNG  : 0.15 : IFN-gamma turnover (1/day)
KTARC  : 0.55 : Serum TARC turnover (1/day)
TARCB  : 250. : Serum TARC baseline (pg/mL)
TARCSK : 900. : Skin contribution to TARC (pg/mL)
TARCBL : 9000.: Blood contribution to TARC (pg/mL)
TARCK  : 8.0  : Burden at half-maximal TARC
KSIL   : 0.50 : Soluble IL-2R turnover (1/day)
SILB   : 450. : sIL-2R baseline (U/mL)
SILSK  : 1400.: Skin contribution to sIL-2R
SILBL  : 1800.: Blood contribution to sIL-2R
SILK   : 8.0  : Burden at half-maximal sIL-2R
KLDH   : 0.40 : LDH turnover (1/day)
LDHB   : 180. : LDH baseline (U/L)
LDHSL  : 42.  : LDH slope per 10e9 cells
// ------------------------------------------------------- lesion morphology
ASCALE : 6.0  : Clone burden scaling for involved body-surface area
TAUPAT : 8.0  : Patch area time constant (day)
TAUPLQ : 25.0 : Plaque area time constant (day)
TAUTUM : 12.0 : Tumour area time constant (day)
ERYK   : 2.6  : Blood burden at half-maximal erythroderma
ERYF   : 62.0 : Maximum erythroderma area contribution (percent BSA)
// -------------------------------------------- barrier, S. aureus, pruritus
KBARR  : 0.10 : Barrier repair rate (1/day)
KBDAM  : 0.05 : Barrier damage per unit lesion (1/day)
KSAP   : 0.40 : S. aureus colonisation rate (1/day)
KSAD   : 0.42 : S. aureus clearance (1/day)
KSAG   : 0.30 : Superantigen production (1/day)
KSAGD  : 0.55 : Superantigen clearance (1/day)
ESAG   : 0.60 : Maximum superantigen boost to clone proliferation
SAG50  : 0.5  : Superantigen half-effect
EABX   : 6.0  : Antibiotic fold-increase of S. aureus clearance
KPR    : 0.16 : Pruritus turnover (1/day)
KITCH50: 2.6  : Itch drive at half-maximal NRS
KSENS  : 0.010: Central sensitisation gain (1/day)
KSENSD : 0.010: Central sensitisation decay (1/day)
PRMAX  : 10.0 : Maximum pruritus NRS
// --------------------------------------------------- haematology, toxicity
KTR    : 0.55 : Myeloid transit rate (1/day)
GAMMA  : 0.16 : Myeloid feedback exponent
CIRC0  : 4.0  : Baseline ANC (10^9/L)
PLT0   : 250. : Baseline platelets (10^9/L)
KPLT   : 0.10 : Platelet turnover (1/day)
KPN    : 0.005 : Neuropathy accumulation per ng/mL MMAE (1/day)
KPND   : 0.006: Neuropathy resolution (1/day)
KTSH   : 0.25 : TSH turnover (1/day)
KFT4   : 0.09 : Free T4 turnover (1/day)
ETSH   : 0.90 : Maximum bexarotene TSH suppression
CTSH50 : 0.20 : Bexarotene K50 for endocrine effects (ug/mL)
KTG    : 0.05 : Triglyceride turnover (1/day)
TG0    : 130. : Baseline triglycerides (mg/dL)
ETG    : 3.2  : Maximum bexarotene triglyceride rise (fold)
KMARP  : 0.00289 : Mogamulizumab-associated rash formation (1/day) [fitted]
KMARD  : 0.020: Mogamulizumab-associated rash resolution (1/day)
KCD4   : 0.11 : CD4 reconstitution (1/day)
CD40   : 800. : Baseline normal CD4 count (cells/uL)
HDIS   : 3.69e-5: Disease-specific hazard per unit weighted burden (1/day) [fitted]
HD50   : 20.0   : Weighted burden at which the disease hazard is half-saturated (1e9 cells) [fitted]
HINF   : 1.5e-5 : Infection hazard scaling (1/day)
HBASE  : 2.7e-5 : Background (age ~60 y) hazard (1/day)
// ------------------------------------------------------------- covariates
CD69   : 0.85 : Clone CD69 positivity (residency; MF high, SS low)
CCR7   : 0.10 : Clone CCR7 positivity (recirculation; SS high)
CLA    : 0.90 : Clone CLA positivity (skin homing)
CCR4   : 0.85 : Clone CCR4 positivity at baseline
CD30   : 0.10 : Clone CD30 expression at baseline
IMMF   : 1.00 : Immune fitness multiplier
IRESP  : 1.00 : Responsiveness to immune therapy (IFN / ECP / phototherapy DC gain)
NKF    : 1.00 : NK density multiplier
GTRF   : 1.00 : Transformed-subclone proliferation multiplier
SENSF  : 1.00 : Clone-intrinsic sensitivity to direct drug kill
KSKF   : 1.00 : Skin niche capacity multiplier (stage)
KBLF   : 1.00 : Blood capacity multiplier (stage)
KLNF   : 1.00 : Node capacity multiplier (stage)
KVISF  : 1.00 : Visceral seeding multiplier (stage)
GLNF   : 1.00 : Nodal clone proliferation multiplier (stage)
CLF    : 1.00 : Antibody clearance multiplier
CLAMP  : 0    : If 1, hold the clone fixed (host equilibration)

$INIT @annotated
MOG1  : 0 : Mogamulizumab central (mg)
MOG2  : 0 : Mogamulizumab peripheral (mg)
BV1   : 0 : Brentuximab vedotin ADC central (mg)
BV2   : 0 : Brentuximab vedotin ADC peripheral (mg)
MMAE1 : 0 : Free MMAE (mg)
ROM   : 0 : Romidepsin (mg)
VORD  : 0 : Vorinostat depot (mg)
VOR   : 0 : Vorinostat central (mg)
BEXD  : 0 : Bexarotene depot (mg)
BEX   : 0 : Bexarotene central (mg)
IFND  : 0 : Interferon SC depot (MU)
IFN   : 0 : Interferon central (MU)
MTXD  : 0 : Methotrexate depot (mg)
MTX   : 0 : Methotrexate central (mg)
MTXE  : 0 : Methotrexate effect site (ug/mL equivalent)
GEM   : 0 : Gemcitabine intracellular surrogate (mg)
ALEM  : 0 : Alemtuzumab central (mg)
SDT   : 0 : Skin-directed exposure (arbitrary)
TSEBC : 0 : Total skin electron beam damage (Gy-equivalent)
STER  : 0 : Topical corticosteroid exposure (arbitrary)
ABX   : 0 : Antibiotic exposure (arbitrary)
ECPD  : 0 : Photopheresis signal (arbitrary)
NSK   : 1.4 : Skin clone, drug sensitive (1e9 cells)
NSKR  : 0.2 : Skin clone, drug resistant (1e9 cells)
NTR   : 0 : Transformed subclone in skin (1e9 cells)
NBL   : 0.02 : Blood clone, drug sensitive (1e9 cells)
NBLR  : 0.003 : Blood clone, drug resistant (1e9 cells)
NLN   : 0.1 : Lymph-node clone (1e9 cells)
NVS   : 0 : Visceral clone (1e9 cells)
FCCR4 : 0.85 : Fraction of clone expressing CCR4
CD30E : 0.10 : Mean CD30 expression of the clone
EVO   : 1 : Clonal fitness / niche expansion factor
E8SK  : 1 : Clone-specific CD8 effector, skin (relative)
E8BL  : 1 : Clone-specific CD8 effector, blood (relative)
NKB   : 1 : NK cell pool, blood (relative)
TREG  : 1 : Regulatory T cells (relative)
DCA   : 1 : Activated dendritic cells (relative)
TH2   : 1 : Th2 cytokine tone (relative)
IL31  : 1 : IL-31 (relative)
IL10  : 1 : IL-10 (relative)
IFNG  : 1 : IFN-gamma (relative)
TARC  : 300 : Serum TARC / CCL17 (pg/mL)
SIL2R : 600 : Soluble IL-2 receptor (U/mL)
LDH   : 190 : Lactate dehydrogenase (U/L)
APAT  : 5 : Patch area (percent BSA)
APLQ  : 2 : Plaque area (percent BSA)
ATUM  : 0 : Tumour area (percent BSA)
BARR  : 1 : Skin barrier integrity (0-1)
SAUR  : 0.2 : S. aureus colonisation (relative)
SAG   : 0.1 : Superantigen (relative)
PRUR  : 2 : Pruritus NRS (0-10)
SENS  : 0.2 : Central itch sensitisation (relative)
PROL  : 4 : Myeloid proliferating pool (10^9/L)
TR1   : 4 : Myeloid transit 1 (10^9/L)
TR2   : 4 : Myeloid transit 2 (10^9/L)
TR3   : 4 : Myeloid transit 3 (10^9/L)
CIRC  : 4 : Absolute neutrophil count (10^9/L)
PLT   : 250 : Platelets (10^9/L)
PN    : 0 : Peripheral neuropathy grade (0-4)
TSH   : 1.8 : TSH (mIU/L)
FT4   : 1.2 : Free T4 (ng/dL)
TG    : 130 : Triglycerides (mg/dL)
MAR   : 0 : Mogamulizumab-associated rash grade (0-4)
CD4N  : 800 : Normal CD4 count (cells/uL)
HZI   : 0 : Cumulative infection hazard
HZD   : 0 : Cumulative disease-specific hazard

$ODE
// ============================================================ PK
double CMOG = MOG1 / VM1;                                   // ug/mL = mg/L
dxdt_MOG1 = -(CLM * CLF + QM) * CMOG + QM * MOG2 / VM2;
dxdt_MOG2 =  QM * CMOG - QM * MOG2 / VM2;

double CBV = BV1 / VB1;
dxdt_BV1 = -(CLB + QB) * CBV + QB * BV2 / VB2;
dxdt_BV2 =  QB * CBV - QB * BV2 / VB2;
double CMM = MMAE1 / VMM;                                   // mg/L
dxdt_MMAE1 = FRMM * FMMAE * CLB * CBV - CLMM * CMM;

double CROM = ROM / VR;
dxdt_ROM = -CLR * CROM;

dxdt_VORD = -KAV * VORD;
double CVOR = VOR / VV;
dxdt_VOR  = FV * KAV * VORD - CLV * CVOR;

dxdt_BEXD = -KAX * BEXD;
double CBEX = BEX / VX;
dxdt_BEX  = FX * KAX * BEXD - CLX * CBEX;

dxdt_IFND = -KAI * IFND;
double CIFN = IFN / VI;                                     // MU/L
dxdt_IFN  = KAI * IFND - CLI * CIFN;

dxdt_MTXD = -KAT * MTXD;
double CMTX = MTX / VT;
dxdt_MTX  = FT * KAT * MTXD - CLT * CMTX;
dxdt_MTXE = KE0T * (CMTX - MTXE);

double CGEM = GEM / VG;
dxdt_GEM  = -CLG * CGEM;

double CALE = ALEM / VA;
dxdt_ALEM = -CLAL * CALE;

dxdt_SDT   = -KSDT * SDT;
dxdt_TSEBC = -KTSEB * TSEBC;
dxdt_STER  = -KSTER * STER;
dxdt_ABX   = -KABX * ABX;
dxdt_ECPD  = -KECP * ECPD;

// ================================= tissue exposure (the un-fitted asymmetry)
double CMOGSK = CMOG * ABCSK;
double CMOGLN = CMOG * ABCLN;
double CBVSK  = CBV  * ABCSK;
double CALESK = CALE * ABCSK;

// ============================================================ clone state
double NSKS = NSK + NSKR;
double NSKT = NSKS + NTR;
double NBLT = NBL + NBLR;
double fbr  = NBLT > 1e-12 ? NBLR / NBLT : 0.0;            // resistant share of blood
double evo  = EVO < EVOMAX ? EVO : EVOMAX;
double KSKC = KSK * KSKF * evo;
double KBLC = KBL * KBLF * evo;
double KLNE = KLNC * KLNF * evo;

double occM_bl = FCCR4 * CMOG   / (CMOG   + KDMOG);
double occM_sk = FCCR4 * CMOGSK / (CMOGSK + KDMOG);
double occM_ln = FCCR4 * CMOGLN / (CMOGLN + KDMOG);
double occA_bl = CALE   / (CALE   + KDALEM);
double occA_sk = CALESK / (CALESK + KDALEM);

// effector availability: blood is rich in NK, lesional skin is not
double NKs = NKB * NKRSK;
double etb = NKB / (NKB + ETSAT * NBLT / (NBLT + 1.0));
double ets = NKs / (NKs + ETSAT * NSKT / (NSKT + 4.0));

double ADCC_BL = KADCC * occM_bl * etb;
double ADCC_SK = KADCC * occM_sk * ets;
double ADCC_LN = KADCC * occM_ln * etb * 0.55;
double ALEM_BL = KADCA * occA_bl;
double ALEM_SK = KADCA * occA_sk * (0.25 + 0.75 * NKRSK);

// antibody-drug conjugate: effector-independent
double bindB = CD30E * CBV   / (CBV   + KDBV);
double bindS = CD30E * CBVSK / (CBVSK + KDBV);
double byst  = KBYST * CMM / (CMM + KMMAE50);
double BV_BL = KBVKILL * KINT * bindB + byst;
double BV_SK = KBVKILL * KINT * bindS + byst * 1.6;

// cell-intrinsic small molecules distribute freely: no compartment gap
double E_ROM = EROM * CROM / (CROM + CROM50);
double E_VOR = EVOR * CVOR / (CVOR + CVOR50);
double E_BEX = EBEX * CBEX / (CBEX + CBEX50);
double E_MTX = EMTX * MTXE / (MTXE + CMTX50);
double E_GEM = EGEM * CGEM / (CGEM + CGEM50);
double E_STE = ESTER * STER / (STER + 1.0);
double fIFN  = CIFN / (CIFN + CIFN50);
double E_IFN = EIFNK * fIFN;
double fECP  = ECPD / (ECPD + 1.0);
double fGEM  = CGEM / (CGEM + CGEM50);
double fMTX  = MTXE / (MTXE + CMTX50);
double fROM  = CROM / (CROM + CROM50);
double fBEX  = CBEX / (CBEX + CBEX50);

// skin-directed modalities are depth-limited
double atot_now = APAT + APLQ + ATUM + 1e-9;
double depth = (APAT + DEPTHP * APLQ + DEPTHT * ATUM) / atot_now;
double E_SDT = EUVB * SDT / (SDT + 1.0) * depth;
double E_TSE = ETSEBK * TSEBC;

// surveillance (per-cell CTL kill; no burden saturation, so no bistability)
double esc0 = TH2 > 1.0 ? TH2 - 1.0 : 0.0;
double esc  = 1.0 / (1.0 + KIMESC * esc0);
double IMM_SK = KIMM * E8SK * esc;
double IMM_BL = KIMB * E8BL * esc;

// Direct drug kill is scaled by the clone-intrinsic sensitivity SENSF;
// immune kill is a host property and is not.
double EFF_SK = SENSF * (ADCC_SK + ALEM_SK);
double EFF_BL = SENSF * (ADCC_BL + ALEM_BL);
double EFF_LN = SENSF * ADCC_LN;
double CYT_COM = E_ROM + E_VOR + E_BEX + E_MTX + E_GEM + E_STE + E_IFN;
double CYT_SK = SENSF * (BV_SK + CYT_COM + E_SDT + E_TSE);
double CYT_BL = SENSF * (BV_BL + CYT_COM + EECP * fECP);
double CYT_LN = SENSF * (BV_BL * 0.6 + CYT_COM);
double KILL_SK = EFF_SK + CYT_SK + IMM_SK;
double KILL_BL = EFF_BL + CYT_BL + IMM_BL;
double KILL_TR = (EFF_SK + CYT_SK + KIMTR * IMM_SK) * 0.85
               + SENSF * KBVKILL * KINT * bindS * 0.6;
double KILL_SKR = RESI * IMM_SK + RESE * EFF_SK + RESK * CYT_SK;
double KILL_BLR = RESI * IMM_BL + RESE * EFF_BL + RESK * CYT_BL;
double KILL_LN  = EFF_LN + CYT_LN + 0.5 * IMM_BL;
double KILL_LNR = RESE * EFF_LN + RESK * CYT_LN + RESI * 0.5 * IMM_BL;
double KLN_EFF  = (1.0 - fbr) * KILL_LN + fbr * KILL_LNR;

// resistance is selected by cell-intrinsic pressure, not by effector killing
double conv_sk = KCONV * CYT_SK * NSK;
double conv_bl = KCONV * CYT_BL * NBL;

// superantigen drive on proliferation
double sag = 1.0 + ESAG * SAG / (SAG + SAG50);

// trafficking: CCR4-dependent homing is normalised to the patient baseline
// expression, so CCR4 level changes drug targeting but not the untreated state
double homeblk = 1.0 - HBMOG * (CMOGSK / (CMOGSK + KDMOG));
double bexblk  = 1.0 - 0.35 * (CBEX / (CBEX + CBEX50));
double cap     = 1.0 - NSKT / KSKC; if (cap < 0) cap = 0;
double khome = KHOME * CLA * CLADH * (FCCR4 / CCR4) * homeblk * bexblk * cap;
double kegr  = KEGR * (1.0 - CD69) * (0.2 + 0.8 * CCR7);
double capB  = 1.0 - NBLT / KBLC;
double capN  = 1.0 - NLN / KLNE;
double capV  = 1.0 - NVS / KVSC;

double e8def = 1.0 - E8SK / (IMMF + 1e-9); if (e8def < 0) e8def = 0;
double ktr   = KTRANS * sag * (1.0 + 3.0 * e8def);
double nlnret = KNOUT * NLN;

dxdt_NSK  = CLAMP > 0.5 ? 0.0 :
            GSK * sag * NSK * (1.0 - NSKT / KSKC) + khome * NBL
            - kegr * NSK - KILL_SK * NSK - ktr * NSK - conv_sk;
dxdt_NSKR = CLAMP > 0.5 ? 0.0 :
            GSK * sag * NSKR * (1.0 - NSKT / KSKC) + khome * NBLR
            - kegr * NSKR - KILL_SKR * NSKR - ktr * NSKR + conv_sk;
dxdt_NTR  = CLAMP > 0.5 ? 0.0 :
            GTR * GTRF * NTR * (1.0 - NTR / (FTRC * KSKC)) + ktr * NSKS - KILL_TR * NTR;
dxdt_NBL  = CLAMP > 0.5 ? 0.0 :
            GBL * NBL * capB + kegr * NSK - khome * NBL
            - KNODE * NBL + (1.0 - fbr) * nlnret - KILL_BL * NBL - conv_bl;
dxdt_NBLR = CLAMP > 0.5 ? 0.0 :
            GBL * NBLR * capB + kegr * NSKR - khome * NBLR
            - KNODE * NBLR + fbr * nlnret - KILL_BLR * NBLR + conv_bl;
dxdt_NLN  = CLAMP > 0.5 ? 0.0 :
            GLN * GLNF * NLN * capN + KNODE * NBLT - nlnret
            - KVIS * KVISF * NLN - KLN_EFF * NLN;
dxdt_NVS  = CLAMP > 0.5 ? 0.0 :
            GVS * NVS * capV + KVIS * KVISF * NLN - KLN_EFF * NVS;

// antigen-loss selection (replicator dynamics)
double selC = KSELC * (ADCC_BL + ADCC_SK);
double selD = KSELD * (BV_BL + BV_SK) / 2.0;
dxdt_FCCR4 = CLAMP > 0.5 ? 0.0 : -selC * FCCR4 * (1.0 - FCCR4);
dxdt_CD30E = CLAMP > 0.5 ? 0.0 :
             KCD30I * (E_ROM + E_VOR) * (1.0 - CD30E)
             - KCD30O * (CD30E - CD30) - selD * CD30E * (1.0 - CD30E);

// clonal evolution: fitness accrues with the number of cell divisions
double CLONEB = NSKT + NBLT + NLN + NVS;
dxdt_EVO = (CLAMP > 0.5 || EVO >= EVOMAX) ? 0.0 : KEVO * EVO * CLONEB / (CLONEB + KEVO50);

// ==================================================== host immune arm
double supp0 = 1.0 / ((1.0 + 1.0 / KTREG50) * (1.0 + 1.0 / KIL1050));
double supp  = (1.0 / ((1.0 + TREG / KTREG50) * (1.0 + IL10 / KIL1050))) / supp0;
double dctar = 1.0 + KDCAG * NSKT / (NSKT + KDCAGK)
             + IRESP * (KECPD * fECP + KIFNDC * fIFN + KDCSDT * E_SDT / EUVB);
dxdt_DCA = KDC * (dctar - DCA);

// host toxicity uses fractional drug effect, so it does not move when a potency is refitted
double lymphotox = 0.13 * fGEM + 0.05 * fMTX + E_STE * ISTER + ALEM_BL * 1.1
                 + 0.03 * CD30E * CBV / (CBV + KDBV);
double suppr = pow(supp, IRESP);   // responsiveness to release of suppression
dxdt_E8SK = KDE8 * (DCA * suppr * IMMF - E8SK) - (lymphotox + E_TSE * 1.4) * E8SK;
dxdt_E8BL = KDE8 * (DCA * suppr * IMMF - E8BL) - lymphotox * E8BL;
dxdt_NKB  = KNK * (1.0 + 0.9 * fIFN) * NKF - KNKD * NKB
            - (0.13 * fGEM + ALEM_BL * 1.2) * NKB;
// Tregs are CCR4-high: mogamulizumab reaches them before it reaches the clone
dxdt_TREG = KTREGP * (0.6 + 0.4 * TH2) - KTREGD * TREG
            - (KTRMOG * KADCC * CMOG / (CMOG + KDMOG) * etb + ALEM_BL + 0.13 * fGEM) * TREG;

// ==================================================== cytokines, biomarkers
dxdt_TH2 = KTH2 * ((1.0 + TH2SK * NSKT / (NSKT + TH2K) + TH2BL * NBLT / (NBLT + TH2K))
                   / (1.0 + EIFNTH2 * fIFN + 0.05 * fBEX + 1.6 * E_STE)
                   - TH2);
dxdt_IL31 = KIL31 * ((1.0 + I31SK * NSKT / (NSKT + I31K) + I31BL * NBLT / (NBLT + I31K))
                     * (0.6 + 0.4 * TH2) - IL31);
dxdt_IL10 = KIL10 * (1.0 + I10SK * TREG * NSKT / (NSKT + I10K) - IL10);
dxdt_IFNG = KIFNG * (0.4 + 0.6 * E8SK + 1.2 * fIFN - IFNG);
dxdt_TARC = KTARC * ((TARCB + TARCSK * NSKT / (NSKT + TARCK)
                      + TARCBL * NBLT / (NBLT + TARCK)) * (0.5 + 0.5 * TH2) - TARC);
dxdt_SIL2R = KSIL * (SILB + SILSK * NSKT / (NSKT + SILK)
                     + SILBL * NBLT / (NBLT + SILK) - SIL2R);
dxdt_LDH  = KLDH * (LDHB + LDHSL * (NSKT + NBLT + NLN + 4.0 * NVS) / 10.0 - LDH);

// ==================================================== lesion morphology
double ery = ERYF * (NBLT / (NBLT + ERYK)) * (1.0 - CD69);
double atot = 100.0 * (1.0 - exp(-NSKT / ASCALE)) + ery;
if (atot > 100.0) atot = 100.0;
double ftr  = NTR / (NSKT + 1e-9);
double dens = NSKT / (KSK * KSKF);
double fT = ftr + (1.0 - ftr) * pow(dens, 8.0) / (pow(dens, 8.0) + pow(0.65, 8.0));
double fP = (1.0 - fT) * dens / (dens + 0.30);
double fA = 1.0 - fT - fP; if (fA < 0) fA = 0;
dxdt_APAT = (atot * fA - APAT) / TAUPAT;
dxdt_APLQ = (atot * fP - APLQ) / TAUPLQ;
dxdt_ATUM = (atot * fT - ATUM) / TAUTUM;

// ==================================================== barrier, staph, itch
double lesion = (APAT + 2.0 * APLQ + 4.0 * ATUM) / 100.0;
dxdt_BARR = KBARR * (1.0 - BARR) - KBDAM * lesion * BARR - 0.05 * PRUR / 10.0 * BARR;
dxdt_SAUR = KSAP * (1.0 - BARR) * (1.0 + 0.5 * TH2)
            - KSAD * SAUR * (1.0 + EABX * ABX / (ABX + 0.5));
dxdt_SAG  = KSAG * SAUR - KSAGD * SAG;
double itch_in = 1.6 * (IL31 - 1.0) + 0.5 * (TH2 - 1.0) + 2.5 * (1.0 - BARR) + 0.6 * SAG;
if (itch_in < 0) itch_in = 0;
double itch_t = PRMAX * itch_in * (1.0 + SENS) / (itch_in * (1.0 + SENS) + KITCH50);
dxdt_PRUR = KPR * (itch_t - PRUR);
dxdt_SENS = KSENS * PRUR / PRMAX - KSENSD * SENS;

// ==================================================== haematology, toxicity
double myelo = 0.16 * fGEM + 0.30 * CMM / (CMM + KMMAE50) + 0.03 * fMTX
             + 0.12 * fROM + 0.20 * ALEM_BL;
if (myelo > 0.95) myelo = 0.95;
double circ_safe = CIRC > 0.05 ? CIRC : 0.05;
double fb = pow(CIRC0 / circ_safe, GAMMA); if (fb > 4.0) fb = 4.0;
dxdt_PROL = KTR * PROL * (1.0 - myelo) * fb - KTR * PROL;
dxdt_TR1  = KTR * (PROL - TR1);
dxdt_TR2  = KTR * (TR1 - TR2);
dxdt_TR3  = KTR * (TR2 - TR3);
dxdt_CIRC = KTR * (TR3 - CIRC);
dxdt_PLT  = KPLT * (PLT0 * (1.0 - 0.9 * myelo) - PLT);
dxdt_PN   = KPN * CMM * 1000.0 * (4.0 - PN) - KPND * PN;
dxdt_TSH  = KTSH * (1.8 * (1.0 - ETSH * CBEX / (CBEX + CTSH50)) - TSH);
dxdt_FT4  = KFT4 * (0.55 + 0.36 * TSH - FT4);
dxdt_TG   = KTG * (TG0 * (1.0 + ETG * CBEX / (CBEX + CTSH50)) - TG);
// mogamulizumab-associated rash: an immune drug eruption in skin, scaled by the
// patient immune responsiveness (IRESP); incidence fitted to MAVORIC (24%)
dxdt_MAR  = KMARP * IRESP * IRESP * (4.0 - MAR) * CMOGSK / (CMOGSK + KDMOG) - KMARD * MAR;
dxdt_CD4N = KCD4 * (CD40 - CD4N)
            - (1.4 * ALEM_BL + 0.9 * ADCC_BL + 0.14 * fGEM + 0.5 * E_STE) * CD4N;

// ==================================================== hazards
double tum = NSKT + NBLT + NLN + 6.0 * NVS + 3.0 * NTR;
dxdt_HZD = HDIS * tum / (1.0 + tum / HD50) * (1.0 + 2.0 * fT);
double cd4_safe = CD4N > 40.0 ? CD4N : 40.0;
double neut_def = 1.0 - CIRC / CIRC0; if (neut_def < 0) neut_def = 0;
double infec = (1.0 - BARR) * (1.0 + SAUR) * (CD40 / cd4_safe) * (1.0 + 2.5 * neut_def)
             * (1.0 + NBLT);
dxdt_HZI = HINF * infec;

$TABLE
double MSWAT   = APAT + 2.0 * APLQ + 4.0 * ATUM;
double BSA     = APAT + APLQ + ATUM;
double SEZCT   = (NBL + NBLR) * 200.0;                 // Sezary cells per uL (5 L blood)
double BSCORE  = SEZCT >= 1000.0 ? 2.0 : (SEZCT >= 250.0 ? 1.0 : 0.0);
double NSCORE  = NLN >= 3.0 ? 3.0 : (NLN >= 1.2 ? 2.0 : (NLN >= 0.4 ? 1.0 : 0.0));
double MSCORE  = NVS >= 0.05 ? 1.0 : 0.0;
double TSKIN   = BSA >= 80.0 ? 4.0 : (ATUM > 0.5 ? 3.0 : (BSA >= 10.0 ? 2.0 : 1.0));
double CLONET  = NSK + NSKR + NTR + NBL + NBLR + NLN + NVS;
double CMOGP   = MOG1 / VM1;
double CMOGSKO = CMOGP * ABCSK;
double OCCSK   = FCCR4 * CMOGSKO / (CMOGSKO + KDMOG);
double OCCBL   = FCCR4 * CMOGP   / (CMOGP   + KDMOG);
double CBVP    = BV1 / VB1;
double CMMP    = MMAE1 / VMM * 1000.0;                  // ng/mL
double CROMP   = ROM / VR * 1000.0;                     // ng/mL
double CVORP   = VOR / VV * 1000.0;                     // ng/mL
double CBEXP   = BEX / VX;                              // ug/mL
double CIFNP   = IFN / VI * 1000.0;                     // IU/mL
double SURVSK  = E8SK;
double SURV    = exp(-(HZI + HZD + HBASE * TIME));
double DSS     = exp(-HZD);
double FT4LOW  = FT4 < 0.8 ? 1.0 : 0.0;
double ANCG34  = CIRC < 1.0 ? 1.0 : 0.0;

$CAPTURE MSWAT BSA SEZCT BSCORE NSCORE MSCORE TSKIN CLONET CMOGP CMOGSKO OCCSK OCCBL
$CAPTURE CBVP CMMP CROMP CVORP CBEXP CIFNP SURVSK SURV DSS FT4LOW ANCG34
'

ctcl_mod <- mcode_cache("ctcl_qsp_v2", ctcl_code, end = 730, delta = 1,
                        soloc = file.path(tempdir(), "ctcl_v2_so"))
ctcl_mod <- update(ctcl_mod, rtol = 1e-8, atol = 1e-10, maxsteps = 200000)

## =============================================================================
##  STAGES
##  A stage is a stable set point of the untreated model (KEVO = 0), defined by
##  niche-capacity multipliers and the residency phenotype.  The TNMB score is
##  read off the equilibrium and checked against the ISCL/EORTC definitions.
## =============================================================================
ctcl_stage_def <- function(stage) {
  ## kind = residency phenotype; CD69/CCR7 override it for erythrodermic MF.
  ## KSKF (niche size) and IMMF (immune fitness) were solved numerically so that
  ## the set point has the target skin burden and lesion density (see
  ## ctcl_calibrate_stages()); GLNF / KVISF / GTRF give nodal, visceral and
  ## large-cell disease.
  d <- CTCL_STAGE_TABLE[[stage]]
  if (is.null(d)) stop("unknown stage: ", stage)
  d
}
CTCL_STAGE_TABLE <- list(
  IA      = list(kind = "MF", KSKF = 0.05, IMMF = 0.9226, GLNF = 1, KVISF = 0, GTRF = 1),
  IB      = list(kind = "MF", KSKF = 0.1857, IMMF = 0.8945, GLNF = 1, KVISF = 0, GTRF = 1),
  IIA     = list(kind = "MF", KSKF = 0.2143, IMMF = 1.066, GLNF = 3, KVISF = 0, GTRF = 1),
  IIB     = list(kind = "MF", KSKF = 0.2016, IMMF = 0.5775, GLNF = 1, KVISF = 0, GTRF = 1),
  IIB_LCT = list(kind = "MF", KSKF = 0.2016, IMMF = 0.5775, GLNF = 1, KVISF = 0, GTRF = 3.5),
  IIIA    = list(kind = "MF", CD69 = 0.88, CCR7 = 0.12, KSKF = 1.429, IMMF = 0.9103, GLNF = 1, KVISF = 0, GTRF = 1),
  IIIB    = list(kind = "MF", CD69 = 0.65, CCR7 = 0.35, KSKF = 1.429, IMMF = 0.993, GLNF = 1, KVISF = 0, GTRF = 1),
  IVA1    = list(kind = "SS", KSKF = 0.875, IMMF = 1.071, GLNF = 0.5, KVISF = 0, GTRF = 1),
  IVA2    = list(kind = "SS", KSKF = 0.875, IMMF = 1.071, GLNF = 3.5, KVISF = 0, GTRF = 1),
  IVB     = list(kind = "SS", KSKF = 0.875, IMMF = 1.071, GLNF = 3.5, KVISF = 2, GTRF = 1))
CTCL_STAGE_PAR <- c("KSKF", "IMMF", "GLNF", "KVISF", "GTRF", "CD69", "CCR7")
.stage_par <- function(sd, kind) {
  ph <- ctcl_phenotype(kind)
  if (identical(kind, sd$kind)) ph <- utils::modifyList(ph, sd[intersect(c("CD69", "CCR7"), names(sd))])
  utils::modifyList(ph, sd[intersect(c("KSKF", "IMMF", "GLNF", "KVISF", "GTRF"), names(sd))])
}
CTCL_STAGES <- c("IA", "IB", "IIA", "IIB", "IIB_LCT", "IIIA", "IIIB", "IVA1", "IVA2", "IVB")

ctcl_phenotype <- function(kind = c("MF", "SS")) {
  kind <- match.arg(kind)
  if (kind == "MF") list(CD69 = 0.85, CCR7 = 0.10) else list(CD69 = 0.20, CCR7 = 0.85)
}

.last_state <- function(out, mod) {
  d  <- as.data.frame(out)
  cm <- names(mrgsolve::init(mod))
  stats::setNames(lapply(cm, function(k) as.numeric(d[[k]][nrow(d)])), cm)
}
.with_init <- function(mod, st) do.call(mrgsolve::init, c(list(mod), st))

## Baseline-neutral covariates: these change drug or immune-therapy response but
## not the untreated set point, so they can vary across a virtual population
## without re-equilibrating.
CTCL_NEUTRAL_COV <- c("SENSF", "CCR4", "CD30", "IRESP", "FRES", "CLF", "KEVO")

.eq_cache <- new.env()

## Equilibrate a stage: (1) host with the clone clamped, (2) free run to the
## stable set point with KEVO = 0.  Returns the state list.
ctcl_equilibrate <- function(stage = "IB", kind = NULL, cov = list(), mod = ctcl_mod,
                             years = 60) {
  sd   <- ctcl_stage_def(stage)
  kind <- kind %||% sd$kind
  base_cov <- cov[setdiff(names(cov), CTCL_NEUTRAL_COV)]
  key <- paste(stage, kind, paste(names(base_cov), unlist(base_cov), collapse = ","), sep = "|")
  if (!is.null(.eq_cache[[key]])) return(.eq_cache[[key]])
  par <- utils::modifyList(.stage_par(sd, kind), base_cov)
  m <- do.call(mrgsolve::param, c(list(mod), par, list(KEVO = 0)))
  o <- mrgsim(mrgsolve::param(m, CLAMP = 1), end = 400, delta = 400)
  st <- .last_state(o, m)
  o <- mrgsim(.with_init(mrgsolve::param(m, CLAMP = 0), st), end = 365 * years, delta = 365 * years)
  st <- .last_state(o, m)
  st$HZI <- 0; st$HZD <- 0; st$EVO <- 1
  .eq_cache[[key]] <- st
  st
}

## A patient = stage set point + covariates.  FRES splits the sensitive /
## resistant pools (a neutral direction of the fixed point).
ctcl_patient <- function(stage = "IB", kind = NULL, cov = list(), mod = ctcl_mod) {
  sd   <- ctcl_stage_def(stage)
  kind <- kind %||% sd$kind
  st   <- ctcl_equilibrate(stage, kind, cov, mod)
  fres <- cov$FRES %||% 0.12
  sk <- st$NSK + st$NSKR; bl <- st$NBL + st$NBLR
  st$NSK <- sk * (1 - fres); st$NSKR <- sk * fres
  st$NBL <- bl * (1 - fres); st$NBLR <- bl * fres
  pcov <- cov[setdiff(names(cov), "FRES")]
  if (!is.null(pcov$CCR4)) st$FCCR4 <- pcov$CCR4 else st$FCCR4 <- mrgsolve::param(mod)$CCR4
  if (!is.null(pcov$CD30)) st$CD30E <- pcov$CD30 else st$CD30E <- mrgsolve::param(mod)$CD30
  par <- utils::modifyList(.stage_par(sd, kind), pcov)
  m <- do.call(mrgsolve::param, c(list(mod), par))
  list(mod = .with_init(m, st), init = st, stage = stage, kind = kind)
}

## =============================================================================
##  REGIMENS  (amounts in mg unless stated; interferon in MU)
## =============================================================================
ev_mogamulizumab <- function(wt = 75, dur = 546, mgkg = 1) {
  a <- mgkg * wt
  n_q2w <- max(0, floor((dur - 28) / 14))
  c(ev(time = 0,  amt = a, cmt = "MOG1", ii = 7, addl = 3),
    ev(time = 28, amt = a, cmt = "MOG1", ii = 14, addl = n_q2w))
}
ev_brentuximab   <- function(wt = 75, ncyc = 16, t0 = 0)
  ev(time = t0, amt = 1.8 * min(wt, 100), cmt = "BV1", ii = 21, addl = ncyc - 1, rate = 1.8 * min(wt, 100) / (0.5 / 24))
ev_romidepsin    <- function(bsa = 1.85, ncyc = 12)
  Reduce(c, lapply(0:(ncyc - 1), function(k)
    ev(time = k * 28, amt = 14 * bsa, rate = 14 * bsa / (4 / 24), cmt = "ROM", ii = 7, addl = 2)))
ev_vorinostat    <- function(dur = 546, dose = 400)
  ev(amt = dose, cmt = "VORD", ii = 1, addl = dur - 1)
ev_bexarotene    <- function(bsa = 1.85, dur = 546, dose = 300) {
  a <- dose * bsa; ev(amt = a, cmt = "BEXD", ii = 1, addl = dur - 1)
}
ev_interferon    <- function(dur = 546, mu = 3)
  c(ev(amt = mu, cmt = "IFND", ii = 7, addl = floor((dur - 1) / 7)),
  ev(time = 2, amt = mu, cmt = "IFND", ii = 7, addl = floor((dur - 3) / 7)),
  ev(time = 4, amt = mu, cmt = "IFND", ii = 7, addl = floor((dur - 5) / 7)))
ev_methotrexate  <- function(dur = 546, dose = 25)
  ev(amt = dose, cmt = "MTXD", ii = 7, addl = floor(dur / 7) - 1)
ev_gemcitabine   <- function(bsa = 1.85, ncyc = 6)
  Reduce(c, lapply(0:(ncyc - 1), function(k)
    ev(time = k * 28, amt = 1000 * bsa, cmt = "GEM", ii = 7, addl = 2)))
ev_alemtuzumab   <- function(dur = 84, dose = 10)
  c(ev(amt = dose, cmt = "ALEM", ii = 7, addl = floor((dur - 1) / 7)),
  ev(time = 2, amt = dose, cmt = "ALEM", ii = 7, addl = floor((dur - 3) / 7)),
  ev(time = 4, amt = dose, cmt = "ALEM", ii = 7, addl = floor((dur - 5) / 7)))
ev_nbuvb         <- function(dur = 180)
  c(ev(amt = 1.4, cmt = "SDT", ii = 7, addl = floor((dur - 1) / 7)),
  ev(time = 2, amt = 1.4, cmt = "SDT", ii = 7, addl = floor((dur - 3) / 7)),
  ev(time = 4, amt = 1.4, cmt = "SDT", ii = 7, addl = floor((dur - 5) / 7)))
## chlormethine and ECP exposures are in arbitrary units; their amplitudes were
## fitted to Lessin 2013 (mSWAT ORR 47%) and Scarisbrick 2008 (ORR ~55% in SS)
ev_chlormethine  <- function(dur = 365, amt = 0.175)
  ev(amt = amt, rate = amt, cmt = "SDT", ii = 1, addl = dur - 1)
ev_tseb          <- function(total = 12, nfx = 12)
  ev(amt = total / nfx, cmt = "TSEBC", ii = 7 / 4, addl = nfx - 1)
ev_ecp           <- function(dur = 546, amt = 0.756)
  Reduce(c, lapply(seq(0, dur - 1, by = 28), function(t)
    ev(time = t, amt = amt, cmt = "ECPD", ii = 1, addl = 1)))
ev_steroid       <- function(dur = 180, amt = 1)
  ev(amt = amt, rate = amt, cmt = "STER", ii = 1, addl = dur - 1)
ev_antibiotic    <- function(t0 = 0, days = 10)
  ev(time = t0, amt = 1, rate = 1, cmt = "ABX", ii = 1, addl = days - 1)

## =============================================================================
##  SCENARIOS (24): therapy classes, trial arms and structural experiments
## =============================================================================
ctcl_scenarios <- function() list(
  "01 untreated stage IB MF (natural history)"         = list(stage = "IB",   ev = NULL, end = 1825),
  "02 stage IB MF - nbUVB tiw x 6 mo"                  = list(stage = "IB",   ev = ev_nbuvb(180)),
  "03 stage IB MF - chlormethine gel daily x 12 mo"    = list(stage = "IB",   ev = ev_chlormethine(365)),
  "04 stage IIB MF - low-dose TSEB 12 Gy"              = list(stage = "IIB",  ev = ev_tseb(12, 12)),
  "05 stage IIB MF - bexarotene 300 mg/m2"             = list(stage = "IIB",  ev = ev_bexarotene(1.85, 546)),
  "06 stage IB MF - interferon alfa 3 MU tiw"          = list(stage = "IB",   ev = ev_interferon(546)),
  "07 stage IIB MF - bexarotene + interferon"          = list(stage = "IIB",  ev = c(ev_bexarotene(1.85, 546), ev_interferon(546))),
  "08 stage IIB MF - vorinostat 400 mg qd"             = list(stage = "IIB",  ev = ev_vorinostat(546)),
  "09 stage IIB MF - romidepsin 14 mg/m2 d1,8,15 q28"  = list(stage = "IIB",  ev = ev_romidepsin(1.85, 12)),
  "10 stage IIB MF - mogamulizumab 1 mg/kg"            = list(stage = "IIB",  ev = ev_mogamulizumab(75, 546)),
  "11 Sezary IVA1 - mogamulizumab 1 mg/kg (MAVORIC)"   = list(stage = "IVA1", ev = ev_mogamulizumab(75, 546)),
  "12 Sezary IVA1 - vorinostat 400 mg qd (MAVORIC)"    = list(stage = "IVA1", ev = ev_vorinostat(546)),
  "13 Sezary IVA1 - ECP q4w + interferon"              = list(stage = "IVA1", ev = c(ev_ecp(546), ev_interferon(546))),
  "14 Sezary IVA1 - low-dose alemtuzumab SC x 12 wk"   = list(stage = "IVA1", ev = ev_alemtuzumab(84)),
  "15 CD30-high IIB - brentuximab vedotin x16"         = list(stage = "IIB",  cov = list(CD30 = 0.45), ev = ev_brentuximab(75, 16)),
  "16 CD30-low IIB - brentuximab vedotin x16"          = list(stage = "IIB",  cov = list(CD30 = 0.05), ev = ev_brentuximab(75, 16)),
  "17 CD30-low IIB - romidepsin x2 then BV"            = list(stage = "IIB",  cov = list(CD30 = 0.05),
                                                              ev = c(ev_romidepsin(1.85, 2), ev_brentuximab(75, 14, t0 = 56))),
  "18 stage IIB MF - gemcitabine x6"                   = list(stage = "IIB",  ev = ev_gemcitabine(1.85, 6)),
  "19 stage IIB MF - low-dose methotrexate 25 mg/wk"   = list(stage = "IIB",  ev = ev_methotrexate(546)),
  "20 transformed MF (LCT) - brentuximab vedotin"      = list(stage = "IIB_LCT", cov = list(CD30 = 0.60), ev = ev_brentuximab(75, 16), end = 547),
  "21 Sezary IVA1 - antibiotic course day 90-100"      = list(stage = "IVA1", ev = ev_antibiotic(90, 10), end = 365),
  "22 Sezary IVA1 - mogamulizumab + ECP"               = list(stage = "IVA1", ev = c(ev_mogamulizumab(75, 546), ev_ecp(546))),
  "23 IIB, CCR4-low clone - mogamulizumab"             = list(stage = "IIB",  cov = list(CCR4 = 0.25), ev = ev_mogamulizumab(75, 546)),
  "24 Sezary IVA1 - mogamulizumab 3 mg/kg"             = list(stage = "IVA1", ev = ev_mogamulizumab(75, 546, mgkg = 3))
)

`%||%` <- function(a, b) if (is.null(a)) b else a

ctcl_run <- function(sc, mod = ctcl_mod, delta = 1) {
  pt  <- ctcl_patient(sc$stage, sc$kind, sc$cov %||% list(), mod)
  end <- sc$end %||% 730
  out <- if (is.null(sc$ev)) mrgsim(pt$mod, end = end, delta = delta)
         else mrgsim(pt$mod, events = (sc$ev), end = end, delta = delta)
  as.data.frame(out)
}

ctcl_run_all <- function(scenarios = ctcl_scenarios()) {
  do.call(rbind, lapply(names(scenarios), function(nm) {
    x <- ctcl_run(scenarios[[nm]]); x$scenario <- nm; x
  }))
}

## =============================================================================
##  RESPONSE SCORING — Olsen 2011 (each compartment scored, global = worst)
##  Blood is scored only if the patient is B1/B2 at baseline (>= 250 /uL);
##  node only if N1-3 at baseline; otherwise the compartment does not limit
##  the global response unless it progresses.
## =============================================================================
score_compartment <- function(x, base, kind = c("skin", "blood", "node")) {
  kind <- match.arg(kind)
  if (kind == "skin")
    ifelse(x <= 0.5, "CR", ifelse(x <= 0.5 * base, "PR",
           ifelse(x >= 1.25 * base, "PD", "SD")))
  else if (kind == "blood") {
    if (base < 250) ifelse(x >= 1000, "PD", "NE")
    else ifelse(x < 250 & x <= 0.5 * base, "CR",
                ifelse(x <= 0.5 * base, "PR", ifelse(x >= 1.5 * base & x >= 1000, "PD", "SD")))
  } else {
    if (base < 0.40) ifelse(x >= 1.5 * max(base, 0.40), "PD", "NE")
    else ifelse(x <= 0.25 * base, "CR", ifelse(x <= 0.5 * base, "PR",
                ifelse(x >= 1.5 * base, "PD", "SD")))
  }
}

global_response <- function(skin, blood, node) {
  rank <- c(PD = 0, SD = 1, PR = 2, CR = 3, NE = 9)
  lab  <- c("PD", "SD", "PR", "CR")
  r <- pmin(rank[skin], rank[blood], rank[node])
  lab[r + 1]
}

## Endpoints from a daily trajectory.  Visits every 28 days; a response is
## confirmed when present at two consecutive visits (MAVORIC rule); ORR4 needs
## a response lasting >= 4 months (ALCANZA).
ctcl_endpoints <- function(x, visit = 28, horizon = NULL) {
  if (!is.null(horizon)) x <- x[x$time <= horizon, ]
  b_ms <- x$MSWAT[1]; b_sz <- x$SEZCT[1]; b_nd <- x$NLN[1]
  vt <- seq(visit, max(x$time), by = visit)
  ix <- match(vt, x$time)
  sk <- score_compartment(x$MSWAT[ix], b_ms, "skin")
  bl <- score_compartment(x$SEZCT[ix], b_sz, "blood")
  nd <- score_compartment(x$NLN[ix],   b_nd, "node")
  gl <- global_response(sk, bl, nd)
  conf <- function(cat) {
    r <- cat %in% c("CR", "PR")
    k <- which(r[-length(r)] & r[-1])
    if (!length(k)) NA_real_ else vt[k[1]]
  }
  run4 <- function(cat) {                       # response lasting >= 4 months
    r <- cat %in% c("CR", "PR"); n <- ceiling(120 / visit) + 1
    if (length(r) < n) return(FALSE)
    any(stats::filter(as.numeric(r), rep(1, n), sides = 1) >= n, na.rm = TRUE)
  }
  pd   <- gl == "PD"
  pfs  <- if (any(pd)) vt[which(pd)[1]] else NA_real_
  best <- c("PD", "SD", "PR", "CR")[max(match(gl, c("PD", "SD", "PR", "CR")))]
  nadir <- which.min(x$MSWAT)
  ttnt <- {   # time until the skin regrows to 75 % of baseline after its nadir
    after <- x$MSWAT[nadir:nrow(x)] >= 0.75 * b_ms
    if (x$MSWAT[nadir] > 0.75 * b_ms) 0
    else if (any(after)) x$time[nadir + which(after)[1] - 1] else NA_real_
  }
  data.frame(
    mSWAT_base = round(b_ms, 1), mSWAT_nadir = round(min(x$MSWAT), 1),
    best_skin_pct = round(100 * (1 - min(x$MSWAT) / b_ms), 1),
    Sezary_base = round(b_sz, 0), Sezary_nadir = round(min(x$SEZCT), 0),
    skin_resp = !is.na(conf(sk)), blood_resp = if (b_sz >= 250) !is.na(conf(bl)) else NA,
    global_resp = !is.na(conf(gl)), global_resp4 = run4(gl), best_global = best,
    global_response_day = conf(gl), PFS_day = pfs, TTNT_day = ttnt,
    NRS_base = round(x$PRUR[1], 1), NRS_nadir = round(min(x$PRUR), 1),
    TARC_base = round(x$TARC[1], 0), TARC_nadir = round(min(x$TARC), 0),
    surveillance_end = round(x$SURVSK[nrow(x)] / x$SURVSK[1], 2),
    ANC_nadir = round(min(x$CIRC), 2), PN_max = round(max(x$PN), 2),
    CD4_nadir = round(min(x$CD4N), 0), MAR_max = round(max(x$MAR), 2),
    row.names = NULL)
}

ctcl_summary <- function(all = ctcl_run_all()) {
  do.call(rbind, lapply(split(all, all$scenario), function(x) {
    cbind(scenario = x$scenario[1], ctcl_endpoints(x))
  }))
}

## =============================================================================
##  VIRTUAL POPULATION
##  Patients differ in baseline-neutral covariates (drug sensitivity, CCR4 and
##  CD30 expression, immune-therapy responsiveness, resistant fraction) and in
##  stage, drawn from the trial's stage mix.  Deterministic seed.
## =============================================================================
ctcl_vp <- function(n = 80, stages = c(IB = 0.15, IIB = 0.25, IIIB = 0.10, IVA1 = 0.40, IVA2 = 0.10),
                    seed = 2026, cd30_min = 0, refractory = FALSE) {
  set.seed(seed)
  st <- sample(names(stages), n, replace = TRUE, prob = stages)
  cd30 <- pmin(0.95, stats::rlnorm(n, log(0.12), 0.9))
  if (cd30_min > 0) cd30 <- pmin(0.95, cd30_min + stats::rlnorm(n, log(0.15), 0.8))
  data.frame(id = seq_len(n), stage = st,
             SENSF = stats::rlnorm(n, 0, 0.75),
             CCR4  = pmin(1, pmax(0.10, stats::rbeta(n, 6, 1.5))),
             CD30  = cd30,
             IRESP = stats::rlnorm(n, 0, 0.6),
             FRES  = pmin(0.6, stats::rbeta(n, 2, 12)),
             ## enrolment after failure of prior therapy: the clone sits below
             ## its set point and is regrowing (FPRE = fraction of set point)
             FPRE  = if (refractory) stats::runif(n, 0.55, 0.90) else 1,
             stringsAsFactors = FALSE)
}

ctcl_vp_run <- function(vp, evfun, end = 730, mod = ctcl_mod) {
  do.call(rbind, lapply(seq_len(nrow(vp)), function(i) {
    r  <- vp[i, ]
    pt <- ctcl_patient(r$stage, NULL, list(SENSF = r$SENSF, CCR4 = r$CCR4, CD30 = r$CD30,
                                           IRESP = r$IRESP, FRES = r$FRES), mod)
    m  <- pt$mod
    if (!is.null(r$FPRE) && r$FPRE < 1) m <- ctcl_prior_failure(m, pt$init, r$FPRE)
    e  <- evfun(r)
    x  <- if (is.null(e)) as.data.frame(mrgsim(m, end = end, delta = 1))
          else as.data.frame(mrgsim(m, events = (e), end = end, delta = 1))
    cbind(id = r$id, stage = r$stage, ctcl_endpoints(x))
  }))
}

## Put the patient where a failed prior therapy leaves them: every clone pool
## at fraction f of its set point, lesion morphology and biomarkers relaxed
## to that burden for 28 days with the clone held (wash-out), host otherwise
## at equilibrium.  From here the untreated clone regrows toward its set point.
ctcl_prior_failure <- function(mod, st, f) {
  for (k in c("NSK", "NSKR", "NTR", "NBL", "NBLR", "NLN", "NVS")) st[[k]] <- st[[k]] * f
  o  <- mrgsim(.with_init(param(mod, CLAMP = 1), st), end = 28, delta = 28)
  s2 <- .last_state(o, mod); s2$HZI <- 0; s2$HZD <- 0
  .with_init(mod, s2)
}

ctcl_orr <- function(res) c(
  global = mean(res$global_resp), global4 = mean(res$global_resp4),
  skin = mean(res$skin_resp), blood = mean(res$blood_resp, na.rm = TRUE),
  n_blood = sum(!is.na(res$blood_resp)))

## Kaplan-Meier style median of a time-to-event with censoring at `end`
ctcl_median_time <- function(t, end) {
  t[is.na(t)] <- Inf
  s <- sort(t); n <- length(s)
  k <- which(seq_len(n) / n >= 0.5)[1]
  if (is.infinite(s[k]) || s[k] > end) NA_real_ else s[k]
}

## =============================================================================
##  STRUCTURAL EXPERIMENTS
## =============================================================================
## E1 - mogamulizumab in skin is effector-limited, not exposure-limited.
E1_effector_not_exposure <- function() {
  pt <- ctcl_patient("IVA1")
  arms <- list("1 mg/kg"            = list(m = pt$mod, e = ev_mogamulizumab(75, 546)),
               "3 mg/kg"            = list(m = pt$mod, e = ev_mogamulizumab(75, 546, 3)),
               "1 mg/kg, NKRSK=1.0" = list(m = param(pt$mod, NKRSK = 1.0),
                                           e = ev_mogamulizumab(75, 546)))
  do.call(rbind, lapply(names(arms), function(nm) {
    x <- as.data.frame(mrgsim(arms[[nm]]$m, events = (arms[[nm]]$e), end = 365, delta = 1))
    data.frame(arm = nm,
               skin_occupancy = round(max(x$OCCSK), 3),
               best_mSWAT_drop_pct = round(100 * (1 - min(x$MSWAT) / x$MSWAT[1]), 1),
               best_blood_drop_pct = round(100 * (1 - min(x$SEZCT) / x$SEZCT[1]), 1),
               row.names = NULL)
  }))
}

## E2 - response depth and durability are different questions.
E2_orr_versus_ttnt <- function() {
  arms <- list("gemcitabine x6"   = ev_gemcitabine(1.85, 6),
               "interferon alfa"  = ev_interferon(546),
               "mogamulizumab"    = ev_mogamulizumab(75, 546),
               "TSEB 12 Gy"       = ev_tseb(12, 12))
  pt <- ctcl_patient("IIB")
  do.call(rbind, lapply(names(arms), function(nm) {
    x <- as.data.frame(mrgsim(pt$mod, events = (arms[[nm]]), end = 730, delta = 1))
    e <- ctcl_endpoints(x)
    data.frame(arm = nm, best_skin_pct = e$best_skin_pct, TTNT_day = e$TTNT_day,
               surveillance_ratio = e$surveillance_end, row.names = NULL)
  }))
}

## E3 - an HDAC inhibitor raises CD30, so the same ADC delivers more payload.
E3_hdac_then_adc <- function() {
  pt <- ctcl_patient("IIB", cov = list(CD30 = 0.05))
  arms <- list("BV alone" = ev_brentuximab(75, 16),
               "romidepsin x2 then BV" = c(ev_romidepsin(1.85, 2), ev_brentuximab(75, 14, t0 = 56)))
  do.call(rbind, lapply(names(arms), function(nm) {
    x <- as.data.frame(mrgsim(pt$mod, events = (arms[[nm]]), end = 547, delta = 1))
    data.frame(arm = nm, CD30_max = round(max(x$CD30E), 3),
               best_skin_pct = round(100 * (1 - min(x$MSWAT) / x$MSWAT[1]), 1),
               row.names = NULL)
  }))
}

## E4 - antibiotics change the disease without touching the clone directly.
E4_superantigen <- function(stage = "IVA1") {
  pt <- ctcl_patient(stage)
  a <- as.data.frame(mrgsim(pt$mod, end = 365, delta = 1))
  b <- as.data.frame(mrgsim(pt$mod, events = (ev_antibiotic(90, 10)), end = 365, delta = 1))
  d <- c(90, 100, 120, 150, 365)
  data.frame(day = d,
             mSWAT_no_abx = round(a$MSWAT[match(d, a$time)], 1),
             mSWAT_abx    = round(b$MSWAT[match(d, b$time)], 1),
             Sezary_abx   = round(b$SEZCT[match(d, b$time)], 0),
             NRS_no_abx   = round(a$PRUR[match(d, a$time)], 1),
             NRS_abx      = round(b$PRUR[match(d, b$time)], 1),
             row.names = NULL)
}

## E5 - TSEB clears the skin and depletes the skin-resident CD8 pool with it.
E5_tseb_paradox <- function() {
  pt <- ctcl_patient("IIB")
  x <- as.data.frame(mrgsim(pt$mod, events = (ev_tseb(12, 12)), end = 730, delta = 1))
  d <- c(0, 30, 90, 180, 365, 730)
  data.frame(day = d, mSWAT = round(x$MSWAT[match(d, x$time)], 1),
             skin_CD8 = round(x$SURVSK[match(d, x$time)], 2), row.names = NULL)
}

## E6 - MF and SS from the same equations: sweep the residency covariates.
E6_residency_sweep <- function() {
  do.call(rbind, lapply(c(0.85, 0.65, 0.45, 0.25, 0.10), function(cd69) {
    st <- ctcl_equilibrate("IVA1", "SS", list(CD69 = cd69, CCR7 = 1 - cd69))
    pt <- ctcl_patient("IVA1", "SS", list(CD69 = cd69, CCR7 = 1 - cd69))
    x  <- as.data.frame(mrgsim(pt$mod, end = 1, delta = 1))
    data.frame(CD69 = cd69, Sezary_per_uL = round(x$SEZCT[1], 0),
               B_score = x$BSCORE[1], mSWAT = round(x$MSWAT[1], 1),
               row.names = NULL)
  }))
}

## Natural-history table: one typical patient per stage, untreated, KEVO on.
ctcl_natural_history <- function(years = 5) {
  do.call(rbind, lapply(CTCL_STAGES, function(s) {
    pt <- ctcl_patient(s)
    x  <- as.data.frame(mrgsim(pt$mod, end = 365 * years, delta = 365))
    data.frame(stage = s, mSWAT0 = round(x$MSWAT[1], 1), Sezary0 = round(x$SEZCT[1]),
               T = x$TSKIN[1], N = x$NSCORE[1], M = x$MSCORE[1], B = x$BSCORE[1],
               mSWAT_end = round(x$MSWAT[nrow(x)], 1),
               OS = round(x$SURV[nrow(x)], 3), DSS = round(x$DSS[nrow(x)], 3),
               row.names = NULL)
  }))
}

if (sys.nframe() == 0L && !interactive()) {
  options(width = 220)
  cat("\n== Stage set points and 5-year natural history ==\n")
  print(ctcl_natural_history(), row.names = FALSE)
  s <- ctcl_summary(); rownames(s) <- NULL
  cat("\n== Scenario summary ==\n")
  print(s[, c("scenario", "mSWAT_base", "best_skin_pct", "Sezary_base", "Sezary_nadir",
              "best_global", "global_response_day", "PFS_day", "TTNT_day", "NRS_nadir",
              "ANC_nadir", "PN_max", "MAR_max")], row.names = FALSE)
  cat("\n-- E1 effector, not exposure --\n");  print(E1_effector_not_exposure(), row.names = FALSE)
  cat("\n-- E2 depth vs durability --\n");     print(E2_orr_versus_ttnt(), row.names = FALSE)
  cat("\n-- E3 HDACi then ADC --\n");          print(E3_hdac_then_adc(), row.names = FALSE)
  cat("\n-- E4 superantigen --\n");            print(E4_superantigen(), row.names = FALSE)
  cat("\n-- E5 TSEB --\n");                    print(E5_tseb_paradox(), row.names = FALSE)
  cat("\n-- E6 residency sweep --\n");         print(E6_residency_sweep(), row.names = FALSE)
}
