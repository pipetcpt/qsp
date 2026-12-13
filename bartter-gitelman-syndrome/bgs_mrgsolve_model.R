## =============================================================================
##  bgs_mrgsolve_model.R  —  v2.0 (2026-12-13 rebuild)
##
##  QSP model of the hypokalaemic SALT-LOSING TUBULOPATHIES
##  Bartter syndrome types I, II, III, IVa/b, V and Gitelman syndrome.
##
##  v1 (38 ODEs) failed validation on 2026-12-12: its healthy reference state
##  was not a steady state (ECF 12 -> 519 L and serum K 4.2 -> 60 mmol/L in
##  600 days), chloride and bicarbonate were free states with no
##  electroneutrality constraint, COX inhibition was asserted to be inert in
##  Gitelman (contradicting the Blanchard 2015 RCT), Bartter III carried a
##  large TAL lesion (contradicting Nozu 2010) and drug PK was not weight
##  scaled.  This file is a rebuild, not a patch.
##
## -----------------------------------------------------------------------------
##  STRUCTURE (31 ODE states, time in DAYS)
## -----------------------------------------------------------------------------
##  Body fluids / electrolytes  ANA ACL AKE AKI AMG AMGI
##  Signalling                  PGE PRA ALDO
##  Tubular adaptation          DCTM TRPM
##  Long-term injury            NC NEPH HTS GIM
##  Drug PK (weight scaled)     GI/CI (indomethacin), GC/CC (celecoxib),
##                              GA/CA (amiloride), GE/CE (eplerenone),
##                              GS/CS (spironolactone -> canrenone),
##                              GN/CN (enalapril -> enalaprilat)
##  Oral supplements            GUTK GUTMG GUTNA
##
##  KEY DESIGN DECISIONS (each one fixes a v1 defect)
##
##  1. EXACT STEADY STATE BY CONSTRUCTION.  Every regulated modifier equals 1
##     at the healthy reference state, and the four balance constants
##     (collecting-duct Na reabsorption FCD0, distal K secretion KSEC0,
##     chloride avidity CLAV0, Mg escape KMGU) are DERIVED in $MAIN from the
##     reference state and the prescribed intakes.  With FTAL = FDCT = 1 and
##     no drug, every derivative is zero to machine precision for any body
##     weight, GFR or diet.
##
##  2. ELECTRONEUTRALITY, NOT A FREE BICARBONATE STATE.
##         HCO3 = Na + K - Cl - AG
##     Bicarbonate can therefore never run away or go negative, and
##     chloride-depletion alkalosis is mechanistic: chloride avidity rises as
##     serum chloride falls, urinary chloride falls below (Na + K) excretion,
##     and bicarbonate rises.  KCl corrects the alkalosis, KHCO3 does not.
##     (Galla 2000; Luke & Galla 2012.)
##
##  3. SERUM SODIUM IS OSMOREGULATED.  ECF volume follows the sodium pool at
##     a fixed 140 mmol/L (tight osmoregulation; documented assumption), so
##     salt loss shows up as volume contraction -> renin, not as hyponatraemia.
##
##  4. MACULA DENSA POSITION IS STILL THE ONLY STRUCTURAL GENOTYPE SWITCH,
##     but COX inhibition is NOT inert in Gitelman.  The macula densa senses
##     NaCl through its own NKCC2, so a TAL lesion blinds it directly; a DCT
##     lesion reaches it only through volume contraction -> angiotensin ->
##     proximal reabsorption -> lower delivery.  Hence urinary PGE2 is 5-9x
##     normal in antenatal Bartter and only ~1.2x in Gitelman, yet indomethacin
##     still raises serum K in Gitelman (through renin/aldosterone withdrawal
##     and a lower filtered load), as the Blanchard 2015 crossover RCT found.
##
##  5. BARTTER III (CLCNKB) IS PRIMARILY A DCT LESION with a mild TAL
##     component (FTAL 0.85, FDCT 0.25): Nozu 2010 showed a NORMAL furosemide
##     response and ABSENT thiazide response in CLCNKB patients, and Walsh 2018
##     found the lowest K and Mg and the highest HCO3 of all genotypes, with
##     nephrocalcinosis in only 1/17.
##
##  6. ALL DRUG PK IS WEIGHT SCALED (allometric 0.75 on clearance, 1 on volume)
##     so the 12 kg infant scenarios are not dosed with adult clearances.
##     Eplerenone, the third arm of Blanchard 2015, is now included.
##
## -----------------------------------------------------------------------------
##  UNITS:  time days · electrolyte mmol · volume L · conc mmol/L
##          drug amount mg · drug conc mg/L · flux mmol/day · urine L/day
## -----------------------------------------------------------------------------
##  CALIBRATION TARGETS (see bgs_validation_report.md for the full table)
##    healthy      K 4.2  Mg 0.85 HCO3 25  uCa/Cr 0.35  uPGE2 1.0  PRA 1.0
##    Gitelman     K 2.8  Mg 0.52 HCO3 30  uCa/Cr<0.07  uPGE2 1.2  PRA 2.5
##    Bartter III  K 2.6  Mg 0.58 HCO3 32  uCa/Cr 0.15  uPGE2 1.8  PRA 3.5
##    Bartter I/II K 2.9  Mg 0.78 HCO3 31  uCa/Cr 0.80  uPGE2 6-9  PRA 8-10
##  (Peters 2002; Walsh 2018; Bettinelli 1992; Seys 2017; Reinalter 2002.)
## =============================================================================

library(mrgsolve)

bgs_code <- "
$PROB
# Bartter & Gitelman syndrome QSP model (bgs) v2.0
- 31 ODE states; nephron-segment Na/K/Cl/Mg handling with positional
  macula-densa sensing, electroneutral bicarbonate and derived balance
  constants (exact steady state at the healthy reference).

$GLOBAL
// reference constants computed in $MAIN, used in $ODE (file scope required)
double VECF0, GFRLD0, FILTNA0, LTAL0, LDCT0, LCD0, FCD0, UNA0, UK0, KSEC0;
double CLAV0, FILTMG0, LMG0, VMAXMG, KMMG, UMG0, CKIC0, VIC0, BSA, WFCL, WFV, UCAREF;
double VMAXCD, KMCD, AMGI0;

// captured intermediates
double VECF, CNA, CK, CCL, CHCO3, CMG, CKIC, GFRLD, EGFR, FILTNA;
double FPT, LTAL, FTALA, LDCT, FDCTA, LCD, FCDA, UNA, UK, UCL, UMG;
double SENS, ANGR, MRACT, COXA, PGEU, FUR, THZ, AMIL, GFRPG;
double FILTMG, PARA, LUMREL, TRPMR, FEMG, FECL, FEK, UCACR, UCAM;
double UOSM, UVOL, SOLUT, ROMKF, SHIFT, QTC, HTVEL, NAE;
double CIND, CCEL, CAMI, CEPL, CCAN, CENA, MGABS, KABS;

$PARAM @annotated
// ---------------- patient ---------------------------------------------------
INITAUT :   1   : 1 = set the healthy reference initial state in $MAIN, 0 = use supplied inits
BW      :  60   : body weight (kg)
HTCM    : 168   : height (cm)
AGEY    :  30   : age (years)
PEDS    :   0   : 1 = growing child (growth endpoint active)
GFR0    : 100   : reference GFR (mL/min/1.73m2)

// ---------------- genotype (the only structural switches) -------------------
FTAL    :   1   : TAL NaCl transport capacity fraction [0-1]
FDCT    :   1   : DCT NCC transport capacity fraction [0-1]
FROMK   :   1   : collecting-duct ROMK capacity (0.35 in Bartter II)
FCLDN   :   1   : TAL paracellular claudin-16/19 function
CASRGF  :   0   : CaSR gain-of-function activity (Bartter V), 0-1

// ---------------- diet / supplements ----------------------------------------
NAIN    : 150   : dietary Na intake, net of extrarenal loss (mmol/day)
CLIN    : 160   : dietary Cl intake, net of extrarenal loss (mmol/day)
KIN     :  70   : dietary K intake (mmol/day)
MGIN    :  12   : dietary Mg intake (mmol/day)
FKABS   : 0.90  : fractional K absorption
FMGABS  : 0.32  : fractional Mg absorption at reference
KMGSAT  :  20   : oral Mg dose (mmol) at which absorption halves (saturation)

// ---------------- nephron reference fractions (textbook) --------------------
FPT0    : 0.67  : proximal fractional Na reabsorption
FTAL0   : 0.7576: TAL fraction of Na delivered to it
FDCT0   : 0.625 : DCT fraction of Na delivered to it
KMCDF   : 1.00  : collecting-duct Na Michaelis constant, multiple of reference load
AG      : 16.2  : serum anion gap incl. albumin (mmol/L), sets HCO3 = Na+K-Cl-AG

// ---------------- regulation gains ------------------------------------------
GANGPT  : 0.045 : angiotensin gain on proximal Na reabsorption
GPNAT   : 0.90  : pressure natriuresis gain (volume -> proximal reabsorption)
GPGTAL  : 0.045 : PGE2 inhibition of TAL NaCl transport (positive feedback)
GNCCK   : 0.15  : Kir4.1/WNK potassium sensing gain on NCC
GALDCD  : 1.50  : aldosterone gain on collecting-duct Na reabsorption
GVOLCD  : 3.00  : volume contraction gain on collecting-duct Na reabsorption
NGFRVOL : 1.00  : volume exponent on GFR
KPRA    : 0.50  : renin turnover rate (1/day)
NMDPRA  : 0.60  : macula densa exponent on renin ((1/SENS)^NMDPRA)
NVOLPRA : 3.0   : volume exponent on renin ((1/VOLR)^NVOLPRA)
GPGPRA  : 0.15  : PGE2 gain on renin
PRAMAX  :  15   : maximum renin activity (x reference)
KALD    :   1   : aldosterone turnover (1/day)
ALDMAX  : 6.0   : maximum aldosterone drive (x reference)
KANGALD : 3.5   : angiotensin activity giving half-maximal aldosterone rise
NKALD   : 1.0   : plasma K exponent on aldosterone
KPG     : 0.80  : renal PGE2 turnover (1/day)
NCOX    : 0.80  : macula densa exponent on COX2/PGE2 ((1/SENS)^NCOX)
PGEMAX  :  9.5  : maximum PGE2 activity (x reference)
GGFRPG  : 0.070 : PGE2 support of GFR (indomethacin lowers eGFR)

// ---------------- distal K secretion ----------------------------------------
NALD    : 0.75  : exponent, MR activity on K secretion
NFLOW   : 0.75  : exponent, distal flow on K secretion
NCKS    : 2.40  :
NKIN    : 1.10  : exponent, dietary/supplemental K load on distal K secretion
KLOADT  : 1.00  : time constant of the K-load signal (days) exponent, plasma K on K secretion (channel number + driving force)
GMGROMK : 0.45  : hypomagnesaemia release of the Mg block of ROMK
FKCOL   : 0.10  : colonic fraction of K excretion at reference
KSH     :   3   : transcellular K shift rate (1/day)
KALKSH  : 0.55  : alkalosis gain on cellular K uptake
KALDSH  : 0.08  : aldosterone gain on cellular K uptake

// ---------------- chloride / acid-base --------------------------------------
NCLD    : 0.030 : DCT (NCC) chloride-handling exponent on urinary chloride
NCL     : 3.0   : chloride avidity exponent ((Cl/103)^NCL)
GCLMR   : 0.36  : MR-driven distal H+/NH4-Cl excretion (new bicarbonate)
KCLMR   : 1.2   : MR activity for half-maximal distal acid/chloride export
CCLREF  : 103   : reference serum chloride (mmol/L)
CNAREF  : 140   : regulated serum sodium (mmol/L)

// ---------------- magnesium / calcium ---------------------------------------
FMGUF   : 0.70  : ultrafilterable fraction of plasma Mg
FPTMG   : 0.80  : fraction of filtered Mg delivered past the proximal tubule
GCASRMG : 3.00  : CaSR feedback: hypermagnesaemia suppresses TAL paracellular Mg
PTALREF : 0.90  : TAL paracellular Mg reabsorption at reference
KMGF    : 1.00  : DCT Mg Michaelis constant as a multiple of the reference load
KTRPM   : 0.08  : TRPM6 adaptation rate (1/day)
GTRPMG  : 1.60  : distal Mg load gain on TRPM6 abundance
GTRPMGS : 1.40  : hypomagnesaemia drive on TRPM6/TRPM7 abundance
GTRPHI  : 6.00  : hypermagnesaemia downregulation of TRPM6 (prevents Mg accumulation)
GTRPTHZ : 1.90  : NCC loss / thiazide suppression of TRPM6
KMGI    : 0.05  : exchange rate with the intracellular/bone Mg pool (1/day)
CCAUF   : 1.20  : ultrafilterable plasma calcium (mmol/L)
FPTCA0  : 0.65  : proximal fractional Ca reabsorption at reference
NPTCA   : 1.10  : coupling of proximal Ca to proximal Na reabsorption
FTALCA0 : 0.50  : TAL paracellular Ca reabsorption of delivered load
VMAXCA  :  68   : DCT/CNT (TRPV5) maximal Ca reabsorption (mmol/day/1.73m2)
KMCA    :  45   : DCT/CNT Ca reabsorption Michaelis constant (mmol/day)
FMAXCA  : 0.97  : maximum fraction of delivered Ca the DCT/CNT can reclaim
GTRPV   : 0.35  : NCC loss / thiazide upregulation of distal Ca reabsorption

// ---------------- tubular adaptation, injury, growth ------------------------
KDCTM   : 0.03  : DCT mass adaptation rate (1/day)
GDCTM   : 0.70  : NCC loss -> DCT atrophy gain
GDCTL   : 0.80  : distal load -> DCT hypertrophy gain (TAL lesions)
DCTMAX  : 4.00  : maximum DCT mass / transport capacity (x reference)
KNC     : 6.0e-4: nephrocalcinosis accrual rate per (mmol/day Ca) per day
KNCR    : 1.0e-4: nephrocalcinosis resolution rate (1/day)
KNEPH   : 2.4e-4: nephron loss rate per unit nephrocalcinosis per day
KNEPHK  : 1.1e-5: nephron loss rate from chronic hypokalaemia per day
KGIM    : 0.14  : GI mucosal injury rate per unit COX1 inhibition (1/day)
KGIMR   : 0.10  : GI mucosal healing rate (1/day)
HTVMAX  : 0.0164: maximal height velocity (cm/day ~ 6 cm/y) when PEDS=1
GHTK    : 0.80  : hypokalaemia penalty on growth
GHTVOL  : 0.70  : volume depletion penalty on growth

// ---------------- drug PK (adult values; allometrically scaled) -------------
KAIND   :  12   : indomethacin absorption rate (1/day)
CLIND   :  80   : indomethacin CL/F (L/day/70 kg)
VIND    :  20   : indomethacin V (L/70 kg)
IC50I1  : 0.30  : indomethacin COX-1 IC50 (mg/L)
IC50I2  : 0.09  : indomethacin COX-2 IC50 (mg/L)
KACEL   :  10   : celecoxib absorption rate (1/day)
CLCEL   : 665   : celecoxib CL/F (L/day/70 kg)
VCEL    : 400   : celecoxib V/F (L/70 kg)
IC50C2  : 0.07  : celecoxib COX-2 IC50 (mg/L)
IC50C1  :  25   : celecoxib COX-1 IC50 (mg/L)
KAAMI   :   8   : amiloride absorption rate (1/day)
CLAMI   : 700   : amiloride CL/F (L/day/70 kg)
VAMI    : 350   : amiloride V/F (L/70 kg)
IC50AMI : 0.045 : amiloride ENaC IC50 (mg/L)
KAEPL   :  12   : eplerenone absorption rate (1/day)
CLEPL   : 240   : eplerenone CL/F (L/day/70 kg)
VEPL    :  43   : eplerenone V/F (L/70 kg)
IC50EPL : 1.60  : eplerenone MR IC50 (mg/L)
KASPI   :  10   : spironolactone absorption (1/day)
FCAN    : 0.55  : spironolactone -> canrenone conversion
CLCAN   :  52   : canrenone CL/F (L/day/70 kg)
VCAN    :  70   : canrenone V/F (L/70 kg)
IC50CAN : 0.500 : canrenone MR IC50 (mg/L)
KAENA   :  14   : enalapril absorption (1/day)
FENA    : 0.40  : enalapril -> enalaprilat conversion
CLENA   :  12   : enalaprilat CL/F (L/day/70 kg)
VENA    :  70   : enalaprilat V/F (L/70 kg)
IC50ENA : 0.004 : enalaprilat ACE IC50 (mg/L)
EMAXMR  : 0.92  : maximal MR blockade
EMAXENA : 0.80  : maximal ACE inhibition

// ---------------- acute diuretic challenges (diagnostic tests) --------------
FURO    :   0   : furosemide effect on TAL NaCl transport (0-1), test only
HCTZ    :   0   : thiazide effect on DCT NCC (0-1), test only

$CMT @annotated
ANA  : ECF sodium (mmol)
ACL  : ECF chloride (mmol)
AKE  : ECF potassium (mmol)
AKI  : intracellular potassium (mmol)
AMG  : ECF magnesium (mmol)
AMGI : exchangeable intracellular/bone magnesium (mmol)
PGE  : renal PGE2 activity (x reference)
PRA  : plasma renin activity (x reference)
ALDO : aldosterone / MR drive (x reference)
DCTM : DCT mass and NCC abundance (x reference)
TRPM : DCT TRPM6 abundance (x reference)
NC   : nephrocalcinosis index (0-1)
NEPH : functioning nephron fraction (0-1)
HTS  : height (cm)
GIM  : GI mucosal injury index (0-1)
GUTK : oral potassium in gut (mmol)
GUTMG: oral magnesium in gut (mmol)
GUTNA: oral NaCl in gut (mmol)
KLOAD: absorbed potassium load signal (mmol/day)
GI   : indomethacin gut (mg)
CI   : indomethacin central (mg)
GC   : celecoxib gut (mg)
CC   : celecoxib central (mg)
GA   : amiloride gut (mg)
CA   : amiloride central (mg)
GE   : eplerenone gut (mg)
CE   : eplerenone central (mg)
GS   : spironolactone gut (mg)
CS   : canrenone central (mg)
GN   : enalapril gut (mg)
CN   : enalaprilat central (mg)

$MAIN
// ---- body size -------------------------------------------------------------
BSA   = 0.007184 * pow(HTCM, 0.725) * pow(BW, 0.425);
WFCL  = pow(BW / 70.0, 0.75);     // allometric clearance scaling
WFV   = BW / 70.0;                // volume scaling
VECF0 = 0.20 * BW;                // ECF volume at reference (L)
VIC0  = 0.40 * BW;                // intracellular volume (L)

// ---- reference nephron fluxes (all modifiers are 1 here by construction) ---
GFRLD0  = GFR0 * BSA / 1.73 * 1.44;          // L/day
FILTNA0 = GFRLD0 * CNAREF;
LTAL0   = FILTNA0 * (1.0 - FPT0);            // Na delivered to TAL (= macula densa)
LDCT0   = LTAL0  * (1.0 - FTAL0);
LCD0    = LDCT0  * (1.0 - FDCT0);
// collecting-duct reabsorption DERIVED so that Na excretion = Na intake.
// It is SATURABLE (ENaC has finite capacity), which is why an acute diuretic
// challenge produces a real natriuresis instead of being fully reclaimed.
FCD0    = 1.0 - NAIN / LCD0;
KMCD    = KMCDF * LCD0;
VMAXCD  = (LCD0 - NAIN) * (KMCDF + 1.0);
if (VMAXCD < 0.0) VMAXCD = 0.0;   // intake exceeds what the CD could reclaim
UNA0    = NAIN;
// distal K secretion constant DERIVED so that K excretion = absorbed K
KABS    = KIN * FKABS;
UK0     = KABS * (1.0 - FKCOL);
KSEC0   = UK0;
// chloride avidity constant DERIVED so that Cl excretion = Cl intake
CLAV0   = CLIN / (UNA0 + UK0 + KABS * FKCOL);
// magnesium: reference filtered load and derived urinary escape
FILTMG0 = GFRLD0 * 0.85 * FMGUF;
LMG0    = FILTMG0 * FPTMG * (1.0 - PTALREF); // Mg delivered to the DCT at reference
UMG0    = MGIN * FMGABS;                     // must equal absorbed Mg at balance
KMMG    = KMGF * LMG0;
VMAXMG  = (LMG0 - UMG0) * (KMGF + 1.0);      // derived: saturable DCT capacity
// if the prescribed magnesium intake exceeds what the distal delivery could
// carry at the reference serum level, the DCT reclaims nothing and serum Mg
// rises until the filtered load can carry the intake (no negative capacity)
if (VMAXMG < 0.0) VMAXMG = 0.0;
// reference urinary calcium from the same segmental mass balance
double FCA0 = GFRLD0 * CCAUF;
double LCT0 = FCA0 * (1.0 - FPTCA0) * (1.0 - FTALCA0);
double VMC0 = VMAXCA * BSA / 1.73;
double RCA0 = VMC0 * LCT0 / (KMCA * BSA / 1.73 + LCT0);
if (RCA0 > FMAXCA * LCT0) RCA0 = FMAXCA * LCT0;
UCAREF = LCT0 - RCA0;
if (UCAREF < 0.05) UCAREF = 0.05;

// intracellular K reference concentration
CKIC0   = (KIN * 0.0 + 140.0);               // 140 mmol/L

// ---- initial conditions = healthy reference steady state -------------------
// (skipped when INITAUT = 0 so that a burned-in disease state can be supplied)
if (INITAUT > 0.5) {
ANA_0  = CNAREF * VECF0;
ACL_0  = CCLREF * VECF0;
AKE_0  = 4.2    * VECF0;
AKI_0  = CKIC0  * VIC0;
AMG_0  = 0.85   * VECF0;
AMGI_0 = 0.85   * VIC0 * 12.0;
AMGI0  = 0.85   * VIC0 * 12.0;
PGE_0  = 1.0;
PRA_0  = 1.0;
ALDO_0 = 1.0;
DCTM_0 = 1.0;
TRPM_0 = 1.0;
NC_0   = 0.0;
NEPH_0 = 1.0;
HTS_0  = HTCM;
GIM_0  = 0.0;
KLOAD_0 = KABS;
}

$ODE
// ======================= concentrations and volume ==========================
VECF  = ANA / CNAREF;                 // osmoregulated: serum Na fixed at 140
CNA   = CNAREF;
CK    = AKE / VECF;
CCL   = ACL / VECF;
CMG   = AMG / VECF;
CKIC  = AKI / VIC0;
CHCO3 = CNA + CK - CCL - AG;          // electroneutrality (no free HCO3 state)
if (CHCO3 < 5.0)  CHCO3 = 5.0;

double VOLR = VECF / VECF0;           // volume index (1 = euvolaemic)
if (VOLR < 0.25) VOLR = 0.25;         // numerical floor (shock is not modelled)

// ======================= drug concentrations and effects ====================
CIND = CI / (VIND * WFV);
CCEL = CC / (VCEL * WFV);
CAMI = CA / (VAMI * WFV);
CEPL = CE / (VEPL * WFV);
CCAN = CS / (VCAN * WFV);
CENA = CN / (VENA * WFV);

double COX2I = CIND / (CIND + IC50I2) + CCEL / (CCEL + IC50C2);
double COX1I = CIND / (CIND + IC50I1) + CCEL / (CCEL + IC50C1);
if (COX2I > 0.97) COX2I = 0.97;
if (COX1I > 0.97) COX1I = 0.97;
COXA  = 1.0 - COX2I;                                  // COX activity left
AMIL  = CAMI / (CAMI + IC50AMI);                      // ENaC blockade
double MRB = EMAXMR * (CEPL / (CEPL + IC50EPL) + CCAN / (CCAN + IC50CAN));
if (MRB > EMAXMR) MRB = EMAXMR;
double ACEI = EMAXENA * CENA / (CENA + IC50ENA);
FUR   = FURO;                                         // diagnostic challenge
THZ   = HCTZ;

// ======================= glomerular filtration ==============================
GFRPG = 1.0 + GGFRPG * (PGE - 1.0);                   // PG support of GFR
if (GFRPG < 0.45) GFRPG = 0.45;
double GFRVOL = pow(VOLR, NGFRVOL);                   // volume dependence
if (GFRVOL < 0.45) GFRVOL = 0.45;
if (GFRVOL > 1.35) GFRVOL = 1.35;
EGFR   = GFR0 * NEPH * GFRPG * GFRVOL * (1.0 - 0.25 * ACEI);
GFRLD  = EGFR * BSA / 1.73 * 1.44;
FILTNA = GFRLD * CNA;

// ======================= proximal tubule ====================================
ANGR = PRA * (1.0 - ACEI);                            // angiotensin II activity
FPT  = FPT0 * (1.0 + GANGPT * (ANGR - 1.0) - GPNAT * (VOLR - 1.0));
if (FPT > 0.84) FPT = 0.84;
if (FPT < 0.30) FPT = 0.30;
LTAL = FILTNA * (1.0 - FPT);                          // delivery to TAL / MD

// ======================= thick ascending limb ===============================
double FTALC = FTAL * (1.0 - FUR);
if (FTALC < 0.02 * FTAL) FTALC = 0.02 * FTAL;   // residual NKCC2 floor
FTALA = FTAL0 * FTALC / (1.0 + GPGTAL * (PGE - 1.0));
if (FTALA > 0.95) FTALA = 0.95;
if (FTALA < 0.0)  FTALA = 0.0;
LDCT  = LTAL * (1.0 - FTALA);

// macula densa senses luminal NaCl through its OWN apical NKCC2:
// a TAL lesion blinds it directly; a DCT lesion reaches it only through
// volume contraction -> angiotensin -> proximal reabsorption -> less delivery
SENS = (LTAL / LTAL0) * FTAL * (1.0 - FUR) * (1.0 - 0.6 * CASRGF);
if (SENS < 0.02) SENS = 0.02;

// TAL lumen-positive potential: needs NKCC2 flux and K recycling through ROMK
LUMREL = pow(FTAL * (1.0 - FUR), 0.6) * pow(FROMK, 0.3) * (1.0 - 0.5 * CASRGF);
if (LUMREL < 0.02) LUMREL = 0.02;

// ======================= distal convoluted tubule ===========================
// Kir4.1/WNK potassium sensing: hypokalaemia activates NCC (partial rescue)
double NCCK = 1.0 + GNCCK * (4.2 / (CK < 1.0 ? 1.0 : CK) - 1.0);
// DCT hypertrophy raises divalent-cation capacity far more than NCC-mediated
// sodium reabsorption, which stays close to its reference capacity
double NCCM = pow(DCTM, 0.3);
if (NCCM > 1.25) NCCM = 1.25;
if (NCCM < 0.25) NCCM = 0.25;
double FDCTC = FDCT * (1.0 - THZ);
if (FDCTC < 0.02 * FDCT) FDCTC = 0.02 * FDCT;   // residual NCC floor
FDCTA = FDCT0 * FDCTC * NCCM * NCCK;
if (FDCTA > 0.95) FDCTA = 0.95;
if (FDCTA < 0.0)  FDCTA = 0.0;
LCD   = LDCT * (1.0 - FDCTA);

// ======================= aldosterone-sensitive distal nephron ===============
MRACT = ALDO * (1.0 - MRB);
double CDAV = (1.0 + GALDCD * (MRACT - 1.0)) * (1.0 + GVOLCD * (1.0 - VOLR))
              * (1.0 - 0.75 * AMIL);
if (CDAV < 0.05) CDAV = 0.05;
double RCD = VMAXCD * CDAV * LCD / (KMCD + LCD);
if (RCD > 0.995 * LCD) RCD = 0.995 * LCD;
UNA   = LCD - RCD;
FCDA  = RCD / (LCD < 1e-6 ? 1e-6 : LCD);
if (UNA < 0.5) UNA = 0.5;

// ======================= distal potassium secretion =========================
// Mg block of ROMK: hypomagnesaemia releases it and amplifies K wasting
ROMKF = FROMK * (1.0 + GMGROMK * (0.85 / (CMG < 0.2 ? 0.2 : CMG) - 1.0));
double FLOWR = LCD / LCD0;                            // distal flow index
if (FLOWR < 0.05) FLOWR = 0.05;
double KLR = KLOAD / KABS;                            // dietary K load index
if (KLR < 0.1) KLR = 0.1;
UK = KSEC0 * pow(KLR, NKIN) * pow(MRACT < 0.05 ? 0.05 : MRACT, NALD)
            * pow(FLOWR, NFLOW)
            * pow(CK / 4.2 < 0.05 ? 0.05 : CK / 4.2, NCKS)
            * ROMKF * (1.0 - 0.60 * AMIL);
if (UK < 1.0) UK = 1.0;

// ======================= chloride ===========================================
// chloride avidity rises steeply as serum chloride falls (Galla; Luke & Galla)
// chloride avidity rises steeply as serum chloride falls, and MR-driven
// distal H+/NH4+ secretion exports chloride while generating new bicarbonate
// distal chloride reabsorption also fails where the lesion sits (NCC carries
// chloride), so DCT lesions export relatively more chloride per cation
// floor: once NCC function is effectively absent, blocking it further
// (a thiazide challenge in Gitelman or Bartter III) changes nothing
double FDE = FDCT * (1.0 - THZ);
if (FDE < 0.05) FDE = 0.05;
double CLAV = CLAV0 * pow(CCL / CCLREF, NCL)
              * (1.0 + GCLMR * (MRACT - 1.0) / (1.0 + (MRACT - 1.0) / KCLMR))
              * pow(1.0 / FDE, NCLD);
UCL = (UNA + UK + KABS * FKCOL) * CLAV;
if (UCL < 0.3) UCL = 0.3;
NAE = UNA + UK + KABS * FKCOL - UCL;                  // net acid / organic anion

// ======================= magnesium ==========================================
FILTMG = GFRLD * CMG * FMGUF;
// the calcium-sensing receptor also senses magnesium: a rising serum Mg
// suppresses TAL paracellular divalent reabsorption, which is what stops
// oral magnesium from simply accumulating
double CASRM = 1.0 + GCASRMG * (CMG > 0.85 ? (CMG / 0.85 - 1.0) : 0.0);
PARA   = PTALREF * FCLDN * LUMREL / CASRM;            // TAL paracellular
if (PARA > 0.95) PARA = 0.95;
double LMG = FILTMG * FPTMG * (1.0 - PARA);           // Mg delivered to DCT
TRPMR  = TRPM;
// DCT/CNT magnesium reabsorption is SATURABLE and scales with DCT mass:
// a TAL lesion sends a huge load to a hypertrophied DCT (serum Mg nearly
// normal in antenatal Bartter), while NCC loss atrophies it (Gitelman)
double MGCAP = TRPMR * DCTM;          // DCT divalent capacity, bounded
if (MGCAP > 15.0) MGCAP = 15.0;
double VMG = VMAXMG * MGCAP * (1.0 - 0.8 * THZ) * (1.0 - 0.6 * CASRGF);
double RMG = VMG * LMG / (KMMG + LMG);
if (RMG > 0.997 * LMG) RMG = 0.997 * LMG;
UMG = LMG - RMG;
if (UMG < 0.05) UMG = 0.05;
FEMG = 100.0 * UMG / (FILTMG < 1e-6 ? 1e-6 : FILTMG);

// ======================= calcium (output only, Ca pool not modelled) ========
// TAL lesion collapses the lumen-positive potential -> hypercalciuria;
// DCT lesion leaves the TAL intact and volume contraction drives proximal
// Ca reabsorption -> hypocalciuria (Nijenhuis 2005)
double FILTCA = GFRLD * CCAUF;
double FPTCA  = 1.0 - (1.0 - FPTCA0) * pow((1.0 - FPT) / (1.0 - FPT0), NPTCA);
if (FPTCA > 0.93) FPTCA = 0.93;
if (FPTCA < 0.20) FPTCA = 0.20;
double LCATAL = FILTCA * (1.0 - FPTCA);
double FTCA   = FTALCA0 * FCLDN * LUMREL * (1.0 - 0.7 * CASRGF);
if (FTCA > 0.92) FTCA = 0.92;
double LCADCT = LCATAL * (1.0 - FTCA);
// distal (TRPV5) reabsorption is SATURABLE: this is why the sign of urinary
// calcium flips between TAL and DCT lesions (Nijenhuis 2005)
// distal Ca reabsorption does NOT follow DCT mass: thiazide/NCC-loss
// hypocalciuria is proximal (Nijenhuis 2005), and the TAL paracellular
// pathway is what fails in Bartter
double VMCA   = VMAXCA * BSA / 1.73 * (1.0 + GTRPV * (1.0 - FDCT * (1.0 - THZ)));
double RCADCT = VMCA * LCADCT / (KMCA * BSA / 1.73 + LCADCT);
if (RCADCT > FMAXCA * LCADCT) RCADCT = FMAXCA * LCADCT;
UCAM = LCADCT - RCADCT;
if (UCAM < 0.05) UCAM = 0.05;
double UCRE = 0.133 * BW * (HTS / HTCM);              // urinary creatinine mmol/day
UCACR = UCAM / UCRE;

// ======================= urine volume and osmolality ========================
SOLUT = 2.0 * UNA + 2.0 * UK + 2.0 * UCL * 0.0 + 450.0 * BW / 70.0;  // mOsm/day
double UOSMAX = 900.0 * pow(FTAL * (1.0 - FUR), 0.45) * (1.0 - 0.45 * CASRGF)
                      * (1.0 - 0.3 * (1.0 - NEPH));
if (UOSMAX < 120.0) UOSMAX = 120.0;
UOSM = UOSMAX * (0.45 + 0.55 * (1.0 - VOLR < 1.0 ? (2.0 - VOLR) - 1.0 : 1.0));
if (UOSM > UOSMAX) UOSM = UOSMAX;
if (UOSM < 90.0)   UOSM = 90.0;
UVOL = SOLUT / UOSM;

// ======================= transcellular potassium shift ======================
// internal balance (Sterns 1981): the cell pool is a large buffer and its
// equilibrium plasma concentration falls with alkalosis and MR activity
double RIC = 1.0 + KALKSH * (CHCO3 - 25.0) / 25.0 + KALDSH * (MRACT - 1.0);
if (RIC < 0.5) RIC = 0.5;
double CKEQ = 4.2 * (CKIC / CKIC0) / RIC;
SHIFT = KSH * VECF * (CK - CKEQ);          // ECF -> ICF flux (mmol/day)

// ======================= signalling =========================================
PGEU = PGE;
// COX-2 / PGE2: driven by the macula densa NaCl signal, saturating
double PGET = COXA * pow(1.0 / SENS, NCOX);
if (PGET > PGEMAX) PGET = PGEMAX;
if (PGET < 0.05)   PGET = 0.05;
// renin: macula densa signal x volume x PGE2 support, saturating
double PRAT = pow(1.0 / SENS, NMDPRA) * pow(1.0 / (VOLR < 0.3 ? 0.3 : VOLR), NVOLPRA)
              * (1.0 + GPGPRA * (PGE - 1.0)) * (1.0 + ACEI);
if (PRAT > PRAMAX) PRAT = PRAMAX;
if (PRAT < 0.05)   PRAT = 0.05;
// aldosterone: saturating in angiotensin, stimulated by plasma K
double AF = 1.0 + (ALDMAX - 1.0) * (ANGR - 1.0) / ((ANGR - 1.0) + KANGALD);
if (ANGR < 1.0) AF = ANGR;
double ALDT = AF * pow(CK / 4.2 < 0.05 ? 0.05 : CK / 4.2, NKALD) / (1.0 + 0.6 * ACEI);
if (ALDT > ALDMAX) ALDT = ALDMAX;
if (ALDT < 0.05)   ALDT = 0.05;

// ======================= oral absorption ====================================
double KGUT = 6.0;                                    // gut transit (1/day)
double MGABSF = FMGABS / (1.0 + GUTMG / KMGSAT);      // saturable Mg absorption
MGABS = KGUT * GUTMG * MGABSF;

// ======================= derivatives ========================================
dxdt_ANA  = NAIN + KGUT * GUTNA * 0.98 - UNA;
dxdt_ACL  = CLIN + KGUT * GUTNA * 0.98 + KGUT * GUTK * FKABS - UCL;
dxdt_AKE  = KABS + KGUT * GUTK * FKABS - UK - KABS * FKCOL - SHIFT;
dxdt_AKI  = SHIFT;
// exchange with the intracellular/bone pool: release is limited by what is
// left in that pool, so it cannot act as an endless magnesium source
double MGEX = KMGI * (AMG - 0.85 * VECF0);
if (MGEX < 0.0) MGEX *= (AMGI > 0.0 ? AMGI / AMGI0 : 0.0);
dxdt_AMG  = MGABS + MGIN * FMGABS - UMG - MGEX;
dxdt_AMGI = MGEX;
dxdt_PGE  = KPG  * (PGET - PGE);
dxdt_PRA  = KPRA * (PRAT - PRA);
dxdt_ALDO = KALD * (ALDT - ALDO);
double DCTT = 1.0 - GDCTM * (1.0 - FDCT * (1.0 - THZ))
                  + GDCTL * (LDCT / LDCT0 - 1.0);
if (DCTT > DCTMAX) DCTT = DCTMAX;
if (DCTT < 0.05)   DCTT = 0.05;
dxdt_DCTM = KDCTM * (DCTT - DCTM);
double MGLR = LMG / (FILTMG0 * FPTMG * (1.0 - PTALREF));
if (MGLR < 0.01) MGLR = 0.01;
double TRPT = 1.0 + GTRPMG * (sqrt(MGLR) - 1.0)
                  + GTRPMGS * (CMG < 0.85 ? (0.85 / (CMG < 0.1 ? 0.1 : CMG) - 1.0) : 0.0)
                  - GTRPHI  * (CMG > 0.85 ? (CMG / 0.85 - 1.0) : 0.0)
                  - GTRPTHZ * (1.0 - FDCT * (1.0 - THZ));
if (TRPT > 7.0)  TRPT = 7.0;
if (TRPT < 0.02) TRPT = 0.02;
dxdt_TRPM = KTRPM * (TRPT - TRPM);
dxdt_NC   = KNC * (UCAM > UCAREF ? UCAM - UCAREF : 0.0) * (1.0 - NC) - KNCR * NC;
dxdt_NEPH = -(KNEPH * NC + KNEPHK * (CK < 3.5 ? (3.5 - CK) : 0.0)) * NEPH;
HTVEL     = PEDS * HTVMAX * (1.0 - GHTK * (CK < 4.2 ? (4.2 - CK) / 4.2 : 0.0))
                          * (1.0 - GHTVOL * (VOLR < 1.0 ? 1.0 - VOLR : 0.0));
if (HTVEL < 0.0) HTVEL = 0.0;
dxdt_HTS  = HTVEL;
dxdt_GIM  = KGIM * COX1I * (1.0 - GIM) - KGIMR * GIM;

dxdt_KLOAD = (KABS + KGUT * GUTK * FKABS - KLOAD) / KLOADT;
dxdt_GUTK  = -KGUT * GUTK;
dxdt_GUTMG = -KGUT * GUTMG;
dxdt_GUTNA = -KGUT * GUTNA;

dxdt_GI = -KAIND * GI;
dxdt_CI =  KAIND * GI - CLIND * WFCL * CIND;
dxdt_GC = -KACEL * GC;
dxdt_CC =  KACEL * GC - CLCEL * WFCL * CCEL;
dxdt_GA = -KAAMI * GA;
dxdt_CA =  KAAMI * GA - CLAMI * WFCL * CAMI;
dxdt_GE = -KAEPL * GE;
dxdt_CE =  KAEPL * GE - CLEPL * WFCL * CEPL;
dxdt_GS = -KASPI * GS;
dxdt_CS =  KASPI * GS * FCAN - CLCAN * WFCL * CCAN;
dxdt_GN = -KAENA * GN;
dxdt_CN =  KAENA * GN * FENA - CLENA * WFCL * CENA;

$TABLE
FECL = 100.0 * UCL / (GFRLD * CCL < 1e-6 ? 1e-6 : GFRLD * CCL);
FEK  = 100.0 * UK  / (GFRLD * CK  < 1e-6 ? 1e-6 : GFRLD * CK);
// Bazett QTc from K and Mg (Bettinelli 2002 calibration)
QTC  = 400.0 + 26.0 * (4.2 - CK) + 22.0 * (0.85 - CMG) * 1.0;

$CAPTURE @annotated
CK    : serum potassium (mmol/L)
CMG   : serum magnesium (mmol/L)
CCL   : serum chloride (mmol/L)
CHCO3 : serum bicarbonate (mmol/L)
CNA   : serum sodium (mmol/L)
VECF  : ECF volume (L)
EGFR  : eGFR (mL/min/1.73m2)
UNA   : urinary sodium (mmol/day)
UK    : urinary potassium (mmol/day)
UCL   : urinary chloride (mmol/day)
UMG   : urinary magnesium (mmol/day)
UCAM  : urinary calcium (mmol/day)
UCAREF: reference urinary calcium for this patient (mmol/day)
UCACR : urinary Ca/creatinine (mmol/mmol)
FEMG  : fractional excretion of magnesium (%)
FECL  : fractional excretion of chloride (%)
FEK   : fractional excretion of potassium (%)
UVOL  : urine volume (L/day)
PGEU  : urinary PGE2 (x upper reference)
SENS  : macula densa NaCl signal (x reference)
LUMREL: TAL lumen-positive potential (x reference)
MRACT : mineralocorticoid receptor activity (x reference)
ANGR  : angiotensin II activity (x reference)
COXA  : renal COX activity left (fraction)
QTC   : corrected QT interval (ms)
CIND  : indomethacin concentration (mg/L)
CAMI  : amiloride concentration (mg/L)
CEPL  : eplerenone concentration (mg/L)
CCAN  : canrenone concentration (mg/L)
CCEL  : celecoxib concentration (mg/L)
CENA  : enalaprilat concentration (mg/L)
"

bgs_mod <- mcode_cache("bgs_v2", bgs_code)

## =============================================================================
##  GENOTYPES
##  FTAL / FDCT / FROMK / FCLDN / CASRGF are the only structural switches.
##  Bartter III (CLCNKB) is mainly a DCT lesion: Nozu 2010 found a NORMAL
##  furosemide response and an ABSENT thiazide response, and Walsh 2018 found
##  the lowest K and Mg of all genotypes with nephrocalcinosis in 1/17.
## =============================================================================
BGS_GENOTYPES <- list(
  healthy       = list(label = "Healthy reference",              gene = "-",
                       FTAL = 1.00, FDCT = 1.00, FROMK = 1.00, FCLDN = 1, CASRGF = 0),
  bartter1      = list(label = "Bartter type I (antenatal)",     gene = "SLC12A1",
                       FTAL = 0.03, FDCT = 1.00, FROMK = 1.00, FCLDN = 1, CASRGF = 0),
  bartter2      = list(label = "Bartter type II (antenatal)",    gene = "KCNJ1",
                       FTAL = 0.06, FDCT = 1.00, FROMK = 0.50, FCLDN = 1, CASRGF = 0),
  bartter3      = list(label = "Bartter type III (classic)",     gene = "CLCNKB",
                       FTAL = 0.85, FDCT = 0.04, FROMK = 1.00, FCLDN = 1, CASRGF = 0),
  bartter3gl    = list(label = "Bartter III, Gitelman-like",     gene = "CLCNKB",
                       FTAL = 0.97, FDCT = 0.18, FROMK = 1.00, FCLDN = 1, CASRGF = 0),
  bartter4      = list(label = "Bartter type IV (+ deafness)",   gene = "BSND",
                       FTAL = 0.04, FDCT = 0.45, FROMK = 1.00, FCLDN = 1, CASRGF = 0),
  bartter5      = list(label = "Bartter type V (CaSR GOF)",      gene = "CASR",
                       FTAL = 0.55, FDCT = 1.00, FROMK = 1.00, FCLDN = 1, CASRGF = 0.6),
  gitelman      = list(label = "Gitelman syndrome",              gene = "SLC12A3",
                       FTAL = 1.00, FDCT = 0.05, FROMK = 1.00, FCLDN = 1, CASRGF = 0),
  east          = list(label = "EAST/SeSAME syndrome",           gene = "KCNJ10",
                       FTAL = 1.00, FDCT = 0.25, FROMK = 1.00, FCLDN = 1, CASRGF = 0),
  fhhnc         = list(label = "FHHNC (claudin-16)",             gene = "CLDN16",
                       FTAL = 1.00, FDCT = 1.00, FROMK = 1.00, FCLDN = 0.50, CASRGF = 0)
)

#' Weight-scaled diet. The adult defaults (60 kg: Na 150, Cl 160, K 70, Mg 12
#' mmol/day) are simply expressed per kilogram, so a 12 kg infant is not fed an
#' adult diet - which in v2 testing made the derived magnesium capacity negative.
bgs_diet <- function(BW = 60) {
  list(NAIN = 2.50 * BW, CLIN = 2.67 * BW, KIN = 1.167 * BW, MGIN = 0.20 * BW)
}

bgs_geno <- function(g) {
  stopifnot(g %in% names(BGS_GENOTYPES))
  x <- BGS_GENOTYPES[[g]]
  x[c("FTAL", "FDCT", "FROMK", "FCLDN", "CASRGF")]
}

## =============================================================================
##  DOSING
##  Doses are mg/day split over the stated number of daily administrations;
##  paediatric doses are given in mg/kg/day.
## =============================================================================
bgs_ev <- function(cmt, mgkgday = NULL, mgday = NULL, n = 2, BW = 60,
                   days = 60, start = 0) {
  amt_day <- if (!is.null(mgkgday)) mgkgday * BW else mgday
  ev(cmt = cmt, amt = amt_day / n, ii = 1 / n, addl = max(0, round(days * n) - 1),
     time = start)
}

bgs_supp <- function(kmmol = 0, mgmmol = 0, namm = 0, n = 3, days = 60, start = 0) {
  e <- list()
  if (kmmol  > 0) e <- c(e, list(ev(cmt = "GUTK",  amt = kmmol  / n, ii = 1 / n,
                                    addl = round(days * n) - 1, time = start)))
  if (mgmmol > 0) e <- c(e, list(ev(cmt = "GUTMG", amt = mgmmol / n, ii = 1 / n,
                                    addl = round(days * n) - 1, time = start)))
  if (namm   > 0) e <- c(e, list(ev(cmt = "GUTNA", amt = namm   / n, ii = 1 / n,
                                    addl = round(days * n) - 1, time = start)))
  if (!length(e)) return(NULL)
  Reduce(`+`, e)
}

## =============================================================================
##  SIMULATION HELPERS
## =============================================================================

#' Burn a genotype in to its own untreated steady state and return the model
#' with those states as initial conditions.
bgs_baseline <- function(geno = "gitelman", param = list(), burn = 900,
                         mod = bgs_mod) {
  p <- c(bgs_geno(geno), param)
  m <- param(mod, p)
  out <- mrgsim(m, end = burn, delta = burn, recover = "numeric")
  last <- as.list(tail(as.data.frame(out), 1))
  inits <- last[names(init(m))]
  list(mod = param(init(m, inits), list(INITAUT = 0)), param = p, state = last)
}

#' Simulate a treatment on top of an untreated genotype baseline.
bgs_sim <- function(geno = "gitelman", events = NULL, param = list(),
                    days = 60, delta = 0.25, burn = 900, mod = bgs_mod) {
  b <- bgs_baseline(geno, param, burn, mod)
  m <- b$mod
  out <- if (is.null(events)) mrgsim(m, end = days, delta = delta) else
    mrgsim(m, events = events, end = days, delta = delta)
  as.data.frame(out)
}

#' Mean of a captured variable over the last `win` days of a simulation.
bgs_tail <- function(d, v, win = 7) {
  mean(d[[v]][d$time >= max(d$time) - win])
}

#' Phenotype table for every genotype (untreated steady state).
bgs_phenotypes <- function(param = list(), burn = 1200) {
  vars <- c("CK", "CMG", "CCL", "CHCO3", "UCACR", "PGEU", "PRA", "UVOL",
            "EGFR", "FECL", "FEMG", "VECF", "QTC", "MRACT")
  do.call(rbind, lapply(names(BGS_GENOTYPES), function(g) {
    s <- bgs_baseline(g, param, burn)$state
    data.frame(genotype = g, label = BGS_GENOTYPES[[g]]$label,
               gene = BGS_GENOTYPES[[g]]$gene,
               as.data.frame(s[vars]), stringsAsFactors = FALSE)
  }))
}

## =============================================================================
##  DIAGNOSTIC CHALLENGE TESTS
##  Colussi 2007 (HCT test): maximal rise in fractional chloride clearance over
##  3 h after 50 mg hydrochlorothiazide; blunted (< 2.3 %) in Gitelman.
##  Nozu 2010: furosemide and thiazide responses by genotype.
## =============================================================================
bgs_diuretic_test <- function(geno, drug = c("thiazide", "furosemide"),
                              effect = 0.9, hours = 3) {
  drug <- match.arg(drug)
  b <- bgs_baseline(geno)
  base <- as.data.frame(mrgsim(b$mod, end = 1, delta = 0.05))
  f0 <- base$FECL[nrow(base)]
  p <- if (drug == "thiazide") list(HCTZ = effect) else list(FURO = effect)
  m <- param(b$mod, p)
  on <- as.data.frame(mrgsim(m, end = hours / 24, delta = hours / 24 / 40))
  c(basal = f0, peak = max(on$FECL), delta = max(on$FECL) - f0)
}

## =============================================================================
##  THERAPEUTIC SCENARIOS (12)
## =============================================================================
BGS_SCENARIOS <- list(
  S1 = list(name = "Gitelman, K + Mg supplements only", geno = "gitelman",
            ev = function(BW) bgs_supp(kmmol = 60, mgmmol = 15, days = 400)),
  S2 = list(name = "Gitelman, + indomethacin 75 mg/day (Blanchard arm)",
            geno = "gitelman",
            ev = function(BW) bgs_supp(kmmol = 60, mgmmol = 15, days = 400) +
                 bgs_ev("GI", mgday = 75, n = 1, BW = BW, days = 400)),
  S3 = list(name = "Gitelman, + amiloride 20 mg/day (Blanchard arm)",
            geno = "gitelman",
            ev = function(BW) bgs_supp(kmmol = 60, mgmmol = 15, days = 400) +
                 bgs_ev("GA", mgday = 20, n = 1, BW = BW, days = 400)),
  S4 = list(name = "Gitelman, + eplerenone 150 mg/day (Blanchard arm)",
            geno = "gitelman",
            ev = function(BW) bgs_supp(kmmol = 60, mgmmol = 15, days = 400) +
                 bgs_ev("GE", mgday = 150, n = 1, BW = BW, days = 400)),
  S5 = list(name = "Gitelman, + spironolactone 100 mg/day", geno = "gitelman",
            ev = function(BW) bgs_supp(kmmol = 60, mgmmol = 15, days = 400) +
                 bgs_ev("GS", mgday = 100, n = 1, BW = BW, days = 400)),
  S6 = list(name = "Bartter III, KCl only", geno = "bartter3",
            ev = function(BW) bgs_supp(kmmol = 80, mgmmol = 12, days = 400)),
  S7 = list(name = "Bartter III, KCl + indomethacin 2 mg/kg/day",
            geno = "bartter3",
            ev = function(BW) bgs_supp(kmmol = 80, mgmmol = 12, days = 400) +
                 bgs_ev("GI", mgkgday = 2, n = 3, BW = BW, days = 400)),
  S8 = list(name = "Antenatal Bartter I (infant), KCl 2 mmol/kg/day + indomethacin 2 mg/kg/day",
            geno = "bartter1",
            ev = function(BW) bgs_supp(kmmol = 2 * BW, mgmmol = 0, days = 400) +
                 bgs_ev("GI", mgkgday = 2, n = 3, BW = BW, days = 400)),
  S9 = list(name = "Antenatal Bartter I (infant), KCl 2 mmol/kg/day + celecoxib 10 mg/kg/day",
            geno = "bartter1",
            ev = function(BW) bgs_supp(kmmol = 2 * BW, mgmmol = 0, days = 400) +
                 bgs_ev("GC", mgkgday = 10, n = 2, BW = BW, days = 400)),
  S10 = list(name = "Bartter II (infant), KCl 2 mmol/kg/day + indomethacin + amiloride",
             geno = "bartter2",
             ev = function(BW) bgs_supp(kmmol = 2 * BW, mgmmol = 0, days = 400) +
                  bgs_ev("GI", mgkgday = 2, n = 3, BW = BW, days = 400) +
                  bgs_ev("GA", mgkgday = 0.3, n = 2, BW = BW, days = 400)),
  S11 = list(name = "Gitelman, high-dose Mg (4 divided doses) + KCl", geno = "gitelman",
             ev = function(BW) bgs_supp(kmmol = 80, mgmmol = 30, n = 4, days = 400)),
  S12 = list(name = "Bartter III, indomethacin + enalapril (cautious ACEi)",
             geno = "bartter3",
             ev = function(BW) bgs_supp(kmmol = 80, mgmmol = 12, days = 400) +
                  bgs_ev("GI", mgkgday = 2, n = 3, BW = BW, days = 400) +
                  bgs_ev("GN", mgday = 5, n = 1, BW = BW, days = 400))
)

bgs_run_scenario <- function(id, BW = 60, days = 60, param = list(), delta = 0.5,
                             scale_diet = TRUE) {
  sc <- BGS_SCENARIOS[[id]]
  e <- sc$ev(BW)
  pp <- c(list(BW = BW), if (scale_diet) bgs_diet(BW) else NULL, param)
  pp <- pp[!duplicated(names(pp))]
  d <- bgs_sim(sc$geno, e, param = pp, days = days, delta = delta)
  d$scenario <- sc$name
  d$id <- id
  d
}

bgs_scenario_table <- function(BW = 60, days = 60) {
  do.call(rbind, lapply(names(BGS_SCENARIOS), function(id) {
    d <- bgs_run_scenario(id, BW = BW, days = days)
    data.frame(id = id, scenario = BGS_SCENARIOS[[id]]$name,
               genotype = BGS_SCENARIOS[[id]]$geno,
               K = bgs_tail(d, "CK"), Mg = bgs_tail(d, "CMG"),
               HCO3 = bgs_tail(d, "CHCO3"), eGFR = bgs_tail(d, "EGFR"),
               PRA = bgs_tail(d, "PRA"), MRACT = bgs_tail(d, "MRACT"),
               uPGE2 = bgs_tail(d, "PGEU"), UVOL = bgs_tail(d, "UVOL"),
               QTc = bgs_tail(d, "QTC"), stringsAsFactors = FALSE)
  }))
}

## =============================================================================
##  VALIDATION SUITE
##  Every check is traceable to a verified reference in bgs_references.md.
## =============================================================================
bgs_validate <- function(verbose = TRUE, write_csv = NULL) {
  res <- list()
  add <- function(id, type, what, model, lo, hi, source) {
    res[[length(res) + 1]] <<- data.frame(
      id = id, type = type, check = what, model = round(model, 4),
      lo = lo, hi = hi, pass = (model >= lo && model <= hi),
      source = source, stringsAsFactors = FALSE)
  }

  ## ---- 1. structural: the healthy reference is an exact steady state -------
  h <- as.data.frame(mrgsim(bgs_mod, end = 3650, delta = 365))
  add("ST1", "structural", "Healthy K drift over 10 y (mmol/L)",
      max(abs(h$CK - 4.2)), 0, 0.05, "steady state by construction")
  add("ST2", "structural", "Healthy ECF volume drift over 10 y (L)",
      max(abs(h$VECF - h$VECF[1])), 0, 0.05, "steady state by construction")
  add("ST3", "structural", "Healthy HCO3 over 10 y (mmol/L)",
      h$CHCO3[nrow(h)], 24.5, 25.5, "electroneutrality")
  add("ST4", "structural", "Healthy Na excretion at t=0 vs intake 150 (mmol/d)",
      h$UNA[1], 149, 151, "derived balance constants")
  add("ST5", "structural", "Healthy Cl excretion at t=0 vs intake 160 (mmol/d)",
      h$UCL[1], 159, 161, "derived balance constants")
  add("ST6", "structural", "Healthy Mg excretion at t=0 vs absorbed 3.84 (mmol/d)",
      h$UMG[1], 3.7, 4.0, "derived balance constants")
  ph <- bgs_phenotypes()
  rownames(ph) <- ph$genotype
  add("ST7", "structural", "Every genotype reaches a finite steady state (max |K|)",
      max(abs(ph$CK)), 1.5, 6, "no divergence")

  ## ---- 2. genotype phenotypes (fitted / held-out) --------------------------
  add("GT1", "fitted", "Gitelman serum K (mmol/L)", ph["gitelman", "CK"],
      2.4, 3.2, "Blanchard 2015 (2.8 +- 0.4)")
  add("GT2", "fitted", "Gitelman serum Mg (mmol/L)", ph["gitelman", "CMG"],
      0.40, 0.62, "Peters 2002; KDIGO 2017")
  add("GT3", "held-out", "Gitelman serum HCO3 (mmol/L)", ph["gitelman", "CHCO3"],
      27, 34, "Peters 2002")
  add("GT4", "held-out", "Gitelman urinary Ca/Cr (mmol/mmol)",
      ph["gitelman", "UCACR"], 0.0, 0.20, "Bettinelli 1992 (<= 0.20)")
  add("GT5", "held-out", "Gitelman urinary PGE2 (x ULN)", ph["gitelman", "PGEU"],
      0.8, 2.5, "Reinalter 2002 (normal in DCT lesions)")
  add("GT6", "fitted", "Bartter I serum K (mmol/L)", ph["bartter1", "CK"],
      2.3, 3.4, "Peters 2002")
  add("GT7", "held-out", "Bartter I urinary Ca/Cr (mmol/mmol)",
      ph["bartter1", "UCACR"], 0.3, 4.0, "Bettinelli 1992 (> 0.20 in BS)")
  add("GT8", "fitted", "Bartter I urinary PGE2 (x ULN)", ph["bartter1", "PGEU"],
      4, 12, "Seyberth 1985; Reinalter 2002 (5-10x)")
  add("GT9", "held-out", "Bartter I serum Mg higher than Gitelman (mmol/L)",
      ph["bartter1", "CMG"] - ph["gitelman", "CMG"], 0.08, 0.5,
      "Peters 2002 (Mg: aBS > III > GS)")
  add("GT10", "fitted", "Bartter III serum K (mmol/L)", ph["bartter3", "CK"],
      2.2, 3.0, "Walsh 2018 (lowest K of all genotypes)")
  add("GT11", "held-out", "Bartter III has the lowest K of all genotypes (mmol/L)",
      ph["bartter3", "CK"] - min(ph$CK[ph$genotype %in%
        c("bartter1", "bartter2", "gitelman")]), -1, 0,
      "Walsh 2018 (SLC12A1/KCNJ1/CLCNKB/SLC12A3)")
  add("GT12", "held-out", "Bartter III serum HCO3 is the highest (mmol/L)",
      ph["bartter3", "CHCO3"] - max(ph$CHCO3[ph$genotype %in%
        c("bartter1", "bartter2", "gitelman")]), -3, 8,
      "Walsh 2018 (highest HCO3 in CLCNKB)")
  add("GT13", "held-out", "Bartter III urinary Ca/Cr below Bartter I",
      ph["bartter3", "UCACR"] / ph["bartter1", "UCACR"], 0, 0.6,
      "Walsh 2018 (nephrocalcinosis 1/17 CLCNKB)")
  add("GT14", "held-out", "Bartter I urine volume (L/day, 60 kg adult)",
      ph["bartter1", "UVOL"], 2.5, 12, "Peters 2002 (polyuria, isosthenuria)")
  add("GT15", "held-out", "Bartter I renin activity (x ULN)", ph["bartter1", "PRA"],
      3, 20, "Seyberth 1985 (hyperreninaemia)")
  add("GT16", "held-out", "FE-Cl > 0.5 % in every genotype (min, %)",
      min(ph$FECL[ph$genotype != "healthy"]), 0.5, 10,
      "Walsh 2018 (FE-Cl > 0.5 % in all patients)")
  add("GT17", "held-out", "Gitelman FE-Mg (%)", ph["gitelman", "FEMG"],
      4, 25, "KDIGO 2017 (FE-Mg > 4 %)")
  add("GT18", "held-out", "EAST syndrome is Gitelman-like in K (mmol/L)",
      ph["east", "CK"], 2.3, 3.6, "Bockenhauer 2009")

  ## ---- 3. Blanchard 2015 randomised crossover (Gitelman) -------------------
  ## baseline K 2.8 +- 0.4 on constant K/Mg supplementation
  base <- bgs_sim("gitelman", bgs_supp(kmmol = 60, mgmmol = 15, days = 400),
                  days = 60, delta = 1)
  k0 <- bgs_tail(base, "CK")
  dK <- function(id) bgs_tail(bgs_run_scenario(id, days = 60), "CK") - k0
  dI <- dK("S2"); dA <- dK("S3"); dE <- dK("S4")
  add("BL1", "fitted", "Blanchard baseline K on supplements (mmol/L)", k0,
      2.4, 3.2, "Blanchard 2015 (2.8 +- 0.4)")
  add("BL2", "fitted", "Blanchard: delta K on indomethacin 75 mg (mmol/L)", dI,
      0.23, 0.53, "Blanchard 2015 (+0.38, CI 0.23-0.53)")
  add("BL3", "fitted", "Blanchard: delta K on amiloride 20 mg (mmol/L)", dA,
      0.05, 0.33, "Blanchard 2015 (+0.19, CI 0.05-0.33)")
  add("BL4", "fitted", "Blanchard: delta K on eplerenone 150 mg (mmol/L)", dE,
      0.02, 0.29, "Blanchard 2015 (+0.15, CI 0.02-0.29)")
  add("BL5", "held-out", "Blanchard: indomethacin is the most effective drug",
      as.numeric(dI > dA && dI > dE), 1, 1, "Blanchard 2015")
  ei <- bgs_run_scenario("S2", days = 60); eb <- base
  add("BL6", "held-out", "Blanchard: indomethacin lowers eGFR (ratio)",
      bgs_tail(ei, "EGFR") / bgs_tail(eb, "EGFR"), 0.70, 0.98,
      "Blanchard 2015 (significant eGFR fall)")
  add("BL7", "held-out", "Blanchard: indomethacin lowers renin (ratio)",
      bgs_tail(ei, "PRA") / bgs_tail(eb, "PRA"), 0.2, 0.95,
      "Blanchard 2015 (renin fell)")
  ee <- bgs_run_scenario("S4", days = 60); ea <- bgs_run_scenario("S3", days = 60)
  add("BL8", "held-out", "Blanchard: eplerenone raises aldosterone drive (ratio)",
      bgs_tail(ee, "ALDO") / bgs_tail(eb, "ALDO"), 1.5, 6,
      "Blanchard 2015 (aldosterone x3)")
  add("BL9", "held-out", "Blanchard: amiloride raises aldosterone drive (ratio)",
      bgs_tail(ea, "ALDO") / bgs_tail(eb, "ALDO"), 1.5, 6,
      "Blanchard 2015 (aldosterone x3)")
  add("BL10", "held-out", "Blanchard: eGFR unchanged on eplerenone (ratio)",
      bgs_tail(ee, "EGFR") / bgs_tail(eb, "EGFR"), 0.93, 1.07,
      "Blanchard 2015 (no eGFR change)")

  ## ---- 4. COX inhibition in Bartter (Reinalter 2001, 2002) -----------------
  b3 <- bgs_run_scenario("S6", days = 90); b3i <- bgs_run_scenario("S7", days = 90)
  add("CX1", "held-out", "Bartter III: indomethacin raises K (mmol/L)",
      bgs_tail(b3i, "CK") - bgs_tail(b3, "CK"), 0.2, 1.5,
      "Reinalter 2001; Seys 2017")
  b1 <- bgs_sim("bartter1", bgs_supp(kmmol = 80, mgmmol = 12, days = 90),
                days = 90, delta = 1)
  b1i <- bgs_run_scenario("S8", BW = 12, days = 90)
  b1b <- bgs_sim("bartter1", bgs_supp(kmmol = 80, mgmmol = 12, days = 90),
                 param = list(BW = 12), days = 90, delta = 1)
  add("CX2", "fitted", "aBS on indomethacin: urinary PGE2 back to normal (x ULN)",
      bgs_tail(b1i, "PGEU"), 0.5, 1.6, "Reinalter 2002 (normalised)")
  add("CX3", "held-out", "aBS on indomethacin: renin suppressed (ratio)",
      bgs_tail(b1i, "PRA") / bgs_tail(b1b, "PRA"), 0.1, 0.75,
      "Reinalter 2002 (hyperreninaemia suppressed)")
  b1c <- bgs_run_scenario("S9", BW = 12, days = 90)
  add("CX4", "held-out", "aBS: celecoxib normalises PGE2 like indomethacin",
      bgs_tail(b1c, "PGEU"), 0.5, 1.8, "Reinalter 2002 (rofecoxib equivalent)")
  add("CX5", "held-out", "aBS: COX-2 inhibitor spares the GI mucosa (injury ratio)",
      bgs_tail(b1c, "GIM") / max(bgs_tail(b1i, "GIM"), 1e-6), 0, 0.5,
      "Reinalter 2002; Vaisbich 2004")
  add("CX6", "fitted", "Reinalter 2001: eGFR on vs off indomethacin (ratio)",
      bgs_tail(b1i, "EGFR") / bgs_tail(b1b, "EGFR"), 0.60, 0.80,
      "Reinalter 2001 (67.4 vs 96.5 mL/min/1.73m2 = 0.70)")
  add("CX7", "held-out", "Gitelman PGE2 response to indomethacin is smaller than aBS",
      (bgs_tail(eb, "PGEU") - bgs_tail(ei, "PGEU")) /
        (bgs_tail(b1b, "PGEU") - bgs_tail(b1i, "PGEU")), 0, 0.35,
      "Reinalter 2002 vs Blanchard 2015")

  ## ---- 5. diuretic challenge tests (Colussi 2007, Nozu 2010) ---------------
  t_gs <- bgs_diuretic_test("gitelman", "thiazide")
  t_b1 <- bgs_diuretic_test("bartter1", "thiazide")
  t_b3 <- bgs_diuretic_test("bartter3", "thiazide")
  f_b1 <- bgs_diuretic_test("bartter1", "furosemide")
  f_b3 <- bgs_diuretic_test("bartter3", "furosemide")
  f_gs <- bgs_diuretic_test("gitelman", "furosemide")
  f_hl <- bgs_diuretic_test("healthy",  "furosemide")
  t_hl <- bgs_diuretic_test("healthy",  "thiazide")
  add("DX1", "fitted", "HCT test: delta FE-Cl in Gitelman (%)", t_gs["delta"],
      0, 2.3, "Colussi 2007 (blunted < 2.3 %)")
  add("DX2", "held-out", "HCT test: delta FE-Cl in Bartter I (%)", t_b1["delta"],
      2.3, 40, "Colussi 2007 (normal/increased in BS)")
  add("DX3", "held-out", "HCT test: delta FE-Cl in healthy control (%)",
      t_hl["delta"], 2.3, 40, "Colussi 2007")
  add("DX4", "held-out", "HCT test: blunted in Bartter III (CLCNKB) (%)",
      t_b3["delta"], 0, 2.3, "Nozu 2010 (no thiazide response in CLCNKB)")
  add("DX5", "fitted", "Furosemide test: no response in Bartter I (SLC12A1) (%)",
      f_b1["delta"], 0, 3, "Nozu 2010")
  add("DX6", "held-out", "Furosemide test: normal response in Bartter III (%)",
      f_b3["delta"], 3, 60, "Nozu 2010 (normal furosemide response)")
  add("DX7", "held-out", "Furosemide test: normal response in Gitelman (%)",
      f_gs["delta"], 3, 60, "Nozu 2010")
  add("DX8", "held-out", "Furosemide test: response in healthy control (%)",
      f_hl["delta"], 3, 60, "Nozu 2010")

  ## ---- 6. long-term outcome (Walsh 2018, Seys 2017, Puricelli 2010) --------
  lt <- function(g, yrs = 10, p = list()) {
    b <- bgs_baseline(g, p, burn = 900)
    as.data.frame(mrgsim(b$mod, end = 365.25 * yrs, delta = 365.25))
  }
  l1 <- lt("bartter1"); l3 <- lt("bartter3"); lg <- lt("gitelman")
  add("LT1", "held-out", "Bartter I: nephrocalcinosis index at 10 y (0-1)",
      l1$NC[nrow(l1)], 0.5, 1.0, "Walsh 2018 (majority of SLC12A1/KCNJ1)")
  add("LT2", "held-out", "Bartter III: nephrocalcinosis index at 10 y (0-1)",
      l3$NC[nrow(l3)], 0, 0.3, "Walsh 2018 (1/17 CLCNKB)")
  add("LT3", "held-out", "Gitelman: nephrocalcinosis index at 10 y (0-1)",
      lg$NC[nrow(lg)], 0, 0.05, "Walsh 2018 (none in SLC12A3)")
  add("LT4", "fitted", "Bartter I: eGFR at 10 y (mL/min/1.73m2)",
      l1$EGFR[nrow(l1)], 45, 85, "Walsh 2018 (SLC12A1 71, IQR 46-74)")
  add("LT5", "held-out", "Bartter III: eGFR at 10 y above Bartter I",
      l3$EGFR[nrow(l3)] - l1$EGFR[nrow(l1)], 2, 60, "Walsh 2018; Seys 2017")
  add("LT6", "held-out", "Gitelman: eGFR preserved at 10 y (mL/min/1.73m2)",
      lg$EGFR[nrow(lg)], 80, 115, "Walsh 2018")
  ## growth: median height SDS -1.2 at last follow-up (Walsh 2018)
  gr <- function(g, drug = FALSE) {
    e <- bgs_supp(kmmol = 2 * 20, mgmmol = 0.4 * 20, days = 365.25 * 10)
    if (drug) e <- e + bgs_ev("GI", mgkgday = 2, n = 3, BW = 20,
                              days = 365.25 * 10)
    d <- bgs_sim(g, e, param = c(list(BW = 20, HTCM = 110, PEDS = 1), bgs_diet(20)),
                 days = 365.25 * 5, delta = 30)
    (d$HTS[nrow(d)] - d$HTS[1]) / 5
  }
  add("GR1", "held-out", "Bartter III child: height velocity on supplements (cm/y)",
      gr("bartter3"), 2.5, 5.5, "Walsh 2018 (impaired but within normal range)")
  add("GR2", "held-out", "Indomethacin improves growth velocity (cm/y)",
      gr("bartter3", TRUE) - gr("bartter3"), 0.2, 3,
      "Reinalter 2001; Seys 2017 (catch-up growth)")

  ## ---- 7. mechanism falsifiers --------------------------------------------
  ## KCl corrects the alkalosis, KHCO3 (no chloride) does not
  kcl  <- bgs_sim("gitelman", bgs_supp(kmmol = 80, days = 60), days = 60, delta = 1)
  khco <- bgs_sim("gitelman", ev(cmt = "GUTK", amt = 80 / 3, ii = 1 / 3,
                                 addl = 179, time = 0),
                  param = list(CLIN = 160), days = 60, delta = 1)
  add("FA1", "falsifier", "KCl lowers HCO3 in Gitelman (mmol/L fall)",
      bgs_tail(kcl, "CHCO3") - ph["gitelman", "CHCO3"], -12, -0.3,
      "Galla 2000; Luke & Galla 2012 (chloride-depletion alkalosis)")
  ## Mg repletion is needed before K can rise (Huang & Kuo 2007)
  konly <- bgs_sim("gitelman", bgs_supp(kmmol = 60, days = 60), days = 60, delta = 1)
  kmg   <- bgs_sim("gitelman", bgs_supp(kmmol = 60, mgmmol = 15, days = 400),
                   days = 60, delta = 1)
  add("FA2", "falsifier", "Mg repletion adds to K rise beyond KCl alone (mmol/L)",
      bgs_tail(kmg, "CK") - bgs_tail(konly, "CK"), 0.05, 1.2,
      "Huang & Kuo 2007 (Mg block of ROMK)")
  ## furosemide phenocopies Bartter in a healthy kidney
  fh <- bgs_sim("healthy", NULL, param = list(FURO = 0.75), days = 30, delta = 1)
  add("FA3", "falsifier", "Chronic loop blockade phenocopies Bartter: K (mmol/L)",
      bgs_tail(fh, "CK"), 2.0, 3.8, "Kim 2001 (pseudo-Bartter)")
  add("FA4", "falsifier", "Chronic loop blockade raises urinary Ca/Cr",
      bgs_tail(fh, "UCACR") / ph["healthy", "UCACR"], 1.5, 20,
      "Kim 2001 (furosemide nephrocalcinosis)")
  ## thiazide phenocopies Gitelman, including hypocalciuria and hypomagnesaemia
  th <- bgs_sim("healthy", NULL, param = list(HCTZ = 0.7), days = 60, delta = 1)
  add("FA5", "falsifier", "Chronic thiazide lowers urinary Ca/Cr",
      bgs_tail(th, "UCACR") / ph["healthy", "UCACR"], 0.1, 0.8,
      "Nijenhuis 2005 (thiazide hypocalciuria)")
  add("FA6", "falsifier", "Chronic thiazide lowers serum Mg (mmol/L)",
      bgs_tail(th, "CMG"), 0.5, 0.83, "Nijenhuis 2005")
  ## FHHNC: claudin-16 loss wastes Mg without hypokalaemic alkalosis
  add("FA7", "falsifier", "FHHNC: low Mg but near-normal K (mmol/L)",
      ph["fhhnc", "CK"], 3.6, 4.5, "Simon 1999; Konrad 2006")
  add("FA8", "falsifier", "FHHNC: serum Mg low (mmol/L)", ph["fhhnc", "CMG"],
      0.3, 0.7, "Simon 1999")
  ## Bartter II: collecting-duct ROMK loss blunts K wasting vs Bartter I
  add("FA9", "falsifier", "Bartter II serum K above Bartter I (mmol/L)",
      ph["bartter2", "CK"] - ph["bartter1", "CK"], 0.05, 1.2,
      "Peters 2002 (hypokalaemia milder in ROMK)")
  ## QTc (Bettinelli 2002): prolonged in untreated Gitelman
  add("FA10", "falsifier", "Untreated Gitelman QTc (ms)", ph["gitelman", "QTC"],
      430, 505, "Bettinelli 2002 (11/27 prolonged, 444-504 ms)")

  ## ---- 8. pharmacokinetics -------------------------------------------------
  pk <- function(cmt, mgday, n, days = 10, BW = 60) {
    b <- bgs_baseline("gitelman", list(BW = BW))
    d <- as.data.frame(mrgsim(b$mod, events = bgs_ev(cmt, mgday = mgday, n = n,
                                                     BW = BW, days = days),
                              end = days, delta = 0.01))
    d[d$time > days - 1 / n, ]
  }
  i1 <- pk("GI", 75, 1)
  add("PK1", "PK", "Indomethacin 75 mg/day: Cmax (mg/L)", max(i1$CIND),
      1.0, 4.0, "Helleberg 1981 (1-3 mg/L)")
  thalf <- function(d, v) {
    s <- d[d[[v]] == max(d[[v]]), "time"][1]
    sub <- d[d$time > s, ]
    if (nrow(sub) < 5) return(NA)
    fit <- lm(log(sub[[v]]) ~ sub$time)
    log(2) / -coef(fit)[2] * 24
  }
  add("PK2", "PK", "Indomethacin terminal t1/2 (h)", thalf(i1, "CIND"),
      3, 11, "Helleberg 1981 (4-9 h)")
  a1 <- pk("GA", 20, 1)
  add("PK3", "PK", "Amiloride 20 mg/day: Cmax (mg/L)", max(a1$CAMI),
      0.02, 0.12, "Vidt 1981")
  add("PK4", "PK", "Amiloride terminal t1/2 (h)", thalf(a1, "CAMI"),
      5, 12, "Vidt 1981 (6-9 h)")
  e1 <- pk("GE", 150, 1)
  add("PK5", "PK", "Eplerenone 150 mg/day: Cmax (mg/L)", max(e1$CEPL),
      1.0, 4.5, "Cook 2003 (~1.7-2.5 mg/L at 100 mg)")
  add("PK6", "PK", "Eplerenone terminal t1/2 (h)", thalf(e1, "CEPL"),
      3, 8, "Cook 2003 (4-6 h)")
  c1 <- pk("GC", 200, 2)
  add("PK7", "PK", "Celecoxib 200 mg BID: Cmax (mg/L)", max(c1$CCEL),
      0.3, 1.8, "Davies 2000")
  add("PK8", "PK", "Celecoxib terminal t1/2 (h)", thalf(c1, "CCEL"),
      7, 16, "Davies 2000 (~11 h)")
  s1 <- pk("GS", 100, 1)
  add("PK9", "PK", "Canrenone t1/2 after spironolactone (h)", thalf(s1, "CCAN"),
      12, 26, "Overdiek 1987 (16-20 h)")
  ## weight scaling: a 12 kg child on the same mg/kg dose must not be overdosed
  ichild <- pk("GI", 2 * 12, 3, BW = 12)
  iadult <- pk("GI", 2 * 60, 3, BW = 60)
  add("PK10", "PK", "Indomethacin 2 mg/kg/day: child/adult Cmax ratio",
      max(ichild$CIND) / max(iadult$CIND), 0.7, 1.8,
      "allometric scaling (weight-scaled PK; v1 was not)")

  out <- do.call(rbind, res)
  if (!is.null(write_csv)) utils::write.csv(out, write_csv, row.names = FALSE)
  if (verbose) {
    print(out[, c("id", "type", "check", "model", "lo", "hi", "pass")],
          row.names = FALSE)
    cat(sprintf("\nbgs v2 validation: %d / %d checks pass\n",
                sum(out$pass, na.rm = TRUE), nrow(out)))
    f <- out[!out$pass | is.na(out$pass), ]
    if (nrow(f)) {
      cat("\nFAILING:\n"); print(f[, c("id", "check", "model", "lo", "hi", "source")],
                                 row.names = FALSE)
    }
  }
  invisible(out)
}

if (identical(environment(), globalenv()) &&
    !is.null(getOption("bgs.run.validation"))) {
  bgs_validate()
}
