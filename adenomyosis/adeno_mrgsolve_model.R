## =============================================================================
## Adenomyosis (자궁선근증) — QSP model v2, mrgsolve ODE implementation
## -----------------------------------------------------------------------------
## Validated 2026-12-10 (see adeno_validation_report.md). Time unit: DAYS.
## t = 0 is the first day of a menstrual cycle; menses occupy days 0-5 of each
## CYCLE-day cycle (clock = fmod(t, CYCLE)).
##
## 40 ODE states in 7 blocks
##   A  Drug PK (oral depot + central, apparent CL/F and V/F)
##      relugolix GUT_REL C_REL · elagolix GUT_ELA C_ELA · linzagolix GUT_LNZ
##      C_LNZ · leuprolide depot (burst LEU_B, slow LEU_S) C_LEU · dienogest
##      GUT_DNG C_DNG · LNG-IUS reservoir IUS + systemic C_LNG · letrozole
##      GUT_LET C_LET · mifepristone GUT_MIF C_MIF · ibuprofen GUT_IBU C_IBU ·
##      tranexamic acid GUT_TXA C_TXA · oral estrogen (E2 / EE) ABE ·
##      oral progestin (NETA equivalent) PGN
##   B  HPO axis: GnRH-receptor availability RGN (agonist desensitisation),
##      LH, FSH (relative), cycle-mean serum E2, ovulatory fraction OVU
##   C  Uterus: eutopic endometrium ENDO, normal uterine body UTN (mL),
##      adenomyotic glandular-stromal lesion LES (mL), peri-lesional
##      myometrial hypertrophy HYP (mL)
##   D  Lesion biology: aromatase AROM, COX-2/PGE2 PG, nerve fibre density
##      NFD, central sensitisation CS
##   E  Bleeding and iron: cumulative menstrual blood loss BLC (mL), body
##      iron stores FE (mg), haemoglobin HB (g/dL)
##   F  Bone: lumbar spine BMD (% change from baseline)
##
## The untreated presenting state is an exact steady state (all targets are
## normalised to the presenting values; HB and FE are solved in $MAIN by
## bisection); only the menstrual-window blood loss makes HB/FE periodic.
##
## Dosing (amounts, mg): GUT_* oral, LEU_B/LEU_S leuprolide depot split by
## adeno_events(), IUS = 52 mg LNG-IUS reservoir, ABE = estradiol mg
## (EE handled as E2-equivalent mg), PGN = norethindrone-acetate mg equivalent.
##
## Parameter provenance tags: [LIT] literature value, [CAL] calibrated to the
## target named in adeno_validate(), [ASSUMED] structural assumption.
## Educational / research use only.
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
})

adeno_alg <- '
// ---------------- A  PK -------------------------------------------------------
REL_IUS = 1000.0 * KREL_IUS * IUS;                // ug/day released in utero

CREL = fmax(C_REL, 0.0) / V_REL;
CELA = fmax(C_ELA, 0.0) / V_ELA;
CLNZ = fmax(C_LNZ, 0.0) / V_LNZ;
CLEU = fmax(C_LEU, 0.0) / V_LEU;
CDNG = fmax(C_DNG, 0.0) / V_DNG;
CLET = fmax(C_LET, 0.0) / V_LET;
CMIF = fmax(C_MIF, 0.0) / V_MIF;
CIBU = fmax(C_IBU, 0.0) / V_IBU;
CTXA = fmax(C_TXA, 0.0) / V_TXA;
CLNG_pg = fmax(C_LNG, 0.0) / V_LNG * 1e6;                    // pg/mL

// ---------------- B  HPO axis -------------------------------------------------
iREL = IMAX_ANT * pow(CREL, H_ANT) / (pow(CREL, H_ANT) + pow(IC50_REL, H_ANT));
iELA = IMAX_ANT * pow(CELA, H_ANT) / (pow(CELA, H_ANT) + pow(IC50_ELA, H_ANT));
iLNZ = IMAX_ANT * pow(CLNZ, H_ANT) / (pow(CLNZ, H_ANT) + pow(IC50_LNZ, H_ANT));
IANT = 1.0 - (1.0 - iREL) * (1.0 - iELA) * (1.0 - iLNZ);
OCC_LEU = CLEU / (CLEU + EC50_LEU);
DRIVE = RGN * ((1.0 - IANT) + EF_LEU * OCC_LEU);
// progestin occupancies
oDNG  = CDNG / (CDNG + EC50_DNG);
oPGN  = fmax(PGN, 0.0) / (fmax(PGN, 0.0) + EC50_PGN);
oLNGs = CLNG_pg / (CLNG_pg + EC50_LNGS);
oMIF  = CMIF / (CMIF + EC50_MIF);
PCEN  = 1.0 - (1.0 - oDNG) * (1.0 - oPGN) * (1.0 - oLNGs);   // central progestin
E2EX  = C_ABE * fmax(ABE, 0.0);                                          // exogenous E2-eq (pg/mL)
E2FB  = E2 + E2EX;
FBK   = pow(E2B / (E2FB > 1 ? E2FB : 1), NFB);
if (FBK > 4) FBK = 4;
LHT  = DRIVE * FBK / (1.0 + APC * PCEN);
iAROM_LET = 0.98 * CLET / (CLET + IC50_LET);
iAROM_OV = IMAX_LETOV * CLET / (CLET + IC50_LET);
FSHh = pow(FSH > 0 ? FSH : 0, HF);
OVE  = FSHh / (pow(F50, HF) + FSHh) * (pow(F50, HF) + 1.0);
E2T  = E2MIN + (E2B - E2MIN) * OVE * (1.0 - iAROM_OV) * (1.0 - MENO);
LHh = pow(LH > 0 ? LH : 0, 3);
OVT = LHh / (pow(LH50_OV, 3) + LHh) * (pow(LH50_OV, 3) + 1.0);
if (OVT > 1) OVT = 1;
OVT = OVT * (1.0 - oDNG) * (1.0 - oPGN) * (1.0 - oLNGs) * (1.0 - oMIF) * (1.0 - MENO);

// ---------------- C  uterus -------------------------------------------------
LNG_ENDO = REL_IUS / (REL_IUS + EC50_IUSL);
LNG_MYO  = REL_IUS / (REL_IUS + EC50_IUSM);
E2TIS = E2 + E2EX;
HE    = E2TIS / (E2TIS + EH50);
PENDO = 1.0 - (1.0 - oDNG) * (1.0 - oPGN) * (1.0 - LNG_ENDO) * (1.0 - 0.5 * oLNGs);
ENDOT = (HE / HE0) * (1.0 - EP_ENDO * PENDO) * (1.0 - EMIF_ENDO * oMIF) * (1.0 - HYST);
// intralesional estrogen: serum + local aromatase (letrozole inhibits both)
AROMACT = AROM * (1.0 - iAROM_LET);
LE2 = E2TIS + LOC0 * AROMACT;
G   = pow(LE2, NG) / (pow(LE2, NG) + pow(EG50, NG));
PLES = (1.0 - PRRES) * (1.0 - (1.0 - oDNG) * (1.0 - oPGN) * (1.0 - LNG_MYO) * (1.0 - oLNGs));
PROLIF = (G / G0) * (1.0 - EPL * PLES) * (1.0 - DEVASC);
APOPT  = 1.0 + EMIF_LES * oMIF + EAP_P * PLES;
LESr = LES / LES0;
HYPT = HYP0 * pow(LESr > 0 ? LESr : 0, 0.5) * pow(G / G0, 0.5);

// ---------------- D  lesion biology -------------------------------------------
PGT = pow(LE2 / LE2_0, AE_PG) * (0.5 + 0.5 * LESr);
INS = CIBU / (CIBU + IC50_IBU);
PGACT = PG * (1.0 - INS);
SHED = ENDO * (0.4 + 0.6 * OVU);
LCYC = pow(LESr > 0 ? LESr : 0, 0.7) * pow(G / G0, 0.5) * (0.25 + 0.75 * OVU) * (1.0 - 0.5 * DEVASC);

// ---------------- E  bleeding and iron ------------------------------------------
CLK = fmod(TNOW, CYCLE);
MW  = (CLK < MENSD) ? 1.0 : 0.0;
MBLCAP = pow(ENDO > 0 ? ENDO : 0, 1.6) * (0.35 + 0.65 * OVU) *
                (MBLN + (MBL0 - MBLN) * pow(LESr > 0 ? LESr : 0, AM_LES) * pow(PG, 0.3)) * (1.0 - 0.5 * DEVASC);
SPOT = BTB * PENDO * fmax(1.0 - ENDO, 0.0) * (1.0 - HYST);
SHEDP = pow(fmax(MBLCAP, 0.0) / MBL0, 0.5);
DYSR = DYS0 * (WE * SHEDP + (1.0 - WE) * LCYC + WSP * SPOT / BTB) * pow(PGACT, 0.8) * pow(NFD, 0.5);
NMPR = NMPP0 * pow(LESr > 0 ? LESr : 0, 0.5) * pow(PGACT, 0.5) * pow(NFD, 0.7);
if (HYST > 0.5) { DYSR = 0; NMPR = NMPP0 * 0.15 * NFD; }
NOC = (DYSR + NMPR) / (DYS0 + NMPP0);
FTXA = 1.0 - ETXA * CTXA / (CTXA + EC50_TXA);
FNS  = 1.0 - ENS_MBL * INS;
BLR  = (MW * MBLCAP / MENSD * FTXA * FNS + SPOT) * (1.0 - HYST);
BVd = 0.70 * WT;
ABS = AMAX_FE * KH_FE / (KH_FE + (FE > 0 ? FE : 0));
PROD = PMAX_HB * (BVd / 45.5) * (FE > 0 ? FE : 0) / ((FE > 0 ? FE : 0) + KF_HB) * pow(HBN / HB, NE_HB);
DEST = HB * BVd / 120.0;
LOSS = HB * BLR / 100.0;                         // g Hb lost per day

// ---------------- F  bone -------------------------------------------------------
E2BONE = E2 + E2EX + C_NETAB * K_PGN * PGN;
PSI = 1.0 / (1.0 + pow(E2BONE / EB50, NB));
'

adeno_code <- '
$PROB Adenomyosis QSP model v2 — days, t = 0 first day of menses

$PARAM @annotated
// ---- patient / presenting disease ------------------------------------------
WT       : 65    : body weight (kg)
UV0      : 150   : presenting uterine volume (mL) [Sheng 2009 114; Che 2023 ~140; Donnez 2021 333]
UVN      : 70    : normal (non-adenomyotic) uterine volume (mL) [ASSUMED parous premenopausal]
FHYP     : 0.6   : share of the excess volume that is myometrial hypertrophy (rest = lesion) [CAL volume time course]
MBL0     : 140   : presenting menstrual blood loss (mL/cycle) [HMB > 80 mL, Hallberg 1966]
MBLN     : 35    : normal menstrual blood loss (mL/cycle) [LIT Hallberg 1966]
DYS0     : 7.2   : presenting dysmenorrhoea VAS (0-10)
NMPP0    : 3.5   : presenting non-menstrual pelvic pain (0-10)
JZ0      : 14    : presenting junctional-zone thickness (mm) [> 12 mm, Reinhold 1996]
CA0      : 80    : presenting CA125 (U/mL)
EHP0     : 55    : presenting EHP-30 total (0-100, lower better)
PRRES    : 0.5   : lesional progesterone resistance (fraction of PR signal lost)
CYCLE    : 28    : cycle length (days)
MENSD    : 5     : menses duration (days)
E2B      : 110   : cycle-mean serum estradiol untreated (pg/mL)
INIT_MAIN : 1    : 1 = presenting state from $MAIN, 0 = from init()
HYST     : 0     : 1 = after hysterectomy (ovaries conserved)
PLAC     : 0     : placebo/expectation effect on reported pain (fraction, trial runs)
MENO     : 0     : 1 = ovarian failure (natural menopause scenario)
DEVASC   : 0     : persistent devascularisation after UAE (0.5) or HIFU (0.3) [ASSUMED]
PLAC_T   : 14    : onset time constant of the placebo effect (d)
// ---- A  PK ------------------------------------------------------------------
KA_REL   : 24    : relugolix ka (1/d) [label tmax ~2 h]
CL_REL   : 4800  : relugolix CL/F (L/d) [ASSUMED from label AUC ~200 ng.h/mL at 40 mg]
V_REL    : 7200  : relugolix V/F (L) [effective t1/2 ~25 h, label]
KA_ELA   : 48    : elagolix ka (1/d) [Ng 2017 tmax 1-1.5 h]
CL_ELA   : 2950  : elagolix CL/F (L/d) [label 123 L/h]
V_ELA    : 850   : elagolix V/F (L) [CAL t1/2 4-6 h, Ng 2017]
KA_LNZ   : 12    : linzagolix ka (1/d) [ASSUMED tmax ~2 h]
CL_LNZ   : 10.1  : linzagolix CL/F (L/d) [LIT Pohl 2022 0.422 L/h]
V_LNZ    : 9.1   : linzagolix V/F (L) [ASSUMED t1/2 ~15 h]
FB_LEU   : 0.2   : leuprolide depot burst fraction (used by adeno_events) [CAL Periti 2002 Cmax]
KB_LEU   : 24    : burst release (1/d) [CAL Cmax at ~4 h]
KS_LEU   : 0.045 : sustained depot release (1/d) [CAL Periti 2002 plateau 4 wk]
CL_LEU   : 200   : leuprolide CL (L/d) [LIT Periti 2002 ~8 L/h]
V_LEU    : 27    : leuprolide V (L) [LIT Periti 2002]
KA_DNG   : 24    : dienogest ka (1/d) [label tmax 1.5 h]
F_DNG    : 0.91  : dienogest F [LIT label]
CL_DNG   : 80    : dienogest CL (L/d) [LIT label, t1/2 9-10 h]
V_DNG    : 46    : dienogest V (L)
KREL_IUS : 0.000385 : LNG-IUS release constant (1/d): 52 mg -> 20 ug/d, ~10 ug/d at 5 y [LIT label]
CL_LNG   : 110   : LNG plasma CL (L/d) [CAL ~180 pg/mL at 20 ug/d]
V_LNG    : 100   : LNG V (L)
KA_LET   : 24    : letrozole ka (1/d)
CL_LET   : 50    : letrozole CL/F (L/d) [LIT ~2.1 L/h]
V_LET    : 120   : letrozole V/F (L) [LIT 1.9 L/kg]
KA_MIF   : 12    : mifepristone ka (1/d)
CL_MIF   : 60    : mifepristone CL/F (L/d) [ASSUMED t1/2 ~27 h]
V_MIF    : 100   : mifepristone V/F (L) [ASSUMED]
KA_IBU   : 48    : ibuprofen ka (1/d)
CL_IBU   : 84    : ibuprofen CL/F (L/d) [LIT 3.5 L/h]
V_IBU    : 10    : ibuprofen V/F (L) [t1/2 2 h]
KA_TXA   : 24    : tranexamic acid ka (1/d)
F_TXA    : 0.45  : tranexamic acid F [LIT Pilbrant 1981]
CL_TXA   : 158   : tranexamic acid CL (L/d) [LIT ~110 mL/min]
V_TXA    : 15    : tranexamic acid V (L)
K_ABE    : 1     : oral estrogen pool elimination (1/d) [ASSUMED E2/E1S reservoir]
C_ABE    : 25.3  : serum E2 per mg in ABE (pg/mL/mg): 1 mg/d adds 25.3 pg/mL [CAL Lukes 2023]
K_PGN    : 2     : oral progestin elimination (1/d)
// ---- B  HPO axis ------------------------------------------------------------
IC50_REL : 0.00048 : relugolix IC50 for GnRH signal (mg/L) [CAL Lukes 2023 E2 6.2 pg/mL]
IC50_ELA : 0.0181  : elagolix IC50 (mg/L) [CAL label/Ng 2017 E2 42 vs 12 pg/mL]
IC50_LNZ : 5.0     : linzagolix IC50 on GnRH signal (mg/L) [CAL Donnez 2021 E2; cf. Pohl 2022 E2 AUC50 = 7 mg/L average]
H_ANT    : 1.72    : antagonist Hill coefficient [CAL elagolix 150 QD vs 200 BID]
IMAX_ANT : 0.9862  : maximal antagonist inhibition [CAL relugolix 40 mg E2]
EC50_LEU : 0.0001  : leuprolide receptor EC50 (mg/L = 0.1 ng/mL) [ASSUMED]
EF_LEU   : 4       : agonist flare gain [CAL flare E2 rise]
KINT_LEU : 1.5     : agonist-driven receptor loss (1/d) [CAL suppression by wk 3]
KREC_GN  : 0.035   : receptor recovery (1/d) [ASSUMED]
NFB      : 0.45    : E2 negative feedback exponent on gonadotropins [ASSUMED]
APC      : 1.6     : central progestin suppression of gonadotropins [CAL dienogest E2]
K_LH     : 8       : LH turnover (1/d)
K_FSH    : 3       : FSH turnover (1/d)
K_E2     : 1.5     : follicular E2 response (1/d)
E2MIN    : 5       : non-ovarian estradiol (pg/mL)
F50      : 1.0     : FSH (relative) for half-maximal ovarian E2 [CAL]
HF       : 2.0     : Hill coefficient ovarian E2 vs FSH [CAL]
IC50_LET : 0.003   : letrozole aromatase IC50 (mg/L ~ 10 nM) [LIT]
IMAX_LETOV: 0.86   : maximal letrozole inhibition of ovarian E2 output (FSH-driven recruitment compensates) [CAL Badawy 2012 volume]
K_OVU    : 0.07    : ovulatory-fraction turnover (1/d)
LH50_OV  : 0.6     : LH (relative) for half ovulation
EC50_DNG : 0.003   : dienogest PR EC50 (mg/L) [CAL Klipping 2012: 1 mg/d blocks ovulation]
EC50_PGN : 0.2     : NETA-equivalent progestin EC50 (mg in PGN) [ASSUMED]
EC50_LNGS: 800     : systemic LNG EC50 for central effect (pg/mL) [CAL ovulation kept in most]
EC50_MIF : 0.006   : mifepristone PR EC50 (mg/L) [CAL Che 2023 amenorrhoea]
// ---- C  uterus ------------------------------------------------------------
K_ENDO   : 0.12    : endometrial turnover (1/d)
EH50     : 45      : E2 for half-maximal endometrial proliferation (pg/mL)
EP_ENDO  : 0.85    : maximal progestin atrophy of endometrium
EC50_IUSL: 1.0     : LNG release for half endometrial effect (ug/d) [ASSUMED local]
EC50_IUSM: 2.63     : LNG release for half effect in deeper myometrium (ug/d) [CAL Sheng 2009]
EMIF_ENDO: 0.9     : mifepristone antiproliferative effect on endometrium [CAL Che 2023]
KD_LES   : 0.0172  : lesion apoptosis/turnover (1/d) [CAL Badawy 2012 / Donnez 2021]
KAPPA    : 2.2     : lesion carrying capacity / presenting lesion [ASSUMED]
EG50     : 37.4    : intralesional E2 for half-maximal lesion growth (pg/mL) [CAL]
NG       : 5.9     : Hill coefficient lesion growth (steep threshold) [CAL]
EPL      : 0.668    : maximal progestin antiproliferative effect on lesion [CAL]
EAP_P    : 0.188    : progestin pro-apoptotic effect (fraction) [CAL]
EMIF_LES : 1.0     : mifepristone pro-apoptotic effect [CAL Che 2023 uterine volume]
K_HYP    : 0.0203   : hypertrophy turnover (1/d) [CAL]
K_UTN    : 0.03    : normal uterine body turnover (1/d)
// ---- D  lesion biology / pain -------------------------------------------------
LOC0     : 21.6    : local aromatase E2 contribution untreated (pg/mL-eq) [CAL]
K_AROM   : 0.1     : aromatase turnover (1/d)
APG      : 1.0     : PGE2 induction of aromatase (Bulun loop)
K_PG     : 0.3     : COX-2/PGE2 turnover (1/d)
AE_PG    : 0.5     : COX-2 elasticity to intralesional E2
IC50_IBU : 6       : ibuprofen COX IC50 (mg/L total) [ASSUMED]
ENS_MBL  : 0.3     : maximal NSAID reduction of menstrual blood loss [CAL Cochrane 2019]
K_NFD    : 0.012   : nerve fibre density turnover (1/d)
K_CS     : 0.006   : central sensitisation turnover (1/d)
WE       : 0.5     : share of dysmenorrhoea from eutopic shedding (rest lesion)
WSP      : 0.35    : pain weight of progestin breakthrough bleeding [CAL dienogest Refaat 2026]
// ---- E  bleeding / iron -----------------------------------------------------
AM_LES   : 0.8     : MBL elasticity to lesion volume
ETXA     : 0.65    : maximal TXA reduction of menstrual blood loss [CAL Lukes 2010]
EC50_TXA : 5       : TXA EC50 (mg/L) [ASSUMED]
BTB      : 0.25    : progestin breakthrough spotting at full occupancy (mL/d) [ASSUMED]
BASAL_FE : 0.8     : basal iron loss (mg/d) [LIT]
AMAX_FE  : 5       : maximal iron absorption (mg/d) [ASSUMED]
KH_FE    : 100     : iron stores for half-maximal absorption (mg)
PMAX_HB  : 8.7     : maximal Hb production per 45.5 dL blood (g/d) [CAL]
KF_HB    : 211     : iron stores for half-maximal erythropoiesis (mg) [CAL]
HBN      : 13.3    : healthy Hb (g/dL)
IRON     : 0       : absorbed iron from supplementation (mg/d); oral ferrous sulfate ~ 6-10 [ASSUMED]
NE_HB    : 2       : EPO response exponent
// ---- F  bone -----------------------------------------------------------------
KB_BMD   : 0.0201  : maximal BMD loss rate (%/d) [CAL Hornstein 1998, Giudice 2022]
EB50     : 34      : E2 threshold for bone protection (pg/mL) [CAL; estrogen threshold, Barbieri 1992]
NB       : 6.9     : Hill coefficient bone (steep threshold) [CAL]
KR_BMD   : 0.0012  : recovery toward baseline (1/d) [ASSUMED]
C_NETAB  : 25      : bone E2-equivalent of NETA (pg/mL per mg/d) [CAL Hornstein 1998 NETA 5 mg]

$CMT @annotated
GUT_REL : relugolix gut (mg)
C_REL   : relugolix central (mg)
GUT_ELA : elagolix gut (mg)
C_ELA   : elagolix central (mg)
GUT_LNZ : linzagolix gut (mg)
C_LNZ   : linzagolix central (mg)
LEU_B   : leuprolide depot, burst part (mg)
LEU_S   : leuprolide depot, sustained part (mg)
C_LEU   : leuprolide central (mg)
GUT_DNG : dienogest gut (mg)
C_DNG   : dienogest central (mg)
IUS     : LNG-IUS reservoir (mg)
C_LNG   : systemic LNG (mg)
GUT_LET : letrozole gut (mg)
C_LET   : letrozole central (mg)
GUT_MIF : mifepristone gut (mg)
C_MIF   : mifepristone central (mg)
GUT_IBU : ibuprofen gut (mg)
C_IBU   : ibuprofen central (mg)
GUT_TXA : tranexamic acid gut (mg)
C_TXA   : tranexamic acid central (mg)
ABE     : oral estrogen pool (E2-equivalent mg)
PGN     : oral progestin pool (NETA-equivalent mg)
RGN     : pituitary GnRH-receptor availability (1 = naive)
LH      : LH (relative)
FSH     : FSH (relative)
E2      : serum estradiol, cycle mean (pg/mL)
OVU     : ovulatory fraction of cycles
ENDO    : eutopic endometrial proliferative mass (relative)
UTN     : normal uterine body volume (mL)
LES     : adenomyotic glandular-stromal lesion (mL)
HYP     : peri-lesional myometrial hypertrophy (mL)
AROM    : lesional aromatase (relative)
PG      : lesional COX-2 / PGE2 (relative)
NFD     : nerve fibre density (relative)
CS      : central sensitisation (relative)
BLC     : cumulative uterine blood loss (mL)
FE      : body iron stores (mg)
HB      : haemoglobin (g/dL)
BMD     : lumbar spine BMD (% change)

$GLOBAL
double TNOW = 0;
double iAROM_OV, SHEDP, PLF, ABS, ADV, APOPT, AROMACT, BLR, BVd, CA125, CDNG, CELA, CIBU, CLET, CLEU, CLK, CLNG_pg, CLNZ, CMIF, CREL, CTXA, DEST, DRIVE, DYS, DYSR, E2BONE, E2EX, E2FB, E2T, E2TIS, EHP, ENDOT, FBK, FNS, FSHh, FTXA, G, HE, HYPT, IANT, INS, JZ, LCYC, LE2, LESr, LHT, LHh, LNG_ENDO, LNG_MYO, LOSS, MBLCAP, MBLc, MW, NMPP, NMPR, NOC, OCC_LEU, OVE, OVT, PCEN, PENDO, PGACT, PGT, PLES, PROD, PROLIF, PSI, REL_IUS, SHED, SPOT, UV, iAROM_LET, iELA, iLNZ, iREL, oDNG, oLNGs, oMIF, oPGN;

$MAIN
double LES0 = (UV0 - UVN) * (1 - FHYP);
double HYP0 = (UV0 - UVN) * FHYP;
if (LES0 < 0.1) LES0 = 0.1;
if (HYP0 < 0.05) HYP0 = 0.05;
double LE2_0 = E2B + LOC0;
double G0 = pow(LE2_0, NG) / (pow(LE2_0, NG) + pow(EG50, NG));
double HE0 = E2B / (E2B + EH50);
double PSI0 = 1.0 / (1.0 + pow(E2B / EB50, NB));
double BV = 0.70 * WT;                 // blood volume (dL)
// presenting Hb / iron: solve iron balance and erythropoiesis by bisection
double MBLD0 = MBL0 / CYCLE / 100.0;   // dL/day, cycle average
double hlo = 5.0;
double hhi = 16.0;
double hmid = 10.0;
double fe_s = 100.0;
for (int it = 0; it < 60; ++it) {
  hmid = 0.5 * (hlo + hhi);
  double need = BASAL_FE + 3.47 * hmid * MBLD0;
  fe_s = KH_FE * (AMAX_FE / need - 1.0);
  if (fe_s < 0.5) fe_s = 0.5;
  double prod = PMAX_HB * (BV / 45.5) * fe_s / (fe_s + KF_HB) * pow(HBN / hmid, NE_HB);
  double use = hmid * (BV / 120.0 + MBLD0);
  if (prod > use) hlo = hmid; else hhi = hmid;
}
double HB_S = hmid;
double FE_S = fe_s;
if (INIT_MAIN > 0.5) {
  RGN_0 = 1; LH_0 = 1; FSH_0 = 1; E2_0 = E2B; OVU_0 = 1;
  ENDO_0 = 1; UTN_0 = UVN; LES_0 = LES0; HYP_0 = HYP0;
  AROM_0 = 1; PG_0 = 1; NFD_0 = 1; CS_0 = 1;
  BLC_0 = 0; FE_0 = FE_S; HB_0 = HB_S; BMD_0 = 0;
}

$ODE
TNOW = SOLVERTIME;
ADENO_ALG
dxdt_GUT_REL = -KA_REL * GUT_REL;
dxdt_C_REL   =  KA_REL * GUT_REL - CL_REL / V_REL * C_REL;
dxdt_GUT_ELA = -KA_ELA * GUT_ELA;
dxdt_C_ELA   =  KA_ELA * GUT_ELA - CL_ELA / V_ELA * C_ELA;
dxdt_GUT_LNZ = -KA_LNZ * GUT_LNZ;
dxdt_C_LNZ   =  KA_LNZ * GUT_LNZ - CL_LNZ / V_LNZ * C_LNZ;
dxdt_LEU_B   = -KB_LEU * LEU_B;
dxdt_LEU_S   = -KS_LEU * LEU_S;
dxdt_C_LEU   =  KB_LEU * LEU_B + KS_LEU * LEU_S - CL_LEU / V_LEU * C_LEU;
dxdt_GUT_DNG = -KA_DNG * GUT_DNG;
dxdt_C_DNG   =  F_DNG * KA_DNG * GUT_DNG - CL_DNG / V_DNG * C_DNG;
dxdt_IUS     = -KREL_IUS * IUS;
dxdt_C_LNG   =  KREL_IUS * IUS - CL_LNG / V_LNG * C_LNG;
dxdt_GUT_LET = -KA_LET * GUT_LET;
dxdt_C_LET   =  KA_LET * GUT_LET - CL_LET / V_LET * C_LET;
dxdt_GUT_MIF = -KA_MIF * GUT_MIF;
dxdt_C_MIF   =  KA_MIF * GUT_MIF - CL_MIF / V_MIF * C_MIF;
dxdt_GUT_IBU = -KA_IBU * GUT_IBU;
dxdt_C_IBU   =  KA_IBU * GUT_IBU - CL_IBU / V_IBU * C_IBU;
dxdt_GUT_TXA = -KA_TXA * GUT_TXA;
dxdt_C_TXA   =  F_TXA * KA_TXA * GUT_TXA - CL_TXA / V_TXA * C_TXA;
dxdt_ABE     = -K_ABE * ABE;
dxdt_PGN     = -K_PGN * PGN;
dxdt_RGN = KREC_GN * (1.0 - RGN) - KINT_LEU * OCC_LEU * RGN;
dxdt_LH  = K_LH * (LHT - LH);
dxdt_FSH = K_FSH * (LHT - FSH);
dxdt_E2 = K_E2 * (E2T - E2);
dxdt_OVU = K_OVU * (OVT - OVU);
dxdt_ENDO = K_ENDO * (ENDOT - ENDO);
dxdt_UTN  = K_UTN * (UVN * (0.7 + 0.3 * HE / HE0) * (1.0 - HYST) - UTN);
dxdt_LES = KD_LES * LES * ((KAPPA / (KAPPA - 1.0)) * PROLIF * (1.0 - LESr / KAPPA) - APOPT) - 5.0 * HYST * LES;
dxdt_HYP = K_HYP * (HYPT - HYP) - 5.0 * HYST * HYP;
dxdt_AROM = K_AROM * ((1.0 + APG * PG) / (1.0 + APG) - AROM);
dxdt_PG = K_PG * (PGT - PG);
dxdt_NFD = K_NFD * (pow(PG, 0.5) * pow(LE2 / LE2_0, 0.5) * (0.3 + 0.7 * LESr) - NFD);
dxdt_CS = K_CS * (pow(NOC, 0.7) - CS);
dxdt_BLC = BLR;
dxdt_HB = (PROD - DEST - LOSS) / BVd;
dxdt_FE = ABS + IRON - BASAL_FE - 3.47 * PROD + 3.47 * DEST;
dxdt_BMD = -KB_BMD * (PSI - PSI0) - KR_BMD * BMD;

$TABLE
TNOW = TIME;
ADENO_ALG
UV  = UTN + LES + HYP;
ADV = LES + HYP;
JZ  = 6.0 + (JZ0 - 6.0) * ADV / (LES0 + HYP0);
CA125 = 12.0 + (CA0 - 12.0) * (LES / LES0) * (0.4 + 0.6 * SHED) * (1.0 - HYST);
PLF = 1.0 - PLAC * (1.0 - exp(-TNOW / PLAC_T));
DYS = DYSR * pow(CS, 0.5) * PLF;
if (DYS > 10) DYS = 10;
NMPP = NMPR * pow(CS, 0.7) * PLF;
if (NMPP > 10) NMPP = 10;
MBLc = MBLCAP * FTXA * FNS * (1.0 - HYST);       // per-cycle MBL at current drug exposure
EHP = EHP0 * (0.2 + 0.4 * DYS / DYS0 + 0.25 * NMPP / NMPP0 + 0.15 * (MBLCAP * (1.0 - HYST)) / MBL0);
capture E2_pg   = E2;
capture E2_tot  = E2 + E2EX;
capture LE2_pg  = LE2;
capture LH_rel  = LH;
capture FSH_rel = FSH;
capture OVU_f   = OVU;
capture CREL_ng = CREL * 1000;
capture CELA_ng = CELA * 1000;
capture CLNZ_ug = CLNZ;
capture CLEU_ng = CLEU * 1000;
capture CDNG_ng = CDNG * 1000;
capture CLNG_pgmL = CLNG_pg;
capture IUS_rel_ug = REL_IUS;
capture CLET_ng = CLET * 1000;
capture CMIF_ng = CMIF * 1000;
capture CIBU_mg = CIBU;
capture CTXA_mg = CTXA;
capture GNRH_INH = IANT;
capture UV_mL   = UV;
capture ADV_mL  = ADV;
capture JZ_mm   = JZ;
capture DYS_VAS = DYS;
capture NMPP_VAS = NMPP;
capture MBL_cycle = MBLc;
capture PBAC    = 1.25 * MBLc;
capture BLEED   = BLR;
capture HB_gdL  = HB;
capture FERR_mg = FE;
capture BMD_pct = BMD;
capture CA125_U = CA125;
capture EHP30   = EHP;
capture MENSES  = MW;
'
adeno_code <- sub("ADENO_ALG", adeno_alg, sub("ADENO_ALG", adeno_alg, adeno_code, fixed = TRUE), fixed = TRUE)

# -----------------------------------------------------------------------------
# Loading
# -----------------------------------------------------------------------------
adeno_load <- function(cache = file.path(tempdir(), "adeno_mrg")) {
  dir.create(cache, showWarnings = FALSE, recursive = TRUE)
  mcode_cache("adeno_v2", adeno_code, project = cache, quiet = TRUE)
}

# -----------------------------------------------------------------------------
# Dosing. A regimen is a named list; each element switches on one therapy.
# Start day `t0` and duration `days` are per therapy (default: start 0, whole run).
#   rel      : relugolix mg once daily                    list(mg = 40)
#   rel_ct   : relugolix-CT (rel 40 + E2 1 + NETA 0.5)    list(start = 84)
#   ela      : elagolix mg, ii = 1 (QD) or 0.5 (BID)      list(mg = 150, ii = 1)
#   lnz      : linzagolix mg once daily; `switch` = c(day, mg) list(mg = 200)
#   leu      : leuprolide 3.75 mg depot every 28 d          list(n = 6)
#   addback  : E2 mg + NETA mg daily (with leu)            list(e2 = 0, neta = 5)
#   dng      : dienogest 2 mg daily
#   ius      : LNG-IUS 52 mg inserted at start
#   let      : letrozole 2.5 mg daily
#   mif      : mifepristone 10 mg daily
#   coc      : cyclic COC 21/7 (EE as E2-eq mg + progestin NETA-eq mg)
#   ibu      : ibuprofen 400 mg q8h on menses days (menses = TRUE) or daily
#   txa      : tranexamic acid 1300 mg q8h on menses days
# -----------------------------------------------------------------------------
adeno_daily <- function(start, days, every = 1) seq(start, start + days - 1e-9, by = every)
adeno_menses_times <- function(days, per_day = 3, cycle = 28, mensd = 5) {
  st <- seq(0, days - 1, by = cycle)
  tt <- unlist(lapply(st, function(s) s + seq(0, mensd - 1e-9, by = 1 / per_day)))
  tt[tt < days]
}
adeno_events <- function(reg = list(), days = 168) {
  e <- list()
  add <- function(x) e[[length(e) + 1]] <<- x
  dur <- function(x) if (is.null(x$days)) days - (if (is.null(x$start)) 0 else x$start) else x$days
  s0  <- function(x) if (is.null(x$start)) 0 else x$start
  if (!is.null(r <- reg$rel))
    add(ev(time = adeno_daily(s0(r), dur(r)), amt = if (is.null(r$mg)) 40 else r$mg, cmt = "GUT_REL"))
  if (!is.null(r <- reg$rel_ct)) {
    tt <- adeno_daily(s0(r), dur(r))
    add(ev(time = tt, amt = 40, cmt = "GUT_REL"))
    add(ev(time = tt, amt = 1, cmt = "ABE"))
    add(ev(time = tt, amt = 0.5, cmt = "PGN"))
  }
  if (!is.null(r <- reg$ela))
    add(ev(time = adeno_daily(s0(r), dur(r), if (is.null(r$ii)) 1 else r$ii),
           amt = if (is.null(r$mg)) 150 else r$mg, cmt = "GUT_ELA"))
  if (!is.null(r <- reg$lnz)) {
    tt <- adeno_daily(s0(r), dur(r))
    mg <- rep(if (is.null(r$mg)) 200 else r$mg, length(tt))
    if (!is.null(r$switch)) mg[tt >= r$switch[1]] <- r$switch[2]
    add(ev(time = tt, amt = mg, cmt = "GUT_LNZ"))
  }
  if (!is.null(r <- reg$leu)) {
    n <- if (is.null(r$n)) ceiling(dur(r) / 28) else r$n
    tt <- s0(r) + 28 * (0:(n - 1))
    fb <- 0.2
    add(ev(time = tt, amt = 3.75 * fb, cmt = "LEU_B"))
    add(ev(time = tt, amt = 3.75 * (1 - fb), cmt = "LEU_S"))
  }
  if (!is.null(r <- reg$addback)) {
    tt <- adeno_daily(s0(r), dur(r))
    if (!is.null(r$e2) && r$e2 > 0) add(ev(time = tt, amt = r$e2, cmt = "ABE"))
    if (!is.null(r$neta) && r$neta > 0) add(ev(time = tt, amt = r$neta, cmt = "PGN"))
  }
  if (!is.null(r <- reg$dng))
    add(ev(time = adeno_daily(s0(r), dur(r)), amt = if (is.null(r$mg)) 2 else r$mg, cmt = "GUT_DNG"))
  if (!is.null(r <- reg$ius)) add(ev(time = s0(r), amt = 52, cmt = "IUS"))
  if (!is.null(r <- reg$let))
    add(ev(time = adeno_daily(s0(r), dur(r)), amt = 2.5, cmt = "GUT_LET"))
  if (!is.null(r <- reg$mif))
    add(ev(time = adeno_daily(s0(r), dur(r)), amt = if (is.null(r$mg)) 10 else r$mg, cmt = "GUT_MIF"))
  if (!is.null(r <- reg$coc)) {
    tt <- adeno_daily(s0(r), dur(r))
    tt <- tt[(tt %% 28) >= 5 & (tt %% 28) < 26]           # 21 active days, withdrawal in menses window
    add(ev(time = tt, amt = if (is.null(r$ee)) 0.8 else r$ee, cmt = "ABE"))
    add(ev(time = tt, amt = if (is.null(r$pg)) 0.5 else r$pg, cmt = "PGN"))
  }
  if (!is.null(r <- reg$ibu)) {
    tt <- if (isTRUE(r$daily)) adeno_daily(s0(r), dur(r), 1 / 3)
          else s0(r) + adeno_menses_times(dur(r), 3)
    add(ev(time = tt, amt = 400, cmt = "GUT_IBU"))
  }
  if (!is.null(r <- reg$txa))
    add(ev(time = s0(r) + adeno_menses_times(dur(r), 3), amt = 1300, cmt = "GUT_TXA"))
  if (length(e) == 0) return(NULL)
  out <- e[[1]]
  if (length(e) > 1) for (k in 2:length(e)) out <- c(out, e[[k]])
  out
}

# run one patient; `surg` = list(day =, type = "hyst" | "uae" | "hifu")
adeno_run <- function(mod, par = list(), reg = list(), days = 168, delta = 1, init = NULL,
                      surg = NULL, hmax = 0.1) {
  m <- if (length(par)) param(mod, par) else mod
  if (!is.null(init)) m <- param(init(m, init), INIT_MAIN = 0)
  e <- adeno_events(reg, days)
  sim <- function(m, e, end, start = 0) {
    args <- list(m, start = start, end = end, delta = delta, maxsteps = 5e6, hmax = hmax, obsonly = TRUE)
    if (!is.null(e)) args$events <- e
    as.data.frame(do.call(mrgsim, args))
  }
  if (is.null(surg)) return(sim(m, e, days))
  o1 <- sim(m, e, surg$day)
  st <- as.list(o1[nrow(o1), names(init(m))])
  pp <- list(INIT_MAIN = 0)
  if (surg$type == "hyst") pp$HYST <- 1
  if (surg$type == "uae")  { st$LES <- st$LES * 0.45; st$HYP <- st$HYP * 0.75; pp$DEVASC <- 0.5 }
  if (surg$type == "hifu") { st$LES <- st$LES * 0.45; st$HYP <- st$HYP * 0.9; pp$DEVASC <- 0.3 }
  m2 <- param(init(m, st), pp)
  e2 <- if (!is.null(e)) { d <- as.data.frame(e); d <- d[d$time > surg$day, ]; if (nrow(d)) as.ev(d) else NULL } else NULL
  o2 <- sim(m2, e2, days, start = surg$day)
  rbind(o1[o1$time < surg$day, ], o2)
}

# per-cycle summaries: blood loss and amenorrhoea over the cycle ending at day d
adeno_cycle_mbl <- function(out, d, cycle = 28) {
  a <- approx(out$time, out$BLC, xout = c(d - cycle, d), rule = 2)$y
  diff(a)
}

# -----------------------------------------------------------------------------
# Prebuilt scenarios (24 weeks unless stated)
# -----------------------------------------------------------------------------
adeno_scenarios <- list(
  S01 = list(label = "Untreated natural history", reg = list()),
  S02 = list(label = "Ibuprofen 400 mg tid + tranexamic acid 1.3 g tid on menses days", reg = list(ibu = list(), txa = list())),
  S03 = list(label = "Cyclic combined oral contraceptive (21/7)", reg = list(coc = list())),
  S04 = list(label = "Dienogest 2 mg daily", reg = list(dng = list())),
  S05 = list(label = "LNG-IUS 52 mg", reg = list(ius = list()), days = 365),
  S06 = list(label = "Leuprolide 3.75 mg depot q4w, no add-back", reg = list(leu = list())),
  S07 = list(label = "Leuprolide depot + NETA 5 mg add-back", reg = list(leu = list(), addback = list(neta = 5))),
  S08 = list(label = "Relugolix 40 mg monotherapy", reg = list(rel = list())),
  S09 = list(label = "Relugolix-CT (relugolix 40 mg + E2 1 mg + NETA 0.5 mg)", reg = list(rel_ct = list())),
  S10 = list(label = "Elagolix 150 mg once daily", reg = list(ela = list(mg = 150, ii = 1))),
  S11 = list(label = "Elagolix 200 mg twice daily", reg = list(ela = list(mg = 200, ii = 0.5))),
  S12 = list(label = "Linzagolix 200 mg x 12 wk then 100 mg x 12 wk", reg = list(lnz = list(mg = 200, switch = c(84, 100)))),
  S13 = list(label = "Letrozole 2.5 mg daily", reg = list(let = list())),
  S14 = list(label = "Mifepristone 10 mg daily", reg = list(mif = list())),
  S15 = list(label = "Uterine artery embolisation (day 0)", reg = list(), surg = list(day = 0.01, type = "uae")),
  S16 = list(label = "HIFU ablation (day 0)", reg = list(), surg = list(day = 0.01, type = "hifu")),
  S17 = list(label = "HIFU ablation + LNG-IUS", reg = list(ius = list(start = 1)), surg = list(day = 0.01, type = "hifu")),
  S18 = list(label = "Hysterectomy, ovaries conserved (day 0)", reg = list(), surg = list(day = 0.01, type = "hyst")),
  S19 = list(label = "Linzagolix 200 mg 12 wk, then stop (rebound)", reg = list(lnz = list(mg = 200, days = 84)), days = 336),
  S20 = list(label = "Natural menopause (ovarian failure)", reg = list(), par = list(MENO = 1), days = 365)
)

adeno_scenario <- function(mod, key, days = NULL, par = list(), delta = 1) {
  s <- adeno_scenarios[[key]]
  p <- modifyList(if (is.null(s$par)) list() else s$par, par)
  dd <- if (!is.null(days)) days else if (!is.null(s$days)) s$days else 168
  out <- adeno_run(mod, p, s$reg, days = dd, delta = delta, surg = s$surg)
  out$scenario <- key
  out$label <- s$label
  out
}

adeno_simulate_scenarios <- function(mod = adeno_load(), days = NULL) {
  do.call(rbind, lapply(names(adeno_scenarios), function(k) adeno_scenario(mod, k, days = days)))
}

# -----------------------------------------------------------------------------
# Virtual population (presenting phenotype and drug-sensitivity variability)
# -----------------------------------------------------------------------------
adeno_vpop <- function(n, seed = 11, uv_med = 150, mbl_med = 140, dys_mean = 7.2, hb = NULL) {
  set.seed(seed)
  data.frame(
    ID    = seq_len(n),
    UV0   = pmax(90, uv_med * exp(rnorm(n, 0, 0.35))),
    MBL0  = pmax(60, mbl_med * exp(rnorm(n, 0, 0.4))),
    DYS0  = pmin(10, pmax(4, rnorm(n, dys_mean, 1.3))),
    NMPP0 = pmin(9, pmax(0.5, rnorm(n, 3.5, 1.5))),
    PRRES = pmin(0.9, pmax(0.1, rnorm(n, 0.5, 0.15))),
    EH50  = 45 * exp(rnorm(n, 0, 0.45)),
    E2B   = 110 * exp(rnorm(n, 0, 0.15)),
    KD_LES = 0.0172 * exp(rnorm(n, 0, 0.3)),
    IC50_REL = 0.00048 * exp(rnorm(n, 0, 0.5)),
    IC50_ELA = 0.0181 * exp(rnorm(n, 0, 0.5)),
    EC50_MIF = 0.006 * exp(rnorm(n, 0, 1.0)),
    AMAX_FE = 5 * exp(rnorm(n, 0, 0.15)),
    C_ABE = 25.3 * exp(rnorm(n, 0, 0.4)),
    EP_ENDO = plogis(qlogis(0.85) + rnorm(n, 0, 0.5))
  )
}

# run a virtual trial arm: returns one row per patient at `t_end` with
# baseline, end-of-treatment values and the blood loss of the last `win` days
adeno_trial <- function(mod, vp, reg, days, plac = 0, surg = NULL, win = 35, obs = days) {
  rows <- lapply(seq_len(nrow(vp)), function(i) {
    p <- as.list(vp[i, setdiff(names(vp), "ID")])
    p$PLAC <- plac
    o <- adeno_run(mod, p, reg, days = days, delta = 1, surg = surg, hmax = 0.2)
    b <- o[1, ]; f <- o[which.min(abs(o$time - obs)), ]
    bl_win <- diff(approx(o$time, o$BLC, xout = c(obs - win, obs), rule = 2)$y)
    bl_base <- p$MBL0 * win / 28
    # pain at end: mean over the last cycle (DYS is the worst-menses VAS of the cycle)
    w <- o[o$time > obs - 28 & o$time <= obs, ]
    data.frame(ID = vp$ID[i], UV0 = b$UV_mL, UV = f$UV_mL, ADV0 = b$ADV_mL, ADV = f$ADV_mL,
               DYS0 = b$DYS_VAS, DYS = max(w$DYS_VAS), NMPP0 = b$NMPP_VAS, NMPP = mean(w$NMPP_VAS),
               HB0 = b$HB_gdL, HB = f$HB_gdL, E2 = mean(w$E2_tot), BMD = f$BMD_pct,
               MBL0w = bl_base, MBLw = bl_win, MBLc = f$MBL_cycle, CA0 = b$CA125_U, CA = f$CA125_U)
  })
  do.call(rbind, rows)
}

# =============================================================================
# adeno_validate(): every calibration / validation target; writes adeno_calibration.csv
# =============================================================================
adeno_validate <- function(mod = adeno_load(), write = TRUE, verbose = TRUE, n_vp = 150,
                           file = "adeno_calibration.csv") {
  R <- list()
  addr <- function(group, what, model, target, lo, hi, use, source)
    R[[length(R) + 1]] <<- data.frame(group = group, what = what, model = signif(model, 4), target = target,
                                      lo = lo, hi = hi, pass = is.finite(model) && model >= lo && model <= hi,
                                      use = use, source = source)
  at  <- function(o, d, v) o[[v]][which.min(abs(o$time - d))]
  pch <- function(o, d, v) 100 * (at(o, d, v) / o[[v]][1] - 1)
  cyc_mean <- function(o, d, v) { w <- o[o$time > d - 28 & o$time <= d, ]; mean(w[[v]]) }
  run <- function(reg = list(), days = 168, par = list(), delta = 1, surg = NULL)
    adeno_run(mod, par, reg, days = days, delta = delta, surg = surg)

  ## ---- Structure ----------------------------------------------------------------
  u <- run(list(), days = 365 * 2, delta = 1)
  st <- c("E2_pg", "UV_mL", "DYS_VAS", "NMPP_VAS", "CA125_U", "EHP30", "BMD_pct")
  drift <- max(sapply(st, function(v) abs(tail(u[[v]], 1) - u[[v]][1]) / max(abs(u[[v]][1]), 1)))
  addr("Structure", "Untreated presenting state: max 2-year drift of 7 outputs (%)", 100 * drift, 0, 0, 0.1, "pred", "steady-state check")
  hb_c <- u$HB_gdL[u$time > 365 * 2 - 28]
  addr("Structure", "Untreated Hb: periodic swing within a cycle (g/dL)", diff(range(hb_c)), 0.3, 0, 0.5, "pred", "periodic steady state (menstrual dip)")
  addr("Structure", "Untreated Hb year 2 vs presenting (g/dL)", mean(hb_c) - u$HB_gdL[1], 0, -0.1, 0.1, "pred", "steady-state check")
  addr("Structure", "Menstrual blood loss per cycle reproduces MBL0 (mL)", adeno_cycle_mbl(u, 28 * 20), 140, 138, 142, "pred", "self-consistency")
  h <- run(list(), days = 365 * 2, par = list(UV0 = 70.5, MBL0 = 35, DYS0 = 1, NMPP0 = 0.3))
  addr("Iron (cal)", "Healthy (MBL 35 mL) Hb (g/dL)", h$HB_gdL[1], 13.3, 12.8, 13.8, "cal", "reference; Hallberg 1966 PMID 5922481")
  addr("Iron", "Healthy iron stores (mg)", h$FERR_mg[1], 300, 200, 500, "pred", "reference (female stores ~300 mg)")
  addr("Iron", "Presenting HMB (MBL 140 mL) Hb (g/dL)", u$HB_gdL[1], 10.8, 9.5, 12, "pred", "iron-deficiency anaemia in HMB")

  ## ---- PK ---------------------------------------------------------------------------
  pe <- run(list(ela = list(mg = 150, ii = 1)), days = 3, delta = 1 / 48)
  d2 <- pe[pe$time >= 2 & pe$time < 3, ]
  addr("PK", "Elagolix 150 mg tmax (h)", 24 * (d2$time[which.max(d2$CELA_ng)] - 2), 1.25, 0.75, 1.75, "pred", "Ng 2017 PMID 28323948")
  s <- d2$time >= 2 + 6 / 24 & d2$time <= 2 + 20 / 24
  k <- -coef(lm(log(d2$CELA_ng[s]) ~ d2$time[s]))[2]
  addr("PK (cal)", "Elagolix terminal t1/2 (h)", 24 * log(2) / k, 5, 4, 6, "cal", "Ng 2017")
  pr <- run(list(rel = list()), days = 14, delta = 1 / 24)
  d14 <- pr[pr$time >= 13 & pr$time < 14, ]
  addr("PK", "Relugolix 40 mg steady-state AUC0-24 (ng.h/mL)", sum(d14$CREL_ng), 200, 120, 300, "pred", "label (approximate)")
  pl <- run(list(leu = list(n = 1)), days = 28, delta = 1 / 24)
  addr("PK (cal)", "Leuprolide 3.75 mg depot Cmax (ng/mL)", max(pl$CLEU_ng), 20, 10, 30, "cal", "Periti 2002 PMID 12083977")
  addr("PK", "Leuprolide plateau day 14 (ng/mL)", at(pl, 14, "CLEU_ng"), 0.4, 0.2, 0.8, "pred", "Periti 2002")
  pd <- run(list(dng = list()), days = 7, delta = 1 / 48)
  d6 <- pd[pd$time >= 6 & pd$time < 7, ]
  addr("PK", "Dienogest 2 mg Cmax (ng/mL)", max(d6$CDNG_ng), 47, 30, 65, "pred", "Visanne label; Klipping 2012 PMID 22128200")
  pi <- run(list(ius = list()), days = 365 * 5, delta = 7)
  addr("PK (cal)", "LNG-IUS in-utero release at start (ug/d)", pi$IUS_rel_ug[2], 20, 18, 22, "cal", "Mirena label")
  addr("PK", "LNG-IUS release at 5 years (ug/d)", tail(pi$IUS_rel_ug, 1), 10, 8, 12, "pred", "Mirena label")
  addr("PK", "LNG-IUS plasma LNG month 1 (pg/mL)", at(pi, 28, "CLNG_pgmL"), 180, 120, 250, "pred", "Mirena label")

  ## ---- HPO pharmacodynamics (E2) -------------------------------------------------
  e2_on <- function(reg, d = 42) cyc_mean(run(reg, days = d, delta = 0.25), d, "E2_tot")
  addr("E2 (cal)", "Relugolix 40 mg: 24-h average E2 (pg/mL)", e2_on(list(rel = list())), 6.2, 3, 12, "cal", "Lukes 2023 PMID 37365436")
  addr("E2", "Relugolix + E2 1 mg/NETA 0.5 mg: E2 (pg/mL)", e2_on(list(rel_ct = list())), 31.5, 20, 45, "pred", "Lukes 2023")
  addr("E2 (cal)", "Elagolix 150 mg QD: E2 (pg/mL)", e2_on(list(ela = list(mg = 150, ii = 1))), 42, 30, 55, "cal", "Orilissa label; Ng 2017")
  addr("E2", "Elagolix 200 mg BID: E2 (pg/mL)", e2_on(list(ela = list(mg = 200, ii = 0.5))), 12, 6, 20, "pred", "Orilissa label; Ng 2017")
  lz <- run(list(lnz = list(mg = 200, switch = c(84, 100))), days = 168, delta = 0.5)
  addr("E2 (cal)", "Linzagolix 200 mg wk 12: E2 (pg/mL)", cyc_mean(lz, 84, "E2_tot"), 15, 5, 20, "cal", "Donnez 2021 PMID 34945090 (< 20)")
  addr("E2", "Linzagolix 100 mg wk 24: E2 (pg/mL)", cyc_mean(lz, 168, "E2_tot"), 45, 25, 60, "pred", "Donnez 2021 (< 60)")
  le <- run(list(leu = list(n = 3)), days = 84, delta = 0.25)
  addr("E2", "Leuprolide: flare, peak E2 week 1 / baseline", max(le$E2_pg[le$time <= 7]) / 110, 2, 1.3, 3.5, "pred", "Periti 2002 (initial stimulation)")
  addr("E2 (cal)", "Leuprolide: E2 day 21-28 (pg/mL)", cyc_mean(le, 28, "E2_pg"), 25, 5, 40, "cal", "Hornstein 1998 PMID 9464714 (hypoestrogenic)")
  addr("E2", "Leuprolide: E2 week 12 (pg/mL)", cyc_mean(le, 84, "E2_pg"), 15, 5, 25, "pred", "Periti 2002")
  dn <- run(list(dng = list()), days = 84, delta = 0.5)
  addr("E2 (cal)", "Dienogest 2 mg: E2 (pg/mL, follicular range)", cyc_mean(dn, 84, "E2_pg"), 50, 30, 80, "cal", "Klipping 2012 PMID 22128200")
  addr("E2", "Dienogest 2 mg: ovulatory fraction", at(dn, 84, "OVU_f"), 0.02, 0, 0.1, "pred", "Klipping 2012 (ovulation inhibited)")
  addr("E2", "LNG-IUS: ovulatory fraction month 6", at(run(list(ius = list()), days = 182), 182, "OVU_f"), 0.8, 0.6, 1, "pred", "Mirena label (ovulation preserved in most)")
  mf <- run(list(mif = list()), days = 84, delta = 0.5)
  addr("E2", "Mifepristone 10 mg: ovulatory fraction wk 12", at(mf, 84, "OVU_f"), 0.05, 0, 0.15, "pred", "Che 2023 PMID 37307001 (amenorrhoea)")
  addr("E2", "Mifepristone 10 mg: E2 stays follicular (pg/mL)", cyc_mean(mf, 84, "E2_pg"), 60, 40, 110, "pred", "PR antagonist (no hypoestrogenism)")
  lt <- run(list(let = list()), days = 84, delta = 0.5)
  addr("E2", "Letrozole 2.5 mg: FSH rises (relative)", cyc_mean(lt, 84, "FSH_rel"), 1.8, 1.2, 4, "pred", "aromatase inhibition removes feedback")

  ## ---- Bone -------------------------------------------------------------------------
  b <- function(reg, d) at(run(reg, days = d, delta = 7), d, "BMD_pct")
  addr("BMD (cal)", "Leuprolide alone 52 wk (%)", b(list(leu = list(n = 13)), 364), -6.3, -8.6, -4.0, "cal", "Hornstein 1998 PMID 9464714")
  addr("BMD", "Leuprolide + NETA 5 mg 52 wk (%)", b(list(leu = list(n = 13), addback = list(neta = 5)), 364), 0, -1.5, 1, "pred", "Hornstein 1998 (preserved)")
  addr("BMD", "Relugolix-CT 24 wk (%)", b(list(rel_ct = list()), 168), -0.74, -1.3, -0.2, "pred", "Giudice 2022 PMID 35717987")
  addr("BMD (cal)", "Relugolix 12 wk then CT 12 wk (%)", b(list(rel = list(days = 84), rel_ct = list(start = 84)), 168), -1.95, -2.6, -1.3, "cal", "Giudice 2022 (delayed CT)")
  addr("BMD", "Elagolix 150 mg QD 6 mo (%)", b(list(ela = list(mg = 150, ii = 1)), 182), -0.32, -1.2, 0.2, "pred", "Taylor 2017 PMID 28525302")
  addr("BMD", "Elagolix 200 mg BID 6 mo (%)", b(list(ela = list(mg = 200, ii = 0.5)), 182), -2.49, -3.5, -1.5, "pred", "Taylor 2017")
  addr("BMD", "Linzagolix 200 then 100 mg, 24 wk (%)", at(lz, 168, "BMD_pct"), -2.4, -3.4, -1.3, "pred", "Donnez 2021 PMID 34945090")
  addr("BMD", "Linzagolix 100 mg 24 wk (%)", b(list(lnz = list(mg = 100)), 168), -1.3, -2.2, -0.4, "pred", "Pohl 2022 PMID 34904270")

  ## ---- Uterine and lesion volume ---------------------------------------------------
  big <- list(UV0 = 333, MBL0 = 180)
  lzb <- run(list(lnz = list(mg = 200, switch = c(84, 100))), days = 168, par = big)
  addr("Volume (cal)", "Linzagolix 200 mg: uterine volume wk 12 (%)", pch(lzb, 84, "UV_mL"), -55, -65, -40, "cal", "Donnez 2021 PMID 34945090")
  addr("Volume", "Linzagolix 200 -> 100 mg: uterine volume wk 24 (%)", pch(lzb, 168, "UV_mL"), -32, -45, -20, "pred", "Donnez 2021")
  lzs <- run(list(lnz = list(mg = 200, days = 84)), days = 336, par = big)
  addr("Volume", "Linzagolix stopped at wk 12: volume regrown by wk 48 (% of baseline)", 100 * at(lzs, 336, "UV_mL") / lzs$UV_mL[1], 95, 80, 105, "pred", "Donnez 2023 PMID 37495010 (regrowth after stopping)")
  gos <- run(list(leu = list(n = 3)), days = 84)
  addr("Volume (cal)", "GnRH agonist: adenomyotic volume wk 12 (%)", pch(gos, 84, "ADV_mL"), -49.1, -60, -38, "cal", "Badawy 2012 PMID 22229256")
  addr("Volume", "GnRH agonist: adenomyotic volume wk 4 (%)", pch(gos, 28, "ADV_mL"), -5.7, -20, 0, "pred", "Badawy 2012")
  addr("Volume", "GnRH agonist: adenomyotic volume wk 8 (%)", pch(gos, 56, "ADV_mL"), -34.6, -42, -15, "pred", "Badawy 2012")
  addr("Volume", "Letrozole: adenomyotic volume wk 12 (%)", pch(lt, 84, "ADV_mL"), -40.9, -52, -25, "pred", "Badawy 2012")
  sh <- run(list(ius = list()), days = 365 * 3, par = list(UV0 = 114))
  addr("Volume (cal)", "LNG-IUS: uterine volume 6 mo (%)", pch(sh, 182, "UV_mL"), -17, -25, -10, "cal", "Sheng 2009 PMID 19185671")
  addr("Volume", "LNG-IUS: uterine volume 12 mo (%)", pch(sh, 365, "UV_mL"), -23, -32, -14, "pred", "Sheng 2009")
  addr("Volume", "LNG-IUS: volume 36 mo above 12-mo nadir (mL)", at(sh, 1095, "UV_mL") - at(sh, 365, "UV_mL"), 3, 0, 15, "pred", "Sheng 2009 (rose slightly)")
  rc <- run(list(rel_ct = list()), days = 168)
  addr("Volume", "Relugolix-CT: uterine volume wk 24 (%)", pch(rc, 168, "UV_mL"), -22.2, -32, -12, "pred", "Catherino 2025 PMID 40320117")
  addr("Volume", "Mifepristone 10 mg: uterine volume wk 12 (mL)", at(mf, 84, "UV_mL") - mf$UV_mL[1], -29.3, -45, -15, "pred", "Che 2023 PMID 37307001")
  addr("Volume", "Dienogest: uterine volume 6 mo (%)", pch(run(list(dng = list()), days = 182), 182, "UV_mL"), -7.3, -20, -3, "pred", "Refaat 2026 PMID 41628502")
  ua <- run(list(), days = 182, surg = list(day = 0.01, type = "uae"))
  addr("Volume", "UAE: uterine volume 6 mo (%)", pch(ua, 182, "UV_mL"), -17.6, -35, -10, "pred", "Refaat 2026; de Bruijn 2017 PMID 29032946")

  ## ---- Bleeding and haemoglobin -----------------------------------------------------
  hm <- list(MBL0 = 160, UV0 = 120)
  tx <- run(list(txa = list()), days = 168, par = hm, delta = 0.25)
  base_c <- adeno_cycle_mbl(tx, 28); tx_c <- adeno_cycle_mbl(tx, 168)
  u0 <- run(list(), days = 168, par = hm, delta = 0.25); u_c <- adeno_cycle_mbl(u0, 168)
  addr("Bleeding (cal)", "Tranexamic acid 3.9 g/d x 5 d: MBL change (%)", 100 * (tx_c / u_c - 1), -40.4, -50, -30, "cal", "Lukes 2010 PMID 20859150")
  ib <- run(list(ibu = list()), days = 168, par = hm, delta = 0.25)
  addr("Bleeding", "NSAID on menses days: MBL change (%)", 100 * (adeno_cycle_mbl(ib, 168) / u_c - 1), -25, -40, -15, "pred", "Bofill Rodriguez 2019 PMID 31535715")
  ius_hb <- run(list(ius = list()), days = 365)
  hy_hb  <- run(list(), days = 365, surg = list(day = 0.01, type = "hyst"))
  addr("Bleeding", "LNG-IUS: MBL month 6 (mL/cycle)", adeno_cycle_mbl(ius_hb, 182), 15, 0, 35, "pred", "Bofill Rodriguez 2020 PMID 32529637 (71-96 % reduction)")
  addr("Haemoglobin", "LNG-IUS: Hb rise at 12 mo vs hysterectomy (ratio)", (at(ius_hb, 365, "HB_gdL") - ius_hb$HB_gdL[1]) / (at(hy_hb, 365, "HB_gdL") - hy_hb$HB_gdL[1]), 1, 0.75, 1.05, "pred", "Ozdegirmenci 2011 PMID 21074150 (comparable)")
  addr("Haemoglobin", "Hysterectomy: Hb at 12 mo (g/dL)", at(hy_hb, 365, "HB_gdL"), 13, 12.3, 13.8, "pred", "Ozdegirmenci 2011")
  addr("Haemoglobin", "Mifepristone (anaemic, Hb ~9.5): Hb change wk 12 (g/dL)",
       { o <- run(list(mif = list()), days = 84, par = list(MBL0 = 230)); at(o, 84, "HB_gdL") - o$HB_gdL[1] }, 2.13, 1.4, 2.9, "pred", "Che 2023 PMID 37307001")

  ## ---- Pain --------------------------------------------------------------------------
  sh_vas <- 100 * (at(sh, 1095, "DYS_VAS") / sh$DYS_VAS[1] - 1)
  addr("Pain (cal)", "LNG-IUS: dysmenorrhoea VAS 36 mo (% change)", sh_vas, -85, -95, -70, "cal", "Sheng 2009 PMID 19185671 (77.9 -> 11.8)")
  sb <- run(list(ius = list()), days = 182, par = list(DYS0 = 6.23))
  addr("Pain", "LNG-IUS: pain VAS 6 mo", at(sb, 182, "DYS_VAS"), 1.68, 0.4, 3, "pred", "Shaaban 2015 PMID 26071673 (6.23 -> 1.68)")
  cc <- run(list(coc = list()), days = 182, par = list(DYS0 = 6.55))
  addr("Pain", "Cyclic COC: pain VAS 6 mo (worst of last cycle)", max(cc$DYS_VAS[cc$time > 154]), 3.9, 2.8, 5.2, "pred", "Shaaban 2015 (6.55 -> 3.90)")
  addr("Pain", "UAE: dysmenorrhoea VAS 6 mo", at(ua, 182, "DYS_VAS"), 1.27, 0.5, 3, "pred", "Refaat 2026 PMID 41628502")
  dng6 <- run(list(dng = list()), days = 182)
  addr("Pain", "Dienogest: dysmenorrhoea VAS 6 mo", at(dng6, 182, "DYS_VAS"), 2.1, 0.8, 3.2, "pred", "Refaat 2026")
  addr("Pain", "Dienogest minus LNG-IUS: pain VAS 3 mo", at(run(list(dng = list()), days = 91), 91, "DYS_VAS") - at(run(list(ius = list()), days = 91), 91, "DYS_VAS"),
       -3.05, -5.6, -0.4, "pred", "Etrusco 2025 PMID 40166680 (MD 3.05)")
  addr("Pain", "Hysterectomy: dysmenorrhoea VAS 6 mo", at(run(list(), days = 182, surg = list(day = 0.01, type = "hyst")), 182, "DYS_VAS"), 0, 0, 0.5, "pred", "QUESTA 2025 PMID 40420328")
  me <- run(list(), days = 365, par = list(MENO = 1))
  addr("Natural history", "Menopause: uterine volume 12 mo (%)", pch(me, 365, "UV_mL"), -40, -70, -25, "pred", "lesion regresses after menopause (Vannuccini 2017)")

  ## ---- Virtual trials -----------------------------------------------------------------
  vp <- adeno_vpop(n_vp, seed = 21)
  mifA <- adeno_trial(mod, vp, list(mif = list()), 84, plac = 0.1)
  mifP <- adeno_trial(mod, vp, list(), 84, plac = 0.1)
  addr("VP Che 2023 (cal)", "Mifepristone: VAS change wk 12", mean(mifA$DYS - mifA$DYS0), -6.63, -7.4, -5.8, "cal", "Che 2023 PMID 37307001")
  addr("VP Che 2023", "Placebo: VAS change wk 12", mean(mifP$DYS - mifP$DYS0), -0.95, -1.6, -0.4, "pred", "Che 2023")
  addr("VP Che 2023", "Mifepristone: complete remission (VAS < 1) (%)", 100 * mean(mifA$DYS < 1), 88.5, 75, 95, "pred", "Che 2023")
  addr("VP Che 2023", "Placebo: complete remission (%)", 100 * mean(mifP$DYS < 1), 6.2, 0, 12, "pred", "Che 2023")
  rcA <- adeno_trial(mod, vp, list(rel_ct = list()), 168)
  rcP <- adeno_trial(mod, vp, list(), 168)
  resp <- function(x) 100 * mean(x$MBLw / (35 / 28) < 80 & x$MBLw <= 0.5 * x$MBL0w)
  addr("VP LIBERTY adeno", "Relugolix-CT: MBL responders (%)", resp(rcA), 83.8, 72, 93, "pred", "Catherino 2025 PMID 40320117")
  addr("VP LIBERTY adeno", "Relugolix-CT: amenorrhoea, menstrual MBL < 5 mL (%)", 100 * mean(rcA$MBLc < 5), 64.9, 50, 80, "pred", "Catherino 2025 (spotting allowed)")
  addr("VP LIBERTY adeno", "Relugolix-CT: uterine volume wk 24 (%)", 100 * mean(rcA$UV / rcA$UV0 - 1), -22.2, -32, -12, "pred", "Catherino 2025")
  addr("VP LIBERTY adeno", "Placebo: MBL responders (%)", resp(rcP), 27.6, 15, 40, "pred", "Catherino 2025")

  tab <- do.call(rbind, R)
  if (write) write.csv(tab, file, row.names = FALSE)
  if (verbose) { print(tab[, c("group", "what", "model", "target", "lo", "hi", "pass")], right = FALSE)
    cat(sprintf("\n%d / %d targets within range\n", sum(tab$pass), nrow(tab))) }
  invisible(tab)
}

# -----------------------------------------------------------------------------
# Scenario summary (end of each scenario)
# -----------------------------------------------------------------------------
adeno_scenario_summary <- function(mod = adeno_load()) {
  do.call(rbind, lapply(names(adeno_scenarios), function(k) {
    o <- adeno_scenario(mod, k)
    d <- max(o$time)
    f <- o[nrow(o), ]
    data.frame(scenario = k, label = adeno_scenarios[[k]]$label, day = d,
               E2 = round(mean(o$E2_tot[o$time > d - 28])), UV = round(f$UV_mL), UV_pct = round(100 * (f$UV_mL / o$UV_mL[1] - 1)),
               MBL = round(adeno_cycle_mbl(o, d)), DYS = round(f$DYS_VAS, 1), NMPP = round(f$NMPP_VAS, 1),
               Hb = round(f$HB_gdL, 1), BMD = round(f$BMD_pct, 1), EHP30 = round(f$EHP30), CA125 = round(f$CA125_U))
  }))
}

if (sys.nframe() == 0L && !interactive()) {
  mod <- adeno_load()
  t0 <- Sys.time()
  adeno_validate(mod)
  print(adeno_scenario_summary(mod), right = FALSE)
  cat("elapsed:", format(Sys.time() - t0), "\n")
}
