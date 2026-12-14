## =============================================================================
## Cervical Cancer QSP Model v2 - mrgsolve implementation
## HPV-driven cervical squamous cell carcinoma: locally advanced (LACC) and
## recurrent / metastatic (R/M) disease
## =============================================================================
## v2 (2026-12-14) replaces v1, which did not build in mrgsolve and, once patched,
## shrank a 40 cm3 tumour by 99.4 % in 7 days and returned NaN from day 100 (see
## cc_validation_report.md). Time unit: DAY throughout. Drug amounts in mg,
## concentrations in mg/L (= ug/mL), tumour volumes in cm3.
##
## 37 ODE compartments
##   PK (14):  CIS1 CIS2 (cisplatin, ultrafiltrable Pt as parent mg)
##             CARB (carboplatin, 1-cpt, Calvert clearance)
##             PAC1 PAC2 (paclitaxel)  BEV1 BEV2 (bevacizumab)
##             PEM1 PEM2 (pembrolizumab)  ADC1 ADC2 (tisotumab vedotin)
##             MMAEP (plasma free MMAE)  MMT (intratumoural MMAE exposure, rel.)
##             ICC (investigator's-choice single-agent chemo, K-PD amount)
##   DNA (1):  PTA   platinum-DNA adducts (relative; 1 ~ peak after 40 mg/m2 cis)
##   RT  (3):  DR    radiation dose reservoir (Gy; each fraction is a bolus that
##                   is delivered with t1/2 10 min, giving exactly a*d + b*d^2
##                   log-kill per fraction - see the LQ note in $ODE)
##             GY    cumulative physical dose (Gy)
##             REP   accelerated-repopulation drive (0-1)
##   Tumour (8): LL  ln(viable local/pelvic tumour volume, cm3), floored at 1 clonogen
##             LLU   same, unfloored (used only for tumour-control probability)
##             DL    lethally damaged local cells awaiting clearance (cm3)
##             LMS   ln(viable chemo-sensitive metastatic volume), floored
##             LMR   ln(viable chemo-resistant metastatic volume), floored
##             LMSU, LMRU  unfloored copies (micrometastasis eradication probability)
##             DM    damaged metastatic cells (cm3)
##             KVM   vascular carrying capacity of metastatic disease (R/M only;
##                   Hahnfeldt 1999 - the target of bevacizumab)
##   Immune (2): TEF intratumoural CD8 effector density (rel., baseline 1)
##             PDL1  tumour PD-L1 (rel.; patient baseline P0 tracks CPS)
##   Angiogenesis (1): VEGFT total plasma VEGF-A (pg/mL; free fraction is QSS)
##   Biomarkers (2): SCC serum SCC-Ag (ng/mL), HPV circulating tumour HPV DNA (copies/mL)
##   Neutrophils (5): PROL TR1 TR2 TR3 CIRC (Friberg 2002 transit model, 10^9/L)
##
## Calibration (details and pass/fail table in cc_validation_report.md):
##   Natural history   untreated volume doubling ~60 d at 40 cm3 (assumption; Kurosaki 2021)
##   RT                LQ alpha/beta 10 Gy; EBRT 45 Gy/25 fx + HDR 4 x 7 Gy (EMBRACE)
##                     regression kinetics (Huang 2010, Wang 2010); repopulation onset
##                     ~3-4 weeks (Huang 2012); ~1 %/day loss of pelvic control when
##                     overall treatment time exceeds 55 d (Petereit 1995)
##   CCRT vs RT        RTOG 90-01 (Morris 1999, Eifel 2004); GOG-120 (Rose 1999)
##   CCRT + pembro     KEYNOTE-A18 (Lorusso 2024 x2): 24-mo PFS 68 % vs 57 %
##   Induction chemo   INTERLACE (McCormack 2024): 5-y PFS 73 % vs 64 %
##   R/M 1L            GOG-240 (Tewari 2014/2017): ORR 36 -> 48 %, mPFS 5.9 -> 8.2 mo
##                     KEYNOTE-826 (Colombo 2021, Monk 2023): ORR 50 -> 68 %, mPFS 8.2 -> 10.4 mo
##   R/M 2L            KEYNOTE-158 (Chung 2019): ORR 14 % in CPS>=1
##                     innovaTV 301 (Vergote 2024): ORR 17.8 vs 5.2 %, mPFS 4.2 vs 2.9 mo
##   PK                cisplatin (Reece 1987), carboplatin (Calvert 1989), paclitaxel
##                     (Gianni 1995, linearised), bevacizumab (Lu 2008), pembrolizumab
##                     (Ahamadi 2017), tisotumab vedotin (Gibiansky 2022; approximate)
##   Myelosuppression  Friberg 2002 structure, paclitaxel-dominated
## Parameters with no direct source are marked [A] (assumption) or [C] (calibrated
## to the trial endpoints above, not measured).
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

cc_code <- '
$PROB Cervical cancer QSP v2 (days; mg; mg/L; cm3)

$PARAM @annotated
// ---- cisplatin, ultrafiltrable platinum (Reece 1987) -------------------------
CLCIS : 720  : cisplatin clearance (L/d; 30 L/h)
V1CIS : 15   : central volume (L)
QCIS  : 480  : intercompartmental clearance (L/d)
V2CIS : 10   : peripheral volume (L)
// ---- carboplatin (Calvert 1989: CL = GFR + 25 mL/min) ------------------------
GFR   : 100  : glomerular filtration rate (mL/min)
VCB   : 16   : carboplatin volume (L)
// ---- paclitaxel (Gianni 1995, linearised at 175 mg/m2 / 3 h) -----------------
CLPAC : 612  : clearance (L/d; 25.5 L/h)
V1PAC : 12   : central volume (L)
QPAC  : 432  : intercompartmental clearance (L/d)
V2PAC : 150  : peripheral volume (L)
// ---- bevacizumab (Lu 2008, female typical) -----------------------------------
CLBEV : 0.207: clearance (L/d)
V1BEV : 2.66 : central volume (L)
QBEV  : 0.47 : intercompartmental clearance (L/d)
V2BEV : 1.90 : peripheral volume (L)
// ---- pembrolizumab (Ahamadi 2017) --------------------------------------------
CLPEM : 0.22 : clearance (L/d)
V1PEM : 3.48 : central volume (L)
QPEM  : 0.795: intercompartmental clearance (L/d)
V2PEM : 4.06 : peripheral volume (L)
EC50RO: 0.5  : pembrolizumab conc. for 50 % PD-1 occupancy (mg/L) [A]
// ---- tisotumab vedotin (Gibiansky 2022, approximate) + MMAE -----------------
CLADC : 1.42 : ADC clearance (L/d)
V1ADC : 3.1  : ADC central volume (L)
QADC  : 0.70 : ADC intercompartmental clearance (L/d)
V2ADC : 2.5  : ADC peripheral volume (L)
FMMAE : 0.019: mg MMAE carried per mg ADC (DAR 4; 718 Da / 150 kDa)
FREL  : 0.5  : fraction of ADC catabolism releasing free MMAE systemically [A]
CLMMAE: 45   : MMAE clearance (L/d) [A]
VMMAE : 90   : MMAE volume (L) [A]
KMMT  : 0.4  : intratumoural MMAE turnover (1/d) [A]
CREFADC: 10  : ADC conc. giving MMT = TF at steady state (mg/L) [A]
TF    : 1    : tumour tissue-factor expression (rel.; individual)
// ---- investigator-choice chemo (K-PD) ----------------------------------------
KICC  : 0.7  : elimination of ICC exposure (1/d) [A]
// ---- platinum-DNA adducts ----------------------------------------------------
KADD  : 10   : adduct formation per cisplatin exposure (1/(mg/L*d)) [A]
KADDCB: 0.35 : adduct formation per carboplatin exposure (1/(mg/L*d)) [A]
KREP  : 0.35 : adduct repair (1/d; t1/2 2 d) [A]
// ---- radiotherapy (LQ) -------------------------------------------------------
ALPHA : 0.30 : LQ alpha (1/Gy; individual) [C]
ABR   : 10   : alpha/beta (Gy)
KDR   : 100  : dose-delivery rate of a fraction (1/d; t1/2 10 min)
OER   : 2.5  : oxygen enhancement ratio
HFMAX : 0.5  : maximal hypoxic fraction
HF50  : 50   : tumour volume with half-maximal hypoxia (cm3) [A]
ERS   : 0.28 : max. cisplatin radiosensitisation of alpha (fraction) [C]
EC50RS: 0.5  : adduct level for half-max radiosensitisation [A]
KRON  : 0.19 : repopulation drive build-up per Gy/d (1/Gy) [C]
KROFF : 0.02 : repopulation drive decay (1/d) [A]
LREP  : 0.30 : accelerated-repopulation growth rate at full drive (1/d) [C]
// ---- tumour growth -----------------------------------------------------------
G     : 0.0032: Gompertz rate (1/d; individual) [C: Td 60 d at 40 cm3]
KL    : 1500 : local carrying capacity (cm3)
KM    : 800  : metastatic carrying capacity (cm3)
RHOC  : 1e8  : clonogen density (clonogens/cm3) [A]
KDCL  : 0.035: clearance of lethally damaged cells (1/d) [C: regression]
// ---- cytotoxic chemotherapy kill (on chemo-sensitive cells) -----------------
KPT   : 0.10 : max platinum kill (1/d) [C]
EC50PT: 0.6  : adduct level for half-max kill [A]
KPAC  : 0.40 : max paclitaxel kill (1/d) [C]
EC50PAC: 0.05: paclitaxel conc. for half-max kill (mg/L; ~0.06 uM) [A]
KICCK : 0.15 : max ICC kill (1/d) [C]
KADC  : 0.40 : max MMAE kill (1/d) [C]
EC50MM: 0.5  : MMT for half-max kill [A]
CSENS : 1    : chemo-sensitivity multiplier (individual)
FRES  : 0.12 : relative kill of resistant clone by cytotoxics
FRESADC: 0.06: relative kill of resistant clone by MMAE (bystander, partial cross-resistance) [A]
// ---- bevacizumab anti-angiogenic effect -------------------------------------
KDBEV : 5    : effective VEGF-bevacizumab KD (nM) [A]
IBEV  : 0.70 : max inhibition of vascular-capacity growth by VEGF neutralisation [C]
// ---- vascular capacity of metastatic disease (Hahnfeldt 1999) ----------------
HAHN  : 0    : 1 = metastatic carrying capacity is a dynamic vascular state (R/M)
BV    : 0.8  : vascular stimulation per cm3 tumour (1/d) [A: plateau (BV/DV)^1.5 = 2000 cm3]
DV    : 0.005: endogenous vascular inhibition (1/(d*cm2)) [A: K relaxes ~0.05/d at 30 cm3]
KM0   : 800  : initial metastatic carrying capacity (cm3; R/M: quasi-equilibrium (BV/DV)*V0^(1/3))
// ---- immune ------------------------------------------------------------------
KIM   : 0.004: CD8 kill rate at TEF = 1 with PD-L1 fully blocked (1/d; individual) [C]
KPD   : 1    : PD-L1 level halving T-cell kill (rel.) [A]
P0    : 1.5  : baseline PD-L1 (rel.; CPS>=1 ~ P0>0.5; individual)
KTEF  : 0.10 : effector turnover (1/d) [A]
EICD  : 1.0  : max effector expansion by immunogenic cell death [C]
ICD50 : 10   : damaged-cell volume for half-max priming (cm3) [A]
EET   : 2.0   : extra effector:target advantage against very small deposits [C]
VET50 : 0.1  : deposit volume at which that advantage is halved (cm3) [A]
ERO   : 0.5  : effector expansion at full PD-1 occupancy [C]
KPL   : 0.10 : PD-L1 relaxation (1/d) [A]
EIFN  : 0.5  : IFN-gamma-driven PD-L1 induction per unit TEF above 1 [A]
// ---- VEGF -------------------------------------------------------------------
VEGFH : 800  : host VEGF-A production (pg/mL/d)
VEGFS : 13.9 : tumour VEGF-A production (pg/mL/d per cm3; x(1+2 HF))
KVF   : 20   : free VEGF-A elimination (1/d)
KCPX  : 3.0  : VEGF-bevacizumab complex removal from plasma (1/d) [A]
// ---- SCC-Ag and ctHPV-DNA ------------------------------------------------------
SCC0  : 0.8  : non-tumour SCC-Ag (ng/mL)
SSCC  : 0.18 : SCC-Ag per cm3 viable tumour (ng/mL/cm3; individual)
KSCC  : 7.56 : SCC-Ag elimination (1/d; t1/2 2.2 h, Yoshimasu 1999; v2 draft used 2 d)
HB    : 2.0  : ctHPV release from viable tumour (copies/mL/d per cm3) [A]
HD    : 40   : ctHPV release per cm3 of damaged cells cleared [A]
KHPV  : 8    : ctHPV elimination (1/d; t1/2 ~2 h)
// ---- neutrophils (Friberg 2002) ----------------------------------------------
CIRC0 : 4.0  : baseline ANC (10^9/L)
MTT   : 5.3  : mean transit time (d)
GAM   : 0.17 : feedback exponent
SLPAC : 12   : paclitaxel slope (1/(mg/L))  [C: nadir ~1.0 x10^9/L at 175 mg/m2]
SLCB  : 0.012: carboplatin slope (1/(mg/L)) [A]
SLCIS : 0.05 : cisplatin slope (1/(mg/L)) [A]
SLICC : 0.6  : ICC slope (per unit exposure) [A]
SLMM  : 0.02 : free MMAE slope (1/(ng/mL)) [A]
// ---- floors -------------------------------------------------------------------
LFLOOR: -18.42 : ln(1/RHOC): one clonogen (set per run = -log(RHOC))

$CMT @annotated
CIS1 : cisplatin central (mg)
CIS2 : cisplatin peripheral (mg)
CARB : carboplatin (mg)
PAC1 : paclitaxel central (mg)
PAC2 : paclitaxel peripheral (mg)
BEV1 : bevacizumab central (mg)
BEV2 : bevacizumab peripheral (mg)
PEM1 : pembrolizumab central (mg)
PEM2 : pembrolizumab peripheral (mg)
ADC1 : tisotumab vedotin central (mg)
ADC2 : tisotumab vedotin peripheral (mg)
MMAEP: free MMAE in plasma (mg)
MMT  : intratumoural MMAE exposure (rel.)
ICC  : investigator-choice chemo exposure (dose units)
PTA  : platinum-DNA adducts (rel.)
DR   : radiation dose reservoir (Gy)
GY   : cumulative physical dose (Gy)
REP  : accelerated-repopulation drive (0-1)
LL   : ln viable local volume (cm3), floored
LLU  : ln viable local volume, unfloored
DL   : damaged local cells (cm3)
LMS  : ln viable chemo-sensitive metastatic volume, floored
LMR  : ln viable chemo-resistant metastatic volume, floored
LMSU : unfloored LMS
LMRU : unfloored LMR
DM   : damaged metastatic cells (cm3)
KVM  : metastatic vascular carrying capacity (cm3)
TEF  : CD8 effector density (rel.)
PDL1 : tumour PD-L1 (rel.)
VEGFT: total plasma VEGF-A (pg/mL)
SCC  : serum SCC-Ag (ng/mL)
HPV  : circulating tumour HPV DNA (copies/mL)
PROL : proliferating neutrophil precursors
TR1  : transit 1
TR2  : transit 2
TR3  : transit 3
CIRC : circulating neutrophils (10^9/L)

$PARAM @annotated
LL0  : 3.689 : initial ln local viable volume (ln 40 cm3; individual)
LMS0 : -50   : initial ln metastatic sensitive volume (-50 = none)
LMR0 : -50   : initial ln metastatic resistant volume

$MAIN
double BETA = ALPHA / ABR;
double KTR  = 4.0 / MTT;
// baseline helpers so that every non-tumour state starts at its steady state
double VL0  = exp(LL0);
double VM0  = exp(LMS0) + exp(LMR0);
double VT0  = VL0 + VM0;
double HF0  = HFMAX * VT0 / (VT0 + HF50);
double VEGFT0 = (VEGFH + VEGFS * VT0 * (1 + 2*HF0)) / KVF;   // no drug: free = total
LL_0   = LL0;  LLU_0 = LL0;
LMS_0  = LMS0; LMSU_0 = LMS0;
LMR_0  = LMR0; LMRU_0 = LMR0;
TEF_0  = 1;    PDL1_0 = P0;
KVM_0  = KM0;
VEGFT_0 = VEGFT0;
SCC_0  = SCC0 + SSCC * VT0;
HPV_0  = HB * VT0 / KHPV;
PROL_0 = CIRC0; TR1_0 = CIRC0; TR2_0 = CIRC0; TR3_0 = CIRC0; CIRC_0 = CIRC0;

$ODE
// ---- concentrations ------------------------------------------------------------
double CCIS  = CIS1 / V1CIS;
double CCB   = CARB / VCB;
double CPAC  = PAC1 / V1PAC;
double CBEV  = BEV1 / V1BEV;
double CPEM  = PEM1 / V1PEM;
double CADC  = ADC1 / V1ADC;
double CMMAE = MMAEP / VMMAE * 1000.0;           // ng/mL
double CLCB  = (GFR + 25.0) * 1.44;               // L/d
// ---- PK (amount-based, so mass balance holds by construction) -------------------
dxdt_CIS1 = -CLCIS*CCIS - QCIS*(CCIS - CIS2/V2CIS);
dxdt_CIS2 =  QCIS*(CCIS - CIS2/V2CIS);
dxdt_CARB = -CLCB*CCB;
dxdt_PAC1 = -CLPAC*CPAC - QPAC*(CPAC - PAC2/V2PAC);
dxdt_PAC2 =  QPAC*(CPAC - PAC2/V2PAC);
dxdt_BEV1 = -CLBEV*CBEV - QBEV*(CBEV - BEV2/V2BEV);
dxdt_BEV2 =  QBEV*(CBEV - BEV2/V2BEV);
dxdt_PEM1 = -CLPEM*CPEM - QPEM*(CPEM - PEM2/V2PEM);
dxdt_PEM2 =  QPEM*(CPEM - PEM2/V2PEM);
dxdt_ADC1 = -CLADC*CADC - QADC*(CADC - ADC2/V2ADC);
dxdt_ADC2 =  QADC*(CADC - ADC2/V2ADC);
dxdt_MMAEP = FREL*FMMAE*CLADC*CADC - CLMMAE*MMAEP/VMMAE;
dxdt_MMT  = KMMT*(TF*CADC/CREFADC - MMT);
dxdt_ICC  = -KICC*ICC;
dxdt_PTA  = KADD*CCIS + KADDCB*CCB - KREP*PTA;

// ---- tumour burden and microenvironment -----------------------------------------
double VLV = exp(LL);                     // viable local
double VMS = exp(LMS);
double VMR = exp(LMR);
double VMV = VMS + VMR;                   // viable metastatic
double VLT = VLV + DL;                    // local total (what imaging sees)
double VMT = VMV + DM;
double VTT = VLT + VMT;
double HFL = HFMAX * VLT / (VLT + HF50);
double OMF = 1.0 - HFL*(1.0 - 1.0/OER);   // oxygen modification of LQ

// ---- radiotherapy: LQ with an exponentially delivered fraction -------------------
// A fraction of d Gy is a bolus into DR delivered at rate R = KDR*DR.  Using
// kill rate = a*R + 2*b*DR*R gives integral a*d + b*d^2 exactly (fractions do not
// overlap: t1/2 = 10 min).  Cisplatin adducts raise alpha (radiosensitisation).
double RS   = 1.0 + ERS * PTA/(PTA + EC50RS);
double RATE = KDR * DR;
double KRT  = (ALPHA*OMF*RS)*RATE + 2.0*(BETA*OMF*OMF*RS)*DR*RATE;
dxdt_DR  = -RATE;
dxdt_GY  =  RATE;
dxdt_REP =  KRON*RATE/10.0*(1.0 - REP) - KROFF*REP;

// ---- systemic cytotoxic kill (sensitive clone; resistant clone at FRES) ----------
double KCHEM = CSENS*( KPT*PTA/(PTA + EC50PT) + KPAC*CPAC/(CPAC + EC50PAC)
                     + KICCK*ICC/(ICC + 1.0) );
double EMM   = MMT/(MMT + EC50MM);
double KMM   = KADC*EMM;

// ---- immune: PD-1 occupancy, effectors, PD-L1 -------------------------------------
double RO    = CPEM/(CPEM + EC50RO);
double DTOT  = DL + DM;
double ICD   = DTOT/(DTOT + ICD50);
double TEFSS = (1.0 + EICD*ICD) * (1.0 + ERO*RO);
dxdt_TEF  = KTEF*(TEFSS - TEF);
dxdt_PDL1 = KPL*(P0*(1.0 + EIFN*(TEF - 1.0)) - PDL1);
double KIMM  = KIM*TEF/(1.0 + PDL1*(1.0 - RO)/KPD);
// effector:target ratio: small residual / micrometastatic deposits are cleared more
// efficiently than bulky tumour (applied per compartment below)
double ETL = 1.0 + EET*VET50/(VET50 + VLT);
double ETM = 1.0 + EET*VET50/(VET50 + VMT);

// ---- bevacizumab: VEGF neutralisation slows angiogenesis-dependent growth --------
double CBEVNM = CBEV*1000.0/149.0;                // nM
double FNEUT  = CBEVNM/(CBEVNM + KDBEV);

// ---- per-capita net rates ----------------------------------------------------------
double GL  = G*log(KL/VLT) + LREP*REP;            // repopulation acts on the irradiated pelvis
double KMET = (HAHN > 0.5 ? KVM : KM);
double GM  = G*log(KMET/fmax(VMT, 1e-12));
// vascular capacity: stimulated by tumour (VEGF-driven, blocked by bevacizumab),
// inhibited in proportion to tumour surface (Hahnfeldt 1999)
dxdt_KVM = HAHN*(BV*(1.0 - IBEV*FNEUT)*VMT - DV*KVM*pow(VMT, 2.0/3.0));
double KLD = KRT + KCHEM + KIMM*ETL;              // local kill (1/d)
double KSD = KCHEM + KMM + KIMM*ETM;
double KRD = FRES*KCHEM + FRESADC*KMM + KIMM*ETM;
double NL  = GL - KLD;
double NS  = GM - KSD;
double NR  = GM - KRD;
// smooth one-clonogen floor: net loss is switched off below LFLOOR
double FLL = 1.0/(1.0 + exp(-(LL  - LFLOOR)/0.2));
double FLS = 1.0/(1.0 + exp(-(LMS - LFLOOR)/0.2));
double FLR = 1.0/(1.0 + exp(-(LMR - LFLOOR)/0.2));
dxdt_LL   = (NL > 0 ? NL : NL*FLL);
dxdt_LLU  = NL;
dxdt_LMS  = (NS > 0 ? NS : NS*FLS);
dxdt_LMR  = (NR > 0 ? NR : NR*FLR);
dxdt_LMSU = NS;
dxdt_LMRU = NR;
// killed viable cells become damaged cells, then are cleared
dxdt_DL = KLD*VLV*(NL > 0 ? 1.0 : FLL) - KDCL*DL;
dxdt_DM = (KSD*VMS*(NS > 0 ? 1.0 : FLS) + KRD*VMR*(NR > 0 ? 1.0 : FLR)) - KDCL*DM;

// ---- VEGF-A (free fraction in quasi-steady state with bevacizumab) ------------------
double HFT   = HFMAX*VTT/(VTT + HF50);
double VFREE = VEGFT*KDBEV/(KDBEV + CBEVNM);
dxdt_VEGFT = VEGFH + VEGFS*VTT*(1 + 2*HFT) - KVF*VFREE - KCPX*(VEGFT - VFREE);

// ---- biomarkers --------------------------------------------------------------------
dxdt_SCC = KSCC*(SCC0 + SSCC*(VLV + VMV + 0.5*DTOT) - SCC);
dxdt_HPV = HB*(VLV + VMV) + HD*KDCL*DTOT - KHPV*HPV;

// ---- neutrophils (Friberg) -------------------------------------------------------
double EDRUG = SLPAC*CPAC + SLCB*CCB + SLCIS*CCIS + SLICC*ICC/(ICC + 1.0) + SLMM*CMMAE;
if(EDRUG > 0.99) EDRUG = 0.99;
double FB = pow(CIRC0/CIRC, GAM);
dxdt_PROL = KTR*PROL*(1 - EDRUG)*FB - KTR*PROL;
dxdt_TR1  = KTR*(PROL - TR1);
dxdt_TR2  = KTR*(TR1 - TR2);
dxdt_TR3  = KTR*(TR2 - TR3);
dxdt_CIRC = KTR*TR3 - KTR*CIRC;

$TABLE
double cCIS = CIS1/V1CIS;
double cPAC = PAC1/V1PAC;
double cBEV = BEV1/V1BEV;
double cPEM = PEM1/V1PEM;
double cADC = ADC1/V1ADC;
double cCB  = CARB/VCB;
double vLV  = exp(LL);
double vMV  = exp(LMS) + exp(LMR);
double cBEVnM = cBEV*1000.0/149.0;
capture C_CIS  = cCIS;
capture C_CARB = cCB;
capture C_PAC  = cPAC;
capture C_BEV  = cBEV;
capture C_PEM  = cPEM;
capture C_ADC  = cADC;
capture C_MMAE = MMAEP/VMMAE*1000.0;
capture PD1_RO = cPEM/(cPEM + EC50RO);
capture V_LOCAL = vLV + DL;
capture V_MET   = vMV + DM;
capture V_TOTAL = vLV + DL + vMV + DM;
capture V_VIABLE = vLV + vMV;
capture N_LOCAL = RHOC*exp(LLU);           // expected surviving local clonogens
capture N_MET   = RHOC*(exp(LMSU) + exp(LMRU));
capture RES_FRAC = exp(LMR)/(vMV + 1e-300);
capture VEGF_FREE = VEGFT*KDBEV/(KDBEV + cBEVnM);
capture ANC = CIRC;
capture K_MET = (HAHN > 0.5 ? KVM : KM);
'

## -----------------------------------------------------------------------------
## Build
## -----------------------------------------------------------------------------
cc_build <- function(quiet = TRUE) {
  m <- mcode("cc_v2", cc_code, quiet = quiet)
  m <- update(m, atol = 1e-10, rtol = 1e-8, maxsteps = 200000, hmax = 0.5)
  m
}

## -----------------------------------------------------------------------------
## Regimen builders (event data frames; columns ID time cmt amt rate evid)
## BSA 1.7 m2, weight 65 kg, GFR 100 mL/min unless stated.
## -----------------------------------------------------------------------------
cc_ev <- function(time, cmt, amt, dur = 0) {
  if (!length(time)) return(NULL)
  data.frame(time = time, cmt = cmt, amt = amt,
             rate = if (dur > 0) amt/dur else 0, evid = 1)
}
## EBRT 45 Gy / 25 fx (Mon-Fri) then HDR brachytherapy 4 x 7 Gy (2 per week);
## gap_d inserts a treatment break after EBRT (overall-treatment-time scenario).
rt_schedule <- function(start = 0, n_ebrt = 25, d_ebrt = 1.8, n_brachy = 4,
                        d_brachy = 7, gap_d = 0) {
  wk <- c(0, 1, 2, 3, 4)
  ebrt <- start + as.vector(outer(wk, 7*(0:9), "+"))[seq_len(n_ebrt)]
  last <- max(ebrt)
  br0 <- last + 3 + gap_d
  brachy <- br0 + c(0, 3, 7, 10)[seq_len(n_brachy)]
  rbind(cc_ev(ebrt, "DR", d_ebrt), cc_ev(brachy, "DR", d_brachy))
}
cis_weekly <- function(start = 0, n = 6, mg_m2 = 40, bsa = 1.7)
  cc_ev(start + 7*(0:(n-1)), "CIS1", mg_m2*bsa, dur = 1/24)
cis_q3w <- function(start = 0, n = 6, mg_m2 = 50, bsa = 1.7)
  cc_ev(start + 21*(0:(n-1)), "CIS1", mg_m2*bsa, dur = 1/24)
carbo <- function(start = 0, n = 6, auc = 5, every = 21, gfr = 100)
  cc_ev(start + every*(0:(n-1)), "CARB", auc*(gfr + 25), dur = 0.5/24)
pac <- function(start = 0, n = 6, mg_m2 = 175, every = 21, bsa = 1.7, dur_h = 3)
  cc_ev(start + every*(0:(n-1)), "PAC1", mg_m2*bsa, dur = dur_h/24)
bev <- function(start = 0, n = 30, mg_kg = 15, wt = 65)
  cc_ev(start + 21*(0:(n-1)), "BEV1", mg_kg*wt, dur = 1.5/24)
pembro <- function(start = 0, n = 35, mg = 200, every = 21)
  cc_ev(start + every*(0:(n-1)), "PEM1", mg, dur = 0.5/24)
pembro_a18 <- function(start = 0)       # 200 mg q3w x5 with CCRT, then 400 mg q6w x15
  rbind(pembro(start, 5, 200, 21), pembro(start + 105, 15, 400, 42))
tisotumab <- function(start = 0, n = 30, mg_kg = 2, wt = 65)
  cc_ev(start + 21*(0:(n-1)), "ADC1", min(mg_kg*wt, 200), dur = 0.5/24)
icc <- function(start = 0, n = 30, every = 21)   # topotecan / vinorelbine / gemcitabine ...
  cc_ev(start + every*(0:(n-1)), "ICC", 3)

## Named scenarios (>= 5 required; 12 provided)
cc_scenarios <- list(
  untreated   = list(label = "S1 Untreated natural history (LACC)", setting = "LACC",
                     ev = function() NULL),
  rt_alone    = list(label = "S2 RT alone: EBRT 45 Gy + HDR 4x7 Gy", setting = "LACC",
                     ev = function() rt_schedule()),
  ccrt        = list(label = "S3 CCRT: RT + weekly cisplatin 40 mg/m2 x6 (GOG-120/RTOG 90-01)",
                     setting = "LACC", ev = function() rbind(rt_schedule(), cis_weekly())),
  ccrt_pembro = list(label = "S4 CCRT + pembrolizumab (KEYNOTE-A18)", setting = "LACC",
                     ev = function() rbind(rt_schedule(), cis_weekly(), pembro_a18())),
  ccrt_a18    = list(label = "S3b CCRT in the KEYNOTE-A18 high-risk population", setting = "A18",
                     ev = function() rbind(rt_schedule(), cis_weekly())),
  ccrt_pembro_a18 = list(label = "S4b CCRT + pembrolizumab in the KEYNOTE-A18 population",
                     setting = "A18", ev = function() rbind(rt_schedule(), cis_weekly(), pembro_a18())),
  ccrt_gap    = list(label = "S5 CCRT with a 14-day break (OTT ~61 d)", setting = "LACC",
                     ev = function() rbind(rt_schedule(gap_d = 14), cis_weekly())),
  interlace   = list(label = "S6 Induction carboplatin AUC2 + paclitaxel 80 weekly x6, then CCRT (INTERLACE)",
                     setting = "LACC",
                     ev = function() rbind(carbo(0, 6, 2, 7), pac(0, 6, 80, 7, dur_h = 1),
                                           rt_schedule(42), cis_weekly(42)), t0 = 42),
  tp          = list(label = "S7 Paclitaxel 175 + cisplatin 50 q3w x6 (GOG-240 control)", setting = "RM1",
                     ev = function() rbind(pac(), cis_q3w()), scan = c(42, 42)),
  tp_bev      = list(label = "S8 TP + bevacizumab 15 mg/kg q3w (GOG-240)", setting = "RM1",
                     ev = function() rbind(pac(), cis_q3w(), bev()), scan = c(42, 42)),
  tp_bev_pem  = list(label = "S9 TP + bevacizumab + pembrolizumab (KEYNOTE-826)", setting = "RM1",
                     ev = function() rbind(pac(), cis_q3w(), bev(), pembro()), scan = c(63, 63)),
  pembro_2l   = list(label = "S10 Pembrolizumab monotherapy, 2L (KEYNOTE-158)", setting = "RM2",
                     ev = function() pembro(), scan = c(63, 63)),
  tv_2l       = list(label = "S11 Tisotumab vedotin 2 mg/kg q3w, 2L (innovaTV 301)", setting = "RM2",
                     ev = function() tisotumab(), scan = c(42, 42)),
  icc_2l      = list(label = "S12 Investigator-choice chemotherapy, 2L (innovaTV 301 control)",
                     setting = "RM2", ev = function() icc(), scan = c(42, 42))
)
## KEYNOTE-826 control arm (placebo + TP +/- bev, 63 % bev) is built by mixing S7/S8.

## -----------------------------------------------------------------------------
## Virtual populations
##   LACC_RTOG : FIGO IB2-IVA high-risk mix of RTOG 90-01 / GOG-120
##   LACC_A18  : KEYNOTE-A18 high risk (IB2-IIB node+, III-IVA): larger, more micromets
##   RM1       : first-line persistent / recurrent / metastatic
##   RM2       : platinum-pretreated second line (larger resistant fraction)
## -----------------------------------------------------------------------------
cc_vpop <- function(n = 400, setting = c("LACC_RTOG", "LACC_A18", "RM1", "RM2"),
                    seed = 2026) {
  setting <- match.arg(setting)
  set.seed(seed)
  ln <- function(med, sd) med*exp(rnorm(n, 0, sd))
  ## volume doubling time at baseline (d): primary LACC ~60 d [A]; recurrent /
  ## metastatic disease grows faster (~40 d) [C: untreated-arm PFS]
  td  <- if (setting %in% c("RM1", "RM2")) ln(40, 0.35) else ln(60, 0.35)
  vp <- data.frame(ID = seq_len(n))
  vp$ALPHA <- ln(0.33, 0.18)
  vp$CSENS <- ln(1, 0.45)
  vp$KIM   <- ln(0.006, 1.0)
  ## CPS: ~11 % CPS<1 (KEYNOTE-826), the rest lognormal
  cpsneg <- runif(n) < 0.11
  vp$P0   <- ifelse(cpsneg, 0.1, ln(1.5, 0.6))
  vp$TF   <- ln(1, 1.2)
  vp$SSCC <- ln(0.18, 0.8)
  vp$CPS1 <- as.integer(!cpsneg)
  if (setting %in% c("LACC_RTOG", "LACC_A18")) {
    v0   <- if (setting == "LACC_RTOG") ln(35, 0.6) else ln(50, 0.6)
    pm   <- if (setting == "LACC_RTOG") 0.30 else 0.36
    hasM <- runif(n) < pm
    m0   <- ln(1e-5, 1.5)                             # occult micrometastases (cm3)
    rf   <- ln(1e-3, 1.0)
    vp$LL0  <- log(v0)
    vp$LMS0 <- ifelse(hasM, log(m0*(1 - rf)), -50)
    vp$LMR0 <- ifelse(hasM, log(m0*rf), -50)
  } else {
    m0 <- ln(30, 0.7)                                  # measurable metastatic burden (cm3)
    rf <- if (setting == "RM1") ln(0.02, 1.0) else ln(0.25, 1.0)
    rf <- pmin(rf, 0.9)
    vp$LL0  <- -50
    vp$LMS0 <- log(m0*(1 - rf))
    vp$LMR0 <- log(m0*rf)
  }
  ## Gompertz rate giving the sampled doubling time at the baseline burden, net of
  ## baseline immune kill (so that immune pressure is already in the untreated growth)
  vtot <- exp(vp$LL0) + exp(vp$LMS0) + exp(vp$LMR0)
  kim0 <- vp$KIM/(1 + vp$P0)
  if (setting %in% c("RM1", "RM2")) {
    vp$HAHN <- 1; vp$KM0 <- (0.8/0.005)*vtot^(1/3); K <- vp$KM0
  } else {
    vp$HAHN <- 0; vp$KM0 <- 800; K <- 1500
  }
  vp$G <- (log(2)/td + kim0)/log(K/vtot)
  vp$LFLOOR <- -log(1e8)
  vp$U_LOCAL <- runif(n); vp$U_MET <- runif(n)
  vp$setting <- setting
  vp
}

## -----------------------------------------------------------------------------
## Simulation
## -----------------------------------------------------------------------------
cc_sim <- function(mod, vp, events = NULL, end = 1095, delta = 1) {
  idata <- vp[, intersect(names(vp), c("ID", names(param(mod))))]
  if (is.null(events)) {
    out <- mrgsim_i(mod, idata = idata, end = end, delta = delta, obsonly = TRUE)
  } else {
    d <- do.call(rbind, lapply(vp$ID, function(i) cbind(ID = i, events)))
    d <- d[order(d$ID, d$time), ]
    out <- mrgsim_d(mod, data = d, idata = idata, end = end, delta = delta,
                    obsonly = TRUE)
  }
  as.data.frame(out)
}
mrgsim_i <- function(mod, idata, ...) mrgsim(mod, idata = idata, ...)
mrgsim_d <- function(mod, data, idata, ...) mrgsim(mod, data = data, idata = idata, ...)

## -----------------------------------------------------------------------------
## Clinical read-outs
## -----------------------------------------------------------------------------
## LACC: local failure if U_LOCAL > TCP = exp(-N_LOCAL at its minimum) and the local
## tumour regrows to >= 1 cm3 (or never falls below it by day 120 = persistent
## disease); distant failure if U_MET > exp(-N_MET min) and metastases reach 1 cm3.
cc_lacc_endpoints <- function(sim, vp, t_assess = 120, detect = 1, t0 = 0) {
  t_assess <- t_assess + t0
  sim %>% group_by(ID) %>% group_modify(function(d, k) {
    p <- vp[vp$ID == k$ID, ]
    tcpL <- exp(-min(d$N_LOCAL))
    tcpM <- if (p$LMS0 < -40) 1 else exp(-min(d$N_MET))
    failL <- p$U_LOCAL > tcpL
    failM <- p$U_MET > tcpM
    persist <- d$V_LOCAL[d$time == t_assess] >= detect
    tL <- Inf
    if (failL) {
      if (persist) tL <- t_assess else {
        idx <- which(d$time > t_assess & d$V_LOCAL >= detect)
        if (length(idx)) tL <- d$time[min(idx)]
      }
    }
    tM <- Inf
    if (failM) { idx <- which(d$V_MET >= detect); if (length(idx)) tM <- d$time[min(idx)] }
    nadir_t <- d$time[which.min(d$V_LOCAL)]
    data.frame(TCP = tcpL, local_fail = is.finite(tL), t_local = tL,
               dist_fail = is.finite(tM), t_dist = tM, t_pfs = min(tL, tM),
               CR120 = !persist,
               vrel_d35 = d$V_LOCAL[d$time == t0 + 35]/d$V_LOCAL[d$time == t0],
               scc_end = d$SCC[d$time == t0 + 90], hpv_end = d$HPV[d$time == t0 + 60])
  }) %>% ungroup()
}
## R/M: RECIST on V_MET at scans every 6 weeks (9 weeks after 48 weeks).
## Response: volume <= 0.343 x baseline (30 % diameter fall) on two consecutive scans
## (confirmed, as in GOG-240 / KEYNOTE-826 / innovaTV 301);
## progression: volume >= 1.728 x nadir (20 % diameter rise).
cc_rm_endpoints <- function(sim, first = 42, every = 42) {
  scans <- unique(c(seq(first, 1095, every)))
  sim %>% filter(time %in% c(0, scans)) %>% group_by(ID) %>%
    summarise(
      bor = min(V_MET[time > 0]/V_MET[time == 0]),
      conf = {                              # confirmed: two consecutive responding scans
        r <- (V_MET/V_MET[1] <= 0.343)[-1]
        any(r[-1] & r[-length(r)])
      },
      t_pfs = {
        v <- V_MET; t <- time; nad <- v[1]; tp <- Inf
        for (j in seq_along(t)[-1]) {
          if (v[j] >= 1.728*nad) { tp <- t[j]; break }
          nad <- min(nad, v[j])
        }
        tp
      }, .groups = "drop") %>%
    mutate(resp = conf, resp_unconf = bor <= 0.343)
}
km_median <- function(t, end = 1095) {
  t <- sort(t); n <- length(t)
  s <- 1 - seq_len(n)/n
  i <- which(s <= 0.5 & is.finite(t))
  if (!length(i)) return(NA_real_)
  t[min(i)]
}
surv_at <- function(t, at) mean(t > at)
## proportional-hazards approximation of the hazard ratio from two event-time vectors
hr_exp <- function(t_trt, t_ctl, end = 1095) {
  ev <- function(t) sum(is.finite(t) & t <= end)
  ex <- function(t) sum(pmin(t, end))
  (ev(t_trt)/ex(t_trt))/(ev(t_ctl)/ex(t_ctl))
}

## -----------------------------------------------------------------------------
## Run one named scenario on a virtual population and return per-patient endpoints
## -----------------------------------------------------------------------------
cc_run <- function(nm, mod, vp, end = NULL) {
  s <- cc_scenarios[[nm]]
  if (is.null(end)) end <- if (s$setting %in% c("LACC", "A18")) 1825 else 1095
  sim <- cc_sim(mod, vp, s$ev(), end = end)
  e <- if (s$setting %in% c("LACC", "A18")) cc_lacc_endpoints(sim, vp, t0 = s$t0 %||% 0)
       else cc_rm_endpoints(sim, first = s$scan[1] %||% 42, every = s$scan[2] %||% 42)
  e$scenario <- nm
  e
}
`%||%` <- function(a, b) if (is.null(a)) b else a

cc_summary <- function(e) {
  if ("TCP" %in% names(e)) {
    data.frame(PFS_2y = 100*surv_at(e$t_pfs, 730), PFS_3y = 100*surv_at(e$t_pfs, 1095),
               PFS_5y = 100*surv_at(e$t_pfs, 1825), local_fail = 100*mean(e$local_fail),
               distant = 100*mean(e$dist_fail), CR = 100*mean(e$CR120),
               ORR = NA, mPFS_mo = NA)
  } else {
    data.frame(PFS_2y = 100*surv_at(e$t_pfs, 730), PFS_3y = NA, PFS_5y = NA,
               local_fail = NA, distant = NA, CR = NA, ORR = 100*mean(e$resp),
               mPFS_mo = km_median(e$t_pfs)/30.44)
  }
}

## -----------------------------------------------------------------------------
## Main: run every scenario and print a summary (Rscript cc_mrgsolve_model.R)
## -----------------------------------------------------------------------------
cc_vpops <- function(n = 300) list(LACC = cc_vpop(n, "LACC_RTOG"), A18 = cc_vpop(n, "LACC_A18"),
                                   RM1 = cc_vpop(n, "RM1"), RM2 = cc_vpop(n, "RM2"))
cc_main <- function(n = 300, mod = cc_build(), vps = cc_vpops(n), which = names(cc_scenarios)) {
  tab <- do.call(rbind, lapply(which, function(nm) {
    s <- cc_scenarios[[nm]]
    vp <- vps[[s$setting]]
    cbind(scenario = s$label, round(cc_summary(cc_run(nm, mod, vp)), 1))
  }))
  print(tab, right = FALSE)
  invisible(tab)
}

if (sys.nframe() == 0) cc_main()
