###############################################################################
##  Alcohol Use Disorder (AUD) — Quantitative Systems Pharmacology model
##  ---------------------------------------------------------------------------
##  aud_mrgsolve_model.R          companion to aud_qsp_model.dot
##
##  WHY THIS MODEL IS BUILT AS A CLOSED LOOP
##  ----------------------------------------
##  In every other model in this library the dose is an input. In AUD the dose
##  is an OUTPUT: the patient chooses it, and the pharmacology of what they
##  already drank is what does the choosing. So `drinks per day` is not a
##  covariate here — it is a model variable, generated each simulated evening
##  from the state of the reward, stress and control systems:
##
##      DRIVE ──► drinks/day ──► ethanol PK ──► MOR/dopamine reinforcement
##        ▲                                            │
##        │                                            ▼
##        └── craving ◄── negative affect ◄── allostatic neuroadaptation
##                                                     │
##                          withdrawal (unmasked when BAC falls) ──┘
##
##  Consequences of building it this way:
##    * the disease is GENERATED, not assumed. A healthy drinker and a severe
##      AUD patient differ only in environment (ENVDRIVE) and vulnerability
##      (VULN); the escalation trajectory is emergent.
##    * a medication does not "reduce the endpoint" — it perturbs one arm of
##      the loop and the loop finds a new operating point. That is why
##      naltrexone and acamprosate move DIFFERENT endpoints (see §Validation).
##    * withdrawal is not a separate model. It is what happens to the same
##      equations when ethanol input stops while the adaptation states are
##      still elevated.
##
##  TWO PHARMACOLOGICALLY SEPARATE ARMS ARE MODELLED EXPLICITLY
##  ------------------------------------------------------------
##    (A) POSITIVE-REINFORCEMENT ARM  ethanol → β-endorphin → MOR → disinhibits
##        VTA GABA → phasic dopamine → within-episode escalation (priming).
##        Cut by naltrexone / 6-β-naltrexol / nalmefene / semaglutide /
##        ondansetron / baclofen / topiramate(AMPA).
##        Clinical signature: DRINKS PER DRINKING DAY, %HDD.
##    (B) NEGATIVE-REINFORCEMENT ARM  chronic ethanol → GABA-A subunit
##        reconfiguration + NR2B up + GLT-1 down + dynorphin/CRF up →
##        negative affect, insomnia, protracted withdrawal → relief craving.
##        Cut by acamprosate / gabapentin / topiramate(GABA) / benzodiazepines
##        (detox only).
##        Clinical signature: PERCENT DAYS ABSTINENT, time to first drink.
##
##  A third, upstream arm is aversive (disulfiram → ALDH2 inactivation →
##  acetaldehyde → flush), and it is gated by supervision, not by exposure.
##
##  72 ODE compartments · 268 parameters · 20 scenarios.
##
##  Run:   Rscript aud_mrgsolve_model.R
###############################################################################

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

options(stringsAsFactors = FALSE)

###############################################################################
## MODEL CODE
###############################################################################

code <- '
$PROB
# Alcohol Use Disorder QSP model (closed-loop drinking)

$PARAM @annotated
// ---------------- patient / demography -----------------------------------
BW      :  75   : body weight (kg)
SEXF    :   0   : female flag (0/1) - sets Widmark r and gastric ADH
RWIDM   : 0.68  : Widmark distribution ratio, male (L/kg)
RWIDF   : 0.55  : Widmark distribution ratio, female (L/kg)
FED     : 0.5   : fed state 0-1 (slows gastric emptying)
GDRINK  :  14   : grams ethanol per US standard drink (WHO unit = 10 g)

// ---------------- pharmacogenetics ---------------------------------------
ADHF    : 1.0   : ADH1B activity multiplier (ADH1B*2 ~ 2.5)
ALDHF   : 1.0   : ALDH2 low-Km activity multiplier (*2 het ~ 0.2, *2*2 ~ 0.03)
OPRMF   : 1.0   : OPRM1 118G MOR-blockade potency multiplier (G carrier ~ 1.6)
HTTF    : 1.0   : 5-HTTLPR LL ondansetron responsiveness multiplier
VULN    : 1.0   : composite neuro-vulnerability (family history, low LR)

// ---------------- drinking behaviour --------------------------------------
ENVDRIVE : 2.5  : environmental / social drinking pressure (drive units)
DPDMAX   : 19   : maximum sustainable drinks per day
DR50     : 5.6  : drive above threshold producing half-maximal drinks per day
DTHR     : 0.30 : drive below which no drinking episode is started (complete abstinence)
TDMID    : 20.0 : centre of the daily drinking window (h of day)
TDSIG    : 0.9  : SD of the daily drinking window (h) in a non-dependent drinker
WSPREAD  : 1.2  : widening of the drinking window with dependence (per subunit unit)
FORCEDPD : -1   : if >=0 override endogenous drinks/day (history/burn-in)
DRINKSW  : 1    : master drinking switch (0 = enforced abstinence/inpatient)
ABSTG    : 0    : abstinence goal strength 0-1 (treatment contract)
KGOAL    : 2.60 : drive suppression by a treatment goal exp(-KGOAL*ABSTG), calibrated to the COMBINE placebo + MM arm
WPFC     : 0.9  : weight of prefrontal control on drive
WPRIME   : 0.72 : opioid priming gain on within-episode consumption
ESEMINT  : 0.24 : semaglutide brake on within-episode consumption
ETPMINT  : 0.28 : topiramate brake on within-episode consumption
EBACINT  : 0.12 : baclofen brake on within-episode consumption
EONDINT  : 0.12 : ondansetron brake on within-episode consumption
MOR0     : 0.25 : baseline (drug-free, ethanol-free) MOR activation
KDRIVE   : 0.35 : drive equilibration rate (1/h)

// ---------------- ethanol ADME --------------------------------------------
KEMPT0  : 3.2   : gastric emptying rate constant (1/h), fasted
FEDK    : 0.65  : fractional slowing of emptying when fed
KAETH   : 5.0   : intestinal absorption rate constant (1/h)
KGAST   : 0.28  : gastric first-pass ADH rate constant (1/h)
GASTFM  : 1.0   : gastric ADH factor male
GASTFF  : 0.45  : gastric ADH factor female
KRENETH : 0.006 : renal + pulmonary ethanol loss (1/h)
VMADH0  : 6.40  : hepatic ADH Vmax (g/h at 70 kg)
KMADH   : 0.05  : ADH Km (g/L)
VMCYP0  : 1.20  : CYP2E1/MEOS Vmax (g/h) at CYP2E1 = 1
KMCYP   : 0.40  : MEOS Km (g/L) ~ 8-10 mM
VMCAT   : 0.30  : catalase Vmax (g/h)
KMCAT   : 0.50  : catalase Km (g/L)

// ---------------- CYP2E1 induction ----------------------------------------
KOUTCYP : 0.0072 : CYP2E1 turnover (1/h), t1/2 ~ 4 d
EMAXCYP : 1.60   : maximal fold induction above baseline
EC50CYP : 0.45   : ethanol conc for half-maximal induction (g/L)

// ---------------- acetaldehyde --------------------------------------------
VMALD2  : 5000  : ALDH2 (low Km) Vmax (uM/h)
KMALD2  : 1.0   : ALDH2 Km (uM)
VMALD1  : 26000 : ALDH1A1 (high Km) Vmax (uM/h)
KMALD1  : 150   : ALDH1A1 Km (uM)
DSFALD1 : 0.25  : fraction of ALDH1A1 inhibited by disulfiram

// ---------------- redox / lactate -----------------------------------------
KNADH   : 0.9   : NADH equilibration rate (1/h)
ENADH   : 1.8   : maximal NADH/NAD ratio rise
EC50NAD : 3.0   : ethanol oxidation flux for half-max redox shift (g/h)
LACT0   : 1.0   : baseline lactate (mmol/L)
KLACT   : 0.35  : lactate turnover (1/h)
ELACT   : 1.9   : maximal lactate rise from redox shift

// ---------------- chronic-exposure integrator ------------------------------
TAUAVG  : 72    : time constant of the chronic ethanol exposure average (h)
EC50CHR : 0.45  : chronic ethanol average giving half-maximal neuroadaptation (g/L)

// ---------------- GABA-A --------------------------------------------------
KGT     : 4.0   : GABA tone equilibration (1/h)
EMAXGA  : 2.05  : max GABA-A potentiation by ethanol (set so the habitual BAC of a tolerant drinker restores normal tone)
EC50GA  : 25.0  : ethanol concentration for half-max potentiation (mM)
ETHNM50 : 12.0  : ethanol conc that halves NMDA/excitation expression (mM)
WSUBTOL : 1.30  : subunit-reconfiguration blunting of acute potentiation
WGTSUB  : 0.65  : loss of resting GABA tone per unit subunit index
KSUBON  : 0.0720 : GABA-A reconfiguration on-rate (per CHRON unit per h)
KSUBOFF : 0.0048 : reconfiguration reversal (1/h) during drinking, t1/2 ~ 6 d
WREV    : 5.5   : acceleration of GABA-A / NMDA reversal once exposure stops
SUBMAX  : 1.0   : maximum subunit reconfiguration index

// ---------------- glutamate / NMDA ----------------------------------------
KNMON   : 0.0440 : NR2B upregulation on-rate (per CHRON unit per h)
KNMOFF  : 0.0041 : NR2B reversal (1/h), t1/2 ~ 7 d
NMMAX   : 1.0    : maximum NMDA upregulation index
KGLTON  : 0.0047 : GLT-1/xCT downregulation rate (per CHRON unit per h)
KGLTOFF : 0.0029 : GLT-1 recovery rate (1/h), t1/2 ~ 10 d
KGLU    : 1.2    : extracellular glutamate equilibration (1/h)
WGLUT   : 1.35   : glutamate rise per unit loss of GLT-1 capacity
WGLUWD   : 0.80  : withdrawal hyperglutamatergia weight
EACP    : 0.70   : maximal acamprosate normalisation of glutamate homeostasis
EC50ACP : 260    : acamprosate plasma conc for half-max effect (ng/mL)

// ---------------- opioid / dopamine ---------------------------------------
KBEND   : 2.5   : beta-endorphin equilibration (1/h)
EBEND   : 2.2   : maximal ethanol-evoked beta-endorphin rise
EC50BE  : 16.0  : ethanol conc for half-max endorphin release (mM)
KDBEND  : 3.0   : beta-endorphin KD at MOR (relative units)
KINTX   : 0.20  : naltrexone Ki at MOR (nM)
KINOL   : 5.0   : 6-beta-naltrexol Ki at MOR (nM)
KINMF   : 0.08  : nalmefene Ki at MOR (nM)
KDA     : 2.0   : accumbal dopamine equilibration (1/h)
EDAMOR  : 2.6   : dopamine gain from MOR activation
EDADIR  : 0.85  : direct (MOR-independent) ethanol dopamine component
EC50DA  : 18.0  : ethanol conc for half-max direct DA effect (mM)
EDAKOR  : 0.22  : dopamine suppression per unit dynorphin tone above 1
FTONIC  : 0.25  : fraction of the MOR gain that applies to TONIC (sub-baseline) blockade

// ---------------- incentive sensitisation / habit --------------------------
KCUEON  : 0.0055 : cue-reactivity acquisition rate (per squared reinforcement unit/h)
REINFTH : 0.35  : phasic-dopamine threshold below which no sensitisation occurs
KCUEOFF : 0.00035 : cue-reactivity extinction (1/h), t1/2 ~ 82 d
CUEMAX  : 12.0  : maximum incentive-salience index
KHABON  : 0.00130 : habit acquisition rate (1/h)
PFCH    : 0.85  : executive-control level below which habit capture begins
KHABOFF : 0.00016 : habit decay (1/h), t1/2 ~ 180 d
KALLON  : 0.00380 : allostatic set-point shift rate (per CHRON unit per h)
KALLOFF : 0.00096 : allostatic recovery (1/h), t1/2 ~ 30 d
ALLOMAX : 6.0   : maximum reward set-point shift

// ---------------- dynorphin / CRF / NPY ------------------------------------
KDYNON  : 0.0074 : dynorphin induction (per CHRON unit per h)
KDYNOFF : 0.0021 : dynorphin reversal (1/h), t1/2 ~ 14 d
DYNMAX  : 3.2   : maximum dynorphin tone
KCRFON  : 0.0062 : CeA CRF recruitment (per CHRON unit per h)
KCRFOFF : 0.0021 : CRF reversal (1/h)
CRFMAX  : 3.6   : maximum CRF tone
KNPYON  : 0.0039 : NPY depletion rate (per CHRON unit per h)
KNPYOFF : 0.0024 : NPY recovery (1/h)
KNE     : 0.8   : locus coeruleus NE equilibration (1/h)
WNECRF  : 0.55  : NE drive from CRF
WNEEXC  : 0.35  : NE drive from CNS excitation

// ---------------- HPA axis --------------------------------------------------
KCRH    : 0.9   : hypothalamic CRH turnover (1/h)
KACTH   : 1.4   : ACTH turnover (1/h)
KCORT   : 0.35  : cortisol turnover (1/h)
WCRHAM  : 0.45  : amygdalar CRF drive on PVN CRH
WCRHETH : 0.55  : acute ethanol drive on PVN CRH
EC50CRH : 20.0  : ethanol conc for half-max acute HPA activation (mM)
KGRON   : 0.0032 : GR desensitisation rate (per CHRON unit per h)
KGROFF  : 0.0016 : GR resensitisation (1/h)
WFEED   : 1.1   : strength of cortisol negative feedback

// ---------------- prefrontal control ----------------------------------------
KPFCDAM : 0.00077 : PFC erosion rate (per CHRON unit per h)
KPFCREC : 0.00048 : PFC recovery rate (1/h), t1/2 ~ 60 d
WGLUPFC : 0.22  : additional PFC impairment from extracellular glutamate

// ---------------- negative affect / sleep -----------------------------------
KNEG    : 0.25  : negative-affect equilibration (1/h)
WNCRF   : 1.35  : negative affect weight on CRF
WNDYN   : 0.95  : negative affect weight on dynorphin
WNGLU   : 0.85  : negative affect weight on glutamate
WNALLO  : 0.22  : negative affect weight on allostatic shift
WNSLP   : 0.35  : negative affect weight on sleep disruption
WNNPY   : 0.60  : NPY buffering of negative affect
KSLP    : 0.30  : sleep-disruption equilibration (1/h)
WSLPEXC : 0.85  : sleep disruption from CNS excitation
WSLPNEG : 0.45  : sleep disruption from negative affect
EGBP    : 0.90  : maximal gabapentin effect on negative affect / sleep
EC50GBP : 3.6   : gabapentin plasma conc for half-max effect (mg/L)

// ---------------- craving ----------------------------------------------------
KCRAVE  : 0.30  : craving equilibration (1/h)
WINC    : 0.42  : incentive-salience weight in craving
WREL    : 0.70  : relief (negative-affect) weight in craving
WHAB    : 1.10  : habit weight in craving
CUEEXP  : 1.0   : environmental cue-exposure multiplier

// ---------------- withdrawal / kindling ---------------------------------------
KCIWA   : 0.105 : CIWA equilibration (1/h) - sets the 24-48 h peak
CIWAMAX : 30.0  : maximum attainable CIWA-Ar score
EC50EXC : 3.40  : excitation index producing half-maximal CIWA
HILLEXC : 2.6   : Hill coefficient of the CIWA response
WNMEXC  : 1.30  : NMDA upregulation weight in the excitation index
WGAEXC  : 1.45  : GABA deficit weight in the excitation index
WNEEXC2 : 0.40  : NE weight in the excitation index
WCRFEXC : 0.45  : CRF weight in the excitation index
WKINDLE : 0.55  : kindling amplification of the excitation index
KKINON  : 0.000012 : kindling accrual per CIWA unit above threshold per h (across episodes)
CIWAKTH : 15.0  : CIWA threshold above which kindling accrues
KKINOFF : 0.000012 : kindling decay (1/h), t1/2 ~ 6.6 y
KINDMAX : 2.5   : maximum kindling index

// ---------------- aversive expectancy (disulfiram) ---------------------------
KAVON   : 0.35  : aversive-expectancy acquisition (1/h)
KAVOFF  : 0.012 : aversive-expectancy decay (1/h), t1/2 ~ 2.4 d
AVMAX   : 3.6   : maximal aversion from an acetaldehyde flush
AVAC50  : 12.0  : acetaldehyde conc for half-max flush aversion (uM)
AVHILL  : 2.0   : Hill coefficient of the flush response
WKNOW   : 2.4   : anticipatory aversion from knowing ALDH2 is blocked
SUPERV  : 0     : supervised administration flag (0/1)

// ---------------- objective biomarkers ----------------------------------------
KPETHF  : 3.00  : PEth formation (ng/mL per (g/L) per h)
KPETHE  : 0.00481 : PEth elimination (1/h), t1/2 ~ 6 d
CDT0    : 1.05  : baseline CDT (%)
KCDT    : 0.00206 : CDT turnover (1/h), t1/2 ~ 14 d
ECDT    : 2.10  : maximal CDT rise (%)
EC50CDT : 0.20  : chronic ethanol average above threshold for half-max CDT rise (g/L)
CDTHR   : 0.15  : chronic ethanol average threshold for CDT (~ 60 g/day)
GGT0    : 25.0  : baseline GGT (U/L)
KGGT    : 0.00144 : GGT turnover (1/h), t1/2 ~ 20 d
EGGT    : 120   : maximal GGT rise (U/L)
EC50GGT : 0.40  : chronic ethanol average for half-max GGT rise (g/L)
MCV0    : 90.0  : baseline MCV (fL)
KMCV    : 0.00072 : MCV turnover (1/h), t1/2 ~ 40 d
EMCV    : 13.0  : maximal MCV rise (fL)
EC50MCV : 0.30  : chronic ethanol average for half-max MCV rise (g/L)

// ---------------- liver ---------------------------------------------------------
STEAT0  : 0.03  : baseline hepatic fat fraction
KSTEAT  : 0.0035 : steatosis turnover (1/h), t1/2 ~ 8 d
ESTEAT  : 0.42  : maximal steatosis fraction
EC50ST  : 0.32  : chronic ethanol average for half-max steatosis (g/L)
LPS0    : 1.0   : baseline portal endotoxin (relative)
KLPS    : 0.09  : endotoxin turnover (1/h)
ELPS    : 3.4   : maximal endotoxin rise
EC50LPS : 0.60  : chronic ethanol average for half-max leak (g/L)
TNF0    : 1.0   : baseline TNF-alpha (relative)
KTNF    : 0.06  : TNF turnover (1/h)
ETNF    : 3.0   : maximal TNF rise
ALT0    : 22.0  : baseline ALT (U/L)
KALT    : 0.0072 : ALT turnover (1/h), t1/2 ~ 4 d
EALT    : 70.0  : maximal ALT rise (U/L)
AST0    : 20.0  : baseline AST (U/L)
KAST    : 0.0139 : AST turnover (1/h), t1/2 ~ 2 d
EAST    : 185   : maximal AST rise (U/L) - larger than ALT (AST/ALT > 2)
KFIBON  : 0.0000090 : fibrosis accrual per TNF unit per h
KFIBOFF : 0.0000042 : fibrosis regression (1/h)
FIBMAX  : 4.0   : maximum fibrosis stage

// ---------------- nutrition / cardiovascular -------------------------------------
THIA0   : 1.0   : baseline thiamine status (relative)
KTHIA   : 0.0035 : thiamine turnover (1/h)
ETHIA   : 0.80  : maximal fractional thiamine depletion
EC50TH  : 0.26  : chronic ethanol average for half-max depletion (g/L)
THIADOSE: 0     : exogenous thiamine input (relative units per h)
SBP0    : 125   : baseline systolic BP (mmHg)
KSBP    : 0.0062 : SBP turnover (1/h), t1/2 ~ 4.7 d
ESBP    : 16.0  : maximal SBP rise (mmHg)
EC50SBP : 0.55  : chronic ethanol average for half-max BP rise (g/L)
KCMYO   : 0.0000060 : cardiomyopathy accrual (per g/L per h)
KCMYOR  : 0.0000030 : cardiomyopathy recovery (1/h)

// ---------------- naltrexone PK/PD --------------------------------------------
KANTX   : 1.5   : naltrexone absorption (1/h)
FNTX    : 0.10  : naltrexone systemic bioavailability (high first pass)
FMNOL   : 0.55  : PRESYSTEMIC fraction of an oral dose converted to 6-beta-naltrexol
FSYSNOL : 0.12  : fraction of SYSTEMIC naltrexone clearance yielding 6-beta-naltrexol
VNTX    : 1100  : naltrexone V (L)
CLNTX   : 190   : naltrexone CL (L/h), t1/2 ~ 4 h
VNOL    : 300   : 6-beta-naltrexol V (L)
CLNOL   : 16.0  : 6-beta-naltrexol CL (L/h), t1/2 ~ 13 h
KRELDEP : 0.0045 : XR-naltrexone depot release (1/h)
FDEPBRST: 0.05  : XR-naltrexone initial burst fraction

// ---------------- acamprosate / disulfiram --------------------------------------
KAACP   : 0.25  : acamprosate absorption (1/h)
FACP    : 0.11  : acamprosate bioavailability
VACP    : 1100  : acamprosate apparent V (L)
CLACP   : 22.9  : acamprosate CL/F (L/h); set to Cavg ~400 ng/mL at 2 g/day
KADSF   : 0.9   : disulfiram absorption (1/h)
FDSF    : 0.85  : disulfiram bioavailability
VDSF    : 200   : disulfiram (+ active metabolite) V (L)
CLDSF   : 16.0  : disulfiram CL (L/h), t1/2 ~ 8.7 h
KINACT  : 0.055 : ALDH2 inactivation rate (per mg/L per h)
KSYNALD : 0.0058 : ALDH2 resynthesis (1/h), t1/2 ~ 5 d

// ---------------- topiramate / gabapentin / baclofen -----------------------------
KATPM   : 0.7   : topiramate absorption (1/h)
FTPM    : 0.80  : topiramate bioavailability
VTPM    : 49.0  : topiramate V (L)
CLTPM   : 1.62  : topiramate CL (L/h), t1/2 ~ 21 h
ETPMDA  : 0.80  : topiramate blunting of ethanol-evoked dopamine (AMPA/GluK1)
ETPMGA  : 0.50  : topiramate GABA-A potentiation
EC50TPM : 5.5   : topiramate conc for half-max effect (mg/L)
KAGBP   : 1.1   : gabapentin absorption (1/h)
FGBP    : 0.35  : gabapentin bioavailability at 600 mg (saturable LAT1)
VGBP    : 58.0  : gabapentin V (L)
CLGBP   : 6.7   : gabapentin CL (L/h)
KABAC   : 1.3   : baclofen absorption (1/h)
FBAC    : 0.70  : baclofen bioavailability
VBAC    : 59.0  : baclofen V (L)
CLBAC   : 10.2  : baclofen CL (L/h)
EBAC    : 0.40  : maximal baclofen blunting of ethanol-evoked dopamine
EC50BAC : 300   : baclofen conc for half-max effect (ng/mL)

// ---------------- nalmefene / ondansetron / semaglutide / benzodiazepine ----------
KANMF   : 1.1   : nalmefene absorption (1/h)
FNMF    : 0.41  : nalmefene bioavailability
VNMF    : 602   : nalmefene V (L)
CLNMF   : 33.4  : nalmefene CL (L/h), t1/2 ~ 12.5 h
EKORNMF : 0.30  : nalmefene KOR partial-agonist capping of dynorphin tone
EC50KOR : 8.0   : nalmefene conc for half-max KOR effect (nM)
KAOND   : 1.4   : ondansetron absorption (1/h)
FOND    : 0.60  : ondansetron bioavailability
VOND    : 160   : ondansetron V (L)
CLOND   : 27.7  : ondansetron CL (L/h)
EOND    : 0.30  : maximal 5-HT3 blockade of ethanol-evoked dopamine
EC50OND : 0.45  : ondansetron conc for half-max effect (ug/L)
KASEM   : 0.020 : semaglutide SC absorption (1/h)
FSEM    : 0.89  : semaglutide bioavailability
VSEM    : 12.5  : semaglutide V (L)
CLSEM   : 0.0525 : semaglutide CL (L/h), t1/2 ~ 7 d
ESEMDA  : 0.40  : semaglutide blunting of ethanol-evoked dopamine
ESEMCUE : 0.35  : semaglutide blunting of incentive salience
EC50SEM : 12.0  : semaglutide conc for half-max effect (nM)
VBZD    : 80.0  : benzodiazepine (diazepam-equivalent) V (L)
CLBZD   : 1.85  : benzodiazepine CL (L/h), t1/2 ~ 30 h
BZDON   : 0     : symptom-triggered benzodiazepine protocol flag (0/1)
BZDGAIN : 0.18  : mg diazepam-equivalent per CIWA unit above threshold per h
BZDTHR  : 8.0   : CIWA-Ar threshold for symptom-triggered dosing
BZDDUR  : 168   : duration of the benzodiazepine protocol (h)
BZDMAXR : 4.0   : maximum benzodiazepine infusion rate (mg/h)
EBZD    : 1.60  : maximal benzodiazepine GABA-A substitution
EC50BZD : 0.30  : benzodiazepine conc for half-max GABA effect (mg/L)
PRAZON  : 0     : prazosin flag (0/1)
EPRAZ   : 0.45  : fractional alpha1 blockade with prazosin

$INIT @annotated
ETH_ST : 0 : stomach ethanol (g)
ETH_GUT : 0 : intestinal ethanol (g)
ETH_C : 0 : central ethanol amount (g)
ACD : 0 : blood acetaldehyde (uM)
ACT : 0 : acetate (mmol/L)
CYP2E1 : 1 : CYP2E1 relative content (fold of baseline)
NADH : 1 : hepatic NADH/NAD+ ratio (relative)
LACT : 1.0 : lactate (mmol/L)
ETHAVG : 0 : chronic ethanol exposure average (g/L)
ETOHCUM : 0 : cumulative ethanol consumed (g)
PETH : 0 : phosphatidylethanol 16:0/18:1 (ng/mL)
CDT : 1.05 : carbohydrate-deficient transferrin (%)
GGT : 25 : gamma-glutamyl transferase (U/L)
MCV : 90 : mean corpuscular volume (fL)
GABA_TONE : 1 : net GABAergic inhibitory tone (relative, 1 = normal)
GLU_NAC : 1 : extracellular glutamate NAc/mPFC (relative)
DA_NAC : 1 : accumbal dopamine (relative)
BEND : 1 : beta-endorphin tone (relative)
NE_LC : 1 : locus coeruleus noradrenergic output (relative)
CRAVE : 0 : composite craving (PACS-like 0-30)
DRIVE : 0 : net drinking drive (drive units)
GABAA_SUB : 0 : GABA-A subunit reconfiguration index (0-1)
NMDA_UP : 0 : NR2B/NMDA upregulation index (0-1)
GLT1 : 1 : astrocytic GLT-1/xCT capacity (relative, 1 = normal)
DYN : 1 : dynorphin/KOR tone (relative)
CRF_CEA : 1 : extended-amygdala CRF tone (relative)
NPY_CEA : 1 : extended-amygdala NPY (relative)
ALLO : 0 : allostatic reward set-point shift
CUE : 0 : cue-conditioned incentive salience
HABIT : 0 : dorsolateral striatal habit strength (0-1)
PFC : 1 : prefrontal executive control capacity (relative)
CRH_HYP : 1 : hypothalamic CRH (relative)
ACTH : 1 : ACTH (relative)
CORT : 1 : plasma cortisol (relative)
GR_SENS : 1 : glucocorticoid receptor sensitivity (relative)
NEGAFF : 0 : negative affect index
SLEEPD : 0 : sleep disruption index
CIWA : 0 : CIWA-Ar withdrawal score
KINDLE : 0 : withdrawal kindling index
AVEXP : 0 : aversive expectancy (disulfiram)
STEAT : 0.03 : hepatic steatosis fraction
LPS : 1 : portal endotoxin (relative)
TNFA : 1 : hepatic TNF-alpha (relative)
ALT : 22 : alanine aminotransferase (U/L)
AST : 20 : aspartate aminotransferase (U/L)
FIB : 0 : liver fibrosis stage (0-4)
THIA : 1 : thiamine status (relative)
SBP : 125 : systolic blood pressure (mmHg)
CMYO : 0 : alcoholic cardiomyopathy index (LVEF decrement units)
NTX_GUT : 0 : naltrexone gut (mg)
NTX_C : 0 : naltrexone central (mg)
NTXOL : 0 : 6-beta-naltrexol central (mg)
NTX_DEP : 0 : XR-naltrexone depot (mg)
ACP_GUT : 0 : acamprosate gut (mg)
ACP_C : 0 : acamprosate central (mg)
DSF_GUT : 0 : disulfiram gut (mg)
DSF_C : 0 : disulfiram + active metabolites central (mg)
ALDH2A : 1 : fraction of ALDH2 catalytically active (0-1)
TPM_GUT : 0 : topiramate gut (mg)
TPM_C : 0 : topiramate central (mg)
GBP_GUT : 0 : gabapentin gut (mg)
GBP_C : 0 : gabapentin central (mg)
BACL_GUT : 0 : baclofen gut (mg)
BACL_C : 0 : baclofen central (mg)
NMF_GUT : 0 : nalmefene gut (mg)
NMF_C : 0 : nalmefene central (mg)
OND_GUT : 0 : ondansetron gut (mg)
OND_C : 0 : ondansetron central (mg)
SEM_SC : 0 : semaglutide SC depot (mg)
SEM_C : 0 : semaglutide central (mg)
BZD_C : 0 : benzodiazepine central (mg diazepam-equivalent)
BZDCUM : 0 : cumulative benzodiazepine dose (mg diazepam-equivalent)

$GLOBAL
#define POSPART(x) ((x) > 0 ? (x) : 0.0)
#define MWETH 46.07
#define MWNTX 341.4
#define MWNOL 343.4
#define MWNMF 339.4
#define MWSEM 4113.6

$MAIN
double RWID  = SEXF > 0.5 ? RWIDF : RWIDM;
double VD    = RWID * BW;
double GASTF = SEXF > 0.5 ? GASTFF : GASTFM;
double VMADH = VMADH0 * pow(BW/70.0, 0.75);
double VMCYP = VMCYP0 * pow(BW/70.0, 0.75);
double KEMPT = KEMPT0 * (1.0 - FEDK*FED);

$ODE
// =====================================================================
// 0. concentrations
// =====================================================================
double AETH  = POSPART(ETH_C);
double CETH  = AETH / VD;                 // g/L
double BAC   = CETH / 10.0;               // g/dL
double ETHMM = CETH / 0.04607;            // mM (brain == plasma)

double CNTX  = POSPART(NTX_C)  / VNTX * 1e6 / 1000.0;    // ng/mL
double CNOL  = POSPART(NTXOL)  / VNOL * 1e6 / 1000.0;    // ng/mL
double CACP  = POSPART(ACP_C)  / VACP * 1e6 / 1000.0;    // ng/mL
double CDSF  = POSPART(DSF_C)  / VDSF;                   // mg/L
double CTPM  = POSPART(TPM_C)  / VTPM;                   // mg/L
double CGBP  = POSPART(GBP_C)  / VGBP;                   // mg/L
double CBAC  = POSPART(BACL_C) / VBAC * 1e6 / 1000.0;    // ng/mL
double CNMF  = POSPART(NMF_C)  / VNMF * 1e6 / 1000.0;    // ng/mL
double COND  = POSPART(OND_C)  / VOND * 1e6 / 1000.0;    // ug/L
double CSEM  = POSPART(SEM_C)  / VSEM * 1e6 / 1000.0;    // ug/L
double CBZD  = POSPART(BZD_C)  / VBZD;                   // mg/L

double NTXnM = CNTX / MWNTX * 1000.0;     // nM
double NOLnM = CNOL / MWNOL * 1000.0;
double NMFnM = CNMF / MWNMF * 1000.0;
double SEMnM = CSEM / MWSEM * 1000.0;

// =====================================================================
// 1. drug pharmacodynamic effect fractions
// =====================================================================
double ACPEFF  = EACP   * CACP  / (EC50ACP + CACP);
double TPMDA   = ETPMDA * CTPM  / (EC50TPM + CTPM);
double TPMGA   = ETPMGA * CTPM  / (EC50TPM + CTPM);
double GBPEFF  = EGBP   * CGBP  / (EC50GBP + CGBP);
double BACEFF  = EBAC   * CBAC  / (EC50BAC + CBAC);
double ONDEFF  = EOND * HTTF * COND / (EC50OND + COND);
double SEMDA   = ESEMDA  * SEMnM / (EC50SEM + SEMnM);
double SEMCUE  = ESEMCUE * SEMnM / (EC50SEM + SEMnM);
double BZDEFF  = EBZD   * CBZD  / (EC50BZD + CBZD);
double KOREFF  = EKORNMF* NMFnM / (EC50KOR + NMFnM);
double A1BLK   = PRAZON > 0.5 ? EPRAZ : 0.0;

// competitive MOR antagonism (naltrexone + 6-beta-naltrexol + nalmefene)
double ANTAG = OPRMF * (NTXnM/KINTX + NOLnM/KINOL + NMFnM/KINMF);
double MORACT = (BEND/KDBEND) / (1.0 + BEND/KDBEND + ANTAG);

// =====================================================================
// 2. drinking behaviour — the dose is generated here
// =====================================================================
double DRIVE_T = (CRAVE + ENVDRIVE)
                 * (1.0 / (1.0 + WPFC*PFC))
                 * exp(-KGOAL*ABSTG)
                 / (1.0 + AVEXP);
double DRIVE_E = POSPART(DRIVE - DTHR);   // an episode needs a minimum drive
double DPD_END = DPDMAX * DRIVE_E / (DR50 + DRIVE_E);
double DPD     = (FORCEDPD >= 0.0) ? FORCEDPD : DPD_END;

double SEMFR = SEMnM/(EC50SEM + SEMnM);
double TPMFR = CTPM /(EC50TPM + CTPM);
double BACFR = CBAC /(EC50BAC + CBAC);
double ONDFR = HTTF*COND/(EC50OND + COND);
double PRIMEF = 1.0 + WPRIME*(MORACT - MOR0)
                - ESEMINT*SEMFR - ETPMINT*TPMFR - EBACINT*BACFR - EONDINT*ONDFR;
if(PRIMEF < 0.08) PRIMEF = 0.08;

// A non-dependent drinker drinks in a narrow evening window. With dependence
// the pattern spreads across the day (loss of control over the pattern), which
// is what keeps the tolerant brain near its substituted set point.
double TDSIGE = TDSIG*(1.0 + WSPREAD*GABAA_SUB);
double tod  = SOLVERTIME - 24.0*floor(SOLVERTIME/24.0);
double dtod = tod - TDMID;
if(dtod >  12.0) dtod -= 24.0;
if(dtod < -12.0) dtod += 24.0;
double wgt  = exp(-0.5*pow(dtod/TDSIGE, 2.0)) / (TDSIGE*2.5066283);
double DPD_ACT   = DPD * PRIMEF * DRINKSW;
double RATE_ETH  = DPD_ACT * GDRINK * wgt;         // g/h into stomach

// =====================================================================
// 3. ethanol ADME
// =====================================================================
double VADH  = VMADH*ADHF   * CETH / (KMADH + CETH);
double VMEOS = VMCYP*CYP2E1 * CETH / (KMCYP + CETH);
double VCAT  = VMCAT        * CETH / (KMCAT + CETH);
double VOX   = VADH + VMEOS + VCAT;                // g/h

dxdt_ETH_ST  = RATE_ETH - KEMPT*ETH_ST - KGAST*GASTF*ETH_ST;
dxdt_ETH_GUT = KEMPT*ETH_ST - KAETH*ETH_GUT;
dxdt_ETH_C   = KAETH*ETH_GUT - VOX - KRENETH*AETH;
dxdt_ETOHCUM = RATE_ETH;

// CYP2E1 induction (protein stabilisation)
double CYPTGT = 1.0 + EMAXCYP*CETH/(EC50CYP + CETH);
dxdt_CYP2E1  = KOUTCYP*(CYPTGT - CYP2E1);

// acetaldehyde: production from every oxidative route
double PRODACD = VOX / MWETH * 1e6 / VD;                      // uM/h
double DSFINH  = 1.0 - ALDH2A;                                // fraction inactivated
double VMA2    = VMALD2 * ALDHF * ALDH2A;
double VMA1    = VMALD1 * (1.0 - DSFALD1*DSFINH);
double CACD    = POSPART(ACD);
double ELIMACD = VMA2*CACD/(KMALD2 + CACD) + VMA1*CACD/(KMALD1 + CACD);
dxdt_ACD = PRODACD - ELIMACD;
dxdt_ACT = ELIMACD/1000.0 - 3.0*ACT;

// redox
double NADTGT = 1.0 + ENADH*VOX/(EC50NAD + VOX);
dxdt_NADH = KNADH*(NADTGT - NADH);
double LACTGT = LACT0 + ELACT*(NADH - 1.0)/ENADH;
dxdt_LACT = KLACT*(LACTGT - LACT);

// chronic exposure integrator
dxdt_ETHAVG = (CETH - ETHAVG)/TAUAVG;

// =====================================================================
// 4. objective biomarkers
// =====================================================================
dxdt_PETH = KPETHF*CETH - KPETHE*PETH;
double CDTDRV = POSPART(ETHAVG - CDTHR);
dxdt_CDT  = KCDT*(CDT0 + ECDT*CDTDRV/(EC50CDT + CDTDRV) - CDT);
dxdt_GGT  = KGGT*(GGT0 + EGGT*ETHAVG/(EC50GGT + ETHAVG) - GGT);
dxdt_MCV  = KMCV*(MCV0 + EMCV*ETHAVG/(EC50MCV + ETHAVG) - MCV);

// chronic-exposure driver of every slow neuroadaptation: adaptation
// responds to SUSTAINED exposure, not to a single evening. This is what
// separates a stable social drinker from an escalating one.
double CHRON = ETHAVG*ETHAVG/(EC50CHR*EC50CHR + ETHAVG*ETHAVG);

// =====================================================================
// 5. GABA-A signalling and tolerance
// =====================================================================
double GAPOT = EMAXGA*ETHMM/(EC50GA + ETHMM) / (1.0 + WSUBTOL*GABAA_SUB);
double GTTGT = 1.0 + GAPOT + BZDEFF + TPMGA - WGTSUB*GABAA_SUB;
dxdt_GABA_TONE = KGT*(GTTGT - GABA_TONE);
// Reversal of the acute-withdrawal arm (GABA-A subunits, NR2B) accelerates
// once the exposure stops: this is what makes uncomplicated withdrawal resolve
// in 5-7 days while the dynorphin / CRF / allostatic arm (protracted
// abstinence) still takes weeks.
double REVF = 1.0 + WREV*(1.0 - CHRON);
dxdt_GABAA_SUB = KSUBON*VULN*CHRON*(SUBMAX - GABAA_SUB) - KSUBOFF*REVF*GABAA_SUB;

// =====================================================================
// 6. glutamate / NMDA
// =====================================================================
dxdt_NMDA_UP = KNMON*VULN*CHRON*(NMMAX - NMDA_UP) - KNMOFF*REVF*NMDA_UP;
dxdt_GLT1    = -KGLTON*CHRON*GLT1 + KGLTOFF*(1.0 + 2.0*ACPEFF)*(1.0 - GLT1);
double GLTCAP = GLT1 < 0.05 ? 0.05 : GLT1;
double ETHSUP = 1.0 - ETHMM/(ETHNM50 + ETHMM);   // acute ethanol occupancy:
                                                 // NMDA antagonism + anxiolysis
double WDGATE = NMDA_UP*ETHSUP;
double GLUTGT = 1.0 + WGLUT*(1.0/GLTCAP - 1.0) + WGLUWD*WDGATE;
GLUTGT = 1.0 + (GLUTGT - 1.0)*(1.0 - ACPEFF);
dxdt_GLU_NAC = KGLU*(GLUTGT - GLU_NAC);

// =====================================================================
// 7. opioid -> dopamine reinforcement arm
// =====================================================================
double BETGT = 1.0 + EBEND*ETHMM/(EC50BE + ETHMM);
dxdt_BEND = KBEND*(BETGT - BEND);

double DIRDA = EDADIR*ETHMM/(EC50DA + ETHMM)
               * (1.0 - ONDEFF) * (1.0 - SEMDA) * (1.0 - BACEFF) * (1.0 - TPMDA);
double MORPH = MORACT - MOR0;
double DAMOR = MORPH >= 0.0 ? EDAMOR*MORPH : EDAMOR*FTONIC*MORPH;
double DATGT = 1.0 + DAMOR + DIRDA - EDAKOR*POSPART(DYN - 1.0);
if(DATGT < 0.05) DATGT = 0.05;
dxdt_DA_NAC = KDA*(DATGT - DA_NAC);

// =====================================================================
// 8. incentive sensitisation, habit, allostasis
// =====================================================================
double REINF = POSPART(DA_NAC - 1.0);
double SENS  = POSPART(REINF - REINFTH);
dxdt_CUE   = KCUEON*VULN*SENS*SENS*(CUEMAX - CUE)*(1.0 - SEMCUE) - KCUEOFF*CUE;
double DRINKFLAG = ETHMM/(25.0 + ETHMM);
double PFCGATE   = POSPART(1.0 - PFC/PFCH);
dxdt_HABIT = KHABON*DRINKFLAG*PFCGATE*(1.0 - HABIT) - KHABOFF*HABIT;
dxdt_ALLO  = KALLON*VULN*CHRON*(ALLOMAX - ALLO) - KALLOFF*ALLO;

// =====================================================================
// 9. dynorphin / CRF / NPY / noradrenaline
// =====================================================================
dxdt_DYN     = KDYNON*VULN*CHRON*(DYNMAX - DYN)*(1.0 - KOREFF) - KDYNOFF*(DYN - 1.0);
dxdt_CRF_CEA = KCRFON*VULN*CHRON*(CRFMAX - CRF_CEA) - KCRFOFF*(CRF_CEA - 1.0);
dxdt_NPY_CEA = -KNPYON*CHRON*NPY_CEA + KNPYOFF*(1.0 - NPY_CEA);

// CNS excitation index (what benzodiazepines titrate)
double GADEF = POSPART(1.0 - GABA_TONE);
// Withdrawal is what the adaptation states do WHEN ETHANOL IS GONE. While the
// patient is still drinking, ethanol antagonises NMDA receptors and suppresses
// the CRF/NE arm, so the same adaptation produces no withdrawal signs. Only the
// GABA deficit is read directly from GABA_TONE, which already carries the acute
// potentiation.
double EXCRAW = WNMEXC*NMDA_UP*ETHSUP + WGAEXC*GADEF
                + WNEEXC2*POSPART(NE_LC - 1.0)*(1.0 - A1BLK)*ETHSUP
                + WCRFEXC*POSPART(CRF_CEA - 1.0)*ETHSUP;
double EXC = POSPART(EXCRAW)*(1.0 + WKINDLE*KINDLE);

double NETGT = 1.0 + WNECRF*POSPART(CRF_CEA - 1.0) + WNEEXC*EXCRAW;
dxdt_NE_LC = KNE*(NETGT - NE_LC);

// =====================================================================
// 10. HPA axis
// =====================================================================
double CRHTGT = 1.0 + WCRHAM*POSPART(CRF_CEA - 1.0)
                + WCRHETH*ETHMM/(EC50CRH + ETHMM)
                - WFEED*GR_SENS*POSPART(CORT - 1.0);
if(CRHTGT < 0.05) CRHTGT = 0.05;
dxdt_CRH_HYP = KCRH*(CRHTGT - CRH_HYP);
dxdt_ACTH    = KACTH*(CRH_HYP - ACTH);
dxdt_CORT    = KCORT*(ACTH - CORT);
dxdt_GR_SENS = -KGRON*CHRON*GR_SENS + KGROFF*(1.0 - GR_SENS);

// =====================================================================
// 11. prefrontal control
// =====================================================================
dxdt_PFC = KPFCREC*(1.0 - PFC) - KPFCDAM*CHRON*PFC - WGLUPFC*KPFCREC*POSPART(GLU_NAC - 1.0)*PFC;

// =====================================================================
// 12. negative affect, sleep, craving
// =====================================================================
double NEGTGT = WNCRF*POSPART(CRF_CEA - 1.0)
              + WNDYN*POSPART(DYN - 1.0)
              + WNGLU*POSPART(GLU_NAC - 1.0)
              + WNALLO*ALLO
              + WNSLP*SLEEPD
              - WNNPY*POSPART(1.0 - NPY_CEA);
NEGTGT = POSPART(NEGTGT)*(1.0 - GBPEFF)*(1.0 - 0.85*ACPEFF)*(1.0 - 1.40*TPMGA);
dxdt_NEGAFF = KNEG*(NEGTGT - NEGAFF);

double SLPTGT = POSPART(WSLPEXC*EXC + WSLPNEG*NEGAFF - 1.6*BZDEFF)*(1.0 - GBPEFF);
dxdt_SLEEPD = KSLP*(SLPTGT - SLEEPD);

double CRTGT = WINC*CUE*CUEEXP*(1.0 - SEMCUE)
             + WREL*NEGAFF
             + WHAB*HABIT;
dxdt_CRAVE = KCRAVE*(CRTGT - CRAVE);
dxdt_DRIVE = KDRIVE*(DRIVE_T - DRIVE);

// =====================================================================
// 13. withdrawal and kindling
// =====================================================================
double CIWATGT = CIWAMAX*pow(EXC, HILLEXC)/(pow(EC50EXC, HILLEXC) + pow(EXC, HILLEXC));
dxdt_CIWA   = KCIWA*(CIWATGT - CIWA);
dxdt_KINDLE = KKINON*POSPART(CIWA - CIWAKTH)*(KINDMAX - KINDLE) - KKINOFF*KINDLE;

// =====================================================================
// 14. aversive expectancy (disulfiram arm)
// =====================================================================
double FLUSH = AVMAX*pow(CACD, AVHILL)/(pow(AVAC50, AVHILL) + pow(CACD, AVHILL));
double KNOWN = WKNOW*DSFINH*(0.05 + 0.95*SUPERV);
dxdt_AVEXP = KAVON*POSPART(FLUSH + KNOWN - AVEXP) - KAVOFF*AVEXP;

// =====================================================================
// 15. liver, nutrition, cardiovascular
// =====================================================================
dxdt_STEAT = KSTEAT*(STEAT0 + ESTEAT*ETHAVG/(EC50ST + ETHAVG) - STEAT);
dxdt_LPS   = KLPS*(LPS0 + ELPS*ETHAVG/(EC50LPS + ETHAVG) - LPS);
dxdt_TNFA  = KTNF*(TNF0 + ETNF*POSPART(LPS - 1.0)/(1.5 + POSPART(LPS - 1.0)) - TNFA);
double INJ = POSPART(TNFA - 1.0)/(1.5 + POSPART(TNFA - 1.0));
double FATX = POSPART(STEAT - STEAT0)/ESTEAT;
dxdt_ALT   = KALT*(ALT0 + EALT*(0.45*FATX + 0.55*INJ) - ALT);
dxdt_AST   = KAST*(AST0 + EAST*(0.35*FATX + 0.65*INJ) - AST);
dxdt_FIB   = KFIBON*POSPART(TNFA - 1.0)*(FIBMAX - FIB) - KFIBOFF*FIB;
dxdt_THIA  = KTHIA*(THIA0*(1.0 - ETHIA*ETHAVG/(EC50TH + ETHAVG)) - THIA) + THIADOSE;
dxdt_SBP   = KSBP*(SBP0 + ESBP*ETHAVG/(EC50SBP + ETHAVG) - SBP);
dxdt_CMYO  = KCMYO*ETHAVG - KCMYOR*CMYO;

// =====================================================================
// 16. drug pharmacokinetics
// =====================================================================
dxdt_NTX_GUT = -KANTX*NTX_GUT;
dxdt_NTX_C   =  KANTX*NTX_GUT*FNTX + KRELDEP*NTX_DEP - CLNTX/VNTX*NTX_C;
dxdt_NTXOL   =  KANTX*NTX_GUT*FMNOL
                + FSYSNOL*CLNTX/VNTX*NTX_C - CLNOL/VNOL*NTXOL;
dxdt_NTX_DEP = -KRELDEP*NTX_DEP;

dxdt_ACP_GUT = -KAACP*ACP_GUT;
dxdt_ACP_C   =  KAACP*ACP_GUT*FACP - CLACP/VACP*ACP_C;

dxdt_DSF_GUT = -KADSF*DSF_GUT;
dxdt_DSF_C   =  KADSF*DSF_GUT*FDSF - CLDSF/VDSF*DSF_C;
dxdt_ALDH2A  =  KSYNALD*(1.0 - ALDH2A) - KINACT*CDSF*ALDH2A;

dxdt_TPM_GUT = -KATPM*TPM_GUT;
dxdt_TPM_C   =  KATPM*TPM_GUT*FTPM - CLTPM/VTPM*TPM_C;
dxdt_GBP_GUT = -KAGBP*GBP_GUT;
dxdt_GBP_C   =  KAGBP*GBP_GUT*FGBP - CLGBP/VGBP*GBP_C;
dxdt_BACL_GUT= -KABAC*BACL_GUT;
dxdt_BACL_C  =  KABAC*BACL_GUT*FBAC - CLBAC/VBAC*BACL_C;
dxdt_NMF_GUT = -KANMF*NMF_GUT;
dxdt_NMF_C   =  KANMF*NMF_GUT*FNMF - CLNMF/VNMF*NMF_C;
dxdt_OND_GUT = -KAOND*OND_GUT;
dxdt_OND_C   =  KAOND*OND_GUT*FOND - CLOND/VOND*OND_C;
dxdt_SEM_SC  = -KASEM*SEM_SC;
dxdt_SEM_C   =  KASEM*SEM_SC*FSEM - CLSEM/VSEM*SEM_C;

// symptom-triggered benzodiazepine (continuous analogue of a CIWA protocol)
double BZDRATE = (BZDON > 0.5 && SOLVERTIME <= BZDDUR) ? BZDGAIN*POSPART(CIWA - BZDTHR) : 0.0;
if(BZDRATE > BZDMAXR) BZDRATE = BZDMAXR;
dxdt_BZD_C  = BZDRATE - CLBZD/VBZD*BZD_C;
dxdt_BZDCUM = BZDRATE;

$TABLE
double RWIDT  = SEXF > 0.5 ? RWIDF : RWIDM;
double VDT    = RWIDT * BW;
double CETHO  = POSPART(ETH_C)/VDT;
double BACO   = CETHO/10.0;
double ETHMMO = CETHO/0.04607;
double GPD    = DPD_ACT * GDRINK;              // grams ethanol per day
double MOROCC = 100.0*ANTAG/(1.0 + ANTAG);     // % MOR occupied by antagonist
double ASTALT = AST/ALT;
double SEIZP  = 100.0/(1.0 + exp(-(0.72*EXC - 5.9)));
double WHOLVL = GPD < 1.0  ? 0.0 :
                (GPD < 40.0 ? 1.0 : (GPD < 60.0 ? 2.0 : (GPD < 100.0 ? 3.0 : 4.0)));

$CAPTURE @annotated
BACO   : blood alcohol concentration (g/dL)
CETHO  : plasma ethanol (g/L)
ETHMMO : brain/plasma ethanol (mM)
DPD_ACT: drinks per day actually consumed
PRIMEF : within-episode priming factor (episode size relative to drive)
GPD    : grams ethanol per day
DPD_END: endogenous drinks-per-day set point
DRIVE_T: instantaneous drinking-drive target
MORACT : mu-opioid receptor activation (fraction)
MOROCC : MOR occupancy by antagonist (%)
EXC    : CNS excitation index
CIWATGT: CIWA target
ASTALT : AST/ALT ratio
SEIZP  : modelled withdrawal-seizure probability (%)
WHOLVL : WHO risk drinking level (0-4)
CACD   : blood acetaldehyde (uM)
FLUSH  : acetaldehyde flush aversion signal
CNTX   : naltrexone (ng/mL)
CNOL   : 6-beta-naltrexol (ng/mL)
CACP   : acamprosate (ng/mL)
CDSF   : disulfiram + metabolites (mg/L)
CTPM   : topiramate (mg/L)
CGBP   : gabapentin (mg/L)
CBAC   : baclofen (ng/mL)
CNMF   : nalmefene (ng/mL)
CBZD   : benzodiazepine (mg/L diazepam-equivalent)
SEMnM  : semaglutide (nM)
VOX    : total ethanol oxidation flux (g/h)
'

mod <- mcode_cache("aud_qsp", code, soloc = tempdir())

###############################################################################
## HELPERS
###############################################################################

DAY <- 24
SEED <- 20261211

run_sim <- function(param = list(), init = NULL, events = NULL,
                    end_d = 180, delta = 1) {
  m <- mod
  if (length(param)) m <- param(m, param)
  if (!is.null(init)) m <- init(m, init)
  if (is.null(events)) {
    m %>% mrgsim(end = end_d*DAY, delta = delta, hmax = 0.5, maxsteps = 500000) %>% as_tibble()
  } else {
    m %>% mrgsim(events = events, end = end_d*DAY, delta = delta,
                 hmax = 0.5, maxsteps = 500000) %>% as_tibble()
  }
}

daily <- function(d) {
  d %>% mutate(day = floor(time/DAY)) %>% group_by(day) %>%
    summarise(GPD = mean(GPD), DPD = mean(DPD_ACT), BACmax = max(BACO),
              CIWAmax = max(CIWA), CRAVE = mean(CRAVE), NEGAFF = mean(NEGAFF),
              PETH = mean(PETH), GGT = mean(GGT), CDT = mean(CDT), MCV = mean(MCV),
              ALT = mean(ALT), AST = mean(AST), SBP = mean(SBP), STEAT = mean(STEAT),
              PRIMEF = mean(PRIMEF), GABAA = mean(GABAA_SUB), NMDAUP = mean(NMDA_UP), GLT1 = mean(GLT1),
              DYN = mean(DYN), CRF = mean(CRF_CEA), CUE = mean(CUE),
              HABIT = mean(HABIT), PFC = mean(PFC), ALLO = mean(ALLO),
              KINDLE = mean(KINDLE), MOROCC = mean(MOROCC), SEIZP = max(SEIZP),
              BZDCUM = max(BZDCUM), THIA = mean(THIA), FIB = mean(FIB),
              .groups = "drop")
}

## burn-in: generate the disease rather than assume it ----------------------
burn <- function(env, vuln, years = 3, extra = list()) {
  o <- run_sim(param = c(list(ENVDRIVE = env, VULN = vuln), extra),
               end_d = years*365, delta = 24)
  s <- as.list(o[nrow(o), names(init(mod))])
  s$ETOHCUM <- 0; s$BZDCUM <- 0          # the clock restarts at randomisation
  list(state = s, day = daily(o))
}

###############################################################################
## DAY-LEVEL DISTRIBUTION  (deterministic mean -> trial endpoints)
## ---------------------------------------------------------------------------
## The ODE system returns ONE deterministic MEAN consumption per day. Every
## trial endpoint (% days abstinent, % heavy drinking days, drinks per drinking
## day, "no heavy drinking" and "complete abstinence" rates) is a property of
## the day-level DISTRIBUTION, so the distribution is made explicit instead of
## being hidden:
##
##     day d is abstinent with probability  pi_d = 1 - mu_d / EPSIZE
##     otherwise  drinks ~ zero-truncated NB(mean = EPSIZE, size = KSHAPE)
##
## EPSIZE is the size of a drinking EPISODE once it starts. In this model that
## is not a free number: an episode is sized by within-episode priming, the
## opioid-dopamine arm the model already computes (PRIMEF). So
##
##     EPSIZE_i = EPSZ0 * (1 + WEPS*(PRIMEF_i/PRIMEF_placebo - 1))
##
## and the two clinical signatures fall out of the mechanism rather than being
## assigned per drug:
##   * an agent that cuts the POSITIVE-reinforcement arm lowers PRIMEF, so it
##     lowers drinks per drinking day and %HDD (naltrexone, nalmefene,
##     semaglutide, topiramate-AMPA, ondansetron, baclofen);
##   * an agent that cuts the NEGATIVE-reinforcement arm lowers mu without
##     touching EPSIZE, so it raises % days abstinent and leaves the size of a
##     lapse alone (acamprosate, gabapentin, topiramate-GABA).
##
## Three mapping parameters are fitted (COMBINE placebo %DA, COMBINE
## naltrexone %DA, Jonas 2014 naltrexone %HDD); everything else is predicted.
###############################################################################

EPSZ0  <- 6.00     # fitted: COMBINE placebo + MM % days abstinent
KSHAPE <- 2.60     # fitted: shape of the drinking-day distribution
WEPS   <- 0.50     # fitted: how much of the priming change reaches episode size
RHO    <- 0.72     # fitted: day-to-day persistence of drinking / abstinence
                   # (drinking data are strongly autocorrelated: people have
                   #  abstinent PERIODS, not independent abstinent days. RHO is
                   #  fitted to the Mason 2014 placebo complete-abstinence and
                   #  no-heavy-drinking rates.)

ztnb_p_ge <- function(h, mu, k) {
  p0 <- dnbinom(0, mu = mu, size = k)
  max(0, min(1, pnbinom(h - 1, mu = mu, size = k, lower.tail = FALSE)/(1 - p0)))
}
ztnb_draw <- function(u, mu, k) {
  p0 <- dnbinom(0, mu = mu, size = k)
  qnbinom(p0 + u*(1 - p0), mu = mu, size = k)
}

episode_size <- function(primef_rel) max(2.0, EPSZ0*(1 + WEPS*(primef_rel - 1)))

## analytic endpoints over a window of daily means
endpoints <- function(mu_vec, epsize, hdd_thr = 5) {
  pi_d <- pmin(0.995, pmax(0, 1 - mu_vec/epsize))
  mu   <- mean(mu_vec)
  ph   <- (1 - pi_d)*ztnb_p_ge(hdd_thr, epsize, KSHAPE)
  list(mu = mu, TAC = mu*14, PDA = 100*mean(pi_d), HDD = 100*mean(ph),
       DPDD = mu/max(1e-9, 1 - mean(pi_d)), EPSIZE = epsize)
}

## stochastic day-level draws: a two-state Markov chain whose stationary
## probability of an abstinent day is pi_d and whose day-to-day persistence is
## RHO (common random numbers across arms).
draw_days <- function(mu_vec, epsize, u) {
  n    <- length(mu_vec)
  pi_d <- pmin(0.995, pmax(0, 1 - mu_vec/epsize))
  u1 <- u[seq_len(n)]; u2 <- u[n + seq_len(n)]
  dry <- logical(n)
  prev <- u1[1] < pi_d[1]
  for (d in seq_len(n)) {
    p_dry <- if (prev) pi_d[d] + RHO*(1 - pi_d[d]) else pi_d[d]*(1 - RHO)
    prev <- u1[d] < p_dry
    dry[d] <- prev
  }
  ifelse(dry, 0, ztnb_draw(u2, epsize, KSHAPE))
}

###############################################################################
## REPORT HEADER
###############################################################################

cat("\n", strrep("=", 78), "\n", sep = "")
cat("ALCOHOL USE DISORDER QSP MODEL v2 - SELF-VALIDATION RUN\n")
cat(strrep("=", 78), "\n", sep = "")

CAL <- list()
SRC <- c("structural" = "-", "ethanol PK" = "Jones 2010; Norberg 2003; Umulis 2005",
         "natural history" = "Viel 2012; Anton 2002; Sarkola 2000",
         "withdrawal" = "Sullivan 1989; Saitz 1994; Mayo-Smith 1997; Becker 1998",
         "COMBINE" = "Anton 2006 (PMID 16670409)",
         "Jonas 2014" = "Jonas 2014 (PMID 24825644)",
         "Garbutt 2005" = "Garbutt 2005 (PMID 15811981)",
         "Mason 2014" = "Mason 2014 (PMID 24190578)",
         "ESENSE" = "Mann 2013 (PMID 23237314); Gual 2013 (PMID 23562264)",
         "Hendershot 2025" = "Hendershot 2025 (PMID 39937469)",
         "Skinner 2014" = "Skinner 2014 (PMID 24520330); Fuller 1986 (PMID 3528541)",
         "pharmacology" = "Wall 1981; Dunbar 2006; Kalk 2014; Overgaard 2021",
         "biomarkers" = "Helander 2019 (PMID 30968936); Anton 2002; Bortolotti 2006")

add_cal <- function(group, target, model, observed, lo, hi, use) {
  within <- is.na(lo) || (model >= lo && model <= hi)
  CAL[[length(CAL) + 1]] <<- data.frame(
    group = group, target = target, model = round(model, 4),
    observed = as.character(observed), lo = lo, hi = hi,
    within = ifelse(within, "yes", "no"), use = use,
    source = ifelse(is.na(SRC[group]), "-", SRC[group]), stringsAsFactors = FALSE)
  invisible(within)
}

###############################################################################
## [1] STRUCTURAL - is the drug-free, ethanol-free model a true steady state?
###############################################################################

cat("\n[1] DRY BASELINE - no ethanol, no drug, 180 days\n")
dry <- run_sim(param = list(ENVDRIVE = 0, DRINKSW = 0), end_d = 180, delta = 6)
b_states <- c("GABA_TONE","GLU_NAC","DA_NAC","BEND","NE_LC","CRAVE","GABAA_SUB",
              "NMDA_UP","GLT1","DYN","CRF_CEA","NPY_CEA","PFC","CORT","NEGAFF",
              "CIWA","GGT","CDT","MCV","ALT","AST","SBP","STEAT","THIA","KINDLE")
drift <- sapply(b_states, function(s) {
  v <- dry[[s]]; d0 <- v[1]; d1 <- v[length(v)]
  if (abs(d0) < 1e-9) abs(d1) else 100*(d1 - d0)/d0 })
cat(sprintf("  max |drift| over 180 d = %.3e %%   (n = %d states)\n",
            max(abs(drift)), length(drift)))
add_cal("structural", "Dry baseline: max |drift| of 25 states over 180 d (%)",
        max(abs(drift)), "0", 0, 1e-3, "structural")

###############################################################################
## [2] ETHANOL PK - Widmark challenge
###############################################################################

cat("\n[2] ETHANOL PK - single 0.8 g/kg oral challenge, 75 kg male, light meal\n")
chal <- run_sim(param = list(ENVDRIVE = 0, DRINKSW = 0, FED = 0.2),
                events = ev(time = 12, amt = 0.8*75, cmt = "ETH_ST"),
                end_d = 1, delta = 0.05)
pk    <- chal %>% filter(time >= 12)
cmax  <- max(pk$BACO); tmax <- pk$time[which.max(pk$BACO)] - 12
desc  <- pk %>% filter(time > pk$time[which.max(pk$BACO)], BACO > 0.02)
slope <- -coef(lm(BACO ~ time, data = desc))[2]
acdmax <- max(pk$CACD)
chal_a2 <- run_sim(param = list(ENVDRIVE = 0, DRINKSW = 0, FED = 0.2, ALDHF = 0.20),
                   events = ev(time = 12, amt = 0.8*75, cmt = "ETH_ST"),
                   end_d = 1, delta = 0.05)
acd_a2 <- max(chal_a2$CACD)
cat(sprintf("  Cmax %.4f g/dL | Tmax %.2f h | beta-slope %.4f g/dL/h | peak AcH %.1f uM (ALDH2*2 %.1f)\n",
            cmax, tmax, slope, acdmax, acd_a2))
add_cal("ethanol PK", "Cmax BAC after 0.8 g/kg (g/dL)", cmax, "0.075-0.105", 0.070, 0.110, "lit")
add_cal("ethanol PK", "Tmax (h)", tmax, "0.5-1.5", 0.4, 1.6, "lit")
add_cal("ethanol PK", "Beta elimination slope (g/dL/h)", slope, "0.012-0.020 (Jones 2010)", 0.012, 0.020, "lit")
add_cal("ethanol PK", "Peak blood acetaldehyde, ALDH2 wild-type (uM)", acdmax, "1-3", 0.5, 4, "lit")
add_cal("ethanol PK", "ALDH2*2 heterozygote / wild-type peak acetaldehyde", acd_a2/acdmax, "5-20x", 5, 20, "lit")

###############################################################################
## [3] DISEASE GENERATION - the escalation is emergent
###############################################################################

cat("\n[3] DISEASE GENERATION - 3 years from first exposure\n")
PHENO <- list(
  "social"  = c(env = 1.6, vuln = 1.00),
  "trial"   = c(env = 2.6, vuln = 0.95),
  "severe"  = c(env = 4.6, vuln = 1.35))
BURN <- lapply(PHENO, function(p) burn(p["env"], p["vuln"]))
for (nm in names(BURN)) {
  d <- tail(BURN[[nm]]$day, 1)
  cat(sprintf("  %-7s : %5.1f drinks/d (%3.0f g/d) | GABAAsub %.2f NMDAup %.2f GLT1 %.2f | CUE %4.2f HABIT %.2f PFC %.2f | GGT %3.0f PEth %4.0f CDT %.2f MCV %.1f AST/ALT %.1f\n",
              nm, d$DPD, d$GPD, d$GABAA, d$NMDAUP, d$GLT1, d$CUE, d$HABIT, d$PFC,
              d$GGT, d$PETH, d$CDT, d$MCV, d$AST/d$ALT))
}
sev <- tail(BURN$severe$day, 1); tri <- tail(BURN$trial$day, 1); soc <- tail(BURN$social$day, 1)
add_cal("natural history", "Social drinker (ENVDRIVE 1.6): g ethanol/day", soc$GPD, "~20-30 (WHO low risk)", 10, 40, "assumption")
add_cal("natural history", "Social drinker: GGT (U/L)", soc$GGT, "25-40 (normal)", 20, 45, "lit")
add_cal("natural history", "Severe AUD: g ethanol/day", sev$GPD, "140-250 in detox cohorts", 120, 260, "lit")
add_cal("natural history", "Severe AUD: AST/ALT ratio", sev$AST/sev$ALT, "> 1.5 (alcoholic pattern)", 1.5, 3.0, "lit")
add_cal("natural history", "Severe AUD: GGT (U/L)", sev$GGT, "2-4x upper normal", 60, 200, "lit")
add_cal("natural history", "Severe AUD: PEth 16:0/18:1 (ng/mL)", sev$PETH, "> 210 = heavy use (Viel 2012)", 210, 1200, "lit")
add_cal("natural history", "Severe AUD: CDT (%)", sev$CDT, "> 2.0 = heavy use", 1.8, 4.0, "lit")
add_cal("natural history", "Severe AUD: MCV (fL)", sev$MCV, "96-105", 94, 106, "lit")
add_cal("natural history", "Trial-entry phenotype: g ethanol/day at screening", tri$GPD, "ESENSE/COMBINE entrants 85-160", 80, 170, "lit")

## handover test: does the closed loop hold its own operating point? --------
hand <- run_sim(init = BURN$severe$state, param = list(ENVDRIVE = 4.6, VULN = 1.35),
                end_d = 90, delta = 1)
hd <- daily(hand)
hdrift <- 100*(tail(hd$DPD,1) - hd$DPD[1])/hd$DPD[1]
cat(sprintf("  handover (severe state released for 90 d, no treatment): %.2f -> %.2f drinks/d (%+.1f %%)\n",
            hd$DPD[1], tail(hd$DPD,1), hdrift))
add_cal("structural", "Handover: drift in drinks/day over 90 untreated days (%)",
        abs(hdrift), "< 8 (the habit arm is still consolidating at 3 y)", 0, 8, "structural")

###############################################################################
## [4] WITHDRAWAL - what the same equations do when ethanol stops
###############################################################################

cat("\n[4] WITHDRAWAL - abrupt cessation from the severe state\n")
wd_run <- function(init, extra = list()) {
  run_sim(init = init, param = c(list(ENVDRIVE = 4.6, VULN = 1.35, ABSTG = 0.55,
                                      DRINKSW = 0), extra),
          end_d = 14, delta = 0.25)
}
kind_state <- BURN$severe$state; kind_state$KINDLE <- 1.6
WD <- list(
  "unmedicated"          = wd_run(BURN$severe$state),
  "symptom-triggered BZD"= wd_run(BURN$severe$state, list(BZDON = 1, THIADOSE = 0.02)),
  "kindled (5 detoxes)"  = wd_run(kind_state))
for (nm in names(WD)) {
  r <- WD[[nm]]
  cat(sprintf("  %-22s peak CIWA %5.1f at %4.0f h | CIWA d7 %4.1f | seizure risk %4.1f %% | diazepam-eq %3.0f mg\n",
              nm, max(r$CIWA), r$time[which.max(r$CIWA)],
              r$CIWA[which.min(abs(r$time - 7*24))], max(r$SEIZP), max(r$BZDCUM)))
}
u <- WD[["unmedicated"]]; bz <- WD[["symptom-triggered BZD"]]; ki <- WD[["kindled (5 detoxes)"]]
drinking_ciwa <- max(tail(BURN$severe$day, 3)$CIWAmax)
add_cal("withdrawal", "CIWA-Ar while still drinking (severe AUD, daily max)", drinking_ciwa,
        "< 10 (mild morning symptoms)", 0, 10, "lit")
add_cal("withdrawal", "Peak CIWA-Ar after abrupt cessation", max(u$CIWA), "moderate withdrawal 12-18", 12, 18, "cal")
add_cal("withdrawal", "Time of peak CIWA-Ar (h)", u$time[which.max(u$CIWA)], "24-48 h", 24, 50, "cal")
add_cal("withdrawal", "CIWA-Ar at day 7 (uncomplicated course)", u$CIWA[which.min(abs(u$time - 7*24))],
        "< 8 (resolved by 5-7 d)", 0, 8, "cal")
add_cal("withdrawal", "Peak CIWA-Ar, kindled patient", max(ki$CIWA), "> unkindled (Becker 1998)",
        max(u$CIWA) + 3, 30, "pred")
add_cal("withdrawal", "Modelled seizure risk, unmedicated severe withdrawal (%)", max(u$SEIZP),
        "2-10 % of untreated withdrawals", 1, 12, "lit")
add_cal("withdrawal", "Symptom-triggered benzodiazepine total (mg diazepam-eq)", max(bz$BZDCUM),
        "100 mg chlordiazepoxide ~ 20 mg diazepam (Saitz 1994)", 8, 40, "cal")
add_cal("withdrawal", "Peak CIWA-Ar under symptom-triggered benzodiazepine", max(bz$CIWA),
        "lower than untreated; dosing starts at CIWA-Ar 8", 5, 14, "pred")

###############################################################################
## [5] VIRTUAL POPULATION
###############################################################################

NVP <- as.integer(Sys.getenv("AUD_NVP", "24"))
cat(sprintf("\n[5] VIRTUAL POPULATION (n = %d) - burn-in archetypes\n", NVP))

ARCH <- expand.grid(env = c(2.6, 3.0, 3.4), vuln = c(0.85, 1.05, 1.35))
ARCH_STATE <- vector("list", nrow(ARCH))
for (i in seq_len(nrow(ARCH))) ARCH_STATE[[i]] <- burn(ARCH$env[i], ARCH$vuln[i])$state
cat(sprintf("  %d archetypes burned in (ENVDRIVE %.1f-%.1f, VULN %.2f-%.2f)\n",
            nrow(ARCH), min(ARCH$env), max(ARCH$env), min(ARCH$vuln), max(ARCH$vuln)))

set.seed(SEED)
VP <- data.frame(
  id    = seq_len(NVP),
  arch  = rep_len(seq_len(nrow(ARCH)), NVP),
  BW    = round(pmax(50, rnorm(NVP, 80, 13)), 1),
  SEXF  = rbinom(NVP, 1, 0.28),
  OPRMF = ifelse(rbinom(NVP, 1, 0.25) == 1, 1.6, 1.0),
  HTTF  = ifelse(rbinom(NVP, 1, 0.40) == 1, 1.6, 1.0),
  ## treatment-goal strength: trial populations are strongly heterogeneous -
  ## a quarter of a placebo arm essentially stops, and a quarter does not
  ## change at all. Fitted as a Beta spread over 0.15-1.00.
  goal  = round(0.15 + 0.85*qbeta(seq(0.5/NVP, 1 - 0.5/NVP, length.out = NVP)[
            sample.int(NVP)], 2.4, 1.2), 3))
## common random numbers: one uniform per patient per day, shared by all arms
UMAT <- matrix(runif(NVP*400), nrow = NVP)

arm_run <- function(i, drug_ev = NULL, extra = list(), goal = NULL, end_d = 180) {
  p <- c(list(BW = VP$BW[i], SEXF = VP$SEXF[i], OPRMF = VP$OPRMF[i],
              HTTF = VP$HTTF[i],
              ENVDRIVE = ARCH$env[VP$arch[i]], VULN = ARCH$vuln[VP$arch[i]],
              ABSTG = if (is.null(goal)) VP$goal[i] else goal), extra)
  daily(run_sim(param = p, init = ARCH_STATE[[VP$arch[i]]], events = drug_ev,
                end_d = end_d, delta = 1))
}

ev_daily <- function(cmt, amt, dur_d, ii = 24, start = 0)
  ev(time = start, amt = amt, cmt = cmt, ii = ii, addl = max(0, floor(dur_d*DAY/ii) - 1))

ARMS <- list(
  placebo    = list(ev = NULL),
  naltrexone = list(ev = ev_daily("NTX_GUT", 50, 180)),
  xr_ntx     = list(ev = ev(time = 0, amt = 380, cmt = "NTX_DEP", ii = 28*DAY, addl = 5)),
  acamprosate= list(ev = ev_daily("ACP_GUT", 666, 180, ii = 8)),
  ntx_acp    = list(ev = ev_daily("NTX_GUT", 50, 180) + ev_daily("ACP_GUT", 666, 180, ii = 8)),
  topiramate = list(ev = ev(time = 0, amt = 50, cmt = "TPM_GUT", ii = 24, addl = 13) +
                         ev(time = 14*DAY, amt = 150, cmt = "TPM_GUT", ii = 24, addl = 13) +
                         ev(time = 28*DAY, amt = 300, cmt = "TPM_GUT", ii = 24, addl = 151)),
  gabapentin = list(ev = ev_daily("GBP_GUT", 600, 180, ii = 8)),
  disulfiram = list(ev = ev_daily("DSF_GUT", 250, 180), extra = list(SUPERV = 1)),
  semaglutide= list(ev = ev(time = 0, amt = 0.25, cmt = "SEM_SC", ii = 168, addl = 3) +
                         ev(time = 4*168, amt = 0.5, cmt = "SEM_SC", ii = 168, addl = 3) +
                         ev(time = 8*168, amt = 1.0, cmt = "SEM_SC", ii = 168, addl = 16)),
  ## reduction-goal arms (nalmefene is licensed for reduction, not abstinence)
  red_placebo= list(ev = NULL, goal = 0.30),
  nalmefene  = list(ev = ev_daily("NMF_GUT", 18, 180), goal = 0.30),
  ## Johnson 2007 enrolled patients who were still drinking at randomisation,
  ## so the topiramate comparison is run in the reduction-goal population.
  tpm_red    = list(goal = 0.30,
                    ev = ev(time = 0, amt = 50, cmt = "TPM_GUT", ii = 24, addl = 13) +
                         ev(time = 14*DAY, amt = 150, cmt = "TPM_GUT", ii = 24, addl = 13) +
                         ev(time = 28*DAY, amt = 300, cmt = "TPM_GUT", ii = 24, addl = 151)))

cat(sprintf("  simulating %d patients x %d arms ...\n", NVP, length(ARMS)))
VPRUN <- list()
for (a in names(ARMS)) {
  A <- ARMS[[a]]
  VPRUN[[a]] <- lapply(seq_len(NVP), function(i)
    arm_run(i, A$ev, if (is.null(A$extra)) list() else A$extra, A$goal))
  cat(sprintf("    %-12s ok\n", a))
}

## endpoints for one arm over a window --------------------------------------
arm_endpoints <- function(arm, w, ref = NULL, hdd_male = 5) {
  res <- lapply(seq_len(NVP), function(i) {
    d  <- VPRUN[[arm]][[i]] %>% filter(day >= w[1], day <= w[2])
    pr <- if (is.null(ref)) 1 else {
      r <- VPRUN[[ref]][[i]] %>% filter(day >= w[1], day <= w[2])
      mean(d$PRIMEF)/max(mean(r$PRIMEF), 1e-6) }
    es  <- episode_size(pr)
    thr <- if (VP$SEXF[i] == 1) hdd_male - 1 else hdd_male
    e  <- endpoints(d$DPD, es, thr)
    x  <- draw_days(d$DPD, es, UMAT[i, ])
    data.frame(id = i, mu = e$mu, TAC = e$TAC, PDA = e$PDA, HDD = e$HDD,
               DPDD = e$DPDD, EPSIZE = es, primef_rel = pr,
               abstinent = all(x == 0), no_heavy = all(x < thr),
               HDDm = 30*mean(x >= thr),
               CRAVE = mean(d$CRAVE), NEGAFF = mean(d$NEGAFF),
               GGT = tail(d$GGT,1), PETH = tail(d$PETH,1), MOROCC = mean(d$MOROCC))
  })
  bind_rows(res)
}

W_COMBINE <- c(0, 112)    # COMBINE: 16 weeks
W_12WK    <- c(0, 84)     # Mason 2014, Anton 2020: 12 weeks
W_14WK    <- c(0, 98)     # Johnson 2007: 14 weeks
W_M6      <- c(140, 168)  # ESENSE: month 6

EP <- list()
for (a in names(ARMS)) {
  ref <- if (a %in% c("red_placebo","nalmefene","tpm_red")) "red_placebo" else "placebo"
  EP[[a]] <- list(
    combine = arm_endpoints(a, W_COMBINE, ref),
    wk12    = arm_endpoints(a, W_12WK,  ref),
    wk14    = arm_endpoints(a, W_14WK,  ref),
    m6      = arm_endpoints(a, W_M6,    ref))
}
sm <- function(a, w, col) mean(EP[[a]][[w]][[col]])

cat("\n  arm           TAC(g/d)  %PDA   %HDD   DPDD   abstinent%  noHeavy%  craving\n")
for (a in names(ARMS)) {
  e <- EP[[a]]$combine
  cat(sprintf("  %-12s %7.1f %6.1f %6.1f %6.2f %10.1f %9.1f %8.2f\n",
              a, mean(e$TAC), mean(e$PDA), mean(e$HDD), mean(e$DPDD),
              100*mean(EP[[a]]$wk12$abstinent), 100*mean(EP[[a]]$wk12$no_heavy),
              mean(e$CRAVE)))
}

###############################################################################
## [6] VIRTUAL TRIALS vs THE PUBLISHED RESULTS
###############################################################################

cat("\n[6] VIRTUAL TRIALS\n")
pr <- function(lab, model, obs) cat(sprintf("  %-54s %8.2f   obs %s\n", lab, model, obs))

## COMBINE (Anton 2006, PMID 16670409) -------------------------------------
pda_pl  <- sm("placebo","combine","PDA");  pda_ntx <- sm("naltrexone","combine","PDA")
pda_acp <- sm("acamprosate","combine","PDA"); pda_both <- sm("ntx_acp","combine","PDA")
pr("COMBINE placebo + MM: %days abstinent", pda_pl, "75.1")
pr("COMBINE naltrexone + MM: %days abstinent", pda_ntx, "80.6")
pr("COMBINE acamprosate + MM: %days abstinent", pda_acp, "no significant effect")
add_cal("COMBINE", "Placebo + medical management, % days abstinent (16 wk)", pda_pl, "75.1", 71, 79, "cal")
add_cal("COMBINE", "Naltrexone + MM, % days abstinent", pda_ntx, "80.6", 77, 84, "cal")
add_cal("COMBINE", "Naltrexone - placebo, % days abstinent", pda_ntx - pda_pl, "+5.5", 2.5, 9, "cal")
add_cal("COMBINE", "Acamprosate - placebo, % days abstinent", pda_acp - pda_pl,
        "COMBINE: not significant; Jonas: RD -0.09 for return to any drinking", -2, 6, "pred")
add_cal("COMBINE", "Naltrexone + acamprosate - naltrexone alone, %DA", pda_both - pda_ntx,
        "no added benefit", -3, 4, "pred")

## Jonas 2014 meta-analysis (PMID 24825644) --------------------------------
hdd_pl <- sm("placebo","combine","HDD")
pr("COMBINE: oral naltrexone, relative change in heavy drinking days (%)",
   100*(sm("naltrexone","combine","HDD")/hdd_pl - 1), "hazard ratio 0.72")
pr("Jonas: XR-naltrexone, change in %heavy drinking days",
   sm("xr_ntx","combine","HDD") - hdd_pl, "-4.6 (-8.5 to -0.6)")
pr("Johnson 2007 / Jonas: topiramate, %heavy drinking days (14 wk)",
   sm("tpm_red","wk14","HDD") - sm("red_placebo","wk14","HDD"), "-9.0 (-15.3 to -2.7)")
pr("Jonas: topiramate, change in drinks per drinking day",
   sm("tpm_red","wk14","DPDD") - sm("red_placebo","wk14","DPDD"), "-1.0 (-1.6 to -0.5)")
add_cal("COMBINE", "Oral naltrexone, relative reduction in heavy drinking days (%)",
        100*(sm("naltrexone","combine","HDD")/hdd_pl - 1),
        "hazard ratio 0.72 for a heavy drinking day", -45, -14, "cal")
add_cal("Jonas 2014", "XR-naltrexone, %HDD vs placebo", sm("xr_ntx","combine","HDD") - hdd_pl,
        "-4.6 (-8.5 to -0.6)", -8.5, -0.6, "pred")
add_cal("Jonas 2014", "Topiramate, %HDD vs placebo (still-drinking population)",
        sm("tpm_red","wk14","HDD") - sm("red_placebo","wk14","HDD"),
        "-9.0 (-15.3 to -2.7)", -15.3, -2.7, "pred")
add_cal("Jonas 2014", "Topiramate, drinks per drinking day vs placebo",
        sm("tpm_red","wk14","DPDD") - sm("red_placebo","wk14","DPDD"), "-1.0 (-1.6 to -0.5)", -1.6, -0.5, "pred")
add_cal("Jonas 2014", "Acamprosate, %HDD vs placebo", sm("acamprosate","combine","HDD") - hdd_pl,
        "no effect on heavy drinking", -4, 2, "pred")

## Garbutt 2005 XR-naltrexone (PMID 15811981) ------------------------------
hdd_evt <- 100*(sm("xr_ntx","combine","HDD")/hdd_pl - 1)
pr("Garbutt: XR-naltrexone 380 mg, change in heavy-drinking event rate (%)", hdd_evt, "-25")
add_cal("Garbutt 2005", "XR-naltrexone 380 mg, heavy-drinking event rate (%)", hdd_evt, "-25", -45, -8, "pred")

## Mason 2014 gabapentin (PMID 24190578) -----------------------------------
ab_pl <- 100*mean(EP$placebo$wk12$abstinent);  ab_gbp <- 100*mean(EP$gabapentin$wk12$abstinent)
nh_pl <- 100*mean(EP$placebo$wk12$no_heavy);   nh_gbp <- 100*mean(EP$gabapentin$wk12$no_heavy)
pr("Mason: placebo complete-abstinence rate (12 wk, %)", ab_pl, "4.1")
pr("Mason: gabapentin 1800 mg complete-abstinence rate (%)", ab_gbp, "17.0")
pr("Mason: placebo no-heavy-drinking rate (%)", nh_pl, "22.5")
pr("Mason: gabapentin 1800 mg no-heavy-drinking rate (%)", nh_gbp, "44.7")
add_cal("Mason 2014", "Placebo complete abstinence, 12 wk (%)", ab_pl, "4.1 (1.1-13.7)", 1.1, 13.7, "pred")
add_cal("Mason 2014", "Gabapentin 1800 mg complete abstinence (%)", ab_gbp, "17.0 (8.9-30.1)", 8.9, 30.1, "pred")
add_cal("Mason 2014", "Placebo no-heavy-drinking rate (%)", nh_pl, "22.5 (13.6-37.2)", 13.6, 37.2, "pred")
add_cal("Mason 2014", "Gabapentin 1800 mg no-heavy-drinking rate (%)", nh_gbp, "44.7 (31.4-58.8)", 31.4, 58.8, "pred")

## ESENSE nalmefene (Mann 2013 / Gual 2013) --------------------------------
hdm_pl <- mean(EP$red_placebo$m6$HDDm); hdm_nmf <- mean(EP$nalmefene$m6$HDDm)
tac_pl <- mean(EP$red_placebo$m6$TAC);  tac_nmf <- mean(EP$nalmefene$m6$TAC)
dpdd_d <- mean(EP$nalmefene$m6$DPDD) - mean(EP$red_placebo$m6$DPDD)
pr("ESENSE: nalmefene, heavy drinking days per month vs placebo", hdm_nmf - hdm_pl, "-2.3 / -1.7")
pr("ESENSE: nalmefene, total alcohol consumption (g/day) vs placebo", tac_nmf - tac_pl, "-11.0 / -5.0")
pr("Jonas: nalmefene, drinks per drinking day vs placebo", dpdd_d, "-1.02 (-1.77 to -0.28)")
add_cal("ESENSE", "Reduction-goal placebo, total consumption at month 6 (g/day)", tac_pl,
        "ESENSE placebo 48-60", 35, 70, "pred")
add_cal("ESENSE", "Nalmefene, heavy drinking days per month vs placebo", hdm_nmf - hdm_pl,
        "-2.3 (ESENSE1) / -1.7 (ESENSE2)", -3.8, -0.4, "pred")
add_cal("ESENSE", "Nalmefene, total consumption vs placebo (g/day)", tac_nmf - tac_pl,
        "-11.0 (ESENSE1) / -5.0 (ESENSE2)", -16.8, 0.7, "pred")
add_cal("Jonas 2014", "Nalmefene, drinks per drinking day vs placebo", dpdd_d,
        "-1.02 (-1.77 to -0.28)", -1.77, -0.28, "pred")

## Hendershot 2025 semaglutide (PMID 39937469) -----------------------------
sem_dpdd <- sm("semaglutide","wk12","DPDD") - sm("placebo","wk12","DPDD")
sem_days <- sm("semaglutide","wk12","PDA") - sm("placebo","wk12","PDA")
sem_crv  <- sm("semaglutide","wk12","CRAVE")/sm("placebo","wk12","CRAVE") - 1
pr("Hendershot: semaglutide, drinks per drinking day vs placebo", sem_dpdd, "reduced (beta -0.41 SD)")
pr("Hendershot: semaglutide, change in %days abstinent", sem_days, "no significant effect")
pr("Hendershot: semaglutide, relative change in craving", sem_crv, "reduced (beta -0.39 SD)")
add_cal("Hendershot 2025", "Semaglutide, drinks per drinking day vs placebo", sem_dpdd,
        "reduced (standardised beta -0.41)", -1.5, -0.05, "pred")
add_cal("Hendershot 2025", "Semaglutide, % days abstinent vs placebo", sem_days,
        "no significant effect on drinking days", -3, 6, "pred")
add_cal("Hendershot 2025", "Semaglutide, relative change in craving", sem_crv,
        "reduced", -0.60, -0.03, "pred")

## Supervised disulfiram (Skinner 2014, PMID 24520330) ---------------------
dsf_tac <- sm("disulfiram","combine","TAC"); dsf_pda <- sm("disulfiram","combine","PDA")
pr("Supervised disulfiram: %days abstinent", dsf_pda, "largest effect of any agent in open supervised trials")
add_cal("Skinner 2014", "Supervised disulfiram, % days abstinent vs placebo", dsf_pda - pda_pl,
        "superior to all comparators when supervised", 4, 25, "pred")

###############################################################################
## [7] DRUG EXPOSURE
###############################################################################

cat("\n[7] DRUG EXPOSURE vs PUBLISHED VALUES (steady state, week 8+)\n")
expo_state <- BURN$trial$state
expo_run <- function(evv, extra = list())
  run_sim(param = c(list(ENVDRIVE = 2.6, VULN = 0.95, ABSTG = 0.55), extra),
          init = expo_state, events = evv, end_d = 120, delta = 1) %>% filter(time >= 56*DAY)
EXPO <- list(
  ntx = expo_run(ev_daily("NTX_GUT", 50, 120)),
  xr  = expo_run(ev(time = 0, amt = 380, cmt = "NTX_DEP", ii = 28*DAY, addl = 3)),
  acp = expo_run(ev_daily("ACP_GUT", 666, 120, ii = 8)),
  dsf = expo_run(ev_daily("DSF_GUT", 250, 120), list(SUPERV = 1)),
  tpm = expo_run(ev_daily("TPM_GUT", 300, 120)),
  gbp = expo_run(ev_daily("GBP_GUT", 600, 120, ii = 8)),
  bac = expo_run(ev_daily("BACL_GUT", 60, 120, ii = 8)),
  nmf = expo_run(ev_daily("NMF_GUT", 18, 120)),
  ond = expo_run(ev_daily("OND_GUT", 0.004*75, 120, ii = 12)),
  sem = expo_run(ev(time = 0, amt = 1.0, cmt = "SEM_SC", ii = 168, addl = 16)))
ex <- function(k, col) mean(EXPO[[k]][[col]])
cat(sprintf("  naltrexone Cavg %.2f ng/mL | 6-beta-naltrexol %.1f | MOR occupancy %.1f %%\n",
            ex("ntx","CNTX"), ex("ntx","CNOL"), ex("ntx","MOROCC")))
add_cal("pharmacology", "Naltrexone 50 mg/d, Cavg (ng/mL)", ex("ntx","CNTX"), "1-10", 0.5, 10, "lit")
add_cal("pharmacology", "6-beta-naltrexol Cavg (ng/mL)", ex("ntx","CNOL"), "40-100", 30, 110, "lit")
add_cal("pharmacology", "MOR occupancy on naltrexone 50 mg (%)", ex("ntx","MOROCC"), ">= 90 at 24 h", 90, 100, "lit")
add_cal("pharmacology", "XR-naltrexone, MOR occupancy through the month (%)", ex("xr","MOROCC"), ">= 80", 80, 100, "lit")
add_cal("pharmacology", "Acamprosate 2 g/d, Cavg (ng/mL)", ex("acp","CACP"), "350-500", 350, 500, "cal")
add_cal("pharmacology", "Disulfiram + metabolites, Cavg (mg/L)", ex("dsf","CDSF"), "0.5-2", 0.4, 2.0, "lit")
add_cal("pharmacology", "Topiramate 300 mg/d, Cavg (mg/L)", ex("tpm","CTPM"), "5-8", 4, 9, "lit")
add_cal("pharmacology", "Gabapentin 1800 mg/d, Cavg (mg/L)", ex("gbp","CGBP"), "3-6", 2.5, 7, "lit")
add_cal("pharmacology", "Baclofen 180 mg/d, Cavg (ng/mL)", ex("bac","CBAC"), "200-600", 200, 700, "lit")
add_cal("pharmacology", "Nalmefene 18 mg, Cavg (ng/mL)", ex("nmf","CNMF"), "Cmax ~ 16", 3, 20, "lit")
add_cal("pharmacology", "Semaglutide 1.0 mg weekly, Cavg (nM)", ex("sem","SEMnM"), "20-30", 18, 35, "lit")
add_cal("pharmacology", "Supervised disulfiram, ALDH2 remaining active (fraction)",
        mean(EXPO$dsf$ALDH2A), "near-complete irreversible block", 0, 0.35, "lit")

###############################################################################
## [8] SCENARIO TABLE (deterministic, trial-entry patient)
###############################################################################

cat("\n[8] SCENARIOS - trial-entry patient, 6 months, abstinence goal unless noted\n")
SCN <- list(
  "S01 moderate drinker, no treatment"        = list(ph = "social", goal = 0),
  "S02 severe AUD, untreated"                 = list(ph = "severe", goal = 0),
  "S03 medical management only (placebo arm)" = list(ph = "trial", goal = 0.55),
  "S04 naltrexone 50 mg PO"                   = list(ph = "trial", goal = 0.55, ev = ev_daily("NTX_GUT", 50, 180)),
  "S05 XR-naltrexone 380 mg q4wk"             = list(ph = "trial", goal = 0.55, ev = ev(time = 0, amt = 380, cmt = "NTX_DEP", ii = 28*DAY, addl = 5)),
  "S06 acamprosate 666 mg tid"                = list(ph = "trial", goal = 0.55, ev = ev_daily("ACP_GUT", 666, 180, ii = 8)),
  "S07 naltrexone + acamprosate"              = list(ph = "trial", goal = 0.55, ev = ev_daily("NTX_GUT", 50, 180) + ev_daily("ACP_GUT", 666, 180, ii = 8)),
  "S08 disulfiram 250 mg, supervised"         = list(ph = "trial", goal = 0.55, ev = ev_daily("DSF_GUT", 250, 180), par = list(SUPERV = 1)),
  "S09 disulfiram 250 mg, unsupervised"       = list(ph = "trial", goal = 0.55, ev = ev(time = 0, amt = 250, cmt = "DSF_GUT", ii = 96, addl = 44)),
  "S10 topiramate 300 mg/day"                 = list(ph = "trial", goal = 0.55, ev = ev(time = 0, amt = 50, cmt = "TPM_GUT", ii = 24, addl = 13) + ev(time = 14*DAY, amt = 150, cmt = "TPM_GUT", ii = 24, addl = 13) + ev(time = 28*DAY, amt = 300, cmt = "TPM_GUT", ii = 24, addl = 151)),
  "S11 gabapentin 1800 mg/day"                = list(ph = "trial", goal = 0.55, ev = ev_daily("GBP_GUT", 600, 180, ii = 8)),
  "S12 baclofen 180 mg/day"                   = list(ph = "trial", goal = 0.55, ev = ev_daily("BACL_GUT", 60, 180, ii = 8)),
  "S13 ondansetron 4 ug/kg bid (5-HTTLPR LL)" = list(ph = "trial", goal = 0.55, ev = ev_daily("OND_GUT", 0.3, 180, ii = 12), par = list(HTTF = 1.8)),
  "S14 semaglutide 1.0 mg weekly"             = list(ph = "trial", goal = 0.55, ev = ev(time = 0, amt = 0.25, cmt = "SEM_SC", ii = 168, addl = 3) + ev(time = 4*168, amt = 0.5, cmt = "SEM_SC", ii = 168, addl = 3) + ev(time = 8*168, amt = 1.0, cmt = "SEM_SC", ii = 168, addl = 16)),
  "S15 nalmefene 18 mg prn (reduction goal)"  = list(ph = "trial", goal = 0.30, ev = ev_daily("NMF_GUT", 18, 180)),
  "S16 reduction goal, no medication"         = list(ph = "trial", goal = 0.30),
  "S17 naltrexone in an OPRM1 118G carrier"   = list(ph = "trial", goal = 0.55, ev = ev_daily("NTX_GUT", 50, 180), par = list(OPRMF = 1.6, WPRIME = 0.85)),
  "S18 ALDH2*2 heterozygote, untreated"       = list(ph = "severe", goal = 0, par = list(ALDHF = 0.20)),
  "S19 prazosin + abstinence goal"            = list(ph = "trial", goal = 0.55, par = list(PRAZON = 1)),
  "S20 thiamine replacement + abstinence goal"= list(ph = "trial", goal = 0.55, par = list(THIADOSE = 0.02)))

SRES <- list()
for (nm in names(SCN)) {
  s <- SCN[[nm]]
  p <- c(list(ENVDRIVE = PHENO[[s$ph]]["env"], VULN = PHENO[[s$ph]]["vuln"],
              ABSTG = s$goal), if (is.null(s$par)) list() else s$par)
  names(p)[1:2] <- c("ENVDRIVE","VULN")
  SRES[[nm]] <- daily(run_sim(param = p, init = BURN[[s$ph]]$state, events = s$ev,
                              end_d = 180, delta = 1))
}
ref_scn <- SRES[["S03 medical management only (placebo arm)"]] %>% filter(day >= 28)
refprime <- mean(ref_scn$PRIMEF)
cat(sprintf("  %-43s %7s %7s %6s %6s %6s %6s %6s\n",
            "scenario", "g/day", "%PDA", "%HDD", "DPDD", "crave", "PEth", "GGT"))
for (nm in names(SRES)) {
  d <- SRES[[nm]] %>% filter(day >= 28)
  e  <- endpoints(d$DPD, episode_size(mean(d$PRIMEF)/refprime))
  cat(sprintf("  %-43s %7.1f %7.1f %6.1f %6.2f %6.2f %6.0f %6.0f\n",
              nm, e$TAC, e$PDA, e$HDD, e$DPDD, mean(d$CRAVE),
              tail(d$PETH,1), tail(d$GGT,1)))
}

## biomarker recovery on sustained abstinence ------------------------------
abst <- run_sim(init = BURN$severe$state,
                param = list(ENVDRIVE = 4.6, VULN = 1.35, DRINKSW = 0, ABSTG = 0.9),
                end_d = 120, delta = 6)
ab <- daily(abst)
g0 <- ab$GGT[1]; g30 <- ab$GGT[which.min(abs(ab$day - 30))]
pe0 <- ab$PETH[1]; pe28 <- ab$PETH[which.min(abs(ab$day - 28))]
cat(sprintf("\n  sustained abstinence: GGT %.0f -> %.0f U/L at 30 d; PEth %.0f -> %.0f ng/mL at 28 d; MCV %.1f -> %.1f at 90 d\n",
            g0, g30, pe0, pe28, ab$MCV[1], ab$MCV[which.min(abs(ab$day - 90))]))
add_cal("biomarkers", "GGT fall after 30 days of abstinence (%)", 100*(g30 - g0)/g0,
        "GGT halves in ~2-3 weeks (t1/2 14-26 d)", -75, -35, "lit")
add_cal("biomarkers", "PEth fall after 28 days of abstinence (%)", 100*(pe28 - pe0)/pe0,
        "t1/2 ~ 4-10 d (Helander 2019)", -99.5, -85, "lit")
add_cal("biomarkers", "MCV after 90 days of abstinence (fL)", ab$MCV[which.min(abs(ab$day - 90))],
        "normalises over 2-4 months (RBC lifespan)", 88, 95, "lit")

###############################################################################
## [9] CALIBRATION TABLE
###############################################################################

CALDF <- bind_rows(CAL)
write.csv(CALDF, "aud_calibration.csv", row.names = FALSE)
nmiss <- sum(CALDF$within == "no")
cat("\n", strrep("=", 78), "\n", sep = "")
cat(sprintf("CALIBRATION: %d / %d targets within range (%d misses) -> aud_calibration.csv\n",
            nrow(CALDF) - nmiss, nrow(CALDF), nmiss))
if (nmiss) {
  cat("\nMISSES\n")
  m <- CALDF %>% filter(within == "no")
  for (i in seq_len(nrow(m)))
    cat(sprintf("  [%s] %s : model %.3f vs %s\n", m$group[i], m$target[i], m$model[i], m$observed[i]))
}
cat(strrep("=", 78), "\n\n", sep = "")

invisible(list(mod = mod, BURN = BURN, VP = VP, EP = EP, SRES = SRES, CAL = CALDF))
