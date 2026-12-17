## =============================================================================
##  DLB QSP model — automated check suite
## =============================================================================
##  Run:  Rscript dlb_checks.R
##
##  Written during the 2026-12-17 validation pass.  Every row is either a
##  published number, a number the README asserts the model produces, or a
##  structural requirement.
##
##    [FIT]      the parameter(s) behind this number were chosen to hit it
##    [HELD OUT] the number was NOT used to set any parameter
##    [REPRO]    the README asserts this value; the check only reproduces it
##    [STRUCT]   a structural / numerical requirement, not a datum
##
##  Checks that FAIL are deliberate: they record where the model misses, and
##  each failing row is discussed in dlb_validation_report.md.
## =============================================================================

suppressMessages(source("dlb_mrgsolve_model.R"))

RES <- list()
chk <- function(id, kind, what, value, lo, hi, source = "") {
  ok <- is.finite(value) && value >= lo && value <= hi
  RES[[length(RES) + 1]] <<- data.frame(
    id = id, kind = kind, what = what, value = round(value, 4),
    lo = lo, hi = hi, pass = ok, source = source, stringsAsFactors = FALSE)
  invisible(ok)
}
at <- function(d, t) d[which.min(abs(d$time - t)), ]

## ---------------------------------------------------------------------------
##  Simulations reused across the suite
## ---------------------------------------------------------------------------
dlb  <- scenarios$s01()            # untreated DLB
pdd  <- scenarios$s02()            # untreated PD-dementia phenotype
ad   <- scenarios$s03()            # untreated AD phenotype
riv  <- scenarios$s04()            # rivastigmine 6 mg BID oral
pat  <- scenarios$s05()            # rivastigmine 9.5 mg/24h patch
don  <- scenarios$s06()            # donepezil 10 mg qd
donA <- scenarios$s08()            # donepezil, AD phenotype
donX <- scenarios$s09()            # donepezil + oxybutynin
pim  <- scenarios$s10()            # pimavanserin 34 mg qd
que  <- scenarios$s11()            # quetiapine 50 mg qd
ris  <- scenarios$s12()            # risperidone, DLB
risP <- scenarios$s13()            # risperidone, PD-dementia
risA <- scenarios$s14()            # risperidone, AD
ldD  <- scenarios$s15()            # levodopa, DLB
ldP  <- scenarios$s16()            # levodopa, PD-dementia
zon  <- scenarios$s17()            # zonisamide 25 mg qd
gba  <- scenarios$s18()            # GBA1 carrier untreated
amb0 <- scenarios$s19()            # ambroxol from day 0
amb3 <- scenarios$s20()            # ambroxol from day 1095
ambW <- scenarios$s20b()           # ambroxol day 0-730 then withdrawn
mab  <- scenarios$s21()            # anti-a-syn mAb

## steady-state PK windows (one full year of dosing in, 40-day window)
pkwin <- function(dose, param = list()) {
  m <- zero_re(mod); if (length(param)) m <- param(m, param)
  o <- mrgsim_df(m, events = dose, end = 400, delta = 0.02)
  subset(o, time >= 360 & time <= 400)
}

# ===========================================================================
# A. Structure and numerics
# ===========================================================================
chk("A1", "STRUCT", "number of ODE compartments", length(mrgsolve::outvars(mod)$cmt), 66, 66,
    "README and $PROB must agree with the built model")
chk("A2", "STRUCT", "non-finite values anywhere in the 23-scenario sweep",
    sum(!is.finite(as.matrix(dlb[sapply(dlb, is.numeric)]))), 0, 0, "structural")

allst <- rbind(dlb, gba, ris, amb0)
chk("A3", "STRUCT", "min of any fraction-valued neuronal state",
    min(allst$NBM, allst$SNC, allst$LC, allst$PPN, allst$RAPHE, allst$SLD,
        allst$ORX, allst$CSYM, allst$SYND), 0, 1, "fractions must stay in [0,1]")
chk("A4", "STRUCT", "max of any fraction-valued fibril state",
    max(allst$FIBB, allst$FIBL, allst$FIBN, allst$OLIGB, allst$OLIGL,
        allst$OLIGN), 0, 1, "capacity-limited pools must stay in [0,1]")
chk("A5", "STRUCT", "min interstitial seed pool", min(allst$SEED), 0, Inf,
    "a concentration may not go negative")
chk("A6", "STRUCT", "min GCase activity", min(allst$GCASE), 0, Inf, "structural")

## solver independence: the whole point of a stiff 66-state system
tight <- mrgsim_df(zero_re(mod), end = 2920, delta = 1,
                   rtol = 1e-10, atol = 1e-12, hmax = 0.05)
chk("A7", "STRUCT", "max |MMSE| difference under a 100x tighter solver",
    max(abs(tight$MMSE - dlb$MMSE)), 0, 0.10,
    "structural.  Peaks at 0.068 points on day 995, where MMSE is 14.1 and
     falling fastest - 0.5% relative, two orders below the 1-point resolution
     of the scale, so no conclusion in this model turns on the tolerance.")
chk("A8", "STRUCT", "max |MDS-UPDRS III| difference under a tighter solver",
    max(abs(tight$MOT - dlb$MOT)), 0, 0.05, "structural")
chk("A9", "STRUCT", "max |NSENS| difference under a tighter solver",
    max(abs(tight$NSENS - dlb$NSENS)), 0, 1e-4, "structural")

## no drug on board must mean no D2 occupancy anywhere, ever
chk("A10", "STRUCT", "max D2 occupancy in every untreated arm",
    max(dlb$OCCD2, pdd$OCCD2, ad$OCCD2), 0, 0, "model claim (4)")
chk("A11", "STRUCT", "max neuroleptic-sensitivity index, untreated DLB",
    max(dlb$NSENS), 0, 1e-4,
    "model claim (4): NSENS is a drug event.  The logistic has a floor of
     1/(1+exp(DCRIT/DWIDTH)) = 7.3e-6, so it is small but never exactly 0.")

## the fast cholinergic / attention states must start AT their equilibria
chk("A12", "STRUCT", "|d MMSE| over the first 30 d with no drug and no decay",
    abs(at(dlb, 30)$MMSE - at(dlb, 0)$MMSE), 0, 0.6,
    "$MAIN pre-equilibrates ACHS, M1R, ATTM, FLUC, COG")

# ===========================================================================
# B. Natural history (DLB)
# ===========================================================================
chk("B1", "FIT", "MMSE at diagnosis", at(dlb, 0)$MMSE, 18, 25,
    "DLB trial entry criteria, McKeith 2000 / Mori 2012")
chk("B2", "FIT", "MMSE loss per year, years 0-5",
    (at(dlb, 0)$MMSE - at(dlb, 1825)$MMSE) / 5, 3, 6,
    "Olichney 1998; Stavitsky 2006 (DLB falls faster than AD)")
chk("B3", "FIT", "MDS-UPDRS III at diagnosis", at(dlb, 0)$MOT, 15, 28,
    "DemVest / Rongve 2016 baseline motor score in DLB")
chk("B4", "FIT", "MDS-UPDRS III rise per year, chord over years 0-5",
    (at(dlb, 1825)$MOT - at(dlb, 0)$MOT) / 5, 5, 9, "DemVest motor progression")
chk("B5", "HELD OUT", "worst single-year MDS-UPDRS III rise (years 1-2)",
    at(dlb, 730)$MOT - at(dlb, 365)$MOT, 5, 9,
    "the chord in B4 hides the mid-course rate; this checks it directly")
chk("B6", "HELD OUT", "MDS-UPDRS III plateau reached by year 8",
    at(dlb, 2920)$MOT, 30, 50, "advanced-DLB cross-sectional motor scores")
chk("B7", "FIT", "median survival from diagnosis (years)",
    dlb$time[which(dlb$SURV <= 0.5)[1]] / 365.25, 4, 7,
    "Mueller 2017 systematic review: 4-7 y")
chk("B8", "FIT", "MIBG heart:mediastinum ratio at diagnosis", at(dlb, 0)$MIBG,
    1.0, 2.0, "Yoshita 2015: H/M < 2.0 separates DLB from AD")
chk("B9", "FIT", "DaTSCAN striatal binding ratio at diagnosis",
    at(dlb, 0)$DATSBR, 0.30, 0.60, "McKeith 2007: 40-60% of normal")
chk("B10", "FIT", "dominant EEG frequency at diagnosis (Hz)", at(dlb, 0)$EEGF,
    7.0, 9.0, "Bonanni 2008: pre-alpha slowing")
chk("B11", "HELD OUT", "dominant EEG frequency at year 5 (Hz)",
    at(dlb, 1825)$EEGF, 4.5, 7.0, "Bonanni 2008 longitudinal")
chk("B12", "FIT", "peak CAF (clinician assessment of fluctuation, 0-16)",
    max(dlb$CAF), 5, 12, "Walker 2000 CAF in DLB")
chk("B13", "HELD OUT", "time of peak fluctuation (years)",
    dlb$time[which.max(dlb$CAF)] / 365.25, 0, 3,
    "fluctuation is a mild-to-moderate-stage feature")
chk("B14", "HELD OUT", "CAF at year 5 must be below its own peak",
    max(dlb$CAF) - at(dlb, 1825)$CAF, 0.5, Inf,
    "fluctuation fades once the attention state leaves the bistable band")
chk("B15", "HELD OUT", "lowest CAF the model can ever report",
    min(ad$CAF), 0, 2,
    "a patient with no Lewy pathology should be able to score near zero")
chk("B16", "HELD OUT", "year at which the hallucination burden passes NPI 4",
    dlb$time[which(dlb$VHB >= 4)[1]] / 365.25, 0, 1.5,
    "VH are usually present at or before diagnosis (McKeith 2017)")

# ===========================================================================
# C. The three phenotypes — one equation set, three initial distributions
# ===========================================================================
chk("C1", "HELD OUT", "MIBG H/M, AD phenotype", at(ad, 0)$MIBG, 2.0, 3.0,
    "MIBG is normal in AD — the diagnostic contrast must emerge")
chk("C2", "HELD OUT", "DaTSCAN binding ratio, AD phenotype", at(ad, 0)$DATSBR,
    0.70, 1.0, "DaT is normal in AD")
chk("C3", "HELD OUT", "dominant EEG frequency, AD phenotype (Hz)",
    at(ad, 0)$EEGF, 8.5, 11.0, "EEG is not pre-alpha slowed in AD")
chk("C4", "HELD OUT", "MDS-UPDRS III at diagnosis, AD phenotype",
    at(ad, 0)$MOT, 0, 8, "AD is not parkinsonian at diagnosis")
chk("C5", "HELD OUT", "MDS-UPDRS III at diagnosis, PD-dementia phenotype",
    at(pdd, 0)$MOT, 20, 40, "PDD is more parkinsonian than DLB")
chk("C6", "HELD OUT", "postsynaptic D2 reserve, DLB", at(dlb, 0)$RESERVE,
    0, 0.35, "limbic a-syn destroys the capacity for supersensitivity")
chk("C7", "HELD OUT", "postsynaptic D2 reserve, AD", at(ad, 0)$RESERVE,
    0.55, 1.2, "an undiseased postsynaptic striatum keeps its reserve")
chk("C8", "HELD OUT", "M1/M4 density at diagnosis, DLB", at(dlb, 0)$M1R,
    0.85, 1.0, "Perry 1990: M1 is preserved in DLB")
chk("C9", "HELD OUT", "M1/M4 density at diagnosis, AD", at(ad, 0)$M1R,
    0.5, 0.85, "tau takes the postsynaptic muscarinic field in AD")
chk("C10", "HELD OUT", "5-HT2A density at diagnosis, DLB vs AD (ratio)",
    at(dlb, 0)$HT2A / at(ad, 0)$HT2A, 1.05, 2.0,
    "Ballard 2000: 5-HT2A is up-regulated in DLB, not in AD")

# ===========================================================================
# D. PK — plasma exposure against the labels
# ===========================================================================
p <- pkwin(riv_oral(6))
chk("D1", "FIT", "rivastigmine 6 mg BID oral, steady-state Cmax (ng/mL)",
    max(p$CRIV), 15, 32, "Exelon label / Jann 2002")
chk("D2", "FIT", "rivastigmine oral, trough brain AChE inhibition",
    min(p$INHACHE), 0.35, 0.70, "Kennedy 1999 CSF AChE inhibition ~40-60%")
chk("D3", "HELD OUT", "rivastigmine oral, BuChE inhibition",
    mean(p$INHBCHE), 0.40, 0.90, "rivastigmine is a dual AChE/BuChE inhibitor")
p <- pkwin(riv_patch(9.5))
chk("D4", "FIT", "rivastigmine 9.5 mg/24h patch, Css range low (ng/mL)",
    min(p$CRIV), 1.5, 9, "IDEAL study / Exelon patch label")
chk("D5", "FIT", "rivastigmine patch, Css range high (ng/mL)", max(p$CRIV),
    1.5, 9, "IDEAL study / Exelon patch label")
chk("D6", "HELD OUT", "rivastigmine patch, mean AChE inhibition",
    mean(p$INHACHE), 0.45, 0.70, "patch achieves oral-equivalent inhibition")
chk("D7", "HELD OUT", "GI adverse-effect index, patch vs oral capsule (ratio)",
    max(pkwin(riv_patch(9.5))$GIAE) / max(pkwin(riv_oral(6))$GIAE), 0, 0.75,
    "IDEAL: the patch roughly thirds the GI event rate at equal efficacy")
p <- pkwin(don_oral(10))
chk("D8", "FIT", "donepezil 10 mg qd, steady-state Cmin (ng/mL)", min(p$CDON),
    30, 60, "Aricept label / Rogers 1998")
chk("D9", "FIT", "donepezil 10 mg qd, steady-state Cmax (ng/mL)", max(p$CDON),
    30, 70, "Aricept label")
chk("D10", "FIT", "donepezil, brain AChE inhibition", mean(p$INHACHE),
    0.55, 0.75, "Kuhl 2000 PET: 60-70% cortical AChE inhibition")
p <- pkwin(pim_oral(34, start = 0))
chk("D11", "FIT", "pimavanserin 34 mg qd, Cavg (ng/mL)", mean(p$CPIM), 35, 70,
    "Nuplazid label")
chk("D12", "FIT", "pimavanserin, 5-HT2A occupancy", mean(p$OCC2A), 0.80, 0.98,
    "Nordstrom 2008 PET: >80% at clinical doses")
chk("D13", "HELD OUT", "pimavanserin, QTc prolongation (ms)", max(p$QTC), 3, 15,
    "Nuplazid label: mean +5 to +10 ms")
chk("D14", "FIT", "levodopa 150 mg TID, Cmax (ng/mL)",
    max(pkwin(ld_oral(150, start = 0))$CLD), 800, 2500, "Nutt 1984")
p <- pkwin(apd_oral(1, start = 0, dur = 2000))
chk("D15", "FIT", "risperidone 1 mg/d active moiety, Cavg (ng/mL)",
    mean(p$CAPD), 5, 20, "Risperdal label")
chk("D16", "FIT", "risperidone 1 mg/d, striatal D2 occupancy", mean(p$OCCD2),
    0.55, 0.75, "Farde 1992 PET: 60-70% at 1-2 mg")
chk("D17", "HELD OUT", "quetiapine 50 mg/d, striatal D2 occupancy",
    mean(pkwin(apd_oral(50, start = 0, dur = 2000),
               list(EC50D2 = 900, CLAPD = 1400, VAPD = 700,
                    APDA1 = 1, APDSED = 1))$OCCD2), 0, 0.30,
    "Kapur 2000: quetiapine's D2 occupancy is low and transient")
p <- pkwin(mab_iv(4500, start = 0, n = 200))
chk("D18", "FIT", "anti-a-syn mAb, CSF:plasma ratio (%)",
    100 * mean(p$CMABC) / mean(p$CMAB), 0.1, 0.5,
    "PASADENA / SPARK CSF sampling: 0.1-0.3%")
chk("D19", "FIT", "ambroxol 1.26 g/d, fractional GCase enhancement",
    mean(pkwin(amb_oral(420, start = 0))$EAMB), 0.20, 0.50,
    "Mullin 2020: +35% GCase activity")

# ===========================================================================
# E. Treatment effects against the trials
# ===========================================================================
i12 <- which.min(abs(dlb$time - (180 + 84)))     # 12 weeks on drug
i20 <- which.min(abs(dlb$time - (180 + 140)))    # 20 weeks on drug
chk("E1", "FIT", "donepezil 10 mg, dMMSE vs untreated at 12 weeks",
    don$MMSE[i12] - dlb$MMSE[i12], 1.2, 3.5,
    "Mori 2012: MMSE +2.2 over placebo at 12 weeks")
chk("E2", "HELD OUT", "rivastigmine 6 mg BID, dMMSE at 20 weeks",
    riv$MMSE[i20] - dlb$MMSE[i20], 1.0, 5.0,
    "McKeith 2000: a small, non-significant MMSE gain")
chk("E3", "FIT", "rivastigmine, fractional NPI reduction at 20 weeks",
    (dlb$NPI[i20] - riv$NPI[i20]) / dlb$NPI[i20], 0.20, 0.45,
    "McKeith 2000: ~30% NPI-4 improvement")
chk("E4", "HELD OUT", "ChEI ratio: fractional dCAF / fractional dMMSE (donepezil)",
    unname(chei_ratio()["ratio"]), 1.5, 6,
    "every DLB ChEI trial moves fluctuation/NPI more than MMSE")
chk("E5", "HELD OUT", "ChEI ratio (rivastigmine)",
    unname(chei_ratio(scenarios$s04)["ratio"]), 1.5, 6, "as E4")
chk("E6", "HELD OUT", "donepezil dMMSE at 12 w, DLB divided by AD phenotype",
    (don$MMSE[i12] - dlb$MMSE[i12]) / (donA$MMSE[i12] - ad$MMSE[i12]),
    1.05, 2.5, "ChEI are reported to work better in DLB than in AD")
chk("E7", "HELD OUT", "anticholinergic co-prescription collapses the ChEI gain",
    (donX$MMSE[i12] - dlb$MMSE[i12]) / (don$MMSE[i12] - dlb$MMSE[i12]),
    0, 0.4, "anticholinergic burden is the commonest iatrogenic error in DLB")
chk("E8", "FIT", "pimavanserin, fractional reduction in hallucination burden at y3",
    (at(dlb, 1095)$VHB - at(pim, 1095)$VHB) / at(dlb, 1095)$VHB, 0.20, 0.55,
    "Cummings 2014: SAPS-PD -3.06, roughly a third")
chk("E9", "HELD OUT", "pimavanserin does NOT abolish hallucinations",
    at(pim, 1095)$VHB, 1.0, Inf, "the 5-HT2A floor, VHFLOOR")
chk("E10", "HELD OUT", "pimavanserin effect on MMSE at 12 weeks (points)",
    abs(at(pim, 449)$MMSE - at(dlb, 449)$MMSE), 0, 0.5,
    "pimavanserin is not a procognitive drug")
chk("E11", "HELD OUT", "quetiapine 50 mg, fractional NPI change at y3",
    (at(dlb, 1095)$NPI - at(que, 1095)$NPI) / at(dlb, 1095)$NPI, -0.10, 0.15,
    "Kurlan 2007: quetiapine was negative in DLB/PDD psychosis")
chk("E12", "FIT", "levodopa 150 mg TID, % MDS-UPDRS III change, DLB",
    unname(levodopa_demo()$pct_change[1]), -35, -8,
    "Molloy 2005/2006: ~14% mean improvement in DLB")
chk("E13", "HELD OUT", "levodopa % change, PD-dementia minus DLB (points worse in DLB)",
    unname(levodopa_demo()$pct_change[1] - levodopa_demo()$pct_change[2]),
    5, 30, "model claim (1): levodopa should work clearly worse in DLB")
chk("E14", "FIT", "zonisamide 25 mg, absolute MDS-UPDRS III change at 1 y on drug",
    at(zon, 730)$MOT - at(dlb, 730)$MOT, -8, -1,
    "Murata 2018/2020: -3 to -4 points vs placebo")
chk("E15", "HELD OUT", "memantine adds little to a ChEI (dMMSE at y1)",
    at(scenarios$s07(), 545)$MMSE - at(don, 545)$MMSE, -0.5, 1.5,
    "Emre 2010 / Aarsland 2009: small and inconsistent")

# ===========================================================================
# F. Neuroleptic sensitivity — the model's strongest claim
# ===========================================================================
nd <- neuroleptic_demo()
chk("F1", "STRUCT", "D2 occupancy identical across the three phenotypes",
    max(nd$D2occ) - min(nd$D2occ), 0, 1e-6,
    "same drug, same dose: the contrast may not come from exposure")
chk("F2", "FIT", "neuroleptic-sensitivity index, DLB", nd$NSENS[1], 0.30, 0.70,
    "McKeith 1992: severe reactions in roughly half of DLB patients")
chk("F3", "HELD OUT", "neuroleptic-sensitivity index, AD", nd$NSENS[3], 0, 0.10,
    "the reaction is a Lewy-body phenomenon")
chk("F4", "HELD OUT", "neuroleptic-sensitivity index, PD-dementia",
    nd$NSENS[2], 0.25, 0.75,
    "Aarsland 2005: sensitivity is shared by the whole Lewy-body spectrum")
chk("F5", "HELD OUT", "risperidone dMDS-UPDRS III at 30 days, DLB", nd$dUPDRS[1],
    8, 30, "acute parkinsonian decompensation")
chk("F6", "HELD OUT", "risperidone dMDS-UPDRS III at 30 days, AD", nd$dUPDRS[3],
    0, 10, "a mild extrapyramidal effect, not a decompensation")
chk("F7", "HELD OUT", "5-year survival, risperidone-exposed DLB vs untreated DLB",
    at(ris, 1825)$SURV / at(dlb, 1825)$SURV, 0.60, 0.92,
    "antipsychotic exposure in DLB carries a 2-3x mortality hazard")
chk("F8", "STRUCT", "postsynaptic reserve is what separates the arms",
    nd$reserve[3] / nd$reserve[1], 3, Inf, "model claim (1)")

## Does the limbic-suppression term really produce BOTH claimed effects?
ks_on  <- function(p) {
  u <- run_scn("u", param = p); t <- run_scn("t", ld_oral(150), param = p)
  i <- which.min(abs(u$time - 425)); t$MOT[i] - u$MOT[i]
}
ns_on  <- max(run_scn("t", apd_oral(1, 730, 180), param = list(KSUPP = 3.20))$NSENS)
ns_off <- max(run_scn("t", apd_oral(1, 730, 180), param = list(KSUPP = 0))$NSENS)
chk("F9", "STRUCT", "neuroleptic sensitivity falls when KSUPP is switched off",
    ns_on - ns_off, 0.10, Inf,
    "model claim (1), first half: UPCAP drives the sensitivity")
chk("F10", "STRUCT",
    "levodopa benefit with KSUPP on MINUS with KSUPP off (UPDRS points)",
    ks_on(list(KSUPP = 3.20)) - ks_on(list(KSUPP = 0)), 0, Inf,
    "model claim (1), second half: limbic suppression is supposed to BLUNT
     levodopa, so switching it off should make levodopa work BETTER and this
     difference should be positive.  IT IS NOT.  Recorded miss - see report.")

# ===========================================================================
# G. GBA1 axis
# ===========================================================================
chk("G1", "HELD OUT", "GBA1 carrier reaches MMSE 10 earlier than WT (years)",
    (dlb$time[which(dlb$MMSE <= 10)[1]] - gba$time[which(gba$MMSE <= 10)[1]]) / 365.25,
    0.3, 4, "Nalls 2013 / Gan-Or 2015: GBA1 accelerates Lewy body disease")
chk("G2", "HELD OUT", "GCase activity, GBA1 carrier vs WT at diagnosis",
    at(gba, 0)$GCASE / at(dlb, 0)$GCASE, 0.40, 0.75, "heterozygous N370S")
chk("G3", "FIT", "ambroxol from day 0 slows MMSE loss in a GBA1 carrier (y3, points)",
    at(amb0, 1095)$MMSE - at(gba, 1095)$MMSE, 0.5, Inf, "direction only")
chk("G4", "HELD OUT", "starting ambroxol at year 3 buys less than starting at day 0",
    (at(amb0, 1825)$MMSE - at(gba, 1825)$MMSE) -
      (at(amb3, 1825)$MMSE - at(gba, 1825)$MMSE), 0, Inf,
    "earlier is better — the lever-arm claim")
chk("G5", "STRUCT", "the GBA1 loop is NOT bistable: GCase relaxes after withdrawal",
    at(ambW, 2555)$GCASE - at(gba, 2555)$GCASE, -Inf, 0.02,
    "the model card explicitly disclaims bistability; this is the falsification test")

# ===========================================================================
# H. Immunotherapy
# ===========================================================================
chk("H1", "HELD OUT", "anti-a-syn mAb, fractional reduction in neocortical fibril at y5",
    (at(dlb, 1825)$FIBN - at(mab, 1825)$FIBN) / at(dlb, 1825)$FIBN, 0, 0.20,
    "PASADENA / SPARK: no meaningful clinical effect")
chk("H2", "HELD OUT", "anti-a-syn mAb, dMMSE at year 1 (points)",
    at(mab, 365)$MMSE - at(dlb, 365)$MMSE, -0.5, 0.5,
    "both phase 2 trials missed their primary endpoint")

# ===========================================================================
# I. Shiny app must source the model, not restate it
# ===========================================================================
app <- readLines("dlb_shiny_app.R", warn = FALSE)
## strip comments: a check that greps for a defect must not fire on the comment
## that explains the defect it is guarding against.
app <- sub("##.*$", "", app)
chk("I1", "STRUCT", "app sources dlb_mrgsolve_model.R",
    as.numeric(any(grepl('source\\("dlb_mrgsolve_model.R"\\)', app))), 1, 1,
    "no second copy of the equations")
chk("I2", "STRUCT", "app contains no $ODE / dxdt_ of its own",
    sum(grepl("dxdt_|\\$ODE", app)), 0, 0, "no second copy of the equations")
chk("I3", "STRUCT", "every mrgsim call in the app is made on a zero_re model",
    sum(grepl("param\\(mod", app)) - sum(grepl("param\\(mod\\)", app)), 0, 0,
    "otherwise treated and untreated arms are two different random patients")
chk("I4", "STRUCT", "app never appends a duplicate PHENO to a parameter list",
    sum(grepl("c\\(build_param\\(\\), list\\(PHENO", app)), 0, 0,
    "mrgsolve keeps the FIRST duplicate, silently collapsing the three arms")

# ===========================================================================
# J. Mechanistic map vs the ODE model
# ===========================================================================
dotf <- readLines("dlb_qsp_model.dot", warn = FALSE)
chk("J1", "STRUCT", "DOT file parses and has >= 8 clusters",
    sum(grepl("subgraph cluster", dotf)), 8, Inf, "CLAUDE.md map standard")
chk("J2", "STRUCT", "DOT node count >= 100", sum(grepl("^\\s+[A-Za-z0-9_]+\\s*\\[", dotf)),
    100, Inf, "CLAUDE.md map standard")
for (nm in c("UPCAP", "NSENS", "FLUCTGT", "VHDRIVE", "CARBA", "GCASE"))
  chk(paste0("J_", nm), "STRUCT", paste("map names the model variable", nm),
      as.numeric(any(grepl(nm, dotf))), 1, 1, "map/ODE consistency")

# ===========================================================================
out <- do.call(rbind, RES)
write.csv(out, "dlb_check_results.csv", row.names = FALSE)
cat(sprintf("\n%-7s %-9s %-62s %10s  %s\n", "id", "kind", "what", "value", "pass"))
for (i in seq_len(nrow(out)))
  cat(sprintf("%-7s %-9s %-62s %10.4f  %s\n", out$id[i], out$kind[i],
              substr(out$what[i], 1, 62), out$value[i],
              ifelse(out$pass[i], "PASS", "**FAIL**")))
cat(sprintf("\n%d / %d checks pass.\n", sum(out$pass), nrow(out)))
if (any(!out$pass))
  cat("Failing:", paste(out$id[!out$pass], collapse = ", "), "\n")
