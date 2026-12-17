## =============================================================================
## DLB QSP model — automated check suite (v1.1, 2026-12-17)
## =============================================================================
## Run (from this directory):  Rscript dlb_checks.R
##
## Every check is a published number or a structural requirement.
##   FIT      = the check was used to choose a parameter (in v1 or in v1.1)
##   HELD OUT = it was not; the model was never tuned against it
## Results are written to dlb_check_results.csv.
## =============================================================================

suppressMessages(source("dlb_mrgsolve_model.R"))

RES <- list()
chk <- function(id, kind, what, value, lo, hi, source = "") {
  if (length(value) != 1) stop("check ", id, " returned length ", length(value))
  ok <- is.finite(value) && value >= lo && value <= hi
  RES[[length(RES) + 1]] <<- data.frame(
    id = id, kind = kind, what = what, value = signif(value, 4),
    lo = lo, hi = hi, pass = ok, source = source, stringsAsFactors = FALSE)
  invisible(ok)
}
at  <- function(d, t, v) d[[v]][which.min(abs(d$time - t))]
medS <- function(d) { i <- which(d$SURV <= 0.5)[1]
  if (is.na(i)) Inf else d$time[i] / 365.25 }
z   <- zero_re(mod)
sim <- function(ev = NULL, p = list(), end = 2920, delta = 1, m = z) {
  if (length(p)) m <- param(m, p)
  if (is.null(ev)) mrgsim_df(m, end = end, delta = delta)
  else mrgsim_df(m, events = ev, end = end, delta = delta)
}

# ---------------------------------------------------------------------------
# A. Structure and numerics
# ---------------------------------------------------------------------------
ncmt <- length(mrgsolve::outvars(mod)$cmt)
chk("A1", "FIT", "number of ODE states", ncmt, 15, 200, "CLAUDE.md >= 15")
chk("A2", "FIT", "number of treatment scenarios", length(scenarios), 5, 100, "CLAUDE.md >= 5")

fast <- c("SEED", "MGA", "ASTRO", "GCASE", "GLCCER", "ASYNM", "D2R", "HT2A",
          "VHB", "ACHS", "M1R", "ATTM", "FLUC", "DAS", "NES")
drift <- sapply(0:2, function(ph) {
  d <- sim(p = list(PHENO = ph), end = 7, delta = 7)
  max(abs(unlist(d[2, fast]) / pmax(abs(unlist(d[1, fast])), 1e-6) - 1))
})
chk("A3", "FIT", "max 7-day relative drift of 15 fast states at t = 0 (3 phenotypes)",
    max(drift), 0, 0.05, "structural: initial quasi-steady state")

healthy <- list(FIBB = 0, FIBL = 0, FIBN = 0, OLIGB = 0, OLIGL = 0, OLIGN = 0,
                SEED = 0, NBM = 0.98, PPN = 0.98, SNC = 0.98, LC = 0.98,
                RAPHE = 0.98, SLD = 0.98, ORX = 0.98, CSYM = 0.98, SYND = 0.98,
                PTAU = 0, MGA = 0, ASTRO = 0, MGEXH = 0)
h <- mrgsim_df(init(param(z, TAUPHENO = 0), healthy), end = 3650, delta = 365)
chk("A4", "FIT", "seed-free, tau-free brain: total fibril load after 10 y",
    tail(h$FIBTOT, 1), 0, 0.05, "structural (v1: 0.94 = full Lewy disease)")
chk("A5", "HELD OUT", "seed-free, tau-free brain: MMSE loss over 10 y",
    h$MMSE[1] - tail(h$MMSE, 1), 0, 2, "normal ageing")

b  <- sim()
bt <- mrgsim_df(z, end = 2920, delta = 1, rtol = 1e-11, atol = 1e-11, hmax = 0.5)
chk("A6", "FIT", "max |MMSE| difference under tighter solver (8 y)",
    max(abs(b$MMSE - bt$MMSE)), 0, 0.01, "structural")
st <- c("FIBB","FIBL","FIBN","OLIGB","OLIGL","OLIGN","SEED","NBM","SNC","SYND",
        "GCASE","ACHS","DAS","MGA","PTAU")
chk("A7", "FIT", "min of any pool state over 8 y (non-negativity)",
    min(unlist(b[, st])), 0, Inf, "structural")
chk("A8", "FIT", "neuroleptic-sensitivity index with no antipsychotic (max, 8 y)",
    max(b$NSENS), 0, 1e-4, "structural: NSENS is a drug event")
b2 <- run_scn("rep")
chk("A9", "FIT", "run_scn() reproducible (max |MMSE| diff of two calls)",
    max(abs(b2$MMSE - b$MMSE)), 0, 0, "structural: zero_re")

# ---------------------------------------------------------------------------
# B. Drug PK against labels / PK studies
# ---------------------------------------------------------------------------
pkw <- function(ev, v, t0 = 399, t1 = 400) {
  d <- sim(ev, end = 400, delta = 0.01)
  w <- d[d$time >= t0 & d$time < t1, ]
  c(mean = mean(w[[v]]), max = max(w[[v]]))
}
ro <- pkw(riv_oral(6, 0, 400), "CRIV"); rp <- pkw(riv_patch(9.5, 0, 400), "CRIV")
chk("B1", "FIT", "rivastigmine 6 mg BID capsule Cmax (ng/mL)", ro["max"], 15, 28,
    "Kurz 2009: 21.6")
chk("B2", "HELD OUT", "rivastigmine 9.5 mg/24h patch Cmax (ng/mL)", rp["max"], 6, 11,
    "Kurz 2009: 8.7")
chk("B3", "FIT", "patch / capsule AUC ratio", rp["mean"] / ro["mean"], 0.8, 1.25,
    "Mercier 2007: not different")
dn <- pkw(don_oral(10, 0, 400), "CDON")
chk("B4", "FIT", "donepezil 10 mg steady-state mean (ng/mL)", dn["mean"], 35, 65,
    "Aricept label")
thalf <- function(ev, v, t1, t2) {
  d <- sim(ev, end = t2 + 1, delta = 0.01)
  log(2) * (t2 - t1) / log(at(d, t1, v) / at(d, t2, v)) * 24
}
chk("B5", "FIT", "donepezil terminal t1/2 (h)",
    thalf(don_oral(10, 0, 1), "CDON", 10, 20), 55, 90, "label ~70 h")
chk("B6", "FIT", "pimavanserin parent t1/2 (h)",
    thalf(pim_oral(34, 0, 1), "CPIM", 3, 8), 50, 65, "NUPLAZID label 57 h")
chk("B7", "FIT", "AC-279 terminal t1/2 (h)",
    thalf(pim_oral(34, 0, 1), "PIMMET", 40, 60), 170, 230, "NUPLAZID label 200 h")
pq <- pkw(pim_oral(34, 0, 400), "QTC")
chk("B8", "FIT", "pimavanserin 34 mg QTc change (ms)", pq["mean"], 4, 10,
    "NUPLAZID label ~7 ms")
chk("B9", "FIT", "levodopa t1/2 with DDCI (h)",
    thalf(ld_oral(150, 0, 1/3), "CLD", 0.5, 0.8), 1.0, 2.0, "Sinemet label ~1.5 h")
chk("B10", "FIT", "memantine t1/2 (h)",
    thalf(mem_oral(20, 0, 1), "MEMCEN", 5, 15), 60, 80, "Namenda label 60-80 h")
ri <- sim(apd_oral(1, 0, 30), end = 30, delta = 0.05)
chk("B11", "FIT", "risperidone 1 mg/d striatal D2 occupancy (mean, day 29)",
    mean(ri$OCCD2[ri$time >= 29]), 0.45, 0.70, "PET: ~50-65% at 1-2 mg")
qp <- list(EC50D2 = 900, CLAPD = 1400, VAPD = 700, APDA1 = 1, APDSED = 1)
qu <- sim(apd_oral(50, 0, 30), qp, end = 30, delta = 0.05)
chk("B12", "HELD OUT", "quetiapine 50 mg/d D2 occupancy (max)", max(qu$OCCD2), 0, 0.15,
    "PET: transient, low")
go <- pkw(riv_oral(6, 0, 400), "GIAE"); gp <- pkw(riv_patch(9.5, 0, 400), "GIAE")
chk("B13", "HELD OUT", "cholinergic GI index peak, patch / capsule", gp["max"] / go["max"],
    0, 0.8, "IDEAL: nausea 7.2% vs 23.1%")

# ---------------------------------------------------------------------------
# C. Natural history
# ---------------------------------------------------------------------------
pd <- sim(p = list(PHENO = 1)); ad <- sim(p = list(PHENO = 2))
mm <- sapply(c(0, 365, 730, 1095), function(t) at(b, t, "MMSE"))
chk("C1", "FIT", "DLB MMSE at diagnosis", mm[1], 18, 26, "DLB trial entry MMSE")
chk("C2", "FIT", "DLB mean annual MMSE decline, years 0-3", (mm[1] - mm[4]) / 3, 1.5, 3.0,
    "Kramberger 2017 (n=835): 2.1/y; Burn 2006: 3.9 over 2 y")
chk("C3", "FIT", "DLB largest single-year MMSE drop, years 0-3", max(-diff(mm)), 0, 4,
    "no catastrophe in mild-moderate DLB (v1: 6.9)")
chk("C4", "FIT", "PD-dementia mean annual MMSE decline, years 0-3",
    (at(pd, 0, "MMSE") - at(pd, 1095, "MMSE")) / 3, 1.0, 2.6,
    "Kramberger 2017: 1.8/y; Burn 2006: 2.25/y")
chk("C5", "HELD OUT", "AD mean annual MMSE decline, years 0-3",
    (at(ad, 0, "MMSE") - at(ad, 1095, "MMSE")) / 3, 1.0, 3.0, "Kramberger 2017: 1.6/y")
chk("C6", "FIT", "DLB median survival from diagnosis (y)", medS(b), 3.0, 5.5,
    "Mueller 2019: 4.11 y")
chk("C7", "HELD OUT", "AD minus DLB median survival (y)", medS(ad) - medS(b), 0.5, 3.0,
    "Mueller 2019: 1.6 y")
chk("C8", "HELD OUT", "AD median survival from diagnosis (y)", medS(ad), 4.0, 7.0,
    "Mueller 2019: 5.66 y")
chk("C9", "HELD OUT", "MIBG H/M at diagnosis: DLB", at(b, 0, "MIBG"), 1.0, 2.0,
    "McKeith 2017: reduced uptake")
chk("C10", "HELD OUT", "MIBG H/M at diagnosis: AD", at(ad, 0, "MIBG"), 2.0, 3.5,
    "normal in AD")
chk("C11", "HELD OUT", "DaTSCAN binding at diagnosis: DLB (relative)", at(b, 0, "DATSBR"),
    0.1, 0.6, "abnormal in DLB")
chk("C12", "HELD OUT", "DaTSCAN binding at diagnosis: AD (relative)", at(ad, 0, "DATSBR"),
    0.6, 1.0, "normal in AD")
chk("C13", "HELD OUT", "EEG dominant frequency, DLB at 2 y (Hz)", at(b, 730, "EEGF"),
    5.6, 8.0, "Bonanni 2008: pre-alpha 5.6-7.9 Hz")
chk("C14", "HELD OUT", "EEG dominant frequency, AD at diagnosis (Hz)", at(ad, 0, "EEGF"),
    8.0, 12, "alpha preserved in early AD")
chk("C15", "HELD OUT", "CAF at diagnosis, DLB minus AD", at(b, 0, "CAF") - at(ad, 0, "CAF"),
    1.5, 16, "Walker 2000; Ferman 2004")
chk("C16", "HELD OUT", "visual-hallucination burden at 3 y, DLB / AD",
    at(b, 1095, "VHB") / at(ad, 1095, "VHB"), 3, Inf, "core feature of DLB, rare in AD")
chk("C17", "FIT", "MDS-UPDRS III at diagnosis: DLB", at(b, 0, "MOT"), 10, 30,
    "DLB cohorts")
chk("C18", "HELD OUT", "MDS-UPDRS III at diagnosis: AD", at(ad, 0, "MOT"), 0, 8, "AD cohorts")
chk("C19", "HELD OUT", "RBD severity at diagnosis, DLB minus AD",
    at(b, 0, "RBDS") - at(ad, 0, "RBDS"), 2, 13, "RBD is a DLB core feature")

# ---------------------------------------------------------------------------
# D. Treatment effects
# ---------------------------------------------------------------------------
t12 <- 180 + 84
don <- sim(don_oral(10)); rio <- sim(riv_oral(6)); rip <- sim(riv_patch(9.5))
dD <- at(don, t12, "MMSE") - at(b, t12, "MMSE")
dRo <- at(rio, t12, "MMSE") - at(b, t12, "MMSE")
dRp <- at(rip, t12, "MMSE") - at(b, t12, "MMSE")
chk("D1", "FIT", "donepezil 10 mg dMMSE vs untreated at 12 wk", dD, 0.67, 2.34,
    "Mori 2024 meta: +1.50 (0.67-2.34)")
chk("D2", "FIT", "rivastigmine 6 mg BID dMMSE at 12 wk", dRo, 0.67, 2.34,
    "no ChEI exceeds the donepezil CI")
chk("D3", "HELD OUT", "patch / capsule dMMSE ratio at 12 wk", dRp / dRo, 0.8, 1.25,
    "IDEAL: similar efficacy")
t20 <- 180 + 140
chk("D4", "FIT", "rivastigmine 6 mg BID NPI change at 20 wk (%)",
    100 * (at(rio, t20, "NPI") - at(b, t20, "NPI")) / at(b, t20, "NPI"), -45, -15,
    "McKeith 2000: ~30% NPI-4 reduction")
donA <- sim(don_oral(10), list(PHENO = 2))
chk("D5", "HELD OUT", "donepezil dMMSE at 12 wk, DLB / AD",
    dD / (at(donA, t12, "MMSE") - at(ad, t12, "MMSE")), 1.05, 5,
    "ChEI response larger in DLB than AD")
cr <- chei_ratio()
chk("D6", "HELD OUT", "donepezil: fractional CAF gain / fractional MMSE gain (20 wk)",
    cr[["ratio"]], 1.5, Inf, "ChEI trials: larger effect on fluctuation than on MMSE")
pim <- sim(pim_oral(34))
chk("D7", "FIT", "pimavanserin VH-burden change at 6 wk (%)",
    100 * (at(pim, 365 + 42, "VHB") - at(b, 365 + 42, "VHB")) / at(b, 365 + 42, "VHB"),
    -50, -20, "Cummings 2014: SAPS-PD -3.06 vs placebo, about a third")
chk("D8", "HELD OUT", "pimavanserin |dMMSE| at 26 wk",
    abs(at(pim, 365 + 182, "MMSE") - at(b, 365 + 182, "MMSE")), 0, 0.5,
    "HARMONY / Cummings 2014: no cognitive worsening")
nl <- neuroleptic_demo()
chk("D9", "FIT", "risperidone 1 mg: neuroleptic-sensitivity index, DLB", nl$NSENS[1], 0.3, 0.8,
    "McKeith 1992: severe reactions in ~30-50%")
chk("D10", "FIT", "risperidone 1 mg: neuroleptic-sensitivity index, AD", nl$NSENS[3], 0, 0.05,
    "rare in AD")
chk("D11", "HELD OUT", "risperidone 1 mg: neuroleptic-sensitivity index, PD-dementia",
    nl$NSENS[2], 0.3, 0.9, "Aarsland 2005: also in PDD")
ri12 <- sim(apd_oral(1, dur = 180))
chk("D12", "HELD OUT", "risperidone (6 mo, DLB): median survival change (y)",
    medS(ri12) - medS(b), -3, -0.25, "antipsychotic mortality signal")
qu11 <- sim(apd_oral(50, dur = 1095), qp)
chk("D13", "HELD OUT", "quetiapine 50 mg: neuroleptic-sensitivity index (max)",
    max(qu11$NSENS), 0, 0.05, "quetiapine tolerated in DLB")
ld <- levodopa_demo()
chk("D14", "HELD OUT", "levodopa 150 mg TID: DLB UPDRS-III change at 2 mo (%)",
    ld$pct_change[1], -30, -5, "Molloy 2006: modest, ~1/3 respond")
rr <- responder_rates(n = 400)
chk("D15", "HELD OUT", "levodopa >=20% responder rate, PD-dementia minus DLB (points)",
    rr$responder_pct[2] - rr$responder_pct[1], 5, 100,
    "Molloy 2006: fewer responders in DLB")
lev <- sim(ld_oral(150))
chk("D16", "HELD OUT", "levodopa: VH burden at 3 y, treated / untreated",
    at(lev, 1095, "VHB") / at(b, 1095, "VHB"), 1.05, Inf,
    "dopaminergic therapy worsens hallucinations")
zon <- sim(zon_oral(25))
chk("D17", "HELD OUT", "zonisamide 25 mg dUPDRS-III at 12 wk",
    at(zon, 365 + 84, "MOT") - at(b, 365 + 84, "MOT"), -6, -1,
    "Murata 2020 phase 3: about -2 to -3 vs placebo")
mem <- sim(c(don_oral(10), mem_oral(20)))
chk("D18", "HELD OUT", "memantine add-on dMMSE at 24 wk (vs donepezil alone)",
    at(mem, 180 + 168, "MMSE") - at(don, 180 + 168, "MMSE"), -0.5, 1.0,
    "Matsunaga 2015 meta: no significant MMSE effect")
mab <- sim(mab_iv(4500))
chk("D19", "HELD OUT", "anti-a-syn mAb dMMSE at 1 y", at(mab, 545, "MMSE") - at(b, 545, "MMSE"),
    -0.5, 0.5, "PASADENA / SPARK: no clinical benefit")
oxy <- sim(don_oral(10), list(ANTICH = 2))
chk("D20", "HELD OUT", "donepezil + anticholinergic: fraction of donepezil MMSE gain kept",
    (at(oxy, t12, "MMSE") - at(b, t12, "MMSE")) / dD, -1, 0.5,
    "anticholinergic burden opposes ChEI")
am <- ambroxol_demo()
chk("D21", "FIT", "ambroxol: GCase rise vs untreated GBA1 carrier at 2 y",
    am$GCase_y2[2] / am$GCase_y2[1] - 1, 0.2, 1.0, "Mullin 2020: GCase protein +35%")
chk("D22", "HELD OUT", "ambroxol withdrawn at 2 y: GCase at 5 y vs untreated",
    am$GCase_y5[4] / am$GCase_y5[1] - 1, -0.05, 0.05, "monostable loop (model claim)")

# ---------------------------------------------------------------------------
# E/F. Does structural commitment (1) hold?  Added by the second 2026-12-17
#      validation session.  The model header claims that ONE term, UPCAP =
#      exp(-KSUPP * OLIG_limbic), produces BOTH the blunted levodopa response
#      AND the neuroleptic sensitivity.  These three checks test that claim by
#      switching KSUPP off and re-running, rather than taking it on trust.
# ---------------------------------------------------------------------------
ld_delta <- function(ks) {
  u <- sim(p = list(KSUPP = ks)); t <- sim(ld_oral(150), p = list(KSUPP = ks))
  at(t, 425, "MOT") - at(u, 425, "MOT")
}
ns_max <- function(ks) max(sim(apd_oral(1, 730, 180), p = list(KSUPP = ks))$NSENS)

chk("F9", "HELD OUT", "neuroleptic sensitivity lost when KSUPP is switched off",
    ns_max(3.20) - ns_max(0), 0.10, Inf,
    "claim (1), first half: UPCAP should drive the sensitivity.  IT DOES.")
chk("F10", "HELD OUT",
    "levodopa benefit with KSUPP on MINUS with KSUPP off (UPDRS points)",
    ld_delta(3.20) - ld_delta(0), 0, Inf,
    "claim (1), second half: limbic suppression is supposed to BLUNT levodopa,
     so switching it off should make levodopa work BETTER and this difference
     should be positive.  IT IS NOT (-2.57): the sign is the opposite of the
     claim.  Recorded miss - see dlb_validation_report.md.")
lv <- levodopa_demo()
chk("E13", "HELD OUT",
    "levodopa % MDS-UPDRS change, PD-dementia minus DLB (points worse in DLB)",
    lv$pct_change[1] - lv$pct_change[2], 5, 30,
    "Molloy 2005/2006: levodopa should work clearly worse in DLB than in a
     Lewy-body parkinsonism with an intact postsynaptic striatum.  The model
     separates them by less than half a point.  Recorded miss.")

out <- do.call(rbind, RES)
write.csv(out, "dlb_check_results.csv", row.names = FALSE)
options(width = 200)
print(out[, c("id", "kind", "value", "lo", "hi", "pass", "what")], row.names = FALSE)
cat(sprintf("\n%d/%d checks pass (%d FIT, %d HELD OUT); failing: %s\n",
            sum(out$pass), nrow(out), sum(out$kind == "FIT"), sum(out$kind == "HELD OUT"),
            paste(out$id[!out$pass], collapse = ", ")))
