## =============================================================================
## aic_sim.R — driver for the anthracycline-induced cardiotoxicity QSP model
## 안트라사이클린 심장독성 모델 — 시나리오 · 11개 분석
##
## THIS FILE IS THE SOURCE OF EVERY NUMBER IN README.md.
## It loads aic_mrgsolve_model.R with mrgsolve and runs it; nothing here is
## transcribed from the literature or from a second implementation.
##
##   source("aic_sim.R")
##   mod <- aic_model()                 # typical (ETA-free) patient
##   out <- sim_scenario(mod, "DOX480")
##   res <- run_all(n = 800)            # all eleven analyses (~3 min)
##
## Two mrgsolve facts this driver is built around, both of which v1 got wrong:
##   1. mread()'s second positional argument is the PROJECT DIRECTORY. The file
##      must be given as `file =`.
##   2. mrgsolve draws ETAs from $OMEGA for EVERY ID, so a "typical patient"
##      run needs zero_re(). Virtual populations are therefore built explicitly
##      as an idata set of individual parameters, which also makes the SAME
##      population reusable across treatment arms.
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

AIC_DIR <- local({
  if (file.exists("aic_mrgsolve_model.R")) return(normalizePath("."))
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  d <- if (length(f)) dirname(f[1]) else "."
  if (file.exists(file.path(d, "aic_mrgsolve_model.R"))) normalizePath(d)
  else normalizePath(".")
})
AIC_MODEL_FILE <- "aic_mrgsolve_model.R"

BSA <- 1.8
WT  <- 70

## ---------------------------------------------------------------------------
## model loading
## ---------------------------------------------------------------------------
aic_model <- function(typical = TRUE, dir = AIC_DIR) {
  m <- mread(model = "aic", project = dir, file = AIC_MODEL_FILE, quiet = TRUE)
  if (typical) m <- zero_re(m)
  m
}

## Peak-tracking states (CHF has t1/2 = 0.03 d) need a fine grid while drug is
## on board; the disease states only need daily output.
fine_grid <- function(tend = 730, tdrug = 200, dt = 0.002) {
  c(tgrid(0, tend, 1), tgrid(0, min(tdrug, tend), dt))
}

## ---------------------------------------------------------------------------
## dosing regimen builders
## Compartment numbering follows $CMT: 1 = A1 (free doxorubicin),
## 4 = ALIP (liposomal), 10 = ADEX (dexrazoxane), 12 = TR1 (trastuzumab).
## ---------------------------------------------------------------------------
dox_ev <- function(dose_mg_m2, ncyc, interval, tinf = 0, lipo = FALSE,
                   start = 0, bsa = BSA) {
  ev(amt = dose_mg_m2 * bsa, cmt = if (lipo) 4 else 1,
     time = start, ii = interval, addl = ncyc - 1,
     rate = if (tinf > 0) dose_mg_m2 * bsa / tinf else 0)
}

## Dexrazoxane 10:1, given 30 min BEFORE each anthracycline dose. The timing
## matters: the Top2b knockdown has to be in place before the nuclear peak.
dex_ev <- function(dox_mg_m2, ncyc, interval, ratio = 10, start = 0,
                   bsa = BSA) {
  ev(amt = ratio * dox_mg_m2 * bsa, cmt = 10,
     time = max(0, start - 0.02), ii = interval, addl = ncyc - 1)
}

tras_ev <- function(start, weeks = 52, wt = WT) {
  c(ev(amt = 8 * wt, cmt = 12, time = start),
    ev(amt = 6 * wt, cmt = 12, time = start + 21,
       ii = 21, addl = floor(weeks / 3) - 2))
}

## ---------------------------------------------------------------------------
## fourteen scenarios
## ---------------------------------------------------------------------------
SCENARIOS <- list(
  DOX240 = list(
    label = "doxorubicin 60 mg/m2 q3w x4 (240 mg/m2)",
    ev = dox_ev(60, 4, 21), par = list()),
  DOX360 = list(
    label = "doxorubicin 60 mg/m2 q3w x6 (360 mg/m2)",
    ev = dox_ev(60, 6, 21), par = list()),
  DOX480 = list(
    label = "doxorubicin 60 mg/m2 q3w x8 (480 mg/m2) - reference",
    ev = dox_ev(60, 8, 21), par = list()),
  DOX480_INF72 = list(
    label = "480 mg/m2 as 72-h continuous infusions (same AUC, no peaks)",
    ev = dox_ev(60, 8, 21, tinf = 3), par = list()),
  DOX480_WEEKLY = list(
    label = "480 mg/m2 as 20 mg/m2 weekly x24",
    ev = dox_ev(20, 24, 7), par = list()),
  DOX480_PLD = list(
    label = "pegylated liposomal doxorubicin 40 mg/m2 q4w x12 (480 mg/m2)",
    ev = dox_ev(40, 12, 28, lipo = TRUE), par = list()),
  DOX480_DEX = list(
    label = "480 mg/m2 + dexrazoxane 10:1",
    ev = c(dox_ev(60, 8, 21), dex_ev(60, 8, 21)), par = list()),
  DOX480_STA = list(
    label = "480 mg/m2 + atorvastatin 40 mg from day 0 (upstream)",
    ev = dox_ev(60, 8, 21), par = list(TGT_STA = 0.75, TON_STA = 0)),
  DOX480_STA_LATE = list(
    label = "480 mg/m2 + atorvastatin started day 170 (after chemotherapy)",
    ev = dox_ev(60, 8, 21), par = list(TGT_STA = 0.75, TON_STA = 170)),
  DOX480_ACEBB = list(
    label = "480 mg/m2 + enalapril 20 mg + carvedilol 25 mg bid from day 0",
    ev = dox_ev(60, 8, 21),
    par = list(TGT_ACE = 0.8, TON_ACE = 0, TGT_BB = 0.8, TON_BB = 0)),
  DOX480_ALL = list(
    label = "480 mg/m2 + dexrazoxane + statin + ACEi/BB (full stack)",
    ev = c(dox_ev(60, 8, 21), dex_ev(60, 8, 21)),
    par = list(TGT_STA = 0.75, TON_STA = 0, TGT_ACE = 0.8, TON_ACE = 0,
               TGT_BB = 0.8, TON_BB = 0)),
  DOX240_TSEQ = list(
    label = "240 mg/m2 then trastuzumab 1 year (sequential, day 84)",
    ev = c(dox_ev(60, 4, 21), tras_ev(84)), par = list()),
  DOX240_TCONC = list(
    label = "240 mg/m2 with CONCURRENT trastuzumab 1 year",
    ev = c(dox_ev(60, 4, 21), tras_ev(0)), par = list()),
  TRAS_ALONE = list(
    label = "trastuzumab 1 year, no anthracycline",
    ev = tras_ev(0), par = list())
)

## ---------------------------------------------------------------------------
## simulation helpers
## ---------------------------------------------------------------------------
## Index (typical) patient. `fine = TRUE` adds the sub-hour grid needed for
## peak-tracking states.
sim_scenario <- function(mod, name, tend = 730, fine = FALSE, par = NULL) {
  sc <- SCENARIOS[[name]]
  m <- zero_re(mod)
  if (length(sc$par)) m <- param(m, sc$par)
  if (length(par))    m <- param(m, par)
  tg <- if (fine) fine_grid(tend) else tgrid(0, tend, 1)
  m %>% ev(sc$ev) %>% mrgsim(tgrid = tg) %>% as.data.frame() %>%
    mutate(scenario = name)
}

## Virtual population. The ETAs of $OMEGA are realised ONCE as explicit
## individual parameters so that every arm sees the same subjects.
vpop <- function(n = 800, seed = 20260728, risk = c("standard", "high")) {
  risk <- match.arg(risk)
  set.seed(seed)
  p <- data.frame(
    ID     = seq_len(n),
    KDROS  = 4.8e-4 * exp(rnorm(n, 0, 0.55)),
    TOXN50 = 2.50   * exp(rnorm(n, 0, 0.30)),
    KPIN   = 3.0    * exp(rnorm(n, 0, 0.35)),
    KPINF  = 600    * exp(rnorm(n, 0, 0.30)),
    KFIN   = 1.0e-3 * exp(rnorm(n, 0, 0.40)),
    KFIBIN = 8.0e-3 * exp(rnorm(n, 0, 0.40)),
    EF0    = pmin(72, pmax(52, 62 + rnorm(n, 0, 4))),
    CL     = 1296   * exp(rnorm(n, 0, 0.28)))
  if (risk == "high") {     # age >=70 + hypertension + prior mediastinal RT
    p$KDROS  <- p$KDROS  * 1.9
    p$KFIN   <- p$KFIN   * 1.5
    p$KFIBIN <- p$KFIBIN * 1.6
    p$EF0    <- pmin(72, pmax(45, p$EF0 - 4))
    p$KREG   <- 2.0e-5 * 0.4
  }
  p
}

sim_pop <- function(mod, events, pop = vpop(), tend = 730, par = NULL) {
  m <- zero_re(mod)
  if (length(par)) m <- param(m, par)
  m %>% ev(events) %>% idata_set(pop) %>%
    mrgsim(tgrid = tgrid(0, tend, 1)) %>% as.data.frame()
}

sim_pop_scenario <- function(mod, name, pop = vpop(), tend = 730) {
  sc <- SCENARIOS[[name]]
  sim_pop(mod, sc$ev, pop = pop, tend = tend, par = sc$par)
}

## CTRCD per ASE/ESC: LVEF fall >= 10 points AND absolute LVEF < 50%.
ctrcd <- function(d, upto = Inf) {
  d %>% filter(time <= upto) %>% group_by(ID) %>%
    summarise(EFbase = first(LVEF), nadir = min(LVEF),
              CTRCD = any(LVEF < 50 & (first(LVEF) - LVEF) >= 10),
              HF = any(LVEF < 40),
              GLS_drop15 = any((first(GLS) - GLS) / first(GLS) >= 0.15),
              TNI_pos = any(CTNI > 40 & time < 170),
              .groups = "drop")
}

## ---------------------------------------------------------------------------
## RESULT 0 — index-patient table
## ---------------------------------------------------------------------------
index_table <- function(mod, which = names(SCENARIOS)) {
  bind_rows(lapply(which, function(k) {
    o <- sim_scenario(mod, k, fine = TRUE)
    at <- function(d) o$LVEF[which.min(abs(o$time - d))]
    data.frame(scenario = k, EF0 = o$LVEF[1], EF6m = at(182), EF12m = at(365),
               EF24m = at(730), nadir = min(o$LVEF),
               GLS12m = o$GLS[which.min(abs(o$time - 365))],
               TNIpeak = max(o$CTNI),
               BNP12m = o$NTBNP[which.min(abs(o$time - 365))],
               MYO24m = o$MYOCYTES[which.min(abs(o$time - 730))],
               FUNC12m = o$FUNCDEF[which.min(abs(o$time - 365))],
               FIB24m = o$FIBROSIS[which.min(abs(o$time - 730))])
  }))
}

## ---------------------------------------------------------------------------
## RESULT 1 — dose-incidence curve (is there a threshold?)
## ---------------------------------------------------------------------------
dose_response <- function(mod, n = 800, tend = 730) {
  pop <- vpop(n)
  bind_rows(lapply(c(2, 4, 5, 6, 7, 8, 10), function(ncyc) {
    out <- sim_pop(mod, dox_ev(60, ncyc, 21), pop = pop, tend = tend)
    dEF <- out %>% group_by(ID) %>%
      summarise(d = first(LVEF) - LVEF[which.min(abs(time - 365))],
                .groups = "drop")
    ctrcd(out) %>% summarise(cum_dose = 60 * ncyc, cycles = ncyc,
                             CTRCD_pct = 100 * mean(CTRCD),
                             HF_pct = 100 * mean(HF),
                             dEF12m = mean(dEF$d),
                             mean_nadir = mean(nadir))
  }))
}

## ---------------------------------------------------------------------------
## RESULT 2 — cumulative dose is not the exposure metric
## ---------------------------------------------------------------------------
compare_schedules <- function(mod, n = 800, tend = 730) {
  pop <- vpop(n)
  bind_rows(lapply(c("DOX480", "DOX480_WEEKLY", "DOX480_INF72", "DOX480_PLD",
                     "DOX480_DEX"), function(k) {
    out <- sim_pop_scenario(mod, k, pop = pop, tend = tend)
    idx <- sim_scenario(mod, k, tend = tend, fine = TRUE)
    ctrcd(out) %>%
      summarise(scenario = k, CTRCD_pct = 100 * mean(CTRCD),
                HF_pct = 100 * mean(HF)) %>%
      mutate(peak_nuclear = max(idx$CHF), peak_P53 = max(idx$P53),
             peak_CH = max(idx$CH), AUC_CH = max(idx$AUCH),
             MYO24m = idx$MYOCYTES[which.min(abs(idx$time - 730))],
             EF12m = idx$LVEF[which.min(abs(idx$time - 365))])
  }))
}

## ---------------------------------------------------------------------------
## RESULT 3 — how big is the mask?
## ---------------------------------------------------------------------------
decompose_mask <- function(mod, name = "DOX480") {
  o <- sim_scenario(mod, name)
  o %>% filter(time %in% c(0, 60, 120, 170, 240, 365, 540, 730)) %>%
    distinct(time, .keep_all = TRUE) %>%
    transmute(day = time, LVEF, MYOCYTES, FUNCDEF, FIBROSIS, MASK,
              mask_points = LVEF - LVEF_NOMASK,
              reversible_points = LVEF_IRREV - LVEF)
}

## day on which LVEF has fallen 5 points, and the state at that moment
lag_point <- function(mod, name = "DOX480") {
  o <- sim_scenario(mod, name)
  i <- which(o$LVEF[1] - o$LVEF >= 5)[1]
  data.frame(day = o$time[i], myocyte_loss_pct = 100 * (1 - o$MYOCYTES[i]),
             GLS_drop_pct = 100 * (o$GLS[1] - o$GLS[i]) / o$GLS[1])
}

## ---------------------------------------------------------------------------
## RESULT 4 — biomarker lead times
## ---------------------------------------------------------------------------
lead_times <- function(mod, name = "DOX480", n = 600) {
  out <- sim_pop_scenario(mod, name, pop = vpop(n))
  first_day <- function(d, col) {
    d %>% group_by(ID) %>%
      summarise(day = if (any(.data[[col]])) min(time[.data[[col]]]) else NA_real_,
                .groups = "drop")
  }
  f <- out %>% group_by(ID) %>%
    mutate(tni = CTNI > 14,
           gls = (first(GLS) - GLS) / first(GLS) >= 0.15,
           ef  = LVEF < 50 & (first(LVEF) - LVEF) >= 10) %>% ungroup()
  tni <- first_day(f, "tni"); gls <- first_day(f, "gls"); ef <- first_day(f, "ef")
  fl <- ctrcd(out)
  list(
    reach = data.frame(
      marker = c("hs-cTnI > 14 ng/L", "GLS relative fall > 15%", "CTRCD (LVEF)"),
      reached_pct = 100 * c(mean(!is.na(tni$day)), mean(!is.na(gls$day)),
                            mean(!is.na(ef$day))),
      median_day = c(median(tni$day, na.rm = TRUE), median(gls$day, na.rm = TRUE),
                     median(ef$day, na.rm = TRUE))),
    gls_lead = median((ef$day - gls$day)[!is.na(ef$day) & !is.na(gls$day)]),
    tni_lead = median((ef$day - tni$day)[!is.na(ef$day) & !is.na(tni$day)]),
    tni_npv = fl %>% group_by(TNI_pos) %>%
      summarise(CTRCD_pct = 100 * mean(CTRCD), n = n(), .groups = "drop"))
}

## ---------------------------------------------------------------------------
## RESULT 5/6 — dexrazoxane mechanism and dose-sparing equivalence
## ---------------------------------------------------------------------------
dex_sparing <- function(mod, tend = 730) {
  ref <- sim_scenario(mod, "DOX240", tend = tend)
  target <- ref$LVEF[which.min(abs(ref$time - 365))]
  m <- zero_re(mod)
  res <- bind_rows(lapply(4:14, function(ncyc) {
    out <- m %>% ev(c(dox_ev(60, ncyc, 21), dex_ev(60, ncyc, 21))) %>%
      mrgsim(tgrid = tgrid(0, tend, 1)) %>% as.data.frame()
    data.frame(cum_dose = 60 * ncyc,
               LVEF_12m = out$LVEF[which.min(abs(out$time - 365))])
  }))
  list(unprotected_240_LVEF12m = target, protected = res,
       iso_effective_dose = res$cum_dose[which(res$LVEF_12m <= target)[1]])
}

## ---------------------------------------------------------------------------
## RESULT 7 — upstream versus downstream protection
## ---------------------------------------------------------------------------
upstream_vs_downstream <- function(mod, n = 600) {
  pop <- vpop(n)
  combos <- list(
    `no protection`            = list(),
    `statin during chemo`      = list(TGT_STA = 0.75, TON_STA = 0),
    `statin after chemo`       = list(TGT_STA = 0.75, TON_STA = 170),
    `ACEi+BB during chemo`     = list(TGT_ACE = 0.8, TON_ACE = 0,
                                      TGT_BB = 0.8, TON_BB = 0),
    `ACEi+BB after chemo`      = list(TGT_ACE = 0.8, TON_ACE = 170,
                                      TGT_BB = 0.8, TON_BB = 170),
    `ARNI after chemo`         = list(TGT_ARNI = 0.9, TON_ARNI = 170),
    `SGLT2i during chemo`      = list(TGT_SGLT = 0.7, TON_SGLT = 0))
  bind_rows(lapply(names(combos), function(nm) {
    out <- sim_pop(mod, dox_ev(60, 8, 21), pop = pop, par = combos[[nm]])
    ef <- out %>% group_by(ID) %>%
      summarise(ef12 = LVEF[which.min(abs(time - 365))],
                ef24 = LVEF[which.min(abs(time - 730))], .groups = "drop")
    ctrcd(out) %>% summarise(strategy = nm, CTRCD_pct = 100 * mean(CTRCD),
                             EF12m = mean(ef$ef12), EF24m = mean(ef$ef24))
  }))
}

## ---------------------------------------------------------------------------
## RESULT 9 — anthracycline x trastuzumab: additive or synergistic?
## ---------------------------------------------------------------------------
trastuzumab_interaction <- function(mod, n = 600) {
  pop <- vpop(n)
  get <- function(k) {
    out <- sim_pop_scenario(mod, k, pop = pop)
    s <- out %>% group_by(ID) %>%
      summarise(maxfall = first(LVEF) - min(LVEF[time <= 456]),
                regain = last(LVEF) - min(LVEF[time <= 456]),
                myo24 = last(MYOCYTES), .groups = "drop")
    fl <- ctrcd(out)
    data.frame(scenario = k, CTRCD_pct = 100 * mean(fl$CTRCD),
               HF_pct = 100 * mean(fl$HF), maxfall = mean(s$maxfall),
               regain = mean(s$regain), myo24 = mean(s$myo24))
  }
  res <- bind_rows(lapply(c("DOX240", "TRAS_ALONE", "DOX240_TSEQ",
                            "DOX240_TCONC"), get))
  additive <- res$maxfall[1] + res$maxfall[2]
  res %>% mutate(additive_prediction = additive, excess = maxfall - additive)
}

## ---------------------------------------------------------------------------
## RESULT 10 — the reversibility window (a fibrosis clock)
## ---------------------------------------------------------------------------
reversibility_window <- function(mod, n = 500,
                                 starts = c(60, 90, 120, 180, 270, 365, 540)) {
  pop <- vpop(n)
  base <- sim_pop_scenario(mod, "DOX480", pop = pop)
  had <- ctrcd(base, upto = 365) %>% filter(CTRCD) %>% pull(ID)
  bind_rows(lapply(starts, function(t0) {
    out <- sim_pop(mod, dox_ev(60, 8, 21), pop = pop, tend = t0 + 365,
                   par = list(TGT_ACE = 0.8, TON_ACE = t0,
                              TGT_BB = 0.8, TON_BB = t0))
    out %>% filter(ID %in% had) %>% group_by(ID) %>%
      summarise(EF_base = first(LVEF),
                EF_start = LVEF[which.min(abs(time - t0))],
                EF_end = last(LVEF),
                FIB_start = FIBROSIS[which.min(abs(time - t0))],
                .groups = "drop") %>%
      summarise(start_day = t0, n = n(), EF_start = mean(EF_start),
                EF_12mo_later = mean(EF_end),
                recovered_pct = 100 * mean(EF_end >= 50 |
                                             (EF_base - EF_end) < 5),
                FIB_at_start = mean(FIB_start))
  }))
}

## ---------------------------------------------------------------------------
## RESULT 11 — CBR1/AKR1C3 metaboliser status
## ---------------------------------------------------------------------------
metaboliser_status <- function(mod, n = 500) {
  pop <- vpop(n)
  bind_rows(lapply(c(0.12, 0.18, 0.25, 0.34, 0.45), function(fm) {
    idx <- sim_scenario(mod, "DOX480", fine = TRUE, par = list(FM = fm))
    out <- sim_pop(mod, dox_ev(60, 8, 21), pop = pop, par = list(FM = fm))
    ctrcd(out) %>% summarise(FM = fm, CTRCD_pct = 100 * mean(CTRCD),
                             mean_nadir = mean(nadir)) %>%
      mutate(peak_CHM = max(idx$CHM), peak_ROS = max(idx$ROS),
             EF12m_index = idx$LVEF[which.min(abs(idx$time - 365))])
  }))
}

## ---------------------------------------------------------------------------
## virtual-population incidence table across all scenarios
## ---------------------------------------------------------------------------
vpop_incidence <- function(mod, n = 800) {
  pop <- vpop(n)
  ref <- NA_real_
  bind_rows(lapply(names(SCENARIOS), function(k) {
    out <- sim_pop_scenario(mod, k, pop = pop)
    dEF <- out %>% group_by(ID) %>%
      summarise(d = first(LVEF) - LVEF[which.min(abs(time - 365))],
                myo24 = last(MYOCYTES), .groups = "drop")
    r <- ctrcd(out) %>%
      summarise(scenario = k, label = SCENARIOS[[k]]$label,
                CTRCD_pct = 100 * mean(CTRCD), HF_pct = 100 * mean(HF),
                GLS15_pct = 100 * mean(GLS_drop15), mean_nadir = mean(nadir)) %>%
      mutate(dEF12m = mean(dEF$d), myo24m = mean(dEF$myo24))
    if (k == "DOX480") ref <<- r$CTRCD_pct
    r
  })) %>% mutate(RR_vs_DOX480 = CTRCD_pct / ref)
}

## ---------------------------------------------------------------------------
## high-risk phenotype (age >= 70 + hypertension + prior mediastinal RT)
## ---------------------------------------------------------------------------
high_risk_table <- function(mod, n = 700) {
  arms <- list(DOX240 = dox_ev(60, 4, 21),
               DOX480 = dox_ev(60, 8, 21),
               DOX240_DEX = c(dox_ev(60, 4, 21), dex_ev(60, 4, 21)))
  bind_rows(lapply(c("standard", "high"), function(r) {
    pop <- vpop(n, risk = r)
    bind_rows(lapply(names(arms), function(k) {
      out <- sim_pop(mod, arms[[k]], pop = pop)
      ef <- out %>% group_by(ID) %>%
        summarise(ef12 = LVEF[which.min(abs(time - 365))], .groups = "drop")
      ctrcd(out) %>% summarise(risk = r, arm = k,
                               CTRCD_pct = 100 * mean(CTRCD),
                               HF_pct = 100 * mean(HF)) %>%
        mutate(EF12m = mean(ef$ef12))
    }))
  }))
}

## ---------------------------------------------------------------------------
## run everything
## ---------------------------------------------------------------------------
run_all <- function(mod = aic_model(), n = 800) {
  list(index                  = index_table(mod),
       dose_response          = dose_response(mod, n),
       schedules              = compare_schedules(mod, n),
       mask                   = decompose_mask(mod),
       lag_point              = lag_point(mod),
       lead_times             = lead_times(mod, n = min(n, 600)),
       dexrazoxane_sparing    = dex_sparing(mod),
       upstream_vs_downstream = upstream_vs_downstream(mod, min(n, 600)),
       trastuzumab            = trastuzumab_interaction(mod, min(n, 600)),
       reversibility_window   = reversibility_window(mod, min(n, 500)),
       metaboliser            = metaboliser_status(mod, min(n, 500)),
       population             = vpop_incidence(mod, n),
       high_risk              = high_risk_table(mod, min(n, 700)))
}

if (sys.nframe() == 0 && !interactive()) {
  mod <- aic_model()
  res <- run_all(mod, n = 800)
  for (nm in names(res)) {
    cat("\n", strrep("=", 78), "\n", nm, "\n", strrep("=", 78), "\n", sep = "")
    print(res[[nm]])
  }
}
