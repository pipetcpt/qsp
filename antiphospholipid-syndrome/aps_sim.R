################################################################################
# aps_sim.R — scenarios and analyses for the APS QSP model (v2, 2026-12-12)
#
# This file is the SINGLE SOURCE of every number quoted in README.md and in
# aps_validation_report.md.  The Shiny app sources it too, so the dashboard and
# the documentation can never drift apart.
#
#   source("aps_sim.R")        # loads the model and defines the API below
#   aps_run_all()              # prints every analysis (what the README quotes)
#
# API
#   aps_model()                       compiled mrgsolve model
#   aps_regimen(name)                 dosing events for a named regimen
#   aps_sim(regimen, days, ...)       simulate one arm, returns a data frame
#   aps_rates(regimen, years)         event rates per 100 patient-years
#   aps_scenarios()                   the 13 thrombotic treatment arms
#   aps_obstetric()                   obstetric arms, live-birth rates
#   aps_caps(trigger, therapy)        catastrophic APS runs
#   aps_run_all()                     analyses 1-12, printed
################################################################################

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

APS_DIR <- tryCatch({
  d <- dirname(normalizePath(sys.frame(1)$ofile %||% "."))
  if (is.na(d) || d == "") "." else d
}, error = function(e) ".")
`%||%` <- function(a, b) if (is.null(a)) b else a

.aps_mod <- NULL

#' Compile (once) and return the APS model
aps_model <- function(project = NULL) {
  if (!is.null(.aps_mod)) return(.aps_mod)
  proj <- project %||% (if (file.exists("aps_mrgsolve_model.R")) "." else APS_DIR)
  m <- mread(model = "aps", file = "aps_mrgsolve_model.R", project = proj,
             quiet = TRUE)
  .aps_mod <<- m
  m
}

# ─────────────────────────────────────────────────────────────────────────────
# Dosing regimens.  Doses are real events into real compartments; v1 switched
# drugs "on" with a parameter and never dosed rituximab or eculizumab at all.
# ─────────────────────────────────────────────────────────────────────────────
WARF_DOSE_STD  <- 5.0    # mg/day -> INR ~2.5
WARF_DOSE_HIGH <- 7.5    # mg/day -> INR ~3.5

.ev_daily <- function(amt, cmt, days, ii = 1) ev(amt = amt, cmt = cmt, ii = ii,
                                                 addl = ceiling(days/ii) - 1)

aps_regimen <- function(name, days = 730, weight = 70) {
  warf  <- function(d = WARF_DOSE_STD) .ev_daily(d, "WARF_GUT", days)
  asa   <- .ev_daily(100, "ASA_CEN", days)
  hcq   <- .ev_daily(400, "HCQ_GUT", days)
  riva  <- .ev_daily(20, "RIVA_GUT", days)
  rivab <- .ev_daily(10, "RIVA_GUT", days, ii = 0.5)
  lmwh_t<- .ev_daily(weight * 1.0, "LMWH_SC", days, ii = 0.5)
  lmwh_p<- .ev_daily(40, "LMWH_SC", days)
  siro  <- .ev_daily(2, "SIRO_GUT", days)
  rtx   <- ev(amt = 1000, cmt = "RTX_CEN", ii = 14, addl = 1)        # 1 g x2
  rtx_r <- ev(amt = 1000, cmt = "RTX_CEN", time = 182, ii = 14, addl = 1)
  switch(name,
    "untreated"        = ev(amt = 0, cmt = "WARF_GUT"),
    "warfarin"         = warf(),
    "warfarin_high"    = warf(WARF_DOSE_HIGH),
    "warfarin_asa"     = c(warf(), asa),
    "rivaroxaban"      = riva,
    "rivaroxaban_bid"  = rivab,
    "lmwh_therapeutic" = lmwh_t,
    "aspirin"          = asa,
    "hcq_asa"          = c(hcq, asa),
    "warfarin_hcq"     = c(warf(), hcq),
    "rituximab_warf"   = c(warf(), rtx, rtx_r),
    "sirolimus_warf"   = c(warf(), siro),
    "lmwh_prophylactic"= lmwh_p,
    stop("unknown regimen: ", name))
}

APS_SCENARIO_LABEL <- c(
  untreated         = "1 Untreated (triple positive, after first VTE)",
  warfarin          = "2 Warfarin, INR 2-3 (5 mg/day)",
  warfarin_high     = "3 Warfarin, high intensity (7.5 mg/day)",
  warfarin_asa      = "4 Warfarin + aspirin 100 mg",
  rivaroxaban       = "5 Rivaroxaban 20 mg once daily",
  rivaroxaban_bid   = "6 Rivaroxaban 10 mg twice daily (same daily dose)",
  lmwh_therapeutic  = "7 Enoxaparin 1 mg/kg twice daily",
  aspirin           = "8 Aspirin 100 mg alone",
  hcq_asa           = "9 Hydroxychloroquine 400 mg + aspirin",
  warfarin_hcq      = "10 Warfarin + hydroxychloroquine",
  rituximab_warf    = "11 Rituximab 1 g x2 (q6 months) + warfarin",
  sirolimus_warf    = "12 Sirolimus 2 mg + warfarin (APS nephropathy)",
  lmwh_prophylactic = "13 Enoxaparin 40 mg once daily (prophylactic)")

# ─────────────────────────────────────────────────────────────────────────────
# Simulation
# ─────────────────────────────────────────────────────────────────────────────
aps_sim <- function(regimen = "untreated", days = 730, delta = 0.25,
                    params = list(), mod = aps_model(), events = NULL) {
  m <- if (length(params)) param(mod, params) else mod
  e <- if (!is.null(events)) events else aps_regimen(regimen, days = days)
  out <- mrgsim(m, events = e, end = days, delta = delta, obsaug = TRUE,
                recsort = 3)
  d <- as.data.frame(out)
  d$regimen <- regimen
  d
}

#' Event rates per 100 patient-years for one arm
aps_rates <- function(regimen = "untreated", years = 2, params = list(),
                      mod = aps_model(), events = NULL) {
  days <- years * 365
  d <- aps_sim(regimen, days = days, delta = 1, params = params, mod = mod,
               events = events)
  last <- d[nrow(d), ]
  data.frame(
    regimen   = regimen,
    label     = unname(APS_SCENARIO_LABEL[regimen] %||% regimen),
    venous    = 100 * last$HVEN  / years,
    arterial  = 100 * last$HART  / years,
    thrombosis= 100 * (last$HVEN + last$HART) / years,
    bleeding  = 100 * last$HBLEED / years,
    net_harm  = 100 * (last$HVEN + last$HART + last$HBLEED) / years,
    INR       = mean(tail(d$INR_meas, 180)),
    ETP_mean  = mean(tail(d$ETPrel, 180)),
    aPL       = last$APL,
    platelets = last$PLTCT,
    GFR       = last$GFR,
    stringsAsFactors = FALSE)
}

aps_scenarios <- function(years = 2, mod = aps_model()) {
  bind_rows(lapply(names(APS_SCENARIO_LABEL), aps_rates, years = years, mod = mod))
}

# ─────────────────────────────────────────────────────────────────────────────
# Obstetric APS: 280-day gestation, live birth = 1 - P(loss)
# ─────────────────────────────────────────────────────────────────────────────
APS_OB_LABEL <- c(
  none       = "No treatment",
  aspirin    = "Aspirin 100 mg alone",
  lmwh        = "Enoxaparin 40 mg alone",
  lmwh_asa   = "Enoxaparin 40 mg + aspirin (standard of care)",
  lmwh_asa_hcq = "Enoxaparin + aspirin + hydroxychloroquine",
  lmwh_asa_ecu = "Enoxaparin + aspirin + eculizumab (refractory)")

aps_obstetric_regimen <- function(name, days = 280, hcq_lead_in = 180) {
  asa <- .ev_daily(100, "ASA_CEN", days)
  lm  <- .ev_daily(40, "LMWH_SC", days)
  # HCQ is started before conception in practice; model it from day 0 with the
  # pre-pregnancy loading handled by a lead-in dose history
  hcq <- .ev_daily(400, "HCQ_GUT", days)
  ecu <- ev(amt = 900, cmt = "ECU_CEN", ii = 14, addl = ceiling(days/14) - 1)
  switch(name,
    none          = ev(amt = 0, cmt = "ASA_CEN"),
    aspirin       = asa,
    lmwh          = lm,
    lmwh_asa      = c(lm, asa),
    lmwh_asa_hcq  = c(lm, asa, hcq),
    lmwh_asa_ecu  = c(lm, asa, ecu),
    stop("unknown obstetric regimen: ", name))
}

aps_obstetric <- function(mod = aps_model(), days = 280, hcq_preload = TRUE) {
  res <- lapply(names(APS_OB_LABEL), function(nm) {
    p <- list(preg = 1)
    e <- aps_obstetric_regimen(nm, days = days)
    # a woman on HCQ has been taking it for months before conception: start the
    # pregnancy run from the HCQ steady state instead of from zero
    m <- mod
    if (grepl("hcq", nm) && hcq_preload) {
      pre <- aps_sim("hcq_asa", days = 180, delta = 180, params = p, mod = mod)
      init_vals <- as.list(pre[nrow(pre), names(init(mod))])
      m <- update(mod, init = init_vals)
    }
    d <- aps_sim(nm, days = days, delta = 1, params = p, mod = m, events = e)
    last <- d[nrow(d), ]
    data.frame(regimen = nm, label = unname(APS_OB_LABEL[nm]),
               live_birth = 100 * (1 - last$P_loss),
               placenta_term = last$PLAC,
               placenta_min = min(d$PLAC),
               C5a_mean = mean(d$C5A),
               stringsAsFactors = FALSE)
  })
  bind_rows(res)
}

# ─────────────────────────────────────────────────────────────────────────────
# Catastrophic APS: the C5a <-> neutrophil loop loses stability when its gain
# g = a2_c5a * (b2_net + trigger) reaches 1.
# ─────────────────────────────────────────────────────────────────────────────
#' Smallest sustained trigger that flips the C5a-NET-microthrombosis loop into
#' the catastrophic state (found by bisection on a 14-day infection)
aps_caps_critical <- function(mod = aps_model(), lo = 0, hi = 2, tol = 0.005) {
  flips <- function(tr) max(aps_caps(tr, "none", days = 45, mod = mod)$MICROTHR) > 3
  if (!flips(hi)) return(NA_real_)
  while (hi - lo > tol) {
    mid <- (lo + hi) / 2
    if (flips(mid)) hi <- mid else lo <- mid
  }
  (lo + hi) / 2
}

#' One catastrophic APS run.
#'   trigger  size of the infectious hit added to the C5a -> NET gain
#'   therapy  none | anticoag | triple (anticoagulation + steroids + plasma
#'            exchange) | triple_ecu (triple therapy plus eculizumab)
#' The trigger lasts 14 days; therapy starts on day 2, as in the registry.
aps_caps <- function(trigger = 0.6, therapy = "none", days = 45,
                     trigger_days = 14, therapy_start = 2, mod = aps_model()) {
  # every arm carries the same event times (zero amounts where a drug is not
  # given) so that arms are compared on an identical solver grid
  amt_hep <- if (therapy %in% c("anticoag", "ac_steroid", "triple", "triple_ecu")) 70 else 0
  amt_ecu <- if (therapy == "triple_ecu") 900 else 0
  ev_list <- c(ev(amt = amt_hep, cmt = "LMWH_SC", time = therapy_start, ii = 0.5,
                  addl = 2 * (days - therapy_start) - 1),
               ev(amt = amt_ecu, cmt = "ECU_CEN", time = therapy_start, ii = 7,
                  addl = max(0, ceiling((days - therapy_start)/7) - 1)))
  # time-varying parameters are passed as a data set: trigger on for
  # trigger_days, steroids and plasma exchange from day 2 to day 7
  grid <- data.frame(time = seq(0, days, by = 0.25))
  grid$trig_net <- ifelse(grid$time <= trigger_days, trigger, 0)
  grid$ster_eff <- 0
  grid$kpex <- 0
  if (therapy %in% c("ac_steroid", "triple", "triple_ecu")) {
    grid$ster_eff <- ifelse(grid$time >= therapy_start, 0.45, 0)   # pulse steroids
  }
  if (therapy %in% c("triple", "triple_ecu")) {
    grid$kpex <- ifelse(grid$time >= therapy_start &
                        grid$time <= therapy_start + 5, 0.35, 0)   # 5 days of PEX
  }
  grid$ID <- 1; grid$evid <- 0; grid$cmt <- 0; grid$amt <- 0
  ev_df <- as.data.frame(ev_list)
  ev_df$ID <- 1
  for (cl in setdiff(names(grid), names(ev_df))) ev_df[[cl]] <- NA
  ev_df <- ev_df[, names(grid)]
  dat <- rbind(ev_df, grid)
  dat <- dat[order(dat$time, -dat$evid), ]
  # carry the parameter columns onto the dosing rows
  for (cl in c("trig_net", "ster_eff", "kpex"))
    dat[[cl]] <- zoo_fill(dat[[cl]])
  out <- mrgsim_d(mod, dat, end = days, delta = 0.1, obsaug = TRUE,
                  recsort = 3, carry_out = "trig_net")
  d <- as.data.frame(out)
  d$therapy <- therapy
  d$trigger <- trigger
  d
}

zoo_fill <- function(x) {
  for (i in seq_along(x)) if (is.na(x[i])) x[i] <- if (i == 1) 0 else x[i - 1]
  x
}

aps_caps_summary <- function(triggers = c(0, 0.3, 0.45, 0.6, 1.2),
                             therapies = c("none", "anticoag", "ac_steroid",
                                           "triple", "triple_ecu"),
                             therapy_start = 10, mod = aps_model()) {
  bind_rows(lapply(triggers, function(tr) bind_rows(lapply(therapies, function(th) {
    d <- aps_caps(tr, th, therapy_start = therapy_start, mod = mod)
    data.frame(trigger = tr, therapy = th, therapy_start = therapy_start,
               C5a_max = max(d$C5A), NET_max = max(d$NETS),
               microthr_max = max(d$MICROTHR), cytokine_max = max(d$INFLAM),
               platelet_nadir = min(d$PLTCT), AKI_max = max(d$AKI),
               eGFR_min = min(d$eGFR), eGFR_d45 = d$eGFR[nrow(d)],
               mortality = 100 * d$P_caps_death[nrow(d)],
               resolved = max(tail(d$MICROTHR, 40)) < 2,
               stringsAsFactors = FALSE)
  }))))
}

#' How late can triple therapy be started?  The switch latches, so the answer
#' is a steep function of delay rather than a yes/no.
aps_caps_delay <- function(trigger = 0.6, delays = c(1, 4, 6, 7, 8, 10, 14),
                           mod = aps_model()) {
  bind_rows(lapply(delays, function(dl) {
    d <- aps_caps(trigger, "triple", days = 45, therapy_start = dl, mod = mod)
    data.frame(therapy_start_day = dl, microthr_max = max(d$MICROTHR),
               platelet_nadir = min(d$PLTCT), AKI_max = max(d$AKI),
               mortality = 100 * d$P_caps_death[nrow(d)],
               resolved = max(tail(d$MICROTHR, 40)) < 2)
  }))
}

#' Hysteresis: does the storm stop when the infection is treated?
aps_caps_hysteresis <- function(trigger = 0.6, mod = aps_model()) {
  d <- aps_caps(trigger, "none", days = 60, trigger_days = 7, mod = mod)
  data.frame(trigger_withdrawn_day = 7,
             microthr_day7 = d$MICROTHR[which.min(abs(d$time - 7))],
             microthr_day30 = d$MICROTHR[which.min(abs(d$time - 30))],
             microthr_day60 = d$MICROTHR[nrow(d)],
             C5a_day60 = d$C5A[nrow(d)],
             self_sustaining = d$MICROTHR[nrow(d)] > 3)
}

# ─────────────────────────────────────────────────────────────────────────────
# Analyses
# ─────────────────────────────────────────────────────────────────────────────
aps_pk_table <- function(mod = aps_model()) {
  f <- function(e, days, delta = 0.01, from = NULL, p = list()) {
    d <- aps_sim("untreated", days = days, delta = delta, params = p, mod = mod,
                 events = e)
    if (!is.null(from)) d <- d[d$time > from, ]
    d
  }
  w <- f(.ev_daily(5, "WARF_GUT", 180), 180, 0.02, 170)
  l1 <- f(.ev_daily(40, "LMWH_SC", 21), 21, 0.01, 19)
  l2 <- f(.ev_daily(70, "LMWH_SC", 21, ii = 0.5), 21, 0.01, 19.5)
  r <- f(.ev_daily(20, "RIVA_GUT", 21), 21, 0.01, 19)
  h <- f(.ev_daily(400, "HCQ_GUT", 365), 365, 1)
  a <- f(.ev_daily(100, "ASA_CEN", 30), 30, 0.05)
  rt <- f(ev(amt = 1000, cmt = "RTX_CEN", ii = 14, addl = 1), 365, 1)
  ec <- f(c(ev(amt = 900, cmt = "ECU_CEN", ii = 7, addl = 3),
            ev(amt = 1200, cmt = "ECU_CEN", time = 28, ii = 14, addl = 10)), 180, 1)
  s <- f(.ev_daily(2, "SIRO_GUT", 365), 365, 1)
  data.frame(
    drug = c("Warfarin 5 mg/d", "Enoxaparin 40 mg SC/d", "Enoxaparin 1 mg/kg q12h",
             "Rivaroxaban 20 mg/d", "HCQ 400 mg/d", "Aspirin 100 mg/d",
             "Rituximab 1 g x2", "Eculizumab 900 q1w then 1200 q2w", "Sirolimus 2 mg/d"),
    model = c(sprintf("Css %.2f mg/L, INR %.2f", mean(w$Cwarf_o), mean(w$INR_meas)),
              sprintf("anti-Xa peak %.2f trough %.2f IU/mL", max(l1$Clmwh_o), min(l1$Clmwh_o)),
              sprintf("anti-Xa peak %.2f trough %.2f IU/mL", max(l2$Clmwh_o), min(l2$Clmwh_o)),
              sprintf("Cmax %.0f Ctrough %.0f ng/mL", max(r$Criva_o), min(r$Criva_o)),
              sprintf("blood %.0f ng/mL at 3 mo, %.0f at 12 mo", h$Chcq_o[91], h$Chcq_o[366]),
              sprintf("platelet COX-1 activity %.1f%%", 100 * a$COX1[nrow(a)]),
              sprintf("Cmax %.0f ug/mL, CD20 B cells %.0f%% at 1 mo, %.0f%% at 12 mo",
                      max(rt$Crtx_o), 100 * rt$BMEM[31], 100 * rt$BMEM[366]),
              sprintf("trough %.0f ug/mL, C5a %.0f%% of untreated", ec$Cecu_o[28],
                      100 * ec$C5A[29] / 2.525),
              sprintf("whole blood %.1f ng/mL, mTOR %.2f", s$Csiro_o[301], s$MTOR[301])),
    observed = c("plasma 1-3 mg/L; INR target 2-3 (LA inflates measured INR ~15%)",
                 "peak 0.2-0.4 IU/mL (prophylaxis)",
                 "peak 1.0-1.2, trough 0.5-0.6 IU/mL",
                 "Cmax 250-300, Ctrough 26-48 ng/mL (Kubitza)",
                 "whole blood 500-1500 ng/mL, steady state only after months",
                 "serum TXB2 suppressed >95%",
                 "Cmax ~400 ug/mL; B cells <1-10% by 1 month, return 6-12 months",
                 "trough >100 ug/mL gives complete C5 blockade",
                 "target trough 6-10 ng/mL (Canaud 2014)"),
    stringsAsFactors = FALSE)
}

#' Factor VII / prothrombin dissociation: why an early therapeutic INR is a lie
aps_bridging <- function(mod = aps_model()) {
  d <- aps_sim("warfarin", days = 21, delta = 0.05, mod = mod)
  first_at <- function(cond) if (any(cond)) d$time[which(cond)[1]] else NA_real_
  data.frame(
    inr_ge_2_true  = first_at(d$INR_true >= 2),
    inr_ge_2_meas  = first_at(d$INR_meas >= 2),
    fII_le_40pct   = first_at(d$FII <= 0.40),
    etp_at_inr2    = d$ETPrel[which(d$INR_meas >= 2)[1]],
    etp_steady     = mean(tail(d$ETPrel, 20)),
    gap_days       = first_at(d$FII <= 0.40) - first_at(d$INR_meas >= 2))
}

#' TRAPS vs RAPS: peak-sampled ETP versus the time-average of the hazard
aps_traps_raps <- function(mod = aps_model()) {
  arms <- c("warfarin", "rivaroxaban", "rivaroxaban_bid")
  bind_rows(lapply(arms, function(a) {
    d <- aps_sim(a, days = 60, delta = 0.01, mod = mod)
    d <- d[d$time > 50, ]
    # RAPS sampled ETP at the rivaroxaban peak (~2.5 h = 0.1 d after the dose)
    tpeak <- d$time[which.min(d$ETPrel)]
    r <- aps_rates(a, years = 2, mod = mod)
    data.frame(regimen = a, label = unname(APS_SCENARIO_LABEL[a]),
               ETP_peak_effect = min(d$ETPrel), ETP_trough_effect = max(d$ETPrel),
               ETP_timeavg = mean(d$ETPrel),
               ETP_venous = mean(d$ETPv_rel), ETP_arterial = mean(d$ETPa_rel),
               fluctuation = max(d$ETPrel) / min(d$ETPrel),
               thrombosis_per100py = r$thrombosis,
               stringsAsFactors = FALSE)
  }))
}

#' Head-to-head with the trials that counted events, on each trial's own
#' horizon, split into the venous and arterial beds.
aps_trial_table <- function(mod = aps_model()) {
  cum <- function(rate_per100, years) 100 * (1 - exp(-rate_per100/100 * years))
  rows <- list(
    list("TRAPS 2018 (569 d, triple positive)", "rivaroxaban", 1.559,
         "7/59 = 11.9%, all arterial (4 stroke, 3 MI)"),
    list("TRAPS 2018 (569 d, triple positive)", "warfarin", 1.559, "0/61"),
    list("Ordi-Ros 2019 (3 years)", "rivaroxaban", 3, "11.6% recurrence"),
    list("Ordi-Ros 2019 (3 years)", "warfarin", 3, "6.3% recurrence"),
    list("Crowther 2003 / WAPS 2005 (3 years)", "warfarin", 3,
         "3.4%/y and 5.5%/y on standard intensity"),
    list("Khamashta 1995 (off anticoagulation)", "untreated", 1,
         "0.19 events per patient-year"))
  bind_rows(lapply(rows, function(r) {
    x <- aps_rates(r[[2]], years = r[[3]], mod = mod)
    data.frame(trial = r[[1]], arm = r[[2]], years = r[[3]],
               venous_pct = cum(x$venous, r[[3]]),
               arterial_pct = cum(x$arterial, r[[3]]),
               total_pct = cum(x$thrombosis, r[[3]]),
               arterial_share = 100 * x$arterial / x$thrombosis,
               observed = r[[4]], stringsAsFactors = FALSE)
  }))
}

#' Warfarin intensity: thrombosis falls with a floor, bleeding rises without one
aps_intensity <- function(doses = c(2.5, 3.75, 5, 6.25, 7.5, 10), mod = aps_model()) {
  bind_rows(lapply(doses, function(dz) {
    e <- .ev_daily(dz, "WARF_GUT", 730)
    r <- aps_rates("warfarin", years = 2, mod = mod, events = e)
    r$dose <- dz
    r
  }))
}

#' Hydroxychloroquine takes months, because its own half-life is ~45 days
aps_hcq_onset <- function(mod = aps_model()) {
  d <- aps_sim("hcq_asa", days = 730, delta = 1, mod = mod)
  base <- aps_sim("untreated", days = 730, delta = 1, mod = mod)
  days <- c(30, 90, 180, 365, 730)
  at <- function(df, day, col) df[[col]][which.min(abs(df$time - day))]
  data.frame(month = c(1, 3, 6, 12, 24),
             hcq_ng_mL = sapply(days, at, df = d, col = "Chcq_o"),
             drive_pct_of_untreated = 100 * sapply(days, at, df = d, col = "Adrv") /
               sapply(days, at, df = base, col = "Adrv"),
             TF = sapply(days, at, df = d, col = "ECTF"),
             TF_untreated = sapply(days, at, df = base, col = "ECTF"))
}

#' RITAPS: rituximab empties the CD20 compartment but not the plasma-cell one
aps_rituximab <- function(mod = aps_model()) {
  d <- aps_sim("rituximab_warf", days = 365, delta = 1, mod = mod)
  idx <- function(day) which.min(abs(d$time - day))
  data.frame(month = c(1, 3, 6, 12),
             B_cells_pct = 100 * d$BMEM[sapply(c(30, 90, 180, 365), idx)],
             aPL_pct = 100 * d$APL[sapply(c(30, 90, 180, 365), idx)] / 80,
             platelets = d$PLTCT[sapply(c(30, 90, 180, 365), idx)],
             LLPC_pct = 100 * d$LLPC[sapply(c(30, 90, 180, 365), idx)])
}

#' APS nephropathy over 5 years, with and without sirolimus
aps_nephropathy <- function(mod = aps_model()) {
  arms <- c("warfarin", "sirolimus_warf")
  bind_rows(lapply(arms, function(a) {
    d <- aps_sim(a, days = 1825, delta = 5, mod = mod)
    data.frame(regimen = a, label = unname(APS_SCENARIO_LABEL[a]),
               mTOR = d$MTOR[nrow(d)], lesion = d$LESION[nrow(d)],
               GFR_5y = d$GFR[nrow(d)],
               GFR_loss_per_year = (95 - d$GFR[nrow(d)]) / 5)
  }))
}

#' Risk gradient with aPL profile (triple -> single -> non-pathogenic carrier)
aps_profile_gradient <- function(drives = c(1, 0.75, 0.45, 0.2, 0), mod = aps_model()) {
  bind_rows(lapply(drives, function(x) {
    r <- aps_rates("untreated", years = 2, params = list(APLDRV = x), mod = mod)
    r$APLDRV <- x
    rw <- aps_rates("warfarin", years = 2, params = list(APLDRV = x), mod = mod)
    r$thrombosis_warfarin <- rw$thrombosis
    r
  }))
}

# ─────────────────────────────────────────────────────────────────────────────
# Printed report
# ─────────────────────────────────────────────────────────────────────────────
.pr <- function(title) cat("\n", strrep("=", 78), "\n", title, "\n",
                           strrep("=", 78), "\n", sep = "")

aps_run_all <- function() {
  mod <- aps_model()

  .pr("1. PHARMACOKINETICS / PHARMACODYNAMICS vs OBSERVED")
  print(aps_pk_table(mod), right = FALSE)

  .pr("2. UNTREATED STEADY STATE (triple positive, off anticoagulation)")
  d <- aps_sim("untreated", days = 3650, delta = 10, mod = mod)
  cat(sprintf("  aPL %.1f GPL-U | C5a %.2f | NETs %.2f | TF %.2f | platelet activation %.2f\n",
              d$APL[1], d$C5A[1], d$NETS[1], d$ECTF[1], d$PLTACT[1]))
  cat(sprintf("  platelets %.0f x10^9/L | relative ETP %.3f | measured INR %.2f\n",
              d$PLTCT[1], d$ETPrel[1], d$INR_meas[1]))
  cat(sprintf("  10-year drift in the signalling core: %.2e\n",
              max(abs(unlist(d[nrow(d), c("APL","C5A","NETS","ECTF","PLTACT","PLTCT","MTOR")]) -
                      unlist(d[1, c("APL","C5A","NETS","ECTF","PLTACT","PLTCT","MTOR")])))))

  .pr("3. EVENT RATES BY TREATMENT (per 100 patient-years, 2-year horizon)")
  sc <- aps_scenarios(mod = mod)
  print(sc %>% transmute(label,
                         venous = round(venous, 2), arterial = round(arterial, 2),
                         thrombosis = round(thrombosis, 2), bleeding = round(bleeding, 2),
                         INR = round(INR, 2), ETP = round(ETP_mean, 3)), right = FALSE)
  cat("\n  Trial anchors: off anticoagulation 19/100 py (Khamashta 1995);",
      "\n  warfarin INR 2-3 ~1-3/100 py; rivaroxaban in triple positives 7.6/100 py",
      "\n  thrombotic events in TRAPS (7 events, 92 patient-years);",
      "\n  aspirin alone 2.8/100 py in APLASA (asymptomatic carriers, lower drive).\n")

  .pr("4. WHY AN EARLY THERAPEUTIC INR DOES NOT MEAN PROTECTION")
  print(aps_bridging(mod), right = FALSE)

  .pr("5. TRAPS vs RAPS — PEAK ETP vs THE TIME AVERAGE OF THE HAZARD")
  print(aps_traps_raps(mod), right = FALSE)

  .pr("5b. THE TRIALS THAT COUNTED EVENTS, ON THEIR OWN HORIZONS")
  print(aps_trial_table(mod) %>%
          transmute(trial, arm, venous = round(venous_pct, 1),
                    arterial = round(arterial_pct, 1), total = round(total_pct, 1),
                    arterial_share = round(arterial_share), observed),
        right = FALSE)
  cat("\n  Rivaroxaban inhibits factor Xa only.  In the stasis-driven venous bed",
      "\n  that is enough; on a ruptured plaque the thrombin burst happens on the",
      "\n  platelet surface and depends on prothrombin, which rivaroxaban leaves",
      "\n  untouched.  That is why its failure is arterial.\n")

  .pr("6. WARFARIN INTENSITY — THROMBOSIS, BLEEDING AND NET HARM")
  it <- aps_intensity(mod = mod)
  print(it %>% transmute(dose, INR = round(INR, 2), thrombosis = round(thrombosis, 2),
                         bleeding = round(bleeding, 2), net = round(net_harm, 2)),
        right = FALSE)

  .pr("7. HYDROXYCHLOROQUINE — AN EFFECT THAT ARRIVES IN MONTHS")
  print(aps_hcq_onset(mod), right = FALSE)

  .pr("8. RITUXIMAB — B CELLS FALL, aPL TITRE LARGELY DOES NOT (RITAPS)")
  print(aps_rituximab(mod), right = FALSE)

  .pr("9. OBSTETRIC APS — LIVE BIRTH RATE OVER A 280-DAY GESTATION")
  ob <- aps_obstetric(mod = mod)
  print(ob %>% transmute(label, live_birth = round(live_birth, 1),
                         placenta_term = round(placenta_term, 3),
                         C5a = round(C5a_mean, 2)), right = FALSE)
  cat("\n  Trial anchors: aspirin alone 42% live birth, aspirin + heparin 71% (Rai 1997).\n")

  .pr("10. CATASTROPHIC APS AS A LOSS OF STABILITY")
  cat(sprintf("  Smallest trigger that flips the loop: %.3f (added to a C5a->NET gain of %.2f)\n",
              aps_caps_critical(mod), as.list(param(mod))$b2_net))
  print(aps_caps_hysteresis(mod = mod), right = FALSE)
  cat("\n  How late can triple therapy be started?\n")
  print(aps_caps_delay(mod = mod), right = FALSE)
  cat("\n  Therapy started on day 10, i.e. after the switch has latched:\n")
  print(aps_caps_summary(mod = mod) %>%
          transmute(trigger, therapy, C5a = round(C5a_max, 1),
                    microthrombosis = round(microthr_max, 1),
                    cytokines = round(cytokine_max, 1),
                    platelet_nadir = round(platelet_nadir),
                    AKI = round(100*AKI_max), eGFR_min = round(eGFR_min),
                    mortality_pct = round(mortality, 1), resolved),
        right = FALSE)

  .pr("11. APS NEPHROPATHY OVER 5 YEARS")
  print(aps_nephropathy(mod), right = FALSE)

  .pr("12. RISK GRADIENT ACROSS aPL PROFILES")
  print(aps_profile_gradient(mod = mod) %>%
          transmute(APLDRV, thrombosis_untreated = round(thrombosis, 2),
                    thrombosis_warfarin = round(thrombosis_warfarin, 2),
                    platelets = round(platelets)), right = FALSE)
  invisible(TRUE)
}

if (sys.nframe() == 0 && !interactive()) aps_run_all()
