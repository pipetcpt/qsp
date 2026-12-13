## =============================================================================
## Bullous pemphigoid v2 — virtual trials
## Each function simulates the trial's population and arms and returns the
## endpoint the publication reports. Arms run on the same virtual patients.
## =============================================================================
if (!exists("bp_code")) source(file.path(
  if (file.exists("bp_mrgsolve_model.R")) "." else "bullous-pemphigoid", "bp_mrgsolve_model.R"))

## per-patient event table: fn(wt, row) returns an ev (or NULL)
make_data <- function(pop, fn) {
  l <- lapply(seq_len(nrow(pop)), function(i) {
    e <- fn(pop$WT[i], pop[i, ])
    if (is.null(e)) return(NULL)
    d <- as.data.frame(e); d$ID <- pop$ID[i]; d
  })
  d <- bind_rows(l)
  if (!nrow(d)) return(NULL)
  d <- d[, intersect(c("ID", "time", "cmt", "amt", "evid", "ii", "addl"), names(d))]
  d$evid[is.na(d$evid)] <- 1
  if (is.character(d$cmt)) d$cmt <- match(d$cmt, names(init(mod)))
  d[order(d$ID, d$time), ]
}

NCORES <- max(1L, min(4L, parallel::detectCores()))
## split the population across cores (fork; serial on Windows)
sim_arm <- function(pop, fn, end = 365, m = mod, keep = NULL, delta = 1) {
  if (NCORES > 1 && nrow(pop) >= 40 && .Platform$OS.type == "unix") {
    ch <- split(seq_len(nrow(pop)), cut(seq_len(nrow(pop)), NCORES, labels = FALSE))
    l <- parallel::mclapply(ch, function(ix) sim_arm1(pop[ix, , drop = FALSE], fn, end, m, keep, delta),
                            mc.cores = NCORES)
    return(do.call(rbind, l))
  }
  sim_arm1(pop, fn, end, m, keep, delta)
}
sim_arm1 <- function(pop, fn, end = 365, m = mod, keep = NULL, delta = 1) {
  d <- make_data(pop, fn)
  if (is.null(d)) {
    out <- mrgsim_df(m, idata = pop, end = end, delta = delta, obsonly = TRUE)
  } else {
    ## explicit observation grid for every ID
    tg <- seq(0, end, by = delta)
    obs0 <- data.frame(ID = rep(pop$ID, each = length(tg)), time = rep(tg, nrow(pop)),
                       cmt = 0, amt = 0, evid = 0)
    d <- bind_rows(d, obs0); d[is.na(d)] <- 0; d <- d[order(d$ID, d$time, -d$evid), ]
    out <- mrgsim_df(m, data = d, idata = pop, end = end, delta = delta, obsonly = TRUE)
  }
  out <- out[!duplicated(out[, c("ID", "time")]), ]
  if (!is.null(keep)) out <- out[, c("ID", "time", keep)]
  out
}

at <- function(out, t, var) { x <- out[out$time == t, ]; x[[var]][order(x$ID)] }

## presenting state for the whole population (day 0, untreated)
baseline <- function(pop, m = mod) {
  o <- mrgsim_df(m, idata = pop, end = 0, delta = 1, obsonly = TRUE)
  o[order(o$ID), ]
}

## ---------------------------------------------------------------------------
## Eligibility helpers
## ---------------------------------------------------------------------------
enrol <- function(n, seed, rule, m = mod, oversample = 4) {
  pop <- bp_population(n * oversample, seed)
  b <- baseline(pop, m)
  keep <- rule(b)
  pop <- pop[keep, ][seq_len(min(n, sum(keep))), ]
  pop$ID <- seq_len(nrow(pop))
  pop
}

## common endpoint definitions
CONTROL_NB <- 1      # disease control: < 1 new blister per day
REMIT_NB   <- 0.03   # complete remission: < 1 new lesion per month
RELAPSE_NB <- 0.1    # relapse: >= 3 new lesions per month (consensus definition)
CR <- function(o) o$NB < REMIT_NB & o$URT < 5 & o$ITCH < 3

## ---------------------------------------------------------------------------
## Joly 2002 (NEJM): clobetasol 40 g/d vs prednisone 0.5 (moderate) / 1 mg/kg
## (extensive), 1 year. Control at day 21, 1-year survival, severe complications.
## ---------------------------------------------------------------------------
trial_joly2002 <- function(n = 300, seed = 2002, m = mod, stratum = "extensive") {
  rule <- if (stratum == "extensive") function(b) b$NB > 10 else function(b) b$NB <= 10 & b$BLISTERS >= 3
  pop <- enrol(n, seed, rule, m)
  mgkg <- if (stratum == "extensive") 1.0 else 0.5
  oral <- sim_arm(pop, function(w, r) daily_ev("PRED_GUT", pred_schedule(mgkg, w)), m = m,
                  keep = c("NB", "SURV", "PSAE", "IGG", "CUMGC"))
  top  <- sim_arm(pop, function(w, r) daily_ev("TOP_SK", top_schedule(40)), m = m,
                  keep = c("NB", "SURV", "PSAE", "IGG", "CUMGC"))
  list(n = nrow(pop),
       control_oral = mean(at(oral, 21, "NB") < CONTROL_NB),
       control_top  = mean(at(top, 21, "NB") < CONTROL_NB),
       surv_oral = mean(at(oral, 365, "SURV")), surv_top = mean(at(top, 365, "SURV")),
       sae_oral = mean(at(oral, 365, "PSAE")), sae_top = mean(at(top, 365, "PSAE")),
       igg0 = at(oral, 0, "IGG"), death_oral = 1 - at(oral, 365, "SURV"))
}

## ---------------------------------------------------------------------------
## Joly 2009 (JID): standard (40 g/d, 12-month taper) vs mild (10-30 g/d by
## weight/extent, 4-month taper). Control at day 21, cumulative cream.
## ---------------------------------------------------------------------------
trial_joly2009 <- function(n = 300, seed = 2009, m = mod) {
  pop <- enrol(n, seed, function(b) b$BLISTERS >= 3, m)
  b <- baseline(pop, m)
  pop$EXT <- as.numeric(b$NB > 10)
  std  <- function(w, r) daily_ev("TOP_SK", top_schedule(40))
  mildg <- function(w, r) if (w < 45) 10 else if (r$EXT == 1) 30 else 20
  mild <- function(w, r) daily_ev("TOP_SK", top_schedule(mildg(w, r), mild = TRUE))
  o1 <- sim_arm(pop, std, m = m, keep = c("NB", "SURV"))
  o2 <- sim_arm(pop, mild, m = m, keep = c("NB", "SURV"))
  cum_std  <- sum(top_schedule(40))
  cum_mild <- mean(sapply(seq_len(nrow(pop)), function(i)
    sum(top_schedule(mildg(pop$WT[i], pop[i, ]), mild = TRUE))))
  list(control_std = mean(at(o1, 21, "NB") < CONTROL_NB),
       control_mild = mean(at(o2, 21, "NB") < CONTROL_NB),
       cream_reduction = 1 - cum_mild / cum_std,
       relapse_mild = mean(apply(matrix(o2$NB, ncol = nrow(pop))[60:365, , drop = FALSE], 2, max) >= RELAPSE_NB &
                             at(o2, 21, "NB") < CONTROL_NB))
}

## ---------------------------------------------------------------------------
## BLISTER (Williams 2017, Lancet): doxycycline 200 mg/d vs prednisolone
## 0.5 mg/kg/d; both may use potent topical CS < 30 g/week in weeks 1-3.
## Primary: <= 3 blisters at week 6. Safety: related grade 3-5 AEs by week 52.
## Doxycycline non-responders at week 6 switch to prednisolone (pragmatic).
## ---------------------------------------------------------------------------
blister_pred <- function(w, start = 0, horizon = 364)
  pred_schedule(0.5, w, full = 42, cut = 0.2, step = 14, floor = 0.1, stop = horizon, horizon = horizon)
trial_blister <- function(n = 300, seed = 2017, m = mod) {
  pop <- enrol(n, seed, function(b) b$BLISTERS >= 3, m)
  b <- baseline(pop, m)
  adj <- function() daily_ev("TOP_SK", rep(30 / 7, 21))
  pred <- sim_arm(pop, function(w, r) combine_ev(daily_ev("PRED_GUT", blister_pred(w)), adj()), end = 364, m = m,
                  keep = c("BLISTERS", "PSAE", "NB"))
  dox  <- sim_arm(pop, function(w, r) combine_ev(dox_ev(364), adj()), end = 364, m = m, keep = c("BLISTERS", "PSAE"))
  resp_d <- at(dox, 42, "BLISTERS") <= 3
  ## rescue: non-responders switch to prednisolone from day 43
  pop2 <- pop
  dox2 <- sim_arm(pop2, function(w, r) {
    e <- combine_ev(dox_ev(364), adj())
    if (!resp_d[r$ID]) e <- combine_ev(ev(cmt = "DOX_GUT", amt = 200, ii = 1, addl = 41, time = 0), adj(),
                                       daily_ev("PRED_GUT", blister_pred(w, horizon = 322), start = 42))
    e
  }, end = 364, m = m, keep = c("PSAE"))
  list(n = nrow(pop),
       modsev = mean(b$BLISTERS >= 10),
       resp_pred = mean(at(pred, 42, "BLISTERS") <= 3),
       resp_dox  = mean(resp_d),
       sae_pred = mean(at(pred, 364, "PSAE")),
       sae_dox  = mean(at(dox2, 364, "PSAE")))
}

## ---------------------------------------------------------------------------
## Bernard 2009 (Arch Dermatol): patients in remission on minimal therapy stop
## treatment (day 0); relapse within 12 months; ELISA at day 0 as predictor.
## Here: Joly 2009 standard clobetasol regimen, stopped at month 12.
## ---------------------------------------------------------------------------
trial_bernard <- function(n = 300, seed = 2000, m = mod, stop_day = 365) {
  pop <- enrol(n, seed, function(b) b$BLISTERS >= 3, m)
  o <- sim_arm(pop, function(w, r) daily_ev("TOP_SK", top_schedule(40, stop = stop_day, horizon = stop_day)),
               end = stop_day + 365, m = m, keep = c("NB", "IGG", "URT", "ITCH", "SURV"))
  nb <- matrix(o$NB[order(o$ID, o$time)], nrow = stop_day + 366)
  remit <- nb[stop_day + 1, ] < REMIT_NB & apply(nb[(stop_day - 60):(stop_day + 1), , drop = FALSE], 2, max) < REMIT_NB
  post <- nb[(stop_day + 2):(stop_day + 366), remit, drop = FALSE]
  rel <- apply(post, 2, max) >= RELAPSE_NB
  trel <- apply(post, 2, function(x) { k <- which(x >= RELAPSE_NB); if (length(k)) k[1] else NA })
  igg0 <- at(o, stop_day, "IGG")[remit]
  hi <- igg0 >= 27
  list(n_remit = sum(remit), frac_remit = mean(remit), igg_q = quantile(igg0, c(.1,.25,.5,.75,.9)),
       relapse = mean(rel), t_rel_mo = mean(trel, na.rm = TRUE) / 30.4,
       elisa_pos = mean(igg0 >= 9),
       rel_hi = mean(rel[hi]), rel_lo = mean(rel[!hi]), n_hi = sum(hi),
       or_hi = (mean(rel[hi]) / (1 - mean(rel[hi]))) / (mean(rel[!hi]) / (1 - mean(rel[!hi]))))
}

## ---------------------------------------------------------------------------
## LIBERTY-BP ADEPT (dupilumab phase 2/3): BPDAI >= 24, itch NRS >= 4.
## Dupilumab 600 mg then 300 mg q2w vs placebo; both OCS 0.5 mg/kg/d, taper
## after disease control, off OCS by week 16. Primary: sustained remission
## (complete remission off OCS at week 16, no relapse to week 36).
## ---------------------------------------------------------------------------
trial_liberty <- function(n = 300, seed = 2024, m = mod) {
  pop <- enrol(n, seed, function(b) b$BPDAI >= 24 & b$ITCH >= 4, m)
  b <- baseline(pop, m)
  ocs <- function(w) daily_ev("PRED_GUT", pred_linear(0.5, w, full = 28, end = 112))
  d <- sim_arm(pop, function(w, r) combine_ev(dup_ev(52), ocs(w)), end = 252, m = m,
               keep = c("NB", "URT", "ITCH", "CUMGC", "Cdup_mgL"))
  p <- sim_arm(pop, function(w, r) ocs(w), end = 252, m = m, keep = c("NB", "URT", "ITCH", "CUMGC"))
  sr <- function(o) {
    o <- o[order(o$ID, o$time), ]
    ok <- CR(o)
    m2 <- matrix(ok, nrow = 253)
    nbm <- matrix(o$NB, nrow = 253)
    m2[113, ] & apply(nbm[113:253, , drop = FALSE], 2, max) < RELAPSE_NB
  }
  it <- function(o) mean(b$ITCH - at(o, 112, "ITCH") >= 4)
  list(n = nrow(pop), sr_dup = mean(sr(d)), sr_pbo = mean(sr(p)),
       itch_dup = it(d), itch_pbo = it(p),
       cum_dup = mean(at(d, 252, "CUMGC")), cum_pbo = mean(at(p, 252, "CUMGC")),
       dc4_dup = mean(at(d, 28, "NB") < CONTROL_NB), dc4_pbo = mean(at(p, 28, "NB") < CONTROL_NB),
       trough16 = mean(at(d, 112, "Cdup_mgL")))
}

## ---------------------------------------------------------------------------
## Refractory population: prednisone 0.5 mg/kg (Joly taper to 0.1 mg/kg),
## not in complete remission at day 120 -> second-line agent added at day 120,
## maintenance prednisone 0.1 mg/kg continued.
## ---------------------------------------------------------------------------
refractory_pop <- function(n = 300, seed = 77, m = mod) {
  pop <- enrol(n * 3, seed, function(b) b$BLISTERS >= 3, m)
  o <- sim_arm(pop, function(w, r) daily_ev("PRED_GUT", pred_schedule(0.5, w, stop = 120, horizon = 120)),
               end = 120, m = m, keep = c("NB", "URT", "ITCH"))
  o <- o[o$time == 120, ]; o <- o[order(o$ID), ]
  ref <- !CR(o)
  pop <- pop[ref, ][seq_len(min(n, sum(ref))), ]
  pop$ID <- seq_len(nrow(pop))
  list(pop = pop, frac_refractory = mean(ref))
}
second_line <- function(rp, agent = c("omalizumab", "omalizumab_hi", "rituximab", "none"), m = mod, horizon = 365) {
  agent <- match.arg(agent)
  pop <- rp$pop
  fn <- function(w, r) {
    ## background: prednisone 0.5 mg/kg (Joly taper) to day 120, then re-escalated to
    ## 0.3 mg/kg with the agent and tapered again to 0.1 mg/kg (usual refractory care)
    base <- daily_ev("PRED_GUT", c(pred_schedule(0.5, w, stop = 120, horizon = 120),
                                   pred_schedule(0.3, w, full = 30, stop = horizon, horizon = horizon)))
    add <- switch(agent,
      omalizumab    = oma_ev(300, 28, 13, start = 120),
      omalizumab_hi = oma_ev(300, 14, 26, start = 120),
      rituximab     = rtx_ev(start = 120),
      none = NULL)
    combine_ev(base, add)
  }
  o <- sim_arm(pop, fn, end = 120 + horizon, m = m, keep = c("NB", "URT", "ITCH", "IGG", "BCELL"))
  o <- o[o$time >= 120, ]; o <- o[order(o$ID, o$time), ]
  nt <- horizon + 1
  crm <- matrix(CR(o), nrow = nt)
  nbm <- matrix(o$NB, nrow = nt)
  tcr <- apply(crm, 2, function(x) { k <- which(x); if (length(k)) k[1] - 1 else NA })
  tdc <- apply(nbm, 2, function(x) { k <- which(x < CONTROL_NB); if (length(k)) k[1] - 1 else NA })
  list(cr = mean(!is.na(tcr)), t_cr_mo = median(tcr, na.rm = TRUE) / 30.4,
       t_cr_mean_d = mean(tcr, na.rm = TRUE),
       t_dc_d = median(tdc, na.rm = TRUE),
       relapse = mean(sapply(seq_len(ncol(nbm)), function(j) {
         if (is.na(tcr[j])) return(NA); any(nbm[(tcr[j] + 1):nt, j] >= RELAPSE_NB) }), na.rm = TRUE))
}
