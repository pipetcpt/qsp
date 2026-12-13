## =============================================================================
## Carcinoid syndrome QSP v2 — virtual populations and virtual trials
## 가상 환자군과 가상 임상시험
##
## Sourced by carcsyn_fit.R, carcsyn_validation.R and the Shiny app.
## Time unit hours; 1 month = 730.5 h.
## =============================================================================
if (!exists("carcsyn_code")) source("carcsyn_mrgsolve_model.R")

MO <- 730.5

## ---- virtual population -------------------------------------------------------
## Between-patient variability (lognormal SD): growth rate 0.9 (midgut NET growth
## spans an order of magnitude, GREPONET), tumour mass 0.8, secretory activity
## (KS) 0.7, diarrhoea sensitivity (EC50BM) 0.4, tumour dose per GBq 0.6
## (lesion dosimetry spread). All [ASSUMED].
vpop <- function(n, seed = 1, gmed = 3.96e-5, gom = 0.9, tum_med = 300, tum_om = 0.8,
                 ks_med = 0.0727, ks_om = 0.7, ec50bm = NULL, bm_om = 0.4, dg_om = 0.6, m = mod) {
  set.seed(seed)
  p <- as.list(param(m))
  if (is.null(ec50bm)) ec50bm <- p$EC50BM
  data.frame(ID = seq_len(n),
             G = gmed*exp(rnorm(n, 0, gom)),
             TUM0 = tum_med*exp(rnorm(n, 0, tum_om)),
             KS = ks_med*exp(rnorm(n, 0, ks_om)),
             EC50BM = ec50bm*exp(rnorm(n, 0, bm_om)),
             DGBQ = p$DGBQ*exp(rnorm(n, 0, dg_om)))
}

sim_pop <- function(idata, e, tgrid, params = list(), m = mod, outvars = NULL) {
  if (length(params)) m <- param(m, params)
  if (!is.null(outvars)) m <- update(m, outvars = outvars)
  as.data.frame(mrgsim(m, idata = idata, events = e, tgrid = tgrid, end = -1,
                       obsonly = TRUE, maxsteps = 1e6, recover = character(0)))
}

## ---- RECIST-like progression from total tumour mass ---------------------------
## Sum of diameters taken as proportional to (viable + damaged mass)^(1/3);
## progression = SLD >= 1.2 x nadir at a scheduled scan; partial response =
## SLD <= 0.7 x baseline before progression.
recist <- function(sim, scan_h) {
  sim <- sim[sim$time %in% scan_h, c("ID", "time", "TUMTOT")]
  sp <- split(sim, sim$ID)
  do.call(rbind, lapply(sp, function(d) {
    d <- d[order(d$time), ]
    sld <- d$TUMTOT^(1/3)
    nad <- cummin(sld)
    pd  <- which(seq_along(sld) > 1 & sld >= 1.2*c(NA, head(nad, -1)))
    tpd <- if (length(pd)) d$time[pd[1]] else NA
    tprev <- if (length(pd) && pd[1] > 1) d$time[pd[1] - 1] else NA
    upto <- if (length(pd)) pd[1] - 1 else length(sld)
    pr <- any(sld[seq_len(upto)] <= 0.7*sld[1])
    data.frame(ID = d$ID[1], tpd = tpd, tprev = tprev, pr = pr)
  }))
}

## survival curve with linear interpolation between scans (PD assumed uniformly
## within the interval since the previous scan)
pfs_at <- function(r, t_h) {
  sapply(t_h, function(t) {
    ev <- ifelse(is.na(r$tpd), 0,
          ifelse(r$tpd <= t, 1, ifelse(r$tprev >= t, 0, (t - r$tprev)/(r$tpd - r$tprev))))
    1 - mean(ev)
  })
}
pfs_median <- function(r, max_h) {
  f <- function(t) pfs_at(r, t) - 0.5
  if (f(max_h) > 0) return(Inf)
  uniroot(f, c(0, max_h))$root
}

## ---- fast path for daily oral drugs in long tumour trials ------------------------
## Growth depends on everolimus/cabozantinib only through EMX*C/(EC50+C), linearly,
## so a 36-month trial can use the exact steady-state time-average of C/(EC50+C)
## (typical patient, last dosing interval of a 3-week run) instead of simulating
## ~1,100 daily doses per patient. The validation checks this shortcut (S-group).
avg_frac <- function(drug, m = mod) {
  e <- if (drug == "eve") eve_ev(21) else cab_ev(42)
  days <- if (drug == "eve") 21 else 42
  o <- run_scenario(e, days, delta = 0.1, params = list(G = 0), m = m)
  w <- o[o$time >= days*24 - 24 & o$time < days*24, ]
  p <- as.list(param(m))
  if (drug == "eve") mean(w$C_EVE/(p$EC50_EVE + w$C_EVE)) else mean(w$C_CAB/(p$EC50_CAB + w$C_CAB))
}
FRAC <- list(eve = avg_frac("eve"), cab = avg_frac("cab"))

## ---- arms ---------------------------------------------------------------------
arm_events <- function(arm, days, fast = TRUE) {
  if (!fast) return(switch(arm, eve = eve_ev(days), oct30_eve = oct_lar_ev(days) + eve_ev(days),
                           cab = cab_ev(days), arm_events(arm, days)))
  switch(arm,
    none      = ev_none(),
    oct30     = oct_lar_ev(days),
    oct60     = oct_lar_ev(days, mg = 60),
    oct40     = oct_lar_ev(days, mg = 40),
    lan120    = lan_ev(days),
    pas60     = pas_ev(days),
    eve       = ev_none(),
    oct30_eve = oct_lar_ev(days),
    cab       = ev_none(),
    oct30_prrt = oct_lar_ev(days) + prrt_ev(),
    oct30_sc  = oct_sc_ev(days),
    stop("unknown arm ", arm))
}

## Progression-free survival trial: returns median (months), PFS at landmarks, ORR
pfs_trial <- function(arm, n = 400, seed = 11, gmed, months = 36, scan_wk = 12,
                      landmarks = c(6, 12, 20, 24), params = list(), m = mod, fast = TRUE) {
  idata <- vpop(n, seed, gmed = gmed, m = m)
  if (fast && arm %in% c("eve", "oct30_eve")) params$FRAC_EVE <- FRAC$eve
  if (fast && arm == "cab") params$FRAC_CAB <- FRAC$cab
  scans <- seq(0, months*MO, by = scan_wk*168)
  sim <- sim_pop(idata, arm_events(arm, months*30.5 + 30, fast), scans, params, m, outvars = "TUMTOT")
  r <- recist(sim, scans)
  list(median = pfs_median(r, max(scans))/MO,
       landmark = setNames(pfs_at(r, landmarks*MO), paste0("PFS", landmarks)),
       orr = mean(r$pr), r = r)
}

## ---- symptom / biomarker trials ----------------------------------------------
## Kvols 1986: untreated carcinoid syndrome, octreotide 150 ug s.c. tid.
## Baseline u5-HIAA mean 265 mg/24 h -> population KS scaled up.
kvols_trial <- function(n = 300, seed = 21, weeks = 12, params = list(), m = mod, ks_med = 0.16) {
  idata <- vpop(n, seed, gmed = 1e-9, ks_med = ks_med, m = m)
  tg <- c(0, weeks*168)
  s <- sim_pop(idata, oct_sc_ev(weeks*7 + 1), tg, params, m, outvars = c("U5HIAA", "FLUSH", "BM"))
  b <- s[s$time == 0, ]; e <- s[s$time == weeks*168, ]
  p <- as.list(param(if (length(params)) param(m, params) else m))
  bmx_b <- b$BM - p$BMB; bmx_e <- e$BM - p$BMB
  list(base_u5 = mean(b$U5HIAA), resp50 = mean(e$U5HIAA <= 0.5*b$U5HIAA),
       sympt = mean((e$FLUSH <= 0.5*b$FLUSH) | (bmx_e <= 0.5*bmx_b)),
       med_u5_change = median(e$U5HIAA/b$U5HIAA - 1))
}

## TELESTAR / TELECAST: patients on octreotide LAR 30 mg (6-month run-in) with
## >= 4 BM/day are randomised to placebo, telotristat 250 or 500 mg tid for 12 wk.
## telestar_sim() runs the model; telestar_summary() scores it. For fitting the
## diarrhoea-only parameters (EC50BM scale, PLMX), which feed nothing else in the
## model, telestar_summary(rebm = TRUE) recomputes the BM effect compartment from
## the simulated plasma 5-HT on the daily grid (exact exponential step) instead of
## re-simulating; the validation always uses the model's own BM state (rebm = FALSE).
telestar_sim <- function(n = 900, seed = 31, params = list(), m = mod, ks_med = 0.0727) {
  idata <- vpop(n, seed, gmed = 1e-9, ks_med = ks_med, m = m)
  runin <- 26*168
  tg <- seq(runin, runin + 12*168, by = 24)
  arms <- c(placebo = 0, t250 = 250, t500 = 500)
  res <- lapply(names(arms), function(a) {
    e <- oct_lar_ev(26*7 + 12*7 + 7)
    if (arms[[a]] > 0) e <- e + tel_ev(12*7, mg = arms[[a]], start = runin)
    sim_pop(idata, e, tg, params, m, outvars = c("BM", "U5HIAA", "P5HT"))
  })
  names(res) <- names(arms)
  list(res = res, idata = idata, runin = runin, seed = seed, n = n,
       p = as.list(param(if (length(params)) param(m, params) else m)))
}

telestar_summary <- function(ts, plmx = NULL, ec50_scale = 1, rebm = FALSE) {
  p <- ts$p; if (is.null(plmx)) plmx <- p$PLMX
  ## placebo/expectation response switched on at randomisation, applied
  ## analytically (PLR(t) = PLMX_i (1 - exp(-KPL t))); PLMX_i varies between
  ## patients (lognormal SD 0.8, capped at 0.6) [ASSUMED]
  set.seed(ts$seed + 1)
  plmx_i <- pmin(0.6, plmx*exp(rnorm(ts$n, 0, 0.8) - 0.32))
  out <- lapply(names(ts$res), function(a) {
    s <- ts$res[[a]]; tt <- s$time - ts$runin
    if (rebm) {
      ec <- ts$idata$EC50BM[s$ID]*ec50_scale
      tgt <- p$BMB + p$BMMX*s$P5HT^p$HBM/(ec^p$HBM + s$P5HT^p$HBM)
      s$BM <- ave(tgt, s$ID, FUN = function(x) {
        y <- x; if (length(x) > 1) for (k in 2:length(x)) y[k] <- x[k-1] + (y[k-1] - x[k-1])*exp(-p$KEBM*24); y })
    }
    s$BMOBS <- s$BM*(1 - plmx_i[s$ID]*(1 - exp(-p$KPL*tt)))
    b <- s[tt == 0, ]; e <- s[tt == 12*168, ]
    keep <- b$ID[b$BM >= 4]
    if (length(keep) < 5) return(list(n = length(keep), base_bm = NA, dBM = 0, durable = 0,
                                      u5_rel = 1, base_u5 = NA))
    sp <- split(s[s$ID %in% keep, ], s$ID[s$ID %in% keep])
    dur <- sapply(sp, function(d) { d0 <- d$BMOBS[1]; mean(d$BMOBS[-1] <= 0.7*d0) >= 0.5 })
    list(n = length(keep), base_bm = mean(b$BM[b$ID %in% keep]),
         dBM = mean(e$BMOBS[e$ID %in% keep] - b$BM[b$ID %in% keep]),
         durable = mean(dur),
         u5_rel = e$U5HIAA[e$ID %in% keep]/b$U5HIAA[b$ID %in% keep],
         base_u5 = mean(b$U5HIAA[b$ID %in% keep]))
  })
  names(out) <- names(ts$res)
  hl <- function(x, y) median(outer(x, y, "-"))          # Hodges-Lehmann shift
  list(arms = out,
       u5_hl_250 = 100*hl(out$t250$u5_rel - 1, out$placebo$u5_rel - 1),
       u5_hl_500 = 100*hl(out$t500$u5_rel - 1, out$placebo$u5_rel - 1))
}

telestar_trial <- function(n = 900, seed = 31, params = list(), m = mod, ks_med = 0.0727)
  telestar_summary(telestar_sim(n, seed, params, m, ks_med))

## Carcinoid heart disease: untreated patients followed for 3 years before
## diagnosis; CHD = valve score >= 0.3 (moderate or worse TR).
chd_cohort <- function(n = 400, seed = 41, years = 3, params = list(), m = mod, ks_med = 0.0727) {
  idata <- vpop(n, seed, gmed = 2.5e-5, ks_med = ks_med, m = m)
  s <- sim_pop(idata, ev_none(), c(0, years*8760), params, m, outvars = c("VALVE", "U5HIAA", "NTPRO"))
  e <- s[s$time == years*8760, ]
  chd <- e$VALVE >= 0.3
  list(prev = mean(chd),
       u5_chd = median(e$U5HIAA[chd]), u5_no = median(e$U5HIAA[!chd]),
       nt_chd = median(e$NTPRO[chd]), nt_no = median(e$NTPRO[!chd]),
       sens = mean(e$NTPRO[chd] >= 260), spec = mean(e$NTPRO[!chd] < 260))
}

## Moller 2003: patients on SSA followed ~2 years; progression = valve score
## rise >= 0.1; compare peak u5-HIAA of progressors and non-progressors.
moller_cohort <- function(n = 400, seed = 51, years = 2, params = list(), m = mod, ks_med = 0.0727) {
  idata <- vpop(n, seed, gmed = 2.5e-5, ks_med = ks_med, m = m)
  tg <- seq(0, years*8760, by = 24*28)
  s <- sim_pop(idata, oct_lar_ev(years*365 + 30), tg, params, m, outvars = c("VALVE", "U5HIAA"))
  sp <- split(s, s$ID)
  d <- do.call(rbind, lapply(sp, function(x) data.frame(prog = tail(x$VALVE, 1) - x$VALVE[1] >= 0.1,
                                                        peak = max(x$U5HIAA))))
  list(frac_prog = mean(d$prog), peak_prog = median(d$peak[d$prog]), peak_non = median(d$peak[!d$prog]))
}
