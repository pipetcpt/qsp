## ============================================================================
##  cp_vp.R — virtual population and trial replications for the CP model v2
##  (2026-12-15).   Rscript cp_vp.R        (~1-2 min)
##
##  Each trial is replicated on its own virtual cohort built to the trial's
##  inclusion criteria. Six trial anchors are used to fit one parameter each
##  (fit_all() reproduces them); every other anchor is held out.
## ============================================================================
if (!exists("mod")) suppressMessages(source("cp_mrgsolve_model.R"))

## --------------------------------------------------------------------------
## Virtual patients
## --------------------------------------------------------------------------
make_vp <- function(n = 400, seed = 1, type = c("alcoholic", "idiopathic"),
                    p_smoke = 0.8, aox_mean = NULL) {
  type <- match.arg(type)
  set.seed(seed)
  ln <- function(sd) exp(rnorm(n, 0, sd))
  alc <- type == "alcoholic"
  data.frame(
    ID    = seq_len(n),
    ALC   = if (alc) 1 else 0,
    SMK   = if (alc) rbinom(n, 1, p_smoke) else rbinom(n, 1, 0.2),
    GEN   = if (alc) 0 else 1.0 * ln(0.3),
    DRV   = ln(0.35),
    AOX0  = pmin(1.2, pmax(0.35, rnorm(n, if (is.null(aox_mean)) (if (alc) 1.0 else 0.6) else aox_mean, 0.1))),
    KLOSS = 0.0012 * ln(0.3),
    KBL   = 0.0061 * ln(0.4),
    F50B  = 0.60 * ln(0.15),
    X50   = 3.0 * ln(0.3),
    GCS   = 1.0 * ln(0.5),
    WO    = 1.5 * ln(0.5),
    WN    = 1.0 * ln(0.5),
    KREE  = 0.0126 * ln(0.5),
    CLT   = 600 * ln(0.3),
    FM1   = 0.35 * ln(0.5),
    CLP   = 106 * ln(0.25)
  )
}

## Override vectors of the virtual population with a fitted value (keeps the
## log-normal spread around the new typical value).
scale_vp <- function(vp, par, value, typical) { vp[[par]] <- vp[[par]] * value / typical; vp }

## Natural history of a cohort from a healthy pancreas
sim_nh <- function(vp, years = 25, delta = 30, m = mod, ...) {
  m2 <- setp(m, ...)
  as.data.frame(mrgsim(m2, idata = vp, end = years * 365, delta = delta,
                       add = disc_times(m2), obsonly = TRUE))
}

## Per-patient state at time `years`, ready to be used as an initial state
states_at <- function(vp, years, m = mod, ...) {
  m2 <- setp(m, ...)
  o <- as.data.frame(mrgsim(m2, idata = vp, end = years * 365, delta = years * 365,
                            add = disc_times(m2), obsonly = TRUE))
  o <- o[o$time == max(o$time), ]
  cm <- names(init(m))
  st <- o[, c("ID", cm)]
  st[, c("TGUT", "TCEN", "M1C", "PGUT", "PCEN", "TOL", "ENDO", "SURG", "RESX")] <- 0
  names(st)[-1] <- paste0(names(st)[-1], "_0")
  merge(vp, st, by = "ID")
}

## Treat a cohort from its own presenting states (columns *_0 in idata)
sim_tx <- function(cohort, events = ev_none(), days = 730, delta = 7, m = mod, ...) {
  m2 <- param(setp(m, ...), HEALTHY0 = 0)
  ## make sure each patient keeps the drinking/smoking state it presented with
  as.data.frame(mrgsim(m2, idata = cohort, events = events, end = days,
                       delta = delta, add = disc_times(m2), obsonly = TRUE))
}
at_day <- function(o, d) { o <- o[abs(o$time - d) < 1e-6, ]; o[order(o$ID), ] }

## --------------------------------------------------------------------------
## Trial replications. Each returns a named list of model statistics.
## --------------------------------------------------------------------------

## Malka 2000: 500 patients, 85 % alcoholic; cumulative diabetes 83 % at 25 y
trial_malka <- function(vp = make_vp(400, 11)) {
  nh <- sim_nh(vp, 26, 60)
  first <- nh %>% group_by(ID) %>% summarise(
    onset = time[which(NRS >= 3)[1]] / 365,
    dm    = { i <- which(DM > 0.5); if (length(i)) time[i[1]] / 365 else Inf },
    calc  = { i <- which(CALC > 0.3); if (length(i)) time[i[1]] / 365 else Inf },
    epi   = { i <- which(CFA < 93); if (length(i)) time[i[1]] / 365 else Inf },
    .groups = "drop")
  first$onset[is.na(first$onset)] <- 0
  list(dm25 = mean(first$dm - first$onset <= 25),
       epi_median = median(first$epi - first$onset),
       dm_median = median(first$dm - first$onset),
       epi_before_dm = mean(first$epi <= first$dm),
       calc_median = median(first$calc - first$onset), first = first)
}

## Maisonneuve 2005: smoking HR for calcification 4.9 (2.3-10.5), diabetes 2.3 (1.2-4.2)
trial_smoking <- function(n = 300) {
  vs <- make_vp(n, 21, p_smoke = 1); vn <- make_vp(n, 21, p_smoke = 0)
  FU <- 20                                      # years of follow-up
  ev_time <- function(nh, v) nh %>% group_by(ID) %>%
    summarise(t = { i <- which(.data[[v]] > 0.5); if (length(i)) time[i[1]] / 365 else Inf },
              .groups = "drop") %>% pull(t)
  ns <- sim_nh(vs, FU, 60); nn <- sim_nh(vn, FU, 60)
  ns$CALCX <- ns$CALC > 0.3; nn$CALCX <- nn$CALC > 0.3
  ## exponential-model hazard ratio: events / person-years in each arm
  rate <- function(t) sum(t <= FU) / sum(pmin(t, FU))
  hr <- function(ts, tn) rate(ts) / max(1e-9, rate(tn))
  cs <- ev_time(ns, "CALCX"); cn <- ev_time(nn, "CALCX")
  ds <- ev_time(ns, "DM");    dn <- ev_time(nn, "DM")
  list(hr_calc = hr(cs, cn), hr_dm = hr(ds, dn))
}

## PERT trials: CFA difference PERT - placebo after 1 week, severe EPI (CFA <= 80 %)
epi_cohort <- function(n = 600, seed = 31, years = 22, cfa_max = 80) {
  vp <- make_vp(n, seed)
  co <- states_at(vp, years)
  o0 <- sim_tx(co, days = 1, delta = 1)
  keep <- at_day(o0, 0)$ID[at_day(o0, 0)$CFA <= cfa_max]
  co[co$ID %in% keep, ]
}
trial_pert <- function(cohort, units_meal, effp = NULL) {
  m <- if (is.null(effp)) mod else param(mod, EFFP = effp)
  a <- at_day(sim_tx(cohort, days = 7, delta = 7, m = m, PERTU = units_meal), 7)
  b <- at_day(sim_tx(cohort, days = 7, delta = 7, m = m), 7)
  list(diff = mean(a$CFA - b$CFA), base = mean(b$CFA), on = mean(a$CFA), n = nrow(a))
}

## Painful CP cohort (alcoholic, presenting year 4-10), NRS >= 3
pain_cohort <- function(n = 500, seed = 41, type = "alcoholic", years = NULL,
                        nrs_min = 3, aox_mean = NULL, obs_min = 0) {
  vp <- make_vp(n, seed, type = type, aox_mean = aox_mean)
  set.seed(seed + 1)
  yrs <- if (is.null(years)) sample(4:10, n, replace = TRUE) else rep(years, n)
  co <- bind_rows(lapply(split(vp, yrs), function(v) states_at(v, yrs[v$ID[1]])))
  o0 <- at_day(sim_tx(co, days = 1, delta = 1), 0)
  keep <- o0$ID[o0$NRS >= nrs_min & o0$OBS >= obs_min]
  co[co$ID %in% keep, ]
}

## Olesen 2011: pregabalin 75 -> 300 mg bid vs placebo for 3 weeks;
## "pain relief" = mean relative reduction in pain score. 36 % vs 24 %.
trial_olesen <- function(cohort, epgb = NULL, plac = NULL) {
  m <- mod
  if (!is.null(epgb)) m <- param(m, EPGB = epgb)
  if (!is.null(plac)) m <- param(m, PLAC = plac)
  b0 <- at_day(sim_tx(cohort, days = 1, delta = 1, m = m), 0)
  a <- at_day(sim_tx(cohort, dose_pregabalin_olesen(21), days = 21, delta = 21, m = m, PLACON = 1), 21)
  p <- at_day(sim_tx(cohort, days = 21, delta = 21, m = m, PLACON = 1), 21)
  list(relief_pgb = mean(1 - a$NRS / b0$NRS), relief_pbo = mean(1 - p$NRS / b0$NRS))
}

## Antioxidant trials, 6 months
trial_aox <- function(cohort) {
  b0 <- at_day(sim_tx(cohort, days = 1, delta = 1), 0)
  a <- at_day(sim_tx(cohort, days = 182, delta = 182, PLACON = 1, AOXON = 1), 182)
  p <- at_day(sim_tx(cohort, days = 182, delta = 182, PLACON = 1), 182)
  list(d_aox = mean(a$NRS - b0$NRS), d_pbo = mean(p$NRS - b0$NRS),
       diff = mean(a$NRS - b0$NRS) - mean(p$NRS - b0$NRS),
       painfree_aox = mean(a$NRS < 1), painfree_pbo = mean(p$NRS < 1), base = mean(b0$NRS))
}

## Ductal drainage. Relief = NRS reduction >= 50 % at the end of follow-up.
## Half the patients stop drinking/smoking at randomisation (assumption).
drainage_cohort <- function(n = 500, seed = 51) {
  co <- pain_cohort(n, seed, nrs_min = 4, obs_min = 0.6)
  set.seed(seed + 2)
  quit <- rbinom(nrow(co), 1, 0.5) == 1
  co$TQALC <- ifelse(quit, 0, 1e9); co$TQSMK <- ifelse(quit, 0, 1e9)
  co
}
relief <- function(o, b0, d) { a <- at_day(o, d); mean(a$NRS <= 0.5 * b0$NRS) }
izbicki <- function(o) o %>% group_by(ID) %>% summarise(m = mean(NRS) * 10, .groups = "drop") %>%
  pull(m) %>% mean()

trial_cahen <- function(cohort, kree = NULL) {
  if (!is.null(kree)) cohort <- scale_vp(cohort, "KREE", kree, 0.0126)
  b0 <- at_day(sim_tx(cohort, days = 1, delta = 1), 0)
  e <- sim_tx(cohort, endo_protocol(), days = 730, delta = 10)
  s <- sim_tx(cohort, surgery(0), days = 730, delta = 10)
  list(relief_endo = relief(e, b0, 730), relief_surg = relief(s, b0, 730),
       izb_endo = izbicki(e), izb_surg = izbicki(s))
}

## ESCAPE 2020: early surgery vs endoscopy-first (surgery at 9 months if not
## relieved at 6 months), 18-month follow-up, opioids started recently.
trial_escape <- function(cohort) {
  b0 <- at_day(sim_tx(cohort, days = 1, delta = 1), 0)
  s <- sim_tx(cohort, surgery(42), days = 548, delta = 30)
  e6 <- at_day(sim_tx(cohort, endo_protocol(), days = 180, delta = 180), 180)
  fail <- e6$ID[e6$NRS > 0.5 * b0$NRS]
  c1 <- cohort[!cohort$ID %in% fail, ]; c2 <- cohort[cohort$ID %in% fail, ]
  e1 <- sim_tx(c1, endo_protocol(), days = 548, delta = 30)
  e2 <- if (nrow(c2)) sim_tx(c2, c(endo_protocol(), surgery(270)), days = 548, delta = 30) else NULL
  e <- bind_rows(e1, e2)
  list(relief_surg = relief(s, b0, 540), relief_endo = relief(e, b0, 540),
       izb_surg = izbicki(s), izb_endo = izbicki(e), crossover = length(fail) / nrow(cohort))
}

## Malka 2000: diabetes 5 y after distal pancreatectomy (57 %) vs drainage (36 %)
trial_resection <- function(n = 400, seed = 61) {
  co <- pain_cohort(n, seed, nrs_min = 4, years = NULL)
  b0 <- at_day(sim_tx(co, days = 1, delta = 1), 0)
  nd <- co[b0$DM < 0.5, ]
  dp <- at_day(sim_tx(nd, resection(0, 0.5), days = 1826, delta = 1826), 1826)
  dr <- at_day(sim_tx(nd, surgery(0), days = 1826, delta = 1826), 1826)
  list(dm_dp = mean(dp$DM), dm_drain = mean(dr$DM), n = nrow(nd))
}

## --------------------------------------------------------------------------
## Fitting (one parameter per anchor, 1-D root finding)
## --------------------------------------------------------------------------
fit1 <- function(f, target, lo, hi) uniroot(function(x) f(x) - target, c(lo, hi), tol = 1e-4)$root

fit_all <- function() {
  out <- list()
  co_epi <- epi_cohort()
  out$EFFP <- fit1(function(x) trial_pert(co_epi, 72000, x)$diff, 23.2, 0.02, 0.6)
  co_p <- pain_cohort()
  out$PLAC <- 0.24                        # placebo arm relief: identity by construction
  out$EPGB <- fit1(function(x) trial_olesen(co_p, x)$relief_pgb, 0.36, 0.05, 0.99)
  co_d <- drainage_cohort()
  out$KREE <- fit1(function(x) trial_cahen(co_d, x)$relief_endo, 0.32, 0.0005, 0.03)
  out$KBL <- fit1(function(x) trial_malka(scale_vp(make_vp(400, 11), "KBL", x, 0.0061))$dm25,
                  0.83, 0.001, 0.03)
  out
}

if (sys.nframe() == 0) {
  t0 <- Sys.time()
  if (isTRUE(as.logical(Sys.getenv("CP_FIT", "FALSE")))) print(fit_all())
  m <- trial_malka(); cat(sprintf("Malka: DM at 25 y %.2f; median EPI %.1f y, DM %.1f y; calc %.1f y; EPI before DM %.2f\n",
                                  m$dm25, m$epi_median, m$dm_median, m$calc_median, m$epi_before_dm))
  co <- epi_cohort(); w <- trial_pert(co, 72000); th <- trial_pert(co, 80000)
  cat(sprintf("PERT (n=%d, baseline CFA %.1f): Whitcomb 72k diff %.1f; Thorat 80k diff %.1f\n", w$n, w$base, w$diff, th$diff))
  cp <- pain_cohort(); ol <- trial_olesen(cp)
  cat(sprintf("Olesen (n=%d): relief PGB %.2f vs PBO %.2f\n", nrow(cp), ol$relief_pgb, ol$relief_pbo))
  cd <- drainage_cohort(); ca <- trial_cahen(cd)
  cat(sprintf("Cahen (n=%d): relief endo %.2f surg %.2f; Izbicki %.0f vs %.0f\n", nrow(cd), ca$relief_endo, ca$relief_surg, ca$izb_endo, ca$izb_surg))
  es <- trial_escape(cd)
  cat(sprintf("ESCAPE: relief surg %.2f endo-first %.2f; Izbicki %.0f vs %.0f; crossover %.2f\n", es$relief_surg, es$relief_endo, es$izb_surg, es$izb_endo, es$crossover))
  an <- trial_aox(pain_cohort(400, 71, aox_mean = 1.0))
  cat(sprintf("ANTICIPATE: dNRS aox %.2f pbo %.2f diff %.2f (base %.1f)\n", an$d_aox, an$d_pbo, an$diff, an$base))
  bh <- trial_aox(pain_cohort(400, 81, type = "idiopathic", years = NULL, aox_mean = 0.6))
  cat(sprintf("Bhardwaj: pain-free aox %.2f pbo %.2f; dNRS diff %.2f (base %.1f)\n", bh$painfree_aox, bh$painfree_pbo, bh$diff, bh$base))
  sm <- trial_smoking(); cat(sprintf("Smoking HR: calcification %.1f, diabetes %.1f\n", sm$hr_calc, sm$hr_dm))
  rs <- trial_resection(); cat(sprintf("Resection: DM 5 y after DP %.2f vs drainage %.2f (n=%d)\n", rs$dm_dp, rs$dm_drain, rs$n))
  print(Sys.time() - t0)
}
