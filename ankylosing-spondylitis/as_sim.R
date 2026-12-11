## ============================================================================
##  Ankylosing Spondylitis QSP v2 — simulation helpers
##  (shared by as_validation.R and as_shiny_app.R)
##
##    mod <- as_load_model()                 # compile as_mrgsolve_model.R
##    vp  <- as_vpop(600, seed = 1)           # virtual trial population
##    tr  <- as_trial(mod, "ADA", vp, week = 12)
##    as_rates(tr)                            # ASAS20 / ASAS40 / BASDAI50 ...
## ============================================================================
suppressPackageStartupMessages({ library(mrgsolve); library(dplyr) })

## param() refuses an empty list, so only update when there is something to set
.setp <- function(mod, p) { p <- as.list(p); if (length(p)) param(mod, p) else mod }

as_load_model <- function(dir = NULL) {
  if (is.null(dir)) {
    dir <- if (file.exists("as_mrgsolve_model.R")) "." else "ankylosing-spondylitis"
  }
  spec <- normalizePath(file.path(dir, "as_mrgsolve_model.R"))
  if (exists("mread_file", where = asNamespace("mrgsolve"), inherits = FALSE)) {
    mrgsolve::mread_file(basename(spec), project = dirname(spec),
                         soloc = tempdir(), quiet = TRUE)
  } else {
    tmp <- file.path(tempdir(), "as_v2.cpp"); file.copy(spec, tmp, overwrite = TRUE)
    mrgsolve::mread("as_v2", project = tempdir(), soloc = tempdir(), quiet = TRUE)
  }
}

## ---------------------------------------------------------------- regimens --
AS_ARMS <- c(
  PBO   = "Placebo",
  NAP   = "Naproxen 500 mg bid",
  ADA   = "Adalimumab 40 mg q2w",
  ETA   = "Etanercept 50 mg qw",
  SEC   = "Secukinumab 150 mg (SC load, q4w)",
  TOF   = "Tofacitinib 5 mg bid",
  UPA   = "Upadacitinib 15 mg qd",
  RZB   = "Risankizumab 180 mg wk 0, 4, 16",
  IL6R  = "IL-6R blockade (tocilizumab-class)",
  ADA_NAP = "Adalimumab + naproxen"
)

## Dosing events from day `start` for `days` days. `ii` events use addl.
as_regimen <- function(arm, days = 7 * 52, start = 0) {
  n_by <- function(ii) max(0, floor((days - 1e-9) / ii))
  dummy <- ev(amt = 0, cmt = "ADA_SC", time = start)
  switch(arm,
    PBO  = dummy,
    IL6R = dummy,
    NAP  = ev(amt = 500, cmt = "NAP_G", ii = 0.5, addl = n_by(0.5), time = start),
    ADA  = ev(amt = 40,  cmt = "ADA_SC", ii = 14, addl = n_by(14), time = start),
    ETA  = ev(amt = 50,  cmt = "ETA_SC", ii = 7,  addl = n_by(7),  time = start),
    TOF  = ev(amt = 5,   cmt = "TOF_G",  ii = 0.5, addl = n_by(0.5), time = start),
    UPA  = ev(amt = 15,  cmt = "UPA_G",  ii = 1,  addl = n_by(1),  time = start),
    SEC  = {
      tl <- c(0, 7, 14, 21, 28)
      tm <- if (days > 56) seq(56, days - 1e-9, by = 28) else numeric(0)
      t  <- c(tl, tm); t <- t[t < days]
      ev(amt = 150, cmt = "SEC_SC", time = start + t)
    },
    RZB  = { t <- c(0, 28, 112); t <- t[t < days]
             ev(amt = 180, cmt = "RZB_SC", time = start + t) },
    ADA_NAP = c(ev(amt = 40, cmt = "ADA_SC", ii = 14, addl = n_by(14), time = start),
                ev(amt = 500, cmt = "NAP_G", ii = 0.5, addl = n_by(0.5), time = start)),
    stop("unknown arm: ", arm))
}
as_arm_par <- function(arm) if (arm == "IL6R") list(IL6RB = 0.90) else list()

## ------------------------------------------------------ virtual population --
## Patient-level variability. Domain scales and visit noise make the ASAS
## response a property of a noisy 4-domain measurement, as in the trials.
AS_VP <- list(sdD = 0.35, crpa = 11, sdCRP = 0.8, bfloor = 1.0, sdBF = 0.8,
              pmax = 0.17, sdPL = 0.25, sdBS = 0.9, sdPROG = 0.8, sdDOM = 0.30, sdPATH = 0.5,
              noise = 1.2)

as_vpop <- function(n = 600, seed = 1, incl_basdai = 4, incl_crp = 0,
                    vp = AS_VP) {
  set.seed(seed)
  m <- n * 3
  d <- data.frame(
    ID     = seq_len(m),
    D      = exp(rnorm(m, 0, vp$sdD)),
    CRPA   = vp$crpa * exp(rnorm(m, 0, vp$sdCRP)),
    BFLOOR = pmin(6, vp$bfloor * exp(rnorm(m, 0, vp$sdBF))),
    PMAX   = pmin(0.8, pmax(-0.3, rnorm(m, vp$pmax, vp$sdPL))),
    BSPAN  = 6.5 * exp(rnorm(m, -vp$sdBS^2 / 2, vp$sdBS)),
    AT     = 0.45 * exp(rnorm(m, -vp$sdPATH^2 / 2, vp$sdPATH)),
    A17    = 0.40 * exp(rnorm(m, -vp$sdPATH^2 / 2, vp$sdPATH)),
    PROG   = exp(rnorm(m, -vp$sdPROG^2 / 2, vp$sdPROG)),
    MS0    = rgamma(m, shape = 1.2, rate = 1.2 / 10))
  for (k in 1:4) d[[paste0("u", k)]] <- exp(rnorm(m, 0, vp$sdDOM))
  d$seed <- seed
  ## true baseline symptom burden (closed form, matches $MAIN)
  p <- AS_DEFAULT_PAR()
  ent <- d$D^(d$AT + d$A17); pg <- p$PGM + (1 - p$PGM) * ent
  d$SYM0 <- d$BFLOOR + d$BSPAN * (p$WE * ent + (1 - p$WE) * pg)
  d$CRP0 <- p$CRPH + d$CRPA * d$D
  ## screening visit (noisy) and inclusion
  scr <- pmin(10, d$SYM0 + rnorm(m, 0, vp$noise * 0.6))
  keep <- scr >= incl_basdai & d$CRP0 >= incl_crp & d$SYM0 <= 10
  d <- d[keep, ][seq_len(min(n, sum(keep))), ]
  d$ID <- seq_len(nrow(d))
  d
}
AS_DEFAULT_PAR <- function() {
  list(AT = 0.45, A17 = 0.40, PGM = 0.30, WE = 0.60, CRPH = 1.0)
}

## ------------------------------------------------------------- trial runner --
## Returns one row per patient with baseline and week-`week` domains, BASDAI,
## ASDAS and the composite responses.
as_trial <- function(mod, arm, vp, week = 12, par = list(), noise = AS_VP$noise,
                     seed = 11) {
  tend <- week * 7
  e    <- as_regimen(arm, days = tend + 1)
  pars <- c(as_arm_par(arm), par)
  idat <- vp[, c("ID", "D", "CRPA", "BFLOOR", "BSPAN", "AT", "A17", "PMAX", "PROG", "MS0")]
  out <- mod %>% .setp(pars) %>%
    mrgsim_df(idata = idat, events = e, tgrid = c(0, tend), obsonly = TRUE,
              maxsteps = 50000)
  b <- out[out$time == 0, ]; f <- out[out$time == tend, ]
  set.seed(seed + 1000 * week)
  n <- nrow(vp)
  dom <- function(S, ms, u, t) {
    x <- cbind(S * u[, 1], S * u[, 2], S * u[, 3], 0.85 * S * u[, 4] + 0.03 * ms)
    x <- x + matrix(rnorm(4 * n, 0, noise), n)
    x[] <- pmin(10, pmax(0, x)); x
  }
  U <- as.matrix(vp[, paste0("u", 1:4)])
  D0 <- dom(b$BASDAI, b$MSASSS, U); D1 <- dom(f$BASDAI, f$MSASSS, U)
  imp <- D0 - D1; rel <- imp / pmax(D0, 1e-6)
  n20 <- rowSums(rel >= 0.2 & imp >= 1)
  wor20 <- rowSums(-rel >= 0.2 & -imp >= 1)
  n40 <- rowSums(rel >= 0.4 & imp >= 2)
  ## ASAS20: >= 20 % and >= 1 unit in >= 3 domains, no worsening >= 20 % and
  ## >= 1 unit in the remaining one. ASAS40: >= 40 % and >= 2 units in >= 3,
  ## no worsening at all in the remaining one (Brandt 2004 / Anderson 2001).
  asas20 <- n20 >= 4 | (n20 == 3 & wor20 == 0)
  asas40 <- n40 >= 4 | (n40 == 3 & rowSums(imp < 0) == 0)
  bas0 <- pmin(10, b$BASDAI + rnorm(n, 0, noise * 0.6))
  bas1 <- pmin(10, pmax(0, f$BASDAI + rnorm(n, 0, noise * 0.6)))
  asdas <- function(dm, crp) 0.121 * dm[, 2] + 0.058 * dm[, 3] + 0.110 * dm[, 1] +
    0.073 * 0.5 * (dm[, 1] + dm[, 2]) / 2 + 0.579 * log(crp + 1)
  a0 <- asdas(D0, b$CRP); a1 <- asdas(D1, f$CRP)
  data.frame(ID = vp$ID, arm = arm, week = week,
             BASDAI0 = bas0, BASDAI = bas1, CRP0 = b$CRP, CRP = f$CRP,
             ASDAS0 = a0, ASDAS = a1, ASAS20 = asas20, ASAS40 = asas40,
             BASDAI50 = bas1 <= 0.5 * bas0,
             ASDAS_CII = (a0 - a1) >= 1.1, ASDAS_ID = a1 < 1.3,
             ENT0 = b$ENT, ENT = f$ENT, MSASSS0 = b$MSASSS, MSASSS = f$MSASSS,
             BMD0 = b$BMD, BMD = f$BMD)
}

as_rates <- function(tr) {
  tr %>% group_by(arm, week) %>% summarise(
    n = n(), BASDAI0 = mean(BASDAI0), dBASDAI = mean(BASDAI - BASDAI0),
    CRP0_med = median(CRP0), CRP_ratio = median(CRP / CRP0),
    ASDAS0 = mean(ASDAS0), dASDAS = mean(ASDAS - ASDAS0),
    ASAS20 = mean(ASAS20), ASAS40 = mean(ASAS40), BASDAI50 = mean(BASDAI50),
    ASDAS_CII = mean(ASDAS_CII), ASDAS_ID = mean(ASDAS_ID),
    ENT_ratio = mean(ENT / ENT0), .groups = "drop")
}

## Deterministic typical-patient trajectory (for plots and the Shiny app).
as_typical <- function(mod, arm, days = 364, par = list(), delta = 1) {
  mod %>% .setp(c(as_arm_par(arm), par)) %>%
    mrgsim_df(events = as_regimen(arm, days = days + 1), end = days,
              delta = delta, maxsteps = 50000) %>%
    mutate(arm = arm, week = time / 7)
}

## Long-term structural run: mean mSASSS trajectory over `years`.
as_structure <- function(mod, arm, vp, years = 8, par = list()) {
  days <- years * 365
  idat <- vp[, c("ID", "D", "CRPA", "BFLOOR", "BSPAN", "AT", "A17", "PMAX", "PROG", "MS0")]
  mod %>% .setp(c(as_arm_par(arm), par, PMAX = 0)) %>%
    mrgsim_df(idata = idat, events = as_regimen(arm, days = days + 1),
              tgrid = seq(0, days, by = 365), obsonly = TRUE, maxsteps = 2e6) %>%
    group_by(ID) %>% mutate(dMS = MSASSS - first(MSASSS)) %>% ungroup() %>%
    mutate(arm = arm, year = time / 365)
}
