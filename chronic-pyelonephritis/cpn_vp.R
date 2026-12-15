## ============================================================================
##  Chronic pyelonephritis QSP — virtual population, parameter fits and trial
##  replications (v2 validation, 2026-12-15)
##
##      Rscript cpn_vp.R            # replicate the trials with the stored fits
##      CPN_FIT=TRUE Rscript cpn_vp.R   # re-derive the four fitted parameters
##
##  Three parameters are fitted, one per anchor:
##    H0    baseline colonisation hazard  <- RIVUR 2014 placebo recurrence 25.4 %
##    KSEL  resistance selection rate     <- RIVUR 2014 resistant recurrence
##                                           isolates, prophylaxis arm 63 %
##    KSA   acute scar formation          <- Shaikh 2010 meta-analysis, renal
##                                           scarring after a first febrile UTI
##  Everything else (PK, antibiotic PD, inflammation, fibrosis, nephron loss)
##  is structural or taken from a source, and the remaining trials below are
##  held out.
## ============================================================================
suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})
if (!exists("mod")) source("cpn_mrgsolve_model.R")

FIT <- identical(toupper(Sys.getenv("CPN_FIT", "FALSE")), "TRUE")

## ---------------------------------------------------------------------------
## Virtual population
## ---------------------------------------------------------------------------
## Paediatric cohort: children 2-71 months after a first febrile UTI with
## grade I-IV VUR (RIVUR 2014, Table 1: grade I 14 %, II 42 %, III 38 %,
## IV 6 %).  Adult cohort: women with acute pyelonephritis, no reflux
## (Talan 2000, Sandberg 2012).
make_vp <- function(n = 300, cohort = c("paediatric", "adult"), seed = 20261215) {
  cohort <- match.arg(cohort)
  set.seed(seed)
  vurg <- if (cohort == "paediatric")
    sample(1:4, n, replace = TRUE, prob = c(0.14, 0.42, 0.38, 0.06)) else rep(0, n)
  data.frame(
    ID    = seq_len(n),
    VURG  = vurg,
    ## scarring susceptibility and clearance efficiency: log-normal, CV ~45 %
    SCARS = exp(rnorm(n, 0, 0.45)),
    IMMC  = exp(rnorm(n, 0, 0.18)),
    RISK  = exp(rnorm(n, 0, 0.35)),
    RESID = rbinom(n, 1, if (cohort == "paediatric") 0.25 else 0.08) *
            runif(n, 0.3, 1),
    ## days from the start of symptoms to the first effective dose
    delay = pmin(7, pmax(0.5, rlnorm(n, log(2), 0.55))),
    ## strain: 19 % trimethoprim-resistant (RIVUR placebo-arm isolates),
    ## 5 % ciprofloxacin-resistant (community E. coli, non-ESBL)
    TMPR  = rbinom(n, 1, 0.19),
    CIPR  = rbinom(n, 1, 0.05),
    inoc  = runif(n, 4.5, 6.5)
  )
}

## One virtual patient, one regimen.  `ppx` is "none", "nitro" or "tmp".
## `res_from` says which drug the single RES state stands for: the model
## carries one resistant fraction, so a run is set up either for the
## trimethoprim or for the ciprofloxacin resistance of the strain.
sim_one <- function(row, regimen = "cip7", ppx = "none", ppx_days = 730,
                    end = 730, delta = 7, extra = list(), res_from = NULL) {
  if (is.null(res_from))
    res_from <- if (ppx == "tmp" || regimen == "tmp14") "tmp" else "cip"
  res0 <- if (res_from == "tmp") ifelse(row$TMPR == 1, 0.9, 0.02)
          else ifelse(row$CIPR == 1, 0.9, 0.02)
  pars <- c(list(VURG = row$VURG, SCARS = row$SCARS, IMMC = row$IMMC,
                 RISK = row$RISK, RESID = row$RESID, RES0 = res0), extra)
  m  <- do.call(setp, c(list(mod), pars))
  st <- presenting_state(m, lead = row$delay, logcfu = row$inoc)
  ev <- switch(regimen,
    none  = ev_none(),
    cip7  = dose_cipro(500, 2, 0, 7),
    cip14 = dose_cipro(500, 2, 0, 14),
    tmp14 = dose_tmp(160, 2, 0, 14))
  if (ppx == "nitro") ev <- c(ev, ppx_nitro(100, 14, ppx_days))
  if (ppx == "tmp")   ev <- c(ev, ppx_tmp(40, 14, ppx_days))
  o <- as.data.frame(run_scn(m, ev, end = end, delta = delta, init_state = st))
  erad_d <- if (any(o$ERAD > 0.5)) min(o$time[o$ERAD > 0.5]) else NA_real_
  ## resistance *at the moment of the recurrence*: the isolate cultured at a
  ## breakthrough episode, weighted by when breakthroughs happen (-dS), not the
  ## resistance carried by the whole cohort at the end of follow-up
  dS <- -diff(o$SURV)
  rr <- if (sum(dS) > 0) sum(dS * (head(o$RES, -1) > 0.5)) / sum(dS) else NA_real_
  data.frame(ID = row$ID, VURG = row$VURG,
             scar0   = st[["SCAR"]],
             scar_end = o$SCAR[nrow(o)],
             dscar   = o$SCAR[nrow(o)] - st[["SCAR"]],
             erad_d  = erad_d,
             erad14  = as.numeric(!is.na(erad_d) && erad_d <= 14),
             fever_d = sum(o$FEVER) * delta,
             crp_max = max(o$CRP),
             recur_p = 1 - o$SURV[nrow(o)],
             res_end = o$RES[nrow(o)],
             res_recur = rr,
             gfr_end = o$GFR[nrow(o)])
}

## parallel over the virtual population when more than one core is available
NCORE <- max(1L, min(parallel::detectCores(), 8L))
vp_lapply <- function(X, FUN, ...) {
  if (NCORE > 1L && .Platform$OS.type == "unix")
    parallel::mclapply(X, FUN, ..., mc.cores = NCORE) else lapply(X, FUN, ...)
}

sim_vp <- function(vp, ...) {
  bind_rows(vp_lapply(split(vp, vp$ID), function(r) sim_one(r, ...)))
}

## A new episode in those who recur: re-inoculate at a time drawn from the
## model's own hazard, and look at the scar it leaves.
sim_recurrence <- function(vp, ppx = "none", ppx_days = 730, end = 730) {
  bind_rows(vp_lapply(split(vp, vp$ID), function(r) {
    res0 <- if (ppx == "tmp") ifelse(r$TMPR == 1, 0.9, 0.02) else
            ifelse(r$CIPR == 1, 0.9, 0.02)
    m  <- setp(mod, VURG = r$VURG, SCARS = r$SCARS, IMMC = r$IMMC,
               RISK = r$RISK, RESID = r$RESID, RES0 = res0)
    st <- presenting_state(m, lead = r$delay, logcfu = r$inoc)
    ev <- dose_cipro(500, 2, 0, 7)
    if (ppx == "nitro") ev <- c(ev, ppx_nitro(100, 14, ppx_days))
    if (ppx == "tmp")   ev <- c(ev, ppx_tmp(40, 14, ppx_days))
    ## recurrent episode half-way through follow-up, treated after the same
    ## delay (children with a recurrence present again febrile)
    ev <- c(ev, inoculate(365, r$inoc), dose_cipro(500, 2, 365 + r$delay, 7))
    o  <- as.data.frame(run_scn(m, ev, end = end, delta = 7, init_state = st))
    i365 <- which.min(abs(o$time - 365))
    data.frame(ID = r$ID, dscar_recur = o$SCAR[nrow(o)] - o$SCAR[i365],
               recur_p = 1 - o$SURV[nrow(o)], res_end = o$RES[nrow(o)])
  }))
}

## ---------------------------------------------------------------------------
## Trial anchors
## ---------------------------------------------------------------------------
anchors <- tribble(
  ~key,          ~trial,                                  ~endpoint,                                  ~obs,
  "RIVUR_pbo",   "RIVUR 2014 (NEJM 370:2367)",            "recurrent febrile/symptomatic UTI, 2 y, placebo (%)",        25.4,
  "RIVUR_ppx",   "RIVUR 2014 (NEJM 370:2367)",            "recurrent febrile/symptomatic UTI, 2 y, TMP-SMX (%)",        12.8,
  "RIVUR_res",   "RIVUR 2014 (NEJM 370:2367)",            "TMP-SMX-resistant isolate at recurrence, prophylaxis (%)",   63.0,
  "SHAIKH_scar", "Shaikh 2010 (Pediatrics 126:1084)",     "renal scarring after a first febrile UTI (%)",               15.0,
  ## ---- held out ----
  "RIVUR_scar_p","RIVUR 2014 (NEJM 370:2367)",            "new renal scarring, 2 y, placebo (%)",                       11.9,
  "RIVUR_scar_x","RIVUR 2014 (NEJM 370:2367)",            "new renal scarring, 2 y, TMP-SMX (%)",                        8.2,
  "RIVUR_res_p", "RIVUR 2014 (NEJM 370:2367)",            "TMP-SMX-resistant isolate at recurrence, placebo (%)",       19.0,
  "PRIVENT",     "Craig 2009 PRIVENT (NEJM 361:1748)",    "symptomatic UTI at 12 months, TMP-SMX vs placebo (%)",       13.0,
  "PRIVENT_pbo", "Craig 2009 PRIVENT (NEJM 361:1748)",    "symptomatic UTI at 12 months, placebo (%)",                  19.0,
  "SWEDISH_px",  "Brandstrom 2010 (J Urol 184:286)",      "new scarring at 2 y, grade III-IV girls, prophylaxis (%)",    8.0,
  "SWEDISH_su",  "Brandstrom 2010 (J Urol 184:286)",      "new scarring at 2 y, grade III-IV girls, surveillance (%)",  19.0,
  "TALAN_cip",   "Talan 2000 (JAMA 283:1583)",            "bacteriological cure, ciprofloxacin 7 d (%)",                99.0,
  "TALAN_tmp",   "Talan 2000 (JAMA 283:1583)",            "bacteriological cure, TMP-SMX 14 d (%)",                     89.0,
  "TALAN_tmpR",  "Talan 2000 (JAMA 283:1583)",            "bacteriological cure, TMP-SMX 14 d, resistant strain (%)",   50.0,
  "SANDBERG_7",  "Sandberg 2012 (Lancet 380:484)",        "clinical cure, ciprofloxacin 7 d (%)",                       97.0,
  "SANDBERG_14", "Sandberg 2012 (Lancet 380:484)",        "clinical cure, ciprofloxacin 14 d (%)",                      96.0,
  "DEFERV",      "Behr 1996 / Talan 2000",                "afebrile within 72 h on effective therapy (%)",              90.0,
  "NITRO_RR",    "Albert 2004 (Cochrane CD001209)",       "rate ratio of recurrence, antibiotic prophylaxis vs placebo", 0.21
)

## ---------------------------------------------------------------------------
## Fits
## ---------------------------------------------------------------------------
fit_params <- function(n = 200) {
  vp <- make_vp(n, "paediatric")
  ## 1. H0 from the RIVUR placebo arm
  f1 <- function(h0) {
    r <- sim_vp(vp, regimen = "cip7", ppx = "none", extra = list(H0 = h0))
    100 * mean(r$recur_p) - 25.4
  }
  h0 <- uniroot(f1, c(1e-4, 3e-3), tol = 1e-6)$root
  message(sprintf("H0   = %.6f", h0))
  ## 2. KSEL from the resistance carried by breakthrough isolates.
  ##    EPPX is NOT fitted: with both free, the pair is only weakly identified
  ##    (any loss of prophylactic efficacy can be attributed either to a lower
  ##    EPPX or to faster selection).  EPPX is fixed at 0.95, i.e. an inhibitory
  ##    urinary concentration almost abolishes the colonisation hazard while it
  ##    lasts, and the RIVUR prophylaxis arm is then a prediction, not a fit.
  eppx <- as.list(param(mod))$EPPX
  f3 <- function(k) {
    r <- sim_vp(vp, regimen = "cip7", ppx = "tmp",
                extra = list(H0 = h0, EPPX = eppx, KSEL = k))
    100 * mean(r$res_recur, na.rm = TRUE) - 63.0
  }
  ksel <- uniroot(f3, c(0.002, 0.25), tol = 1e-5)$root
  message(sprintf("KSEL = %.4f (EPPX fixed at %.2f)", ksel, eppx))
  ## 4. KSA from scarring after a treated first febrile UTI
  f4 <- function(k) {
    r <- sim_vp(vp, regimen = "cip7", ppx = "none", end = 180,
                extra = list(H0 = h0, EPPX = eppx, KSEL = ksel, KSA = k))
    100 * mean(r$dscar >= 0.05) - 15.0
  }
  ksa <- uniroot(f4, c(0.002, 0.25), tol = 1e-6)$root
  message(sprintf("KSA  = %.5f", ksa))
  c(H0 = h0, KSEL = ksel, KSA = ksa)
}

## ---------------------------------------------------------------------------
## Replication of every anchor with the stored parameters
## ---------------------------------------------------------------------------
replicate_trials <- function(n = 200) {
  ped <- make_vp(n, "paediatric")
  adu <- make_vp(n, "adult")

  r_pbo <- sim_vp(ped, regimen = "cip7", ppx = "none")
  ## the RIVUR resistance endpoint is about TMP-SMX susceptibility of the
  ## breakthrough isolate, in both arms
  r_pbo_t <- sim_vp(ped, regimen = "cip7", ppx = "none", res_from = "tmp")
  r_ppx <- sim_vp(ped, regimen = "cip7", ppx = "tmp")
  r_nit <- sim_vp(ped, regimen = "cip7", ppx = "nitro")
  r_180 <- sim_vp(ped, regimen = "cip7", ppx = "none", end = 180)
  r_365p<- sim_vp(ped, regimen = "cip7", ppx = "none", end = 365)
  r_365x<- sim_vp(ped, regimen = "cip7", ppx = "tmp", ppx_days = 365, end = 365)
  rec_p <- sim_recurrence(ped, ppx = "none")
  rec_x <- sim_recurrence(ped, ppx = "tmp")

  ## Swedish reflux trial: girls with grade III-IV only
  sw  <- ped[ped$VURG >= 3, ]
  sw_x <- sim_recurrence(sw, ppx = "tmp")
  sw_s <- sim_recurrence(sw, ppx = "none")

  ## adults
  a_cip7  <- sim_vp(adu, regimen = "cip7",  ppx = "none", end = 42, delta = 1)
  a_cip14 <- sim_vp(adu, regimen = "cip14", ppx = "none", end = 42, delta = 1)
  a_tmp   <- sim_vp(adu, regimen = "tmp14", ppx = "none", end = 42, delta = 1)
  adu_r   <- adu; adu_r$TMPR <- 1
  a_tmpR  <- sim_vp(adu_r, regimen = "tmp14", ppx = "none", end = 42, delta = 1)

  pred <- c(
    RIVUR_pbo    = 100 * mean(r_pbo$recur_p),
    RIVUR_ppx    = 100 * mean(r_ppx$recur_p),
    RIVUR_res    = 100 * mean(r_ppx$res_recur, na.rm = TRUE),
    SHAIKH_scar  = 100 * mean(r_180$dscar >= 0.05),
    RIVUR_scar_p = 100 * mean(rec_p$recur_p * (rec_p$dscar_recur >= 0.05)),
    RIVUR_scar_x = 100 * mean(rec_x$recur_p * (rec_x$dscar_recur >= 0.05)),
    RIVUR_res_p  = 100 * mean(r_pbo_t$res_recur, na.rm = TRUE),
    PRIVENT      = 100 * mean(r_365x$recur_p),
    PRIVENT_pbo  = 100 * mean(r_365p$recur_p),
    SWEDISH_px   = 100 * mean(sw_x$recur_p * (sw_x$dscar_recur >= 0.05)),
    SWEDISH_su   = 100 * mean(sw_s$recur_p * (sw_s$dscar_recur >= 0.05)),
    TALAN_cip    = 100 * mean(a_cip7$erad14),
    TALAN_tmp    = 100 * mean(a_tmp$erad14),
    TALAN_tmpR   = 100 * mean(a_tmpR$erad14),
    SANDBERG_7   = 100 * mean(a_cip7$erad14),
    SANDBERG_14  = 100 * mean(a_cip14$erad14),
    DEFERV       = 100 * mean(a_cip7$fever_d <= 3),
    NITRO_RR     = mean(r_nit$recur_p) / mean(r_pbo$recur_p)
  )
  out <- anchors %>% mutate(pred = round(pred[key], 1),
                            ratio = round(pred / obs, 2),
                            fitted = key %in% c("RIVUR_pbo", "RIVUR_res",
                                                "SHAIKH_scar"))
  out
}

if (sys.nframe() == 0L) {
  if (FIT) {
    p <- fit_params(150)
    cat("\nFitted parameters (paste into cpn_mrgsolve_model.R $PARAM):\n")
    print(round(p, 6))
    mod <- setp(mod, H0 = p[["H0"]], KSEL = p[["KSEL"]], KSA = p[["KSA"]])
  }
  tab <- replicate_trials(200)
  cat("\n=== Trial replication (model vs observed) ===\n")
  print(as.data.frame(tab[, c("key", "endpoint", "obs", "pred", "ratio", "fitted")]),
        right = FALSE)
  write.csv(tab, "cpn_vp_results.csv", row.names = FALSE)
}
