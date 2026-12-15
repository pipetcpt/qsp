## ============================================================================
##  com_vp.R — virtual-population trial replication (added at v1.1 validation)
##  The deterministic scenarios give 0 % or 100 % cure. Trials report rates, so
##  each arm is replayed in N virtual patients that differ in debridement
##  quality, host competence, MIC, drug clearance and persister wake-up rate.
##  Common random numbers: within a trial, patient i is the same person in
##  every arm. Failure = >= 1 CFU left at the end of follow-up (therapy end +
##  365 d) — i.e. microbiological relapse or persistence.
## ============================================================================
if (!exists("mod")) suppressMessages(source("com_mrgsolve_model.R"))

vp_draw <- function(n = 200, seed = 2026, deblog = 3.0, sd_deb = 0.75) {
  set.seed(seed)
  data.frame(
    ID     = seq_len(n),
    DEBLOG = pmax(0, rnorm(n, deblog, sd_deb)),
    HOSTF  = pmin(1.5, exp(rnorm(n, 0, 0.30))),
    fMICA  = exp(rnorm(n, 0, 0.60)),
    fMICB  = exp(rnorm(n, 0, 0.60)),
    fCLA   = exp(rnorm(n, 0, 0.30)),
    fCLB   = exp(rnorm(n, 0, 0.30)),
    fWAKE  = exp(rnorm(n, 0, 0.40))
  )
}

## arm: list(A, B, doseA, iiA, doseB, iiB, ivA (TRUE = IV 1.5 h infusion),
##           weeks, surg = list(DEBSEQF, DEBPUSF, DEBICF, IMPREM, FLAPB), extra params)
vp_arm <- function(vp, arm) {
  m <- set_drugs(mod, arm$A, arm$B)
  p <- as.list(param(m))
  d <- arm$weeks * 7
  m <- do.call(param, c(list(m), list(TSURG = 2, SURGDUR = 0.25, TABX0 = 0,
                                      TABX1 = d), arm$surg, arm$extra))
  id <- data.frame(ID = vp$ID, DEBLOG = vp$DEBLOG * (arm$deb_scale %||% 1),
                   HOSTF = vp$HOSTF * (arm$extra$HOSTF %||% 1),
                   AEC50 = p$AEC50 * vp$fMICA, BEC50 = p$BEC50 * vp$fMICB,
                   ACL = p$ACL * vp$fCLA, BCL = p$BCL * vp$fCLB,
                   KWAKE = p$KWAKE * vp$fWAKE)
  ev <- list()
  cA <- if (isTRUE(arm$ivA)) "CENA" else "GUTA"
  nA <- floor(d / arm$iiA)
  ev[[1]] <- expand.grid(ID = vp$ID)
  ev[[1]] <- transform(ev[[1]], time = 0, amt = arm$doseA, ii = arm$iiA, addl = nA - 1,
                       cmt = CMTI[[cA]], evid = 1,
                       rate = if (isTRUE(arm$ivA)) arm$doseA / (1.5 / 24) else 0)
  if (arm$B != "none") {
    nB <- floor(d / arm$iiB)
    ev[[2]] <- transform(expand.grid(ID = vp$ID), time = 0, amt = arm$doseB,
                         ii = arm$iiB, addl = nB - 1, cmt = CMTI[["GUTB"]],
                         evid = 1, rate = 0)
  }
  ev <- do.call(rbind, ev); ev <- ev[order(ev$ID, ev$time), ]
  ## individual parameters go into the data set itself (mrgsim_d() does not
  ## apply an idata set given through ...)
  ev <- merge(ev, id, by = "ID"); ev <- ev[order(ev$ID, ev$time), ]
  out <- mrgsim_d(m, data = ev, end = d + 365, delta = 7,
                  add = disc_times(m, d + 365),
                  atol = 1e-8, rtol = 1e-8, maxsteps = 2e6, hmax = 0.5,
                  carry_out = character(0), output = "df")
  last <- out[!duplicated(out$ID, fromLast = TRUE), ]
  last$fail <- last$LBTOT > 0
  last$res  <- last$LBRES > 0
  last
}
`%||%` <- function(a, b) if (is.null(a)) b else a

vp_trials <- function(n = 200) {
  dair   <- list(DEBSEQF = 0.60, DEBPUSF = 0.95, DEBICF = 0.50, IMPREM = 0, FLAPB = 0.10)
  remove <- list(DEBSEQF = 0.90, DEBPUSF = 0.95, DEBICF = 0.80, IMPREM = 1, FLAPB = 0.15)
  mixed_frac_removed <- 0.5    # OVIVA / DATIPO: ~half the implants removed or exchanged

  res <- list()
  ## Zimmerli 1998 JAMA: DAIR, cipro+rif vs cipro+placebo, 3-6 months
  vp <- vp_draw(n, 1998, deblog = 3.0)
  zr <- vp_arm(vp, list(A = "levofloxacin", B = "rifampicin", doseA = 750, iiA = 1,
                        doseB = 450, iiB = 0.5, weeks = 12, surg = dair))
  zn <- vp_arm(vp, list(A = "levofloxacin", B = "none", doseA = 750, iiA = 1,
                        weeks = 12, surg = dair))
  res$zimmerli <- c(rif_cure = mean(!zr$fail), norif_cure = mean(!zn$fail))

  ## OVIVA 2019 NEJM: IV vs oral for the first 6 weeks (most got rifampicin)
  vp <- vp_draw(n, 2019, deblog = 3.5)
  half <- vp$ID <= n * mixed_frac_removed
  run_mix <- function(arm) {
    a <- vp_arm(vp[half, ], modifyList(arm, list(surg = remove)))
    b <- vp_arm(vp[!half, ], modifyList(arm, list(surg = dair)))
    rbind(a, b)
  }
  oi <- run_mix(list(A = "vancomycin", B = "rifampicin", doseA = 1250, iiA = 0.5, ivA = TRUE,
                     doseB = 450, iiB = 0.5, weeks = 6))
  oo <- run_mix(list(A = "levofloxacin", B = "rifampicin", doseA = 750, iiA = 1,
                     doseB = 450, iiB = 0.5, weeks = 6))
  res$oviva <- c(iv_fail = mean(oi$fail), oral_fail = mean(oo$fail))

  ## DATIPO 2021 NEJM: 6 vs 12 weeks, PJI (DAIR + one/two-stage)
  vp <- vp_draw(n, 2021, deblog = 3.5)
  half <- vp$ID <= n * mixed_frac_removed
  d6  <- run_mix(list(A = "levofloxacin", B = "rifampicin", doseA = 750, iiA = 1,
                      doseB = 450, iiB = 0.5, weeks = 6))
  d12 <- run_mix(list(A = "levofloxacin", B = "rifampicin", doseA = 750, iiA = 1,
                      doseB = 450, iiB = 0.5, weeks = 12))
  res$datipo <- c(fail6 = mean(d6$fail), fail12 = mean(d12$fail))

  ## Diabetic foot osteomyelitis, PAD: revascularisation vs none
  vp <- vp_draw(n, 2012, deblog = 3.0)
  pad <- list(A = "levofloxacin", B = "rifampicin", doseA = 750, iiA = 1, doseB = 450,
              iiB = 0.5, weeks = 6,
              surg = list(DEBSEQF = 0.80, DEBPUSF = 0.90, DEBICF = 0.60, IMPREM = 1,
                          FLAPB = 0.05), extra = list(PADSEV = 0.55, HOSTF = 0.65))
  p0 <- vp_arm(vp, pad)
  p1 <- vp_arm(vp, modifyList(pad, list(extra = list(PADSEV = 0.55, HOSTF = 0.65,
                                                     TREVASC = 3, REVASCB = 0.75))))
  res$dfo <- c(norevasc_fail = mean(p0$fail), revasc_fail = mean(p1$fail))
  res
}

if (sys.nframe() == 0) print(vp_trials())
