## =============================================================================
##  ctcl_calibration.R — how the v2 parameters were fitted (provenance script)
##
##  Rscript ctcl_calibration.R stages    # stage set points (KSKF, IMMF)
##  Rscript ctcl_calibration.R history   # natural history (KEVO, HDIS, HD50)
##  Rscript ctcl_calibration.R drugs     # one potency per drug, one trial each
##
##  The fitted numbers are hard-coded in ctcl_mrgsolve_model.R; this script
##  reproduces them (to bisection tolerance) and is not needed to run the model.
## =============================================================================
source("ctcl_mrgsolve_model.R")
options(width = 200)

## ---------------------------------------------------------------- virtual pops
CTCL_VPS <- list(
  mavoric = function(n = 60) ctcl_vp(n, c(IB = 0.15, IIB = 0.25, IIIB = 0.10, IVA1 = 0.40, IVA2 = 0.10), 2026, refractory = TRUE),
  alcanza = function(n = 60) ctcl_vp(n, c(IB = 0.30, IIA = 0.10, IIB = 0.40, IIIB = 0.10, IVA1 = 0.10), 2027, cd30_min = 0.10, refractory = TRUE),
  refract = function(n = 60) ctcl_vp(n, c(IB = 0.20, IIA = 0.10, IIB = 0.35, IIIB = 0.15, IVA1 = 0.20), 2028, refractory = TRUE),
  advanced = function(n = 60) ctcl_vp(n, c(IIB = 0.45, IIIA = 0.10, IIIB = 0.15, IVA1 = 0.20, IVA2 = 0.05, IVB = 0.05), 2029, refractory = TRUE),
  early   = function(n = 60) ctcl_vp(n, c(IA = 0.30, IB = 0.60, IIA = 0.10), 2030),
  plaque  = function(n = 60) ctcl_vp(n, c(IB = 0.80, IIA = 0.20), 2031),
  tseb    = function(n = 60) ctcl_vp(n, c(IB = 0.40, IIB = 0.45, IIIA = 0.15), 2032),
  sezary  = function(n = 60) ctcl_vp(n, c(IVA1 = 0.80, IVA2 = 0.20), 2033))

## One row per fitted potency: parameter, VP, regimen, endpoint, target, source
CTCL_FITS <- list(
  list(par = "KTRMOG",  vp = "mavoric",  ev = function(r) ev_mogamulizumab(75, 546), end = 546, ep = "skin",    target = 0.42,  src = "MAVORIC mogamulizumab skin ORR (Kim 2018)"),
  list(par = "EVOR",    vp = "mavoric",  ev = function(r) ev_vorinostat(546),        end = 546, ep = "skin",    target = 0.16,  src = "MAVORIC vorinostat skin ORR (Kim 2018)"),
  list(par = "KADCC",   vp = "mavoric",  ev = function(r) ev_mogamulizumab(75, 546), end = 546, ep = "blood",   target = 0.68,  src = "MAVORIC mogamulizumab blood ORR (Kim 2018)"),
  list(par = "KBVKILL", vp = "alcanza",  ev = function(r) ev_brentuximab(75, 16),    end = 546, ep = "global4", target = 0.50,  src = "ALCANZA MF ORR4 (Prince 2017)"),
  list(par = "EROM",    vp = "refract",  ev = function(r) ev_romidepsin(1.85, 12),   end = 546, ep = "global",  target = 0.34,  src = "Whittaker 2010 ORR"),
  list(par = "EBEX",    vp = "advanced", ev = function(r) ev_bexarotene(1.85, 546),  end = 546, ep = "global",  target = 0.45,  src = "Duvic 2001 JCO advanced, 300 mg/m2"),
  list(par = "EGEM",    vp = "advanced", ev = function(r) ev_gemcitabine(1.85, 6),   end = 365, ep = "global",  target = 0.68,  src = "Duvic 2006 gemcitabine ORR"),
  list(par = "EIFNK",   vp = "early",    ev = function(r) ev_interferon(365),        end = 365, ep = "global",  target = 0.55,  src = "Olsen 2003 interferon review"),
  list(par = "EUVB",    vp = "early",    ev = function(r) ev_nbuvb(180),             end = 365, ep = "global",  target = 0.75,  src = "nbUVB early-stage ORR (Phan 2019 meta-analysis)"),
  list(par = "EMTX",    vp = "plaque",   ev = function(r) ev_methotrexate(365),      end = 365, ep = "global",  target = 0.33,  src = "Zackheim 2003 low-dose MTX ORR"),
  list(par = "ETSEBK",  vp = "tseb",     ev = function(r) ev_tseb(12, 12),           end = 365, ep = "skin",    target = 0.88,  src = "Hoppe 2015 low-dose TSEB ORR"))

## Exposure amplitudes in arbitrary units (fitted the same way, by bisection on
## the event amount): chlormethine 0.175 /day (early VP, ORR 47%, Lessin 2013),
## ECP 0.756 per session (sezary VP, ORR 55%, Scarisbrick 2008).
## Mogamulizumab rash: KMARP 0.00289 (mavoric VP, grade>=1 incidence 24%).

ctcl_fit_rate <- function(f, value, n = 60) {
  vp <- CTCL_VPS[[f$vp]](n)
  m  <- do.call(param, c(list(ctcl_mod), stats::setNames(list(value), f$par)))
  r  <- ctcl_vp_run(vp, f$ev, end = f$end, mod = m)
  ctcl_orr(r)[[f$ep]]
}

ctcl_fit_one <- function(f, lo, hi, iter = 9, n = 60) {
  for (i in seq_len(iter)) {
    mid <- sqrt(lo * hi)                          # bisection on the log scale
    if (ctcl_fit_rate(f, mid, n) < f$target) lo <- mid else hi <- mid
  }
  v <- sqrt(lo * hi)
  data.frame(par = f$par, value = signif(v, 3), rate = ctcl_fit_rate(f, v, n),
             target = f$target, source = f$src)
}

CTCL_FIT_BRACKETS <- list(KTRMOG = c(0.01, 3), EVOR = c(0.002, 0.2), KADCC = c(0.005, 0.5), KBVKILL = c(0.01, 1),
                          EROM = c(0.01, 1), EBEX = c(0.002, 0.3), EGEM = c(0.01, 1),
                          EIFNK = c(0.001, 0.3), EUVB = c(0.005, 0.5), EMTX = c(0.002, 0.3),
                          ETSEBK = c(0.005, 0.5))

if (sys.nframe() == 0L) {
  what <- commandArgs(TRUE)[1] %||% "drugs"
  if (what == "drugs") {
    only <- commandArgs(TRUE)[-1]
    fits <- if (length(only)) Filter(function(f) f$par %in% only, CTCL_FITS) else CTCL_FITS
    res <- do.call(rbind, lapply(fits, function(f) {
      b <- CTCL_FIT_BRACKETS[[f$par]]; r <- ctcl_fit_one(f, b[1], b[2]); print(r); r }))
    print(res, row.names = FALSE)
  }
  if (what == "history") {
    tgt <- c(IA = .98, IB = .89, IIA = .89, IIB = .56, IIIA = .57, IIIB = .48, IVA1 = .41, IVA2 = .23, IVB = .18)
    pts <- lapply(names(tgt), ctcl_patient); names(pts) <- names(tgt)
    f <- function(lp) sapply(pts, function(p) {
      x <- as.data.frame(mrgsim(param(p$mod, KEVO = exp(lp[1]), HDIS = exp(lp[2]), HD50 = exp(lp[3])),
                                end = 1825, delta = 1825)); x$DSS[2] })
    o <- optim(log(c(3.5e-4, 3e-5, 20)), function(lp) sum((f(lp) - tgt)^2), control = list(maxit = 120))
    cat("KEVO, HDIS, HD50 =", signif(exp(o$par), 3), "\n")
    print(round(rbind(model = f(o$par), Agar2010_DSS5y = tgt), 3))
  }
  if (what == "stages") {
    ## target skin burden (1e9 cells) and lesion density per stage
    tg <- list(IA = c(0.30, 0.30), IB = c(1.3, 0.35), IIA = c(1.5, 0.35), IIB = c(2.5, 0.62),
               IIIA = c(10, 0.35), IIIB = c(10, 0.35), IVA1 = c(7, 0.40))
    for (s in names(tg)) {
      t <- tg[[s]]; K <- t[1] / t[2] / 20
      g <- function(im) {
        sd <- ctcl_stage_def(s); sd$KSKF <- K; sd$IMMF <- im
        m <- do.call(param, c(list(ctcl_mod), .stage_par(sd, sd$kind), list(KEVO = 0)))
        st <- .last_state(mrgsim(param(m, CLAMP = 1), end = 400, delta = 400), m)
        st <- .last_state(mrgsim(.with_init(param(m, CLAMP = 0), st), end = 21900, delta = 21900), m)
        st$NSK + st$NSKR + st$NTR - t[1]
      }
      lo <- 0.05; hi <- 3
      for (i in 1:34) { mid <- (lo + hi) / 2; if (g(mid) > 0) lo <- mid else hi <- mid }
      cat(sprintf("%-5s KSKF = %.4f  IMMF = %.4f\n", s, K, (lo + hi) / 2))
    }
  }
}
