## =============================================================================
## aps_sim.R — driver for the antiphospholipid syndrome QSP model (v2)
## 항인지질항체 증후군 QSP 모델 — 시나리오 · 가상 임상시험 · 분석
##
## THIS FILE IS THE SOURCE OF EVERY NUMBER IN README.md AND IN THE VALIDATION
## REPORT.  It loads aps_mrgsolve_model.R with mrgsolve and runs it; nothing is
## transcribed from the literature or from a second implementation.
##
##   source("aps_sim.R")
##   mod  <- aps_model()                    # typical patient (ETAs zeroed)
##   out  <- sim_scenario(mod, "WARFARIN")
##   pop  <- vpop(400)                      # one shared virtual population
##   res  <- run_all()                      # every analysis (~1 min)
##
## Two mrgsolve facts this driver is built around:
##   1. mread()'s second positional argument is the PROJECT DIRECTORY; the file
##      must be passed as `file =`.
##   2. mrgsolve draws ETAs from $OMEGA for every ID, so a "typical patient" run
##      needs zero_re().  Virtual populations are therefore built explicitly as
##      an idata set, which also makes the SAME population reusable across arms.
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

APS_DIR <- local({
  if (file.exists("aps_mrgsolve_model.R")) return(normalizePath("."))
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  d <- if (length(f)) dirname(f[1]) else "."
  if (file.exists(file.path(d, "aps_mrgsolve_model.R"))) normalizePath(d)
  else normalizePath(".")
})
APS_MODEL_FILE <- "aps_mrgsolve_model.R"

## The model is compiled once per session and cached: re-reading it in every
## analysis is slow and, when two R sessions share the build directory, can
## leave a session holding a shared object that has been rebuilt underneath it.
.APS_CACHE <- new.env(parent = emptyenv())
aps_model <- function(typical = TRUE, dir = APS_DIR) {
  key <- paste0("m_", dir)
  if (is.null(.APS_CACHE[[key]]))
    .APS_CACHE[[key]] <- mread(model = "aps", project = dir,
                               file = APS_MODEL_FILE, quiet = TRUE)
  m <- .APS_CACHE[[key]]
  if (typical) zero_re(m) else m
}

## Compartment numbers follow the order of $CMT.
CMT <- c(WG = 1, WC = 2, CF = 3, LD = 4, LC = 5, HG = 6, HC = 7, RG = 8,
         RC = 9, AG = 10, AC = 11, COX1 = 12, XC = 13, XP = 14, EC = 15,
         EP = 16, SC_ = 17)

## Oral/SC drugs have fast kinetics on a daily clock, so the output grid is
## refined while drug is on board.
grid_fine <- function(tend, dt = 1 / 48) c(tgrid(0, tend, 1), tgrid(0, tend, dt))

## ---------------------------------------------------------------------------
## dosing regimen builders  (amounts are what the patient is given; absorption
## applies bioavailability on transfer out of the depot)
## ---------------------------------------------------------------------------
## combine several event objects into one (ev objects are S4; rbind() on them
## fails, so they are combined as data frames and converted back)
ev_add <- function(...) {
  es <- Filter(Negate(is.null), list(...))
  if (!length(es)) return(NULL)
  d <- dplyr::bind_rows(lapply(es, as.data.frame))
  as.ev(d[order(d$time), , drop = FALSE])
}

ev_warfarin   <- function(dose = 5,   tend = 3650, start = 0)
  ev(time = start, amt = dose, cmt = CMT["WG"], ii = 1, addl = ceiling(tend - start))
ev_enoxaparin <- function(mg = 40,    tend = 280, start = 0, q = 1)
  ev(time = start, amt = mg * 100, cmt = CMT["LD"], ii = q,
     addl = ceiling((tend - start) / q))        # 1 mg enoxaparin = 100 anti-Xa IU
ev_hcq        <- function(dose = 400, tend = 3650, start = 0)
  ev(time = start, amt = dose, cmt = CMT["HG"], ii = 1, addl = ceiling(tend - start))
ev_rivaroxaban<- function(dose = 20,  tend = 3650, start = 0)
  ev(time = start, amt = dose, cmt = CMT["RG"], ii = 1, addl = ceiling(tend - start))
ev_aspirin    <- function(dose = 81,  tend = 3650, start = 0)
  ev(time = start, amt = dose, cmt = CMT["AG"], ii = 1, addl = ceiling(tend - start))
ev_rituximab  <- function(dose = 1000, times = c(0, 14))   # RITAPS: 1000 mg d1, d15
  do.call(ev_add, lapply(times, function(t)
    ev(time = t, amt = dose, cmt = CMT["XC"], rate = dose / 0.25)))
ev_eculizumab <- function(tend = 56, start = 0)            # CAPS registry regimen
  ev_add(ev(time = start, amt = 900, cmt = CMT["EC"], ii = 7, addl = 3,
            rate = 900 / 0.17),
         ev(time = start + 28, amt = 1200, cmt = CMT["EC"], ii = 14,
            addl = max(0, floor((tend - start - 28) / 14)), rate = 1200 / 0.17))
ev_sirolimus  <- function(dose = 2, tend = 4380, start = 0)
  ev(time = start, amt = dose, cmt = CMT["SC_"], ii = 1, addl = ceiling(tend - start))

## ---------------------------------------------------------------------------
## scenarios
## ---------------------------------------------------------------------------
SCENARIOS <- list(
  UNTREATED   = list(label = "Untreated triple-positive APS",
                     ev = function(tend) NULL, par = list()),
  ASPIRIN     = list(label = "Aspirin 81 mg daily",
                     ev = function(tend) ev_aspirin(81, tend), par = list()),
  WARFARIN    = list(label = "Warfarin, INR target 2.0-3.0",
                     ev = function(tend) ev_warfarin(5, tend), par = list()),
  WARF_HIGH   = list(label = "Warfarin, INR target 3.0-4.0",
                     ev = function(tend) ev_warfarin(7.3, tend), par = list()),
  WARF_ASA    = list(label = "Warfarin (INR 2-3) + aspirin 81 mg",
                     ev = function(tend) ev_add(ev_warfarin(5, tend), ev_aspirin(81, tend)), par = list()),
  RIVAROXABAN = list(label = "Rivaroxaban 20 mg daily",
                     ev = function(tend) ev_rivaroxaban(20, tend), par = list()),
  HCQ_WARF    = list(label = "Warfarin + hydroxychloroquine 400 mg",
                     ev = function(tend) ev_add(ev_warfarin(5, tend), ev_hcq(400, tend)), par = list()),
  HCQ_ALONE   = list(label = "Hydroxychloroquine 400 mg + standard care",
                     ev = function(tend) ev_add(ev_hcq(400, tend), ev_aspirin(81, tend)), par = list()),
  LMWH        = list(label = "Enoxaparin 40 mg SC daily",
                     ev = function(tend) ev_enoxaparin(40, tend), par = list()),
  LMWH_ASA    = list(label = "Enoxaparin 40 mg + aspirin 81 mg (obstetric)",
                     ev = function(tend) ev_add(ev_enoxaparin(40, tend), ev_aspirin(81, tend)), par = list()),
  RITUXIMAB   = list(label = "Rituximab 1000 mg x2 + warfarin",
                     ev = function(tend) ev_add(ev_rituximab(), ev_warfarin(5, tend)), par = list()),
  ECULIZUMAB  = list(label = "Eculizumab + anticoagulation (CAPS)",
                     ev = function(tend) ev_add(ev_eculizumab(tend), ev_enoxaparin(100, tend)), par = list()),
  ECU_RESCUE  = list(label = "Eculizumab started on day 10 (CAPS rescue)",
                     ev = function(tend) ev_add(ev_eculizumab(tend, start = 10),
                                                ev_enoxaparin(100, tend)), par = list()),
  SIROLIMUS   = list(label = "Sirolimus 2 mg daily (APS nephropathy)",
                     ev = function(tend) ev_add(ev_sirolimus(2, tend), ev_warfarin(5, tend)), par = list())
)

sim_scenario <- function(mod, scenario, tend = 3650, par = list(),
                         fine = FALSE, idata = NULL, delta = 1, times = NULL) {
  sc <- SCENARIOS[[scenario]]
  if (is.null(sc)) stop("unknown scenario: ", scenario)
  p <- modifyList(sc$par, par)
  m <- if (length(p)) param(mod, p) else mod
  e <- sc$ev(tend)
  ## Population runs only need the days that are read out; carrying a daily
  ## grid for hundreds of subjects over ten years is pure cost.
  tg <- if (!is.null(times)) tgrid(start = 0, end = 0, delta = 1, add = times)
        else if (fine) grid_fine(tend) else tgrid(0, tend, delta)
  args <- list(x = m, tgrid = tg, recsort = 3)
  if (!is.null(e))     args$events <- e
  if (!is.null(idata)) args$idata <- idata
  out <- as.data.frame(do.call(mrgsim, args))
  out$scenario <- scenario
  out
}

## ---------------------------------------------------------------------------
## virtual population
##   One population, reused across arms, so differences between arms are the
##   treatment and not the sample.  Draws are from the model's own $OMEGA.
## ---------------------------------------------------------------------------
vpop <- function(n = 400, seed = 20261212, triple = 1, prior = 1,
                 p_art = 0.40, p_sle = 0.35, p_male = 0.20, p_vterf = 0.25) {
  set.seed(seed)
  om <- as.matrix(omat(aps_model(typical = FALSE))@data[[1]])
  e  <- MASS::mvrnorm(n, mu = rep(0, 3), Sigma = om)
  data.frame(
    ID       = seq_len(n),
    EAPL     = e[, 1],
    EHAZ     = e[, 2],
    EWARF    = e[, 3],
    TRIPLE   = if (length(triple) == 1) rep(triple, n) else triple,
    PRIORTHR = rep(prior, n),
    PRIORART = rbinom(n, 1, p_art),
    SLE      = rbinom(n, 1, p_sle),
    MALE     = rbinom(n, 1, p_male),
    VTERF    = rbinom(n, 1, p_vterf)
  )
}

## ETAs live in idata, so the model must keep its random effects for a
## population run; sim_pop uses the non-zeroed model.
sim_pop <- function(scenario, pop, tend, par = list(), mod = NULL, delta = 1,
                    times = tend) {
  m <- if (is.null(mod)) zero_re(aps_model(typical = FALSE)) else mod
  sim_scenario(m, scenario, tend = tend, par = par, idata = pop,
               delta = delta, times = times)
}

## event rate (% of patients with >=1 event) at a given day, from the
## individual cumulative hazards
event_rate <- function(out, day, what = c("both", "venous", "arterial")) {
  what <- match.arg(what)
  d <- out[abs(out$time - day) < 1e-6, ]
  H <- switch(what, both = d$CUMV + d$CUMA, venous = d$CUMV, arterial = d$CUMA)
  100 * mean(1 - exp(-H))
}
## expected number of events per 100 patient-years in a population run
rate_per_100py <- function(out, day, what = c("both", "venous", "arterial")) {
  what <- match.arg(what)
  d <- out[abs(out$time - day) < 1e-6, ]
  H <- switch(what, both = d$CUMV + d$CUMA, venous = d$CUMV, arterial = d$CUMA)
  100 * mean(H) / (day / 365.25)
}

## ---------------------------------------------------------------------------
## analyses
## ---------------------------------------------------------------------------

## 1. PK of each drug in the typical patient
analysis_pk <- function(mod = aps_model()) {
  list(
    warfarin    = sim_scenario(mod, "WARFARIN",    tend = 30,  fine = TRUE),
    rivaroxaban = sim_scenario(mod, "RIVAROXABAN", tend = 14,  fine = TRUE),
    enoxaparin  = sim_scenario(mod, "LMWH",        tend = 5,   fine = TRUE),
    hcq         = sim_scenario(mod, "HCQ_ALONE",   tend = 365, fine = FALSE),
    aspirin     = sim_scenario(mod, "ASPIRIN",     tend = 30,  fine = TRUE),
    rituximab   = sim_scenario(mod, "RITUXIMAB",   tend = 730, fine = FALSE)
  )
}

## 2. RAPS (Cohen 2016): thrombin generation at day 42 on warfarin vs rivaroxaban
analysis_raps <- function(mod = aps_model()) {
  w <- sim_scenario(mod, "WARFARIN",    tend = 45, fine = TRUE)
  r <- sim_scenario(mod, "RIVAROXABAN", tend = 45, fine = TRUE)
  day42 <- function(d) d[d$time >= 42 & d$time <= 43, ]
  ## RAPS sampled at the end of the dosing interval (trough) for warfarin and
  ## 1-4 h post-dose for rivaroxaban; the model is read the same way.
  wt <- day42(w); rt <- day42(r)
  rpk <- rt[which.min(abs((rt$time - floor(rt$time)) - 2.5 / 24)), ]
  wtr <- wt[which.min(abs((wt$time - floor(wt$time)) - 23.5 / 24)), ]
  data.frame(
    arm     = c("warfarin", "rivaroxaban"),
    ETP     = c(wtr$ETPOUT, rpk$ETPOUT),
    peak    = c(wtr$PEAKTH, rpk$PEAKTH),
    INR     = c(wtr$INR, rpk$INR),
    conc    = c(wtr$CW, rpk$CRIVA)
  )
}

## 3. TRAPS (Pengo 2018): rivaroxaban vs warfarin, triple positive, 569 days
analysis_traps <- function(n = 400, tend = 569) {
  pop <- vpop(n, triple = 1, prior = 1, p_art = 0.40, p_sle = 0.22)
  w <- sim_pop("WARFARIN",    pop, tend)
  r <- sim_pop("RIVAROXABAN", pop, tend)
  data.frame(
    arm      = c("warfarin", "rivaroxaban"),
    te_pct   = c(event_rate(w, tend), event_rate(r, tend)),
    art_pct  = c(event_rate(w, tend, "arterial"), event_rate(r, tend, "arterial")),
    ven_pct  = c(event_rate(w, tend, "venous"),   event_rate(r, tend, "venous")),
    n59      = c(event_rate(w, tend) / 100 * 61,  event_rate(r, tend) / 100 * 59)
  )
}

## 4. Ordi-Ros 2019: rivaroxaban vs VKA, 3 years, mixed aPL profile
analysis_ordiros <- function(n = 400, tend = 1095) {
  set.seed(7)
  trip <- rbinom(n, 1, 0.61)          # 61 % triple positive in that trial
  pop <- vpop(n, triple = trip, prior = 1, p_art = 0.44, p_sle = 0.30)
  w <- sim_pop("WARFARIN",    pop, tend)
  r <- sim_pop("RIVAROXABAN", pop, tend)
  data.frame(arm = c("VKA", "rivaroxaban"),
             te_pct  = c(event_rate(w, tend), event_rate(r, tend)),
             art_pct = c(event_rate(w, tend, "arterial"), event_rate(r, tend, "arterial")))
}

## 5. Warfarin intensity (Crowther 2003 / Finazzi 2005 / Khamashta 1995)
analysis_intensity <- function(n = 400, tend = 986) {   # 2.7 y mean follow-up
  pop <- vpop(n, prior = 1, p_art = 0.35, p_sle = 0.40)
  mo <- sim_pop("WARFARIN",  pop, tend)
  hi <- sim_pop("WARF_HIGH", pop, tend)
  as <- sim_pop("ASPIRIN",   pop, tend)
  un <- sim_pop("UNTREATED", pop, tend)
  data.frame(
    arm     = c("untreated", "aspirin", "INR 2-3", "INR 3-4"),
    inr     = c(mean(un$INR[un$time == tend]), mean(as$INR[as$time == tend]),
                mean(mo$INR[mo$time == tend]), mean(hi$INR[hi$time == tend])),
    rec_pct = c(event_rate(un, tend), event_rate(as, tend),
                event_rate(mo, tend), event_rate(hi, tend)),
    per_py  = c(rate_per_100py(un, tend), rate_per_100py(as, tend),
                rate_per_100py(mo, tend), rate_per_100py(hi, tend)) / 100
  )
}

## 6. Natural history (Pengo 2010 treated cohort, Pengo 2011 carriers, APLASA)
analysis_natural <- function(n = 400) {
  carrier <- vpop(n, prior = 0, p_art = 0, p_sle = 0.20, p_male = 0.25)
  cu <- sim_pop("UNTREATED", carrier, 3650, times = c(365, 3650))
  ## APLASA enrolled asymptomatic aPL-positive subjects of ANY profile, not the
  ## triple-positive carriers of Pengo 2011, so the aspirin arm is run on a
  ## mixed-profile population.
  set.seed(11)
  mixed <- vpop(n, prior = 0, p_art = 0, p_sle = 0.36, p_male = 0.25)
  mixed$TRIPLE <- rbinom(n, 1, 0.30)
  ca <- sim_pop("ASPIRIN",   mixed, 840, times = 840)
  cp <- sim_pop("UNTREATED", mixed, 840, times = 840)       # APLASA mean follow-up 2.3 y
  pop <- vpop(n, prior = 1, p_art = 0.43, p_sle = 0.28)
  tu <- sim_pop("UNTREATED", pop, 3650, times = c(365, 3650))
  tw <- sim_pop("WARFARIN",  pop, 3650, times = c(365, 1826, 3650))
  data.frame(
    metric = c("carrier 1st TE %/y", "carrier 10-y %", "APLASA aspirin /100py",
               "APLASA placebo /100py",
               "APS off-OAC 1 y %", "APS on-VKA 1 y %", "APS on-VKA 5 y %",
               "APS on-VKA 10 y %", "off-OAC : on-VKA hazard ratio"),
    value  = c(rate_per_100py(cu, 3650), event_rate(cu, 3650),
               rate_per_100py(ca, 840), rate_per_100py(cp, 840),
               event_rate(tu, 365), event_rate(tw, 365),
               event_rate(tw, 1826), event_rate(tw, 3650),
               mean(tu$CUMV[tu$time == 3650] + tu$CUMA[tu$time == 3650]) /
               mean(tw$CUMV[tw$time == 3650] + tw$CUMA[tw$time == 3650]))
  )
}

## 7. Hydroxychloroquine (Kravvariti 2020): titre and thrombosis over 2.6 y
analysis_hcq <- function(n = 400, tend = 950) {
  pop <- vpop(n, prior = 1, p_art = 0.30, p_sle = 0)
  st <- sim_pop("WARFARIN", pop, tend)
  hq <- sim_pop("HCQ_WARF", pop, tend)
  typ <- aps_model()
  h1 <- sim_scenario(typ, "HCQ_WARF", tend = tend)
  data.frame(
    metric = c("standard care /100py", "HCQ + standard /100py",
               "hazard ratio", "aPL titre at 2.6 y (% of baseline)",
               "HCQ whole blood Css (ng/mL)"),
    value  = c(rate_per_100py(st, tend), rate_per_100py(hq, tend),
               mean(hq$CUMV[hq$time == tend] + hq$CUMA[hq$time == tend]) /
               mean(st$CUMV[st$time == tend] + st$CUMA[st$time == tend]),
               h1$APL_PCT[h1$time == tend],
               h1$CHCQ[h1$time == tend])
  )
}

## 8. Rituximab (RITAPS, Erkan 2013): B cells vs aPL titre
analysis_rituximab <- function(mod = aps_model(), tend = 730) {
  o <- sim_scenario(mod, "RITUXIMAB", tend = tend)
  at <- function(d) o[which.min(abs(o$time - d)), ]
  data.frame(
    day      = c(0, 7, 168, 364, 730),
    bcell_pct= sapply(c(0, 7, 168, 364, 730), function(d) at(d)$BCELL_PCT),
    apl_pct  = sapply(c(0, 7, 168, 364, 730), function(d) at(d)$APL_PCT),
    rtx_conc = sapply(c(0, 7, 168, 364, 730), function(d) at(d)$CRTX)
  )
}

## 9. Obstetric APS (Rai 1997, Kutteh 1996, Cochrane 2005, PROMISSE)
analysis_obstetric <- function(n = 400, tend = 266) {
  preg <- function(la = 1, triple = 1) {
    p <- vpop(n, triple = triple, prior = 0, p_art = 0, p_sle = 0.20, p_male = 0)
    p$PREG <- 1; p$LA <- la
    p
  }
  p_la <- preg(la = 1)
  arms <- c(ASPIRIN = "ASPIRIN", LMWH_ASA = "LMWH_ASA", LMWH = "LMWH",
            UNTREATED = "UNTREATED", HCQ_ALONE = "HCQ_ALONE")
  lb <- sapply(arms, function(a) {
    o <- sim_pop(a, p_la, tend)
    d <- o[abs(o$time - tend) < 1e-6, ]
    100 * mean(exp(-d$CUMP))
  })
  p_no <- preg(la = 0)
  o_no <- sim_pop("ASPIRIN", p_no, tend)
  d_no <- o_no[abs(o_no$time - tend) < 1e-6, ]
  c(lb, LA_negative_ASA = 100 * mean(exp(-d_no$CUMP)))
}

## 10. CAPS: trigger, mortality, eculizumab rescue
analysis_caps <- function(n = 300, tend = 60) {
  pop <- vpop(n, prior = 1, p_art = 0.40, p_sle = 0.40)
  ## Registry episodes differ in how hard the trigger hits (infection in 49 %),
  ## so the trigger strength carries its own spread.
  set.seed(4242)
  pop$CAPSTRIG <- exp(rnorm(nrow(pop), 0, 0.45))
  pop$TCAPS <- 7
  arms <- c("LMWH", "ECULIZUMAB", "ECU_RESCUE")
  res <- lapply(arms, function(a) {
    o <- sim_pop(a, pop, tend, times = seq(0, tend, 1))
    peak <- tapply(o$CAPSIDX, o$ID, max)
    fatal <- mean(peak > param(aps_model())$CAPSFATAL)
    c(peak = mean(peak), mortality = 100 * fatal, recovery = 100 * (1 - fatal),
      resolved_d60 = mean(tapply(o$CAPSIDX, o$ID, function(x) tail(x, 1)) < 0.05) * 100)
  })
  names(res) <- arms
  as.data.frame(do.call(rbind, res))
}

## 11. APS nephropathy / mTORC (Canaud 2014)
analysis_nephropathy <- function(mod = aps_model(), tend = 4380) {   # 144 months
  u <- sim_scenario(mod, "WARFARIN",  tend = tend)
  s <- sim_scenario(mod, "SIROLIMUS", tend = tend)
  data.frame(
    arm        = c("no sirolimus", "sirolimus"),
    lesion_pct = c(u$APSN[u$time == tend], s$APSN[s$time == tend]),
    mtor       = c(u$MTOR[u$time == tend], s$MTOR[s$time == tend]),
    siro_ngml  = c(0, s$CSIR[s$time == tend]),
    ## a graft is scored as functioning while the lesion burden stays below 55 %
    graft_pct  = c(100 * (u$APSN[u$time == tend] < 55),
                   100 * (s$APSN[s$time == tend] < 55))
  )
}

run_all <- function(n = 400) {
  list(
    pk          = analysis_pk(),
    raps        = analysis_raps(),
    traps       = analysis_traps(n),
    ordiros     = analysis_ordiros(n),
    intensity   = analysis_intensity(n),
    natural     = analysis_natural(n),
    hcq         = analysis_hcq(n),
    rituximab   = analysis_rituximab(),
    obstetric   = analysis_obstetric(n),
    caps        = analysis_caps(min(n, 300)),
    nephropathy = analysis_nephropathy()
  )
}
