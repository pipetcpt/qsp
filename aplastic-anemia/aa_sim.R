# =============================================================================
#  aa_sim.R — compile the aplastic anemia model once; dosing, the scenario
#  library, virtual populations and virtual-trial helpers.
#  재생불량성 빈혈 — 모델 컴파일 + 투약 + 시나리오 + 가상 집단/가상 임상시험
#
#  source("aa_sim.R") from aplastic-anemia/ (or from the repository root).
#  aa_validation.R and aa_shiny_app.R both use this file, so every number in
#  the README, the validation report and the dashboard comes from the same
#  compiled model.
# =============================================================================
suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

AA_DIR <- if (exists("AA_DIR")) AA_DIR else {
  if (file.exists("aa_mrgsolve_model.R")) "." else "aplastic-anemia"
}
source(file.path(AA_DIR, "aa_mrgsolve_model.R"))

MO <- 30.4375          # days per month
YR <- 365.25

# -----------------------------------------------------------------------------
# Drug-specific parameter sets (PK/PD that differ between the two ATG products)
# -----------------------------------------------------------------------------
AA_hATG <- list(ATG_T12 = 5.7, ATG_EC50 = 20.0, ATG_TSEL = 0.60)  # ATGAM
AA_rATG <- list(ATG_T12 = 4.5, ATG_EC50 = 0.10, ATG_TSEL = 1.60)  # Thymoglobulin

# -----------------------------------------------------------------------------
# Dosing
#   hATG   40 mg/kg/day IV over 4 h, days 1-4          (ATGAM label, NIH protocol)
#   rATG   3.5 mg/kg/day IV over 4 h, days 1-5         (Thymoglobulin, Scheinberg 2011)
#   CsA    3 mg/kg BID oral, 6 months, then tapered    (NIH protocol; Scheinberg 2014)
#   EPAG   150 mg once daily (75 mg if East Asian)     (Townsley 2017, RACE)
#   DAN    800 mg/day oral                             (Townsley 2016)
# -----------------------------------------------------------------------------
ev_atg <- function(product = c("hATG", "rATG"), wt = 70, start = 0) {
  product <- match.arg(product)
  dose <- if (product == "hATG") 40 * wt else 3.5 * wt
  nd   <- if (product == "hATG") 4 else 5
  ev(cmt = "ATG_C", amt = dose, rate = dose / (4 / 24), ii = 1, addl = nd - 1,
     time = start)
}

ev_csa <- function(wt = 70, start = 0, months = 6, taper_months = 0) {
  full <- floor(months * MO)
  e <- ev(cmt = "CSA_G", amt = 3 * wt, ii = 0.5, addl = 2 * full - 1, time = start)
  if (taper_months > 0) {                       # 18-month taper, 4 steps
    steps <- 4
    len <- floor(taper_months * MO / steps)
    for (k in seq_len(steps)) {
      amt <- 3 * wt * (1 - k / (steps + 1))
      e <- e + ev(cmt = "CSA_G", amt = amt, ii = 0.5, addl = 2 * len - 1,
                  time = start + full + (k - 1) * len)
    }
  }
  e
}

ev_epag <- function(dose = 150, start = 14, months = 6) {
  n <- floor(months * MO)
  ev(cmt = "EPG_G", amt = dose, ii = 1, addl = n - 1, time = start)
}

ev_dan <- function(dose = 800, start = 0, months = 24) {
  n <- floor(months * MO)
  ev(cmt = "DAN_G", amt = dose, ii = 1, addl = n - 1, time = start)
}

# -----------------------------------------------------------------------------
# Scenario library
#   p    parameter overrides
#   ev   dosing
# -----------------------------------------------------------------------------
AA_SCENARIOS <- list(
  S01 = list(label = "Supportive care only (natural history of SAA)",
             p = list(), ev = NULL),
  S02 = list(label = "Supportive care, no transfusion/antibiotic support (historical)",
             p = list(SUPPORT = 0), ev = NULL),
  S03 = list(label = "hATG alone (Champlin 1983)",
             p = AA_hATG, ev = quote(ev_atg("hATG", wt))),
  S04 = list(label = "hATG + cyclosporine 6 months (standard IST)",
             p = AA_hATG, ev = quote(ev_atg("hATG", wt) + ev_csa(wt, months = 6))),
  S05 = list(label = "hATG + cyclosporine, 18-month taper (Scheinberg 2014)",
             p = AA_hATG,
             ev = quote(ev_atg("hATG", wt) + ev_csa(wt, months = 6, taper_months = 18))),
  S06 = list(label = "rATG + cyclosporine (Scheinberg 2011 rabbit arm)",
             p = AA_rATG, ev = quote(ev_atg("rATG", wt) + ev_csa(wt, months = 6))),
  S07 = list(label = "hATG + cyclosporine + eltrombopag d14-6mo (RACE group B)",
             p = AA_hATG,
             ev = quote(ev_atg("hATG", wt) + ev_csa(wt, months = 6) +
                        ev_epag(150, start = 14, months = 6))),
  S08 = list(label = "hATG + cyclosporine + eltrombopag d1-6mo (Townsley cohort 3)",
             p = AA_hATG,
             ev = quote(ev_atg("hATG", wt) + ev_csa(wt, months = 6) +
                        ev_epag(150, start = 0, months = 6))),
  S09 = list(label = "Eltrombopag monotherapy, refractory SAA (Olnes 2012 / Winkler 2019)",
             p = list(), ev = quote(ev_epag(150, start = 0, months = 12))),
  S10 = list(label = "Danazol 800 mg/day (telomere-biology disease)",
             p = list(R_SELF = 0.0030), ev = quote(ev_dan(800))),
  S11 = list(label = "Cyclosporine alone (no ATG)",
             p = list(), ev = quote(ev_csa(wt, months = 12))),
  S12 = list(label = "Very severe AA (ANC < 0.2), standard IST",
             p = c(AA_hATG, list(HSC_PRES = 6)),
             ev = quote(ev_atg("hATG", wt) + ev_csa(wt, months = 6))),
  S13 = list(label = "Very severe AA, IST + eltrombopag",
             p = c(AA_hATG, list(HSC_PRES = 6)),
             ev = quote(ev_atg("hATG", wt) + ev_csa(wt, months = 6) +
                        ev_epag(150, start = 14, months = 6))),
  S14 = list(label = "Non-severe AA, IST + eltrombopag",
             p = c(AA_hATG, list(HSC_PRES = 28)),
             ev = quote(ev_atg("hATG", wt) + ev_csa(wt, months = 6) +
                        ev_epag(150, start = 14, months = 6))),
  S15 = list(label = "East Asian patient, eltrombopag 75 mg (CL/F -33 %)",
             p = c(AA_hATG, list(EPG_CLF = 16 * 0.67)),
             ev = quote(ev_atg("hATG", wt) + ev_csa(wt, months = 6) +
                        ev_epag(75, start = 14, months = 6))),
  S16 = list(label = "IST + eltrombopag + danazol",
             p = AA_hATG,
             ev = quote(ev_atg("hATG", wt) + ev_csa(wt, months = 6) +
                        ev_epag(150, start = 14, months = 6) + ev_dan(800, months = 12))),
  S17 = list(label = "Allogeneic HSCT (matched sibling donor)",
             p = c(AA_rATG, list(HSCT = 1)),
             ev = quote(ev_atg("rATG", wt) + ev_csa(wt, months = 12)))
)

#' Run one scenario from the library.
#' @param id scenario id, e.g. "S04"
#' @param years simulation horizon
#' @param wt body weight (kg)
#' @param p extra parameter overrides
aa_run <- function(id = "S01", years = 2, wt = 70, p = list(), delta = 1) {
  sc <- AA_SCENARIOS[[id]]
  if (is.null(sc)) stop("unknown scenario: ", id)
  pars <- modifyList(sc$p, p)
  hsct <- isTRUE(pars$HSCT == 1)
  pars$HSCT <- NULL
  pars$WT <- wt
  m <- aa_model_p(pars)
  e <- if (is.null(sc$ev)) NULL else eval(sc$ev, list(wt = wt))
  if (hsct) {
    # conditioning then a donor graft on day 21: the donor stem cells are not
    # the patient's own, so the autoimmune attack no longer applies to them.
    e <- e + ev(cmt = "HSC", amt = 0, time = 21)   # placeholder kept for clarity
    m <- param(m, TEFF0 = 0.05)
  }
  out <- as.data.frame(
    if (is.null(e)) mrgsim(m, end = years * YR, delta = delta, maxsteps = 1e6)
    else mrgsim(m, events = e, end = years * YR, delta = delta, maxsteps = 1e6))
  if (hsct) out$HSCT <- 1
  out$scenario <- id
  out$label <- sc$label
  out
}

#' Value of a column at (or nearest to) a given time, in days.
aa_at <- function(df, t, col) df[[col]][which.min(abs(df$time - t))]

#' Compact summary of one run at the usual clinical landmarks.
aa_summary <- function(df, months = c(3, 6, 12, 24)) {
  do.call(rbind, lapply(months, function(mo) {
    t <- mo * MO
    data.frame(month = mo,
               HSC  = round(aa_at(df, t, "HSC"), 1),
               HGB  = round(aa_at(df, t, "HGB"), 1),
               ANC  = round(aa_at(df, t, "ANC"), 2),
               PLT  = round(aa_at(df, t, "PLTC"), 0),
               ARC  = round(aa_at(df, t, "ARC"), 0),
               CELL = round(aa_at(df, t, "CELL"), 0),
               CR   = aa_at(df, t, "CR"),
               OR   = aa_at(df, t, "OR"),
               SAA  = aa_at(df, t, "SAAF"),
               SURV = round(aa_at(df, t, "SURV"), 3))
  }))
}

# -----------------------------------------------------------------------------
# Response definitions
#   NIH / Camitta: a "response" is no longer meeting severe-AA criteria.
#   Strict (RACE / BSH partial response): Hgb >= 8, ANC >= 0.5, PLT >= 20 and
#   transfusion independence.  The two definitions differ by roughly 25
#   percentage points at 6 months, which is the main reason published
#   response rates for the same regimen range from 41 % to 68 %.
# -----------------------------------------------------------------------------
aa_resp <- function(df, t) {
  list(CR = aa_at(df, t, "CR"),
       OR_strict = aa_at(df, t, "OR"),
       OR_nih = 1 - aa_at(df, t, "SAAF"),
       TXDEP = aa_at(df, t, "TXDEP"))
}

# -----------------------------------------------------------------------------
# Virtual population
#   HSC_PRES  residual stem-cell pool at presentation (the dominant predictor
#             of response: Scheinberg 2009 - baseline ARC and ALC)
#   R_SELF    stem-cell reserve / telomere-dependent self-renewal
#             (Scheinberg 2010: short telomeres -> relapse and evolution)
#   TEFF0     immune activity (Sloand 2002: IFN-gamma-positive T cells)
#   CSA_EMAX / ATG_EMAX  immune suppressibility; a fraction of patients have
#             disease that is not immune-mediated and cannot respond to IST
# -----------------------------------------------------------------------------
AA_VPOP_PARS <- c("HSC_PRES", "R_SELF", "TEFF0", "EPG_EC50",
                  "KR_D", "KR_P", "CSA_EMAX", "ATG_EMAX")

aa_vpop <- function(n = 200, seed = 20261212, nonimmune = 0.18) {
  set.seed(seed)
  rln <- function(n, med, cv) med * exp(rnorm(n, 0, sqrt(log(1 + cv^2))))
  # oversample, then keep only patients who meet Camitta severe-AA criteria at
  # presentation (ANC < 0.5), as every trial in the calibration set required
  n0 <- n
  n <- ceiling(n * 2.2)
  v <- data.frame(
    ID       = seq_len(n),
    HSC_PRES = pmin(pmax(rln(n, 12, 0.55), 1.5), 34),
    R_SELF   = pmin(pmax(rln(n, 0.0045, 0.55), 0.0010), 0.02),
    TEFF0    = pmin(pmax(rnorm(n, 1.0, 0.22), 0.3), 1.5),
    EPG_EC50 = pmin(pmax(rln(n, 5, 0.40), 1.5), 20),
    KR_D     = pmin(pmax(rln(n, 0.010, 0.60), 0.003), 0.06),
    NONIMM   = as.numeric(runif(n) < nonimmune)
  ) %>%
    mutate(KR_P = KR_D / 5,
           CSA_EMAX = ifelse(NONIMM == 1, 0.10, 0.80),
           ATG_EMAX = ifelse(NONIMM == 1, 0.40, 3.00),
           ANC0 = 3 * (HSC_PRES / 100) / (1 + 0.35 * TEFF0))
  v <- v[v$ANC0 < 0.5, , drop = FALSE]
  if (nrow(v) < n0) stop("virtual population: too few severe-AA patients sampled")
  v <- head(v, n0)
  v$ID <- seq_len(nrow(v))
  v
}

#' Run a virtual trial arm: every patient of a virtual population gets the
#' same regimen; returns per-patient response status at the landmark months.
aa_trial <- function(vpop, id = "S04", months = c(3, 6, 12), wt = 70,
                     years = NULL, p = list()) {
  years <- if (is.null(years)) max(months) * MO / YR + 0.1 else years
  out <- lapply(seq_len(nrow(vpop)), function(i) {
    pr <- as.list(vpop[i, AA_VPOP_PARS])
    df <- aa_run(id, years = years, wt = wt, p = modifyList(pr, p), delta = 7)
    do.call(rbind, lapply(months, function(mo) {
      r <- aa_resp(df, mo * MO)
      data.frame(ID = vpop$ID[i], month = mo, CR = r$CR,
                 OR_strict = r$OR_strict, OR_nih = r$OR_nih,
                 TXDEP = r$TXDEP, HSC = aa_at(df, mo * MO, "HSC"),
                 PLT = aa_at(df, mo * MO, "PLTC"), ANC = aa_at(df, mo * MO, "ANC"),
                 HGB = aa_at(df, mo * MO, "HGB"))
    }))
  })
  bind_rows(out)
}

#' Response rates by month for a virtual trial arm.
aa_rates <- function(tr) {
  tr %>% group_by(month) %>%
    summarise(n = n(), CR = mean(CR), OR_strict = mean(OR_strict),
              OR_nih = mean(OR_nih), .groups = "drop")
}

#' Median time (months) to first response in a virtual trial arm.
aa_time_to_response <- function(vpop, id = "S04", wt = 70, months = 24,
                                def = c("strict", "nih")) {
  def <- match.arg(def)
  t <- vapply(seq_len(nrow(vpop)), function(i) {
    pr <- as.list(vpop[i, AA_VPOP_PARS])
    df <- aa_run(id, years = months * MO / YR, wt = wt, p = pr, delta = 7)
    hit <- if (def == "strict") df$OR > 0.5 else df$SAAF < 0.5
    if (any(hit)) df$time[which(hit)[1]] / MO else NA_real_
  }, numeric(1))
  t
}
