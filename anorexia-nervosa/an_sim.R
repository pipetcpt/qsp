## ============================================================================
##  Anorexia Nervosa QSP v2 — simulation helpers
##  (shared by an_validation.R and an_shiny_app.R)
##
##    source("an_sim.R"); mod <- an_load_model()
##    out <- an_run(mod, "inpatient_hcr")          # one prebuilt scenario
##    vp  <- an_vpop(300, "lock")                  # virtual trial population
## ============================================================================
suppressPackageStartupMessages({ library(mrgsolve); library(dplyr) })

.setp <- function(mod, p) { p <- as.list(p); if (length(p)) param(mod, p) else mod }

an_load_model <- function(dir = NULL) {
  if (is.null(dir)) {
    dir <- if (file.exists("an_mrgsolve_model.R")) "." else "anorexia-nervosa"
  }
  spec <- normalizePath(file.path(dir, "an_mrgsolve_model.R"))
  if (exists("mread_file", where = asNamespace("mrgsolve"), inherits = FALSE)) {
    mrgsolve::mread_file(basename(spec), project = dirname(spec),
                         soloc = tempdir(), quiet = TRUE)
  } else {
    tmp <- file.path(tempdir(), "an_v2.cpp"); file.copy(spec, tmp, overwrite = TRUE)
    mrgsolve::mread("an_v2", project = tempdir(), soloc = tempdir(), quiet = TRUE)
  }
}

## ------------------------------------------------------------ dosing blocks --
## psychotherapy sessions at the given days
ev_sessions <- function(days) {
  if (!length(days)) return(NULL)
  ev(time = days, amt = 1, cmt = "THERAPY")
}
sess_weekly <- function(n, start = 0, every = 7) start + every * (seq_len(n) - 1)
## Lock 2010 schedule: 24 sessions over 12 months (weekly, then biweekly, then monthly)
sess_lock <- function(start = 0) start + c(7 * (0:11), 84 + 14 * (1:6), 168 + 30 * (1:6))
ev_olz  <- function(mg = 10, days = 365, start = 0)
  ev(time = start, amt = mg, cmt = "OLZ_GUT", ii = 1, addl = days - 1)
## Attia 2019 titration: 2.5 mg wk1, 5 mg wk2, 7.5 mg from wk3
ev_olz_attia <- function(days = 112) {
  ev(time = 0, amt = 2.5, cmt = "OLZ_GUT", ii = 1, addl = 6) +
  ev(time = 7, amt = 5, cmt = "OLZ_GUT", ii = 1, addl = 6) +
  ev(time = 14, amt = 7.5, cmt = "OLZ_GUT", ii = 1, addl = days - 15)
}
ev_flx  <- function(mg = 60, days = 365, start = 0)
  ev(time = start, amt = mg, cmt = "FLX_C", ii = 1, addl = days - 1)
## 100 ug/day patch changed twice weekly: zero-order 0.1 mg/day into the skin depot
ev_e2   <- function(days = 548, start = 0)
  ev(time = start, amt = 0.35, rate = 0.1, cmt = "E2_DEP", ii = 3.5, addl = floor(days / 3.5) - 1)
ev_tptd <- function(days = 182, start = 0)
  ev(time = start, amt = 20, cmt = "TPTD", ii = 1, addl = days - 1)
## risedronate 35 mg/week: dose reaching bone = 35 x F x fraction to bone
ev_ris  <- function(mod, days = 365, start = 0) {
  p <- as.list(param(mod))
  ev(time = start, amt = 35 * p$FBIO_BIS * p$F_BONE, cmt = "BIS", ii = 7,
     addl = floor(days / 7) - 1)
}
.add <- function(a, b) if (is.null(a)) b else if (is.null(b)) a else a + b

## ------------------------------------------------------------- patients --
AN_PATIENTS <- list(
  severe_adolescent = list(BASE_BMI = 14.0, MEDIAN_BMI = 20.5, FM_FRAC0 = 0.10, SEV = 0.80,
                           ADOLESCENT = 1, BMD_Z0 = -1.0),
  misra_adolescent  = list(BASE_BMI = 17.4, MEDIAN_BMI = 20.6, FM_FRAC0 = 0.18, SEV = 0.55,
                           ADOLESCENT = 1, BMD_Z0 = -0.62),
  strong_adolescent = list(BASE_BMI = 16.0, MEDIAN_BMI = 20.5, FM_FRAC0 = 0.14, SEV = 0.60,
                           ADOLESCENT = 1, HR_BRADY_MAX = 62),
  adult_outpatient  = list(BASE_BMI = 16.7, MEDIAN_BMI = 21.5, FM_FRAC0 = 0.14, SEV = 0.75,
                           ADOLESCENT = 0, BMD_Z0 = -1.5),
  adult_bone        = list(BASE_BMI = 18.0, MEDIAN_BMI = 21.5, FM_FRAC0 = 0.17, SEV = 0.65,
                           ADOLESCENT = 0, BMD_Z0 = -2.0, ILLNESS_DUR = 10)
)

## ------------------------------------------------------------ scenarios --
## each scenario: patient, param overrides, events builder, horizon (days)
AN_SCENARIOS <- list(
  untreated = list(label = "1. Untreated (weight-stable chronic AN)",
    patient = "severe_adolescent", par = list(), ev = function(m) NULL, end = 730),
  inpatient_hcr = list(label = "2. Inpatient higher-calorie refeeding (2000 + 200/d), FBT after day 42",
    patient = "severe_adolescent",
    par = list(INPATIENT = 1, EI_START = 2000, EI_ESCAL = 200, EI_PLAN_MAX = 3400,
               DISCHARGE_DAY = 42, POST_DC_PLAN = 2600, FBT = 1),
    ev = function(m) ev_sessions(sess_weekly(52)), end = 365),
  inpatient_lcr = list(label = "3. Inpatient lower-calorie refeeding (1400 + 100/d), FBT after day 42",
    patient = "severe_adolescent",
    par = list(INPATIENT = 1, EI_START = 1400, EI_ESCAL = 100, EI_PLAN_MAX = 3400,
               DISCHARGE_DAY = 42, POST_DC_PLAN = 2600, FBT = 1),
    ev = function(m) ev_sessions(sess_weekly(52)), end = 365),
  steep_noproph = list(label = "4. Steep escalation, severe chronic AN, no prophylaxis",
    patient = "severe_adolescent",
    par = list(BASE_BMI = 12.3, ILLNESS_DUR = 4, INPATIENT = 1, EI_START = 2400,
               EI_ESCAL = 400, EI_PLAN_MAX = 3600),
    ev = function(m) ev_sessions(sess_weekly(9)), end = 60),
  steep_proph = list(label = "5. Steep escalation + phosphate/Mg/thiamine prophylaxis",
    patient = "severe_adolescent",
    par = list(BASE_BMI = 12.3, ILLNESS_DUR = 4, INPATIENT = 1, EI_START = 2400,
               EI_ESCAL = 400, EI_PLAN_MAX = 3600, PROPH = 1),
    ev = function(m) ev_sessions(sess_weekly(9)), end = 60),
  fbt = list(label = "6. Outpatient FBT, adolescent (Lock 2010 schedule)",
    patient = "misra_adolescent", par = list(FBT = 1, EI_START = 2600),
    ev = function(m) ev_sessions(sess_lock()), end = 730),
  aft = list(label = "7. Outpatient individual therapy (AFT), adolescent",
    patient = "misra_adolescent", par = list(FBT = 0, EI_START = 2600),
    ev = function(m) ev_sessions(sess_lock()), end = 730),
  cbte = list(label = "8. Adult CBT-E, 40 sessions over 40 weeks",
    patient = "adult_outpatient", par = list(FBT = 0, EI_START = 2400),
    ev = function(m) ev_sessions(sess_weekly(40)), end = 700),
  olz = list(label = "9. Adult outpatient olanzapine 7.5 mg (Attia 2019 titration)",
    patient = "adult_outpatient", par = list(),
    ev = function(m) .add(ev_olz_attia(112), ev_sessions(sess_weekly(8, every = 14))), end = 112),
  olz_pbo = list(label = "10. Adult outpatient placebo (Attia 2019 comparator)",
    patient = "adult_outpatient", par = list(),
    ev = function(m) ev_sessions(sess_weekly(8, every = 14)), end = 112),
  flx = list(label = "11. Fluoxetine 60 mg after inpatient weight restoration (Walsh 2006)",
    patient = "adult_outpatient",
    par = list(INPATIENT = 1, EI_START = 2000, EI_ESCAL = 150, EI_PLAN_MAX = 3400,
               DISCHARGE_DAY = 84, POST_DC_PLAN = 2200),
    ev = function(m) .add(ev_sessions(sess_weekly(50, start = 84)), ev_flx(60, 364, 84)), end = 448),
  e2 = list(label = "12. Transdermal estradiol 100 ug/day, adolescent (Misra 2011)",
    patient = "misra_adolescent", par = list(FBT = 1, EI_START = 2300),
    ev = function(m) .add(ev_e2(548), ev_sessions(sess_lock())), end = 548),
  tptd = list(label = "13. Teriparatide 20 ug/day, adult (Fazeli 2014)",
    patient = "adult_bone", par = list(),
    ev = function(m) ev_tptd(182), end = 182),
  ris = list(label = "14. Risedronate 35 mg/week, adult (Miller 2011)",
    patient = "adult_bone", par = list(),
    ev = function(m) ev_ris(m, 365), end = 365),
  ocp = list(label = "15. Oral contraceptive, adult (Grinspoon 2002)",
    patient = "adult_bone", par = list(OCP_ORAL = 1),
    ev = function(m) NULL, end = 274),
  purge = list(label = "16. Binge/purge subtype, untreated",
    patient = "severe_adolescent", par = list(PURGE = 1, BASE_BMI = 15.5),
    ev = function(m) NULL, end = 365)
)

an_scenario_labels <- function() vapply(AN_SCENARIOS, `[[`, "", "label")

an_run <- function(mod, key, par = list(), end = NULL, delta = 0.5) {
  s <- AN_SCENARIOS[[key]]
  p <- modifyList(modifyList(AN_PATIENTS[[s$patient]], s$par), par)
  m <- .setp(mod, p)
  e <- s$ev(m)
  hz <- if (is.null(end)) s$end else end
  out <- if (is.null(e)) mrgsim(m, end = hz, delta = delta)
         else mrgsim(m, events = as.ev(e), end = hz, delta = delta)
  as.data.frame(out) %>% distinct(time, .keep_all = TRUE) %>% mutate(scenario = s$label)
}

## ---------------------------------------------------------- virtual trials --
## Population-level variability: trait severity, presenting %mBMI, response to
## psychotherapy and meal-plan adherence (multiplier on the ADH_* fraction).
an_vpop <- function(n, type = c("lock", "attia", "walsh"), seed = 1) {
  type <- match.arg(type)
  set.seed(seed)
  lg <- function(m, s) plogis(rnorm(n, qlogis(m), s))
  if (type == "lock") {
    pm <- pmin(0.87, rnorm(n, 0.82, 0.045))
    data.frame(ID = seq_len(n), BASE_BMI = pm * 20.6, MEDIAN_BMI = 20.6, ADOLESCENT = 1,
               FM_FRAC0 = 0.16, SEV = lg(0.55, 0.6), TXR = exp(rnorm(n, 0, 0.5)),
               ADX = exp(rnorm(n, 0, 0.6)))
  } else if (type == "walsh") {
    ## chronic adults admitted for inpatient weight restoration
    pm <- pmin(0.82, rnorm(n, 0.72, 0.05))
    data.frame(ID = seq_len(n), BASE_BMI = pm * 21.5, MEDIAN_BMI = 21.5, ADOLESCENT = 0,
               FM_FRAC0 = 0.12, SEV = lg(0.85, 0.5), TXR = exp(rnorm(n, -0.4, 0.7)),
               ADX = exp(rnorm(n, 0, 0.6)), ILLNESS_DUR = 6)
  } else {
    pm <- pmin(0.86, rnorm(n, 0.78, 0.05))
    data.frame(ID = seq_len(n), BASE_BMI = pm * 21.5, MEDIAN_BMI = 21.5, ADOLESCENT = 0,
               FM_FRAC0 = 0.14, SEV = lg(0.72, 0.5), TXR = exp(rnorm(n, 0, 0.5)),
               ADX = exp(rnorm(n, 0, 0.6)))
  }
}

an_vp_sim <- function(mod, vp, par = list(), events = NULL, end = 365, delta = 7) {
  base <- param(mod)
  vp2 <- vp %>% mutate(ADH_FBT = pmin(0.95, as.numeric(base$ADH_FBT) * ADX),
                       ADH_IND = pmin(0.95, as.numeric(base$ADH_IND) * ADX)) %>%
    select(-ADX)
  m <- .setp(mod, par)
  out <- if (is.null(events)) mrgsim(m, idata = vp2, end = end, delta = delta)
         else mrgsim(m, idata = vp2, events = as.ev(events), end = end, delta = delta)
  as.data.frame(out) %>% distinct(ID, time, .keep_all = TRUE)
}
