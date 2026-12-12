# =============================================================================
#  as_sim.R — compile the AS model once; scenario library, dosing, virtual
#  populations and virtual-trial helpers.
#  석회화 대동맥판 협착증 — 모델 컴파일 + 시나리오 + 가상 집단/가상 임상시험
#
#  source("as_sim.R") from aortic-stenosis/ (or the repository root).
#  as_validation.R and as_shiny_app.R both use this file, so every number in
#  the README, the validation report and the app comes from the same model.
# =============================================================================
suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

AS_DIR <- if (exists("AS_DIR")) AS_DIR else {
  if (file.exists("as_mrgsolve_model.R")) "." else "aortic-stenosis"
}
source(file.path(AS_DIR, "as_mrgsolve_model.R"))

YR <- 365.25

# ---- dosing ------------------------------------------------------------------
#  regimen: list(drug = c(dose_mg, interval_days)); horizon in days
AS_DRUGS <- list(
  rosu  = list(cmt = "ROS_GUT", label = "Rosuvastatin"),
  evo   = list(cmt = "EVO_SC",  label = "Evolocumab"),
  dmab  = list(cmt = "DMB_SC",  label = "Denosumab"),
  mk7   = list(cmt = "MK7_GUT", label = "Vitamin K2 (MK-7)"),
  ram   = list(cmt = "RAM_GUT", label = "Ramipril"),
  aso   = list(cmt = "ASO_SC",  label = "Lp(a) antisense (pelacarsen-like)")
)

as_events <- function(regimen = list(), end = 10 * YR, avr_t = NA) {
  evs <- list()
  for (d in names(regimen)) {
    r <- regimen[[d]]
    if (is.null(r) || r[1] <= 0) next
    n <- floor((end - 1e-9) / r[2])
    evs[[length(evs) + 1]] <- ev(cmt = AS_DRUGS[[d]]$cmt, amt = r[1], ii = r[2], addl = n)
  }
  if (!is.na(avr_t)) evs[[length(evs) + 1]] <- ev(cmt = "AVR", amt = 1, time = avr_t)
  if (!length(evs)) return(NULL)
  Reduce(`+`, evs)
}

# ---- scenario library (index patient: 72-y man, moderate AS, CS 1,200 AU) ----
#  p     parameter overrides
#  reg   drug regimen: dose (mg) and interval (days)
#  avr   index-patient AVR: NA = none, "v4" = when native Vmax first reaches
#        4 m/s, or a day number
AS_SCENARIOS <- list(
  S01 = list(label = "Natural history, symptom-driven AVR",          p = list(), reg = list()),
  S02 = list(label = "Rosuvastatin 40 mg (ASTRONOMER dose)",         p = list(), reg = list(rosu = c(40, 1))),
  S03 = list(label = "Rosuvastatin 20 mg + evolocumab 140 mg Q2W",   p = list(), reg = list(rosu = c(20, 1), evo = c(140, 14))),
  S04 = list(label = "Denosumab 60 mg Q6M (SALTIRE2)",               p = list(), reg = list(dmab = c(60, 182.625))),
  S05 = list(label = "MK-7 720 ug/d (BASIK2)",                       p = list(), reg = list(mk7 = c(0.72, 1))),
  S06 = list(label = "Ramipril 10 mg (RIAS)",                        p = list(), reg = list(ram = c(10, 1))),
  S07 = list(label = "Lp(a) ASO 80 mg monthly (hypothetical)",       p = list(), reg = list(aso = c(80, 28))),
  S08 = list(label = "High Lp(a) 90 mg/dL, untreated",               p = list(LPA0 = 90), reg = list()),
  S09 = list(label = "High Lp(a) 90 mg/dL + Lp(a) ASO (hypothetical)", p = list(LPA0 = 90), reg = list(aso = c(80, 28))),
  S10 = list(label = "Early TAVR at Vmax 4 m/s (asymptomatic)",      p = list(KEARLY = 26, PROC_M = 0.005), reg = list(), avr = "v4"),
  S11 = list(label = "Woman, same calcium score (CS 1,200 AU)",      p = list(SEX = 1, BSA = 1.70, LVMI_N = 78), reg = list()),
  S12 = list(label = "Bicuspid valve, age 55",                       p = list(BAV = 1, AGE = 55), reg = list()),
  S13 = list(label = "CKD-like mineral stress (ASSUMPTION x1.6)",    p = list(PHOS_F = 1.6), reg = list()),
  S14 = list(label = "Maximal medical therapy (no AVR available)",   p = list(KREF = 0),
             reg = list(rosu = c(20, 1), evo = c(140, 14), mk7 = c(0.72, 1), ram = c(10, 1), aso = c(80, 28))),
  S15 = list(label = "No AVR available (untreated, KREF = 0)",       p = list(KREF = 0), reg = list()),
  S16 = list(label = "PARTNER B: inoperable, standard therapy",      p = list(AGE = 83, CS0 = 2650, COH_SYM0 = 1, KREF = 0, COMORB = 4.7, LGE0 = 4), reg = list(), end = 2 * YR),
  S17 = list(label = "PARTNER B: inoperable, TAVR",                  p = list(AGE = 83, CS0 = 2650, COH_SYM0 = 1, KREF = 100, PROC_M = 0.05, COMORB = 4.7, LGE0 = 4), reg = list(), avr = 7, end = 2 * YR)
)

as_model_p <- function(params = list(), mod = as_model()) {
  if (length(params)) mod <- param(mod, params)
  mod
}

# first day on which the native peak velocity reaches v (m/s); NA if never
as_time_to_v <- function(params = list(), v = 4, end = 15 * YR) {
  df <- as.data.frame(mrgsim(as_model_p(params), end = end, delta = 7, maxsteps = 1e6))
  i <- which(df$VMAX_NAT >= v)
  if (length(i)) df$time[i[1]] else NA
}

as_run <- function(id = NULL, params = list(), regimen = NULL, end = NULL,
                   delta = 7, avr = NULL) {
  if (!is.null(id)) {
    sc <- AS_SCENARIOS[[id]]
    params <- modifyList(sc$p, params)
    if (is.null(regimen)) regimen <- sc$reg
    if (is.null(avr)) avr <- sc$avr
    if (is.null(end)) end <- sc$end
  }
  if (is.null(regimen)) regimen <- list()
  if (is.null(end)) end <- 10 * YR
  avr_t <- NA
  if (!is.null(avr)) avr_t <- if (identical(avr, "v4")) as_time_to_v(params, 4) else avr
  mod <- as_model_p(params)
  e <- as_events(regimen, end, avr_t)
  out <- if (is.null(e)) mrgsim(mod, end = end, delta = delta, maxsteps = 1e6, rtol = 1e-8, atol = 1e-10)
         else mrgsim(mod, events = e, end = end, delta = delta, maxsteps = 1e6, rtol = 1e-8, atol = 1e-10)
  df <- as.data.frame(out)
  if (!is.null(id)) { df$scenario <- id; df$label <- AS_SCENARIOS[[id]]$label }
  attr(df, "avr_t") <- avr_t
  df
}

# summary row at year y
as_summary <- function(df, y = 5) {
  r <- df[which.min(abs(df$YEAR - y)), ]
  t4 <- which(df$VMAX_NAT >= 4)
  data.frame(year = y, CS = r$CS, AVA = r$AVA_NAT, VMAX = r$VMAX_NAT, MPG_eff = r$MPG,
             LVMI = r$LVMI, ECV = r$ECV, LGE = r$LGE, LVEF = r$LVEF, NTPRO = r$NTPRO,
             LDL = r$LDL, LPA = r$LPA, EVENT_FREE = r$EVENT_FREE, AVR_DONE = r$C_AVR,
             ALIVE = r$ALIVE,
             T_SEVERE_Y = if (length(t4)) df$YEAR[t4[1]] else NA)
}

# ---- virtual population -------------------------------------------------------
#  Lp(a) is log-normal (median 20 mg/dL, GSD 2.6), calcium score log-normal
#  around the trial's median, LDL normal, intrinsic calcification rate
#  log-normal (CV ~35 %).  Seeded, so every run gives the same cohort.
as_vpop <- function(n = 300, cs_med = 1200, cs_gsd = 1.8, female = 0.3, seed = 2026,
                    lpa_med = 20, lpa_gsd = 2.6, age = 72) {
  set.seed(seed)
  data.frame(ID = seq_len(n),
             CS0  = pmin(exp(rnorm(n, log(cs_med), log(cs_gsd))), 6000),
             LPA0 = pmin(exp(rnorm(n, log(lpa_med), log(lpa_gsd))), 250),
             LDL0 = pmax(rnorm(n, 3.2, 0.8), 1.5),
             SEX  = rbinom(n, 1, female),
             KCS  = 0.00060 * exp(rnorm(n, 0, 0.35)),
             AGE  = age)
}

as_run_pop <- function(idata, regimen = list(), params = list(), end = 2 * YR, delta = 30) {
  mod <- as_model_p(params)
  e <- as_events(regimen, end)
  out <- if (is.null(e)) mrgsim(mod, idata = idata, end = end, delta = delta, maxsteps = 1e6)
         else mrgsim(mod, idata = idata, events = e, end = end, delta = delta, maxsteps = 1e6)
  as.data.frame(out)
}

# per-patient annualised change between t = 0 and t = end
as_pop_rates <- function(df) {
  df %>% group_by(ID) %>% summarise(
    yrs   = (last(time) - first(time)) / YR,
    LPA0  = first(LPA),
    CS0   = first(CS),
    dCS   = (last(CS) - first(CS)) / yrs,
    rCS   = 100 * ((last(CS) / first(CS))^(1 / yrs) - 1),
    dV    = (last(VMAX_NAT) - first(VMAX_NAT)) / yrs,
    dMPG  = (last(MPG_NAT) - first(MPG_NAT)) / yrs,
    dAVA  = (last(AVA_NAT) - first(AVA_NAT)) / yrs,
    .groups = "drop")
}
