##  Chemotherapy-Induced Neutropenia — agent library, regimens, event builder
##  and prebuilt scenarios for cin_mrgsolve_model.R (v1.1)
##  ============================================================================
##  v1 kept this code as comments at the end of the model file, with an agent
##  table that disagreed both with the model's own defaults and with the Shiny
##  app.  v1.1 keeps ONE copy here; the Shiny app and the validation script
##  both source() it.  Values match CALIBRATED in cin_reference_impl.py.
##
##  Usage:
##    library(mrgsolve); library(dplyr)
##    mod <- mread("cin_mrgsolve_model.R")
##    source("cin_scenarios.R")
##    df <- CIN_simulate_scenarios(mod); CIN_summary(df)
##  ============================================================================

CIN_AGENTS <- list(
  docetaxel = list(slot="A", mw=807.9, per_bsa=TRUE, tinf=1.0,
                   CL=21.6, V1=7.4, V2=25, V3=42, Q2=45, Q3=5,
                   slope=108.732, slopeP=0.020, slopeE=0.35,
                   fcyc=0.90, stem=0.55, muc=0.85, cthr=0, taxane=TRUE),
  paclitaxel = list(slot="A", mw=853.9, per_bsa=TRUE, tinf=3.0,
                   CL=14, V1=10, V2=30, V3=180, Q2=40, Q3=8,
                   slope=4.4679, slopeP=0.018, slopeE=0.30,
                   fcyc=0.90, stem=0.35, muc=0.55, cthr=0.05, taxane=TRUE),
  doxorubicin = list(slot="B", mw=543.5, per_bsa=TRUE, tinf=0.25,
                   CL=50, V1=12, V2=700, Q2=38,
                   slope=25.5201, slopeP=0.055, slopeE=0.55,
                   fcyc=0.60, stem=0.75, muc=1.00, cthr=0),
  gemcitabine = list(slot="B", mw=263.2, per_bsa=TRUE, tinf=0.5,
                   CL=92, V1=14, V2=6, Q2=8,
                   slope=0.5853, slopeP=1.696, slopeE=0.60,      # slopeP v1.1 fit: mono nadir 130
                   fcyc=0.95, stem=0.30, muc=0.35, cthr=0),
  cyclophosphamide = list(slot="C", mw=261.1, per_bsa=FALSE, tinf=0.5,
                   CL=5.6, V1=32, V2=18, Q2=6,
                   slope=0.0463, slopeP=0.070, slopeE=0.60,
                   fcyc=0.40, stem=1.00, muc=0.55, cthr=0),
  carboplatin = list(slot="C", mw=371.3, per_bsa=FALSE, tinf=0.5,
                   CL=NA, V1=16, V2=8, Q2=3,      # CL from Calvert: GFR + 25
                   slope=0.1046, slopeP=10, slopeE=0.70,        # slopeP v1.1 (floor ~135, see validation)
                   fcyc=0.35, stem=0.85, muc=0.40, cthr=0, auc_dosed=TRUE),
  etoposide = list(slot="D", mw=588.6, per_bsa=TRUE, tinf=1.0,
                   CL=1.35, V1=8, V2=10, Q2=2.2,
                   slope=0.1449, slopeP=0.060, slopeE=0.35,
                   fcyc=0.92, stem=0.40, muc=0.60, cthr=0),
  topotecan = list(slot="A", mw=421.4, per_bsa=TRUE, tinf=0.5,
                   CL=26, V1=17, V2=30, V3=60, Q2=18, Q3=3,
                   slope=555.2, slopeP=0.090, slopeE=0.55,
                   fcyc=0.95, stem=0.55, muc=0.65, cthr=0)
)
SLOT_CMT <- c(A = "A_C", B = "B_C", C = "C_C", D = "D_C")

CIN_slot_params <- function(a, bsa = 1.75, gfr = 90) {
  s   <- a$slot
  scl <- if (isTRUE(a$per_bsa)) bsa else 1
  CL  <- if (isTRUE(a$auc_dosed)) (gfr + 25) * 60/1000 else a$CL * scl
  p <- list()
  p[[paste0(s,"_CL")]] <- CL
  p[[paste0(s,"_V1")]] <- a$V1 * scl
  p[[paste0(s,"_V2")]] <- a$V2 * scl
  p[[paste0(s,"_Q2")]] <- a$Q2 * scl
  if (s == "A") { p$A_V3 <- a$V3 * scl; p$A_Q3 <- a$Q3 * scl }
  p[[paste0(s,"_SLOPE")]]  <- a$slope
  p[[paste0(s,"_SLOPEP")]] <- a$slopeP
  p[[paste0(s,"_SLOPEE")]] <- a$slopeE
  p[[paste0(s,"_FCYC")]]   <- a$fcyc
  p[[paste0(s,"_STEM")]]   <- a$stem
  p[[paste0(s,"_MUC")]]    <- a$muc
  p[[paste0(s,"_CTHR")]]   <- a$cthr
  p
}

## dose is mg/m2 unless auc = TRUE (carboplatin, Calvert); `days` are HOURS
## after the cycle's first dose.
CIN_REGIMENS <- list(
  docetaxel100 = list(cycle = 504, label = "Docetaxel 100 mg/m2 q3w (Vogel 2005)",
    drugs = list(list(agent="docetaxel", dose=100, days=0))),
  docetaxel75 = list(cycle = 504, label = "Docetaxel 75 mg/m2 q3w",
    drugs = list(list(agent="docetaxel", dose=75, days=0))),
  AT   = list(cycle = 504, label = "AT: doxorubicin 60 + docetaxel 75 (Green 2003)",
    drugs = list(list(agent="docetaxel", dose=75, days=0),
                 list(agent="doxorubicin", dose=60, days=0))),
  CAE  = list(cycle = 504, label = "CAE: cyclo 1000 + doxo 45 + etop 100 d1-3 (Crawford 1991)",
    drugs = list(list(agent="cyclophosphamide", dose=1000, days=0),
                 list(agent="doxorubicin", dose=45, days=0),
                 list(agent="etoposide", dose=100, days=c(0,24,48)))),
  TAC  = list(cycle = 504, label = "TAC: docetaxel 75 + doxo 50 + cyclo 500",
    drugs = list(list(agent="docetaxel", dose=75, days=0),
                 list(agent="doxorubicin", dose=50, days=0),
                 list(agent="cyclophosphamide", dose=500, days=0))),
  AC   = list(cycle = 504, label = "AC: doxorubicin 60 + cyclophosphamide 600 q3w",
    drugs = list(list(agent="doxorubicin", dose=60, days=0),
                 list(agent="cyclophosphamide", dose=600, days=0))),
  ddAC = list(cycle = 336, label = "Dose-dense AC q2w",
    drugs = list(list(agent="doxorubicin", dose=60, days=0),
                 list(agent="cyclophosphamide", dose=600, days=0))),
  EP   = list(cycle = 504, label = "EP: carboplatin AUC5 + etoposide 100 d1-3 (SCLC)",
    drugs = list(list(agent="carboplatin", dose=5, days=0, auc=TRUE),
                 list(agent="etoposide", dose=100, days=c(0,24,48)))),
  GCb  = list(cycle = 504, label = "Gemcitabine 1000 d1,8 + carboplatin AUC5",
    drugs = list(list(agent="gemcitabine", dose=1000, days=c(0,168)),
                 list(agent="carboplatin", dose=5, days=0, auc=TRUE))),
  topotecan = list(cycle = 504, label = "Topotecan 1.5 mg/m2 d1-5 q3w",
    drugs = list(list(agent="topotecan", dose=1.5, days=c(0,24,48,72,96)))),
  pac175q3w = list(cycle = 504, label = "Paclitaxel 175 mg/m2 q3w (3 h)",
    drugs = list(list(agent="paclitaxel", dose=175, days=0))),
  pac80wk = list(cycle = 504, label = "Paclitaxel 80 mg/m2 weekly",
    drugs = list(list(agent="paclitaxel", dose=80, days=c(0,168,336))))
)

## Simulation clock starts T_OFF hours BEFORE the first chemotherapy dose so
## that pre-chemotherapy drugs (trilaciclib -0.5 h, dexamethasone -12 h) are
## actually given.  v1 (and the Python reference) dropped every event at
## t < 0, which silently removed the cycle-1 trilaciclib dose; v1 also gave
## two trilaciclib doses on any day two agents shared.  Output `time` is
## shifted back so that t = 0 is still the first chemotherapy dose.
T_OFF <- 12

CIN_build <- function(regimen, n_cycles = 1, bsa = 1.75, gfr = 90, wt = 70,
                      gcsf = NA, gcsf_start = 24, gcsf_days = 1,
                      trilaciclib = FALSE, dex = FALSE, abx = FALSE,
                      dose_mult = 1, logkill = 0.85, patient = list()) {
  reg  <- CIN_REGIMENS[[regimen]]
  pars <- modifyList(list(BSA = bsa, GFR = gfr, WT = wt), patient)
  ev <- list()
  add <- function(time, cmt, amt, rate = 0)
    ev[[length(ev) + 1]] <<- data.frame(ID = 1, time = time + T_OFF, cmt = cmt,
                                        amt = amt, rate = rate, evid = 1)
  chemo_days <- c()
  dm <- rep_len(dose_mult, n_cycles)
  for (d in reg$drugs) {
    a <- CIN_AGENTS[[d$agent]]
    pars <- modifyList(pars, CIN_slot_params(a, bsa, gfr))
    dose_mg <- if (isTRUE(d$auc)) d$dose * (gfr + 25) else d$dose * bsa
    amt <- dose_mg * 1000 / a$mw                                  # umol
    chemo_days <- c(chemo_days, d$days)
    for (ci in seq_len(n_cycles)) for (dd in d$days)
      if (dm[ci] > 0)
        add((ci - 1)*reg$cycle + dd, SLOT_CMT[[a$slot]], amt*dm[ci], amt*dm[ci]/a$tinf)
  }
  chemo_days <- sort(unique(chemo_days))
  for (ci in seq_len(n_cycles))                       # tumour log-kill pulse
    if (dm[ci] > 0) add((ci - 1)*reg$cycle, "KILLD", logkill * dm[ci])
  if (!any(vapply(reg$drugs, function(d) isTRUE(CIN_AGENTS[[d$agent]]$taxane),
                  logical(1)))) pars$SENS_TAXANE <- 1
  if (!is.na(gcsf) && gcsf != "none") {
    pars$GTYPE <- switch(gcsf, filgrastim = 1, pegfilgrastim = 2, eflapegrastim = 3)
    amt <- switch(gcsf, filgrastim = 5 * wt * 1000, pegfilgrastim = 6e6,
                  eflapegrastim = 3.6e6)                          # ng
    nd  <- if (gcsf == "filgrastim") gcsf_days else 1
    for (ci in seq_len(n_cycles)) for (k in seq_len(nd) - 1)
      add((ci - 1)*reg$cycle + gcsf_start + 24*k, "G_DEP", amt)
  }
  if (trilaciclib) for (ci in seq_len(n_cycles)) for (dd in chemo_days)
    add((ci - 1)*reg$cycle + dd - 0.5, "T_C", 240*bsa, 240*bsa/0.5)
  if (dex) for (ci in seq_len(n_cycles)) for (h in c(-12,0,12,24,36,48))
    add((ci - 1)*reg$cycle + h, "DEX", 8)
  if (abx) for (ci in seq_len(n_cycles)) for (k in 0:10)
    add((ci - 1)*reg$cycle + 120 + 24*k, "ABX", 500)
  ev <- do.call(rbind, ev)
  list(param = pars, events = ev[order(ev$time), ],
       end = n_cycles * reg$cycle, cycle = reg$cycle)
}

CIN_run <- function(mod, regimen, ..., delta = 1) {
  b <- CIN_build(regimen, ...)
  out <- mod %>% param(b$param) %>% data_set(b$events) %>%
    mrgsim(end = b$end + T_OFF, delta = delta, hmax = 0.25,
           maxsteps = 1e6, recsort = 3) %>% as.data.frame()
  out$time <- out$time - T_OFF
  out <- out[out$time >= 0 & !duplicated(out$time), ]
  ## counters integrated from the simulation start; re-zero at chemo time 0
  out$DSN_D <- out$DSN_D - out$DSN_D[1]
  out$P_FN  <- 1 - exp(-(out$CUMHAZ - out$CUMHAZ[1]))
  out
}

## 20 prebuilt scenarios
CIN_SCENARIOS <- list(
  S01_natural          = list(regimen="docetaxel100"),
  S02_peg_day2         = list(regimen="docetaxel100", gcsf="pegfilgrastim", gcsf_start=24),
  S03_peg_same_day     = list(regimen="docetaxel100", gcsf="pegfilgrastim", gcsf_start=0.5),
  S04_filgrastim_d2_11 = list(regimen="docetaxel100", gcsf="filgrastim", gcsf_start=24, gcsf_days=10),
  S05_filgrastim_late  = list(regimen="docetaxel100", gcsf="filgrastim", gcsf_start=168, gcsf_days=7),
  S06_dose_reduce_75   = list(regimen="docetaxel100", dose_mult=0.75),
  S07_crawford_CAE     = list(regimen="CAE"),
  S08_crawford_CAE_G   = list(regimen="CAE", gcsf="filgrastim", gcsf_start=72, gcsf_days=14),
  S09_green_AT_peg     = list(regimen="AT", gcsf="pegfilgrastim"),
  S09b_green_AT_filg   = list(regimen="AT", gcsf="filgrastim", gcsf_start=24, gcsf_days=11),
  S10_EP_sclc          = list(regimen="EP"),
  S11_EP_trilaciclib   = list(regimen="EP", trilaciclib=TRUE),
  S12_GCb_platelets    = list(regimen="GCb"),
  S13_pac_q3w          = list(regimen="pac175q3w"),
  S14_pac_weekly       = list(regimen="pac80wk"),
  S15_ddAC_6cycles     = list(regimen="ddAC", n_cycles=6, gcsf="pegfilgrastim"),
  S16_dex_premed       = list(regimen="docetaxel100", dex=TRUE),
  S17_levofloxacin     = list(regimen="CAE", abx=TRUE),
  S18_low_reserve      = list(regimen="CAE", patient=list(RESERVE=0.75)),
  S19_AC_q3w           = list(regimen="AC"),
  S20_TAC_q3w          = list(regimen="TAC")
)

CIN_simulate_scenarios <- function(mod, scen = CIN_SCENARIOS) {
  out <- lapply(names(scen), function(nm) {
    df <- do.call(CIN_run, c(list(mod = mod), scen[[nm]]))
    df$scenario <- nm
    df
  })
  do.call(rbind, out)
}

## first-cycle metrics (cycle length taken from the regimen)
CIN_summary <- function(df, first_cycle_h = 504) {
  df %>% group_by(scenario) %>%
    summarise(nadir_ANC   = min(ANC[time <= first_cycle_h]),
              nadir_day   = time[time <= first_cycle_h][which.min(ANC[time <= first_cycle_h])]/24,
              DSN_c1_d    = max(DSN_D[time <= first_cycle_h]),
              P_FN_c1     = max(P_FN[time <= first_cycle_h]),
              DSN_total_d = max(DSN_D),
              P_FN_total  = max(P_FN),
              nadir_PLT   = min(PLT),
              nadir_HB    = min(HB),
              peak_TEMP   = max(TEMP),
              tumour_end  = last(TUMOUR),
              reserve_end = last(RESERVE_N),
              .groups = "drop")
}

## monotherapy regimens used only to fit the platelet slopes
CIN_REGIMENS$carbo_mono <- list(cycle = 504, label = "Carboplatin AUC5 q3w",
  drugs = list(list(agent="carboplatin", dose=5, days=0, auc=TRUE)))
CIN_REGIMENS$gem_mono <- list(cycle = 504, label = "Gemcitabine 1000 d1,8 q3w",
  drugs = list(list(agent="gemcitabine", dose=1000, days=c(0,168))))
