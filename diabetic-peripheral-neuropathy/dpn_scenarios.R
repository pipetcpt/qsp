## =====================================================================
## Diabetic Peripheral Neuropathy (DPN) — scenario library + validation
## ---------------------------------------------------------------------
## File: dpn_scenarios.R   (companion to dpn_mrgsolve_model.R, v1.1)
##
##   source("dpn_scenarios.R")        # defines dpn_mod(), dpn_run(),
##                                    # DPN_SCENARIOS, dpn_validate()
##   dpn_validate()                   # prints the calibration table
##
## TIME IS IN DAYS: QD = ii 1, BID = ii 0.5, TID = ii 1/3.
## =====================================================================

suppressPackageStartupMessages(library(mrgsolve))

DPN_MODEL_FILE <- "dpn_mrgsolve_model.R"

dpn_mod <- local({
  cached <- NULL
  function(refresh = FALSE) {
    if (is.null(cached) || refresh)
      cached <<- mread(DPN_MODEL_FILE, quiet = TRUE)
    cached
  }
})

## --- the 12 scenarios -------------------------------------------------
## Each entry returns list(ev = <event object or NULL>, par = <list>).
DPN_SCENARIOS <- list(

  "S1 Untreated" = function(days) list(ev = NULL, par = list()),

  "S2 Pregabalin 150 mg BID" = function(days) list(
    ev  = ev(amt = 150, ii = 0.5, addl = ceiling(days / 0.5), cmt = "GUT_PG"),
    par = list()),

  "S3 Pregabalin 300 mg BID" = function(days) list(
    ev  = ev(amt = 300, ii = 0.5, addl = ceiling(days / 0.5), cmt = "GUT_PG"),
    par = list()),

  "S4 Duloxetine 60 mg QD" = function(days) list(
    ev  = ev(amt = 60, ii = 1, addl = ceiling(days), cmt = "GUT_DLX"),
    par = list()),

  "S5 Duloxetine 120 mg QD" = function(days) list(
    ev  = ev(amt = 120, ii = 1, addl = ceiling(days), cmt = "GUT_DLX"),
    par = list()),

  "S6 Pregabalin + duloxetine" = function(days) list(
    ev  = c(ev(amt = 150, ii = 0.5, addl = ceiling(days / 0.5), cmt = "GUT_PG"),
            ev(amt =  60, ii = 1,   addl = ceiling(days),       cmt = "GUT_DLX")),
    par = list()),

  "S7 ALA 600 mg IV x3wk then PO" = function(days) list(
    ev  = c(ev(amt = 600, ii = 1, addl = 20, cmt = "CEN_ALA"),
            ev(amt = 600, ii = 1, addl = max(0, ceiling(days) - 21),
               cmt = "GUT_ALA", time = 21)),
    par = list()),

  "S8 ALA 600 mg PO QD" = function(days) list(
    ev  = ev(amt = 600, ii = 1, addl = ceiling(days), cmt = "GUT_ALA"),
    par = list()),

  "S9 Epalrestat 50 mg TID" = function(days) list(
    ev  = ev(amt = 50, ii = 1/3, addl = ceiling(days * 3), cmt = "GUT_EP"),
    par = list()),

  "S10 Capsaicin 8% patch q90d" = function(days) list(
    ev  = ev(amt = 1, time = seq(0, days, by = 90), cmt = "CAP_EFF"),
    par = list()),

  "S11 Intensive glycaemic control (HbA1c 7.0)" = function(days) list(
    ev  = NULL, par = list(HbA1c_set = 7.0)),

  "S12 Intensive control + pregabalin + duloxetine + ALA" = function(days) list(
    ev  = c(ev(amt = 150, ii = 0.5, addl = ceiling(days / 0.5), cmt = "GUT_PG"),
            ev(amt =  60, ii = 1,   addl = ceiling(days),       cmt = "GUT_DLX"),
            ev(amt = 600, ii = 1,   addl = ceiling(days),       cmt = "GUT_ALA")),
    par = list(HbA1c_set = 6.5)),

  "S13 10 kHz spinal cord stimulation" = function(days) list(
    ev = NULL, par = list(SCS_ON = 1))
)

## --- runner -----------------------------------------------------------
dpn_run <- function(scenario = "S1 Untreated", days = 365, delta = 1,
                    patient = list(), mod = dpn_mod()) {
  if (!scenario %in% names(DPN_SCENARIOS))
    stop("unknown scenario: ", scenario)
  spec <- DPN_SCENARIOS[[scenario]](days)
  pars <- utils::modifyList(as.list(patient), spec$par)
  m <- mod
  if (length(pars)) m <- update(m, param = pars)
  out <- if (is.null(spec$ev))
    mrgsim(m, end = days, delta = delta)
  else
    mrgsim(m, events = spec$ev, end = days, delta = delta)
  out <- as.data.frame(out)
  out$scenario <- scenario
  out
}

dpn_run_all <- function(days = 365, delta = 1, patient = list()) {
  m <- dpn_mod()
  do.call(rbind, lapply(names(DPN_SCENARIOS),
                        function(s) dpn_run(s, days, delta, patient, m)))
}

at <- function(d, t, v) d[[v]][which.min(abs(d$time - t))]

## --- calibration / validation ----------------------------------------
dpn_validate <- function(verbose = TRUE) {
  m <- dpn_mod()
  d84  <- function(s, days = 84, patient = list())
    dpn_run(s, days, 1, patient, m)

  base84 <- d84("S1 Untreated")
  nrs0   <- at(base84, 0, "NRS")
  nrsP   <- at(base84, 84, "NRS")

  dNRS <- function(s) at(d84(s), 84, "NRS") - nrsP

  ## 3-year arms for the structural endpoints
  yr3 <- function(s, par = list())
    dpn_run(s, 3 * 365, 7, par, m)
  u3   <- yr3("S1 Untreated")
  ep3  <- yr3("S9 Epalrestat 50 mg TID")
  ic3  <- yr3("S11 Intensive glycaemic control (HbA1c 7.0)")

  ncv_slope <- function(d) (at(d, 0, "NCV") - at(d, 3 * 365, "NCV")) / 3
  ien_slope <- function(d) (at(d, 0, "IENFD") - at(d, 3 * 365, "IENFD")) / 3

  ## PK anchors (steady state, day 28)
  pk <- dpn_run("S3 Pregabalin 300 mg BID", 28, 1/48, list(), m)
  pk <- pk[pk$time >= 27, ]
  pgavg <- mean(pk$Cp_PG)
  dl <- dpn_run("S4 Duloxetine 60 mg QD", 28, 1/48, list(), m)
  dl <- dl[dl$time >= 27, ]
  dlavg <- mean(dl$Cp_DLX)

  ## foot-ulcer incidence, untreated, per year
  u1 <- dpn_run("S1 Untreated", 365, 7, list(), m)
  dfu <- at(u1, 365, "DFU_INC")

  rows <- list(
    c("A1  Sural NCV decline, untreated (m/s per year)",
      "0.4 - 0.6", sprintf("%.2f", ncv_slope(u3))),
    c("A2  IENFD decline, untreated (fibres/mm per year)",
      "0.3 - 0.9", sprintf("%.2f", ien_slope(u3))),
    c("A0  Baseline NRS, 10-year DPN patient",
      "6.0 - 7.0", sprintf("%.2f", nrs0)),
    c("A3  Pregabalin 600 mg/d, 12 wk: dNRS vs untreated",
      "-1.3", sprintf("%.2f", dNRS("S3 Pregabalin 300 mg BID"))),
    c("A3b Pregabalin 300 mg/d, 12 wk: dNRS",
      "-1.1", sprintf("%.2f", dNRS("S2 Pregabalin 150 mg BID"))),
    c("A4  Duloxetine 60 mg/d, 12 wk: dNRS",
      "-1.2", sprintf("%.2f", dNRS("S4 Duloxetine 60 mg QD"))),
    c("A4b Duloxetine 120 mg/d, 12 wk: dNRS",
      "-1.3", sprintf("%.2f", dNRS("S5 Duloxetine 120 mg QD"))),
    c("A5  Capsaicin 8% patch, 12 wk: dNRS",
      "-0.9", sprintf("%.2f", dNRS("S10 Capsaicin 8% patch q90d"))),
    c("A5b 10 kHz SCS, 12 wk: dNRS",
      "-3.5 to -4.5", sprintf("%.2f", dNRS("S13 10 kHz spinal cord stimulation"))),
    c("A5c ALA 600 mg IV->PO, 12 wk: dNRS",
      "-0.5 to -1.0", sprintf("%.2f", dNRS("S7 ALA 600 mg IV x3wk then PO"))),
    c("A6  Epalrestat 3 y: NCV decline (m/s per year)",
      "< untreated", sprintf("%.2f", ncv_slope(ep3))),
    c("A7  Intensive control 3 y: % slowing of NCV decline",
      "50 - 60 %",
      sprintf("%.0f %%", 100 * (1 - ncv_slope(ic3) / ncv_slope(u3)))),
    c("A7b Intensive control 3 y: % slowing of IENFD decline",
      "50 - 60 %",
      sprintf("%.0f %%", 100 * (1 - ien_slope(ic3) / ien_slope(u3)))),
    c("A8  Pregabalin Css,avg at 600 mg/d (mg/L)",
      "5 - 7", sprintf("%.2f", pgavg)),
    c("A9  Duloxetine Css,avg at 60 mg/d (mg/L)",
      "0.02 - 0.04", sprintf("%.4f", dlavg)),
    c("A10 Foot-ulcer incidence, untreated year 1",
      "4 - 7 %", sprintf("%.1f %%", 100 * dfu))
  )
  tab <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
  names(tab) <- c("Anchor", "Target", "Model")
  if (verbose) {
    cat("\n=== DPN QSP model v1.1 — calibration anchors ===\n\n")
    print(tab, right = FALSE, row.names = FALSE)
    cat("\n")
  }
  invisible(tab)
}

if (sys.nframe() == 0L) dpn_validate()
