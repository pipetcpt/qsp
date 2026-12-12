# =============================================================================
#  aa_sim.R — compile the aplastic anaemia model once; dosing, equilibration,
#  scenario library, virtual population and virtual-trial helpers.
#  재생불량성 빈혈 — 모델 컴파일 + 투약 + 평형화 + 시나리오 + 가상 집단/임상시험
#
#  source("aa_sim.R") from aplastic-anemia/ (or the repository root).
#  aa_validation.R and aa_shiny_app.R both use this file, so every number in
#  the README, the validation report and the app comes from the same model.
# =============================================================================
suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

AA_DIR <- if (exists("AA_DIR")) AA_DIR else {
  if (file.exists("aa_mrgsolve_model.R")) "." else "aplastic-anemia/second_validation"
}
source(file.path(AA_DIR, "aa_mrgsolve_model.R"))

M <- 30.4375        # days per month
YR <- 365.25

AA_STATES <- c("HATG","RATG","RATGP","CSAG","CSA","CSAP","EPG","EP","DANG","DAN","GCSFS","GCSF",
               "TEFF","TREG","HSPC","PNHH","DONOR","COND",
               "PE","RET","RBC1","RBC2","RBC3","TRBC","PG","PM","ANCB","MK","PLT","TPLT",
               "SURV","CRBCU","CPLTU","CEV","TEL","TXTOX")

# ---- dosing -----------------------------------------------------------------
#  reg is a named list; every element is optional:
#   hatg  = TRUE                 horse ATG 40 mg/kg/d x 4 d (12-h infusions) from day 0
#   ratg  = TRUE                 rabbit ATG 3.5 mg/kg/d x 5 d
#   csa   = c(mg/kg/d, start_d, full_d, taper_d)   BID; linear taper in monthly steps
#   epag  = c(mg/d, start_d, stop_d), or a list of such blocks (dose escalation)
#   dan   = c(mg/d, start_d, stop_d)                BID
#   gcsf  = c(ug/kg/d, start_d, stop_d)
#   hsct  = day of graft infusion (conditioning from day - 6; GVHD-prophylaxis CsA)
aa_events <- function(reg = list(), wt = 70) {
  e <- list()
  add <- function(x) e[[length(e) + 1]] <<- x
  if (isTRUE(reg$hatg)) add(ev(cmt = "HATG", amt = 40 * wt, rate = 40 * wt / 0.5, time = 0, ii = 1, addl = 3))
  if (isTRUE(reg$ratg)) add(ev(cmt = "RATG", amt = 3.5 * wt, rate = 3.5 * wt / 0.5, time = 0, ii = 1, addl = 4))
  csa_block <- function(mgkg, start, full, taper) {
    n <- max(1, floor(full / 0.5))
    add(ev(cmt = "CSAG", amt = mgkg * wt / 2, time = start, ii = 0.5, addl = n - 1))
    if (!is.na(taper) && taper > 0) {
      steps <- max(1, round(taper / M))
      for (k in seq_len(steps)) {
        frac <- 1 - k / (steps + 1)
        t0 <- start + full + (k - 1) * taper / steps
        add(ev(cmt = "CSAG", amt = frac * mgkg * wt / 2, time = t0, ii = 0.5,
               addl = max(0, floor(taper / steps / 0.5) - 1)))
      }
    }
  }
  if (!is.null(reg$csa)) { r <- reg$csa; csa_block(r[1], r[2], r[3], if (length(r) > 3) r[4] else 0) }
  if (!is.null(reg$epag)) {                       # one block c(mg, start, stop) or a list of blocks
    blocks <- if (is.list(reg$epag)) reg$epag else list(reg$epag)
    for (r in blocks) add(ev(cmt = "EPG", amt = r[1], time = r[2], ii = 1, addl = max(0, floor(r[3] - r[2]) - 1))) }
  if (!is.null(reg$dan)) { r <- reg$dan
    add(ev(cmt = "DANG", amt = r[1] / 2, time = r[2], ii = 0.5, addl = max(0, floor((r[3] - r[2]) / 0.5) - 1))) }
  if (!is.null(reg$gcsf)) { r <- reg$gcsf
    add(ev(cmt = "GCSFS", amt = r[1] * wt, time = r[2], ii = 1, addl = max(0, floor(r[3] - r[2]) - 1))) }
  if (!is.null(reg$hsct)) { t <- reg$hsct
    add(ev(cmt = "COND", amt = 1, time = t - 6))
    add(ev(cmt = "DONOR", amt = 0.01, time = t))
    add(ev(cmt = "TXTOX", amt = 1, time = t))
    add(ev(cmt = "CSAG", amt = 1.5 * wt, time = t - 1, ii = 0.5, addl = 2 * 270)) }
  if (!length(e)) return(NULL)
  ev <- Reduce(`+`, e)
  ev
}

# ---- scenario library (index patient: 35-y adult, SAA, H_DX 0.05) ------------
STD_CSA <- c(5, 0, 6 * M, 0)          # RACE: 5 mg/kg/d
AA_SCENARIOS <- list(
  S01 = list(label = "Supportive care only (transfusions)",                   reg = list()),
  S02 = list(label = "Ciclosporin alone 5 mg/kg/d x 12 mo",                   reg = list(csa = c(5, 0, 12 * M, 0))),
  S03 = list(label = "Horse ATG alone (no ciclosporin)",                      reg = list(hatg = TRUE)),
  S04 = list(label = "Horse ATG + CsA (standard IST)",                        reg = list(hatg = TRUE, csa = STD_CSA)),
  S05 = list(label = "Rabbit ATG + CsA",                                      reg = list(ratg = TRUE, csa = STD_CSA)),
  S06 = list(label = "hATG + CsA + eltrombopag d14-6 mo (RACE)",             reg = list(hatg = TRUE, csa = STD_CSA, epag = c(150, 14, 6 * M))),
  S07 = list(label = "hATG + CsA + eltrombopag d1-6 mo (Townsley cohort 3)", reg = list(hatg = TRUE, csa = STD_CSA, epag = c(150, 0, 6 * M))),
  S08 = list(label = "hATG + CsA + G-CSF (Tichelli 2011)",                   reg = list(hatg = TRUE, csa = STD_CSA, gcsf = c(5, 7, 90))),
  S09 = list(label = "hATG + CsA, CsA tapered over 12 mo after 6 mo",        reg = list(hatg = TRUE, csa = c(5, 0, 6 * M, 12 * M))),
  S10 = list(label = "Matched-sibling HSCT on day 30",                       reg = list(hsct = 30)),
  S11 = list(label = "East Asian patient: hATG + CsA + eltrombopag 75 mg",   reg = list(hatg = TRUE, csa = STD_CSA, epag = c(75, 14, 6 * M)), p = list(EAS = 1)),
  S12 = list(label = "Danazol 800 mg/d x 24 mo (short telomeres)",            reg = list(dan = c(800, 0, 24 * M)), p = list(TEL0 = -1.0, H_DX = 0.09)),
  S13 = list(label = "VSAA (H_DX 0.02): hATG + CsA + eltrombopag",           reg = list(hatg = TRUE, csa = STD_CSA, epag = c(150, 14, 6 * M)), p = list(H_DX = 0.02)),
  S14 = list(label = "Non-severe AA (H_DX 0.12): CsA alone",                  reg = list(csa = c(5, 0, 12 * M, 0)), p = list(H_DX = 0.12))
)

aa_model_p <- function(params = list(), mod = aa_model()) {
  if (length(params)) mod <- param(mod, params)
  mod
}

# ---- equilibration: untreated, transfusion-supported state at diagnosis -----
#  Runs the untreated model (PNH escape off) for 3000 d and returns the final
#  state with the outcome trackers reset.  For a data.frame of individual
#  parameters it returns one row per ID, ready for idata.
aa_equilibrate <- function(params = list(), idata = NULL, mod = aa_model(), days = 3000) {
  m <- aa_model_p(modifyList(params, list(PNH_ESC = 0, IC_SET = 0)), mod)
  out <- if (is.null(idata)) mrgsim(m, end = days, delta = 20, maxsteps = 1e6, rtol = 1e-8, atol = 1e-10)
         else mrgsim(m, idata = idata, end = days, delta = 20, maxsteps = 1e6, rtol = 1e-8, atol = 1e-10)
  df <- as.data.frame(out)
  last <- df[df$time == days, c("ID", AA_STATES)]
  last$SURV <- 1; last$CRBCU <- 0; last$CPLTU <- 0; last$CEV <- 0; last$TXTOX <- 0
  for (s in c("HATG","RATG","RATGP","CSAG","CSA","CSAP","EPG","EP","DANG","DAN","GCSFS","GCSF","DONOR","COND")) last[[s]] <- 0
  # telomere restarts at the patient value
  last$TEL <- if (!is.null(idata) && "TEL0" %in% names(idata)) idata$TEL0 else
              if (!is.null(params$TEL0)) params$TEL0 else 0
  last
}

aa_init_mod <- function(params = list(), mod = aa_model()) {
  st <- aa_equilibrate(params, mod = mod)
  m <- aa_model_p(modifyList(params, list(IC_SET = 1)), mod)
  init(m, as.list(st[1, AA_STATES]))
}

# ---- single run ---------------------------------------------------------------
aa_run <- function(id = NULL, params = list(), reg = NULL, end = 2 * YR, delta = 1) {
  if (!is.null(id)) {
    sc <- AA_SCENARIOS[[id]]
    params <- modifyList(if (is.null(sc$p)) list() else sc$p, params)
    if (is.null(reg)) reg <- sc$reg
  }
  if (is.null(reg)) reg <- list()
  m <- aa_init_mod(params)
  e <- aa_events(reg, wt = if (is.null(params$WT)) 70 else params$WT)
  out <- if (is.null(e)) mrgsim(m, end = end, delta = delta, maxsteps = 1e6, rtol = 1e-8, atol = 1e-10)
         else mrgsim(m, events = e, end = end, delta = delta, maxsteps = 1e6, rtol = 1e-8, atol = 1e-10)
  df <- as.data.frame(out)
  df$month <- df$time / M
  if (!is.null(id)) { df$scenario <- id; df$label <- AA_SCENARIOS[[id]]$label }
  df
}

# ---- virtual population ---------------------------------------------------------
#  [CAL] distributions; see aa_validation_report.md.
#  sev: "saa" (NIH/RACE-type SAA + VSAA mix), "nsaa" (non-severe, Marsh 1999),
#       "vsaa" (very severe only)
aa_vpop <- function(n = 400, seed = 2026, sev = "saa", RH_MED = 0.010, RH_SD = 0.9, RH_PNHN = 0.5,
                    EP_MED = 1.5, EP_SD = 0.9, HC_MED = 0.45) {
  set.seed(seed)
  hdx <- switch(sev,
    saa  = pmin(pmax(exp(rnorm(n, log(0.032), 0.50)), 0.008), 0.068),
    vsaa = pmin(pmax(exp(rnorm(n, log(0.022), 0.30)), 0.010), 0.035),
    nsaa = pmin(pmax(exp(rnorm(n, log(0.10), 0.15)), 0.08), 0.13))   # ANC >= 0.5 but transfusion-dependent (Marsh 1999)
  pnh_pos <- runif(n) < 0.68                           # Sugimori 2006: 68 % PNH+
  data.frame(
    ID    = seq_len(n),
    H_DX  = hdx,
    PNHP  = as.integer(pnh_pos),
    PNH0  = ifelse(pnh_pos, pmin(exp(rnorm(n, log(0.01), 1.2)), 0.25), 0),
    RT    = pmax(0.12 * exp(rnorm(n, 0, 0.30)), 0.075),
    RH    = RH_MED * exp(rnorm(n, 0, RH_SD)) * ifelse(pnh_pos, 1.0, RH_PNHN),
    HCAP  = pmin(HC_MED * exp(rnorm(n, 0, 0.40)), 1.0),
    R_DX  = pmin(pmax(rnorm(n, 0.5, 0.12), 0.2), 0.85),
    TEL0  = rnorm(n, 0, 0.6),
    CL_CSA = 504 * exp(rnorm(n, 0, 0.30)),
    CL_EP  = 10.8 * exp(rnorm(n, 0, 0.35)),
    EM_EPH = EP_MED * exp(rnorm(n, 0, EP_SD))      # eltrombopag sensitivity of the residual HSPC [CAL]
  )
}

#  Simulate a regimen in a virtual population; returns long data at `times`.
aa_vp_run <- function(vp, reg = list(), times = c(0, 3, 6, 12, 24, 36) * M, params = list(),
                      end = max(times)) {
  mod <- aa_model_p(params)
  pcols <- setdiff(names(vp), c("ID", "PNHP"))
  st <- aa_equilibrate(params, idata = vp[, c("ID", pcols)], mod = mod)
  idat <- cbind(vp[, c("ID", pcols)], IC_SET = 1)
  for (s in AA_STATES) idat[[paste0(s, "_0")]] <- st[[s]]
  e <- aa_events(reg)
  tg <- sort(unique(c(times, seq(0, end, by = 7))))
  m <- aa_model_p(modifyList(params, list(IC_SET = 1)), mod)
  out <- if (is.null(e)) mrgsim(m, idata = idat, end = end, tgrid = tg, maxsteps = 1e6, rtol = 1e-6, atol = 1e-9)
         else mrgsim(m, idata = idat, events = e, end = end, tgrid = tg, maxsteps = 1e6, rtol = 1e-6, atol = 1e-9)
  df <- as.data.frame(out)
  df <- df[!duplicated(df[, c("ID", "time")], fromLast = TRUE), ]
  df$PNHP <- vp$PNHP[match(df$ID, vp$ID)]
  df
}

# summary of a VP run at month m: response, CR, survival, transfusion burden
aa_vp_summary <- function(df, months = c(3, 6, 12, 24)) {
  do.call(rbind, lapply(months, function(mm) {
    d <- df[abs(df$time - mm * M) < 0.01, ]
    data.frame(month = mm, n = nrow(d), ORR = mean(d$RESP), PRTI = mean(d$PRTI), CR = mean(d$CR),
               OS = mean(d$SURV), RBCu_per_mo = mean(d$CRBCU) / mm,
               PLTu_per_mo = mean(d$CPLTU) / mm, CEV = mean(d$CEV))
  }))
}

# cumulative incidence (ever reached) of an endpoint by month m, per population
aa_ever <- function(df, col = "CR", m = 24) {
  d <- df[df$time <= m * M + 0.01, ]
  mean(tapply(d[[col]], d$ID, max))
}

# months to first response (NA if none by horizon), per ID
aa_time_to_response <- function(df, col = "RESP") {
  sapply(split(df, df$ID), function(d) { i <- which(d[[col]] > 0.5 & d$time > 0); if (length(i)) d$time[i[1]] / M else NA })
}

# relapse among responders at month `m0`: later SAA by month `m1`
aa_relapse <- function(df, m0 = 6, m1 = 36) {
  ids <- unique(df$ID[abs(df$time - m0 * M) < 0.01 & df$RESP > 0.5])
  if (!length(ids)) return(NA)
  rel <- sapply(ids, function(i) { d <- df[df$ID == i & df$time > m0 * M & df$time <= m1 * M, ]; any(d$SAA > 0.5) })
  mean(rel)
}
