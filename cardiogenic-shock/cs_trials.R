# =============================================================================
# Cardiogenic shock QSP v2 — virtual population and virtual-trial layer
# Sourced by cs_validation.R and cs_shiny_app.R (after cs_mrgsolve_model.R).
# =============================================================================

# Virtual AMI-CS population at randomisation.
#   m_INF  mean necrotic LV fraction at randomisation (severity; fitted per trial
#          population to its reported baseline lactate where one is available)
#   pCA    fraction comatose after resuscitated cardiac arrest
make_pop <- function(n, seed, m_INF = 0.36, sd_INF = 0.05, pCA = 0.45) {
  set.seed(seed)
  tibble::tibble(
    ID    = seq_len(n),
    INF0  = pmin(pmax(rnorm(n, m_INF, sd_INF), 0.15), 0.60),
    ISCC0 = runif(n, 0.05, 0.20),          # jeopardised culprit territory still salvageable
    dV    = pmax(rnorm(n, 0.5, 0.3), 0),   # extra stressed volume at presentation (L)
    CFR   = exp(rnorm(n, log(2.0), 0.25)), # remote coronary flow reserve
    Hb    = pmin(pmax(rnorm(n, 12.5, 1.5), 8), 16),
    CA    = rbinom(n, 1, pCA),
    RVINF = ifelse(runif(n) < 0.25, runif(n, 0.1, 0.4), 0),
    BW    = pmin(pmax(rnorm(n, 82, 14), 50), 140)
  ) %>% mutate(BSA = sqrt(BW * 172 / 3600))
}

# idata for mrgsolve: covariates as parameters, damage covariates as initial conditions.
pop_idata <- function(mod, pop) {
  i0 <- init(mod)
  pop %>% transmute(ID, CFR, Hb, CA, RVINF, BW, BSA,
                    INF_0 = INF0, ISCC_0 = ISCC0, NEC_0 = INF0, dV0 = dV)
}

# Run one trial arm.  `arm` = named list of parameters common to the arm;
# `per_id` = optional data frame (ID + parameter columns) of patient-level overrides.
run_arm <- function(mod, pop, arm, per_id = NULL, times = c(0, 2, 6, 8, 24, 48, 72, 168, 720)) {
  idata <- pop_idata(mod, pop)
  if (!is.null(per_id)) idata <- dplyr::left_join(idata, per_id, by = "ID")
  # arm parameters not overridden per patient
  arm <- arm[setdiff(names(arm), names(idata))]
  tpre <- param(mod)$T_PRE
  out <- mod %>% param(arm) %>%
    mrgsim_df(idata = idata, end = -1, add = c(0, times + tpre), recsort = 3)
  out$time <- round(out$time - tpre, 3)
  out[out$time >= 0, ]
}

# Summarise an arm: per-patient endpoints and late extrapolation.
#   Survival beyond day 30 uses the late hazard (pump failure ~ residual LV
#   function, plus background), evaluated at the day-30 state.
summarise_arm <- function(out, mod) {
  p <- param(mod)
  w <- function(t) out[out$time == t, ]
  b <- w(0); l8 <- w(8); d1 <- w(24); d30 <- w(720)
  lvf30 <- pmax(d30$FUNC, 0.05)^p$nFUNC
  # Post-acute hazard: background + pump-failure hazard that decays from its
  # day-30 level toward 25 % of it with a 90-day time constant [ASM].
  late <- function(days) {
    dt <- pmax(days - 30, 0)
    24 * (p$hBG * dt + p$hL * (1 - lvf30)^2 * (0.25 * dt + 0.75 * 90 * (1 - exp(-dt / 90))))
  }
  surv_at <- function(days) d30$SURV * exp(-late(days))
  tibble::tibble(
    ID = b$ID, LAC0 = b$LAC, MAP0 = b$MAP, CI0 = b$CI, EF0 = b$EF, SCAI0 = b$SCAI,
    PCWP0 = b$PCWP, HR0 = b$HR, CPO0 = b$CPO,
    LAC8 = l8$LAC, IL6_24 = d1$IL6, HR24 = d1$HR, CI24 = d1$CI, MAP24 = d1$MAP,
    LAC24 = d1$LAC, VR24 = d1$VREG,
    AKI30 = d30$AKI, CRmax = pmax(b$CR, d1$CR, w(72)$CR, w(168)$CR),
    S30 = d30$SURV, S180 = surv_at(180), S365 = surv_at(365), S6y = surv_at(6 * 365),
    ann6y = 1 - exp(-late(6 * 365) / (6 - 30 / 365))   # mean annual death rate in day-30 survivors
  )
}

trial_arm <- function(mod, pop, arm, per_id = NULL) {
  summarise_arm(run_arm(mod, pop, arm, per_id), mod)
}

# Standard modern AMI-CS care (IABP-SHOCK II / ECLS-SHOCK / DanGer control arms):
# immediate culprit PCI, NE titrated to MAP 65, dobutamine 5 for 72 h,
# fluid management.
ARM_STD <- list(T_PCI = 1, TITR = 1, FCTRL = 1, DOB_inf = 5, T_INO = 72)
