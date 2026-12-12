# =============================================================================
#  aad_sim.R — compile the AAD model once and run the 22-scenario library
#  급성 B형 대동맥 박리 — 모델 컴파일 + 22개 시나리오 구동부
#
#  source("aad_sim.R") from the aortic-dissection/ directory (or set AAD_DIR).
#  Used by aad_validation.R and aad_shiny_app.R so that every number in the
#  README, the validation report and the app comes from the same compiled model.
# =============================================================================
suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

AAD_DIR <- if (exists("AAD_DIR")) AAD_DIR else {
  if (file.exists("aad_mrgsolve_model.R")) "." else "aortic-dissection"
}

# The model file is a .R file, so mread() must be given `file =` explicitly;
# mread("aad_mrgsolve_model", dir) alone looks for aad_mrgsolve_model.cpp.
# Compile once per session (two sessions sharing one build dir unload each
# other's shared object, so each session builds into its own tempdir()).
aad_model <- function() {
  if (!exists(".aad_mod", envir = .GlobalEnv)) {
    m <- mread("aad", AAD_DIR, file = "aad_mrgsolve_model.R",
               soloc = file.path(tempdir(), "aad_build"), quiet = TRUE)
    assign(".aad_mod", m, envir = .GlobalEnv)
  }
  get(".aad_mod", envir = .GlobalEnv)
}

# ---- the scenario library ---------------------------------------------------
#  phase "acute" = 72 h, delta 0.1 h ; phase "chronic" = 5 y, delta 24 h
AAD_SCENARIOS <- list(
  S01 = list(label = "Untreated (natural history, 72 h)",        end = 72, p = list()),
  S02 = list(label = "Nicardipine only (to 15 mg/h)",            end = 72, p = list(VD_AGENT = 1, VD_MAX = 15)),
  S03 = list(label = "Esmolol only (titrated on SBP)",           end = 72, p = list(BB_AGENT = 1, BB_MAX = 1350, BB_ON_SBP = 1)),
  S04 = list(label = "Guideline: esmolol to HR 60, then nicardipine", end = 72, p = list(BB_AGENT = 1, BB_MAX = 900, VD_AGENT = 1, VD_MAX = 15)),
  S05 = list(label = "Nitroprusside only (to 3 ug/kg/min)",      end = 72, p = list(VD_AGENT = 3, VD_MAX = 13.5)),
  S06 = list(label = "Nitroprusside + esmolol (Wheat)",          end = 72, p = list(VD_AGENT = 3, VD_MAX = 13.5, BB_AGENT = 1, BB_MAX = 900)),
  S07 = list(label = "Labetalol (titrated on SBP)",              end = 72, p = list(BB_AGENT = 2, BB_MAX = 120, BB_ON_SBP = 1)),
  S08 = list(label = "Clevidipine + esmolol",                    end = 72, p = list(VD_AGENT = 2, VD_MAX = 21, BB_AGENT = 1, BB_MAX = 900)),
  S09 = list(label = "Analgesia only (fentanyl 75 ug/h)",        end = 72, p = list(R_FEN = 0.075)),
  S10 = list(label = "Fentanyl + esmolol + nicardipine",         end = 72, p = list(R_FEN = 0.075, BB_AGENT = 1, BB_MAX = 900, VD_AGENT = 1, VD_MAX = 15)),
  S11 = list(label = "Renal branch off FL, target SBP 95",       end = 72, p = list(VD_AGENT = 1, VD_MAX = 32, BB_AGENT = 1, BB_MAX = 900, SBP_SET = 95, OBST_REN = 0.45, INV_REN = 1, INV_MES = 1)),
  S12 = list(label = "Renal branch off FL, target SBP 110",      end = 72, p = list(VD_AGENT = 1, VD_MAX = 32, BB_AGENT = 1, BB_MAX = 900, OBST_REN = 0.45, INV_REN = 1, INV_MES = 1)),
  S13 = list(label = "High-rate nitroprusside, renal impairment", end = 72, p = list(VD_AGENT = 3, VD_MAX = 45, BB_AGENT = 1, BB_MAX = 900, OBST_REN = 0.45, INV_REN = 1, SBP_SET = 100)),
  S14 = list(label = "5 y: patent false lumen (large re-entry)", end = 43800, p = list(GRE0 = 2.40, D_MET = 100, D_LOS = 50)),
  S15 = list(label = "5 y: partial thrombosis (blind sac)",      end = 43800, p = list(GRE0 = 0.05, D_MET = 100, D_LOS = 50)),
  S16 = list(label = "5 y: complete thrombosis (9 mm2 entry)",   end = 43800, p = list(GRE0 = 0.05, AEN0 = 9, D_MET = 100, D_LOS = 50)),
  S17 = list(label = "5 y: TEVAR at day 14",                     end = 43800, p = list(GRE0 = 0.05, TEVAR_T = 336, D_MET = 100, D_LOS = 50)),
  S18 = list(label = "5 y: Marfan-like wall, metoprolol + losartan", end = 43800, p = list(GEN_MMP = 2.2, GRE0 = 0.05, D_MET = 100, D_LOS = 50)),
  S19 = list(label = "5 y: Marfan-like wall, metoprolol only",   end = 43800, p = list(GEN_MMP = 2.2, GRE0 = 0.05, D_MET = 100, D_LOS = 0)),
  S20 = list(label = "5 y: 25% adherence",                       end = 43800, p = list(GRE0 = 0.05, D_MET = 100, D_LOS = 50, ADHERE = 0.25)),
  S21 = list(label = "Nicardipine above label (30 mg/h)",        end = 72, p = list(VD_AGENT = 1, VD_MAX = 30)),
  # v2: S22 is a dose REDUCTION (half the oral doses) that lets pressure run
  # higher after TEVAR.  v1 also set SBP_SET = 135, which does nothing when no
  # titration controller is on, so it has been removed.
  S22 = list(label = "5 y: TEVAR + permissive pressure (half doses)", end = 43800, p = list(GRE0 = 0.05, TEVAR_T = 336, D_MET = 50, D_LOS = 25))
)

aad_run <- function(id = NULL, params = list(), end = NULL, delta = NULL,
                    mod = aad_model()) {
  if (!is.null(id)) {
    sc <- AAD_SCENARIOS[[id]]
    params <- modifyList(sc$p, params)
    if (is.null(end)) end <- sc$end
  }
  if (is.null(end)) end <- 72
  if (is.null(delta)) delta <- if (end > 800) 24 else 0.1
  if (length(params)) mod <- param(mod, params)
  out <- mod %>% mrgsim(end = end, delta = delta,
                                         rtol = 1e-8, atol = 1e-10, maxsteps = 1e6)
  df <- as.data.frame(out)
  if (!is.null(id)) df$scenario <- id
  df
}

# summary row used by the validation suite and the app
aad_summary <- function(df) {
  last <- df[nrow(df), ]
  a0 <- df$AEN[1]
  yrs <- (df$time - df$time[1]) / 8760
  d55 <- which(df$D_AORTA >= 55)
  late <- df$time >= 8760   # growth rate measured over years 1-5 (chronic phase)
  rate <- if (sum(late) > 2) unname(coef(lm(df$D_AORTA[late] ~ yrs[late]))[2]) else NA
  data.frame(
    SBP = last$SBP, DBP = last$DBP, HR = last$HR, DPDT = last$DPDT,
    SIG_FL = last$SIGMA_FL_SYS, ASI = last$ASI, ASI_FLAP = last$ASI_FLAP,
    PAIN = last$PAIN, TEAR_GROWTH = 100 * (last$AEN / a0 - 1),
    MORT = last$MORTALITY, SURV = last$SURV, QREN = last$QREN, PRA = last$PRA,
    CREAT = last$CREAT, LACT = max(df$LACT), CN = max(df$CYANIDE),
    SCN = max(df$THIOCYANATE), THRFL = last$THRFL, PFL_DIA = last$PFL_DIASTOLIC,
    D_AO = last$D_AORTA, GROWTH_MM_Y = rate,
    # growth is only meaningful over >= 1 y (72-h arms would report the acute
    # true-lumen compression as a huge negative 'rate')
    GROWTH_AVG = if (yrs[length(yrs)] >= 1) (last$D_AORTA - df$D_AORTA[1]) / yrs[length(yrs)] else NA,
    T55_Y = if (length(d55)) df$time[d55[1]] / 8760 else NA,
    SCI_MAX = max(df$SCI), OCC_B = last$OCC_BETA1, OCC_DHP = last$OCC_CCB,
    RATE_VD = last$RATE_VD, MMP9 = last$MMP9, AT1 = last$OCC_AT1
  )
}
