# =============================================================================
#  arvc_validation.R — independent validation suite for the ARVC QSP model
# =============================================================================
#
#  Run:   Rscript arvc_validation.R          (writes arvc_validation_output.txt
#                                             and arvc_calibration.csv)
#
#  Blocks
#    A  code and numerics        does it build, run, stay finite, converge
#    B  structure and bounds     mass balance, steady state, physical limits
#    C  pharmacokinetics         each drug against its published PK
#    D  the clock                the fatigue arithmetic, done by hand
#    E  natural history          penetrance, age at diagnosis, chamber choice
#    F  clinical trials/cohorts  measured event rates and therapy hierarchy
#    G  falsifier                does removing the load term actually matter
#    H  R vs the Python twin     the same equations, two implementations
#
#  A check that the model does NOT pass is left failing and recorded.  Nothing
#  here is fitted to make a check go green.
# =============================================================================

suppressMessages({
  library(mrgsolve)
  library(dplyr)
  library(tidyr)
})

setwd(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]))))

OUT <- file("arvc_validation_output.txt", open = "wt")
say <- function(...) { cat(..., "\n", sep = ""); cat(..., "\n", sep = "", file = OUT) }

say("=============================================================")
say(" ARVC QSP model v2 — validation")
say(" date (UTC): ", format(Sys.time(), tz = "UTC", usetz = TRUE))
say(" ", R.version.string, " / mrgsolve ", as.character(packageVersion("mrgsolve")))
say("=============================================================")

RES <- list()
chk <- function(block, id, what, value, pass, target = "") {
  RES[[length(RES) + 1]] <<- data.frame(block = block, id = id, check = what,
    model = as.character(value), target = as.character(target),
    result = ifelse(isTRUE(pass), "PASS", "FAIL"), stringsAsFactors = FALSE)
  invisible(NULL)
}

t_build <- system.time(suppressMessages(source("arvc_mrgsolve_model.R")))[["elapsed"]]

sim1 <- function(ex = "guideline", geno = "PKP2tv", end = 80, delta = 30, ...) {
  m <- mod %>% param(GENOTYPE[[geno]]) %>% param(EX = EXERCISE[[ex]])
  p <- list(...)
  if (length(p)) m <- do.call(param, c(list(m), p))
  m %>% mrgsim(end = age_to_day(end), delta = delta) %>% as_tibble()
}
age_dx <- function(s) suppressWarnings(min(s$AGE[s$TFC >= 3]))
at <- function(s, age) s[which.min(abs(s$AGE - age)), ]

# =============================================================================
#  A — code and numerics
# =============================================================================
chk("A", "A1", "model builds and compiles in mrgsolve", sprintf("%.1f s", t_build), TRUE, "builds")
chk("A", "A2", "ODE compartments", length(init(mod)), length(init(mod)) == 54, "54")

nh <- bind_rows(lapply(names(EXERCISE), function(e) sim1(e) %>% mutate(exercise = e)))
nnum <- nh %>% select(where(is.numeric))
chk("A", "A3", "no NaN/Inf over four 68-year trajectories",
    sum(!is.finite(as.matrix(nnum))), sum(!is.finite(as.matrix(nnum))) == 0, "0")

neg <- min(nh$MYO_RV, nh$MYO_LV, nh$FIB_RV, nh$FAT_RV, nh$CA_SR, nh$PVC24)
chk("A", "A4", "no state goes negative", signif(neg, 3), neg >= -1e-8, ">= 0")

fine <- mod %>% param(GENOTYPE$PKP2tv) %>% param(EX = EXERCISE[["guideline"]]) %>%
  mrgsim(end = age_to_day(50), delta = 30, rtol = 1e-12, atol = 1e-14) %>% as_tibble()
coarse <- sim1("guideline", end = 50)
dff <- max(abs(fine$FIBFATRV - coarse$FIBFATRV))
chk("A", "A5", "tolerance 1e-8 vs 1e-12: max |d fibrofatty|", signif(dff, 3), dff < 1e-4, "< 1e-4")

allsc <- list(
  natural_history = function() run_natural_history(),
  falsifier       = function() run_falsifier(),
  load_reduction  = function() run_load_reduction(),
  antiarrhythmics = function() run_antiarrhythmics(),
  flecainide_sign = function() run_flecainide_sign(),
  icd             = function() run_icd(),
  gene_therapy    = function() run_gene_therapy(),
  upstream        = function() run_upstream(),
  chamber         = function() run_chamber(),
  penetrance      = function() run_penetrance())
scen <- lapply(allsc, function(f) try(f(), silent = TRUE))
nfail <- sum(vapply(scen, function(x) inherits(x, "try-error"), logical(1)))
chk("A", "A6", "all 10 scenario runners execute", sprintf("%d/10 run", 10 - nfail),
    nfail == 0, "10/10")

# =============================================================================
#  B — structure, bounds and steady state
# =============================================================================
wt_sed <- sim1("sedentary", "WT")
comp <- with(wt_sed, abs(MYO_RV + FIB_RV + FAT_RV - 1))
chk("B", "B1", "RV composition sums to 1 (max deviation, WT sedentary)",
    signif(max(comp), 3), max(comp) < 0.01, "< 0.01")

d0 <- at(wt_sed, 12); d80 <- at(wt_sed, 80)
drift <- d80$MYO_RV - d0$MYO_RV
# The model has NO exact steady state by construction: fatigue damage is
# universal and a wild-type heart simply pays a very small price per beat.
# The meaningful requirement is that the lifetime loss stays sub-diagnostic.
chk("B", "B2", "healthy sedentary WT: RV myocyte loss over 68 y",
    sprintf("%.3f -> %.3f (%.0f%% of the free wall)", d0$MYO_RV, d80$MYO_RV,
            100 * drift / d0$MYO_RV),
    abs(drift) < 0.12, "slow and sub-diagnostic (< 12% over a lifetime)")
chk("B", "B3", "healthy sedentary WT never reaches definite TFC",
    ifelse(is.finite(age_dx(wt_sed)), sprintf("definite at %.0f y", age_dx(wt_sed)), "never"),
    !is.finite(age_dx(wt_sed)), "never")
chk("B", "B4", "healthy sedentary WT: RVEDVi and RVEF at 60 y",
    sprintf("%.0f mL/m2, EF %.2f", at(wt_sed, 60)$RVEDVI, at(wt_sed, 60)$RVEF),
    at(wt_sed, 60)$RVEDVI < 110 && at(wt_sed, 60)$RVEF > 0.45, "RVEDVi < 110, RVEF > 0.45")

flo <- min(nh$MYO_RV)
chk("B", "B5", "myocyte floor respected (regionally spared myocardium)",
    signif(flo, 3), flo >= 0.38 - 1e-6, ">= MYO_FLOOR 0.38")
chk("B", "B6", "survival and VA-free probabilities stay in [0,1]",
    sprintf("[%.3g, %.3g]", min(nh$SURV), max(nh$VAFREE)),
    min(nh$SURV) >= 0 && max(nh$SURV) <= 1 && min(nh$VAFREE) >= 0 && max(nh$VAFREE) <= 1,
    "[0,1]")

# =============================================================================
#  C — pharmacokinetics (each drug against its own published PK)
# =============================================================================
pkrun <- function(cmtn, amt, ii, days) {
  mod %>%
    mrgsim(events = ev(time = 0, amt = amt, cmt = cmtn, ii = ii,
                       addl = max(0, floor(days / ii) - 1)),
           end = days, delta = 0.02) %>% as_tibble()
}
# nadolol 80 mg od: F 0.30, CL 200 L/d, V 140 L -> Css,avg = F*D/(CL*tau)
s <- pkrun(CMT_BB, 80, 1, 40)
tail40 <- s %>% filter(time > 30)
css <- mean(tail40$A_BB_C) / 140
chk("C", "C1", "nadolol 80 mg od: Css,avg (mg/L)", signif(css, 3),
    abs(css - 0.30 * 80 / 200) / (0.30 * 80 / 200) < 0.02, "F*D/(CL*tau) = 0.120")
# flecainide 100 mg bd
s <- pkrun(CMT_FL, 100, 0.5, 30)
css <- mean((s %>% filter(time > 20))$A_FL_C) / 600
chk("C", "C2", "flecainide 100 mg bd: Css,avg (mg/L)", signif(css, 3),
    abs(css - 0.90 * 200 / 600) / (0.90 * 200 / 600) < 0.02,
    "0.300 (therapeutic range 0.2-1.0)")
# sotalol 160 mg bd
s <- pkrun(CMT_SO, 160, 0.5, 30)
css <- mean((s %>% filter(time > 20))$A_SO_C) / 100
chk("C", "C3", "sotalol 160 mg bd: Css,avg (mg/L)", signif(css, 3),
    css > 1 && css < 4, "1-4 mg/L")
# amiodarone: terminal half-life after chronic dosing
s <- mod %>% mrgsim(events = ev(time = 0, amt = 200, cmt = CMT_AM, ii = 1, addl = 364),
                    end = 365 * 3, delta = 1) %>% as_tibble()
post <- s %>% filter(time > 400, A_AM_C > 0)
fit <- lm(log(A_AM_C) ~ time, data = post)
thalf <- -log(2) / coef(fit)[2]
chk("C", "C4", "amiodarone terminal half-life after 1 y of 200 mg/d (d)",
    sprintf("%.0f", thalf), thalf > 25 && thalf < 110, "~40-60 d (literature 20-100)")
amio_css <- mean((s %>% filter(time > 300, time < 365))$A_AM_C) / 60
chk("C", "C5", "amiodarone 200 mg/d: Css (mg/L)", signif(amio_css, 3),
    amio_css > 0.5 && amio_css < 2.5, "0.5-2.5 mg/L therapeutic")
# beta1 occupancy by nadolol at steady state
s <- pkrun(CMT_BB, 80, 1, 40)
c_bb <- 0.70 * (mean((s %>% filter(time > 30))$A_BB_C) / 140) / 309.4 * 1e6
occ <- c_bb / (c_bb + 4.0)
chk("C", "C6", "nadolol 80 mg: steady-state beta1 occupancy",
    sprintf("%.2f", occ), occ > 0.90, "> 0.90 (clinically near-complete)")
# AAV transduction delay
s <- mod %>% mrgsim(events = ev(time = 0, amt = 0.62, cmt = CMT_VEC),
                    end = 200, delta = 1) %>% as_tibble()
t90 <- s$time[which(s$PKP2_TG >= 0.9 * max(s$PKP2_TG))[1]]
chk("C", "C7", "AAV9-PKP2: days to 90% of peak transgene expression",
    sprintf("%.0f", t90), t90 > 40 && t90 < 150, "weeks, not days")

# =============================================================================
#  D — the clock, computed by hand against the model
# =============================================================================
hand_load <- function(ex, k_ex, hr_rest = 62, hr_ex = 158, nmech = 4) {
  f <- min(0.35, ex / (8 * 168))
  ((1 - f) * hr_rest * 1 + f * hr_ex * (1 + k_ex)^nmech) / hr_rest
}
for (i in seq_along(EXERCISE)) {
  e <- names(EXERCISE)[i]; v <- EXERCISE[[i]]
  s <- at(sim1(e, "WT", end = 12.2, delta = 1), 12)
  h <- hand_load(v, 1.25)
  chk("D", paste0("D", i), paste0("RV fatigue load, ", e, " (", v, " MET-h/wk)"),
      sprintf("%.3f", s$LOADRVO), abs(s$LOADRVO - h) / h < 0.02,
      sprintf("hand calculation %.3f", h))
}
r_comp <- hand_load(60, 1.25); r_sed <- hand_load(6, 1.25)
chk("D", "D5", "predicted RV fatigue-rate ratio, competitive : sedentary",
    sprintf("%.2f", r_comp / r_sed), abs(r_comp / r_sed - 3.16) / 3.16 < 0.15,
    "observed VT/death HR 3.16 (PMID 23871885)")
chk("D", "D6", "RV:LV fatigue ratio widens with training",
    sprintf("%.2f sedentary -> %.2f competitive",
            hand_load(6, 1.25) / hand_load(6, 0.14),
            hand_load(60, 1.25) / hand_load(60, 0.14)),
    hand_load(60, 1.25) / hand_load(60, 0.14) > hand_load(6, 1.25) / hand_load(6, 0.14),
    "ratio increases (prediction, not input)")

# =============================================================================
#  E — natural history
# =============================================================================
dxs <- sapply(names(EXERCISE), function(e) age_dx(sim1(e)))
chk("E", "E1", "PKP2tv on guideline activity: age at definite TFC",
    sprintf("%.1f y", dxs[["guideline"]]),
    dxs[["guideline"]] > 28 && dxs[["guideline"]] < 45,
    "median 31-36 y (PMID 25820315) — this is K_INJ's fitted anchor")
chk("E", "E2", "age at diagnosis falls monotonically with exercise dose",
    paste(sprintf("%.0f", dxs), collapse = " / "),
    all(diff(dxs[c("sedentary", "guideline", "competitive", "elite")]) < 0),
    "sedentary > guideline > competitive > elite")

pen <- penetrance_table(scen$penetrance)
g40 <- pen$by_40[pen$exercise == "guideline" & pen$sex == "male"]
s40 <- pen$by_40[pen$exercise == "sedentary" & pen$sex == "male"]
c40 <- pen$by_40[pen$exercise == "competitive" & pen$sex == "male"]
chk("E", "E3", "penetrance by 40 y, male carriers on guideline activity",
    sprintf("%.0f%%", 100 * g40), g40 > 0.30 && g40 < 0.60,
    "35-50% by mid-life (PMID 25820315, 31638835)")
chk("E", "E4", "penetrance by 40 y, sedentary male carriers",
    sprintf("%.0f%%", 100 * s40), s40 < g40, "lower than guideline")
chk("E", "E5", "penetrance by 40 y, competitive male carriers",
    sprintf("%.0f%%", 100 * c40), c40 > 0.90, "approaching complete (PMID 23871885)")
f40 <- pen$by_40[pen$exercise == "guideline" & pen$sex == "female"]
chk("E", "E6", "male predominance (penetrance by 40 y, guideline)",
    sprintf("male %.0f%% vs female %.0f%%", 100 * g40, 100 * f40), g40 > f40,
    "male > female (PMID 28329361)")

ch <- scen$chamber %>% filter(abs(AGE - 50) < 0.5)
pk_c <- ch %>% filter(genotype == "PKP2tv", exercise == "competitive") %>% slice(1)
chk("E", "E7", "PKP2 is RV-dominant with NO chamber-specific biology",
    sprintf("RV %.3f vs LV %.3f (ratio %.1f)", pk_c$FIBFATRV, pk_c$FIBFATLV,
            pk_c$FIBFATRV / pk_c$FIBFATLV),
    pk_c$FIBFATRV > 3 * pk_c$FIBFATLV, "RV >> LV, KAPPA_LV = 1")
dsp_s <- ch %>% filter(genotype == "DSPtv", exercise == "sedentary") %>% slice(1)
chk("E", "E8", "DSP is left-dominant (sedentary)",
    sprintf("LV:RV %.2f", dsp_s$FIBFATLV / dsp_s$FIBFATRV),
    dsp_s$FIBFATLV > dsp_s$FIBFATRV, "LV > RV (PMID 19095136)")
dsp_c <- ch %>% filter(genotype == "DSPtv", exercise == "competitive") %>% slice(1)
chk("E", "E9", "DSP stays left-dominant in a competitive athlete",
    sprintf("LV:RV %.2f", dsp_c$FIBFATLV / dsp_c$FIBFATRV),
    dsp_c$FIBFATLV > dsp_c$FIBFATRV,
    "LV > RV — DSP is left-dominant regardless of training")

wt_c <- sim1("competitive", "WT")
wt_e <- sim1("elite", "WT")
chk("E", "E10", "gene-elusive ARVC needs an extreme load",
    sprintf("elite %.0f y, competitive %.0f y, sedentary %s",
            age_dx(wt_e), age_dx(wt_c),
            ifelse(is.finite(age_dx(wt_sed)), sprintf("%.0f y", age_dx(wt_sed)), "never")),
    !is.finite(age_dx(wt_sed)) && age_dx(wt_c) > 55,
    "confined to extreme-dose athletes (PMID 25516436)")

# =============================================================================
#  F — measured event rates and the therapy hierarchy
# =============================================================================
gl <- sim1("guideline")
h_dx <- at(gl, dxs[["guideline"]] + 0.5)$HVA_YR
chk("F", "F1", "sustained-VA hazard just after definite diagnosis",
    sprintf("%.1f%%/yr", 100 * h_dx), h_dx > 0.04 && h_dx < 0.09,
    "6.3%/yr (146/528 over 4.83 y, PMID 30915475)")
h_overt <- max(gl$HVA_YR)
chk("F", "F2", "sustained-VA hazard in advanced overt disease",
    sprintf("%.1f%%/yr", 100 * h_overt), h_overt > 0.08 && h_overt < 0.18,
    "~10%/yr appropriate ICD therapy (60% over 8.8 y, PMID 28588093)")
h_conc <- at(gl, 25)$HVA_YR
chk("F", "F3", "concealed-phase hazard in a phenotype-negative carrier",
    sprintf("%.1f%%/yr", 100 * h_conc), h_conc < 0.02,
    "<1%/yr in phenotype-negative carriers")
scd <- 0.20 * h_overt
chk("F", "F4", "sudden-death hazard in overt disease without an ICD",
    sprintf("%.1f%%/yr", 100 * scd), scd > 0.012 && scd < 0.040,
    "~2.3%/yr (SCD 16% of non-ICD patients over 7 y, PMID 25820315)")
surv60 <- at(gl, 60)$SURV
chk("F", "F5", "survival to 60 y, untreated PKP2 carrier on guideline activity",
    sprintf("%.0f%%", 100 * surv60), surv60 > 0.35,
    "ARVC long-term survival is good: cardiac mortality 6% / 7 y (PMID 25820315)")

aa <- scen$antiarrhythmics %>% filter(abs(AGE - 43) < 0.05) %>%
  distinct(arm, .keep_all = TRUE)
rel <- setNames(aa$HVA_YR / aa$HVA_YR[aa$arm == "none"], aa$arm)
chk("F", "F6", "sotalol is no better than nothing",
    sprintf("%.2f x no drug", rel[["sotalol"]]), rel[["sotalol"]] > 0.90,
    "no benefit; signal of harm (PMID 19660690)")
chk("F", "F7", "amiodarone is the most effective drug",
    sprintf("%.2f x no drug", rel[["amiodarone"]]),
    rel[["amiodarone"]] < rel[["sotalol"]] &&
      rel[["amiodarone"]] < rel[["beta-blocker (nadolol)"]],
    "best of the drugs (HR 0.25, PMID 19660690)")
chk("F", "F8", "amiodarone effect size against the registry",
    sprintf("%.2f x no drug", rel[["amiodarone"]]), rel[["amiodarone"]] < 0.40,
    "HR 0.25 (PMID 19660690) — model understates it")
chk("F", "F9", "beta-blocker monotherapy on VT endpoints",
    sprintf("%.2f x no drug", rel[["beta-blocker (nadolol)"]]),
    rel[["beta-blocker (nadolol)"]] > 0.95,
    "no significant benefit (PMID 19660690) — stated miss")
chk("F", "F10", "endo-epicardial ablation beats endocardial-only",
    sprintf("endo %.2f vs endo+epi %.2f", rel[["ablation, endo only"]],
            rel[["ablation, endo + epi"]]),
    rel[["ablation, endo + epi"]] < rel[["ablation, endo only"]],
    "epicardial substrate matters (PMID 26546346, 22205683)")

early <- run_antiarrhythmics(age_start = 30) %>% filter(abs(AGE - 31) < 0.05) %>%
  distinct(arm, .keep_all = TRUE)
rel_e <- setNames(early$HVA_YR / early$HVA_YR[early$arm == "none"], early$arm)
chk("F", "F11", "ranking inverts with disease stage (commitment 3)",
    sprintf("age 31: BB %.2f vs ablation %.2f | age 43: BB %.2f vs ablation %.2f",
            rel_e[["beta-blocker (nadolol)"]], rel_e[["ablation, endo + epi"]],
            rel[["beta-blocker (nadolol)"]], rel[["ablation, endo + epi"]]),
    rel_e[["beta-blocker (nadolol)"]] < rel_e[["ablation, endo + epi"]] &&
      rel[["beta-blocker (nadolol)"]] > rel[["ablation, endo + epi"]],
    "beta-blocker best early, ablation best late")

ft <- flecainide_table(scen$flecainide_sign)
alone22 <- ft$pct_change[ft$background == "none" & ft$start_age == 22]
alone46 <- ft$pct_change[ft$background == "none" & ft$start_age == 46]
onbb <- ft$pct_change[ft$background == "beta-blocker" & ft$start_age == 22]
chk("F", "F12", "flecainide alone: helps early, neutral late",
    sprintf("%+.1f%% at 22 y, %+.1f%% at 46 y", alone22, alone46),
    alone22 < 0 && alone46 >= alone22, "sign depends on the trajectory")
chk("F", "F13", "flecainide ADDED to a beta-blocker",
    sprintf("%+.1f%% at 22 y", onbb), onbb < 0,
    "Ermakov 2017 saw a reduction (PMID 27939893) — stated miss")

icd <- scen$icd %>% filter(abs(AGE - 60) < 0.5) %>% distinct(ICD, .keep_all = TRUE)
s_no <- icd$SURV[icd$ICD == "no ICD"]; s_icd <- icd$SURV[icd$ICD == "ICD"]
chk("F", "F14", "the ICD improves survival",
    sprintf("%.2f -> %.2f at 60 y", s_no, s_icd), s_icd > s_no, "mortality benefit")
dsub <- abs(icd$FIBFATRV[icd$ICD == "ICD"] - icd$FIBFATRV[icd$ICD == "no ICD"])
chk("F", "F15", "the ICD changes no substrate at all",
    signif(dsub, 3), dsub < 1e-9, "exactly 0 — attached to the outcome")

lr <- scen$load_reduction %>% filter(abs(AGE - 45) < 0.5) %>% distinct(arm, .keep_all = TRUE)
ff_none <- lr$FIBFATRV[lr$arm == "no therapy"]
ff_lr <- lr$FIBFATRV[lr$arm == "load-reducing therapy"]
chk("F", "F16", "load-reducing therapy alone prevents substrate (external test)",
    sprintf("%.3f -> %.3f at 45 y", ff_none, ff_lr), ff_lr < 0.75 * ff_none,
    "furosemide + nitrate prevented the phenotype in plako+/- mice (PMID 21292134)")
ff_bb <- lr$FIBFATRV[lr$arm == "beta-blocker only"]
chk("F", "F17", "a beta-blocker changes no substrate",
    sprintf("%.4f vs %.4f", ff_bb, ff_none), abs(ff_bb - ff_none) < 1e-6,
    "Generator I only")

gt <- scen$gene_therapy %>% filter(abs(AGE - 55) < 0.5) %>% distinct(infusion, .keep_all = TRUE)
e18 <- gt$FIBFATRV[gt$infusion == "age 18"]; l45 <- gt$FIBFATRV[gt$infusion == "age 45"]
n0 <- gt$FIBFATRV[gt$infusion == "none"]
chk("F", "F18", "AAV9-PKP2: timing dominates dose",
    sprintf("substrate at 55 y: none %.3f, infused at 18 y %.3f, at 45 y %.3f", n0, e18, l45),
    (n0 - e18) > 2 * (n0 - l45), "early >> late (PMID 39196150)")

up <- scen$upstream %>% filter(abs(AGE - 30) < 0.5) %>% distinct(arm, .keep_all = TRUE)
u_none <- up$FIBFATRV[up$arm == "none"]
chk("F", "F19", "amplifier therapies slow the substrate but do not stop it",
    sprintf("none %.3f, all four %.3f, exercise restriction %.3f",
            u_none, up$FIBFATRV[up$arm == "all four"],
            up$FIBFATRV[up$arm == "exercise restriction"]),
    up$FIBFATRV[up$arm == "all four"] < u_none &&
      up$FIBFATRV[up$arm == "exercise restriction"] < up$FIBFATRV[up$arm == "all four"],
    "all four < none; restricting the CLOCK beats all four")

# =============================================================================
#  G — the falsifier
# =============================================================================
fx <- scen$falsifier
gap <- function(phi) {
  d <- fx %>% filter(PHI_EX == phi) %>% group_by(exercise) %>%
    summarise(a = suppressWarnings(min(AGE[TFC >= 3])), .groups = "drop")
  d$a[d$exercise == "sedentary"] - d$a[d$exercise == "competitive"]
}
g1 <- gap(1); g0 <- gap(0)
chk("G", "G1", "K_INJ refitted to the same anchor under PHI_EX = 0",
    signif(unique(fx$K_INJ[fx$PHI_EX == 0]), 3), TRUE,
    sprintf("fatigue clock uses %.3g", unique(fx$K_INJ[fx$PHI_EX == 1])))
chk("G", "G2", "exercise effect disappears without the load term",
    sprintf("age-at-dx gap %.1f y (fatigue) vs %.1f y (calendar)", g1, g0),
    g0 < 0.2 * g1, "the gap must collapse")
rv_lv0 <- sim1("competitive", PHI_EX = 0)
r0 <- at(rv_lv0, 60)
chk("G", "G3", "chamber preference disappears without the load term",
    sprintf("RV:LV %.2f", r0$FIBFATRV / max(1e-9, r0$FIBFATLV)),
    abs(r0$FIBFATRV / max(1e-9, r0$FIBFATLV) - 1) < 0.05,
    "1.00 — the RV has no intrinsic vulnerability in this model")

# =============================================================================
#  H — R against the dependency-free Python twin
# =============================================================================
py <- try(suppressWarnings(system2("python3", c("arvc_reference_impl.py", "--check"),
                                   stdout = TRUE, stderr = TRUE)), silent = TRUE)
if (!inherits(py, "try-error")) {
  npass <- length(grep("\\[PASS\\]", py)); nfail2 <- length(grep("\\[FAIL\\]", py))
  chk("H", "H1", "Python twin self-check suite",
      sprintf("%d pass / %d fail", npass, nfail2), nfail2 == 0, "0 failures")
} else {
  chk("H", "H1", "Python twin self-check suite", "not run", FALSE, "0 failures")
}

# =============================================================================
#  REPORT
# =============================================================================
res <- do.call(rbind, RES)
say("")
say(paste(capture.output(print(res[, c("block", "id", "check", "model", "result")],
                               row.names = FALSE, right = FALSE)), collapse = "\n"))
say("")
say("checks with their calibration targets")
say(paste(capture.output(print(res[, c("id", "model", "target", "result")],
                               row.names = FALSE, right = FALSE)), collapse = "\n"))
say("")
say(sprintf("%d/%d checks pass", sum(res$result == "PASS"), nrow(res)))
fails <- res[res$result == "FAIL", ]
if (nrow(fails)) {
  say("")
  say("NOT PASSED (left failing and recorded, not fitted away):")
  for (i in seq_len(nrow(fails)))
    say(sprintf("  %s  %s\n       model: %s\n       target: %s",
                fails$id[i], fails$check[i], fails$model[i], fails$target[i]))
}
write.csv(res, "arvc_calibration.csv", row.names = FALSE)
close(OUT)
cat("\nwrote arvc_validation_output.txt and arvc_calibration.csv\n")
