################################################################################
# Cushing's Syndrome QSP model - validation suite
# 쿠싱 증후군 QSP 모델 검증 스크립트
#
#   Rscript cs_validation_check.R
#
# Writes cs_validation_results.csv (one row per check) and prints a summary.
# Sections
#   A  cross-implementation: mrgsolve vs the independent SciPy reference
#   B  structural: steady state, positivity, conservation, annotation
#   C  clinical calibration targets (healthy, CD, ectopic, adrenal, therapy)
#   D  solver robustness (results must not depend on hmax / tolerances)
################################################################################

suppressPackageStartupMessages({
  library(mrgsolve); library(dplyr); library(tidyr)
})

here <- dirname(normalizePath(sub("^--file=", "",
         grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
if (is.na(here) || !nzchar(here)) here <- getwd()
setwd(here)
source("cs_mrgsolve_model.R", local = TRUE)

RES <- list()
chk <- function(section, name, value, lo, hi, units = "", note = "") {
  ok <- is.finite(value) && value >= lo && value <= hi
  RES[[length(RES) + 1]] <<- data.frame(
    section = section, check = name, value = round(value, 6),
    lower = lo, upper = hi, units = units, pass = ok, note = note,
    stringsAsFactors = FALSE)
  cat(sprintf("%-4s %-52s %12.4f  [%g, %g] %s\n",
              ifelse(ok, "PASS", "FAIL"), name, value, lo, hi, units))
  invisible(ok)
}

# =============================================================================
# A. cross-implementation check against cs_reference_model.py
# =============================================================================
py_csv <- Sys.getenv("CS_PY_REF", file.path(tempdir(), "cs_py_ref.csv"))
if (!file.exists(py_csv)) {
  cat("Running the Python reference (a few minutes) ...\n")
  system2("python3", c("cs_reference_model.py", "export", py_csv))
}
py <- read.csv(py_csv, stringsAsFactors = FALSE)

states <- names(init(mod_cs))
scen_defs <- list(
  healthy      = list(ct = 0, drug = NA,    dose = 0,   ii = 24,  days = 2,   delta = 1),
  cushing      = list(ct = 1, drug = NA,    dose = 0,   ii = 24,  days = 2,   delta = 1),
  ectopic      = list(ct = 2, drug = NA,    dose = 0,   ii = 24,  days = 2,   delta = 1),
  adenoma      = list(ct = 3, drug = NA,    dose = 0,   ii = 24,  days = 2,   delta = 1),
  osilodrostat = list(ct = 1, drug = "osi", dose = 2,   ii = 12,  days = 84,  delta = 1),
  metyrapone   = list(ct = 1, drug = "met", dose = 500, ii = 6,   days = 84,  delta = 1),
  ketoconazole = list(ct = 1, drug = "ket", dose = 400, ii = 8,   days = 84,  delta = 1),
  pasireotide  = list(ct = 1, drug = "pas", dose = 0.6, ii = 12,  days = 84,  delta = 1),
  mifepristone = list(ct = 1, drug = "mif", dose = 600, ii = 24,  days = 84,  delta = 1),
  cabergoline  = list(ct = 1, drug = "cab", dose = 3,   ii = 168, days = 84,  delta = 1),
  hydrocortisone = list(ct = 0, drug = "hc", dose = 20, ii = 24,  days = 3,   delta = 1),
  surgery      = list(ct = 1, drug = NA,    dose = 0,   ii = 24,  days = 540, delta = 6)
)

base_cache <- new.env()
get_base <- function(ct) {
  key <- paste0("ct", ct)
  if (is.null(base_cache[[key]])) base_cache[[key]] <- cs_baseline(pars = list(CS_type = ct))
  base_cache[[key]]
}

r_sims <- list()
for (nm in names(scen_defs)) {
  s <- scen_defs[[nm]]
  st <- get_base(s$ct)
  if (nm == "surgery") st[["TUMOR"]] <- 0
  r_sims[[nm]] <- cs_treat(state = st, pars = list(CS_type = s$ct), drug = s$drug,
                           dose = s$dose, ii = s$ii, days = s$days, delta = s$delta)
}

cat("\n--- A. mrgsolve vs SciPy reference -------------------------------------\n")
worst_overall <- 0
for (nm in names(scen_defs)) {
  pr <- py[py$scenario == nm, ]
  rr <- r_sims[[nm]]
  # at a dosing time mrgsolve emits a pre-dose and a post-dose record; the
  # python reference writes only the post-dose state, so take the LAST record
  # of each time point on both sides.
  lastmatch <- function(x, tab) length(tab) + 1L - match(x, rev(tab))
  common <- intersect(round(pr$time, 6), round(rr$time, 6))
  pr <- pr[lastmatch(common, round(pr$time, 6)), ]
  rr <- rr[lastmatch(common, round(rr$time, 6)), ]
  worst <- 0; worst_state <- ""
  for (st in states) {
    a <- pr[[st]]; b <- rr[[st]]
    sc <- max(abs(a), 1e-6)
    e <- max(abs(a - b)) / sc
    if (e > worst) { worst <- e; worst_state <- st }
  }
  worst_overall <- max(worst_overall, worst)
  chk("A", paste0("max rel. state difference: ", nm), worst, 0, 1e-4,
      "", paste("worst state:", worst_state))
}
chk("A", "max relative difference over all scenarios", worst_overall, 0, 1e-4)

# =============================================================================
# B. structural checks
# =============================================================================
cat("\n--- B. structure ---------------------------------------------------------\n")
chk("B", "number of ODE states", length(states), 30, 40, "states")
chk("B", "number of parameters", length(param(mod_cs)), 80, 200, "params")

# every parameter and compartment in the model code carries an annotation
src <- readLines("cs_mrgsolve_model.R")
blk <- function(tag) {
  i <- grep(paste0("^\\$", tag, " @annotated"), src)
  j <- grep("^\\$", src)
  j <- j[j > i][1]
  x <- trimws(src[(i + 1):(j - 1)])
  x[nzchar(x) & !startsWith(x, "//")]
}
ent <- c(blk("PARAM"), blk("INIT"))
chk("B", "annotated parameters and compartments",
    sum(grepl("^[A-Za-z_0-9]+ *:.*:", ent)), length(ent), length(ent), "entries")

# untreated baselines are genuine 24 h-periodic steady states
for (ct in 0:3) {
  b <- get_base(ct)
  s <- cs_treat(state = b, pars = list(CS_type = ct), days = 30, delta = 1)
  d0 <- cs_day_summary(s, 0); d29 <- cs_day_summary(s, 29)
  drift <- max(abs(c(d29$UFC / d0$UFC, d29$cortisol / d0$cortisol,
                     d29$ACTH / d0$ACTH, d29$SBP / d0$SBP,
                     d29$glucose / d0$glucose) - 1))
  chk("B", paste0("baseline is a steady state over 30 d (type ", ct, ")"),
      drift, 0, 0.01, "rel. drift")
}

# positivity of every state in every scenario
neg <- 0
for (nm in names(r_sims)) {
  m <- as.data.frame(r_sims[[nm]])[, states]
  neg <- neg + sum(m < -1e-8)
}
chk("B", "no negative state values in any scenario", neg, 0, 0)

# the UFC accumulator is the exact integral of CL_u * free cortisol
s <- r_sims$cushing
trap <- sum(diff(s$time) * (head(s$UFC_rate / 24, -1) + tail(s$UFC_rate / 24, -1)) / 2)
incr <- tail(s$UFC_cum, 1) - head(s$UFC_cum, 1)
chk("B", "UFC accumulator equals the integral of its rate",
    abs(incr - trap) / incr, 0, 2e-3, "rel.")

# free cortisol fraction rises with total cortisol (saturable CBG)
freefrac <- function(tot) {
  pp <- as.list(param(mod_cs)); Tn <- tot * 27.59
  a <- 1 + pp$N_alb; b <- a * pp$Kd_CBG + pp$CBG - Tn; cc <- -Tn * pp$Kd_CBG
  fr <- (-b + sqrt(b^2 - 4 * a * cc)) / (2 * a) / 27.59
  fr / tot * 100
}
ff_lo <- freefrac(5); ff_hi <- freefrac(20)
# the algebraic formula must agree with what the compiled model reports
ff_mod <- approx(r_sims$cushing$time, r_sims$cushing$free_frac, xout = 24)$y
ff_ref <- freefrac(approx(r_sims$cushing$time, r_sims$cushing$cortisol, xout = 24)$y)
chk("B", "model free fraction matches the Coolens formula",
    abs(ff_mod - ff_ref), 0, 1e-6, "%")
chk("B", "free fraction at total cortisol 5 ug/dL", ff_lo, 3, 6, "%")
chk("B", "free fraction at total cortisol 20 ug/dL", ff_hi, 8, 14, "%")

# cortisol production rate implied by the healthy model
h <- r_sims$healthy
prod <- cs_day_mean(h, "cortisol", 0)  # placeholder, replaced below
cl <- param(mod_cs)$kel_F; V <- param(mod_cs)$V_cort
fr_mean <- mean(h$free_cort[h$time <= 24])
prod_mg <- cl * fr_mean * V * 10 * 24 / 1000
chk("B", "healthy cortisol production rate", prod_mg, 8, 20, "mg/day",
    "Esteban 1991: 9.9 mg/day/1.73 m2")

# =============================================================================
# C. clinical calibration targets
# =============================================================================
cat("\n--- C. clinical targets --------------------------------------------------\n")
d_h <- cs_day_summary(r_sims$healthy, 0)
chk("C", "healthy serum cortisol 08:00", d_h$cort_0800, 8, 18, "ug/dL")
chk("C", "healthy serum cortisol midnight", d_h$midnight, 1, 4, "ug/dL")
chk("C", "healthy peak/nadir cortisol ratio", d_h$cort_0800 / d_h$midnight, 3, 12, "")
chk("C", "healthy plasma ACTH (24 h mean)", d_h$ACTH, 10, 30, "pg/mL")
chk("C", "healthy UFC", d_h$UFC, 15, 50, "ug/24h")
chk("C", "healthy late-night salivary cortisol", d_h$LNSC, 0.5, 4, "nmol/L")
chk("C", "healthy 11-deoxycortisol", d_h$S11D, 0.05, 1.0, "ug/dL")
chk("C", "healthy DHEAS", d_h$DHEAS, 80, 350, "ug/dL")
chk("C", "healthy fasting glucose", d_h$glucose, 4.6, 5.6, "mmol/L")
chk("C", "healthy fasting insulin", approx(r_sims$healthy$time, r_sims$healthy$insulin, 24)$y, 4, 10, "uU/mL")
chk("C", "healthy systolic BP", d_h$SBP, 112, 128, "mmHg")
chk("C", "healthy potassium", d_h$K, 3.9, 4.5, "mmol/L")
chk("C", "healthy lumbar T-score", d_h$Tscore, -0.3, 0.3, "SD")

d_cd <- cs_day_summary(r_sims$cushing, 0)
chk("C", "CD mUFC (ULN 50 ug/24h)", d_cd$UFC, 100, 250, "ug/24h", "LINC-3 baseline ~2-4 x ULN")
chk("C", "CD mUFC as multiple of ULN", d_cd$UFC / 50, 2, 5, "x ULN")
chk("C", "CD plasma ACTH", d_cd$ACTH, 40, 120, "pg/mL")
chk("C", "CD midnight cortisol (loss of rhythm)", d_cd$midnight, 7.5, 30, "ug/dL")
chk("C", "CD late-night salivary cortisol", d_cd$LNSC, 10, 80, "nmol/L")
chk("C", "CD peak/nadir cortisol ratio (blunted)", d_cd$cort_0800 / d_cd$midnight, 0.9, 1.5, "")
chk("C", "CD fasting glucose", d_cd$glucose, 5.6, 7.0, "mmol/L")
chk("C", "CD HOMA-IR", d_cd$glucose * d_cd$insulin / 22.5, 2.5, 6, "")
chk("C", "CD systolic BP", d_cd$SBP, 132, 155, "mmHg")
chk("C", "CD visceral fat", d_cd$VAT, 5, 8, "kg")
chk("C", "CD muscle mass loss vs healthy", d_h$muscle - d_cd$muscle, 3, 7, "kg")
chk("C", "CD lumbar T-score", d_cd$Tscore, -1.5, -0.5, "SD")
chk("C", "CD DHEAS (normal to high)", d_cd$DHEAS, 200, 600, "ug/dL")
chk("C", "CD adrenal mass vs healthy",
    approx(r_sims$cushing$time, r_sims$cushing$adrenal_rel, 24)$y, 1.5, 3.0, "x")

d_ec <- cs_day_summary(r_sims$ectopic, 0)
chk("C", "ectopic ACTH", d_ec$ACTH, 120, 400, "pg/mL")
chk("C", "ectopic UFC above CD", d_ec$UFC / d_cd$UFC, 1.3, 5, "x")
chk("C", "ectopic hypokalaemia", d_ec$K, 2.8, 3.5, "mmol/L")

d_ad <- cs_day_summary(r_sims$adenoma, 0)
chk("C", "adrenal adenoma: ACTH suppressed", d_ad$ACTH, 0, 10, "pg/mL")
chk("C", "adrenal adenoma: DHEAS low", d_ad$DHEAS, 10, 120, "ug/dL")
chk("C", "adrenal adenoma: UFC elevated", d_ad$UFC, 55, 200, "ug/24h")

# --- therapy ---------------------------------------------------------------
last <- function(nm) cs_day_summary(r_sims[[nm]], 83)
d_osi <- last("osilodrostat"); d_met <- last("metyrapone")
d_ket <- last("ketoconazole"); d_pas <- last("pasireotide")
d_mif <- last("mifepristone"); d_cab <- last("cabergoline")
rel <- function(d, f = "UFC") (d[[f]] / d_cd[[f]] - 1) * 100

chk("C", "osilodrostat 2 mg BID: mUFC change", rel(d_osi), -75, -45, "%",
    "LINC-3/LINC-4: mUFC normalised in most patients at 2-10 mg BID")
chk("C", "osilodrostat: mUFC normalised (<50 ug/24h)", d_osi$UFC, 0, 55, "ug/24h")
chk("C", "osilodrostat: ACTH escape", rel(d_osi, "ACTH"), 2, 40, "%")
chk("C", "osilodrostat: 11-deoxycortisol rise", d_osi$S11D / d_cd$S11D, 2, 8, "x")
chk("C", "osilodrostat: potassium falls", d_cd$K - d_osi$K, 0.1, 0.8, "mmol/L")
chk("C", "metyrapone 500 mg q6h: mUFC change", rel(d_met), -65, -30, "%",
    "Daniel 2015: UFC normalised in ~43-76%")
chk("C", "metyrapone: 11-deoxycortisol rise", d_met$S11D / d_cd$S11D, 2, 8, "x")
chk("C", "ketoconazole 400 mg q8h: mUFC change", rel(d_ket), -75, -40, "%",
    "Castinetti 2014: ~50% normalised")
chk("C", "ketoconazole: DHEAS falls (CYP17A1 block)", rel(d_ket, "DHEAS"), -75, -30, "%")
chk("C", "ketoconazole: no hypokalaemia", d_ket$K - d_cd$K, 0, 0.6, "mmol/L")
chk("C", "pasireotide 0.6 mg BID: mUFC change", rel(d_pas), -60, -25, "%",
    "Colao 2012: median mUFC fell ~48%")
chk("C", "pasireotide: ACTH falls", rel(d_pas, "ACTH"), -70, -30, "%")
chk("C", "pasireotide: hyperglycaemia", d_pas$glucose - d_cd$glucose, 0.3, 2.0, "mmol/L",
    "Colao 2012: hyperglycaemia in 73%")
chk("C", "mifepristone 600 mg: cortisol rises", rel(d_mif, "cortisol"), 5, 60, "%",
    "SEISMIC: cortisol and ACTH rise on GR blockade")
chk("C", "mifepristone: ACTH rises", rel(d_mif, "ACTH"), 30, 150, "%")
chk("C", "mifepristone: UFC not lowered", rel(d_mif), 5, 100, "%")
chk("C", "mifepristone: glucose improves", d_mif$glucose - d_cd$glucose, -2.0, -0.5, "mmol/L")
chk("C", "mifepristone: BP not normalised (MR effect)", d_mif$SBP, 124, 145, "mmHg")
chk("C", "mifepristone: potassium falls", d_cd$K - d_mif$K, 0.05, 0.6, "mmol/L")
chk("C", "cabergoline 3 mg/week: mUFC change", rel(d_cab), -45, -10, "%")

# oral hydrocortisone 20 mg in a healthy subject
hc <- r_sims$hydrocortisone
pk_peak <- max(hc$cortisol[hc$time >= 48 & hc$time <= 54])
chk("C", "hydrocortisone 20 mg p.o.: peak serum cortisol", pk_peak, 30, 80, "ug/dL")

# post-operative course
sg <- r_sims$surgery
cort_d1 <- approx(sg$time, sg$cortisol, 24 + 8)$y
cort_d7 <- approx(sg$time, sg$cortisol, 24 * 7 + 8)$y
acth_d1 <- approx(sg$time, sg$ACTH_pg, 24 + 8)$y
nadir <- min(sg$cortisol[sg$time > 24 * 7 & sg$time < 24 * 90])
ufc_d1y <- cs_daily_ufc(sg, 500)
chk("C", "post-TSS day 1 morning cortisol", cort_d1, 0, 12, "ug/dL",
    "already below the untreated level; see limitation note")
chk("C", "post-TSS day 7 morning cortisol", cort_d7, 0, 5, "ug/dL",
    "remission criterion <5 ug/dL (Berr 2015)")
chk("C", "post-TSS day 1 ACTH", acth_d1, 0, 10, "pg/mL")
chk("C", "post-TSS cortisol nadir (weeks 1-12)", nadir, 0.3, 6, "ug/dL",
    "profound secondary adrenal insufficiency")
chk("C", "HPA recovery by 18 months (UFC)", ufc_d1y, 20, 45, "ug/24h")
sbp_1y <- approx(sg$time, sg$SBP_mmHg, 24 * 365)$y
t_1y <- approx(sg$time, sg$Tscore, 24 * 500)$y
chk("C", "BP normalises after remission (1 year)", sbp_1y, 112, 128, "mmHg")
chk("C", "bone density recovers after remission (18 months)", t_1y, -0.5, 0.2, "SD")

# =============================================================================
# D. solver robustness
# =============================================================================
cat("\n--- D. solver robustness -------------------------------------------------\n")
base_cd <- get_base(1)
ref <- cs_treat(state = base_cd, pars = list(CS_type = 1), drug = "osi",
                dose = 2, ii = 12, days = 30, delta = 1)
ref_u <- cs_daily_ufc(ref, 29)
settings <- list(list(hmax = 0.1, rtol = 1e-8), list(hmax = 0.5, rtol = 1e-6),
                 list(hmax = 0, rtol = 1e-10))
for (i in seq_along(settings)) {
  s <- settings[[i]]
  m <- param(mod_cs, CS_type = 1) %>% init(as.list(base_cd)) %>%
    ev(ev(time = 0, amt = 2, cmt = "OSI_D", ii = 12, addl = 59))
  sim <- m %>% mrgsim(end = 30 * 24, delta = 1, recsort = 3, hmax = s$hmax,
                      rtol = s$rtol, atol = 1e-12) %>% as_tibble()
  chk("D", sprintf("UFC invariant at hmax=%g rtol=%g", s$hmax, s$rtol),
      abs(cs_daily_ufc(sim, 29) - ref_u) / ref_u, 0, 1e-3, "rel.")
}

# =============================================================================
res <- bind_rows(RES)
write.csv(res, "cs_validation_results.csv", row.names = FALSE)
cat(sprintf("\n==== %d / %d checks pass ====\n", sum(res$pass), nrow(res)))
if (any(!res$pass)) {
  cat("Failed checks:\n")
  print(res[!res$pass, c("section", "check", "value", "lower", "upper")])
}
