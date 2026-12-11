## ============================================================================
##  Ankylosing Spondylitis QSP v2 - validation suite
##  Run from the ankylosing-spondylitis/ directory:   Rscript as_validation.R
##  Writes as_calibration.csv and as_validation_output.txt.
##
##  Every clinical target is a published value (PMIDs in as_references.md).
##  "fitted" = used to set parameters; "held out" = not used for fitting.
##  [structure] checks test the mathematics, not the clinical calibration.
## ============================================================================
source("as_sim.R")
suppressPackageStartupMessages(library(tidyr))

.R <- new.env(); .R$rows <- list()
chk <- function(id, what, target, value, ok, source, unit = "", role = "") {
  .R$rows[[length(.R$rows) + 1]] <- data.frame(
    id = id, check = what, target = target,
    value = if (is.numeric(value)) format(signif(value, 4)) else as.character(value),
    unit = unit, verdict = if (isTRUE(ok)) "PASS" else "FAIL", role = role,
    source = source, stringsAsFactors = FALSE)
  invisible(NULL)
}
inr <- function(x, lo, hi) is.finite(x) && x >= lo && x <= hi

AS_validate <- function(N = 800, NS = 300) {
  mod <- as_load_model()
  t0 <- Sys.time()

  ## ======================================================= 1. structure ======
  for (nm in c("typical (D = 1)", "mild (D = 0.5)", "severe (D = 2.5)")) {
    D <- c("typical (D = 1)" = 1, "mild (D = 0.5)" = 0.5, "severe (D = 2.5)" = 2.5)[nm]
    o <- mod %>% param(D = D, PMAX = 0) %>% mrgsim_df(end = 3650, delta = 365)
    v <- setdiff(names(o), c("ID", "time", "MSASSS"))
    d <- max(sapply(o[, v], function(x) max(abs(x - x[1]))))
    chk("S1", paste0("untreated steady state stationary over 10 y - ", nm), "< 1e-8",
        d, d < 1e-8, "[structure]", "max |drift|")
  }
  o <- mod %>% param(PMAX = 0) %>% mrgsim_df(end = 3650, delta = 365)
  r <- (o$MSASSS[11] - o$MSASSS[1]) / 10
  chk("S2", "mSASSS is the only drifting state; rate = MSR at D = PROG = 1", "1.00",
      r, abs(r - 1) < 1e-6, "[structure]", "units/yr")
  o <- mod %>% param(D = 0) %>% mrgsim_df(end = 365, delta = 30)
  chk("S3", "healthy (D = 0): no lesion, CRP = CRPH, BMD = 1, no new bone",
      "ENT 0, CRP 1, BMD 1, dmSASSS 0",
      sprintf("%.3g / %.3g / %.3g / %.3g", max(o$ENT), max(o$CRP), min(o$BMD),
              max(o$MSASSS) - min(o$MSASSS)),
      max(o$ENT) < 1e-12 && abs(max(o$CRP) - 1) < 1e-9 && abs(min(o$BMD) - 1) < 1e-9 &&
        max(o$MSASSS) - min(o$MSASSS) < 1e-12, "[structure]")
  e <- c(as_regimen("ADA", 400), as_regimen("SEC", 400), as_regimen("UPA", 400),
         as_regimen("NAP", 400), as_regimen("RZB", 400))
  o <- mod %>% mrgsim_df(events = e, end = 400, delta = 1)
  chk("S4", "all drugs together for 400 d: finite, non-negative", "finite, >= 0",
      ifelse(all(is.finite(as.matrix(o))) && min(o[, c("ENT", "IL17", "TNF", "CRP")]) >= 0,
             "ok", "bad"),
      all(is.finite(as.matrix(o))) && min(o[, c("ENT", "IL17", "TNF", "CRP")]) >= 0,
      "[structure]")
  o <- as_typical(mod, "PBO", 30)
  chk("S5", "placebo arm: inflammation untouched, symptoms improve only by PMAX",
      "ENT ratio 1, BASDAI ratio 1-PMAX",
      sprintf("%.4f / %.3f", tail(o$ENT, 1) / o$ENT[1], tail(o$BASDAI, 1) / o$BASDAI[1]),
      abs(tail(o$ENT, 1) / o$ENT[1] - 1) < 1e-9 &&
        abs(tail(o$BASDAI, 1) / o$BASDAI[1] - (1 - 0.17 * (1 - exp(-0.12 * 30)))) < 1e-3,
      "[structure]")

  ## ================================================================ 2. PK ====
  ss <- function(arm, from, to, var, f = max) {
    o <- as_typical(mod, arm, to, delta = 1 / 48); f(o[o$time >= from, var])
  }
  pkhl <- function(cmt, amt, var, t1, t2) {
    o <- mod %>% mrgsim_df(events = ev(amt = amt, cmt = cmt), end = t2, delta = 1 / 48)
    c1 <- o[[var]][which.min(abs(o$time - t1))]; c2 <- o[[var]][which.min(abs(o$time - t2))]
    (t2 - t1) * log(2) / log(c1 / c2)
  }
  x <- ss("ADA", 154, 168, "C_ADA", min)
  chk("PK1", "adalimumab 40 mg q2w steady-state trough", "4-9", x, inr(x, 4, 9),
      "label (~5 ug/mL) / Ternant 2015 PMID 25223394", "ug/mL", "fitted")
  x <- pkhl("ADA_SC", 40, "C_ADA", 40, 80)
  chk("PK2", "adalimumab terminal half-life", "10-23", x, inr(x, 10, 23),
      "label 14 d / Ternant 2015 (23 d)", "d", "fitted")
  x1 <- ss("ETA", 77, 84, "C_ETA", max); x2 <- ss("ETA", 77, 84, "C_ETA", min)
  chk("PK3", "etanercept 50 mg qw steady-state Cmax / Cmin", "1.5-3.2 / 0.8-2.2",
      sprintf("%.2f / %.2f", x1, x2), inr(x1, 1.5, 3.2) && inr(x2, 0.8, 2.2),
      "label; Zhou 2004 PMID 15176649 (AS trough 2.0 on 25 mg biw)", "ug/mL", "fitted")
  x <- ss("SEC", 336, 364, "C_SEC", min)
  chk("PK4", "secukinumab 150 mg q4w steady-state trough", "12-25", x, inr(x, 12, 25),
      "Bruin 2017 PMID 28273356 / label", "ug/mL", "fitted")
  x <- pkhl("SEC_SC", 150, "C_SEC", 60, 120)
  chk("PK5", "secukinumab terminal half-life", "22-32", x, inr(x, 22, 32),
      "label ~27 d / Bruin 2017", "d", "fitted")
  x <- pkhl("TOF_G", 5, "C_TOF", 0.25, 0.5) * 24
  xm <- ss("TOF", 13, 14, "C_TOF", max)
  chk("PK6", "tofacitinib t1/2 and 5 mg bid Cmax", "2.5-4 h / 30-55",
      sprintf("%.2f h / %.1f", x, xm), inr(x, 2.5, 4) && inr(xm, 30, 55),
      "Dowty 2014 PMID 24464803 / label", "h / ng/mL", "fitted")
  o <- as_typical(mod, "UPA", 14, delta = 1 / 96); o <- o[o$time >= 13 & o$time <= 14, ]
  x <- sum(diff(o$time) * head(o$C_UPA, -1)) * 24
  chk("PK7", "upadacitinib 15 mg qd steady-state AUC0-24", "230-400", x, inr(x, 230, 400),
      "Klünder 2019 PMID 30945116 (CL/F 40-54 L/h)", "ng*h/mL", "fitted")
  x <- ss("NAP", 13, 14, "C_NAP", mean)
  chk("PK8", "naproxen 500 mg bid average steady-state concentration", "50-90", x,
      inr(x, 50, 90), "label", "ug/mL", "fitted")
  o <- mod %>% param(IL6RB = 1) %>% mrgsim_df(end = 5, delta = 1 / 24)
  ex <- o$CRP - 1; x <- 24 * log(2) / log(ex[o$time == 1] / ex[o$time == 2])
  chk("PK9", "CRP half-life after complete IL-6 signal block", "15-23", x, inr(x, 15, 23),
      "Vigushin 1993 PMID 8473487 (19 h)", "h", "fitted")

  ## ============================================== 3. virtual trials =========
  vp <- as_vpop(N, seed = 1)
  chk("VP1", "virtual trial population: mean baseline BASDAI", "6.0-6.8",
      mean(vp$SYM0), inr(mean(vp$SYM0), 6.0, 6.8),
      "ATLAS / MEASURE / SELECT-AXIS 1 baselines", "", "fitted")
  arms <- list(PBO12 = c("PBO", 12), ADA12 = c("ADA", 12), ETA12 = c("ETA", 12),
               PBO16 = c("PBO", 16), SEC16 = c("SEC", 16), TOF16 = c("TOF", 16),
               ADA16 = c("ADA", 16), PBO14 = c("PBO", 14), UPA14 = c("UPA", 14),
               RZB12 = c("RZB", 12), NAP6 = c("NAP", 6), PBO6 = c("PBO", 6),
               IL6R12 = c("IL6R", 12))
  R <- lapply(arms, function(a) as_rates(as_trial(mod, a[1], vp, as.numeric(a[2]))))
  g <- function(k, v) 100 * R[[k]][[v]]
  band <- function(id, what, k, v, obs, tol, src, role)
    chk(id, what, sprintf("%.1f +/- %d", obs, tol), g(k, v), abs(g(k, v) - obs) <= tol,
        src, "%", role)
  band("E1", "placebo ASAS20, week 12", "PBO12", "ASAS20", 24.5, 8,
       "ATLAS 20.6 % / Davis 28 % / MEASURE 28-29 %", "fitted")
  band("E2", "adalimumab ASAS20, week 12", "ADA12", "ASAS20", 58.2, 10,
       "ATLAS PMID 16802350", "fitted")
  band("E3", "adalimumab BASDAI50, week 12", "ADA12", "BASDAI50", 45.2, 10,
       "ATLAS PMID 16802350", "fitted")
  band("E4", "placebo BASDAI50, week 12", "PBO12", "BASDAI50", 15.9, 8,
       "ATLAS PMID 16802350", "fitted")
  band("E5", "etanercept ASAS20, week 12", "ETA12", "ASAS20", 59, 10,
       "Davis 2003 PMID 14613288", "held out")
  band("E6", "secukinumab 150 mg ASAS20, week 16", "SEC16", "ASAS20", 61, 10,
       "MEASURE 2 PMID 26699169", "fitted")
  band("E7", "placebo ASAS20, week 16", "PBO16", "ASAS20", 28.5, 8,
       "MEASURE 1/2 PMID 26699169; tofacitinib 29.4 %", "fitted")
  band("E8", "adalimumab ASAS40, week 16", "ADA16", "ASAS40", 36, 10,
       "COAST-V active reference arm PMID 30360964", "held out")
  band("E9", "placebo ASAS40, week 16", "PBO16", "ASAS40", 15, 8,
       "COAST-V 18 % / tofacitinib 12.5 %", "held out")
  band("E10", "tofacitinib 5 mg bid ASAS20, week 16", "TOF16", "ASAS20", 56.4, 10,
       "Deodhar 2021 PMID 33906853", "held out")
  band("E11", "tofacitinib 5 mg bid ASAS40, week 16", "TOF16", "ASAS40", 40.6, 10,
       "Deodhar 2021 PMID 33906853", "held out")
  band("E12", "upadacitinib 15 mg ASAS40, week 14", "UPA14", "ASAS40", 52, 10,
       "SELECT-AXIS 1 PMID 31732180", "held out")
  d <- g("UPA14", "ASAS40") - g("PBO14", "ASAS40")
  chk("E13", "upadacitinib - placebo ASAS40, week 14", "26 (13-40)", d, inr(d, 13, 40),
      "SELECT-AXIS 1 PMID 31732180", "% points", "held out")
  d <- g("RZB12", "ASAS40") - g("PBO12", "ASAS40")
  chk("E14", "risankizumab 180 mg - placebo ASAS40, week 12 (IL-23 blockade fails)",
      "-2.5 (-21.8 to 17.0)", d, inr(d, -10, 10), "Baeten 2018 PMID 29945918",
      "% points", "held out")
  d <- g("IL6R12", "ASAS20") - g("PBO12", "ASAS20"); cr <- R$IL6R12$CRP_ratio
  chk("E15", "IL-6R blockade: CRP falls but ASAS20 gain small", "dASAS20 9.8 (n.s.); CRP ratio < 0.4",
      sprintf("%.1f / %.2f", d, cr), d < 15 && cr < 0.4,
      "BUILDER-1 PMID 23765873; ALIGN PMID 24550171", "% points / ratio", "held out")
  d <- g("NAP6", "ASAS20") - g("PBO6", "ASAS20")
  chk("E16", "NSAID - placebo ASAS20, 6 weeks", "25 (49 vs 24)", d, inr(d, 13, 37),
      "Anderson 2001 PMID 11508441 (pooled NSAID trials)", "% points", "held out")
  x <- R$ADA12$CRP_ratio
  chk("E17", "adalimumab median CRP ratio to baseline, week 12", "0.25-0.6", x,
      inr(x, 0.25, 0.6), "ATLAS PMID 16802350; Ternant 2015 PMID 25223394", "ratio",
      "held out")
  x <- 100 * R$ADA12$ASDAS_CII
  chk("E18", "adalimumab ASDAS clinically important improvement (>= 1.1), week 12",
      "40-70", x, inr(x, 40, 70), "Machado 2011 PMID 21068095 (definition)", "%",
      "held out")

  ## ============================================ 4. structure (mSASSS) ======
  vs <- as_vpop(NS, seed = 2)
  S <- bind_rows(lapply(c("PBO", "ADA", "SEC", "NAP"), function(a)
    as_structure(mod, a, vs, 8)))
  m <- S %>% group_by(arm, year) %>% summarise(dMS = mean(dMS), BMD = mean(BMD),
                                                .groups = "drop")
  at <- function(a, y, v = "dMS") m[[v]][m$arm == a & m$year == y]
  x <- at("PBO", 2)
  chk("M1", "untreated mean mSASSS change over 2 years", "1.3-2.6", x, inr(x, 1.3, 2.6),
      "OASIS 2.0/2 y PMID 23956249; Baraliakos 2009 1.3/y PMID 19332632", "units",
      "fitted")
  x <- at("ADA", 2) / at("PBO", 2)
  chk("M2", "TNFi / untreated mSASSS ratio, first 2 years (no early effect)", "0.8-1.15",
      x, inr(x, 0.8, 1.15), "Haroon 2013 PMID 23818109 (effect only > 3.9 y)", "ratio",
      "held out")
  x <- (at("ADA", 8) - at("ADA", 4)) / (at("PBO", 8) - at("PBO", 4))
  chk("M3", "TNFi / untreated mSASSS rate ratio, years 4-8", "0.4-0.7", x, inr(x, 0.4, 0.7),
      "Haroon 2013 PMID 23818109 (OR 0.52)", "ratio", "fitted")
  x <- at("SEC", 2) / at("NAP", 2)
  chk("M4", "secukinumab / NSAID 2-year mSASSS ratio", "0.62 (n.s.; 0.4-1.4)", x,
      inr(x, 0.4, 1.4), "Braun 2019 PMID 31174584 (0.55 vs 0.89, p = 0.19)", "ratio",
      "held out")
  x <- at("NAP", 2) / at("PBO", 2)
  chk("M5", "continuous NSAID / untreated 2-year mSASSS ratio (contested)",
      "0.27 (Wanders) to ~1 (ENRADAS)", x, inr(x, 0.27, 1.0),
      "Wanders 2005 PMID 15934081; Braun 2019 PMID 31174584", "ratio", "held out")
  u <- S %>% filter(arm == "PBO", year == 2) %>% left_join(
    as_trial(mod, "PBO", vs, week = 1) %>% select(ID, ASDAS0), by = "ID")
  sl <- unname(coef(lm(dMS ~ ASDAS0, data = u))[2])
  chk("M6", "untreated 2-year mSASSS per baseline ASDAS unit", "0.72 (0.3-1.2)", sl,
      inr(sl, 0.3, 1.2), "Ramiro 2014 PMID 24812292", "units/ASDAS", "held out")
  x <- 100 * (at("ADA", 2, "BMD") / at("ADA", 0, "BMD") - 1)
  chk("M7", "lumbar BMD change on TNFi over 2 years", "+1 to +6 (assumption)", x,
      inr(x, 1, 6), "[assumption] direction from TNFi cohort studies", "%", "assumption")

  tab <- bind_rows(.R$rows)
  attr(tab, "runtime") <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  attr(tab, "rates") <- bind_rows(R, .id = "key")
  attr(tab, "struct") <- m
  tab
}

if (sys.nframe() == 0) {
  tab <- AS_validate()
  write.csv(tab, "as_calibration.csv", row.names = FALSE)
  sink("as_validation_output.txt")
  cat("Ankylosing Spondylitis QSP v2 - validation output\n")
  cat("Run:", format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"),
      "| mrgsolve", as.character(packageVersion("mrgsolve")), "|", R.version.string, "\n\n")
  options(width = 220)
  print(tab[, c("id", "check", "target", "value", "unit", "verdict", "role")], row.names = FALSE)
  cat(sprintf("\n%d/%d checks pass\n\n", sum(tab$verdict == "PASS"), nrow(tab)))
  cat("Virtual-trial rates (N = 800):\n")
  print(as.data.frame(attr(tab, "rates")), digits = 3, row.names = FALSE)
  cat("\nMean mSASSS change and lumbar BMD (N = 300, 8 years):\n")
  print(as.data.frame(attr(tab, "struct")), digits = 3, row.names = FALSE)
  sink()
  cat(readLines("as_validation_output.txt"), sep = "\n")
}
