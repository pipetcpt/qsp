## ===========================================================================
##  dRTA QSP model — validation / calibration harness for the R model (v1.1)
##  Rscript drta_validate.R            (from this directory; ~3 min)
##  Rscript drta_validate.R --vp       (adds the B21CS virtual trial; ~15 min)
##
##  Written during the 2026-12-17 validation.  v1 had never been run in R:
##  every number in its README came from the Python RK4 harness.  This script
##  computes each calibration anchor from the mrgsolve model itself and prints
##  an observed-vs-model table with a PASS / MISS verdict.
## ===========================================================================
suppressMessages(library(mrgsolve))
args <- commandArgs(TRUE)
mod <- mread_cache("drta_mrgsolve_model.R", quiet = TRUE)
E <- mod@envir

## ad-hoc scenario runner on top of the file's own sim_scenario()
run <- function(subj, lesion = "none", reg = list(kind = "none"), days = 60,
                par = NULL, init = NULL, acid = NULL, delta = 0.25) {
  E$SCENARIOS$.tmp <- list(subj = subj, lesion = lesion, reg = reg,
                           days = days, par = par, init = init, acid = acid)
  as.data.frame(E$sim_scenario(mod, ".tmp", delta = delta))
}
last <- function(d, h = 24) d[d$time >= max(d$time) - h, ]

TAB <- data.frame()
add <- function(area, what, obs, model, ok, src) {
  TAB <<- rbind(TAB, data.frame(area = area, check = what, observed = obs,
                                model = model, verdict = if (ok) "PASS" else "MISS",
                                source = src))
}
between <- function(x, a, b) x >= a && x <= b
f2 <- function(x, d = 2) formatC(x, format = "f", digits = d)

## ---- 1. healthy reference subjects -------------------------------------
for (s in c("adult", "child", "infant")) {
  L <- last(run(s, days = 90))
  if (s == "adult") {
    add("Healthy", "adult plasma HCO3 / pH / pCO2", "24-26 / 7.38-7.42 / 38-42",
        paste(f2(mean(L$HCO3_e), 1), f2(mean(L$pH_blood), 3), f2(mean(L$PaCO2), 1), sep = " / "),
        between(mean(L$HCO3_e), 24, 26) && between(mean(L$pH_blood), 7.38, 7.42),
        "textbook")
    add("Healthy", "adult net acid excretion (mEq/day)", "43-60 (Western diet)",
        f2(mean(L$NAE_day), 0), between(mean(L$NAE_day), 43, 70), "PMID 30745301")
  }
  add("Healthy", paste(s, "free-voiding urine pH"), "5.5-6.5",
      f2(mean(L$urine_pH)), between(mean(L$urine_pH), 5.5, 6.5), "textbook")
}

## ---- 2. drug-free steady state over 6 years ----------------------------
for (s in c("child", "adult", "infant")) {
  d <- run(s, days = 365 * 6, delta = 24); z <- tail(d, 1)
  add("Steady state", paste("healthy", s, "6 y: BMDz / NC / eGFR change"),
      "0 / 0 / 0",
      paste(f2(z$BMDz), f2(z$NC), f2(z$eGFR - d$eGFR[1], 1), sep = " / "),
      abs(z$BMDz) < 0.1 && z$NC < 0.05 && abs(z$eGFR - d$eGFR[1]) < 1,
      "structural requirement")
}

## ---- 3. untreated phenotypes -------------------------------------------
L <- last(run("child", "complete", days = 120))
add("Untreated", "complete dRTA child: plasma HCO3", "< 20 (typically 12-18)",
    f2(mean(L$HCO3_e), 1), mean(L$HCO3_e) < 20, "PMID 37016093")
add("Untreated", "complete dRTA child: plasma K+", "2.5-3.5",
    f2(mean(L$K_pl)), between(mean(L$K_pl), 2.5, 3.5), "PMID 30139458")
add("Untreated", "complete dRTA child: plasma Cl-", "108-115",
    f2(mean(L$Cl_pl), 1), between(mean(L$Cl_pl), 108, 115), "PMID 37016093")
add("Untreated", "complete dRTA child: urine pH", "> 5.5",
    f2(mean(L$urine_pH)), mean(L$urine_pH) > 5.5, "PMID 2081516")
add("Untreated", "complete dRTA child: urine Ca (mg/kg/day)", "> 4",
    f2(mean(L$UCa_mgkg), 1), mean(L$UCa_mgkg) > 4, "PMID 37016093")
add("Untreated", "complete dRTA child: urine citrate (mmol/day)", "< 1.7",
    f2(mean(L$UCit_day)), mean(L$UCit_day) < 1.7, "PMID 37016093")
add("Untreated", "complete dRTA: FE HCO3 (%)", "< 3 (distal) vs > 15 (proximal)",
    f2(mean(L$FE_HCO3)), mean(L$FE_HCO3) < 3, "PMID 2081516")
L <- last(run("infant", "severe", days = 240))
add("Untreated", "severe infant: plasma K+ bounded (no clamp)", "2-3.5",
    f2(mean(L$K_pl)), between(mean(L$K_pl), 2, 3.5), "structural requirement")
d <- run("child", "complete", days = 365 * 3, delta = 24); z <- tail(d, 1)
add("Untreated", "complete child, 3 y: BMD z / height z", "about -1 / -1 to -2 at diagnosis",
    paste(f2(z$BMDz), f2(z$Hz), sep = " / "), z$BMDz > -3 && z$BMDz < -0.3 && z$Hz < -0.5,
    "PMID 11231364, 35543873")

## ---- 4. NH4Cl loading test (true nadir over the 48 h after the load) ----
for (les in c("none", "incomplete", "gradonly", "rateonly", "complete")) {
  d <- run("adult", les, days = 62, acid = c(60 * 24 + 8, 1.87))
  pre <- mean(d$HCO3_e[d$time >= 59 * 24 & d$time < 60 * 24])
  nad <- min(d$urine_pH[d$time >= 60 * 24])
  ok <- if (les == "none") nad < 5.45 else nad > 5.5
  add("NH4Cl test", sprintf("%s (pre-load HCO3 %.1f): urine pH nadir", les, pre),
      if (les == "none") "< 5.45" else "> 5.5", f2(nad), ok, "PMID 34973150, 2081516")
}

## ---- 5. Lemann slope ---------------------------------------------------
LM <- t(sapply(c(0.7, 1.0, 1.3, 1.6, 2.0), function(x) {
  L <- last(run("adult", days = 60, par = list(DIET = x)))
  c(NAE = mean(L$NAE_day), UCa = mean(L$UCa_day))
}))
sl <- coef(lm(UCa ~ NAE, data = as.data.frame(LM)))[2]
add("Calcium", "dUCa/dNAE, healthy adult dietary acid titration (mmol/mEq)",
    "0.035", f2(sl, 4), abs(sl - 0.035) < 0.007,
    "PMID 9873210 (NOTE: kUCa_NEAP = 0.035 is an INPUT, so this is a consistency check, not a validation)")
L <- last(run("adult", days = 60, par = list(DIET = 4.0)))
add("Healthy", "maximal NAE under acid load (mEq/day)", "300-450",
    f2(mean(L$NAE_day), 0), mean(L$NAE_day) >= 300, "textbook")

## ---- 6. Guittet 2020 healthy-volunteer urine pH ------------------------
L <- last(run("adult", reg = list(kind = "ADV", mEq_kg_day = 2.88, times = c(8, 20)), days = 20))
add("ADV7103 PK/PD", "healthy adult 1.44 mEq/kg BID: fraction of 24 h with urine pH > 7",
    "1.00", f2(mean(L$urine_pH > 7)), mean(L$urine_pH > 7) > 0.95, "PMID 32811843")
L <- last(run("adult", days = 20))
add("ADV7103 PK/PD", "healthy adult placebo: fraction of 24 h with urine pH < 6",
    "'most of the time' (> 0.5)", f2(mean(L$urine_pH < 6)), mean(L$urine_pH < 6) > 0.5,
    "PMID 32811843")

## ---- 7. B22CS 6-year follow-up -----------------------------------------
d <- as.data.frame(E$sim_scenario(mod, "S22_B22CS_6year", delta = 24)); z <- tail(d, 1)
add("B22CS", "lumbar BMD z-score, baseline -> 6 y", "-1.1 -> -0.8",
    paste(f2(d$BMDz[1]), "->", f2(z$BMDz)), abs(z$BMDz + 0.8) < 0.15, "PMID 40804680")
add("B22CS", "height z-score, baseline -> 6 y", "-0.6 -> -0.3",
    paste(f2(d$Hz[1]), "->", f2(z$Hz)), abs(z$Hz + 0.3) < 0.15, "PMID 40804680")
add("B22CS", "eGFR change over 6 y (mL/min/1.73 m2)", "105 -> 104 (NS)",
    paste(f2(d$eGFR[1], 0), "->", f2(z$eGFR, 0)), abs(z$eGFR - d$eGFR[1]) < 10, "PMID 40804680")
add("B22CS", "plasma HCO3 at end of follow-up", "22.6 +/- 2.5",
    f2(mean(tail(d$HCO3_e, 2)), 1), abs(mean(tail(d$HCO3_e, 2)) - 22.6) < 2.5, "PMID 40804680")

## ---- 8. alkali requirement --------------------------------------------
req <- function(subj) {
  lo <- 0; hi <- 4
  for (k in 1:8) {
    mid <- (lo + hi) / 2
    L <- last(run(subj, "complete", reg = list(kind = "ADV", mEq_kg_day = mid, times = c(8, 20)), days = 60))
    if (mean(L$HCO3_e) >= 22) hi <- mid else lo <- mid
  }
  hi
}
rc <- req("child"); ra <- req("adult")
add("Alkali dose", "complete dRTA child: dose for mean HCO3 >= 22 (mEq/kg/day)", "1-3 (children 2-4 in some series)",
    f2(rc), between(rc, 1, 3), "PMID 38967973")
add("Alkali dose", "complete dRTA adult: dose for mean HCO3 >= 22 (mEq/kg/day)", "~1",
    f2(ra), between(ra, 0.5, 1.5), "PMID 38967973")

## ---- 9. B21CS virtual trial (optional, slow) ---------------------------
if ("--vp" %in% args) {
  res <- E$run_B21CS(mod, n = 40)
  add("B21CS", "responder rate SoC (fitted via TIT_SHIFT/TIT_CV)", "43 %",
      paste0(f2(res$responder_soc, 0), " %"), abs(res$responder_soc - 43) < 10, "PMID 32712761")
  add("B21CS", "responder rate ADV7103 (prediction)", "90 %",
      paste0(f2(res$responder_adv, 0), " %"), abs(res$responder_adv - 90) < 10, "PMID 32712761")
  nr <- !res$soc$responder
  add("B21CS", "Ca/citrate < 0.33 on ADV among SoC non-responders", "56 %",
      paste0(f2(100 * mean(res$adv$CaCit[nr] < 0.33), 0), " %"),
      abs(100 * mean(res$adv$CaCit[nr] < 0.33) - 56) < 15, "PMID 32712761")
}

for (i in seq_len(nrow(TAB)))
  cat(sprintf("%-4s | %-13s | %-66s | %-30s | %-18s | %s\n", TAB$verdict[i], TAB$area[i],
              TAB$check[i], TAB$observed[i], TAB$model[i], TAB$source[i]))
cat(sprintf("\n%d / %d checks PASS\n", sum(TAB$verdict == "PASS"), nrow(TAB)))
