## =============================================================================
##  hypo_validate.R -- validation harness for the chronic hypothyroidism QSP model
##
##      Rscript hypo_validate.R
##
##  Everything here runs the mrgsolve model in hypo_mrgsolve_model.R.
##  Sections
##    1  build, structure, steady state, mass balance, init() honoured
##    2  FITTED anchors (each fitted parameter must reproduce its own anchor)
##    3  HELD-OUT checks (no parameter was tuned to these)
##  Writes hypo_validation_anchors.csv and prints a summary.
## =============================================================================
suppressMessages({library(mrgsolve); library(dplyr)})
options(width = 130)

mod <- mread("hypo_mrgsolve_model.R")
e   <- mod@envir
ANCH <- list()
anchor <- function(id, what, observed, model, ok, kind, source) {
  ANCH[[length(ANCH) + 1]] <<- data.frame(id = id, quantity = what, observed = observed,
                                         model = model, hit = ok, kind = kind, source = source)
  cat(sprintf("  %-5s %-60s obs %-18s model %-12s %s\n", id, what, observed, model,
              if (ok) "HIT" else "MISS"))
}
f3 <- function(x) formatC(x, digits = 3, format = "fg", flag = "#")

ath  <- e$state_of(e$sim_patient(mod, list(HTHY0 = 0), years = 1))
ss   <- function(st, dose, pars = list(), days = 400, ...) e$steady_on(mod, st, pars, lt4 = dose, days = days, ...)

## -----------------------------------------------------------------------------
cat("\n== 1. Structure and steady state ==\n")
n_ode <- length(e$CMT_NAMES)
anchor("1.1", "number of ODE states", ">= 15", n_ode, n_ode >= 15, "structural", "CLAUDE.md standard")

eu <- as.data.frame(mrgsim(mod, end = 2 * 8766, delta = 24 * 30, atol = 1e-12, rtol = 1e-10))
drift <- max(abs(c(eu$TSH / 1.5 - 1, eu$TT4n / 100 - 1, eu$TT3n / 1.8 - 1, eu$HR / 70 - 1, eu$LDL / 3.2 - 1)))
anchor("1.2", "2-year relative drift of the untreated euthyroid state", "< 1e-6", signif(drift, 2),
       drift < 1e-6, "structural", "steady-state requirement")
anchor("1.3", "euthyroid TSH / FT4 / FT3 (mIU/L, pmol/L)", "1.5 / 16 / 4.9",
       paste(f3(eu$TSH[1]), f3(eu$FT4[1]), f3(eu$FT3[1]), sep = " / "),
       abs(eu$FT4[1] - 16) < 1e-6, "structural", "reference values")

# T4 mass balance: absorbed dose = disposal at steady state on LT4 (athyreotic)
r  <- ss(ath, 125)
p  <- as.list(param(mod))
absorbed <- e$LT4_NMOL(125) * p$F4                                  # nmol/d
k4 <- log(2) / p$T4HALF; a4c0 <- 100 * 7; a4p0 <- 100 * 3
P4 <- k4 * 1000; P3 <- p$KT3 * 1.8 * 38.4
conv0 <- P3 * (1 - p$FTHY3); d3f <- p$FD3 * P4; conj0 <- P4 - conv0 - d3f
fr4 <- r$FT4 / 16; fr3 <- r$FT3 / 4.9
disp <- conv0 * fr4 * ((1 - p$FD2) * fr3^p$GD1 + p$FD2 * r$D2) + conj0 * fr4 + (d3f / a4p0) * r$T4P
anchor("1.4", "T4 mass balance on LT4 125 ug: absorbed vs disposed (nmol/d)",
       f3(absorbed), f3(disp), abs(disp / absorbed - 1) < 0.01, "structural", "model identity")

# init() is honoured with SEED_IC = 0
st <- e$state_of(eu[nrow(eu), ]); st$TSH <- 10
o  <- as.data.frame(mrgsim(param(mod, SEED_IC = 0) |> init(st), end = 0.1, delta = 0.1))
anchor("1.5", "init() honoured when SEED_IC = 0 (TSH set to 10)", "10", f3(o$TSH[1]),
       abs(o$TSH[1] - 10) < 1e-9, "structural", "model identity")

## -----------------------------------------------------------------------------
cat("\n== 2. Fitted anchors ==\n")
dJ <- uniroot(function(d) ss(ath, d)$FT4 - 16 * 1.34, c(50, 300), tol = 0.02)$root
rJ <- ss(ath, dJ)
anchor("2.1", "KUB: T3 ratio after thyroidectomy when LT4 raises FT4 x1.34", "0.98",
       f3(rJ$TT3n / 1.8), abs(rJ$TT3n / 1.8 - 0.98) < 0.02, "fitted", "Jonklaas 2008 JAMA")
dF <- e$dose_for_tsh(mod, ath, 1.5); rF <- ss(ath, dF)
anchor("2.2", "AT4: TT4 ratio vs controls once TSH is normal on LT4", "1.29",
       f3(rF$TT4n / 100), abs(rF$TT4n / 100 - 1.29) < 0.03, "fitted", "Fish 1987 NEJM")
rB <- ss(ath, 163)
anchor("2.3", "NP: TSH on 163 ug/d LT4, athyreotic adult (mIU/L)", "undetectable (0.05)",
       f3(rB$TSH), rB$TSH < 0.06, "fitted", "Biondi 1993 JCEM")
anchor("2.4", "GHR: heart rate on 163 ug/d LT4 (bpm)", "84 (controls 70)", f3(rB$HR),
       abs(rB$HR - 84) < 1, "fitted", "Biondi 1993 JCEM")
hov <- e$sim_patient(mod, list(HTHY0 = 0.08), years = 3)
a3t0 <- 1.8 * (38.4 - 12); kel3 <- p$KT3 * 1.8 * 38.4 / a3t0
kT3h <- kel3 * (hov$T3T / a3t0)^p$GT3 * hov$T3T / (hov$T3C + hov$T3T)
anchor("2.5", "GT3: T3 fractional turnover in primary hypothyroidism (1/d)", "0.50",
       f3(kT3h), abs(kT3h - 0.50) < 0.03, "fitted", "Nicoloff 1972 JCI")
d16 <- e$dose_for_tsh(mod, ath, 1.6); r0 <- ss(ath, d16); rC <- ss(ath, d16, list(FABS = p$FCA))
anchor("2.6", "FCA: TSH on LT4 + calcium carbonate (from 1.6 mIU/L)", "2.7", f3(rC$TSH),
       abs(rC$TSH - 2.7) < 0.15, "fitted", "Singh 2000 JAMA")
dA <- e$dose_for_tsh(mod, ath, 0.1); dB <- e$dose_for_tsh(mod, ath, 10)
rA <- ss(ath, dA); rBb <- ss(ath, dB)
anchor("2.7", "GREE: REE at TSH 10 relative to TSH 0.1 on LT4", "0.85", f3(rBb$REE / rA$REE),
       abs(rBb$REE / rA$REE - 0.85) < 0.01, "fitted", "al-Adsani 1997 JCEM")
d05 <- e$dose_for_tsh(mod, ath, 0.05); r05 <- ss(ath, d05)
rr05 <- exp(p$BAF * (r05$OCCC - 1))
anchor("2.8", "BAF: relative AF hazard at TSH <= 0.1 (0.05)", "3.1", f3(rr05),
       abs(rr05 - 3.1) < 0.1, "fitted", "Sawin 1994 NEJM")
h8 <- e$h_for_tsh(mod, 8); sc8 <- e$state_of(e$sim_patient(mod, list(HTHY0 = h8)))
d8 <- e$dose_for_tsh(mod, sc8, 1.5); r8 <- ss(sc8, d8)
anchor("2.9", "GLDL: LDL change when LT4 normalises TSH 8 -> 1.5 (mmol/L)", "-0.26",
       f3(r8$LDL - sc8$LDL), abs(r8$LDL - sc8$LDL + 0.26) < 0.02, "fitted", "Danese 2000 JCEM")
lt3 <- as.data.frame(mrgsim(mod, events = ev(amt = e$LT3_NMOL(50), cmt = "GUT3"), end = 96, delta = 0.25))
tmax3 <- lt3$time[which.max(lt3$TT3n)]
anchor("2.10", "KA3: TT3 Tmax after 50 ug LT3 (h)", "2.5", f3(tmax3), abs(tmax3 - 2.5) <= 0.25,
       "fitted", "Jonklaas 2015 Ther Drug Monit")

# natural history: TPOAb+ with TSH 4.6-9.9, overt = FT4 < 12 pmol/L
tte <- function(h) e$time_to_overt(mod, h)
hs_sch <- sapply(seq(4.6, 9.9, length.out = 12), function(t) e$h_for_tsh(mod, t))
t_sch  <- sapply(hs_sch, tte)
f10 <- mean(t_sch <= 10)
anchor("2.11", "KDES: 10-y progression to overt, TPOAb+ & TSH 4.6-9.9 (4.3 %/y)", "0.36",
       f3(f10), abs(f10 - 0.355) < 0.05, "fitted", "Vanderpump 1995 Clin Endocrinol")

## -----------------------------------------------------------------------------
cat("\n== 3. Held-out checks ==\n")
anchor("3.1", "LT4 dose normalising TSH (1.5) in an athyreotic 70-kg adult (ug/kg)",
       "1.6-1.9", f3(dF / 70), dF / 70 >= 1.6 && dF / 70 <= 1.9, "held-out",
       "Jonklaas 2014 ATA guideline; Fish 1987")
anchor("3.2", "TT3 ratio vs controls once TSH is normal on LT4", "1.06 (n.s.)",
       f3(rF$TT3n / 1.8), abs(rF$TT3n / 1.8 - 1) <= 0.10, "held-out", "Fish 1987 NEJM")
anchor("3.3", "Gullo: at normal TSH on LT4, FT4 higher AND FT3 lower than controls",
       "FT4 up, FT3 down", paste0(f3(rF$FT4), " / ", f3(rF$FT3)),
       rF$FT4 > 16 && rF$FT3 < 4.9, "held-out", "Gullo 2011 PLoS One")
anchor("3.4", "T3 on suppressive LT4 163 ug vs controls (ratio)", "not different",
       f3(rB$TT3n / 1.8), abs(rB$TT3n / 1.8 - 1) <= 0.10, "held-out", "Biondi 1993 JCEM")
anchor("3.5", "Singh: TT4 ratio with calcium (118 -> 111 nmol/L)", "0.94",
       f3(rC$TT4n / r0$TT4n), abs(rC$TT4n / r0$TT4n - 0.94) <= 0.03, "held-out", "Singh 2000 JAMA")
anchor("3.6", "Singh: FT4 ratio with calcium (17 -> 15 pmol/L)", "0.88",
       f3(rC$FT4 / r0$FT4), abs(rC$FT4 / r0$FT4 - 0.88) <= 0.03, "held-out", "Singh 2000 JAMA")
anchor("3.7", "Singh: T3 unchanged with calcium (ratio)", "1.00",
       f3(rC$TT3n / r0$TT3n), abs(rC$TT3n / r0$TT3n - 1) <= 0.05, "held-out", "Singh 2000 JAMA")
anchor("3.8", "al-Adsani: T3 barely moves between TSH 0.1 and 10 (ratio)", ">= 0.90",
       f3(rBb$TT3n / rA$TT3n), rBb$TT3n / rA$TT3n >= 0.90, "held-out", "al-Adsani 1997 JCEM")

# TRUST
hT  <- e$h_for_tsh(mod, 6.4); stT <- e$state_of(e$sim_patient(mod, list(HTHY0 = hT)))
trl <- e$run_regimen(mod, stT, lt4 = 50, days = 365, delta = 24)
pla <- e$run_regimen(mod, stT, days = 365, delta = 24)
ratioT <- tail(trl$TSH, 1) / tail(pla$TSH, 1)
anchor("3.9", "TRUST: TSH at 1 y, LT4 50 ug / placebo (3.63 / 5.48)", "0.66",
       f3(ratioT), ratioT >= 0.5 && ratioT <= 0.8, "held-out", "Stott 2017 NEJM")
dsym <- tail(trl$SYM, 1) - tail(pla$SYM, 1)
anchor("3.10", "TRUST: hypothyroid-symptom difference at 1 y (points)", "0.0 (-2.0 to 2.1)",
       f3(dsym), dsym >= -2.0 && dsym <= 2.1, "held-out", "Stott 2017 NEJM")

# Jonklaas 2015 single LT3 dose
nad <- lt3$time[which.min(lt3$TSH)]
anchor("3.11", "LT3 50 ug: time of TSH nadir (h)", "12", f3(nad), nad >= 8 && nad <= 18,
       "held-out", "Jonklaas 2015 Ther Drug Monit")
t48 <- lt3$TSH[lt3$time == 48] / lt3$TSH[1]
anchor("3.12", "LT3 50 ug: TSH still below baseline at 48 h (ratio)", "< 1 for 2-3 d",
       f3(t48), t48 < 0.95, "held-out", "Jonklaas 2015 Ther Drug Monit")
hrpk <- lt3$time[which.max(lt3$HR)]
anchor("3.13", "LT3 50 ug: HR peaks after the T3 peak (h)", "HR up by 5 h, later than T3",
       f3(hrpk), hrpk > tmax3, "held-out", "Jonklaas 2015 Ther Drug Monit")

# Bunevicius substitution
cb <- e$scenario_combo(mod, base_dose = 125, days = 35)
mm <- cb |> filter(day > 34, day <= 35) |> group_by(arm) |>
  summarise(TSH = mean(TSH), FT4 = mean(FT4), TT3 = mean(TT3n), HR = mean(HR), .groups = "drop")
a <- mm[mm$arm == "LT4 alone", ]; b <- mm[mm$arm == "LT4-50 + LT3 12.5 once", ]
anchor("3.14", "Bunevicius: FT4 lower with T4+T3 (ratio)", "< 1", f3(b$FT4 / a$FT4),
       b$FT4 < a$FT4, "held-out", "Bunevicius 1999 NEJM")
anchor("3.15", "Bunevicius: total T3 higher with T4+T3 (daily mean ratio)", "> 1", f3(b$TT3 / a$TT3),
       b$TT3 > a$TT3, "held-out", "Bunevicius 1999 NEJM")
anchor("3.16", "Bunevicius: TSH similar (ratio)", "0.67-1.5", f3(b$TSH / a$TSH),
       b$TSH / a$TSH > 0.67 && b$TSH / a$TSH < 1.5, "held-out", "Bunevicius 1999 NEJM")
anchor("3.17", "Bunevicius: pulse slightly higher (bpm)", "> 0, small", f3(b$HR - a$HR),
       b$HR > a$HR && b$HR - a$HR < 8, "held-out", "Bunevicius 1999 NEJM")

# Leboeuf withdrawal
wd <- e$scenario_withdrawal(mod, dose = 150, days = 49)
t30 <- function(x) { i <- which(x$TSH > 30)[1]; if (is.na(i)) NA else x$day[i] }
tp <- t30(wd[wd$arm == "LT4 stopped", ]); tl <- t30(wd[wd$arm == "LT3 50 ug x 3 wk", ])
anchor("2.12", "KCAP: LT4 withdrawal, days to TSH > 30 mIU/L", "17 +/- 9", f3(tp),
       !is.na(tp) && abs(tp - 17) <= 1, "fitted", "Leboeuf 2007 Clin Endocrinol")
anchor("3.19", "LT3 50 ug x 3 wk then stop: days to TSH > 30 mIU/L", "32 +/- 4", f3(tl),
       !is.na(tl) && tl >= 28 && tl <= 36, "held-out", "Leboeuf 2007 Clin Endocrinol")

# Arafah estrogen
es <- e$scenario_estrogen(mod, dose = 100, days = 84)
esn <- es[es$arm == "no estrogen", ]; ese <- es[es$arm == "oral estrogen (TBG x1.7)", ]
# Arafah TBG 20.3 -> 31.3 mg/L (x1.54): rerun at the observed ratio
pt62 <- e$state_of(e$sim_patient(mod, list(HTHY0 = 0, BW = 62)))
on62 <- e$run_regimen(mod, pt62, list(BW = 62), lt4 = 100, days = 400, delta = 24)
st62 <- e$state_of(on62[nrow(on62), ])
ar0  <- e$run_regimen(mod, st62, list(BW = 62), lt4 = 100, days = 84, delta = 24)
ar1  <- e$run_regimen(mod, st62, list(BW = 62, TBG_REL = 1.54), lt4 = 100, days = 84, delta = 24)
fr   <- tail(ar1$FT4, 1) / tail(ar0$FT4, 1); tr <- tail(ar1$TT4n, 1) / tail(ar0$TT4n, 1)
anchor("3.20", "Arafah: FT4 ratio at 12 wk of estrogen on fixed LT4 (22 -> 18)", "0.82",
       f3(fr), abs(fr - 0.82) <= 0.05, "held-out", "Arafah 2001 NEJM")
anchor("3.21", "Arafah: total T4 rises with TBG on fixed LT4 (ratio)", "> 1", f3(tr), tr > 1,
       "held-out", "Arafah 2001 NEJM")

# time to new TSH steady state after a dose change
st1 <- e$state_of(ss(ath, 100) |> as.data.frame())
st1 <- e$state_of(e$run_regimen(mod, ath, lt4 = 100, days = 400, delta = 24) |> (\(d) d[nrow(d), ])())
ch  <- e$run_regimen(mod, st1, lt4 = 125, days = 120, delta = 24)
tsh_end <- tail(ch$TSH, 1); tsh_0 <- ch$TSH[1]
t90 <- ch$day[which(abs(ch$TSH - tsh_end) <= 0.1 * abs(tsh_0 - tsh_end))[1]]
anchor("3.22", "days to 90 % of the TSH change after +25 ug", "recheck at 4-8 wk",
       f3(t90), t90 >= 21 && t90 <= 56, "held-out", "Jonklaas 2014 ATA guideline")

# Nicoloff thyrotoxic T3 turnover (exogenous T3 excess, TT3 ~3x)
tx  <- e$steady_on(mod, ath, lt4 = 150, lt3 = 50, days = 60, lt3_split = TRUE)
kTx <- kel3 * (tx$T3T / a3t0)^p$GT3 * tx$T3T / (tx$T3C + tx$T3T)
anchor("3.23", sprintf("T3 fractional turnover at TT3 %.1f nmol/L (1/d)", tx$TT3n), "1.10 (Graves)",
       f3(kTx), abs(kTx - 1.10) <= 0.25, "held-out", "Nicoloff 1972 JCI")

# Vanderpump: TPOAb+ with normal TSH (2.1 %/y)
hs_n <- sapply(seq(1.6, 4.4, length.out = 10), function(t) e$h_for_tsh(mod, t))
f10n <- mean(sapply(hs_n, tte) <= 10)
anchor("3.24", "10-y progression, TPOAb+ & TSH 1.6-4.4 (2.1 %/y -> 0.19)", "0.19",
       f3(f10n), f10n >= 0.10 && f10n <= 0.30, "held-out", "Vanderpump 1995 Clin Endocrinol")

# Sawin: slightly low TSH 0.1-0.4 not significantly increased
d25 <- e$dose_for_tsh(mod, ath, 0.25); r25 <- ss(ath, d25); rr25 <- exp(p$BAF * (r25$OCCC - 1))
anchor("3.25", "AF hazard at TSH 0.25 (0.1-0.4 group, crude RR 1.46, n.s.)", "< 2",
       f3(rr25), rr25 < 2, "held-out", "Sawin 1994 NEJM")

# LT4 Tmax
lt4 <- as.data.frame(mrgsim(param(mod, HTHY0 = 1), events = ev(amt = e$LT4_NMOL(600), cmt = "GUT4"),
                            end = 24, delta = 0.25))
tm4 <- lt4$time[which.max(lt4$TT4n)]
anchor("3.26", "TT4 Tmax after 600 ug LT4 (h)", "2-4", f3(tm4), tm4 >= 2 && tm4 <= 4, "plausibility",
       "assumption: KA4 has no verified human Tmax source (single-dose design: Blakesley 2004)")

## -----------------------------------------------------------------------------
A <- do.call(rbind, ANCH)
write.csv(A, "hypo_validation_anchors.csv", row.names = FALSE)
cat("\n== Summary ==\n")
print(table(kind = A$kind, hit = A$hit))
cat(sprintf("\nTOTAL %d / %d anchors hit (held-out %d / %d)\n", sum(A$hit), nrow(A),
            sum(A$hit[A$kind == "held-out"]), sum(A$kind == "held-out")))
cat("\nMISSES:\n"); print(A[!A$hit, c("id", "quantity", "observed", "model")], row.names = FALSE)
