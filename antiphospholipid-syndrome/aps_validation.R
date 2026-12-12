################################################################################
# aps_validation.R — check suite for the APS QSP model (v2)
#
#   Rscript aps_validation.R          # prints every check, exits 1 on failure
#
# Sections
#   S  structure, units and steady state
#   P  pharmacokinetics against published exposure
#   D  pharmacodynamics (INR, anti-Xa, COX-1, B cells, C5a, mTOR)
#   E  clinical event rates against trials
#   R  the TRAPS / RAPS question
#   W  warfarin intensity
#   O  obstetric APS
#   C  catastrophic APS
#   N  nephropathy
#   X  robustness (extreme inputs, mass balance, solver)
################################################################################

suppressPackageStartupMessages({library(mrgsolve); library(dplyr)})
source("aps_sim.R")

PASS <- 0L; FAIL <- 0L; RESULTS <- list()

chk <- function(id, what, value, lo, hi, units = "", note = "") {
  ok <- is.finite(value) && value >= lo && value <= hi
  if (ok) PASS <<- PASS + 1L else FAIL <<- FAIL + 1L
  RESULTS[[length(RESULTS) + 1L]] <<- data.frame(id = id, ok = ok, what = what,
                                                 value = value, lo = lo, hi = hi)
  cat(sprintf("%-5s %s  %-58s %12.4g  [%g, %g] %s%s\n", id, if (ok) "PASS" else "FAIL",
              what, value, lo, hi, units, if (nzchar(note)) paste0("  ", note) else ""))
  invisible(ok)
}
chk_true <- function(id, what, value, note = "") chk(id, what, as.numeric(isTRUE(value)), 1, 1, "", note)

mod <- aps_model()
cat("APS QSP model v2 — validation suite\n")
cat("R ", as.character(getRversion()), " | mrgsolve ", as.character(packageVersion("mrgsolve")),
    " | ", format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"), "\n\n", sep = "")

# ─────────────────────────── S: structure and steady state ──────────────────
cat("--- S. STRUCTURE, UNITS, STEADY STATE -----------------------------------\n")
chk("S1", "number of compartments", length(mrgsolve::init(mod)), 38, 40)
chk("S2", "number of parameters", length(as.list(mrgsolve::param(mod))), 100, 200)

u <- aps_sim("untreated", days = 3650, delta = 10)
core <- c("APL","C5A","NETS","ECTF","PLTACT","PLTCT","MTOR","MICROTHR","INFLAM",
          "FII","FVII","FX","PROTC","BMEM","SLPB","LLPC")
drift <- max(abs(unlist(u[nrow(u), core]) - unlist(u[1, core])))
# The untreated patient is a fixed point; what is left is integrator noise.
# S3 bounds it at the default tolerance, S3b shows it vanishes when the
# tolerance is tightened (a moving fixed point would not).
chk("S3", "10-year drift of the untreated signalling core", drift, 0, 5e-4)
u_tight <- as.data.frame(mrgsim(update(mod, atol = 3e-10, rtol = 3e-10),
                                events = ev(amt = 0, cmt = "WARF_GUT"),
                                end = 3650, delta = 10, obsaug = TRUE, recsort = 3))
chk("S3b", "same drift with the solver tightened to 3e-10",
    max(abs(unlist(u_tight[nrow(u_tight), core]) - unlist(u_tight[1, core]))), 0, 1e-7,
    "", "the fixed point is exact; S3 was solver noise")
chk("S4", "baseline aPL titre (GPL-U)", u$APL[1], 79.9, 80.1)
chk("S5", "baseline C5a, fold healthy", u$C5A[1], 2.0, 3.0, "", "APS 2-3x normal")
chk("S6", "baseline endothelial/monocyte TF, fold healthy", u$ECTF[1], 2.0, 3.5)
chk("S7", "baseline platelet count (10^9/L)", u$PLTCT[1], 150, 200, "", "mild thrombocytopenia")
chk("S8", "baseline relative thrombin generation (ETP)", u$ETPrel[1], 1.3, 1.9,
    "", "APS ETP modestly raised")
chk("S9", "baseline measured INR (LA interference)", u$INR_meas[1], 1.10, 1.25)
chk("S10", "clotting factors at baseline = 1", max(abs(c(u$FII[1],u$FVII[1],u$FX[1]) - 1)), 0, 1e-9)

h <- aps_sim("untreated", days = 365, delta = 30, params = list(APLDRV = 0))
chk("S11", "non-pathogenic carrier: C5a returns to 1", h$C5A[1], 0.999, 1.001)
chk("S12", "non-pathogenic carrier: TF returns to 1", h$ECTF[1], 0.999, 1.001)
chk("S13", "non-pathogenic carrier: platelets normal (10^9/L)", h$PLTCT[1], 245, 255)
chk("S14", "non-pathogenic carrier: background thrombosis /100 py",
    100 * (h$HVEN[nrow(h)] + h$HART[nrow(h)]), 0.05, 0.5, "", "general population")

chk("S15", "no negative states in a 10-year untreated run",
    as.numeric(min(unlist(u[, c(core, "GFR", "PLAC")])) >= 0), 1, 1)
chk("S16", "no NaN anywhere in the 10-year run",
    as.numeric(sum(!is.finite(as.matrix(u[, sapply(u, is.numeric)])))), 0, 0)

# ─────────────────────────── P: pharmacokinetics ────────────────────────────
cat("\n--- P. PHARMACOKINETICS -------------------------------------------------\n")
w <- aps_sim("warfarin", days = 180, delta = 0.02); wl <- w[w$time > 170, ]
chk("P1", "warfarin steady-state plasma (mg/L)", mean(wl$Cwarf_o), 0.7, 3.0, "", "1-3 mg/L")
lmwh_p <- aps_sim("lmwh_prophylactic", days = 21, delta = 0.01); lp <- lmwh_p[lmwh_p$time > 19, ]
chk("P2", "enoxaparin 40 mg peak anti-Xa (IU/mL)", max(lp$Clmwh_o), 0.20, 0.50)
lmwh_t <- aps_sim("lmwh_therapeutic", days = 21, delta = 0.01); lt <- lmwh_t[lmwh_t$time > 19.5, ]
chk("P3", "enoxaparin 1 mg/kg q12h peak anti-Xa (IU/mL)", max(lt$Clmwh_o), 0.80, 1.30)
chk("P4", "enoxaparin 1 mg/kg q12h trough anti-Xa (IU/mL)", min(lt$Clmwh_o), 0.35, 0.70)
r <- aps_sim("rivaroxaban", days = 21, delta = 0.01); rl <- r[r$time > 19, ]
chk("P5", "rivaroxaban 20 mg Cmax (ng/mL)", max(rl$Criva_o), 200, 320)
chk("P6", "rivaroxaban 20 mg Ctrough (ng/mL)", min(rl$Criva_o), 20, 60)
hq <- aps_sim("hcq_asa", days = 400, delta = 1)
chk("P7", "HCQ 400 mg blood at 3 months (ng/mL)", hq$Chcq_o[which.min(abs(hq$time-90))], 500, 1200)
chk("P8", "HCQ 400 mg blood at 12 months (ng/mL)", hq$Chcq_o[which.min(abs(hq$time-365))], 700, 1500)
chk("P9", "HCQ 3-month level as % of 12-month level",
    100*hq$Chcq_o[which.min(abs(hq$time-90))]/hq$Chcq_o[which.min(abs(hq$time-365))], 60, 85,
    "%", "steady state only after months")
rt <- aps_sim("rituximab_warf", days = 365, delta = 1)
chk("P10", "rituximab Cmax (ug/mL)", max(rt$Crtx_o), 250, 500)
ecu <- aps_sim("untreated", days = 180, delta = 1,
               events = c(ev(amt=900, cmt="ECU_CEN", ii=7, addl=3),
                          ev(amt=1200, cmt="ECU_CEN", time=28, ii=14, addl=10)))
chk("P11", "eculizumab trough after loading (ug/mL)", ecu$Cecu_o[28], 100, 400)
sir <- aps_sim("sirolimus_warf", days = 365, delta = 1)
chk("P12", "sirolimus whole blood at steady state (ng/mL)", sir$Csiro_o[301], 5, 15,
    "", "target 6-10 (Canaud 2014)")

# ─────────────────────────── D: pharmacodynamics ────────────────────────────
cat("\n--- D. PHARMACODYNAMICS -------------------------------------------------\n")
chk("D1", "warfarin 5 mg/day steady-state true INR", mean(wl$INR_true), 2.0, 3.0)
chk("D2", "warfarin 5 mg/day measured INR (LA inflated)", mean(wl$INR_meas), 2.3, 3.3)
chk("D3", "LA inflation of the measured INR (%)",
    100*(mean(wl$INR_meas)/mean(wl$INR_true) - 1), 10, 20, "%")
chk("D4", "vitamin-K factor activity at INR 2-3 (%)", 100*mean(wl$FII), 20, 45, "%",
    "30-40% at therapeutic INR")
br <- aps_bridging(mod)
chk("D5", "days to a measured INR of 2", br$inr_ge_2_meas, 2, 7, "d")
chk("D6", "days to prothrombin below 40%", br$fII_le_40pct, 7, 16, "d")
chk("D7", "gap between therapeutic INR and real protection (d)", br$gap_days, 3, 12, "d",
    "the reason for heparin bridging")
chk("D8", "relative ETP at the moment INR first reads 2", br$etp_at_inr2, 0.9, 1.5)
asa <- aps_sim("aspirin", days = 30, delta = 0.05)
chk("D9", "platelet COX-1 activity on aspirin 100 mg (%)", 100*asa$COX1[nrow(asa)], 0, 10, "%",
    ">90% TXA2 suppression")
chk("D10", "platelet activation index on aspirin (untreated 2.04)", asa$PLTACT[nrow(asa)], 1.3, 1.7)
chk("D11", "CD20 B cells 1 month after rituximab (%)", 100*rt$BMEM[31], 0, 15, "%")
chk("D12", "CD20 B cells 12 months after rituximab (%)", 100*rt$BMEM[366], 10, 60, "%",
    "repopulation 6-12 months")
chk("D13", "aPL titre 6 months after rituximab (% of baseline)", 100*rt$APL[181]/80, 70, 100, "%",
    "RITAPS: titres do not fall")
chk("D14", "C5a on eculizumab (% of untreated)", 100*ecu$C5A[29]/2.36, 0, 25, "%")
chk("D15", "mTOR on sirolimus (untreated 2.40)", sir$MTOR[301], 1.0, 1.3)
hc <- aps_hcq_onset(mod)
chk("D16", "HCQ: aPL drive at 1 month (% of untreated)", hc$drive_pct_of_untreated[1], 75, 95, "%")
chk("D17", "HCQ: aPL drive at 12 months (% of untreated)", hc$drive_pct_of_untreated[4], 55, 80, "%")
chk_true("D18", "HCQ effect is monotone in time",
         all(diff(hc$drive_pct_of_untreated) < 0))

# ─────────────────────────── E: clinical event rates ────────────────────────
cat("\n--- E. EVENT RATES vs TRIALS --------------------------------------------\n")
sc <- aps_scenarios(years = 2)
g <- function(nm, col) sc[[col]][sc$regimen == nm]
chk("E1", "untreated thrombosis /100 py", g("untreated","thrombosis"), 15, 23, "",
    "0.19/py off anticoagulation (Khamashta 1995)")
chk("E2", "warfarin INR 2-3 thrombosis /100 py", g("warfarin","thrombosis"), 1.2, 6.0, "",
    "Crowther 3.4%/y, Finazzi 5-6%/y")
chk("E3", "rivaroxaban thrombosis /100 py", g("rivaroxaban","thrombosis"), 6, 16, "",
    "TRAPS 7.6/100 py")
chk("E4", "rivaroxaban:warfarin event ratio", g("rivaroxaban","thrombosis")/g("warfarin","thrombosis"),
    1.8, 5.0, "", "TRAPS: 7 events vs 0")
chk("E5", "therapeutic LMWH thrombosis /100 py", g("lmwh_therapeutic","thrombosis"), 3, 10)
chk("E5b", "therapeutic LMWH is venous-selective too (arterial share %)",
    100*g("lmwh_therapeutic","arterial")/g("lmwh_therapeutic","thrombosis"), 55, 95, "%")
chk("E6", "aspirin alone: relative risk vs untreated",
    g("aspirin","thrombosis")/g("untreated","thrombosis"), 0.6, 0.95, "",
    "APLASA: aspirin does not prevent thrombosis")
chk("E7", "aspirin acts mainly on arterial events (arterial RR)",
    g("aspirin","arterial")/g("untreated","arterial"), 0.4, 0.8)
chk("E8", "aspirin barely changes venous events (venous RR)",
    g("aspirin","venous")/g("untreated","venous"), 0.85, 1.0)
chk("E9", "HCQ + aspirin: relative risk vs untreated",
    g("hcq_asa","thrombosis")/g("untreated","thrombosis"), 0.3, 0.6, "",
    "observational HR 0.3-0.6")
chk("E10", "warfarin + HCQ beats warfarin alone",
    g("warfarin_hcq","thrombosis")/g("warfarin","thrombosis"), 0.4, 0.85)
chk("E11", "warfarin major bleeding /100 py", g("warfarin","bleeding"), 0.8, 3.0)
chk("E12", "high-intensity warfarin major bleeding /100 py", g("warfarin_high","bleeding"), 3, 7)
tt <- aps_trial_table(mod)
tg <- function(tr, arm, col) tt[[col]][tt$trial == tr & tt$arm == arm][1]
chk("E13a", "TRAPS horizon: rivaroxaban total thromboembolism (%)",
    tg("TRAPS 2018 (569 d, triple positive)", "rivaroxaban", "total_pct"), 8, 18, "%",
    "observed 7/59 = 11.9%")
chk("E13b", "TRAPS horizon: the rivaroxaban failure is arterial (share %)",
    tg("TRAPS 2018 (569 d, triple positive)", "rivaroxaban", "arterial_share"), 60, 100, "%",
    "observed 100% (4 stroke, 3 MI, 0 venous)")
chk("E13c", "TRAPS horizon: rivaroxaban venous events stay low (%)",
    tg("TRAPS 2018 (569 d, triple positive)", "rivaroxaban", "venous_pct"), 0, 7, "%",
    "observed 0")
chk("E13d", "TRAPS horizon: warfarin total (%)",
    tg("TRAPS 2018 (569 d, triple positive)", "warfarin", "total_pct"), 0, 7, "%",
    "observed 0/61, 95% CI upper ~6%")
chk("E13e", "Ordi-Ros horizon: warfarin 3-year recurrence (%)",
    tg("Ordi-Ros 2019 (3 years)", "warfarin", "total_pct"), 2, 12, "%", "observed 6.3%")
chk_true("E13f", "rivaroxaban protects the venous bed better than the arterial bed",
    (g("rivaroxaban","venous")/g("untreated","venous")) <
    (g("rivaroxaban","arterial")/g("untreated","arterial")))
chk_true("E13g", "warfarin protects both beds comparably (ratio within 2x)",
    abs(log((g("warfarin","venous")/g("untreated","venous")) /
            (g("warfarin","arterial")/g("untreated","arterial")))) < log(2))
chk("E13", "untreated venous:arterial ratio",
    g("untreated","venous")/g("untreated","arterial"), 1.0, 1.5)
chk("E14", "sirolimus does not change thrombosis",
    abs(g("sirolimus_warf","thrombosis") - g("warfarin","thrombosis")), 0, 0.05)
gr <- aps_profile_gradient()
chk_true("E15", "risk falls monotonically with aPL profile",
         all(diff(gr$thrombosis) < 0))
chk("E16", "single-positive-equivalent (drive 0.45) thrombosis /100 py",
    gr$thrombosis[gr$APLDRV == 0.45], 3, 9)

# ─────────────────────────── R: TRAPS vs RAPS ───────────────────────────────
cat("\n--- R. THE TRAPS / RAPS QUESTION ----------------------------------------\n")
tr <- aps_traps_raps(mod)
pk_ratio <- tr$ETP_peak_effect[tr$regimen=="rivaroxaban"] / tr$ETP_peak_effect[tr$regimen=="warfarin"]
chk("R1", "peak-sampled ETP, rivaroxaban / warfarin", pk_ratio, 1.3, 2.4, "",
    "RAPS measured 1086 vs 548 nM/min = 1.98")
chk("R2", "time-average ETP, rivaroxaban / warfarin",
    tr$ETP_timeavg[tr$regimen=="rivaroxaban"]/tr$ETP_timeavg[tr$regimen=="warfarin"], 1.5, 2.6)
chk("R3", "rivaroxaban ETP peak-to-trough fluctuation",
    tr$fluctuation[tr$regimen=="rivaroxaban"], 1.2, 1.8)
chk("R4", "warfarin ETP fluctuation (flat by comparison)",
    tr$fluctuation[tr$regimen=="warfarin"], 1.0, 1.1)
chk("R5", "splitting the rivaroxaban dose changes events by less than 10%",
    100*abs(tr$thrombosis_per100py[tr$regimen=="rivaroxaban_bid"] /
            tr$thrombosis_per100py[tr$regimen=="rivaroxaban"] - 1), 0, 10, "%",
    "the deficit is prothrombin, not fluctuation")
wf <- aps_sim("warfarin", days = 60, delta = 0.1); wf <- wf[wf$time > 50, ]
rv <- aps_sim("rivaroxaban", days = 60, delta = 0.1); rv <- rv[rv$time > 50, ]
chk("R6", "warfarin leaves prothrombin at (% of normal)", 100*mean(wf$FII), 20, 45, "%")
chk("R7", "rivaroxaban leaves prothrombin untouched (%)", 100*mean(rv$FII), 99, 101, "%")

# ─────────────────────────── W: warfarin intensity ──────────────────────────
cat("\n--- W. WARFARIN INTENSITY -----------------------------------------------\n")
it <- aps_intensity()
chk_true("W1", "thrombosis falls monotonically with intensity", all(diff(it$thrombosis) < 0))
chk_true("W2", "bleeding rises monotonically with intensity", all(diff(it$bleeding) > 0))
best <- it$INR[which.min(it$net_harm)]
chk("W3", "INR minimising thrombosis + bleeding", best, 2.5, 3.6, "",
    "guidelines: INR 2-3 for most, 3-4 debated")
chk("W4", "net harm at INR 4.1 vs the optimum (ratio)",
    it$net_harm[it$dose == 7.5]/min(it$net_harm), 1.0, 1.6, "",
    "Crowther/Finazzi: high intensity no better")
chk("W5", "high intensity halves thrombosis but more than doubles bleeding",
    (it$bleeding[it$dose==7.5]/it$bleeding[it$dose==5]) /
    (it$thrombosis[it$dose==5]/it$thrombosis[it$dose==7.5]), 1.0, 2.5)

# ─────────────────────────── O: obstetric APS ───────────────────────────────
cat("\n--- O. OBSTETRIC APS ----------------------------------------------------\n")
ob <- aps_obstetric()
lb <- function(nm) ob$live_birth[ob$regimen == nm]
chk("O1", "untreated live birth (%)", lb("none"), 25, 50, "%", "recurrent loss cohorts 10-50%")
chk("O2", "aspirin alone live birth (%)", lb("aspirin"), 35, 50, "%", "Rai 1997: 42%")
chk("O3", "LMWH + aspirin live birth (%)", lb("lmwh_asa"), 60, 80, "%", "Rai 1997: 71%")
chk("O4", "LMWH + aspirin + HCQ live birth (%)", lb("lmwh_asa_hcq"), 72, 92, "%")
chk("O5", "heparin adds more than aspirin does", lb("lmwh") - lb("aspirin"), 10, 40, "pp",
    "Girardi 2004: the heparin effect is complement inhibition")
chk("O6", "eculizumab arm is the best of the six", as.numeric(which.max(ob$live_birth) == 6), 1, 1)
ob_hep <- aps_sim("none", days = 280, delta = 1, params = list(preg = 1),
                  events = aps_obstetric_regimen("lmwh"))
ob_non <- aps_sim("none", days = 280, delta = 1, params = list(preg = 1),
                  events = aps_obstetric_regimen("none"))
chk("O7", "heparin raises term placental function", ob_hep$PLAC[281] - ob_non$PLAC[281], 0.10, 0.35)
chk("O8", "placenta is not injured without pathogenic aPL",
    aps_sim("none", days = 280, delta = 140, params = list(preg = 1, APLDRV = 0),
            events = aps_obstetric_regimen("none"))$PLAC[3], 0.97, 1.0)

# ─────────────────────────── C: catastrophic APS ────────────────────────────
cat("\n--- C. CATASTROPHIC APS -------------------------------------------------\n")
crit <- aps_caps_critical(mod)
chk("C1", "a trigger threshold exists and is finite", crit, 0.05, 1.5)
below <- aps_caps(crit * 0.8, "none"); above <- aps_caps(crit * 1.2, "none")
chk("C2", "below threshold: no storm (peak microthrombosis)", max(below$MICROTHR), 1.0, 2.5)
chk("C3", "above threshold: storm (peak microthrombosis)", max(above$MICROTHR), 8, 15)
chk("C4", "the switch is sharp: 40% more trigger, >5x the burden",
    max(above$MICROTHR)/max(below$MICROTHR), 4, 20)
hy <- aps_caps_hysteresis(0.6, mod)
chk_true("C5", "storm is self-sustaining after the trigger is withdrawn", hy$self_sustaining)
# therapy started on day 10, i.e. after the loop has latched (the registry's
# patients are diagnosed with the storm already running)
cs <- aps_caps_summary(triggers = 0.6, therapy_start = 10, mod = mod)
early <- aps_caps_summary(triggers = 0.6, therapies = "triple", therapy_start = 2,
                          mod = mod)
m <- function(th) cs$mortality[cs$therapy == th]
chk("C6", "untreated CAPS mortality at 45 days (%)", m("none"), 35, 70, "%",
    "registry 37% overall")
chk("C7", "anticoagulation alone does not stop the storm (%)", m("anticoag"), 35, 70, "%")
chk("C8", "anticoagulation + steroids, started late (%)", m("ac_steroid"), 20, 45, "%")
chk("C9", "triple therapy started late (%)", m("triple"), 8, 35, "%", "registry ~28%")
chk("C10", "triple therapy + eculizumab started late (%)", m("triple_ecu"), 0, 20, "%")
chk("C10b", "triple therapy before the switch latches (%)", early$mortality, 0, 2, "%",
    "prevention, not rescue")
chk("C11", "CAPS thrombocytopenia: platelet nadir (10^9/L)",
    cs$platelet_nadir[cs$therapy == "none"], 20, 90)
chk("C12", "CAPS acute kidney injury (% of GFR lost)",
    100*cs$AKI_max[cs$therapy == "none"], 50, 95, "%")
dl <- aps_caps_delay(mod = mod)
chk_true("C13", "later therapy is worse", all(diff(dl$mortality) > 0))
chk("C14", "mortality ratio, therapy on day 14 versus day 1",
    dl$mortality[dl$therapy_start_day == 14]/dl$mortality[dl$therapy_start_day == 1],
    20, 5000, "", "the switch latches around day 7")
chk("C15", "no CAPS in stable disease over 10 years (death probability)",
    u$P_caps_death[nrow(u)], 0, 1e-4)

# ─────────────────────────── N: nephropathy ─────────────────────────────────
cat("\n--- N. APS NEPHROPATHY --------------------------------------------------\n")
ne <- aps_nephropathy(mod)
chk("N1", "GFR loss on anticoagulation alone (mL/min/1.73m2 per year)",
    ne$GFR_loss_per_year[ne$regimen == "warfarin"], 0.8, 4)
chk("N2", "GFR loss on sirolimus (mL/min/1.73m2 per year)",
    ne$GFR_loss_per_year[ne$regimen == "sirolimus_warf"], 0, 1)
chk("N3", "sirolimus suppresses mTOR", ne$mTOR[ne$regimen == "sirolimus_warf"], 1.0, 1.3)
chk("N4", "anticoagulation does not suppress mTOR", ne$mTOR[ne$regimen == "warfarin"], 2.0, 3.0)

# ─────────────────────────── X: robustness ──────────────────────────────────
cat("\n--- X. ROBUSTNESS -------------------------------------------------------\n")
ext <- aps_sim("warfarin", days = 365, delta = 1, params = list(APLDRV = 3, LA_titre = 1.5),
               events = c(.ev_daily(20, "WARF_GUT", 365), .ev_daily(325, "ASA_CEN", 365),
                          .ev_daily(40, "RIVA_GUT", 365)))
chk("X1", "extreme combined dosing stays finite",
    as.numeric(sum(!is.finite(as.matrix(ext[, sapply(ext, is.numeric)])))), 0, 0)
chk("X2", "extreme dosing keeps factor activity in [0,1]",
    as.numeric(min(ext$FII) >= 0 && max(ext$FII) <= 1), 1, 1)
chk("X3", "extreme dosing keeps the platelet count positive", min(ext$PLTCT), 1, 300)
fine <- aps_sim("rivaroxaban", days = 60, delta = 0.005)
coarse <- aps_sim("rivaroxaban", days = 60, delta = 1)
chk("X4", "event rate is independent of the output grid (% difference)",
    100*abs(fine$HVEN[nrow(fine)]/coarse$HVEN[nrow(coarse)] - 1), 0, 1, "%")
z <- aps_sim("untreated", days = 365, delta = 30, params = list(APLDRV = 0, preg = 1))
chk("X5", "no pathology without aPL: live birth (%)", 100*(1 - z$P_loss[nrow(z)]), 95, 100, "%")
dose0 <- aps_rates("untreated", years = 2, events = .ev_daily(0, "WARF_GUT", 730))
chk("X6", "a zero dose equals no treatment (events per 100 py)",
    abs(dose0$thrombosis - g("untreated","thrombosis")), 0, 1e-3, "",
    "difference is solver noise only")

cat("\n", strrep("=", 78), "\n", sep = "")
cat(sprintf("%d checks: %d PASS, %d FAIL\n", PASS + FAIL, PASS, FAIL))
res <- bind_rows(RESULTS)
if (FAIL > 0) {
  cat("\nFailures:\n"); print(res[!res$ok, ], right = FALSE)
}
write.csv(res, "aps_validation_checks.csv", row.names = FALSE)
cat(strrep("=", 78), "\n", sep = "")
if (!interactive()) quit(status = if (FAIL > 0) 1 else 0)
