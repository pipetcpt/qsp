## ded_calibration_checks.R — v2.0 calibration / validation suite for the DED model
## Run:  Rscript ded_calibration_checks.R     (writes ded_calibration_results.csv)
## Every check prints the published value, the model value and the acceptance band.
## "fit" = used to choose a parameter; "indep" = not used for fitting.
suppressPackageStartupMessages({ library(mrgsolve); library(dplyr) })
source("ded_mrgsolve_model.R")
base <- ded_load()
if (exists("OVR")) base <- param(base, OVR)   # tuning hook

res <- list()
chk <- function(id, what, source, target, model, lo, hi, use) {
  ok <- is.finite(model) && model >= lo && model <= hi
  res[[length(res) + 1]] <<- data.frame(id = id, check = what, source = source, published = target,
                                        model = signif(model, 4), band = sprintf("[%g, %g]", lo, hi),
                                        use = use, pass = ok)
  cat(sprintf("%-4s %-4s %-62s model %9.4g  band [%g, %g]  (%s)\n", if (ok) "PASS" else "FAIL",
              id, what, model, lo, hi, target))
}

## ---------- trial phenotypes (representative patients) ----------
PH <- list(
  healthy = list(MGD_SEV = 0,    ADDE_SEV = 0),
  mgd     = list(MGD_SEV = 0.75, ADDE_SEV = 0.10),   # GOBI / MOJAVE: TBUT <=5, Schirmer >=5
  mixed   = list(MGD_SEV = 0.40, ADDE_SEV = 0.28),   # OPUS-2/3, Cequa, DREAM
  adde    = list(MGD_SEV = 0.30, ADDE_SEV = 0.40),   # ONSET-2, Takamura (Schirmer <=10)
  sjogren = list(MGD_SEV = 0.30, ADDE_SEV = 0.40, AUTO = 1)
)
mk <- function(ph, ...) do.call(ded_init, c(list(base), ph, list(...)))
visit <- function(df, var, day) mean(df[[var]][df$time > 24*(day-1) & df$time <= 24*day])
arm <- function(m, reg, days, extra = list(), trial = 1) ded_run(m, reg, dur_d = days, delta = 0.5, extra = extra, trial = trial)

## ---------- 1. phenotypes and untreated steady state ----------
mh <- mk(PH$healthy); dh <- arm(mh, "none", 2, trial = 0)
mm <- mk(PH$mgd);     dm <- arm(mm, "none", 2, trial = 0)
ma <- mk(PH$adde);    da <- arm(ma, "none", 2, trial = 0)
ms <- mk(PH$sjogren); ds <- arm(ms, "none", 2, trial = 0)
mx <- mk(PH$mixed);   dx <- arm(mx, "none", 2, trial = 0)
chk("P1", "healthy tear flow (uL/min)", "Tomlinson 2009", "1.03 +/- 0.39", dh$Flow[1], 0.9, 1.15, "fit")
chk("P2", "healthy evaporation (uL/min)", "Tomlinson 2009", "0.14 +/- 0.07", dh$Evap[1], 0.12, 0.16, "fit")
chk("P3", "ADDE tear flow (uL/min)", "Tomlinson 2009", "0.40 +/- 0.10", da$Flow[1], 0.30, 0.50, "indep")
chk("P4", "evaporative (MGD) evaporation (uL/min)", "Tomlinson 2009", "0.26 +/- 0.16", dm$Evap[1], 0.20, 0.35, "indep")
chk("P5", "healthy tear osmolarity (mOsm/L)", "Lemp 2011", "302 +/- 8", dh$OSM[1], 298, 306, "fit")
chk("P6", "mild-moderate DED osmolarity (mOsm/L)", "Lemp 2011", "315 +/- 10; cut-off 308-315", dx$OSM[1], 308, 325, "indep")
chk("P7", "severe (Sjogren) osmolarity (mOsm/L)", "Lemp 2011", "336 +/- 22", ds$OSM[1], 325, 350, "indep")
chk("P8", "healthy tear MMP-9 (ng/mL)", "Chotikavanich 2009", "8.39 +/- 4.70", dh$MMP9[1], 7, 10, "fit")
chk("P9", "moderate DED MMP-9 above point-of-care cut-off (ng/mL)", "Sambursky 2013", ">= 40 positive", dx$MMP9[1], 40, 120, "indep")
chk("P10", "severe (Sjogren) MMP-9 (ng/mL)", "Chotikavanich 2009", "DTS3-4: ~100-381", ds$MMP9[1], 100, 450, "indep")
chk("P11", "MGD phenotype TBUT (s), GOBI entry <=5", "Tauber 2023 (GOBI)", "<= 5 s", dm$TBUT_s[1], 2, 5, "fit")
chk("P12", "MGD phenotype Schirmer (mm), GOBI entry >=5", "Tauber 2023 (GOBI)", ">= 5 mm", dm$Schirmer[1], 5, 20, "indep")
chk("P13", "ADDE phenotype Schirmer (mm), entry <=10", "Wirta 2022 (ONSET-2)", "<= 10 mm", da$Schirmer[1], 2, 10, "indep")
chk("P14", "healthy OSDI (normal 0-12)", "Schiffman 2000", "0-12", dh$OSDI[1], 0, 12, "indep")
chk("P15", "mixed DED OSDI (DREAM enrolment 25-80)", "DREAM 2018", "25-80; mean ~42", dx$OSDI[1], 30, 60, "fit")
chk("P16", "trial-population eye-dryness VAS (entry >=40)", "Tauber 2015 (OPUS-2)", ">= 40", dx$EDS[1], 50, 85, "indep")
chk("P17", "mixed DED tCFS (NEI 0-15)", "Tauber 2023 (GOBI entry 4-11)", "4-11", dx$tCFS[1], 4, 11, "indep")

## drift over one year untreated for 5 phenotypes
drift <- sapply(list(mh, mm, ma, ms, mx), function(m) {
  d <- ded_run(m, "none", 365, delta = 24*365, trial = 0)
  max(abs(unlist(d[2, DED_STATES_PD]) / unlist(d[1, DED_STATES_PD]) - 1))
})
chk("S1", "max relative drift of 12 PD states over 1 y untreated (5 phenotypes)", "steady state", "0", max(drift), 0, 1e-6, "indep")

d0 <- mrgsim(base, end = 24*365, delta = 24*365) %>% as.data.frame()   # default $INIT, no pre-equilibration
chk("S2", "default initial values are the steady state (max drift, 1 y)", "steady state", "0",
    max(abs(unlist(d0[2, DED_STATES_PD]) / unlist(d0[1, DED_STATES_PD]) - 1)), 0, 1e-4, "indep")

## ---------- 2. PK ----------
mv <- param(mh, TRIAL = 0)
pk <- as.data.frame(mrgsim(mv, events = ev(cmt = "VAR_N", amt = 120), end = 72, delta = 0.05))
chk("K1", "varenicline 0.12 mg nasal Cmax (ng/mL)", "Nau 2021", "0.34", max(pk$Cp_VAR), 0.28, 0.40, "fit")
chk("K2", "varenicline nasal Tmax (h)", "Nau 2021", "2.0 (median)", pk$time[which.max(pk$Cp_VAR)], 1.5, 3.0, "fit")
dc <- arm(mh, "csa05", 14, trial = 0)
tr <- min(dc$Ctis_CSA[dc$time > 24*13])
chk("K3", "CsA 0.05% BID tissue trough (ug/g), >= immunomodulatory 0.236", "Tang-Liu 2005", ">= 0.236", tr, 0.236, 2.0, "fit")

## ---------- 3. trials ----------

## GOBI / MOJAVE (MGD): PFHO QID vs hypotonic saline QID
g_act <- arm(mm, "pfho", 57); g_veh <- arm(mm, "saline_qid", 57)
b0 <- function(df, v) df[[v]][1]
dtc_a <- visit(g_act, "tCFS", 57) - b0(g_act, "tCFS"); dtc_v <- visit(g_veh, "tCFS", 57) - b0(g_veh, "tCFS")
ded_a <- visit(g_act, "EDS", 57) - b0(g_act, "EDS");  ded_v <- visit(g_veh, "EDS", 57) - b0(g_veh, "EDS")
chk("T1", "GOBI tCFS treatment difference wk 8", "Tauber 2023", "-0.97 (-1.40, -0.55)", dtc_a - dtc_v, -1.40, -0.55, "fit")
chk("T2", "GOBI VAS dryness treatment difference wk 8", "Tauber 2023", "-7.6 (-11.8, -3.4)", ded_a - ded_v, -11.8, -3.4, "fit")
chk("T3", "MOJAVE saline-arm tCFS change wk 8", "Sheppard 2023", "-1.1", dtc_v, -1.6, -0.6, "fit")
chk("T4", "MOJAVE saline-arm VAS dryness change wk 8", "Sheppard 2023", "-19.2", ded_v, -25, -14, "fit")
chk("T5", "MOJAVE PFHO-arm tCFS change wk 8", "Sheppard 2023", "-2.3 (TE -1.2, -1.7 to -0.8)", dtc_a, -2.9, -1.6, "indep")
chk("T6", "MOJAVE PFHO-arm VAS dryness change wk 8", "Sheppard 2023", "-29.4 (TE -10.2)", ded_a, -35, -24, "indep")
w2 <- (visit(g_act, "tCFS", 15) - b0(g_act, "tCFS")) - (visit(g_veh, "tCFS", 15) - b0(g_veh, "tCFS"))
chk("T7", "GOBI tCFS treatment difference wk 2", "Tauber 2023", "-0.6 (-0.9, -0.2)", w2, -0.9, -0.2, "indep")
w2e <- (visit(g_act, "EDS", 15) - b0(g_act, "EDS")) - (visit(g_veh, "EDS", 15) - b0(g_veh, "EDS"))
chk("T8", "GOBI VAS dryness treatment difference wk 2", "Tauber 2023", "-4.7 (-8.2, -1.2)", w2e, -8.2, -1.2, "indep")

## OPUS-2 / OPUS-3 (mixed): lifitegrast BID vs vehicle BID
o_act <- arm(mx, "lif", 84); o_veh <- arm(mx, "vehicle_bid", 84)
teE <- function(d) -((visit(o_act, "EDS", d) - b0(o_act, "EDS")) - (visit(o_veh, "EDS", d) - b0(o_veh, "EDS")))
chk("T9", "OPUS-2/3 eye-dryness treatment effect day 84 (improvement)", "Tauber 2015; Holland 2017", "12.61 (8.5-16.7); 7.16 (3.0-11.3)", teE(84), 5, 14, "fit")
chk("T10", "OPUS-3 eye-dryness treatment effect day 14", "Holland 2017", "7.85 (4.33-11.37)", teE(14), 4.33, 11.37, "indep")
teC <- (visit(o_act, "tCFS", 84) - b0(o_act, "tCFS")) - (visit(o_veh, "tCFS", 84) - b0(o_veh, "tCFS"))
chk("T11", "OPUS-2 corneal staining treatment difference d84 (NEI 0-15)", "Tauber 2015", "no difference (inferior 0.03 on 0-4)", teC, -0.8, 0.1, "indep")

## Cequa (Goldberg 2019, mixed): responders >=10 mm Schirmer at d84 (quadrature over lacrimal reserve)
SIG_D <- 6.8   # SD of a Schirmer change from two noisy tests (mm); chosen so vehicle gives ~9 %
gh <- list(z = c(-2.651961, -1.673552, -0.816288, 0, 0.816288, 1.673552, 2.651961),
           w = c(0.000971781, 0.054515583, 0.425607253, 0.810264618, 0.425607253, 0.054515583, 0.000971781) / sqrt(pi))
gh$z <- gh$z * sqrt(2)
resp <- function(ph, act, veh, day, ea = list(), om = 0.6, measure = function(d, day) visit(d, "Schirmer", day)) {
  pa <- pv <- 0; da <- dv <- 0
  for (k in seq_along(gh$z)) {
    p <- ph; p$ADDE_SEV <- plogis(qlogis(ph$ADDE_SEV) + om*gh$z[k])
    m <- mk(p)
    A <- arm(m, act, day, ea); V <- arm(m, veh, day)
    dA <- measure(A, day) - A$Schirmer[1]; dV <- measure(V, day) - V$Schirmer[1]
    pa <- pa + gh$w[k]*pnorm((dA - 10)/SIG_D); pv <- pv + gh$w[k]*pnorm((dV - 10)/SIG_D)
    da <- da + gh$w[k]*dA; dv <- dv + gh$w[k]*dV
  }
  c(pa = 100*pa, pv = 100*pv, da = da, dv = dv)
}
rc <- resp(PH$mixed, "csa09", "vehicle_bid", 84, ea = list(FA_CEQ = 1.5))
chk("T12", "Cequa >=10 mm Schirmer responders d84, vehicle (%)", "Goldberg 2019", "9.2", rc["pv"], 7, 11.5, "fit")
chk("T13", "Cequa >=10 mm Schirmer responders d84, CsA 0.09% (%)", "Goldberg 2019", "16.6", rc["pa"], 13.5, 20, "fit")
c_act <- arm(mx, "csa09", 84, list(FA_CEQ = 1.5))
cE <- -((visit(c_act, "EDS", 84) - b0(c_act, "EDS")) - (visit(o_veh, "EDS", 84) - b0(o_veh, "EDS")))
chk("T14", "Cequa symptom treatment effect d84 (VAS points)", "Goldberg 2019", "no separation (~30 % fall in both)", cE, -3, 5, "indep")
cC <- (visit(c_act, "tCFS", 84) - b0(c_act, "tCFS")) - (visit(o_veh, "tCFS", 84) - b0(o_veh, "tCFS"))
chk("T15", "Cequa corneal staining treatment difference d84", "Goldberg 2019", "significant improvement", cC, -2, -0.2, "indep")
vs <- (visit(o_veh, "EDS", 84) - b0(o_veh, "EDS")) / b0(o_veh, "EDS")
chk("T16", "Cequa vehicle-arm symptom change d84 (fraction)", "Goldberg 2019", "~ -30 %", vs, -0.40, -0.20, "indep")

## Sall 2000: CsA 0.05 vs 0.1 % - no dose response; CsA 0.05 % at 6 months
r05 <- resp(PH$mixed, "csa05", "vehicle_bid", 182)
d10 <- local({ r <- resp(PH$mixed, "csa05", "vehicle_bid", 182, ea = list(FA_CSA = 0.008)); r["pa"] - r05["pa"] })
chk("T17", "CsA 0.05% 6-mo responder excess over vehicle (pct points)", "Sall 2000", "significant Schirmer benefit", r05["pa"] - r05["pv"], 4, 15, "indep")
chk("T18", "CsA 0.1% minus 0.05% responders at 6 mo (pct points)", "Sall 2000", "no dose-response", d10, -3, 3, "indep")
c6 <- arm(mx, "csa05", 182)
chk("T19", "goblet-cell density after 6 mo CsA (fold baseline)", "Kunert 2002", "increase (P<0.05)", visit(c6, "GC", 182) / c6$GC[1], 1.05, 1.6, "indep")
ons <- (visit(c6, "Schirmer", 28) - c6$Schirmer[1]) / (visit(c6, "Schirmer", 182) - c6$Schirmer[1])
chk("T20", "CsA Schirmer gain at 4 wk as fraction of 6-mo gain (slow onset)", "Sall 2000; Jones 2017", "months to effect", ons, 0, 0.5, "indep")

## ONSET-2 (ADDE): varenicline BID vs vehicle spray, Schirmer 15 min after the in-office dose on day 28
acute <- function(d, day) { t0 <- 24*(day-1); approx(d$time, d$Schirmer, t0 + 0.25)$y }
ro <- resp(PH$adde, "var", "nasal_veh", 28, measure = acute)
chk("T21", "ONSET-2 >=10 mm Schirmer responders wk 4, vehicle spray (%)", "Wirta 2022", "27.8", ro["pv"], 22, 33, "fit")
chk("T22", "ONSET-2 >=10 mm Schirmer responders wk 4, varenicline 0.06 mg (%)", "Wirta 2022", "47.3-49.2", ro["pa"], 42, 55, "fit")

## Takamura 2012 (ADDE): diquafosol 6x/day vs hyaluronate 0.1 % 6x/day, tCFS at wk 4
t_d <- arm(ma, "dqs", 28); t_h <- arm(ma, "ha", 28, list(K_LUB = 1.5, OSM_VEH = 290))
dd <- (visit(t_d, "tCFS", 28) - b0(t_d, "tCFS")) - (visit(t_h, "tCFS", 28) - b0(t_h, "tCFS"))
chk("T23", "diquafosol minus hyaluronate tCFS change wk 4", "Takamura 2012", "-0.03 (non-inferior)", dd, -0.5, 0.5, "indep")
chk("T24", "diquafosol tCFS change wk 4 (improves)", "Takamura 2012", "improvement in both arms", visit(t_d, "tCFS", 28) - b0(t_d, "tCFS"), -4, -0.5, "indep")

## Korenfeld 2021: loteprednol 0.25 % QID 2 wk - IOP
l_t <- arm(mx, "le", 42)
chk("T25", "loteprednol 2 wk mean IOP rise (mmHg), typical patient", "Korenfeld 2021", "IOP events 0.6 % vs 0.2 %", visit(l_t, "IOP", 14) - 15, 0, 1, "indep")
l_hr <- arm(mx, "le", 42, list(STEROID_RESP = 6))
chk("T26", "loteprednol 2 wk IOP rise in a high responder (mmHg)", "Korenfeld 2021", "rare >5 mmHg", visit(l_hr, "IOP", 14) - 15, 1.5, 5, "indep")
chk("T27", "MMP-9 fall during loteprednol (fraction of baseline, day 14)", "Jones 2017 (DEWS II)", "rapid anti-inflammatory (qualitative)", visit(l_t, "MMP9", 14) / l_t$MMP9[1], 0.1, 0.8, "indep")
chk("T28", "MMP-9 4 wk after stopping loteprednol (fraction of baseline)", "Jones 2017 (DEWS II)", "pulse only; returns", visit(l_t, "MMP9", 42) / l_t$MMP9[1], 0.85, 1.05, "indep")

## DREAM 2018 (mixed): placebo capsules, OSDI change at 12 months (no drops)
dr <- ded_run(mx, "none", 365, delta = 24, trial = 1)
chk("T29", "DREAM placebo-arm OSDI change at 12 mo", "DREAM 2018", "-12.5", dr$OSDI[nrow(dr)] - dr$OSDI[1], -17, -8, "fit")
chk("T30", "DREAM: no drug in model changes signs at 12 mo (tCFS change)", "DREAM 2018", "0.1 (-0.2, 0.4)", dr$tCFS[nrow(dr)] - dr$tCFS[1], -0.2, 0.2, "indep")

out <- do.call(rbind, res)
write.csv(out, "ded_calibration_results.csv", row.names = FALSE)
cat(sprintf("\n%d/%d checks pass (%d fit, %d independent)\n", sum(out$pass), nrow(out),
            sum(out$use == "fit"), sum(out$use == "indep")))
