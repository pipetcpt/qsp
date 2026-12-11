## ============================================================================
##  Anemia of CKD (ACKD) QSP model — validation suite
##  ---------------------------------------------------------------------------
##  Run:  Rscript ackd_validation.R        (from the anemia-of-ckd/ directory)
##  Writes: ackd_calibration.csv, and prints a PASS/FAIL table.
##
##  Every target below is a published value; the source column gives the trial
##  or label. Checks marked [structure] test the mathematics (steady state,
##  mass balance, no NaN), not the clinical calibration.
## ============================================================================
suppressPackageStartupMessages({library(mrgsolve); library(dplyr)})

ACKD_model <- function(dir = ".") {
  f <- file.path(dir, "ackd_mrgsolve_model.R")
  stopifnot(file.exists(f))
  tmp <- file.path(tempdir(), "ackd.cpp"); file.copy(f, tmp, overwrite = TRUE)
  mread("ackd", project = tempdir(), soloc = tempdir(), quiet = TRUE)
}

TIW <- 7 / 3
EPO_PK <- list(KA_ESA = 0.90, F_ESA = 0.30, KEL_ESA = 1.800)
DAR_PK <- list(KA_ESA = 0.40, F_ESA = 0.45, KEL_ESA = 0.650, VM_ESA = 0.05)
MPG_PK <- list(KA_ESA = 0.40, F_ESA = 0.55, KEL_ESA = 0.124, VM_ESA = 0.03)
ROX_PK <- list(KA_PHI = 3.0,  F_PHI = 0.85, KEL_PHI = 0.55)
ND  <- list(EGFR0 = 20, DIALYSIS = 0)
HD  <- list(EGFR0 = 8,  DIALYSIS = 1)

sim <- function(mod, p, e, end = 365, delta = 1)
  mod %>% param(p) %>% mrgsim(events = e, end = end, delta = delta) %>% as.data.frame()
at  <- function(o, t, v) o[which.min(abs(o$time - t)), v]
ev0 <- ev(amt = 0, cmt = "ESA_SC")

## ---------------------------------------------------------------- check table
.R <- new.env(); .R$rows <- list()
chk <- function(id, what, target, value, ok, source, unit = "") {
  .R$rows[[length(.R$rows) + 1]] <- data.frame(
    id = id, check = what, target = target,
    value = if (is.numeric(value)) format(signif(value, 4)) else as.character(value),
    unit = unit, verdict = if (isTRUE(ok)) "PASS" else "FAIL", source = source,
    stringsAsFactors = FALSE)
  invisible(NULL)
}

ACKD_validate <- function(dir = ".") {
  mod <- ACKD_model(dir)

  ## ======================================================= 1. structure ======
  ## 1.1-1.4 the self-calibrated baseline must be a genuine fixed point
  for (nm in c("CKD G4", "inflamed (IL6x4)", "iron-poor", "ESKD on HD")) {
    p <- switch(nm,
      "CKD G4"           = c(ND, list(EGFR_SLOPE = 0)),
      "inflamed (IL6x4)" = c(ND, list(EGFR_SLOPE = 0, IL6_DRIVE = 4)),
      "iron-poor"        = c(ND, list(EGFR_SLOPE = 0, TSAT0 = 14, FERRITIN0 = 70, HEPC_BASE = 110)),
      "ESKD on HD"       = c(HD, list(EGFR_SLOPE = 0, DIAL_FE_LOSS = 0, BLOODLOSS = 0.0005 - 0.0035)))
    o <- sim(mod, p, ev0, end = 3650, delta = 365)
    d <- max(abs(o$Hemoglobin - o$Hemoglobin[1]))
    chk("S1", paste0("baseline stationary over 10 y — ", nm), "< 0.02", d, d < 0.02,
        "[structure]", "g/dL drift")
  }
  ## 1.5 no NaN over a 20-year run with eGFR falling to the floor
  o <- sim(mod, ND, ev0, end = 7300, delta = 30)
  chk("S2", "20-year run finite (eGFR floor)", "no NaN",
      ifelse(any(!is.finite(as.matrix(o[, c("Hemoglobin","Hepcidin","REP_pool")]))), "NaN", "finite"),
      all(is.finite(o$Hemoglobin)), "[structure]")
  chk("S3", "eGFR stops at EGFR_FLOOR", ">= 5", min(o$eGFR_ml_min), min(o$eGFR_ml_min) >= 4.99,
      "[structure]", "mL/min/1.73m2")
  ## 1.6 iron mass balance of the non-dialysis baseline
  o1 <- sim(mod, c(ND, list(EGFR_SLOPE = 0)), ev0, end = 365, delta = 1)
  dstore <- at(o1, 365, "Storage_iron_mg") - at(o1, 0, "Storage_iron_mg")
  chk("S4", "closed iron balance, untreated non-dialysis (1 y)", "|d store| < 5",
      dstore, abs(dstore) < 5, "[structure]", "mg")
  ## 1.7 dialysis patient must LOSE iron (the premise of IV iron in HD)
  o2 <- sim(mod, c(HD, list(EGFR_SLOPE = 0)), ev0, end = 365, delta = 1)
  dstore2 <- at(o2, 365, "Storage_iron_mg") - at(o2, 0, "Storage_iron_mg")
  chk("S5", "untreated HD drains stores (1.5 mg/day circuit loss)", "-300 to -700",
      dstore2, dstore2 < -300 && dstore2 > -700, "PIVOTAL rationale", "mg/year")

  ## ============================================================== 2. PK ======
  pk1 <- function(p) {
    s <- sim(mod, c(ND, p), ev(amt = 1, cmt = "ESA_SC"), end = 40, delta = 0.02)
    tmax <- s$time[which.max(s$ESA_conc)]; cmax <- max(s$ESA_conc)
    i <- which(s$time > tmax & s$ESA_conc <= cmax / 2)[1]
    c(tmax = tmax * 24, thalf = (s$time[i] - tmax) * 24)
  }
  a <- pk1(EPO_PK)
  chk("PK1", "epoetin alfa SC tmax", "8-24", a["tmax"], a["tmax"] >= 8 && a["tmax"] <= 24, "label / Cheung 2001", "h")
  chk("PK2", "epoetin alfa SC apparent t1/2", "16-27", a["thalf"], a["thalf"] >= 16 && a["thalf"] <= 27, "label", "h")
  b <- pk1(DAR_PK)
  chk("PK3", "darbepoetin SC tmax", "34-72", b["tmax"], b["tmax"] >= 34 && b["tmax"] <= 72, "label", "h")
  chk("PK4", "darbepoetin SC apparent t1/2", "35-60", b["thalf"], b["thalf"] >= 35 && b["thalf"] <= 60, "label", "h")
  cc <- pk1(MPG_PK)
  chk("PK5", "MPG-epoetin beta SC tmax", "48-120", cc["tmax"], cc["tmax"] >= 48 && cc["tmax"] <= 120, "label", "h")
  chk("PK6", "MPG-epoetin beta SC apparent t1/2", ">= 100", cc["thalf"], cc["thalf"] >= 100, "label", "h")
  ## Cheung 2001: 40 000 IU q.w. vs 150 IU/kg t.i.w. (70 kg) — Cmax x6, AUC168 x3
  wk <- function(o, t0, t1) { s <- o[o$time >= t0 & o$time <= t1, ]
    c(max(s$ESA_conc), sum(diff(s$time) * head(s$ESA_conc, -1))) }
  A <- wk(sim(mod, c(ND, EPO_PK), ev(amt = 1, cmt = "ESA_SC", ii = TIW, addl = 12), 30, 0.02), 21, 28.001)
  B <- wk(sim(mod, c(ND, EPO_PK), ev(amt = 40000/(150*70), cmt = "ESA_SC", ii = 7, addl = 4), 30, 0.02), 21, 28.001)
  chk("PK7", "Cmax ratio, 40 000 IU q.w. / 150 U/kg t.i.w.", "6 (>=4)", B[1]/A[1], B[1]/A[1] >= 4, "Cheung 2001 PMID 11599659", "x")
  chk("PK8", "AUC(0-168) ratio, same comparison", "3 (>=2)", B[2]/A[2], B[2]/A[2] >= 2, "Cheung 2001 PMID 11599659", "x")

  ## ====================================================== 3. natural history =
  o <- sim(mod, ND, ev0, end = 1825, delta = 5)
  chk("NH1", "endogenous EPO inappropriately normal at Hb < 10", "5-25",
      at(o, 0, "EPO_endogenous"), at(o, 0, "EPO_endogenous") >= 5 && at(o, 0, "EPO_endogenous") <= 25,
      "Mercadal 2012 PMID 22096037 / Artunc 2007 PMID 17556407", "mIU/mL")
  dHb5 <- at(o, 1825, "Hemoglobin") - at(o, 0, "Hemoglobin")
  chk("NH2", "untreated Hb falls as eGFR declines (5 y)", "-0.2 to -1.5", dHb5,
      dHb5 < -0.2 && dHb5 > -1.5, "Astor 2002 / Mercadal 2012", "g/dL")
  chk("NH3", "hepcidin rises as renal clearance is lost", "> baseline",
      at(o, 1825, "Hepcidin"), at(o, 1825, "Hepcidin") > at(o, 0, "Hepcidin"),
      "Zaritsky 2009 PMID 19406957", "ng/mL")

  ## ================================================================ 4. ESA ===
  corr <- sim(mod, c(ND, EPO_PK, list(ESA_WK_UKG = 450)),
              ev(amt = 1, cmt = "ESA_SC", ii = TIW, addl = 300), end = 365)
  d12 <- at(corr, 84, "Hemoglobin") - 9.5
  chk("ESA1", "epoetin 150 U/kg TIW, dHb at 12 weeks", "+1.5 to +4", d12, d12 >= 1.5 && d12 <= 4,
      "Eschbach 1987 PMID 3537801 / CHOIR", "g/dL")
  rp <- max(corr$Reticulocyte_pct); rt <- corr$time[which.max(corr$Reticulocyte_pct)]
  chk("ESA2", "reticulocyte peak after starting an ESA", "2-6 %", rp, rp >= 2 && rp <= 6,
      "Eschbach 1987 / Krzyzanski 2007", "%")
  chk("ESA3", "reticulocyte peak timing", "10-35 d", rt, rt >= 10 && rt <= 35, "Krzyzanski 2007", "d")
  mnt <- sim(mod, c(ND, EPO_PK, list(ESA_WK_UKG = 135)),
             ev(amt = 0.30, cmt = "ESA_SC", ii = TIW, addl = 300), end = 365)
  hb1 <- at(mnt, 365, "Hemoglobin")
  chk("ESA4", "epoetin ~135 U/kg/week (usual maintenance) Hb at 1 y", "10.0-11.5", hb1,
      hb1 >= 10 && hb1 <= 11.5, "KDIGO 2012 target band", "g/dL")
  ## functional iron deficiency unmasked by an ESA
  dferr <- at(corr, 365, "Ferritin") - at(corr, 0, "Ferritin")
  dhepc <- 100 * (min(corr$Hepcidin[corr$time <= 180]) - 60) / 60
  chk("ESA5", "ESA drains stores (ferritin falls)", "< -20", dferr, dferr < -20,
      "Eschbach 1987 / Ashby 2009 PMID 19212416", "ng/mL")
  chk("ESA6", "ESA suppresses hepcidin via erythroferrone (nadir, 6 months)", "-25 to -75 %", dhepc,
      dhepc <= -25 && dhepc >= -75, "Kautz 2014 PMID 24880340 / Ashby 2009", "%")
  ## overshoot and the safety signal (Normal Hematocrit / CHOIR / TREAT)
  ## Normal Hematocrit / CHOIR high arm: ~450 U/kg/week with iron support (Hct 42 target)
  over <- sim(mod, c(ND, EPO_PK), ev(amt = 1.0, cmt = "ESA_SC", ii = TIW, addl = 300) +
                ev(amt = 300, cmt = "FE_IV", ii = 28, addl = 13), end = 365)
  chk("ESA7", "Hb-normalisation dose overshoots the band", "13-17", max(over$Hemoglobin),
      max(over$Hemoglobin) > 13 && max(over$Hemoglobin) < 17, "Besarab 1998 PMID 9718377 / Singh 2006 PMID 17108343", "g/dL")
  hz <- at(over, 365, "Thrombotic_hazard") / at(mnt, 365, "Thrombotic_hazard")
  chk("ESA8", "thrombotic hazard, normalisation vs maintenance", "> 2", hz, hz > 2,
      "Besarab 1998 / Pfeffer 2009 PMID 19880844", "x")
  chk("ESA9", "ESA raises mean arterial pressure", "+3 to +25 %",
      100 * (max(over$MAP_mmHg) - 95) / 95,
      100 * (max(over$MAP_mmHg) - 95) / 95 >= 3 && 100 * (max(over$MAP_mmHg) - 95) / 95 <= 25,
      "Besarab 1998 / label", "%")
  ## stopping an ESA: Hb falls back with the red-cell lifespan, hepcidin rebounds
  stop1 <- sim(mod, c(ND, EPO_PK), ev(amt = 1, cmt = "ESA_SC", ii = TIW, addl = floor(120/TIW)), end = 365)
  back <- at(stop1, 365, "Hemoglobin") - 9.5
  chk("ESA10", "Hb returns to baseline ~9 months after stopping", "|d| < 0.5", back,
      abs(back) < 0.5, "Fishbane 2005 PMID 16105069 (Hb cycling)", "g/dL")
  chk("ESA11", "hepcidin rebounds above baseline after ESA withdrawal", "> 60",
      max(stop1$Hepcidin[stop1$time > 150]), max(stop1$Hepcidin[stop1$time > 150]) > 60,
      "Kautz 2014 (ERFE collapse)", "ng/mL")

  ## ============================================================ 5. HIF-PHI ===
  rox <- sim(mod, c(ND, ROX_PK), ev(amt = 1, cmt = "PHI_GUT", ii = TIW, addl = 300), end = 365)
  d8 <- at(rox, 56, "Hemoglobin") - 9.5
  chk("PHI1", "roxadustat 100 mg TIW, dHb at 8 weeks", "+1.3 to +2.4 (trial +1.9)", d8,
      d8 >= 1.3 && d8 <= 2.4, "Chen 2019 ND PMID 31340089", "g/dL")
  hp <- 100 * (at(rox, 56, "Hepcidin") - 60) / 60
  chk("PHI2", "roxadustat suppresses hepcidin", "<= -40 %", hp, hp <= -40,
      "Chen 2019 ND (-56 ng/mL)", "%")
  ld <- 100 * (at(rox, 56, "LDL_C") - 100) / 100
  chk("PHI3", "roxadustat lowers LDL-C", "-10 to -30 %", ld, ld <= -10 && ld >= -30,
      "Chen 2019 dialysis PMID 31340116 (LDL -18 mg/dL)", "%")
  tb <- 100 * (at(rox, 56, "TIBC_level") - 250) / 250
  chk("PHI4", "roxadustat raises transferrin/TIBC", "+8 to +30 %", tb, tb >= 8 && tb <= 30,
      "Chen 2019 dialysis (transferrin +0.43 g/L)", "%")
  ## HIF-PHIs work at near-physiological EPO; ESAs do not
  epo_phi <- max(rox$EPO_total_equiv); epo_esa <- max(corr$EPO_total_equiv)
  chk("PHI5", "HIF-PHI EPO peak is a small multiple of baseline", "< 15x",
      epo_phi / at(rox, 0, "EPO_endogenous"), epo_phi / at(rox, 0, "EPO_endogenous") < 15,
      "Besarab 2015 / Provenzano 2016", "x")
  chk("PHI6", "ESA EPO peak far exceeds the HIF-PHI peak", "> 2x",
      epo_esa / epo_phi, epo_esa / epo_phi > 2, "Chen 2019 / Macdougall 1999", "x")
  ## daprodustat in au-equivalents reproduces a comparable Hb rise (ASCEND-ND)
  dap <- sim(mod, c(ND, list(KA_PHI = 6.0, F_PHI = 0.65, KEL_PHI = 3.50)),
             ev(amt = 3.0, cmt = "PHI_GUT", ii = 1, addl = 364), end = 365)
  dd <- at(dap, 182, "Hemoglobin") - 9.5
  chk("PHI7", "daprodustat 4 mg/day (= 3 au/day), dHb at 6 months", "+1 to +3", dd,
      dd >= 1 && dd <= 3, "ASCEND-ND PMID 34739196", "g/dL")

  ## ================================================================ 6. iron ==
  po <- sim(mod, ND, ev(amt = 65, cmt = "FE_GUT", ii = 1, addl = 364), end = 365)
  chk("FE1", "oral iron alone barely moves Hb in advanced CKD", "|dHb| < 0.6",
      at(po, 365, "Hemoglobin") - 9.5, abs(at(po, 365, "Hemoglobin") - 9.5) < 0.6,
      "Rozen-Zvi 2008 PMID 18585835 / FIND-CKD PMID 24891437", "g/dL")
  chk("FE2", "oral iron still loads stores (hepcidin-capped absorption)", "ferritin +100 to +500",
      at(po, 365, "Ferritin") - 147, at(po, 365, "Ferritin") - 147 > 100 &&
      at(po, 365, "Ferritin") - 147 < 500, "Moretti 2015 PMID 26289639", "ng/mL")
  ## PIVOTAL: proactive IV iron is ESA-sparing at the same Hb
  iv <- sim(mod, c(HD, EPO_PK, list(FCM_FLAG = 0)),
            ev(amt = 1, cmt = "ESA_SC", ii = TIW, addl = 300) +
            ev(amt = 400, cmt = "FE_IV", ii = 28, addl = 13), end = 365)
  noiv <- sim(mod, c(HD, EPO_PK, list(FCM_FLAG = 0)),
              ev(amt = 1, cmt = "ESA_SC", ii = TIW, addl = 300), end = 365)
  chk("FE3", "proactive IV iron raises Hb at the same ESA dose (HD)", "> +0.5",
      at(iv, 365, "Hemoglobin") - at(noiv, 365, "Hemoglobin"),
      at(iv, 365, "Hemoglobin") - at(noiv, 365, "Hemoglobin") > 0.5,
      "PIVOTAL PMID 30365356", "g/dL")
  chk("FE4", "proactive IV iron arm runs a high ferritin", "400-1000",
      at(iv, 365, "Ferritin"), at(iv, 365, "Ferritin") >= 400 && at(iv, 365, "Ferritin") <= 1000,
      "PIVOTAL (proactive arm ferritin ~650)", "ng/mL")
  ## FCM -> FGF23 -> hypophosphatemia (PHOSPHARE-IDA)
  fcm <- sim(mod, c(ND, list(FCM_FLAG = 1)), ev(amt = 750, cmt = "FE_IV", ii = 7, addl = 1), end = 84)
  chk("FE5", "FCM 750 mg x2 causes hypophosphatemia", "< 2.0", min(fcm$Phosphate),
      min(fcm$Phosphate) < 2.0, "Wolf 2020 PMID 32016310", "mg/dL")
  chk("FE6", "phosphate nadir timing", "7-21 d", fcm$time[which.min(fcm$Phosphate)],
      fcm$time[which.min(fcm$Phosphate)] >= 7 && fcm$time[which.min(fcm$Phosphate)] <= 21,
      "Wolf 2020", "d")
  chk("FE7", "phosphate recovers by 8-12 weeks", "> 3.5", at(fcm, 84, "Phosphate"),
      at(fcm, 84, "Phosphate") > 3.5, "Wolf 2020", "mg/dL")
  fdi <- sim(mod, c(ND, list(FCM_FLAG = 0)), ev(amt = 750, cmt = "FE_IV", ii = 7, addl = 1), end = 84)
  chk("FE8", "ferric derisomaltose (FCM_FLAG = 0) does not cause it", "> 4.0",
      min(fdi$Phosphate), min(fdi$Phosphate) > 4.0,
      "Wolf 2020 / Kassianides 2024 PMID 38347520", "mg/dL")
  chk("FE9", "FGF23 rises after FCM but not after FDI", "FCM > FDI",
      max(fcm$FGF23_level) / max(fdi$FGF23_level), max(fcm$FGF23_level) > 1.5 * max(fdi$FGF23_level),
      "Wolf 2020 / Kassianides 2024", "x")

  ## ====================================================== 7. hyporesponse ====
  infl <- sim(mod, c(ND, EPO_PK, list(IL6_DRIVE = 4)),
              ev(amt = 1, cmt = "ESA_SC", ii = TIW, addl = 300), end = 365)
  chk("HR1", "inflamed patient gains less Hb at a MATCHED ESA dose", "< correction arm",
      at(infl, 365, "Hemoglobin"), at(infl, 365, "Hemoglobin") < at(corr, 365, "Hemoglobin") - 0.3,
      "Macdougall 2002 PMID 12386257 / Kalantar-Zadeh 2009", "g/dL")
  esc <- sim(mod, c(ND, EPO_PK, list(IL6_DRIVE = 4)),
             ev(amt = 3, cmt = "ESA_SC", ii = TIW, addl = 300), end = 365)
  chk("HR2", "escalating the ESA 3x does raise Hb", "> matched arm",
      at(esc, 365, "Hemoglobin") - at(infl, 365, "Hemoglobin"),
      at(esc, 365, "Hemoglobin") > at(infl, 365, "Hemoglobin") + 0.5, "Szczech 2008 PMID 18596733", "g/dL")
  chk("HR3", "...at a higher thrombotic hazard", "> 1.5x",
      at(esc, 365, "Thrombotic_hazard") / at(infl, 365, "Thrombotic_hazard"),
      at(esc, 365, "Thrombotic_hazard") / at(infl, 365, "Thrombotic_hazard") > 1.5,
      "Szczech 2008 / Solomon 2010 PMID 20843249", "x")
  rox_i <- sim(mod, c(ND, ROX_PK, list(IL6_DRIVE = 4)),
               ev(amt = 1, cmt = "PHI_GUT", ii = TIW, addl = 300), end = 365)
  chk("HR4", "HIF-PHI keeps working in the inflamed patient", "dHb > +1",
      at(rox_i, 365, "Hemoglobin") - 9.5, at(rox_i, 365, "Hemoglobin") - 9.5 > 1,
      "Chen 2019 / Provenzano 2021 PMID 33629100", "g/dL")
  chk("HR5", "anti-IL-6 adjunct improves the inflamed ESA response", "> matched arm",
      sim(mod, c(ND, EPO_PK, list(IL6_DRIVE = 4, ANTI_IL6 = 1)),
          ev(amt = 1, cmt = "ESA_SC", ii = TIW, addl = 300), end = 365) %>% at(365, "Hemoglobin"),
      sim(mod, c(ND, EPO_PK, list(IL6_DRIVE = 4, ANTI_IL6 = 1)),
          ev(amt = 1, cmt = "ESA_SC", ii = TIW, addl = 300), end = 365) %>%
        at(365, "Hemoglobin") > at(infl, 365, "Hemoglobin"),
      "Nemeth 2004 PMID 15124018 (IL-6-hepcidin)", "g/dL")

  ## ======================================================== 8. endpoints =====
  chk("EP1", "anemia correction improves FACIT-Fatigue", "+3 to +15",
      at(corr, 365, "FACIT_fatigue") - at(corr, 0, "FACIT_fatigue"),
      at(corr, 365, "FACIT_fatigue") - at(corr, 0, "FACIT_fatigue") >= 3 &&
      at(corr, 365, "FACIT_fatigue") - at(corr, 0, "FACIT_fatigue") <= 15,
      "Finkelstein 2009 PMID 18987300", "points")
  chk("EP2", "anemia correction lowers LV mass index", "< baseline",
      at(mnt, 365, "LVMI_g_m2"), at(mnt, 365, "LVMI_g_m2") < 120,
      "Levin 1999 PMID 10401026 / Foley 1996 PMID 8712222", "g/m2")

  out <- bind_rows(.R$rows)
  .R$rows <- list()
  out
}

if (sys.nframe() == 0) {
  res <- ACKD_validate(".")
  print(res[, c("id", "check", "target", "value", "verdict")], right = FALSE)
  cat(sprintf("\n%d/%d checks PASS\n", sum(res$verdict == "PASS"), nrow(res)))
  write.csv(res, "ackd_calibration.csv", row.names = FALSE)
}
