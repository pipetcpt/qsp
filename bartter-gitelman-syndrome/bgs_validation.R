## =============================================================================
##  bgs_validation.R — calibration and falsification suite for the
##  Bartter / Gitelman QSP model (v2, validated 2026-12-13)
##
##  Run:  Rscript bgs_validation.R
##  Writes bgs_calibration.csv (one row per check) and prints a summary.
##
##  Check types
##    structural : internal consistency (fixed point, mass balance, no NaN)
##    fitted     : a target the v2 parameters were fitted to
##    held-out   : a target NOT used in fitting
##    pk         : drug pharmacokinetics against published values
##    falsifier  : something the model must NOT do
## =============================================================================
suppressMessages({
  library(mrgsolve)
  library(dplyr)
})
if (!exists("bgs")) source("bgs_mrgsolve_model.R")

CHK <- list()
add <- function(id, type, check, model, lo, hi, source) {
  CHK[[length(CHK) + 1]] <<- data.frame(
    id = id, type = type, check = check,
    model = if (is.numeric(model)) round(model, 4) else model,
    lo = lo, hi = hi,
    pass = is.finite(model) && model >= lo && model <= hi,
    source = source, stringsAsFactors = FALSE)
}

ss <- function(pars = list(), days = 2000) {
  o <- as.data.frame(mrgsim(param(bgs, c(list(BW = 60), pars)),
                            end = days, delta = days, hmax = 0.5,
                            maxsteps = 500000))
  o[nrow(o), ]
}
## time-averaged output over the last 500 days (the CLCNKB preset settles into
## a small limit cycle in the volume-renin loop: serum K varies by 0.06 mmol/L)
avg <- function(pars = list(), var = "UNA", days = 2000) {
  o <- as.data.frame(mrgsim(param(bgs, c(list(BW = 60), pars)),
                            end = days, delta = 10, hmax = 0.5, maxsteps = 500000))
  mean(o[[var]][o$time > days - 500])
}
PH <- list(healthy  = list(),
           gitelman = list(FDCT = 0.15),
           bartter3 = list(FTAL = 0.60, FDCT = 0.20),
           bartter2 = list(FTAL = 0.25, FROMKCD = 0.30),
           bartter1 = list(FTAL = 0.10))
S <- lapply(PH, ss)

## -----------------------------------------------------------------------------
## 1. STRUCTURAL
## -----------------------------------------------------------------------------
h0 <- as.data.frame(mrgsim(bgs, end = 1, delta = 1, hmax = 0.1, maxsteps = 200000))
h1 <- as.data.frame(mrgsim(bgs, end = 3650, delta = 3650, hmax = 1, maxsteps = 200000))
add("ST12", "structural", "CLCNKB limit cycle amplitude in serum K over 2000 d (mmol/L)",
    { o <- as.data.frame(mrgsim(param(bgs, list(BW = 60, FTAL = 0.60, FDCT = 0.20)),
             end = 3000, delta = 10, hmax = 0.5, maxsteps = 500000))
      o <- o[o$time > 1000, ]; max(o$CK) - min(o$CK) }, 0, 0.2, "internal")
add("ST1", "structural", "Healthy serum K drift over 10 y (mmol/L)",
    abs(h1$CK[nrow(h1)] - h0$CK[1]), 0, 0.15, "internal")
add("ST2", "structural", "Healthy serum HCO3 drift over 10 y (mmol/L)",
    abs(h1$CHC[nrow(h1)] - h0$CHC[1]), 0, 0.5, "internal")
add("ST3", "structural", "Healthy serum Mg drift over 10 y (mmol/L)",
    abs(h1$CMG[nrow(h1)] - h0$CMG[1]), 0, 0.05, "internal")
add("ST4", "structural", "Healthy ECF volume drift over 10 y (L)",
    abs(h1$ECFV[nrow(h1)] - 12), 0, 0.6, "internal")
nona <- all(is.finite(unlist(h1[, c("CK", "CMG", "CHC", "CCL", "ECFV", "EGFR")])))
add("ST5", "structural", "No NaN over a 10-year healthy run (1 = none)",
    as.numeric(nona), 1, 1, "internal")
## mass balance at steady state: out must equal in, in every genotype
mb <- function(r) c(na = r$UNA - 150, k = r$UK - 63, cl = r$UCL - 160.5)
add("ST6", "structural", "Urinary Na - dietary Na, 500-day mean, worst genotype (mmol/day)",
    max(abs(sapply(PH, function(p) avg(p, "UNA") - 150))), 0, 2, "internal")
add("ST7", "structural", "Urinary K - dietary K, 500-day mean, worst genotype (mmol/day)",
    max(abs(sapply(PH, function(p) avg(p, "UK") - 63))), 0, 2, "internal")
add("ST8", "structural", "Urinary Cl - dietary Cl, 500-day mean, worst genotype (mmol/day)",
    max(abs(sapply(PH, function(p) avg(p, "UCL") - 160.5))), 0, 3, "internal")
add("ST9", "structural", "Urinary Mg - absorbed Mg, healthy (mmol/day)",
    abs(h0$UMG[1] - 4.2), 0, 0.1, "internal")
add("ST10", "structural", "Urinary Ca - absorbed Ca, healthy (mmol/day)",
    abs(h0$UCA[1] - 4.5), 0, 0.1, "internal")
## init() is respected (v1 silently overrode it)
m_at <- bgs_init_at(bgs, bgs_pheno("Gitelman"), days = 900)
o_at <- as.data.frame(mrgsim(m_at, end = 2, delta = 2, hmax = 0.2, maxsteps = 200000))
add("ST11", "structural", "Burn-in respected: serum K moves over 2 d from a genotype steady state",
    abs(o_at$CK[nrow(o_at)] - o_at$CK[1]), 0, 0.02, "internal")

## -----------------------------------------------------------------------------
## 2. PHENOTYPE TABLE (fitted)
## -----------------------------------------------------------------------------
TGT <- list(
  healthy  = list(src = "Blanchard 2017 KDIGO; normal reference ranges",
                  K = c(3.9, 4.5), MG = c(0.78, 0.92), HCO3 = c(23, 27),
                  UCACR = c(0.20, 0.45), PGE = c(0.9, 1.1), PRA = c(0.6, 1.5), UV = c(1.0, 2.2)),
  gitelman = list(src = "Bettinelli 1992; Peters 2002; Blanchard 2017",
                  K = c(2.6, 3.4), MG = c(0.42, 0.62), HCO3 = c(26, 34),
                  UCACR = c(0.00, 0.07), PGE = c(0.8, 1.6), PRA = c(1.5, 4.5), UV = c(1.0, 2.6)),
  bartter3 = list(src = "Walsh 2018; Nozu 2010; Peters 2002 (CLCNKB)",
                  K = c(2.2, 3.1), MG = c(0.32, 0.58), HCO3 = c(28, 38),
                  UCACR = c(0.08, 0.45), PGE = c(0.9, 3.5), PRA = c(2.5, 9.0), UV = c(1.5, 4.5)),
  bartter2 = list(src = "Simon 1996 KCNJ1; Peters 2002; Konrad 2021",
                  K = c(2.8, 4.2), MG = c(0.70, 0.95), HCO3 = c(27, 36),
                  UCACR = c(0.50, 1.40), PGE = c(3.5, 9.0), PRA = c(4.0, 12), UV = c(2.5, 7.0)),
  bartter1 = list(src = "Simon 1996 SLC12A1; Peters 2002; Seyberth 2011",
                  K = c(2.2, 3.1), MG = c(0.70, 0.95), HCO3 = c(29, 36),
                  UCACR = c(0.60, 1.30), PGE = c(4.5, 9.5), PRA = c(5.0, 12), UV = c(3.0, 8.0)))
for (nm in names(TGT)) {
  t <- TGT[[nm]]; r <- S[[nm]]
  add(paste0("PH-", nm, "-K"), "fitted", paste(nm, "serum K (mmol/L)"),
      r$CK, t$K[1], t$K[2], t$src)
  add(paste0("PH-", nm, "-Mg"), "fitted", paste(nm, "serum Mg (mmol/L)"),
      r$CMG, t$MG[1], t$MG[2], t$src)
  add(paste0("PH-", nm, "-HCO3"), "fitted", paste(nm, "serum HCO3 (mmol/L)"),
      r$CHC, t$HCO3[1], t$HCO3[2], t$src)
  add(paste0("PH-", nm, "-uCaCr"), "held-out", paste(nm, "urinary Ca/creatinine (mmol/mmol)"),
      r$UCACR, t$UCACR[1], t$UCACR[2], "Bettinelli 1992")
  add(paste0("PH-", nm, "-PGE2"), "fitted", paste(nm, "urinary PGE2 (x ULN)"),
      r$UPGE2, t$PGE[1], t$PGE[2], "Seyberth 2011; Reinalter 2002")
  add(paste0("PH-", nm, "-PRA"), "held-out", paste(nm, "plasma renin activity (x normal)"),
      r$PRA, t$PRA[1], t$PRA[2], t$src)
  add(paste0("PH-", nm, "-Uvol"), "held-out", paste(nm, "urine volume (L/day)"),
      r$UVOL, t$UV[1], t$UV[2], t$src)
}

## -----------------------------------------------------------------------------
## 3. ORDERINGS AND SIGNS (held-out: emergent, not fitted individually)
## -----------------------------------------------------------------------------
add("OR1", "held-out", "Serum Mg in CLCNKB at or below the Gitelman value (difference, mmol/L)",
    S$bartter3$CMG - S$gitelman$CMG, -0.30, 0.10,
    "Walsh 2018 (CLCNKB has the lowest K and Mg of all genotypes)")
add("OR2", "held-out", "Serum Mg: Bartter III < antenatal Bartter I (difference, mmol/L)",
    S$bartter1$CMG - S$bartter3$CMG, 0.05, 0.60, "Peters 2002; Seyberth 2011; Walsh 2018")
add("OR3", "held-out", "Urinary Ca/Cr: Bartter I over Gitelman (ratio)",
    S$bartter1$UCACR / S$gitelman$UCACR, 5, 100, "Bettinelli 1992")
add("OR4", "held-out", "Urinary PGE2: Bartter I over Gitelman (ratio)",
    S$bartter1$UPGE2 / S$gitelman$UPGE2, 3, 12, "Seyberth 2011; Reinalter 2002")
add("OR5", "held-out", "Fractional Mg excretion in Gitelman (%, diagnostic threshold > 4)",
    S$gitelman$FEMG, 4, 30, "Blanchard 2017 KDIGO")
add("OR6", "held-out", "Fractional Mg excretion in healthy control (%)",
    S$healthy$FEMG, 1.5, 7, "Blanchard 2017 KDIGO")
add("OR7", "held-out", "Urinary Cl in Gitelman (mmol/day; > 40 excludes vomiting)",
    S$gitelman$UCL, 40, 400, "Blanchard 2017 KDIGO")
add("OR8", "held-out", "QTc in Gitelman (ms)", S$gitelman$QTC, 410, 480,
    "Bettinelli 2002 (prolonged QT in Gitelman)")

## -----------------------------------------------------------------------------
## 4. TREATMENT RESPONSES
## -----------------------------------------------------------------------------
dk <- function(geno, rx, days = 180, pars = list(), var = "CK") {
  m <- bgs_init_at(bgs, c(bgs_pheno(geno), pars), days = 900)
  a <- as.data.frame(mrgsim(m, end = days, delta = days, hmax = 0.3, maxsteps = 200000))
  b <- as.data.frame(mrgsim(m, events = rx, end = days, delta = days, hmax = 0.3, maxsteps = 200000))
  b[nrow(b), var] - a[nrow(a), var]
}
add("TX1", "fitted", "Gitelman, indomethacin 75 mg/day: change in serum K (mmol/L)",
    dk("Gitelman", dose_indomethacin(75 / 60, 60, 3, 0, 400)), 0.20, 0.55,
    "Blanchard 2015 JASN crossover (+0.38)")
add("TX2", "fitted", "Gitelman, amiloride 30 mg/day: change in serum K (mmol/L)",
    dk("Gitelman", dose_amiloride(30, 2, 0, 400)), 0.05, 0.35,
    "Blanchard 2015 JASN (+0.19)")
add("TX3", "fitted", "Gitelman, spironolactone 100 mg/day: change in serum K (mmol/L)",
    dk("Gitelman", dose_spironolactone(100, 1, 0, 400)), 0.05, 0.40,
    "Blanchard 2015 JASN, eplerenone 150 mg (+0.15, CI 0.02-0.29)")
add("TX4", "fitted", "Bartter III, indomethacin 2 mg/kg/day: change in serum K (mmol/L)",
    dk("Bartter III (classic)", dose_indomethacin(2, 60, 3, 0, 400)), 0.35, 0.90,
    "Reinalter 2002; Konrad 2021")
add("TX5", "held-out", "Bartter III, indomethacin: urinary PGE2 after treatment (x ULN)",
    { m <- bgs_init_at(bgs, bgs_pheno("Bartter III (classic)"), days = 900)
      b <- as.data.frame(mrgsim(m, events = dose_indomethacin(2, 60, 3, 0, 400),
                                end = 180, delta = 180, hmax = 0.3, maxsteps = 200000)); b$UPGE2[nrow(b)] },
    0.05, 1.2, "Reinalter 2002 (PGE2 normalises on indomethacin)")
add("TX6", "held-out", "Gitelman, KCl 60 mmol/day alone: change in serum K (mmol/L)",
    dk("Gitelman", dose_kcl(60, 3, 0, 400)), 0.15, 0.80,
    "Blanchard 2017 KDIGO (oral KCl raises K modestly)")
add("TX7", "held-out", "Gitelman, KCl 60 + Mg 24 mmol/day: extra K gain over KCl alone (mmol/L)",
    dk("Gitelman", c(dose_kcl(60, 3, 0, 400), dose_mg(24, 4, 0, 400))) -
      dk("Gitelman", dose_kcl(60, 3, 0, 400)), 0.02, 0.60,
    "Huang & Kuo 2007 (K cannot be repleted until Mg is)")
add("TX8", "held-out", "Gitelman, Mg 24 mmol/day in 4 doses vs 1: extra serum Mg (mmol/L)",
    dk("Gitelman", dose_mg(24, 4, 0, 400), var = "CMG") -
      dk("Gitelman", dose_mg(24, 1, 0, 400), var = "CMG"), 0.0, 0.30,
    "Blanchard 2017 KDIGO (divided doses; osmotic diarrhoea)")
add("TX9", "held-out", "Bartter I child, indomethacin 2 mg/kg/day: height SDS gain at 2 y",
    { p <- c(bgs_pheno("Bartter I (antenatal)"), list(BW = 12, HTCM = 85, GFR0 = 90))
      m <- bgs_init_at(bgs, p, days = 900)
      a <- as.data.frame(mrgsim(m, end = 730, delta = 730, hmax = 0.3, maxsteps = 200000))
      b <- as.data.frame(mrgsim(m, events = dose_indomethacin(2, 12, 3, 0, 730),
                                end = 730, delta = 730, hmax = 0.3, maxsteps = 200000))
      b$HTSD[nrow(b)] - a$HTSD[nrow(a)] }, 0.3, 3.0,
    "Seyberth 2011; Konrad 2021 (catch-up growth on COX inhibition)")
add("TX10", "held-out", "Combination therapy at 60 % adherence keeps less than full benefit (ratio)",
    { full <- dk("Bartter III (classic)",
                 c(dose_indomethacin(2, 60, 3, 0, 400), dose_kcl(60, 3, 0, 400),
                   dose_mg(20, 4, 0, 400)))
      part <- dk("Bartter III (classic)",
                 c(dose_indomethacin(2, 60, 3, 0, 400), dose_kcl(60, 3, 0, 400),
                   dose_mg(20, 4, 0, 400)), pars = list(ADHER0 = 0.60))
      part / full }, 0.3, 0.95, "model prediction (adherence)")

add("TX11", "held-out", "Bartter III on long-term indomethacin: eGFR relative to withdrawal",
    { m <- bgs_init_at(bgs, bgs_pheno("Bartter III (classic)"), days = 900)
      a <- as.data.frame(mrgsim(m, end = 365, delta = 365, hmax = 0.3, maxsteps = 200000))
      b <- as.data.frame(mrgsim(m, events = dose_indomethacin(2, 60, 3, 0, 400),
                                end = 365, delta = 365, hmax = 0.3, maxsteps = 200000))
      b$EGFR[nrow(b)] / a$EGFR[nrow(a)] }, 0.55, 0.95,
    "Reinalter 2001 (CrCl 67.4 on indomethacin vs 96.5 after withdrawal)")
add("PK8", "pk", "Indomethacin 2 mg/kg/day in a 12 kg child: steady-state Cmax over the adult value",
    { ad <- as.data.frame(mrgsim(param(bgs, list(BW = 60)),
             events = dose_indomethacin(2, 60, 3, 0, 5), end = 5, delta = 0.01,
             hmax = 0.01, maxsteps = 200000))
      ch <- as.data.frame(mrgsim(param(bgs, list(BW = 12, HTCM = 85)),
             events = dose_indomethacin(2, 12, 3, 0, 5), end = 5, delta = 0.01,
             hmax = 0.01, maxsteps = 200000))
      max(ch$CIND) / max(ad$CIND) }, 0.6, 1.6,
    "allometric scaling: mg/kg dosing should give a similar exposure at any size")

## -----------------------------------------------------------------------------
## 5. DIAGNOSTIC CHALLENGES
## -----------------------------------------------------------------------------
chal <- function(geno, par) {
  m <- bgs_init_at(bgs, bgs_pheno(geno), days = 900)   # burn in WITHOUT the challenge
  m <- param(m, par)
  o <- as.data.frame(mrgsim(m, end = 1.5, delta = 0.02, hmax = 0.002, maxsteps = 200000))
  base <- o$UCL[o$time < 0.9][1]
  max(o$UCL[o$time >= 1 & o$time <= 1.3]) / base
}
HC <- list(DXHCTZ = 0.90, DXT0 = 1, DXDUR = 0.25)
FU <- list(DXFURO = 0.90, DXT0 = 1, DXDUR = 0.25)
add("DX1", "held-out", "Thiazide challenge in a healthy control: peak urinary Cl (x baseline)",
    chal("Healthy control", HC), 1.3, 12, "Colussi 2007 thiazide test")
add("DX2", "held-out", "Thiazide challenge in Gitelman: peak urinary Cl (x baseline)",
    chal("Gitelman", HC), 0.9, 1.35, "Colussi 2007 (flat response)")
add("DX3", "held-out", "Furosemide challenge in a healthy control: peak urinary Cl (x baseline)",
    chal("Healthy control", FU), 2, 40, "Konrad 2021")
add("DX4", "held-out", "Furosemide challenge in Bartter I: peak urinary Cl (x baseline)",
    chal("Bartter I (antenatal)", FU), 0.9, 2.0, "Konrad 2021 (blunted)")
add("DX5", "held-out", "Furosemide challenge in Bartter III (CLCNKB): peak urinary Cl (x baseline)",
    chal("Bartter III (classic)", FU), 2.0, 40,
    "Nozu 2010 (CLCNKB responds normally to furosemide)")
add("DX6", "held-out", "Thiazide challenge in Bartter III (CLCNKB): peak urinary Cl (x baseline)",
    chal("Bartter III (classic)", HC), 0.9, 2.0,
    "Nozu 2010 (CLCNKB does not respond to thiazide)")

## -----------------------------------------------------------------------------
## 6. PHARMACOKINETICS
## -----------------------------------------------------------------------------
pk <- function(rx, conc, end = 2) {
  o <- as.data.frame(mrgsim(param(bgs, list(BW = 60)), events = rx,
                            end = end, delta = 0.002, hmax = 0.002))
  cmax <- max(o[[conc]])
  tail_ <- o[o[[conc]] > 0 & o$time > o$time[which.max(o[[conc]])] + 0.05, ]
  fit <- lm(log(tail_[[conc]]) ~ tail_$time)
  list(cmax = cmax, thalf = log(2) / (-coef(fit)[2]) * 24)
}
p1 <- pk(ev(amt = 50, cmt = .cmtn("GIND")), "CIND")
add("PK1", "pk", "Indomethacin 50 mg single dose: Cmax (mg/L)", p1$cmax, 1.0, 3.5,
    "Helleberg 1981 (Cmax ~1.4-2.8 mg/L)")
add("PK2", "pk", "Indomethacin elimination half-life (h)", p1$thalf, 3.0, 7.0,
    "Helleberg 1981 (t1/2 ~4.5 h)")
p2 <- pk(ev(amt = 200, cmt = .cmtn("GCEL")), "CCEL", end = 3)
add("PK3", "pk", "Celecoxib 200 mg single dose: Cmax (mg/L)", p2$cmax, 0.2, 1.2,
    "Davies 2000 (Cmax ~0.7 mg/L)")
add("PK4", "pk", "Celecoxib elimination half-life (h)", p2$thalf, 8, 15,
    "Davies 2000 (t1/2 ~11 h)")
p3 <- pk(ev(amt = 10, cmt = .cmtn("GAMI")), "CAMI", end = 3)
add("PK5", "pk", "Amiloride elimination half-life (h)", p3$thalf, 6, 12,
    "Vidt 1981 (t1/2 6-9 h)")
p4 <- pk(ev(amt = 100, cmt = .cmtn("GSPI")), "CCAN", end = 5)
add("PK6", "pk", "Canrenone elimination half-life (h)", p4$thalf, 10, 22,
    "Overdiek 1987 (t1/2 ~16.5 h)")
p5 <- pk(ev(amt = 10, cmt = .cmtn("GACE")), "CACE", end = 4)
add("PK7", "pk", "Enalaprilat elimination half-life (h)", p5$thalf, 6, 14,
    "Todd 1986 (effective t1/2 ~11 h)")

## -----------------------------------------------------------------------------
## 7. FALSIFIERS — the model must NOT do these
## -----------------------------------------------------------------------------
add("FA1", "falsifier", "Gitelman must not be hypercalciuric: urinary Ca/Cr (mmol/mmol)",
    S$gitelman$UCACR, 0, 0.10, "Bettinelli 1992")
add("FA2", "falsifier", "Gitelman must not have a PGE2 storm: urinary PGE2 (x ULN)",
    S$gitelman$UPGE2, 0.7, 1.8, "Seyberth 2011")
add("FA3", "falsifier", "Bartter I must not be hypocalciuric: urinary Ca/Cr (mmol/mmol)",
    S$bartter1$UCACR, 0.30, 2.0, "Bettinelli 1992")
add("FA4", "falsifier", "A healthy control on indomethacin stays normokalaemic (mmol/L)",
    { m <- bgs_init_at(bgs, bgs_pheno("Healthy control"), days = 900)
      b <- as.data.frame(mrgsim(m, events = dose_indomethacin(2, 60, 3, 0, 200),
                                end = 180, delta = 180, hmax = 0.3, maxsteps = 200000)); b$CK[nrow(b)] },
    3.5, 5.3, "safety of the structure")
add("FA5", "falsifier", "Blood pressure surrogate: no volume expansion in Gitelman (ECF/12 L)",
    S$gitelman$ECFV / 12, 0.80, 1.00, "normotension in salt-losing tubulopathy")
add("FA6", "falsifier", "Nephrocalcinosis does not develop in Gitelman over 10 y (grade)",
    { m <- bgs_init_at(bgs, bgs_pheno("Gitelman"), days = 900)
      o <- as.data.frame(mrgsim(m, end = 3650, delta = 3650, hmax = 1, maxsteps = 200000)); o$NEPH[nrow(o)] },
    0, 0.2, "Blanchard 2017 (nephrocalcinosis is a Bartter feature)")
add("FA7", "held-out", "Nephrocalcinosis does develop in Bartter I over 10 y (grade)",
    { p <- c(bgs_pheno("Bartter I (antenatal)"), list(BW = 12, HTCM = 85, GFR0 = 90))
      m <- bgs_init_at(bgs, p, days = 900)
      o <- as.data.frame(mrgsim(m, end = 3650, delta = 3650, hmax = 1, maxsteps = 200000)); o$NEPH[nrow(o)] },
    0.5, 3.0, "Seyberth 2011; Kleta 2006")
add("FA8", "falsifier", "Every scenario stays physiological: lowest serum K across all 17 (mmol/L)",
    { ks <- sapply(names(bgs_scenarios()), function(k) {
        d <- bgs_run_scenario(k, days = 365, delta = 365); min(d$CK) })
      min(ks) }, 1.8, 6.0, "safety of the structure")

## -----------------------------------------------------------------------------
res <- do.call(rbind, CHK)
write.csv(res, "bgs_calibration.csv", row.names = FALSE)
cat("\n")
print(as.data.frame(res %>% group_by(type) %>%
        summarise(n = n(), pass = sum(pass), .groups = "drop")))
cat(sprintf("\nTOTAL: %d / %d checks pass\n", sum(res$pass), nrow(res)))
fails <- res[!res$pass, c("id", "check", "model", "lo", "hi", "source")]
if (nrow(fails)) { cat("\nFAILING CHECKS\n"); print(fails, row.names = FALSE) }
invisible(res)
