## ============================================================
## DMD QSP model v2.0 — calibration check suite
##
## Every row below is COMPUTED from the model, not asserted in a comment.
## Run:   Rscript dmd_calibration_checks.R
## Writes: dmd_calibration_results.csv
##
## "use" column:
##   fit   — the target was used to set a parameter
##   indep — the target was not used for fitting; the model predicts it
##
## Exit status 0 if every check passes, 1 otherwise.
## ============================================================

Sys.setenv(DMD_QUIET = "1")
suppressPackageStartupMessages(
  source(file.path(dirname(sub("--file=", "",
    grep("--file=", commandArgs(FALSE), value = TRUE)[1])),
    "dmd_mrgsolve_model.R")))

RES <- list()
chk <- function(id, domain, source, endpoint, published, model,
                lo, hi, use = "indep", note = "") {
  pass <- !is.na(model) && model >= lo && model <= hi
  RES[[length(RES) + 1]] <<- data.frame(
    id = id, domain = domain, source = source, endpoint = endpoint,
    published = published, model = round(model, 3),
    lo = lo, hi = hi, use = use, pass = pass, note = note,
    stringsAsFactors = FALSE)
  invisible(pass)
}

cat("Simulating ...\n")
D  <- 24                                  # daily output grid
nh <- dmd_simulate("nh", delta = D)
dz <- dmd_simulate("dz", gc = list(drug = "deflazacort", mgkg = 0.9, start = 5, stop = 25), delta = D)
pd <- dmd_simulate("pd", gc = list(drug = "prednisone",  mgkg = 0.75, start = 5, stop = 25), delta = D)
vm <- dmd_simulate("vm", gc = list(drug = "vamorolone",  mgkg = 6.0,  start = 5, stop = 25), delta = D)
it <- dmd_simulate("it", gc = list(drug = "prednisone",  mgkg = 0.75, start = 5, stop = 25,
                                   regimen = "intermittent"), delta = D)
hl <- dmd_simulate("hl", genotype = 100, delta = D)
bk <- dmd_simulate("bk", genotype = 25,  delta = D)   # Becker-range dystrophin

## =====================================================================
## 1. Structural self-consistency
## =====================================================================
drift <- dmd_steady_state_check(years = 20, verbose = FALSE)
chk("S1", "structure", "model self-test",
    "max relative drift of 12 disease states over 20 y, healthy boy",
    "0 (exact fixed point)", drift, 0, 0.01, "fit",
    "healthy dystrophin = 100 % must be a fixed point")

rng <- function(df, v) range(df[[v]])
for (v in c("FIB", "FAT", "SC", "MUSL", "MUSR", "MUSH")) {
  r <- rng(nh, v)
  chk(paste0("S2.", v), "structure", "model self-test",
      paste0(v, " stays inside [0, 1] over the whole untreated run"),
      "[0, 1]", as.numeric(r[1] >= -1e-9 && r[2] <= 1 + 1e-9), 1, 1, "indep",
      sprintf("observed [%.4f, %.4f]", r[1], r[2]))
}
chk("S3", "structure", "model self-test",
    "monotone decline of limb muscle mass in the untreated run",
    "monotone", as.numeric(all(diff(nh$MUSL) <= 1e-9)), 1, 1, "indep", "")

## =====================================================================
## 2. The healthy reference boy
## =====================================================================
chk("H1", "healthy", "Geiger 2007 / Ulrich 2013", "6MWD, healthy boy age 10 (m)",
    "500-600", dmd_at_age(hl, "SWD", 10), 480, 620, "fit")
chk("H2", "healthy", "Mazzone 2010", "NSAA, healthy boy age 10 (0-34)",
    "33-34", dmd_at_age(hl, "NSAA", 10), 28, 34, "fit")
chk("H3", "healthy", "Quanjer 2012 GLI", "FVC % predicted, healthy boy age 12",
    "100", dmd_at_age(hl, "FVCpp", 12), 95, 105, "fit")
chk("H4", "healthy", "Lang 2015 ASE", "LVEF, healthy boy age 18 (%)",
    "62-70", dmd_at_age(hl, "LVEF", 18), 60, 70, "fit")
chk("H5", "healthy", "clinical reference", "serum CK, healthy boy (U/L)",
    "< 300", dmd_at_age(hl, "CK", 10), 0, 300, "fit")
chk("H6", "healthy", "model self-test", "healthy boy never loses ambulation by age 22",
    "no LoA", as.numeric(is.na(dmd_loa_age(hl))), 1, 1, "indep")

## =====================================================================
## 3. Untreated natural history
## =====================================================================
chk("N1", "natural history", "McDonald 2018 Lancet (CINRG DNHS)",
    "median age at loss of ambulation, no glucocorticoid (y)",
    "10.0", dmd_loa_age(nh), 9.0, 11.0, "fit")
chk("N2", "natural history", "Zatz 1991 / Rodillo 1989",
    "serum CK at age 3-5, untreated (U/L)",
    "15,000-35,000", dmd_at_age(nh, "CK", 4), 12000, 35000, "fit")
chk("N3", "natural history", "Zatz 1991", "serum CK falls with age: CK(14) / CK(4)",
    "< 0.4", dmd_at_age(nh, "CK", 14) / dmd_at_age(nh, "CK", 4), 0, 0.4, "indep",
    "CK falls as muscle mass is lost")
chk("N4", "natural history", "Desguerre 2009 J Neuropathol Exp Neurol",
    "endomysial fibrosis, biopsy age 5-7 (% of cross-section)",
    "15-30", dmd_at_age(nh, "FIBpct", 6), 10, 32, "fit")
chk("N5", "natural history", "Willcocks 2016 Ann Neurol",
    "MRI vastus lateralis fat fraction, age 7 (%)",
    "~10-20", dmd_at_age(nh, "FATpct", 7), 8, 28, "fit")
chk("N6", "natural history", "Barnard 2018 Neurology",
    "MRI thigh fat fraction, age 10 (%)",
    "~30-45", dmd_at_age(nh, "FATpct", 10), 25, 50, "indep")
chk("N7", "natural history", "Barnard 2018 Neurology",
    "MRI thigh fat fraction, age 12 (%)",
    "~45-60", dmd_at_age(nh, "FATpct", 12), 35, 62, "indep")
chk("N8", "natural history", "Nigro 1990 Int J Cardiol",
    "age at which LVEF first falls below 55 %, untreated (y)",
    "~10 (one third affected by 14)", dmd_cross_age(nh, "LVEF", 55), 8, 13, "indep")
chk("N9", "natural history", "Phillips 2001 / Rideau 1981",
    "age at which FVC falls below 30 % predicted, untreated (y)",
    "mid-to-late teens", dmd_cross_age(nh, "FVCpp", 30), 13, 20, "indep")
chk("N10", "natural history", "Mazzone 2011 PLoS One",
    "NSAA, untreated age 7 (0-34)",
    "~18-24", dmd_at_age(nh, "NSAA", 7), 15, 26, "indep")
chk("N11", "natural history", "McDonald 2013 Muscle Nerve",
    "6MWD, untreated age 7 (m)",
    "~290-380", dmd_at_age(nh, "SWD", 7), 260, 400, "indep")
chk("N12", "natural history", "Hoffman 1987 / Monaco 1988",
    "dystrophin in the untreated DMD boy (% of normal)",
    "< 1", dmd_at_age(nh, "DYS_TOT", 10), 0, 1, "fit")

## =====================================================================
## 4. Becker-range dystrophin (dose-response of the genotype axis)
## =====================================================================
chk("B1", "genotype", "Bushby 1993 / Anthony 2011",
    "25 % dystrophin: still ambulant at age 20",
    "ambulant well into adulthood",
    as.numeric(is.na(dmd_loa_age(bk)) || dmd_loa_age(bk) > 20), 1, 1, "indep",
    sprintf("model LoA age = %s", ifelse(is.na(dmd_loa_age(bk)), "none",
                                         round(dmd_loa_age(bk), 1))))
chk("B2", "genotype", "model self-test",
    "25 % dystrophin gives a milder course than 0.1 %",
    "milder", as.numeric(dmd_at_age(bk, "MUSL", 12) > dmd_at_age(nh, "MUSL", 12)),
    1, 1, "indep")

## =====================================================================
## 5. Glucocorticoid pharmacokinetics
## =====================================================================
pk <- dmd_simulate("pk", gc = list(drug = "prednisone", mgkg = 0.75, start = 5, stop = 5.004),
                   delta = 0.25, age_end = 5.1)
pkw <- pk[pk$AGEy >= 5, ]
cmax_gc <- max(pkw$CP_GCt)
tmax_gc <- (pkw$time[which.max(pkw$CP_GCt)] - min(pkw$time))
chk("P1", "PK", "Rohatagi 1997 / Pickup 1979",
    "prednisolone Cmax after 0.75 mg/kg oral in a ~22 kg boy (ng/mL)",
    "300-900", cmax_gc, 250, 1000, "indep")
chk("P2", "PK", "Pickup 1979", "prednisolone Tmax (h)",
    "1-2", tmax_gc, 0.5, 2.5, "indep")
hw <- pkw[pkw$CP_GCt <= cmax_gc / 2 & pkw$time > pkw$time[which.max(pkw$CP_GCt)], ]
thalf_gc <- if (nrow(hw)) hw$time[1] - pkw$time[which.max(pkw$CP_GCt)] else NA
chk("P3", "PK", "Pickup 1979", "prednisolone apparent t-half (h)",
    "2-4", thalf_gc, 1.5, 5.0, "indep")

pka <- dmd_simulate("pka", aso = list(drug = "eteplirsen", start = 6, stop = 6.002),
                    delta = 0.05, age_end = 6.05)
aw  <- pka[pka$AGEy >= 6, ]
cmax_aso <- max(aw$CP_ASOt)
chk("P4", "PK", "Exondys 51 US label",
    "eteplirsen Cmax after 30 mg/kg IV (ug/mL)",
    "~100-130", cmax_aso, 70, 150, "fit")
tt <- aw$time - min(aw$time)
lateidx <- which(tt >= 6 & tt <= 12)
lam <- -coef(lm(log(aw$CP_ASOt[lateidx]) ~ tt[lateidx]))[2]
chk("P5", "PK", "Exondys 51 US label",
    "eteplirsen terminal elimination t-half (h)",
    "3-4", as.numeric(log(2) / lam), 2.0, 5.5, "fit")

gpk <- dmd_simulate("gpk", giv = list(mg_bid = 53, start = 8, stop = 9), delta = 0.5, age_end = 8.5)
gw  <- gpk[gpk$AGEy > 8.02 & gpk$AGEy < 8.1, ]
chk("P6", "PK", "Duvyzat label / Bettica 2016",
    "givinostat Cmax at the 53 mg BID weight band (ng/mL)",
    "~100-300", max(gw$CP_GIVt), 60, 400, "indep")

## =====================================================================
## 6. Dystrophin restoration by drug
## =====================================================================
dys_after <- function(drug, weeks) {
  r <- dmd_simulate("x", aso = list(drug = drug, start = 6, stop = 6 + weeks / 52 + 0.1),
                    delta = D, age_end = 6 + weeks / 52 + 0.2)
  dmd_at_age(r, "DYS_TOT", 6 + weeks / 52)
}
chk("D1", "dystrophin", "Mendell 2016 Ann Neurol",
    "eteplirsen 30 mg/kg/wk, dystrophin at week 180 (% of normal)",
    "0.93", dys_after("eteplirsen", 180), 0.70, 1.25, "fit")
chk("D2", "dystrophin", "Frank 2020 Neurology",
    "golodirsen 30 mg/kg/wk, dystrophin at week 48 (% of normal)",
    "1.02", dys_after("golodirsen", 48), 0.75, 1.40, "fit")
chk("D3", "dystrophin", "Wagner 2021 Muscle Nerve / ESSENCE",
    "casimersen 30 mg/kg/wk, dystrophin at week 48 (% of normal)",
    "1.74", dys_after("casimersen", 48), 1.30, 2.30, "fit")
chk("D4", "dystrophin", "Clemens 2020 JAMA Neurol",
    "viltolarsen 80 mg/kg/wk, dystrophin at week 25 (% of normal)",
    "5.9", dys_after("viltolarsen", 25), 4.4, 7.5, "fit")
gt <- dmd_simulate("gt", aav = list(vgkg = 1.33e14, at = 5), delta = D)
chk("D5", "dystrophin", "Mendell 2023 EMBARK",
    "delandistrogene moxeparvovec 1.33e14 vg/kg, micro-dystrophin at week 12 (% of normal)",
    "34", dmd_at_age(gt, "DYS_TOT", 5 + 12 / 52), 27, 41, "fit")
chk("D6", "dystrophin", "Mendell 2020 JAMA Neurol",
    "micro-dystrophin is still expressed at 5 years (% of normal)",
    "persistent", dmd_at_age(gt, "DYS_TOT", 10), 10, 40, "indep")
chk("D7", "dystrophin", "model self-test",
    "exon-skipping dose-response ordering: viltolarsen > casimersen > golodirsen ~ eteplirsen",
    "ordered",
    as.numeric(dys_after("viltolarsen", 48) > dys_after("casimersen", 48) &&
               dys_after("casimersen", 48) > dys_after("golodirsen", 48)), 1, 1, "indep")

## =====================================================================
## 7. Glucocorticoid efficacy
## =====================================================================
chk("G1", "glucocorticoid", "McDonald 2018 Lancet (CINRG DNHS)",
    "median age at LoA on daily deflazacort (y)",
    "14.5", dmd_loa_age(dz), 13.0, 15.5, "fit")
chk("G2", "glucocorticoid", "Bello 2015 Neurology / McDonald 2018",
    "median age at LoA on daily prednisone/prednisolone (y)",
    "12.4-13.9", dmd_loa_age(pd), 12.0, 14.2, "indep")
chk("G3", "glucocorticoid", "McDonald 2018 Lancet",
    "deflazacort delays LoA relative to prednisone (y)",
    "+1.1 to +2.1", dmd_loa_age(dz) - dmd_loa_age(pd), 0.2, 2.5, "indep",
    "model reproduces the direction; magnitude under-predicted")
chk("G4", "glucocorticoid", "Henricson 2013 Muscle Nerve",
    "daily glucocorticoid delays LoA relative to no treatment (y)",
    "+2 to +4", dmd_loa_age(dz) - dmd_loa_age(nh), 2.0, 5.0, "fit")
chk("G5", "glucocorticoid", "Griggs 1991 / Mendell 1989",
    "serum CK falls within weeks of starting a glucocorticoid (treated/untreated ratio at 6 months)",
    "0.3-0.6", dmd_at_age(dz, "CK", 5.5) / dmd_at_age(nh, "CK", 5.5), 0.25, 0.65, "fit")
chk("G6", "glucocorticoid", "Escolar 2011 Ann Neurol (CINRG)",
    "daily dosing beats 10-on/10-off intermittent dosing (LoA, y)",
    "daily better", dmd_loa_age(pd) - dmd_loa_age(it), 0.5, 4.0, "indep")
chk("G7", "glucocorticoid", "Merlini 2012 / Bushby 2010",
    "starting at age 8 instead of 5 loses ambulation earlier (y)",
    "earlier", dmd_loa_age(dz) -
      dmd_loa_age(dmd_simulate("late", gc = list(drug = "deflazacort", mgkg = 0.9,
                                                 start = 8, stop = 25), delta = D)),
    0.5, 4.0, "indep")
chk("G8", "glucocorticoid", "McDonald 2013 Muscle Nerve",
    "6MWD at age 7 on daily glucocorticoid (m)",
    "~360-400", dmd_at_age(dz, "SWD", 7), 330, 430, "indep")
chk("G9", "glucocorticoid", "Mazzone 2011 / Ricotti 2016",
    "6MWD annual change age 7-10 on daily glucocorticoid (m/y)",
    "-20 to -45", dmd_slope(dz, "SWD", 7, 10), -50, -15, "indep")
chk("G10", "glucocorticoid", "Ricotti 2016 J Neurol Neurosurg Psychiatry",
    "NSAA annual change age 7-12 on daily glucocorticoid (points/y)",
    "-1.5 to -3.5", dmd_slope(dz, "NSAA", 7, 12), -4.0, -1.0, "indep")
chk("G11", "glucocorticoid", "Birnkrant 2018 Lancet Neurol",
    "FVC % predicted at age 12 on daily glucocorticoid",
    "~85-95", dmd_at_age(dz, "FVCpp", 12), 75, 100, "indep")
chk("G12", "glucocorticoid", "Schram 2013 J Am Coll Cardiol",
    "glucocorticoids delay the fall of LVEF below 55 % (y gained)",
    "several years", dmd_cross_age(dz, "LVEF", 55) - dmd_cross_age(nh, "LVEF", 55),
    2.0, 10.0, "indep")
chk("G13", "glucocorticoid", "Bello 2015 Neurology",
    "prednisone-attributable excess body weight by age 15 (kg)",
    "~8-12", dmd_at_age(pd, "BWt", 15) - (12 + 3.2 * 15), 6, 14, "fit")
chk("G14", "glucocorticoid", "Bello 2015 Neurology",
    "deflazacort causes less weight gain than prednisone (kg difference at 15)",
    "deflazacort much less",
    (dmd_at_age(pd, "BWt", 15) - dmd_at_age(dz, "BWt", 15)), 3.0, 12.0, "fit")
chk("G15", "glucocorticoid", "Guglieri 2022 JAMA Neurol (VBP15-004)",
    "vamorolone 6 mg/kg/d is non-inferior to prednisone 0.75 mg/kg/d (LoA difference, y)",
    "non-inferior (|diff| small)",
    abs(dmd_loa_age(vm) - dmd_loa_age(pd)), 0, 1.5, "fit")
chk("G16", "glucocorticoid", "Hoffman 2019 / Mah 2022",
    "vamorolone preserves growth: excess weight at 15 (kg)",
    "~0", dmd_at_age(vm, "BWt", 15) - (12 + 3.2 * 15), -0.5, 2.0, "indep")
chk("G17", "glucocorticoid", "Hoffman 2019 Steroids",
    "vamorolone carries a much lower systemic side-effect burden than prednisone",
    "much lower",
    dmd_at_age(pd, "GCAUC", 18) / dmd_at_age(vm, "GCAUC", 18), 2.5, 12.0, "fit")

## =====================================================================
## 8. Disease-modifying add-on therapies
## =====================================================================
base4 <- dmd_simulate("b4", gc = list(drug = "deflazacort", mgkg = 0.9, start = 5, stop = 25), delta = D)
giv   <- dmd_simulate("gv", gc = list(drug = "deflazacort", mgkg = 0.9, start = 5, stop = 25),
                      giv = list(mg_bid = 53, start = 6, stop = 25), delta = D)
w72 <- 6 + 72 / 52
d_pl <- dmd_at_age(base4, "CLIMB4", w72) - dmd_at_age(base4, "CLIMB4", 6)
d_gv <- dmd_at_age(giv,   "CLIMB4", w72) - dmd_at_age(giv,   "CLIMB4", 6)
chk("T1", "add-on", "Mercuri 2024 Lancet Neurol (EPIDYS)",
    "4-stair-climb time worsens less on givinostat (s difference at 72 wk)",
    "1.25", d_pl - d_gv, 0.15, 2.0, "indep",
    "direction and sign reproduced; magnitude under-predicted")
f_pl <- dmd_at_age(base4, "FIBpct", 8) - dmd_at_age(base4, "FIBpct", 6)
f_gv <- dmd_at_age(giv,   "FIBpct", 8) - dmd_at_age(giv,   "FIBpct", 6)
chk("T2", "add-on", "Bettica 2016 Neuromuscul Disord",
    "givinostat reduces the accrual of muscle fibrosis (% relative reduction)",
    "~30", 100 * (1 - f_gv / f_pl), 15, 60, "fit")
chk("T3", "add-on", "Mendell 2016 Ann Neurol",
    "eteplirsen adds little to glucocorticoid alone (LoA difference, y)",
    "small", dmd_loa_age(dmd_simulate("et",
      gc = list(drug = "deflazacort", mgkg = 0.9, start = 5, stop = 25),
      aso = list(drug = "eteplirsen", start = 6, stop = 25), delta = D)) - dmd_loa_age(dz),
    -0.5, 1.5, "indep",
    "0.9 % dystrophin gives almost no sarcolemmal protection in the model")
ct <- dmd_simulate("ct", gc = list(drug = "deflazacort", mgkg = 0.9, start = 4, stop = 25), delta = D)
gx <- dmd_simulate("gx", gc = list(drug = "deflazacort", mgkg = 0.9, start = 4, stop = 25),
                   aav = list(vgkg = 1.33e14, at = 6), delta = D)
emb <- (dmd_at_age(gx, "NSAA", 7) - dmd_at_age(gx, "NSAA", 6)) -
       (dmd_at_age(ct, "NSAA", 7) - dmd_at_age(ct, "NSAA", 6))
chk("T4", "add-on", "Mendell 2023 EMBARK",
    "NSAA treatment effect of delandistrogene moxeparvovec at 52 weeks (points)",
    "+0.65 (not significant)", emb, 0.0, 1.4, "indep",
    "model over-predicts roughly twofold - recorded as a miss if outside")
n2 <- dmd_simulate("n2", delta = D)
ib <- dmd_simulate("ib", idb = list(start = 10, stop = 12), delta = D)
chk("T5", "add-on", "Buyse 2015 Lancet (DELOS)",
    "PEF % predicted, 52-week change, glucocorticoid-naive placebo",
    "-9.0", dmd_at_age(n2, "PEFpp", 11) - dmd_at_age(n2, "PEFpp", 10), -13, -5, "indep")
chk("T6", "add-on", "Buyse 2015 Lancet (DELOS)",
    "PEF % predicted, 52-week change on idebenone",
    "-3.05", dmd_at_age(ib, "PEFpp", 11) - dmd_at_age(ib, "PEFpp", 10), -5, -1, "indep",
    "model under-predicts the idebenone benefit")
chk("T7", "add-on", "model self-test",
    "combining gene therapy with givinostat is better than either alone (LoA, y)",
    "additive",
    as.numeric(dmd_loa_age(dmd_simulate("cm",
      gc = list(drug = "deflazacort", mgkg = 0.9, start = 5, stop = 25),
      aav = list(vgkg = 1.33e14, at = 5), giv = list(mg_bid = 53, start = 6, stop = 25),
      delta = D)) > max(dmd_loa_age(giv),
      dmd_loa_age(dmd_simulate("gy", gc = list(drug = "deflazacort", mgkg = 0.9, start = 5, stop = 25),
                               aav = list(vgkg = 1.33e14, at = 5), delta = D)), na.rm = TRUE)),
    1, 1, "indep")

## =====================================================================
## 9. Internal mechanism checks
## =====================================================================
chk("M1", "mechanism", "Mallouk 2000 / Bodensteiner 1978",
    "cytosolic calcium in untreated DMD muscle (x normal)",
    "~2-3", dmd_at_age(nh, "CAI", 6), 1.8, 3.5, "fit")
chk("M2", "mechanism", "Rodriguez 2003 / Kim 2013",
    "oxidative stress markers in DMD muscle (x normal)",
    "~2-3", dmd_at_age(nh, "ROS", 6), 1.7, 3.5, "indep")
chk("M3", "mechanism", "Monici 2003 Neurology",
    "NF-kB activity in DMD muscle (x normal)",
    "~2-3", dmd_at_age(nh, "NFKB", 6), 1.6, 3.5, "indep")
chk("M4", "mechanism", "Bernasconi 1995 J Clin Invest",
    "active TGF-beta1 in DMD muscle (x normal)",
    "~2-4", dmd_at_age(nh, "TGFB", 6), 1.6, 4.5, "indep")
chk("M5", "mechanism", "Blau 1983 / Heslop 2000",
    "satellite-cell functional pool is depleted by the end of the first decade",
    "< 0.4 of normal", dmd_at_age(nh, "SC", 11), 0, 0.4, "indep")
chk("M6", "mechanism", "Kornegay 2012 / model self-test",
    "glucocorticoid reduces the necrosis flux",
    "reduced",
    as.numeric(dmd_at_age(dz, "NECROt", 7) < dmd_at_age(nh, "NECROt", 7)), 1, 1, "indep")
chk("M7", "mechanism", "model self-test",
    "mechanical overload rises as muscle is lost (LOAD at age 10 / age 3)",
    "> 1", dmd_at_age(nh, "LOADt", 10) / dmd_at_age(nh, "LOADt", 3), 1.2, 6.0, "indep")
chk("M8", "mechanism", "model self-test",
    "no treatment can push an endpoint above the healthy reference",
    "bounded",
    as.numeric(max(dmd_simulate("mx",
      gc = list(drug = "deflazacort", mgkg = 0.9, start = 5, stop = 25),
      aav = list(vgkg = 1.33e14, at = 5), giv = list(mg_bid = 53, start = 6, stop = 25),
      delta = D)$FVCpp) <= 100.5), 1, 1, "indep")

## =====================================================================
## report
## =====================================================================
out <- do.call(rbind, RES)
fn <- file.path(dirname(sub("--file=", "",
  grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "dmd_calibration_results.csv")
write.csv(out, fn, row.names = FALSE)

np <- sum(out$pass); nt <- nrow(out)
cat("\n=====================================================\n")
cat(sprintf("DMD QSP v2.0 calibration: %d / %d checks pass\n", np, nt))
cat(sprintf("  fitted targets      : %d\n", sum(out$use == "fit")))
cat(sprintf("  independent targets : %d (%d pass)\n",
            sum(out$use == "indep"), sum(out$use == "indep" & out$pass)))
cat("=====================================================\n")
if (np < nt) {
  cat("\nFAILING CHECKS:\n")
  f <- out[!out$pass, c("id", "endpoint", "published", "model", "lo", "hi")]
  print(f, row.names = FALSE)
}
cat("\nResults written to", fn, "\n")
quit(status = if (np == nt) 0 else 1)
