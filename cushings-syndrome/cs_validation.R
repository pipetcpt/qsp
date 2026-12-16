################################################################################
# Cushing's Syndrome QSP model v2 - validation harness
#
# Runs the model against published physiology, PK and trial endpoints and
# prints a pass/fail table.  Every target carries the PMID of its source
# (all verified in cs_references.md).
#
#   Rscript cs_validation.R [n_per_arm]
#
################################################################################

suppressPackageStartupMessages({
  library(mrgsolve); library(dplyr); library(tidyr); library(ggplot2)
})

options(cs.report = FALSE)
src <- readLines("cs_mrgsolve_model.R")
stop_at <- grep("^if \\(identical\\(environment", src)[1] - 1
eval(parse(text = paste(src[seq_len(stop_at)], collapse = "\n")))

NPT <- as.integer(commandArgs(TRUE)[1]); if (is.na(NPT)) NPT <- 60

CHECKS <- list()
chk <- function(name, value, lo, hi, unit = "", source = "") {
  ok <- is.finite(value) && value >= lo && value <= hi
  CHECKS[[length(CHECKS) + 1]] <<-
    tibble(check = name, value = value, lo = lo, hi = hi, unit = unit,
           source = source, pass = ok)
  invisible(ok)
}

cat("Cushing's syndrome QSP v2 - validation\n")
cat("n per virtual-trial arm:", NPT, "\n\n")

# ---------------------------------------------------------------- baselines --
BL <- lapply(CS_PAR, cs_baseline)
day <- function(nm, days = 4) cs_run(CS_PAR[[nm]], BL[[nm]], NULL, days = days,
                                     delta = 0.25)
N <- day("normal"); C <- day("CD"); E <- day("ectopic"); A <- day("adenoma")
at <- function(o, h) o$cortisol_total[which.min(abs(o$time - h))]
lnsc <- function(o, h) o$LNSC_nmol[which.min(abs(o$time - h))]
mn <- function(o, v) mean(o[[v]][o$time >= 48])

cat("== 1. Normal physiology ==\n")
chk("normal 08:00 serum cortisol", at(N, 56), 8, 20, "ug/dL", "Debono 2009 [19223520]")
chk("normal 24:00 serum cortisol", at(N, 72), 1, 5, "ug/dL", "Debono 2009 [19223520]")
chk("normal midnight salivary cortisol", lnsc(N, 72), 0.5, 4.0, "nmol/L", "Nieman 2008 [18334580]")
chk("normal 24 h UFC", tail(cs_ufc(N)$UFC, 1), 10, 50, "ug/24h", "Nieman 2008 [18334580]")
chk("normal plasma ACTH", mn(N, "ACTH_pg"), 10, 46, "pg/mL", "Nieman 2008 [18334580]")
chk("normal cortisol free fraction", 100 * mn(N, "free_fraction"), 3.5, 8, "%", "Hamrahian 2004 [15084695]")
chk("normal cortisol production rate",
    mn(N, "cortisol_free") * 10 * param(cs_mod)$CL_FREE * 24 / 1000, 7, 14,
    "mg/day", "Esteban 1991 [1986026]")
chk("normal adrenal mass", mn(N, "adrenal_mass"), 0.85, 1.15, "rel", "model normalisation")
chk("normal fasting glucose", mn(N, "glucose"), 4.4, 5.6, "mmol/L", "ADA criteria")
chk("normal systolic BP", mn(N, "sbp"), 110, 130, "mmHg", "model normalisation")
chk("normal serum potassium", mn(N, "potassium"), 3.8, 5.0, "mmol/L", "reference range")
chk("normal lymphocyte count", mn(N, "lymph"), 1.3, 3.5, "10^9/L", "reference range")
chk("normal cortisol circadian ratio (08:00/24:00)", at(N, 56)/at(N, 72), 2, 8,
    "ratio", "Debono 2009 [19223520]")

cat("== 2. Cushing phenotypes ==\n")
chk("CD 24 h UFC", tail(cs_ufc(C)$UFC, 1), 60, 300, "ug/24h", "Pivonello 2020 [32730798]")
chk("CD plasma ACTH", mn(C, "ACTH_pg"), 40, 200, "pg/mL", "Nieman 2008 [18334580]")
chk("CD loss of circadian rhythm (08:00/24:00)", at(C, 56)/at(C, 72), 0.8, 1.5,
    "ratio", "Nieman 2008 [18334580]")
chk("CD midnight salivary cortisol", lnsc(C, 72), 4, 60, "nmol/L", "Nieman 2008 [18334580]")
chk("CD free fraction raised by CBG saturation", 100 * mn(C, "free_fraction"),
    8, 25, "%", "Lewis 2005 [15904907]")
chk("CD adrenal hyperplasia", mn(C, "adrenal_mass"), 1.3, 2.4, "rel", "Sohaib 1999 [10587135]")
chk("CD fasting glucose", mn(C, "glucose"), 5.6, 8.0, "mmol/L", "Guarnotta 2023 [37842314]")
chk("CD systolic BP", mn(C, "sbp"), 135, 175, "mmHg", "Isidori 2015 [25415766]")
chk("CD lean mass loss vs normal",
    100 * (1 - mn(C, "lbm_kg")/mn(N, "lbm_kg")), 5, 25, "%", "Guarnotta 2023 [37842314]")
chk("CD lumbar T-score", mn(C, "bmd_T"), -2.5, -0.5, "T", "Stachowska 2020 [33584537]")
chk("CD lymphopenia", mn(C, "lymph"), 0.4, 1.5, "10^9/L", "Masri-Iraqi 2025 [39873891]")
chk("ectopic ACTH concentration", mn(E, "ACTH_pg"), 150, 2000, "pg/mL", "Isidori 2006 [16303835]")
chk("ectopic hypokalaemia", mn(E, "potassium"), 2.5, 3.6, "mmol/L", "Isidori 2006 [16303835]")
chk("adrenal adenoma suppresses ACTH", mn(A, "ACTH_pg"), 0, 5, "pg/mL", "Nieman 2015 [26222757]")
chk("adrenal adenoma: contralateral atrophy", mn(A, "adrenal_mass"), 0.05, 0.5,
    "rel", "Nieman 2015 [26222757]")

cat("== 3. Steady state ==\n")
dr <- cs_drift(BL$CD, CS_PAR$CD)
chk("max |1-year drift| of the CD attractor", max(abs(dr$drift_pct)), 0, 1,
    "%/year", "internal consistency")
drn <- cs_drift(BL$normal, CS_PAR$normal)
chk("max |1-year drift| of the normal attractor", max(abs(drn$drift_pct)), 0, 1,
    "%/year", "internal consistency")

cat("== 4. Dexamethasone suppression tests ==\n")
d1n <- cs_dst(CS_PAR$normal, BL$normal, 1)
d1c <- cs_dst(CS_PAR$CD, BL$CD, 1)
d8c <- cs_dst(CS_PAR$CD, BL$CD, 8)
d8e <- cs_dst(CS_PAR$ectopic, BL$ectopic, 8)
d1a <- cs_dst(CS_PAR$adenoma, BL$adenoma, 1)
chk("1 mg DST, normal: post-dex cortisol", d1n$cortisol_post, 0, 1.8, "ug/dL", "Nieman 2008 [18334580]")
chk("1 mg DST, Cushing disease: non-suppressed", d1c$cortisol_post, 1.8, 100, "ug/dL", "Nieman 2008 [18334580]")
chk("1 mg DST, adrenal adenoma: non-suppressed", d1a$cortisol_post, 1.8, 100, "ug/dL", "Nieman 2008 [18334580]")
chk("8 mg DST, Cushing disease: >50 % suppression", d8c$suppression_pct, 50, 100, "%", "Aron 1997 [9177382]")
chk("8 mg DST, ectopic ACTH: <50 % suppression", d8e$suppression_pct, 0, 50, "%", "Aron 1997 [9177382]")

cat("== 5. Drug pharmacokinetics (single dose) ==\n")
pk1 <- function(drug, dose, var, hrs = 24) {
  spec <- CS_DRUGS[[drug]]
  o <- cs_run(CS_PAR$CD, BL$CD, ev(time = 0, amt = dose, cmt = spec$cmt),
              days = hrs/24, delta = 0.1)
  list(cmax = max(o[[var]]), tmax = o$time[which.max(o[[var]])])
}
p <- pk1("pasireotide", 600, "pas_ngmL");  chk("pasireotide 600 ug SC Cmax", p$cmax, 5, 18, "ng/mL", "Signifor label / Colao 2012 [22397653]")
chk("pasireotide Tmax", p$tmax, 0.2, 3, "h", "Colao 2012 [22397653]")
p <- pk1("ketoconazole", 400, "keto_ugmL"); chk("ketoconazole 400 mg Cmax", p$cmax, 3, 9, "ug/mL", "Daneshmend 1988 [3280211]")
chk("ketoconazole Tmax", p$tmax, 0.5, 3, "h", "Daneshmend 1988 [3280211]")
p <- pk1("metyrapone", 750, "mety_ugmL");  chk("metyrapone 750 mg Cmax", p$cmax, 2, 8, "ug/mL", "Metopirone label / Verhelst 1991 [1657460]")
p <- pk1("osilodrostat", 5, "osi_ugmL");   chk("osilodrostat 5 mg Cmax", p$cmax, 0.03, 0.15, "ug/mL", "Isturisa label / Armani 2017 [28155129]")
chk("osilodrostat Tmax", p$tmax, 0.5, 2.5, "h", "Isturisa label")
o <- cs_run(CS_PAR$CD, BL$CD, cs_dose(600, "MIF_G", 24, 30), days = 30, delta = 1)
chk("mifepristone 600 mg QD steady-state Cmax", max(o$mife_ugmL[o$time > 600]),
    1.0, 5.0, "ug/mL", "Korlym label / Leminen 2003 [14698072]")
o <- cs_run(CS_PAR$CD, BL$CD, ev(time = 0, amt = 0.5, cmt = "CAB_G"), days = 3, delta = 0.25)
chk("cabergoline 0.5 mg Cmax", o$cab_ngmL[which.max(o$cab_ngmL)], 0.02, 0.15,
    "ng/mL", "Dostinex label / Pivonello 2009 [18957500]")
o <- cs_run(CS_PAR$normal, BL$normal, ev(time = 0, amt = 1, cmt = "DEX_G"), days = 2, delta = 0.1)
chk("dexamethasone 1 mg Cmax", max(o$dex_ngmL), 3, 15, "ng/mL", "Loew 1986 [3709651]")

cat("== 6. Steroid-precursor responses ==\n")
om <- cs_run(CS_PAR$CD, BL$CD, cs_dose(750, "MET_G", 6, 14), days = 14, delta = 1)
chk("metyrapone raises 11-deoxycortisol", cs_tail(om, "S11D_ugdL"), 3, 30, "ug/dL", "Verhelst 1991 [1657460]")
chk("metyrapone raises DOC above baseline (fold)",
    cs_tail(om, "DOC_ngdL") / mn(C, "DOC_ngdL"), 1.5, 12, "fold", "Verhelst 1991 [1657460]")
oo <- cs_run(CS_PAR$CD, BL$CD, cs_dose(10, "OSI_G", 12, 14), days = 14, delta = 1)
chk("osilodrostat raises 11-deoxycortisol", cs_tail(oo, "S11D_ugdL"), 3, 40, "ug/dL", "Pivonello 2020 [32730798]")
chk("osilodrostat raises plasma ACTH (fold)",
    cs_tail(oo, "ACTH_pg") / mn(C, "ACTH_pg"), 1.1, 4, "fold", "Pivonello 2020 [32730798]")
ok_ <- cs_run(CS_PAR$CD, BL$CD, cs_dose(400, "KET_G", 12, 14), days = 14, delta = 1)
chk("ketoconazole lowers DHEAS", cs_tail(ok_, "DHEAS_ugdL") / mn(C, "DHEAS_ugdL"),
    0.2, 0.95, "fold", "Castinetti 2014 [24471573]")
chk("ketoconazole does NOT raise 11-deoxycortisol", abs(cs_tail(ok_, "S11D_ugdL")),
    0, 1.0, "ug/dL", "Castinetti 2014 [24471573]")

cat("== 7. Virtual trials ==\n")
pop <- cs_vpop(ceiling(NPT * 2.5), type = 1)
cat("  untreated reference arm ... ")
vt_none <- cs_vtrial(n = NPT, pop = pop, drug = NULL, weeks = 24)
cat("done\n")
chk("virtual CD baseline UFC: median x ULN",
    median(vt_none$UFC_base) / CS_ULN_UFC, 1.5, 6, "x ULN", "Pivonello 2020 [32730798]")
chk("enrolled patients above ULN (entry criterion mUFC > 1.5x ULN)",
    100 * mean(vt_none$UFC_base > CS_ULN_UFC), 100, 100, "%",
    "Colao 2012 [22397653] / Pivonello 2020 [32730798] entry criteria")
chk("untreated arm control rate at 24 weeks",
    100 * mean(vt_none$controlled), 0, 10, "%", "natural history")

cat("  pasireotide 600 ug BID ... ")
vt_p6 <- cs_vtrial(n = NPT, pop = pop, drug = "pasireotide", fixed_dose = 600, weeks = 24)
cat("done\n")
cat("  pasireotide 900 ug BID ... ")
vt_p9 <- cs_vtrial(n = NPT, pop = pop, drug = "pasireotide", fixed_dose = 900, weeks = 24)
cat("done\n")
chk("PASPORT pasireotide 600 ug: mUFC <= ULN at 6 months",
    100 * mean(vt_p6$controlled), 5, 28, "%", "Colao 2012 [22397653] obs 14.6")
chk("PASPORT pasireotide 900 ug: mUFC <= ULN at 6 months",
    100 * mean(vt_p9$controlled), 14, 40, "%", "Colao 2012 [22397653] obs 26.3")
chk("PASPORT median mUFC change (900 ug)",
    median(vt_p9$pct_change), -65, -30, "%", "Colao 2012 [22397653] obs -47.9")
chk("pasireotide worsens glycaemia (mean HbA1c rise)",
    mean(vt_p6$a1c_end - vt_p6$a1c_base), 0.0, 1.5, "% points",
    "Colao 2012 [22397653] obs +1.4")

cat("  osilodrostat, LINC-3 titration ... ")
vt_osi <- cs_vtrial(n = NPT, pop = pop, drug = "osilodrostat", weeks = 24)
cat("done\n")
chk("LINC-3 osilodrostat: complete response at week 24",
    100 * mean(vt_osi$controlled), 40, 80, "%", "Pivonello 2020 [32730798] obs 53")
chk("LINC-3 median osilodrostat daily dose at week 24",
    2 * median(vt_osi$dose_end), 2, 20, "mg/day", "Pivonello 2020 [32730798] obs 7.4")
# LINC 3 reports the response RATE as its endpoint, not a single median
# percentage change, so this is a wide internal-consistency band rather than a
# published figure.
chk("LINC-3 osilodrostat: median mUFC reduction (derived, not a trial figure)",
    median(vt_osi$pct_change), -95, -35, "%", "Pivonello 2020 [32730798] derived")
chk("osilodrostat hypokalaemia (K < 3.5)",
    100 * mean(vt_osi$k_end < 3.5), 0, 40, "%", "Pivonello 2020 [32730798] obs 13")

cat("  ketoconazole, titrated ... ")
vt_ket <- cs_vtrial(n = NPT, pop = pop, drug = "ketoconazole", weeks = 24, start_rung = 2)
cat("done\n")
chk("Castinetti ketoconazole: UFC normalised",
    100 * mean(vt_ket$controlled), 32, 68, "%", "Castinetti 2014 [24471573] obs 49.3")
chk("Castinetti ketoconazole: >=50 % UFC fall without normalising",
    100 * mean(vt_ket$partial), 5, 45, "%", "Castinetti 2014 [24471573] obs 25.6")

cat("  metyrapone, titrated ... ")
vt_met <- cs_vtrial(n = NPT, pop = pop, drug = "metyrapone", weeks = 12, start_rung = 3)
cat("done\n")
chk("Verhelst metyrapone: cortisol controlled short term",
    100 * mean(vt_met$controlled), 55, 92, "%", "Verhelst 1991 [1657460] obs 75")

cat("  mifepristone, SEISMIC ... ")
vt_mif <- cs_vtrial(n = NPT, pop = pop, drug = "mifepristone", fixed_dose = 600, weeks = 24)
cat("done\n")
chk("SEISMIC mifepristone: glycaemic responders",
    100 * mean(vt_mif$glu_resp), 40, 85, "%", "Fleseriu 2012 [22466348] obs 60")
chk("SEISMIC mifepristone: blood-pressure responders",
    100 * mean(vt_mif$sbp_resp), 20, 65, "%", "Fleseriu 2012 [22466348] obs 38")
chk("mifepristone raises plasma ACTH (fold vs untreated)",
    median(vt_mif$acth_end) / median(vt_none$acth_end), 1.1, 4, "fold",
    "Fleseriu 2012 [22466348]")
chk("mifepristone does not lower UFC", median(vt_mif$pct_change), -10, 80, "%",
    "Fleseriu 2012 [22466348]")

cat("  cabergoline ... ")
vt_cab <- cs_vtrial(n = NPT, pop = pop, drug = "cabergoline", weeks = 24, start_rung = 2)
cat("done\n")
chk("cabergoline: sustained UFC control",
    100 * mean(vt_cab$controlled), 15, 55, "%", "Pivonello 2009 [18957500] obs 30-40")

cat("== 8. Surgery ==\n")
surg_ids <- vt_none$ID
surg <- lapply(head(surg_ids, min(length(surg_ids), 40)), function(i) {
  p <- as.list(pop[i, setdiff(names(pop), c("ID", "MAXRUNG"))])
  bl <- cs_baseline(p)
  o <- cs_run(c(p, list(TSURG = 24, RESECT = 1.0)), bl, NULL, days = 400, delta = 24)
  u <- cs_ufc(o)
  tibble(nadir = min(o$cortisol_total[o$time > 48 & o$time < 24*60]),
         ufc_d30 = u$UFC[which.min(abs(u$day - 30))],
         ufc_d360 = u$UFC[which.min(abs(u$day - 360))],
         acth_d360 = o$ACTH_pg[which.min(abs(o$time - 24*360))])
}) %>% bind_rows()
chk("post-TSS remission rate (UFC <= ULN at day 30)",
    100 * mean(surg$ufc_d30 <= CS_ULN_UFC), 70, 100, "%", "Petersenn 2015 [25599709] obs 70-90")
chk("post-TSS early hypocortisolism (nadir cortisol)",
    median(surg$nadir), 0, 4, "ug/dL", "Petersenn 2015 [25599709]")
chk("HPA recovery by 1 year: ACTH back in range",
    100 * mean(surg$acth_d360 >= 10 & surg$acth_d360 <= 46), 50, 100, "%",
    "Berr 2015 [25546155]")
rec <- cs_run(c(CS_PAR$CD, list(TSURG = 24, RESECT = 0.85, KTG = 0.00015, TMAX_T = 1.2)),
              BL$CD, NULL, days = 1825, delta = 24)
ru <- cs_ufc(rec)
chk("residual tumour: remission at day 90 then recurrence by 5 y",
    ru$UFC[which.min(abs(ru$day - 90))], 0, CS_ULN_UFC, "ug/24h", "Petersenn 2015 [25599709]")
chk("residual tumour: UFC above ULN at 5 years",
    tail(ru$UFC, 1), CS_ULN_UFC, 1000, "ug/24h", "Petersenn 2015 [25599709] ~20 % recur")
adx <- cs_run(c(CS_PAR$CD, list(TADX = 24)), BL$CD,
              c(cs_dose(15, "HC_G", 24, 365, start = 7),
                cs_dose(5, "HC_G", 24, 365, start = 13)), days = 365, delta = 1)
chk("bilateral adrenalectomy + hydrocortisone: UFC normalised",
    tail(cs_ufc(adx)$UFC, 1), 5, CS_ULN_UFC, "ug/24h", "Ritzel 2013 [23956347]")
chk("bilateral adrenalectomy: corticotroph escape (ACTH rise, Nelson risk)",
    cs_tail(adx, "ACTH_pg") / mn(C, "ACTH_pg"), 1.3, 20, "fold", "Ritzel 2013 [23956347]")

# ------------------------------------------------------------------ summary --
res <- bind_rows(CHECKS)
cat("\n================= VALIDATION SUMMARY =================\n")
print(as.data.frame(res %>% mutate(value = signif(value, 4))), row.names = FALSE)
cat(sprintf("\n%d / %d checks pass (%.0f %%)\n", sum(res$pass), nrow(res),
            100 * mean(res$pass)))
if (any(!res$pass)) {
  cat("\nFAILING CHECKS:\n")
  print(as.data.frame(res %>% filter(!pass) %>%
                        mutate(value = signif(value, 4))), row.names = FALSE)
}
write.csv(res, "cs_validation_results.csv", row.names = FALSE)
