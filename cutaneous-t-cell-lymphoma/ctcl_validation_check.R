################################################################################
# Cutaneous T-cell lymphoma QSP model (v2) - validation suite
# 피부 T세포 림프종 QSP 모델 검증 스크립트
#
#   Rscript ctcl_validation_check.R          (~6-8 min; virtual populations)
#
# Writes ctcl_validation_results.csv (one row per check) and prints a summary.
#   A  structure: compile, steady state of every stage, neutral directions,
#      positivity, hazards
#   B  pharmacokinetics against published values
#   C  stage set points against the ISCL/EORTC TNMB definitions
#   D  natural history against Agar 2010 (fitted: KEVO, HDIS, HD50)
#   E  fitted potencies reproduce their single trial target (virtual pops)
#   F  held-out predictions (not fitted); failures here are recorded misses
#   G  solver robustness
# Section F is allowed to fail: those rows are the model's documented misses.
################################################################################
suppressPackageStartupMessages({ library(mrgsolve); library(dplyr) })
here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
         grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), error = function(e) getwd())
if (is.na(here) || !nzchar(here)) here <- getwd()
setwd(here)
source("ctcl_calibration.R", local = TRUE)   # also sources the model

RES <- list()
chk <- function(section, name, value, lo, hi, units = "", note = "") {
  ok <- is.finite(value) && value >= lo && value <= hi
  RES[[length(RES) + 1]] <<- data.frame(section = section, check = name,
    value = signif(value, 5), lower = lo, upper = hi, units = units, pass = ok,
    note = note, stringsAsFactors = FALSE)
  cat(sprintf("%-4s %-2s %-62s %11.4g  [%g, %g] %s\n", ifelse(ok, "PASS", "FAIL"),
              section, name, value, lo, hi, units))
  invisible(ok)
}
sim <- function(m, e = NULL, end = 730, delta = 1)
  as.data.frame(if (is.null(e)) mrgsim(m, end = end, delta = delta)
                else mrgsim(m, events = e, end = end, delta = delta))

# =============================================================================
# A. structure
# =============================================================================
cm <- names(init(ctcl_mod))
chk("A", "number of ODE states", length(cm), 60, 80)
pdoc <- mrgsolve:::details(ctcl_mod)
chk("A", "parameters without description", sum(!nzchar(pdoc$descr[pdoc$block == "PARAM"])), 0, 0)
for (s in CTCL_STAGES) {
  pt <- ctcl_patient(s); x <- sim(param(pt$mod, KEVO = 0), end = 365, delta = 365)
  v0 <- unlist(x[1, cm]); v1 <- unlist(x[2, cm]); keep <- !cm %in% c("HZI", "HZD")
  rel <- max(abs(v1 - v0)[keep] / pmax(abs(v0[keep]), 1e-6))
  chk("A", paste0("steady state, stage ", s, " (max rel drift / yr)"), rel, 0, 1e-6)
}
a <- sim(ctcl_patient("IVA1", cov = list(FRES = 0.05))$mod, end = 365, delta = 365)
b <- sim(ctcl_patient("IVA1", cov = list(FRES = 0.50))$mod, end = 365, delta = 365)
chk("A", "resistant fraction is a neutral direction (CLONET, FRES 5% vs 50%)",
    abs(a$CLONET[2] - b$CLONET[2]) / a$CLONET[2], 0, 1e-6)
a <- sim(ctcl_patient("IVA1", cov = list(CCR4 = 0.3))$mod, end = 365, delta = 365)
b <- sim(ctcl_patient("IVA1", cov = list(CCR4 = 1.0))$mod, end = 365, delta = 365)
chk("A", "CCR4 level does not change the untreated course", abs(a$CLONET[2] - b$CLONET[2]) / a$CLONET[2], 0, 1e-6)
all <- ctcl_run_all()
chk("A", "most negative state over 24 scenarios", min(as.matrix(all[, setdiff(cm, c("HZI", "HZD"))])), -1e-6, Inf)
chk("A", "cumulative hazards start at zero", max(abs(all$HZD[all$time == 0]), abs(all$HZI[all$time == 0])), 0, 1e-12)
chk("A", "24 scenarios run to completion", length(unique(all$scenario)), 24, 24)

# =============================================================================
# B. pharmacokinetics (clone clamped; PK is independent of disease)
# =============================================================================
m0 <- param(ctcl_mod, CLAMP = 1)
x <- sim(m0, ev(amt = 75, cmt = "MOG1"), 120, 0.05); tt <- x$time >= 60
chk("B", "mogamulizumab Cmax, 1 mg/kg (ug/mL)", max(x$CMOGP), 15, 30, "ug/mL", "label ~20-25")
chk("B", "mogamulizumab terminal t1/2 (d)", log(2) / -coef(lm(log(x$CMOGP[tt]) ~ x$time[tt]))[[2]], 14, 21, "d", "Mukai 2020: 17 d")
x <- sim(m0, ev_brentuximab(75, 1), 21, 0.01); tt <- x$time >= 10
chk("B", "brentuximab vedotin ADC Cmax, 1.8 mg/kg", max(x$CBVP), 25, 40, "ug/mL", "Younes 2010: ~32")
chk("B", "ADC terminal t1/2 (d)", log(2) / -coef(lm(log(x$CBVP[tt]) ~ x$time[tt]))[[2]], 4, 7, "d", "label 4-6 d")
chk("B", "MMAE Cmax", max(x$CMMP), 3, 7, "ng/mL", "Younes 2010: ~5")
chk("B", "MMAE tmax", x$time[which.max(x$CMMP)], 1, 3, "d", "label 1-3 d")
x <- sim(m0, ev(amt = 25.9, rate = 25.9 / (4 / 24), cmt = "ROM"), 2, 0.001)
chk("B", "romidepsin Cmax, 14 mg/m2 over 4 h", max(x$CROMP), 250, 500, "ng/mL", "label 377")
chk("B", "romidepsin AUC", sum(x$CROMP) * 0.001 * 24, 1100, 2100, "ng.h/mL", "Woo 2009")
x <- sim(m0, ev(amt = 400, cmt = "VORD"), 2, 0.001)
chk("B", "vorinostat Cmax, 400 mg", max(x$CVORP), 200, 500, "ng/mL", "Kelly 2005: 1.2 uM = 319")
chk("B", "vorinostat AUC", sum(x$CVORP) * 0.001 * 24 / 1000, 1.1, 2.2, "ug.h/mL", "Kelly 2005: 6 uM.h")
x <- sim(m0, ev(amt = 3, cmt = "IFND"), 3, 0.001)
chk("B", "interferon alfa Cmax, 3 MU SC", max(x$CIFNP), 8, 60, "IU/mL")
chk("B", "interferon alfa tmax", 24 * x$time[which.max(x$CIFNP)], 3, 12, "h")

# =============================================================================
# C. stage set points = ISCL/EORTC TNMB
# =============================================================================
tnmb <- list(IA = c(1, 0, 0, 0), IB = c(2, 0, 0, 0), IIA = c(2, 1.5, 0, 0), IIB = c(3, 0, 0, 0),
             IIB_LCT = c(3, 0, 0, 0), IIIA = c(4, 0, 0, 0), IIIB = c(4, 0.5, 0, 1),
             IVA1 = c(4, 1, 0, 2), IVA2 = c(4, 3, 0, 2), IVB = c(4, 3, 1, 2))
base <- do.call(rbind, lapply(CTCL_STAGES, function(s) cbind(stage = s, sim(ctcl_patient(s)$mod, end = 1, delta = 1)[1, ])))
for (s in CTCL_STAGES) {
  r <- base[base$stage == s, ]; t <- tnmb[[s]]
  okN <- if (s == "IIA") r$NSCORE %in% 1:2 else if (s %in% c("IIIB", "IVA1")) r$NSCORE <= 2 else r$NSCORE == t[2]
  if (s %in% c("IVA2", "IVB")) okN <- r$NSCORE == 3
  chk("C", paste0("stage ", s, " TNMB = definition (T", r$TSKIN, " N", r$NSCORE, " M", r$MSCORE, " B", r$BSCORE, ")"),
      as.numeric(r$TSKIN == t[1] && okN && r$MSCORE == t[3] && r$BSCORE == t[4]), 1, 1)
}
chk("C", "IVA1 Sezary count >= 1000/uL (B2)", base$SEZCT[base$stage == "IVA1"], 1000, 1e5, "/uL")
chk("C", "IA mSWAT", base$MSWAT[base$stage == "IA"], 1, 15)
chk("C", "TARC rises with stage (IA<IB<IIB<IIIA<IVA1)",
    as.numeric(all(diff(base$TARC[match(c("IA", "IB", "IIB", "IIIA", "IVA1"), base$stage)]) > 0)), 1, 1, "", "Kakinuma 2003")
chk("C", "Sezary-syndrome TARC (pg/mL)", base$TARC[base$stage == "IVA1"], 3000, 30000, "pg/mL")
chk("C", "IVB LDH above ULN (U/L)", base$LDH[base$stage == "IVB"], 250, 1000, "U/L")
chk("C", "pruritus NRS higher in SS than IA", base$PRUR[base$stage == "IVA1"] - base$PRUR[base$stage == "IA"], 3, 10)

# =============================================================================
# D. natural history (fitted to Agar 2010 5-year DSS)
# =============================================================================
agar <- c(IA = .98, IB = .89, IIA = .89, IIB = .56, IIIA = .57, IIIB = .48, IVA1 = .41, IVA2 = .23, IVB = .18)
nh <- ctcl_natural_history(5)
for (s in names(agar))
  chk("D", paste0("5-y DSS stage ", s, " vs Agar 2010 ", agar[[s]]), nh$DSS[nh$stage == s], agar[[s]] - 0.10, agar[[s]] + 0.10)
chk("D", "IA mSWAT 5-y growth (stable early disease)", nh$mSWAT_end[nh$stage == "IA"] / nh$mSWAT0[nh$stage == "IA"], 0.9, 1.5)
chk("D", "5-y OS < DSS (background + infection)", as.numeric(all(nh$OS < nh$DSS)), 1, 1)

# =============================================================================
# E. fitted potencies reproduce their target (virtual populations, n = 60)
# =============================================================================
vpr <- function(vp, f, end = 546, m = ctcl_mod) ctcl_vp_run(CTCL_VPS[[vp]](60), f, end = end, mod = m)
R <- list()
R$mog  <- vpr("mavoric", function(r) ev_mogamulizumab(75, 546))
R$vor  <- vpr("mavoric", function(r) ev_vorinostat(546))
R$none <- vpr("mavoric", function(r) NULL)
R$bv   <- vpr("alcanza", function(r) ev_brentuximab(75, 16))
R$pc   <- vpr("alcanza", function(r) if (r$id %% 2) ev_methotrexate(546) else ev_bexarotene(1.85, 546))
R$bvlo <- ctcl_vp_run(transform(CTCL_VPS$alcanza(60), CD30 = 0.03), function(r) ev_brentuximab(75, 16), end = 546)
R$rom  <- vpr("refract", function(r) ev_romidepsin(1.85, 12))
R$bex  <- vpr("advanced", function(r) ev_bexarotene(1.85, 546))
R$gem  <- vpr("advanced", function(r) ev_gemcitabine(1.85, 6), 365)
R$ifn  <- vpr("early", function(r) ev_interferon(365), 365)
R$uvb  <- vpr("early", function(r) ev_nbuvb(180), 365)
R$chl  <- vpr("early", function(r) ev_chlormethine(365), 365)
R$mtx  <- vpr("plaque", function(r) ev_methotrexate(365), 365)
R$tseb <- vpr("tseb", function(r) ev_tseb(12, 12), 365)
R$alem <- vpr("sezary", function(r) ev_alemtuzumab(84), 365)
R$ecp  <- vpr("sezary", function(r) ev_ecp(546))
o <- lapply(R, ctcl_orr)
fit <- list(c("vor", "skin", .16, "MAVORIC vorinostat skin"), c("mog", "blood", .68, "MAVORIC mogamulizumab blood"),
            c("bv", "global4", .50, "ALCANZA MF ORR4"), c("rom", "global", .34, "Whittaker 2010"),
            c("bex", "global", .45, "Duvic 2001"), c("gem", "global", .68, "Duvic 2006"),
            c("ifn", "global", .55, "Olsen 2003"), c("uvb", "global", .75, "Phan 2019"),
            c("mtx", "global", .33, "Zackheim 2003"), c("tseb", "skin", .88, "Hoppe 2015"))
for (f in fit) chk("E", paste0("fitted: ", f[4], " ORR (", f[2], ")"), o[[f[1]]][[f[2]]],
                   as.numeric(f[3]) - 0.08, as.numeric(f[3]) + 0.08)
chk("E", "fitted: mogamulizumab-associated rash incidence (grade >= 1)", mean(R$mog$MAR_max >= 1), 0.16, 0.32, "", "MAVORIC 24%")
chk("E", "fitted: chlormethine gel ORR (Lessin 2013, mSWAT 47%)", o$chl[["global"]], 0.39, 0.55)
chk("E", "fitted: ECP monotherapy in SS ORR (Scarisbrick 2008, ~55%)", o$ecp[["global"]], 0.47, 0.63)
chk("E", "untreated arm: no responses", o$none[["global"]], 0, 0)

# =============================================================================
# F. held-out predictions (not fitted)
# =============================================================================
pfs <- function(r) ctcl_median_time(r$PFS_day, 546)
chk("F", "MAVORIC mogamulizumab skin ORR (42%)", o$mog[["skin"]], 0.30, 0.55)
chk("F", "MAVORIC mogamulizumab global ORR (28%)", o$mog[["global"]], 0.15, 0.42)
chk("F", "MAVORIC vorinostat global ORR (4.8%)", o$vor[["global"]], 0, 0.15)
chk("F", "MAVORIC vorinostat blood ORR (~18%)", o$vor[["blood"]], 0.05, 0.35)
chk("F", "MAVORIC global ORR mog > vor", o$mog[["global"]] - o$vor[["global"]], 0.10, 1)
chk("F", "MAVORIC median PFS vorinostat (94 d)", ifelse(is.na(pfs(R$vor)), 999, pfs(R$vor)), 56, 168, "d")
chk("F", "MAVORIC median PFS mogamulizumab (234 d)", ifelse(is.na(pfs(R$mog)), 999, pfs(R$mog)), 168, 365, "d")
chk("F", "untreated refractory patients progress (median PFS)", ifelse(is.na(pfs(R$none)), 999, pfs(R$none)), 56, 280, "d")
ss <- R$mog$stage %in% c("IIIB", "IVA1", "IVA2")
chk("F", "MAVORIC: mogamulizumab global ORR higher in SS than MF", mean(R$mog$global_resp[ss]) - mean(R$mog$global_resp[!ss]), 0.01, 1)
chk("F", "ALCANZA physician's-choice ORR4 (MTX/bexarotene, ~10%)", o$pc[["global4"]], 0, 0.25)
chk("F", "ALCANZA ORR4 BV > physician's choice", o$bv[["global4"]] - o$pc[["global4"]], 0.15, 1)
chk("F", "BV: CD30 < 5% responds less than CD30 >= 10% (Kim 2015)", o$bv[["global4"]] - o$bvlo[["global4"]], 0.05, 1)
chk("F", "low-dose alemtuzumab in SS ORR (Bernengo 2007, 85%)", o$alem[["global"]], 0.65, 1)
R$ecpifn <- vpr("sezary", function(r) c(ev_ecp(546), ev_interferon(546)))
chk("F", "ECP + interferon in SS more active than ECP alone", ctcl_orr(R$ecpifn)[["global"]] - o$ecp[["global"]], 0.05, 1)
pt <- ctcl_patient("IIB")
ttnt <- function(e) ctcl_endpoints(sim(pt$mod, e, 730))$TTNT_day
t_ifn <- ttnt(ev_interferon(546)); t_gem <- ttnt(ev_gemcitabine(1.85, 6)); t_tseb <- ttnt(ev_tseb(12, 12))
chk("F", "Hughes 2015: TTNT interferon > gemcitabine (typical IIB)", ifelse(is.na(t_ifn), 730, t_ifn) - t_gem, 1, Inf, "d")
chk("F", "Hoppe 2015: TSEB durability (TTNT, median DOR ~490 d)", t_tseb, 350, 730, "d")
e1 <- E1_effector_not_exposure()
chk("F", "E1: skin response is dose-independent (3 vs 1 mg/kg, points)", abs(e1$best_mSWAT_drop_pct[2] - e1$best_mSWAT_drop_pct[1]), 0, 2)
chk("F", "E1: more skin effectors -> more skin response (NKRSK 1.0)", e1$best_mSWAT_drop_pct[3] - e1$best_mSWAT_drop_pct[1], 0.5, 100)
e5 <- E5_tseb_paradox()
chk("F", "E5: TSEB depletes skin CD8 by day 30 (fraction left)", e5$skin_CD8[2] / e5$skin_CD8[1], 0, 0.5)
e6 <- E6_residency_sweep()
chk("F", "E6: Sezary count rises monotonically as CD69 falls", as.numeric(all(diff(e6$Sezary_per_uL) > 0)), 1, 1)
e3 <- E3_hdac_then_adc()
chk("F", "E3: romidepsin pre-treatment raises CD30 and improves BV", e3$best_skin_pct[2] - e3$best_skin_pct[1], 2, 100)
e4 <- E4_superantigen("IIB")
chk("F", "Lindahl 2019: antibiotic course lowers mSWAT (day 120, %)", 100 * (1 - e4$mSWAT_abx[3] / e4$mSWAT_no_abx[3]), 10, 100, "%")
xb <- sim(pt$mod, ev_bexarotene(1.85, 546), 180)
chk("F", "bexarotene: central hypothyroidism (FT4 < 0.8 ng/dL)", min(xb$FT4), 0, 0.8, "ng/dL", "Sherman 1999")
chk("F", "bexarotene: hypertriglyceridaemia (TG, mg/dL)", max(xb$TG), 200, 800, "mg/dL", "Duvic 2001: 79%")
xbv <- sim(pt$mod, ev_brentuximab(75, 16), 365)
chk("F", "BV: neuropathy grade after 16 cycles (typical)", max(xbv$PN), 1, 2.5, "grade", "ALCANZA 67% any grade")
chk("F", "BV: ANC nadir (typical)", min(xbv$CIRC), 1.0, 3.5, "10^9/L")

# =============================================================================
# G. solver robustness
# =============================================================================
for (nm in c("11 Sezary IVA1 - mogamulizumab 1 mg/kg (MAVORIC)", "15 CD30-high IIB - brentuximab vedotin x16")) {
  sc <- ctcl_scenarios()[[nm]]
  a <- ctcl_run(sc, update(ctcl_mod, rtol = 1e-6, atol = 1e-8))
  b <- ctcl_run(sc, update(ctcl_mod, rtol = 1e-10, atol = 1e-12, hmax = 0.1))
  chk("G", paste0("tolerance/hmax invariance, ", substr(nm, 1, 32)), max(abs(a$MSWAT - b$MSWAT) / pmax(b$MSWAT, 1)), 0, 1e-3)
}

res <- do.call(rbind, RES)
write.csv(res, "ctcl_validation_results.csv", row.names = FALSE)
cat("\n==== SUMMARY ====\n")
print(res %>% group_by(section) %>% summarise(n = n(), pass = sum(pass)), n = 20)
cat(sprintf("TOTAL %d / %d pass (section F failures are recorded misses)\n", sum(res$pass), nrow(res)))
cat("Section A-E, G failures:", sum(!res$pass & res$section != "F"), "\n")
