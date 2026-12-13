## =============================================================================
## bpd_validation.R — structural, PK, fitted, held-out and falsifier checks for
## the BPD QSP model v2. Independent population: seed 2026, n = 300 per trial
## (the fit used seed 11, n = 150). Writes bpd_calibration.csv.
## Run from bronchopulmonary-dysplasia/:  Rscript bpd_validation.R > bpd_validation_output.txt
## =============================================================================
suppressMessages({ source("bpd_mrgsolve_model.R"); source("bpd_trials.R") })
N <- 300; SEED <- 2026
rows <- list()
add <- function(group, id, label, model, observed, lo, hi, source, note = "") {
  pass <- is.finite(model) && model >= lo && model <= hi
  rows[[length(rows) + 1]] <<- data.frame(group = group, id = id, check = label,
    model = signif(model, 3), observed = observed, accept = sprintf("[%s, %s]", signif(lo, 3), signif(hi, 3)),
    pass = pass, source = source, note = note, stringsAsFactors = FALSE)
  cat(sprintf("%-4s %-9s %-70s model %-8s obs %-14s %s\n", if (pass) "PASS" else "MISS", id,
              substr(label, 1, 70), signif(model, 3), observed, if (pass) "" else paste("accept", sprintf("[%s, %s]", signif(lo, 3), signif(hi, 3)))))
}
P <- function(key) .mk_pop(key, N, SEED)
TR <- function(key, ctl, trt, ...) bpd_trial(P(key), ctl, trt, ...)
t_start <- Sys.time()

## ---------------------------------------------------------------- STRUCTURAL
cat("== Structural\n")
healthy <- param(mod, KVILI = 0, KOX = 0, KCHO = 0, KURE = 0, KSEP = 0, KPDA = 0, KED = 0,
                 VA_DIET = 50)
inf <- BPD_reference; inf$CHORIO <- 0; inf$PDA0 <- 0
s <- bpd_sim_pop(inf, list(), tend = 25 * 7, delta = 1, m = healthy)
add("structural", "S1", "Uninjured vitamin-A-replete infant follows ALV_ideal: max |ALV% - 100| over 25 wk",
    max(abs(s$ALV_PCT - 100)), "0", 0, 0.5, "design")
add("structural", "S2", "Same infant: gate state drift max |VEGF-1|,|IGF-1|,|RA-1|", max(abs(c(s$VEGF, s$IGF, s$RA) - 1)), "0", 0, 1e-3, "design")
ext <- rbind(transform(BPD_reference, ID = 1, GA = 23, BW = 0.45, ETAL = 1.5, ETAD = 1.5, UREA0 = 1),
             transform(BPD_reference, ID = 2, GA = 28, BW = 1.1, CHORIO = 0),
             transform(BPD_reference, ID = 3, GA = 31, BW = 1.6, CHORIO = 0, PDA0 = 0, ETAL = -1.5))
nbad <- 0; minst <- Inf
cmts <- names(init(mod))
for (nm in names(BPD_scenarios)) {
  sc <- BPD_scenarios[[nm]]; e2 <- ext; if (!is.null(sc$ure)) e2$UREA0 <- sc$ure
  o <- bpd_sim_pop(e2, sc, tend = 120, delta = 1)
  nbad <- nbad + sum(!is.finite(as.matrix(o[, -1])))
  minst <- min(minst, min(as.matrix(o[, intersect(cmts, names(o))])))
}
add("structural", "S3", "18 scenarios x 3 extreme infants (GA 23-31): non-finite outputs", nbad, "0", 0, 0, "design")
add("structural", "S4", "Same runs: minimum state value", minst, ">= 0", -1e-6, Inf, "design")
d1 <- bpd_sim_pop(BPD_reference, list(ev = bpd_ev$dex_dart(23)), tend = 60)
add("structural", "S5", "PK mass balance: DART cumulative dexamethasone eliminated (mg/kg; dose 0.89)",
    tail(d1$DEXEQ, 1), "0.89", 0.88, 0.90, "Doyle 2006 schedule")
gp <- do.call(rbind, lapply(c(23.5, 24.5, 25.5, 26.5, 27.5, 28.5), function(g) {
  p <- bpd_vpop(N, SEED, ga_mean = g, ga_sd = 0.2, ga_min = g - 0.5, ga_max = g + 0.36)
  e <- bpd_endpoints(bpd_at(bpd_sim_pop(p, .uc()), p)); data.frame(GA = g, death = e[["death"]], bpd = e[["bpd_surv"]])
}))
print(gp)
add("structural", "S6", "GA gradient: death and BPD both fall monotonically from 23 to 28 wk (violations)",
    sum(diff(gp$death) > 0) + sum(diff(gp$bpd) > 0), "0", 0, 0, "Stoll 2010/2015")

## ------------------------------------------------------------------------ PK
cat("== Pharmacokinetics\n")
k <- bpd_sim_pop(transform(BPD_reference, BW = 0.75), list(ev = bpd_ev$caffeine(3)), tend = 30, delta = 0.25)
cl7 <- 24 * (mod@param$CAF_CLW + mod@param$CAF_CLP * 7 / 0.75)
add("PK", "P1", "Caffeine half-life at day 7, 0.75 kg (h)", log(2) * mod@param$CAF_V / cl7 * 24, "101 (mean)", 70, 140, "Charles 2008")
add("PK", "P2", "Caffeine trough on 5 mg/kg/d citrate, day 17 (mg/L)", k$Ccaf_o[k$time == 17], "therapeutic 5-25", 8, 25, "Lee 1997; Charles 2008")
add("PK", "P3", "Dexamethasone half-life, GA < 27 wk (h)", log(2) * mod@param$DEX_V1 / mod@param$DEX_CL1 * 24, "8.6", 8, 9.2, "Lugo 1996")
az <- bpd_sim_pop(transform(BPD_reference, UREA0 = 1), list(ev = bpd_ev$azi_aztec(1)), tend = 20, delta = 0.25)
add("PK", "P4", "Azithromycin 20 mg/kg: Cmax (mg/L)", max(az$Caz_o[az$time <= 1.9]), "~1-5 (Merchan 2015 model)", 1, 12, "Merchan 2015")
add("PK", "P5", "AZTEC regimen clears Ureaplasma: burden at day 11 / day 0", az$UREA[az$time == 11] / az$UREA[1], "eradication", 0, 0.01, "Merchan 2015")
pt <- P("tyson")
vc <- bpd_at(bpd_sim_pop(pt, list()), pt, day = 28); vt <- bpd_at(bpd_sim_pop(pt, list(ev = bpd_ev$vitA(2))), pt, day = 28)
add("PK", "P6", "Tyson: share with retinol < 0.70 umol/L, control (day 28)", mean(vc$Cret_o < 0.70), "0.54", 0.40, 0.68, "Tyson 1999")
add("PK", "P7", "Tyson: share with retinol < 0.70 umol/L, vitamin A (day 28)", mean(vt$Cret_o < 0.70), "0.25", 0.12, 0.38, "Tyson 1999")

## ------------------------------------------------- FITTED (independent pop)
cat("== Fitted targets re-evaluated on the independent population\n")
for (kk in names(bpd_cal)) {
  tg <- bpd_cal[[kk]]; v <- bpd_run_target(tg, n = N, seed = SEED)
  add("fitted", kk, tg$label, v, tg$obs, tg$obs * 0.9, tg$obs * 1.1, "see label")
}

## ---------------------------------------------------------------- HELD-OUT
cat("== Held-out\n")
## natural history
p23 <- P("ga23"); e23 <- bpd_endpoints(bpd_at(bpd_sim_pop(p23, .uc()), p23))
add("held-out", "H1", "Survival at 23 wk GA, actively treated", 1 - e23[["death"]], "0.558", 0.45, 0.66, "Bell 2022")
pn <- P("nichd"); en <- bpd_endpoints(bpd_at(bpd_sim_pop(pn, .uc()), pn))
add("held-out", "H2", "BPD (O2 at 36 wk) among survivors, 23-28 wk cohort", en[["bpd_surv"]], "0.42 (2003-07)", 0.37, 0.55, "Stoll 2010")
## CAP secondary outcomes
pc <- P("cap"); tc <- bpd_trial(pc, list(), list(ev = bpd_ev$caffeine(3)))
dppv <- .ppv_end(tc$sim_trt, pc) - .ppv_end(tc$sim_ctl, pc)
add("held-out", "H3", "CAP: positive pressure stopped earlier with caffeine (weeks)", dppv, "-1.0", -1.6, -0.4, "Schmidt 2006")
w <- function(sim) mean(sim$WT[sim$time == 17]) * 1000
add("held-out", "H4", "CAP: weight difference 2 wk after start (g)", w(tc$sim_trt) - w(tc$sim_ctl), "-23 (-32 to -13)", -40, -8, "Schmidt 2006")
add("held-out", "H5", "CAP: death RR (no difference)", tc$trt[["death"]] / tc$ctl[["death"]], "n.s.", 0.8, 1.15, "Schmidt 2006")
## inhaled / intratracheal budesonide
tn <- TR("neurosis", .uc(), .uc(list(ev = bpd_ev$bud_inh())))
add("held-out", "H6", "NEUROSIS: BPD RR inhaled budesonide", tn$trt[["bpd_surv"]] / tn$ctl[["bpd_surv"]], "0.74 (0.60-0.91)", 0.60, 0.91, "Bassler 2015")
add("held-out", "H7", "NEUROSIS: death RR", tn$trt[["death"]] / tn$ctl[["death"]], "1.24 (0.91-1.69)", 0.91, 1.69, "Bassler 2015")
ty <- TR("yeh", .uc(), .uc(list(ev = bpd_ev$bud_it(0.1, 2))))
add("held-out", "H8", "Yeh 2016: death or BPD RR, IT budesonide + surfactant", ty$trt[["death_or_bpd"]] / ty$ctl[["death_or_bpd"]], "0.58 (0.44-0.77)", 0.44, 0.77, "Yeh 2016")
tp <- TR("pluss", .uc(), .uc(list(ev = bpd_ev$bud_it(0.1, 1))))
add("held-out", "H9", "PLUSS: survival free of BPD, difference (pp)", 100 * (tp$trt[["surv_no_bpd"]] - tp$ctl[["surv_no_bpd"]]), "+2.7 (-2.1 to 7.4)", -2.1, 7.4, "Manley 2024")
## systemic steroids
td <- TR("dart", .uc(), .uc(list(ev = bpd_ev$dex_dart(23))),
         enrol = function(e) e$MV > 0.5 & e$FIO2 > 0.30, enrol_day = 22)
ext10 <- function(sim, pop) { r <- bpd_at(sim, pop, day = 33); sum(r$PSURV * (r$MV < 0.5)) / sum(r$PSURV) }
dx <- ext10(td$sim_trt, td$pop) - ext10(td$sim_ctl, td$pop)
cat(sprintf("     DART enrolled %d infants; extubated by day 10: dex %.2f, control %.2f\n", td$n,
            ext10(td$sim_trt, td$pop), ext10(td$sim_ctl, td$pop)))
add("held-out", "H10", "DART: extra infants extubated by day 10 of dexamethasone (pp)", 100 * dx, "+48 (60 vs 12 %)", 25, 70, "Doyle 2006")
add("held-out", "H11", "DART: O2 at 36 wk, dexamethasone minus control (pp)", 100 * (td$trt[["bpd_surv"]] - td$ctl[["bpd_surv"]]), "-6 (85 vs 91 %, n.s.)", -20, 2, "Doyle 2006")
te <- TR("premil", .uc(), .uc(list(ev = bpd_ev$dex_early(1))))
add("held-out", "H12", "Early dexamethasone: BPD RR (Cochrane, 17 RCTs)", te$trt[["bpd_surv"]] / te$ctl[["bpd_surv"]], "0.72 (0.63-0.82)", 0.63, 0.82, "Doyle 2021 (early)")
add("held-out", "H13", "Early dexamethasone: death or BPD RR", te$trt[["death_or_bpd"]] / te$ctl[["death_or_bpd"]], "0.88 (0.81-0.95)", 0.81, 0.95, "Doyle 2021 (early)")
th <- TR("premil", .uc(), .uc(list(ev = bpd_ev$hc_premiloc())))
add("held-out", "H14", "Early hydrocortisone: BPD RR (Cochrane, 9 RCTs)", th$trt[["bpd_surv"]] / th$ctl[["bpd_surv"]], "0.92 (0.81-1.06)", 0.81, 1.06, "Doyle 2021 (early)")
add("held-out", "H15", "Early hydrocortisone: death RR (Cochrane, 11 RCTs)", th$trt[["death"]] / th$ctl[["death"]], "0.80 (0.65-0.99)", 0.65, 0.99, "Doyle 2021 (early)")
tw <- TR("wat22", .uc(), .uc(list(ev = bpd_ev$hc_late(18))), enrol = function(e) e$MV > 0.5, enrol_day = 17)
add("held-out", "H16", "Watterberg 2022: survival without mod/sev BPD RR, late HC", tw$trt[["surv_no_modsev"]] / tw$ctl[["surv_no_modsev"]], "1.27 (0.93-1.74)", 0.93, 1.74, "Watterberg 2022")
ts <- TR("stop", .uc(), .uc(list(ev = bpd_ev$hc_stop(10))), enrol = function(e) e$MV > 0.5 & e$FIO2 > 0.25, enrol_day = 9)
add("held-out", "H17", "SToP-BPD: death or BPD OR, HC from day 7-14", .or(ts$trt[["death_or_bpd"]], ts$ctl[["death_or_bpd"]]), "0.87 (0.54-1.38)", 0.54, 1.38, "Onland 2019")
add("held-out", "H18", "SToP-BPD: death at 36 wk OR", .or(ts$trt[["death"]], ts$ctl[["death"]]), "0.59 (0.35-0.995)", 0.35, 0.995, "Onland 2019")
## ventilation strategy
tl <- TR("lisa", .uc(), .uc(list(par = list(LISA = 1))))
add("held-out", "H19", "LISA vs ETT surfactant: death or BPD RR", tl$trt[["death_or_bpd"]] / tl$ctl[["death_or_bpd"]], "0.59 (0.48-0.73)", 0.48, 0.73, "Abdel-Latif 2021")
add("held-out", "H20", "LISA: BPD among survivors RR", tl$trt[["bpd_surv"]] / tl$ctl[["bpd_surv"]], "0.57 (0.45-0.74)", 0.45, 0.74, "Abdel-Latif 2021")
## oxygen targets
to <- TR("support", .uc(), .uc(list(par = list(SPO2LO = 1))))
add("held-out", "H21", "NeOProM: death RR, lower SpO2 target", to$trt[["death"]] / to$ctl[["death"]], "1.17 (1.04-1.31)", 1.04, 1.31, "Askie 2018")
## Ureaplasma / azithromycin
ta <- TR("aztec", .uc(), .uc(list(ev = bpd_ev$azi_aztec(1))))
add("held-out", "H22", "AZTEC: survival without mod/sev BPD OR, azithromycin", .or(ta$trt[["surv_no_modsev"]], ta$ctl[["surv_no_modsev"]]), "0.84 (0.55-1.29)", 0.55, 1.29, "Lowe 2024")
tb <- TR("ballard", .uc(), .uc(list(ev = bpd_ev$azi_ballard(1))))
add("held-out", "H23", "Ballard 2011 Ureaplasma subgroup: BPD azithro minus placebo (pp)", 100 * (tb$trt[["bpd_surv"]] - tb$ctl[["bpd_surv"]]), "-21 (73 vs 94 %)", -40, -5, "Ballard 2011")
## PDA
tg <- TR("oscar", .uc(), .uc(list(par = list(PDA_TX = 3))))
add("held-out", "H24", "Baby-OSCAR: death or mod/sev BPD RR, early ibuprofen", tg$trt[["death_or_modsev"]] / tg$ctl[["death_or_modsev"]], "1.09 (0.98-1.20)", 0.98, 1.20, "Gupta 2024")
tbn <- TR("benedu", .uc(list(par = list(PDA_TX = 2))), .uc())
add("held-out", "H25", "BeNeDuctus: BPD, expectant minus early ibuprofen (pp)", 100 * (tbn$trt[["bpd_surv"]] - tbn$ctl[["bpd_surv"]]), "-17.6 (-30.2 to -5.0)", -30.2, -5.0, "Hundscheid 2023")
## iNO
ti <- TR("nocld", .uc(), .uc(list(par = list(INO_PPM = 20, INO_T0 = 10, INO_T1 = 34))), enrol = function(e) e$MV > 0.5, enrol_day = 9)
add("held-out", "H26", "NO CLD: survival without BPD, iNO minus placebo (pp)", 100 * (ti$trt[["surv_no_bpd"]] - ti$ctl[["surv_no_bpd"]]), "+7.1 (43.9 vs 36.8)", 1, 14, "Ballard 2006")

## -------------------------------------------------------------- FALSIFIERS
cat("== Falsifiers\n")
pf <- P("nichd")
tf <- bpd_trial(pf, .uc(), .uc(list(par = list(FURO_T0 = 21, FURO_T1 = 35))))
fio <- function(sim) mean(sim$FIO2[sim$time == 28])
add("falsifier", "F1", "Furosemide d21-35 lowers FiO2 on day 28 (difference)", fio(tf$sim_trt) - fio(tf$sim_ctl), "< 0", -1, -0.002, "Stewart 2011")
add("falsifier", "F2", "Furosemide d21-35: BPD RR at 36 wk (no lasting effect)", tf$trt[["bpd_surv"]] / tf$ctl[["bpd_surv"]], "~1", 0.95, 1.02, "Stewart 2011")
m0 <- param(mod, CAF_EMAX = 0)
add("falsifier", "F3", "CAP with caffeine Emax 0: BPD OR", bpd_run_target(bpd_cal$C4, N, SEED, m = m0), "1", 0.999, 1.001, "design")
m0 <- param(mod, GR_EMAXR = 0, GR_ECOMP = 0, AG_GR = 0, AI_GR = 0, AW_GR = 0)
add("falsifier", "F4", "PREMILOC with all GR effects 0: OR", bpd_run_target(bpd_cal$C6, N, SEED, m = m0), "1", 0.999, 1.001, "design")
m0 <- param(mod, WR = 0)
add("falsifier", "F5", "Tyson with retinoate gate weight 0: RR", bpd_run_target(bpd_cal$C8, N, SEED, m = m0), "1", 0.999, 1.001, "design")
tm <- BPD_timing(c(1, 21))
add("falsifier", "F6", "Timing: the same anti-inflammatory exposure from day 1 beats day 21 (ALV% diff)",
    tm$ALV_pct_strong90[1] - tm$ALV_pct_strong90[2], "> 0", 0.1, Inf, "v1 central claim")

## ------------------------------------------------------------------ SUMMARY
res <- do.call(rbind, rows)
write.csv(res, "bpd_calibration.csv", row.names = FALSE)
cat("\n== Summary\n")
print(table(res$group, res$pass))
cat(sprintf("TOTAL %d/%d checks pass\n", sum(res$pass), nrow(res)))
cat("run time:", format(Sys.time() - t_start), "\n")
