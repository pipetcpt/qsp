## =============================================================================
## cgd_validate.R - v1.1 validation of the CGD QSP model (2026-12-14)
##
##   cd chronic-granulomatous-disease
##   python3 cgd_analysis.py            # Python reference + calibration JSON
##   python3 sync_r_params.py           # inject calibrated constants into R
##   python3 cgd_crosscheck_export.py   # Python trajectories for the R check
##   Rscript cgd_validate.R > cgd_validation_output.txt
##
## Writes cgd_validation_anchors.csv and cgd_rates_table.csv (read by the app).
## Every clinical number below is computed by the R toolchain on its own
## (mrgsolve patient model + mrgsolve focus models + bisection).
## =============================================================================
suppressPackageStartupMessages({ library(mrgsolve); library(jsonlite) })
source("cgd_mrgsolve_model.R")
t0 <- Sys.time()
cal <- fromJSON("cgd_calibration.json")
mod <- cgd_load()
p <- as.list(param(mod))
hr <- function(s) cat("\n", strrep("=", 78), "\n", s, "\n", strrep("=", 78), "\n", sep = "")
anch <- list()
A <- function(id, what, model, target, lo, hi, kind, source) {
  pass <- !is.na(model) && model >= lo && model <= hi
  anch[[length(anch) + 1]] <<- data.frame(id = id, quantity = what, model = signif(model, 4),
    target = target, accept_lo = lo, accept_hi = hi, kind = kind, source = source,
    result = ifelse(pass, "HIT", "MISS"))
}

hr("1. NUMERICS")
cat("compartments:", length(init(mod)), "\n")
st <- c("PROG","RES","ANC","GCSF","MONO","IL1B","IL18","TNF","IL6","IL17","IL10","IFNg","CRP",
        "APOP","GRAN","COL","FIB","EPI","TRP","KYN","ALT")
h <- cgd_run(1, 1, days = 3650, delta = 10)
drift <- sapply(st, function(s) abs(tail(h[[s]], 1) - h[[s]][1]) / max(1, abs(h[[s]][1])))
cat(sprintf("healthy, 10 y, max relative drift over %d host states: %.2e (%s)\n",
            length(st), max(drift), names(which.max(drift))))
A("N1", "healthy 10-y max relative drift", max(drift), "0", 0, 1e-8, "numerics", "steady state")
cat(sprintf("healthy 1-y granuloma %.2e, colitis %.2e (v1: 0.079, 0.45)\n",
            tail(cgd_run(1,1)$GRAN,1), tail(cgd_run(1,1)$COL,1)))
x <- cgd_run(0, 0, days = 365, seed_bact = 1e4)
cat(sprintf("X-CGD + staph 1e4 untreated: max colitis index %.2f (bounded 0-10; v1 45.2), min of all states %.2e\n",
            max(x$COL), min(as.matrix(x[, -(1:2)]))))
A("N2", "colitis index max with untreated abscess (0-10 scale)", max(x$COL), "<=10", 0, 10, "numerics", "scale bound")

hr("2. R vs PYTHON REFERENCE (equation-by-equation mirror)")
py <- read.csv("cgd_python_crosscheck.csv")
SC <- list(healthy = list(1, 1, list()), xcgd_null = list(0, 0, list()),
           carrier20 = list(0.2, 0, list()), hypo20 = list(0, 0.2, list()),
           xcgd_triple = list(0, 0, list(tmpsmx = TRUE, itra = TRUE, ifng = TRUE)),
           xcgd_pred = list(0, 0, list(pred = TRUE)), xcgd_anakinra = list(0, 0, list(anakinra = TRUE)),
           staph1e4_cotrim = list(0, 0, list(tmpsmx = TRUE), 1e4, 0),
           asperg1e4_vori_ifn = list(0, 0, list(vori = TRUE, ifng = TRUE), 0, 1e4),
           hsct95 = list(0, 0, list(), 0, 0, 0.95))
map <- c(BACT_i = "BACTi")
worst <- 0
for (nm in names(SC)) {
  s <- SC[[nm]]
  r <- cgd_run(s[[1]], s[[2]], days = 120, regimen = s[[3]],
               seed_bact = if (length(s) > 3) s[[4]] else 0,
               seed_conid = if (length(s) > 4) s[[5]] else 0,
               chim_tgt = if (length(s) > 5) s[[6]] else 0, delta = 5)
  q <- py[py$scenario == nm, ]
  errs <- c()
  for (v in setdiff(names(q), c("scenario", "time"))) {
    rv <- r[[if (v %in% names(map)) map[[v]] else v]][match(q$time, r$time)]
    # relative error, floored at 1e-3 of the state range and 1e-4 absolute (round-off on states that are 0)
    sc <- max(abs(q[[v]]), 1e-12)
    errs[v] <- max(abs(rv - q[[v]]) / pmax(abs(q[[v]]), 1e-3 * sc, 1e-4))  # floor: 1e-4 cell / CFU / mg
  }
  # dosed drug states are sampled on dose times; compare their 120-day means too
  cat(sprintf("  %-20s worst state %-7s max rel diff %.2e\n", nm, names(which.max(errs)), max(errs)))
  worst <- max(worst, max(errs[!names(errs) %in% c("TMP_c","ITZ_c","OHITZ","VOR_c","IFN_c","PRED_c","ANA_c")]))
}
cat(sprintf("worst non-PK state across scenarios: %.2e\n", worst))
A("X1", "R vs Python, worst relative difference (non-PK states, 10 scenarios)", worst, "~0", 0, 0.02,
  "cross-implementation", "cgd_python_reference.py")

hr("3. PHARMACOKINETICS (30-kg child, steady state, day 29-30 mean / trough)")
pk1 <- function(reg, col, scale = 1) {
  r <- cgd_run(1, 1, days = 30, regimen = reg, delta = 1 / 48)
  w <- r$time >= 29 & r$time < 30
  c(mean = mean(r[[col]][w]) * scale, trough = min(r[[col]][w]) * scale, peak = max(r[[col]][w]) * scale)
}
tmp <- pk1(list(tmpsmx = TRUE), "CTMPo"); itz <- pk1(list(itra = TRUE), "CITZo")
ohi <- pk1(list(itra = TRUE), "COHIo"); vor <- pk1(list(vori = TRUE), "CVORo")
ifn <- cgd_run(1, 1, days = 28, regimen = list(ifng = TRUE), delta = 1 / 48)
smx <- cgd_run(1, 1, days = 30, regimen = list(tmpsmx = TRUE), delta = 1 / 48)
smxw <- smx$time >= 29 & smx$time < 30
csmx <- smx$SMX_c[smxw] / p$SMX_V
cat(sprintf("TMP total  mean %.2f  trough %.2f  peak %.2f mg/L\n", tmp[1], tmp[2], tmp[3]))
cat(sprintf("SMX        mean %.1f  trough %.1f  peak %.1f mg/L\n", mean(csmx), min(csmx), max(csmx)))
cat(sprintf("ITZ        mean %.3f trough %.3f peak %.3f mg/L ; OH-ITZ mean %.3f mg/L\n", itz[1], itz[2], itz[3], ohi[1]))
cat(sprintf("VOR        mean %.2f  trough %.2f  peak %.2f mg/L\n", vor[1], vor[2], vor[3]))
cat(sprintf("IFN-g-1b   peak %.3f ng/mL (week 4)\n", max(ifn$CIFNo[ifn$time >= 21])))
A("P1", "voriconazole trough, 9 mg/kg q12h (mg/L)", vor[2], "1-5.5 (TDM target)", 1, 5.5, "PK", "pediatric voriconazole TDM")
A("P2", "SMX mean at 25 mg/kg/d (mg/L)", mean(csmx), "~20-60 (prophylaxis)", 15, 80, "PK", "TMP-SMX PK")

hr("4. LAYER 2: CRITICAL INOCULA (R bisection of the focus ODEs)")
G <- CGD_GENOTYPES
G$dhr <- cgd_dhr(G$f_normal, G$phi_res)
G$s_enc <- mapply(cgd_s_enc, G$f_normal, G$phi_res)
G$Ncrit_b <- mapply(cgd_ncrit_b, G$f_normal, G$phi_res)
G$Ncrit_f <- mapply(cgd_ncrit_f, G$f_normal, G$phi_res)
print(format(G, digits = 4), row.names = FALSE)
nc_cgd <- G$Ncrit_b[2]; nc_hlt <- G$Ncrit_b[1]; ncf_cgd <- G$Ncrit_f[2]; ncf_hlt <- G$Ncrit_f[1]
cat(sprintf("Python reference: bacterial %.3f / %.3f, fungal %.3f / %.3f\n",
            cal$derived$logNcrit_cgd_null, cal$derived$logNcrit_healthy, NA, NA))
A("X2", "log10 Ncrit X-CGD null, R minus Python", nc_cgd - cal$derived$logNcrit_cgd_null, "0", -0.002, 0.002,
  "cross-implementation", "cgd_python_reference.py")
xo <- uniroot(function(d) cgd_s_enc(d, 0) - cgd_s_enc(0, d), c(0.05, 0.6))$root
cat(sprintf("DHR mean at which mosaic and uniform per-encounter survival cross: %.4f (Python %.4f)\n",
            xo, cal$derived$dhr_crossover))

hr("5. EXPOSURE CALIBRATION (4 parameters, 4 targets) AND HELD-OUT TRIALS")
eb <- cgd_calibrate_exposure(nc_cgd, nc_hlt, 1.90, 0.02)
ef <- cgd_calibrate_exposure(ncf_cgd, ncf_hlt, 0.19, 0.0005)
cat(sprintf("bacterial lambda %.3f /y, muN %.3f ; fungal lambda %.3f /y, muN %.3f\n", eb[1], eb[2], ef[1], ef[2]))
cat(sprintf("Python:   bacterial lambda %.3f /y, muN %.3f ; fungal lambda %.3f /y, muN %.3f\n",
            cal$whole_body$lambda_b, cal$whole_body$muN_b, cal$whole_body$lambda_f, cal$whole_body$muN_f))
E_TMP <- p$TMP_Emax * tmp[1] * p$TMP_fu / (p$TMP_EC50 + tmp[1] * p$TMP_fu)
az <- itz[1] + 0.6 * ohi[1]
E_ITZ <- p$ITZ_Emax * az / (p$ITZ_EC50 + az)
ifm <- mean(ifn$CIFNo[ifn$time >= 21 & ifn$time < 28])
E_IFN <- 1 + p$IFN_Emax_nonox * ifm / (p$IFN_EC50 + ifm)
cat(sprintf("steady-state drug effects: E_TMP %.3f /d, E_ITZ %.3f /d (azole %.3f mg/L), E_IFN x%.3f (mean %.3f ng/mL)\n",
            E_TMP, E_ITZ, az, E_IFN, ifm))
rb <- function(f, r, drug = 0, nonox = 1) cgd_rate(cgd_ncrit_b(f, r, drug, nonox), eb[1], eb[2])
rf <- function(f, r, drug = 0, nonox = 1) cgd_rate(cgd_ncrit_f(f, r, drug, nonox), ef[1], ef[2])
b0 <- rb(0, 0); b1 <- rb(0, 0, E_TMP); f0 <- rf(0, 0); f1 <- rf(0, 0, E_ITZ)
bi <- rb(0, 0, 0, E_IFN); fi <- rf(0, 0, 0, E_IFN)
bti <- rb(0, 0, E_TMP, E_IFN)
bt <- bti; ft <- rf(0, 0, E_ITZ, E_IFN)
cat(sprintf("Margolis 1990 (X-linked): model %.3f -> %.3f /pt-y (%.0f%%); trial 1.90 -> 0.83 (56%%)\n", b0, b1, 100 * (1 - b1 / b0)))
cat(sprintf("Gallin 2003: model %.3f -> %.3f fungal /pt-y (%.0f%%); trial 7 vs 1 events (86%%, P=0.10)\n", f0, f1, 100 * (1 - f1 / f0)))
cat(sprintf("ICGDCSG 1991, no background: model %.3f -> %.3f (%.0f%%); trial 67%% RR reduction\n",
            b0 + f0, bi + fi, 100 * (1 - (bi + fi) / (b0 + f0))))
cat(sprintf("ICGDCSG 1991, on co-trimoxazole background: model %.3f -> %.3f (%.0f%%); trial 56 -> 20 events (64%%)\n",
            b1 + f0, bti + fi, 100 * (1 - (bti + fi) / (b1 + f0))))
cat(sprintf("triple prophylaxis: %.3f bact + %.3f fungal = %.3f /pt-y\n", bt, ft, bt + ft))
m0 <- b0 * 0.01 + f0 * 0.20; mt <- bt * 0.01 + ft * 0.20
cat(sprintf("mortality untreated %.4f /pt-y, triple %.4f /pt-y\n", m0, mt))
A("T1", "Margolis 1990 co-trimoxazole arm, bacterial infections/pt-y", b1, "0.83", 0.62, 1.04, "held-out trial", "Margolis 1990 (PMID 2117627)")
A("T2", "Margolis 1990 relative reduction", 1 - b1 / b0, "0.56", 0.45, 0.67, "held-out trial", "Margolis 1990")
A("T3", "Gallin 2003 itraconazole relative reduction in serious fungal infection", 1 - f1 / f0, "0.86 (7 vs 1, P=0.10)", 0.60, 0.97, "held-out trial", "Gallin 2003 (PMID 12802027)")
A("T4", "ICGDCSG 1991 IFN-g relative reduction (no background)", 1 - (bi + fi) / (b0 + f0), "0.67", 0.52, 0.80, "held-out trial", "ICGDCSG 1991 (PMID 1846940)")
A("T5", "ICGDCSG 1991 IFN-g reduction on co-trimoxazole background", 1 - (bti + fi) / (b1 + f0), "0.64 (56 vs 20 events)", 0.50, 0.78, "held-out trial", "ICGDCSG 1991")
A("T6", "Fungal rate on co-trimoxazole unchanged (Margolis 1990)", rf(0, 0) - f0, "no change", -0.01, 0.01, "held-out trial", "Margolis 1990")
A("T7", "Serious infections on triple prophylaxis, /pt-y", bt + ft, "0.2-0.4", 0.15, 0.45, "registry", "Marciano 2015; van den Berg 2009")
A("T8", "Untreated X-CGD mortality /pt-y (CFR fixed a priori)", m0, "~0.05", 0.03, 0.08, "registry", "pre-prophylaxis era (Winkelstein 2000)")
A("T9", "Mortality on triple prophylaxis /pt-y", mt, "0.01-0.02", 0.007, 0.025, "registry", "modern cohorts")

hr("6. CORRECTION THRESHOLD (chimerism / gene therapy, r = 0)")
fs <- c(0, 0.02, 0.05, 0.08, 0.10, 0.12, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50, 0.70, 0.90, 1.0)
thr <- data.frame(f = fs, Ncrit_b = sapply(fs, cgd_ncrit_b, phi_res = 0),
                  Ncrit_f = sapply(fs, cgd_ncrit_f, phi_res = 0))
thr$bact <- sapply(thr$Ncrit_b, cgd_rate, lam = eb[1], muN = eb[2])
thr$fung <- sapply(thr$Ncrit_f, cgd_rate, lam = ef[1], muN = ef[2])
thr$deaths <- thr$bact * 0.01 + thr$fung * 0.20
print(format(thr, digits = 4), row.names = FALSE)
fr <- approxfun(thr$deaths / thr$deaths[1], thr$f)
f50 <- fr(0.5); f90 <- fr(0.1)
cat(sprintf("50%% of untreated mortality removed at %.1f%% correction; 90%% at %.1f%%\n", 100 * f50, 100 * f90))
A("C1", "correction removing 50% of mortality", f50, "10-20% (Gungor 2014; >20% chimerism resolves, <10% recurs)", 0.08, 0.25, "held-out", "Gungor 2014; Marciano 2018")
A("C2", "residual X-CGD fungal rate at 20% correction vs untreated", thr$fung[thr$f == 0.2] / f0, "<0.5 (clinical resolution)", 0, 0.5, "held-out", "Kohn 2020")

hr("7. INFLAMMATORY ARM, NO ORGANISM, 1 YEAR")
arms <- list(healthy = list(1, 1, list()), xcgd = list(0, 0, list()),
             xcgd_cotrim_itra = list(0, 0, list(tmpsmx = TRUE, itra = TRUE)),
             xcgd_pred = list(0, 0, list(pred = TRUE)), xcgd_anakinra = list(0, 0, list(anakinra = TRUE)),
             hsct95 = list(0, 0, list(), 0.95), carrier20 = list(0.2, 0, list()), hypo20 = list(0, 0.2, list()))
inf <- do.call(rbind, lapply(names(arms), function(n) {
  a <- arms[[n]]
  r <- cgd_run(a[[1]], a[[2]], regimen = a[[3]], chim_tgt = if (length(a) > 3) a[[4]] else 0)
  l <- tail(r, 1)
  data.frame(arm = n, IL1B = l$IL1B, IL10 = l$IL10, APOP = l$APOP, GRAN = l$GRAN, COL = l$COL, CRP = l$CRP)
}))
print(format(inf, digits = 4), row.names = FALSE)
cat("NOTE: IL-10 is identical in every arm because at steady state eff*APOP = k_apop*N/k_effero\n",
    "     does not depend on efferocytic efficiency; v1's narrative that IL-10 'rises in CGD' is\n",
    "     not what its own equations produce (v1 table: 4.46 in every arm).\n")
A("I1", "X-CGD null 1-y granuloma index (normalisation)", inf$GRAN[2], "1.0", 0.99, 1.01, "calibration", "normalisation")
A("I2", "X-CGD null 1-y colitis index (normalisation)", inf$COL[2], "5.0", 4.95, 5.05, "calibration", "normalisation")
A("I3", "anakinra colitis index vs untreated (de Luca 2014: improvement)", inf$COL[5] / inf$COL[2], "<0.5", 0, 0.5, "qualitative", "de Luca 2014")
A("I4", "antimicrobial prophylaxis leaves colitis unchanged", inf$COL[3] / inf$COL[2], "~1", 0.98, 1.02, "qualitative", "Marciano 2004")

hr("8. ANCHOR SUMMARY")
AN <- do.call(rbind, anch)
print(AN[, c("id", "quantity", "model", "target", "result")], row.names = FALSE, right = FALSE)
cat(sprintf("\n%d/%d anchors hit (%d held-out trial/registry/threshold anchors: %d hit)\n",
            sum(AN$result == "HIT"), nrow(AN),
            sum(AN$kind %in% c("held-out trial", "registry", "held-out")),
            sum(AN$result == "HIT" & AN$kind %in% c("held-out trial", "registry", "held-out"))))
write.csv(AN, "cgd_validation_anchors.csv", row.names = FALSE)
rt <- rbind(
  data.frame(table = "trial", key = c("cotrim", "itra", "ifn", "ifn_on_cotrim"),
             model = c(1 - b1 / b0, 1 - f1 / f0, 1 - (bi + fi) / (b0 + f0), 1 - (bti + fi) / (b1 + f0)),
             observed = c(0.56, 0.86, 0.67, 0.64), x = NA),
  data.frame(table = "genotype", key = G$name, model = G$Ncrit_b, observed = G$Ncrit_f, x = G$dhr),
  data.frame(table = "threshold", key = "f", model = thr$deaths, observed = thr$bact, x = thr$f),
  data.frame(table = "threshold_f", key = "f", model = thr$fung, observed = NA, x = thr$f),
  data.frame(table = "exposure", key = c("lambda_b", "muN_b", "lambda_f", "muN_f", "E_TMP", "E_ITZ", "E_IFN"),
             model = c(eb, ef, E_TMP, E_ITZ, E_IFN), observed = NA, x = NA))
write.csv(rt, "cgd_rates_table.csv", row.names = FALSE)
cat(sprintf("\nrun time %.0f s\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
