## =============================================================================
## sah_validation.R — structural, PK and clinical checks for the aSAH-DCI model
##
##   Rscript sah_validation.R            # N = 900 virtual patients (≈15 min)
##   Rscript sah_validation.R 300        # quicker, noisier
##
## Writes sah_calibration.csv (one row per check) and sah_results_output.txt
## (the twelve analysis functions of sah_mrgsolve_model.R on the same
## population). Since v2 these two files, produced by the R model itself, are
## the only source of the numbers quoted in README.md.
## =============================================================================
suppressMessages(source("sah_mrgsolve_model.R"))

args <- commandArgs(TRUE)
N    <- if (length(args)) as.numeric(args[1]) else 900
pop  <- sah_population(N)

checks <- list()
add <- function(area, check, model, target, lo, hi, source = "") {
  pass <- !is.na(model) && model >= lo && model <= hi
  checks[[length(checks) + 1]] <<- data.frame(
    area = area, check = check, model = signif(model, 4), target = target,
    lo = lo, hi = hi, pass = pass, source = source)
  cat(sprintf("[%s] %-62s model %8.3f  target %s\n",
              if (pass) "PASS" else "MISS", check, model, target))
}

cat("== STRUCTURAL ==\n")
## 1. pre-bleed state is an exact steady state
o <- sah_mod %>% param(BLEED = 0) %>% mrgsim(end = 60, delta = 1) %>% as.data.frame()
st <- names(init(sah_mod))
st <- setdiff(st, c("SDCUM", "NIMG", "NIMC", "CLAZ", "CILO", "STAT", "MILRC", "NICA", "KETA"))
drift <- max(abs(as.matrix(o[nrow(o), st]) - as.matrix(o[1, st])))
add("structure", "no-bleed control: max state drift over 60 d", drift, "0", 0, 1e-8)
add("structure", "no-bleed control: cumulative SDs at 60 d", o$SDCUM[nrow(o)], "0", 0, 1e-8)
add("structure", "no-bleed control: calibre loss (%)", 100 - min(o$CALIBER), "0", 0, 1e-6)

## 2. init/param overrides are respected ($MAIN used to overwrite them)
o2 <- sah_mod %>% param(CLOT0 = 0.2, IVH0 = 0) %>% mrgsim(end = 0.1, delta = 0.1) %>% as.data.frame()
add("structure", "CLOT0 override reaches the clot compartment", o2$CLOT[1], "0.2", 0.2, 0.2)

## 3. population: finite, non-negative states
s2 <- sah_simulate(pop, sah_scenario_defs$S2)
num <- as.matrix(s2[, setdiff(names(s2), c("ID", "time"))])
add("structure", "S2 population: non-finite values", sum(!is.finite(num)), "0", 0, 0)
add("structure", "S2 population: most negative state",
    min(as.matrix(s2[, intersect(st, names(s2))])), ">= -1e-6", -1e-6, Inf)

## 4. endpoints do not depend on the output grid (v1 hard-coded dt = 0.1)
sub  <- pop[seq_len(min(150, N)), ]
d10  <- mean(sah_endpoints(sah_simulate(sub, sah_scenario_defs$S2, delta = 0.10), sub)$dci)
d05  <- mean(sah_endpoints(sah_simulate(sub, sah_scenario_defs$S2, delta = 0.05), sub)$dci)
add("structure", "DCI incidence, delta 0.05 minus delta 0.10 (points)", 100 * (d05 - d10),
    "~0", -3, 3)

cat("\n== PK ==\n")
pk <- function(..., e = NULL, end = 10, delta = 1 / 96) {
  m <- if (length(list(...))) param(sah_mod, ...) else sah_mod
  if (!is.null(e)) m <- m %>% ev(e)
  as.data.frame(mrgsim(m, end = end, delta = delta))
}
p  <- pk(e = ev(amt = 60, cmt = "NIMG", time = 0.5, ii = 1 / 6, addl = 100))
p1 <- p[p$time > 0.5 & p$time <= 0.5 + 1 / 6, ]
add("PK", "oral nimodipine 60 mg: first-dose Cmax (ng/mL)", max(p1$NIMC),
    "69 (healthy, GTX-104 phase 1)", 30, 100, "PMID 41359540")
ss <- p[p$time > 8 & p$time <= 9, ]
piv <- pk(NIMIV = 2)
add("PK", "IV 2 mg/h vs oral 60 mg q4h: Css ratio", piv$NIMC[nrow(piv)] / mean(ss$NIMC),
    "~1 (same exposure)", 0.7, 1.4, "PMID 41359540")
pc <- pk(CILD = 100)
add("PK", "cilostazol 100 mg bid: average Css (ng/mL)", pc$CILO[nrow(pc)],
    "~660 (CL/F 0.18 L/h/kg)", 530, 800, "PMID 10702882")
pm <- pk(MILR = 0.5)
add("PK", "milrinone 0.5 ug/kg/min: Css (ng/mL)", max(pm$MILRC), "~250 (label)", 180, 320,
    "label")
pz <- pk(CLZR = 15, end = 16, delta = 0.25)
add("PK", "clazosentan: fraction of Css left 1 day after stop (day 15)",
    pz$CLAZ[pz$time == 15] / pz$CLAZ[pz$time == 13], "~0 (infusion to day 14)", 0, 0.01,
    "CONSCIOUS-2/3 protocol")

cat("\n== CLINICAL (N =", N, ") ==\n")
arms <- names(sah_scenario_defs)
eps <- lapply(arms, function(k) sah_endpoints(sah_simulate(pop, sah_scenario_defs[[k]]), pop))
names(eps) <- arms
ref <- eps$S2
rr  <- function(k, f) mean(eps[[k]][[f]]) / mean(ref[[f]])
add("clinical", "SoC moderate-severe angiographic vasospasm (%)", 100 * mean(ref$ang_ms),
    "66 (CONSCIOUS-1 placebo)", 58, 74, "PMID 18688013")
add("clinical", "SoC DCI incidence (%)", 100 * mean(ref$dci), "~30", 24, 36, "PMID 20798370")
add("clinical", "SoC poor outcome mRS 4-6 (%)", 100 * mean(ref$ppoor), "30-35", 27, 37,
    "PMID 27637674")
add("clinical", "SoC hyponatraemia < 135 mmol/L (%)", 100 * mean(ref$na_min < 135), "30-50",
    30, 50, "PMID 16487432")
add("clinical", "SoC hyponatraemia < 130 mmol/L (%)", 100 * mean(ref$na_min < 130), "10-20",
    10, 20, "PMID 16487432")
add("clinical", "nimodipine: RR poor outcome (S2 vs S1)",
    mean(ref$ppoor) / mean(eps$S1$ppoor), "0.67 (95% CI 0.55-0.81)", 0.55, 0.81,
    "PMID 17636626")
add("clinical", "IV vs oral nimodipine: RR poor outcome", rr("S3", "ppoor"),
    "no difference", 0.90, 1.20, "PMID 37212182")
add("clinical", "clazosentan 15 mg/h: RR moderate-severe vasospasm", rr("S4", "ang_ms"),
    "0.35 (CONSCIOUS-1)", 0.25, 0.45, "PMID 18688013")
add("clinical", "clazosentan 15 mg/h: RR DCI", rr("S4", "dci"),
    "0.56 (CONSCIOUS-3 15/27 %)", 0.40, 0.75, "PMID 22403047")
add("clinical", "clazosentan 15 mg/h: RR poor outcome", rr("S4", "ppoor"),
    "1.17 (CONSCIOUS-3, OR 1.34 ns)", 0.95, 1.40, "PMID 22403047")
add("clinical", "clazosentan 5 mg/h: RR DCI", rr("S5", "dci"),
    "0.83 (CONSCIOUS-2) / 0.89 (CONSCIOUS-3)", 0.70, 1.00, "PMID 21640651")
add("clinical", "clazosentan 5 mg/h: RR poor outcome", rr("S5", "ppoor"),
    "1.16 (CONSCIOUS-2) / 1.04 (CONSCIOUS-3)", 0.95, 1.30, "PMID 21640651")
add("clinical", "cilostazol: RR DCI", rr("S6", "dci"), "~0.47 (meta-analysis)", 0.30, 0.65,
    "PMID 30093204")
add("clinical", "simvastatin: RR poor outcome", rr("S7", "ppoor"), "~1.0 (STASH)", 0.90, 1.10,
    "PMID 24837690")
add("clinical", "lumbar drainage: RR poor outcome", rr("S8", "ppoor"),
    "0.74 (EARLYDRAIN, 6 mo)", 0.60, 0.92, "PMID 37330974")
add("clinical", "transfusion to Hb 10: RR poor outcome", rr("S13", "ppoor"),
    "0.88 (0.72-1.09) (SAHaRA)", 0.72, 1.09, "PMID 39655786")

cat("\n== TIME WINDOW AND DISSOCIATION ==\n")
a <- s2 %>% group_by(time) %>% summarise(hb = mean(OXYHB), sp = mean(SPTOT), .groups = "drop")
add("window", "population oxyHb peak day", a$time[which.max(a$hb)], "2-5", 2, 5,
    "PMID 1866764")
add("window", "population calibre nadir day", a$time[which.max(a$sp)], "6-10 (peak d7-8)",
    6, 10, "PMID 17258671")
dci <- ref$dci > 0.5
add("dissociation", "DCI without moderate-severe spasm (% of DCI)",
    100 * mean(ref$ang_ms[dci] < 0.5), "20-30", 20, 30, "PMID 22879655")
inc <- sapply(1:4, function(g) 100 * mean(ref$dci[ref$MFI == g]))
add("dissociation", "DCI rises monotonically with modified Fisher grade",
    as.numeric(all(diff(inc) > 0)), "1", 1, 1, "PMID 16823296")
odds <- function(x) (x / 100) / (1 - x / 100)
add("dissociation", "odds ratio of DCI, modified Fisher 4 vs 1", odds(inc[4]) / odds(max(inc[1], 0.1)),
    "2.2 (95% CI 1.6-3.1) for symptomatic vasospasm", 1.6, 3.1, "PMID 16823296")
add("dissociation", "DCI incidence modified Fisher 1 (%)", inc[1],
    "~24 (33 % overall, OR 2.2 for grade 4)", 15, 30, "PMID 16823296")

res <- do.call(rbind, checks)
write.csv(res, "sah_calibration.csv", row.names = FALSE)
cat(sprintf("\n%d / %d checks pass\n", sum(res$pass), nrow(res)))
print(res[!res$pass, c("check", "model", "target")], row.names = FALSE)

## the twelve analysis functions on the same population
if (!identical(Sys.getenv("SAH_SKIP_RESULTS"), "1")) {
  sink("sah_results_output.txt")
  cat("aSAH-DCI QSP model v2 — output of sah_run_all() on", N,
      "virtual patients (sah_population(seed = 20260728))\n")
  cat("Generated by sah_validation.R on", format(Sys.Date()), "with mrgsolve",
      as.character(packageVersion("mrgsolve")), "\n\n")
  r <- list(
    scenarios = sah_scenarios(pop), risk_ratios = sah_risk_ratios(pop),
    dissociation = sah_dissociation(pop), reserve = sah_reserve_decomp(pop),
    window = sah_window(pop), knockouts = sah_knockouts(pop),
    pressure_test = sah_pressure_test(pop), clazosentan = sah_clazosentan(pop),
    monitoring = sah_monitoring(pop), systemic = sah_systemic(pop),
    anaemia = sah_anaemia(pop), route = sah_route(pop))
  options(width = 140)
  for (k in names(r)) { cat("\n====", k, "====\n"); print(r[[k]], digits = 3) }
  sink()
  saveRDS(r, file.path(tempdir(), "sah_results.rds"))
}
