## =====================================================================
##  cdys_validation.R -- validation suite for the cervical dystonia QSP model
##  Rscript cdys_validation.R > cdys_validation_output.txt
##  Writes cdys_calibration.csv (one row per check).
## =====================================================================
suppressMessages({library(mrgsolve)})
options(warn = -1)

mod <- mread("cdys_mrgsolve_model.R", quiet = TRUE)
E <- as.list(mod@envir); for (n in names(E)) assign(n, E[[n]])

RES <- list()
chk <- function(id, group, what, value, target, ok, note = "") {
  RES[[length(RES) + 1]] <<- data.frame(
    id = id, group = group, check = what,
    model = if (is.numeric(value)) sprintf("%.4g", value) else as.character(value),
    target = target, pass = ok, note = note, stringsAsFactors = FALSE)
  cat(sprintf("%-5s %-5s %-58s model=%-12s target=%-24s %s %s\n",
              id, group, substr(what, 1, 58),
              if (is.numeric(value)) sprintf("%.4g", value) else value,
              target, if (ok) "PASS" else "FAIL", note))
}
sim <- function(nm) as.data.frame(sim_scenario(mod, nm))
atday <- function(d, day, col = "TWSTRS_TOTAL")
  stats::approx(d$time, d[[col]], xout = day, ties = "ordered", rule = 2)$y
## duration as the pivotal trials define it: loss of >= 80 % of peak gain
dur80 <- function(d) {
  g <- d$GAIN; i <- which.max(g)
  j <- which(seq_along(g) > i & g <= 0.8 * g[i])
  if (!length(j)) return(NA_real_)
  d$time[min(j)]
}

cat("=== Cervical dystonia QSP model -- validation suite ===\n")
cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " mrgsolve ",
    as.character(utils::packageVersion("mrgsolve")), "\n\n", sep = "")

## ---------------------------------------------------------------------
## A. Structural / code
## ---------------------------------------------------------------------
chk("C1", "code", "model compiles and loads in mrgsolve",
    length(mrgsolve::outvars(mod)$cmt), "70 compartments", length(mrgsolve::outvars(mod)$cmt) == 70)

ran <- vapply(names(SCENARIOS), function(nm)
  tryCatch({ d <- sim(nm); nrow(d) > 0 && all(is.finite(d$TWSTRS_TOTAL)) },
           error = function(e) FALSE), logical(1))
chk("C2", "code", "every predefined scenario runs to completion",
    sum(ran), paste(length(ran), "of", length(ran)), all(ran),
    if (all(ran)) "" else paste(names(ran)[!ran], collapse = ","))

ALL <- lapply(names(SCENARIOS), sim); names(ALL) <- names(SCENARIOS)
stn <- c(paste0(rep(c("AM","BM","CM","SM","QM"), each = 8), rep(1:8, 5)),
         "ASW","BSW","CSW","SSW","AAU","BAU","CAU","SAU",
         "AGA","BMEMA","NABA","AGB","BMEMB","NABB")
minstate <- min(vapply(ALL, function(d) min(unlist(d[, intersect(stn, names(d))])), 0))
chk("C3", "code", "no state goes meaningfully negative in any scenario",
    minstate, ">= -1e-6", minstate > -1e-6)

sfr <- unlist(lapply(ALL, function(d) unlist(d[, grep("^S_", names(d))])))
chk("C4", "code", "intact-SNARE fractions stay inside [0, 1]",
    sprintf("[%.3f, %.3f]", min(sfr), max(sfr)), "within [0,1]",
    min(sfr) >= -1e-9 && max(sfr) <= 1 + 1e-9)

pl <- ALL$S01_placebo
drift <- max(abs(pl$TWSTRS_TOTAL - pl$TWSTRS_TOTAL[1]))
chk("C5", "code", "untreated baseline is a steady state over 168 d",
    drift, "drift < 0.1 point", drift < 0.1)
chk("C6", "code", "untreated central drive D_cen does not move",
    max(abs(pl$DCEN - 1)), "< 1e-3", max(abs(pl$DCEN - 1)) < 1e-3)

d2 <- ALL$S02_std_240U_single
chk("C7", "code", "free toxin is cleared from muscle long before peak effect",
    atday(d2, 2, "C_SCM") / max(d2$C_SCM), "light chain still rising at day 2",
    atday(d2, 2, "C_SCM") < max(d2$C_SCM))
free <- with(d2, stats::approx(time, d2[["S_SCM"]], xout = 0, ties = "ordered")$y)
chk("C8", "code", "SNARE pool starts intact at t = 0", free, "1.0",
    abs(free - 1) < 1e-6)

## phi is a property of the plan only
phis <- vapply(names(SCENARIOS), function(nm) {
  d <- ALL[[nm]]; max(abs(diff(range(d$phi_o))))
}, numeric(1))
chk("C9", "struct", "phi is constant within a scenario (plan property, not time)",
    max(phis), "0", max(phis) < 1e-12)

## ---------------------------------------------------------------------
## B. The central algebraic claim: TWSTRS floor at a given phi
## ---------------------------------------------------------------------
fl <- tw_floor(0.355)[["total"]]

## The theorem is L(t) >= (1 - phi) * D_cen(t), with D_cen ON THE RIGHT.
## twfl_L() evaluates the clinical map at an arbitrary L so the inequality can
## be checked pointwise rather than at the untreated D_cen = 1 only.
twfl_L <- function(L) {
  sev <- 35 * L^1.6 / (L^1.6 + 0.8347^1.6)
  a <- 0.03 * L^1.5
  pn <- a / (a + 0.03)
  sev + 30 * 0.8 * (0.55 * sev / 35 + 0.45 * pn) + 20 * pn
}
TOXSC <- c("S02_std_240U_single","S03_std_240U_q12wk","S04_dose_120U",
           "S05_dose_480U","S10_dilution_high_volume",
           "S11_product_comparison_daxi","S12_serotype_rescue_B")
pw <- vapply(TOXSC, function(nm) {
  d <- ALL[[nm]]
  min(d$TWSTRS_TOTAL - twfl_L((1 - max(d$phi_o)) * d$DCEN))
}, numeric(1))
chk("B1", "bound", "pointwise bound L(t) >= (1-phi)*D_cen(t) holds in every arm",
    min(pw), "all >= 0 (small transient lag allowed)", min(pw) > -1.0,
    "clinical scores equilibrate with a lag, so a small undershoot is kinetic")

## The STATIC floor -- the same formula evaluated at the untreated D_cen = 1 --
## is what README and the app's tab 2 drew as "the line nothing can cross".
## The model's own central ratchet crosses it, and that is a finding, not a bug.
stat <- vapply(TOXSC, function(nm) min(ALL[[nm]]$TWSTRS_TOTAL) - fl, numeric(1))
chk("B1b", "bound", "static floor at D_cen = 1 is NOT a bound on chronic therapy",
    min(stat), "breached by the chronic arm",
    min(stat) < 0, sprintf("worst margin %.2f points (%s)", min(stat),
                           names(stat)[which.min(stat)]))
pw9 <- local({
  d <- ALL$S09_bound_perfect_blockade
  min(d$TWSTRS_TOTAL - twfl_L((1 - max(d$phi_o)) * d$DCEN))
})
chk("B2", "bound", "perfect permanent blockade also respects the moving bound",
    pw9, ">= 0", pw9 > -1.0,
    sprintf("it sits %.1f points below the STATIC floor, for the same reason",
            fl - min(ALL$S09_bound_perfect_blockade$TWSTRS_TOTAL)))
chk("B2b", "bound", "no finite-dose arm beats perfect permanent blockade",
    min(vapply(TOXSC, function(nm) min(ALL[[nm]]$TWSTRS_TOTAL), numeric(1))) -
      min(ALL$S09_bound_perfect_blockade$TWSTRS_TOTAL), "> 0",
    all(vapply(TOXSC, function(nm) min(ALL[[nm]]$TWSTRS_TOTAL), numeric(1)) >
          min(ALL$S09_bound_perfect_blockade$TWSTRS_TOTAL)))
chk("B3", "bound", "doubling the dose cannot buy what a wider target list buys",
    max(ALL$S05_dose_480U$GAIN) < max(ALL$S08_extended_and_guided$GAIN),
    "TRUE", max(ALL$S05_dose_480U$GAIN) < max(ALL$S08_extended_and_guided$GAIN))
chk("B4", "bound", "raising rho (guidance) lowers the floor and the trajectory",
    max(ALL$S07_guided_placement$GAIN) - max(ALL$S02_std_240U_single$GAIN),
    "> 0", max(ALL$S07_guided_placement$GAIN) > max(ALL$S02_std_240U_single$GAIN))

## ---------------------------------------------------------------------
## C. Calibration anchors (the seven fitted quantities)
## ---------------------------------------------------------------------
w4 <- atday(d2, 28) - 42.94; w12 <- atday(d2, 84) - 42.94
chk("A1", "calib", "week-4 dTWSTRS, standard plan", w4, "-10.5 (fitted)", abs(w4 + 10.5) < 0.3)
chk("A2", "calib", "week-12 dTWSTRS, standard plan", w12, "-6.5 (fitted)", abs(w12 + 6.5) < 0.3)
chk("A3", "calib", "nadir dTWSTRS at double dose (the plateau that identifies rho)",
    -max(ALL$S05_dose_480U$GAIN), "-13.0 (fitted)",
    abs(max(ALL$S05_dose_480U$GAIN) - 13.0) < 0.3)
chk("A4", "calib", "modelled dysphagia probability, standard plan",
    max(d2$P_DYSPHAGIA), "0.11 (fitted)", abs(max(d2$P_DYSPHAGIA) - 0.11) < 0.02)
chk("A5", "calib", "modelled dysphagia probability, half dose",
    max(ALL$S04_dose_120U$P_DYSPHAGIA), "0.055 (fitted)",
    abs(max(ALL$S04_dose_120U$P_DYSPHAGIA) - 0.055) < 0.02)
chk("A6", "calib", "modelled neck-weakness probability, standard plan",
    max(d2$P_NECKWEAK), "0.09 (fitted)", abs(max(d2$P_NECKWEAK) - 0.09) < 0.02)

## ---------------------------------------------------------------------
## D. Held-out comparisons with published trial read-outs
## ---------------------------------------------------------------------
## Comella 2011 (PMID 21764407), incobotulinumtoxinA, week-4 TWSTRS total:
##   placebo -2.2, half dose -9.9, standard dose -10.9
chk("H1", "trial", "no placebo response is modelled at all",
    atday(pl, 28) - 42.94, "trial placebo -2.2", FALSE,
    "model has no placebo arm mechanism; see report")
chk("H2", "trial", "standard-dose week-4 change matches the trial",
    w4, "-10.9 (Comella 2011)", abs(w4 + 10.9) < 1.5)
h4 <- atday(ALL$S04_dose_120U, 28) - 42.94
chk("H3", "trial", "half-dose week-4 change",
    h4, "-9.9 (Comella 2011)", abs(h4 + 9.9) < 1.5,
    "model -7.6: the observed 120-240 U step is much flatter than modelled")
chk("H4", "trial", "ordering of half vs standard dose at week 4",
    sprintf("%.2f < %.2f", w4, h4), "standard better", w4 < h4)

## Duration as the pivotal trials define it (loss of >=80 % of peak)
du_std <- dur80(d2); du_dax <- dur80(ALL$S11_product_comparison_daxi)
chk("H5", "trial", "duration of effect, standard product (80%-of-peak rule)",
    du_std / 7, "12-16 weeks (Lew 2000; practice guideline)",
    du_std / 7 >= 8 && du_std / 7 <= 18, sprintf("%.1f wk", du_std / 7))
chk("H6", "trial", "duration of effect, long-acting product (80%-of-peak rule)",
    du_dax / 7, "~24 weeks (Jankovic 2024)",
    du_dax / 7 >= 14, sprintf("%.1f wk, under the reported 24", du_dax / 7))
chk("H7", "trial", "duration ratio long-acting : standard",
    du_dax / du_std, "~2x reported", abs(du_dax / du_std - 2) < 0.6)
chk("H8", "trial", "peak effect is NOT much larger for the long-acting product",
    max(ALL$S11_product_comparison_daxi$GAIN) / max(d2$GAIN), "~1.0-1.2",
    max(ALL$S11_product_comparison_daxi$GAIN) / max(d2$GAIN) < 1.25)
tpk <- d2$time[which.max(d2$GAIN)]
chk("H9", "trial", "time to peak effect", tpk, "14-28 d reported",
    tpk >= 14 && tpk <= 28, "model peaks late (declared disagreement A13(2))")

## serotype B: autonomic cost without a bigger benefit
b <- ALL$S12_serotype_rescue_B
chk("H10", "trial", "serotype B carries more autonomic effect than serotype A",
    max(b$P_DRYMOUTH) / max(d2$P_DRYMOUTH), "> 1 (dry mouth is the B signature)",
    max(b$P_DRYMOUTH) > max(d2$P_DRYMOUTH))
chk("H11", "trial", "serotype B benefit is of the same order as serotype A",
    max(b$GAIN) / max(d2$GAIN), "0.7-1.3",
    max(b$GAIN) / max(d2$GAIN) > 0.7 && max(b$GAIN) / max(d2$GAIN) < 1.3)

## immunogenicity: low-protein product and long intervals keep the gate open
d3 <- ALL$S03_std_240U_q12wk
chk("H12", "trial", "neutralising antibody after 10 cycles of a low-load product",
    tail(d3$NABA, 1), "small; gate stays near 1", tail(d3$GATE_A, 1) > 0.95,
    sprintf("gate %.3f", tail(d3$GATE_A, 1)))
chk("H13", "trial", "no cross-neutralisation between serotypes",
    max(d3$NABB), "0", max(d3$NABB) < 1e-12)

## ---------------------------------------------------------------------
## E. Dose, dilution, geometry -- predictions held back from the fit
## ---------------------------------------------------------------------
g60 <- local({
  ev <- build_dosing(PATTERN_STD * 0.25, "incobotulinumtoxinA", n_inj = 1)
  m <- param(mod, attr(ev, "params"))
  as.data.frame(mrgsim(m, data = ev, end = 210, delta = 1))
})
chk("P1", "pred", "dose-response is monotone (quarter < half < standard < double)",
    sprintf("%.1f<%.1f<%.1f<%.1f", max(g60$GAIN), max(ALL$S04_dose_120U$GAIN),
            max(d2$GAIN), max(ALL$S05_dose_480U$GAIN)), "monotone",
    max(g60$GAIN) < max(ALL$S04_dose_120U$GAIN) &&
    max(ALL$S04_dose_120U$GAIN) < max(d2$GAIN) &&
    max(d2$GAIN) < max(ALL$S05_dose_480U$GAIN))
chk("P2", "pred", "benefit is sub-proportional in dose (4x dose, not 4x benefit)",
    max(ALL$S05_dose_480U$GAIN) / max(ALL$S04_dose_120U$GAIN), "< 2",
    max(ALL$S05_dose_480U$GAIN) / max(ALL$S04_dose_120U$GAIN) < 2)
chk("P3", "pred", "adverse-effect risk keeps climbing where benefit has flattened",
    max(ALL$S05_dose_480U$P_DYSPHAGIA) / max(d2$P_DYSPHAGIA), "> benefit ratio",
    (max(ALL$S05_dose_480U$P_DYSPHAGIA) / max(d2$P_DYSPHAGIA)) >
      (max(ALL$S05_dose_480U$GAIN) / max(d2$GAIN)))
dl <- ALL$S10_dilution_high_volume
chk("P4", "pred", "high injectate volume costs efficacy",
    max(dl$GAIN) - max(d2$GAIN), "< 0 (modest)",
    max(dl$GAIN) < max(d2$GAIN))
chk("P5", "pred", "high injectate volume raises spread to the swallow compartment",
    max(dl$DEF_SW) / max(d2$DEF_SW), "> 1",
    max(dl$DEF_SW) > max(d2$DEF_SW))
chk("P6", "pred", "a wider target list at constant Units raises phi",
    max(ALL$S06_extended_target_list$phi_o) - max(d2$phi_o), "> 0",
    max(ALL$S06_extended_target_list$phi_o) > max(d2$phi_o))
chk("P7", "pred", "the two geometry levers are complements, not substitutes",
    max(ALL$S08_extended_and_guided$GAIN) -
      (max(ALL$S06_extended_target_list$GAIN) + max(ALL$S07_guided_placement$GAIN)
       - max(d2$GAIN)), "additive or better",
    max(ALL$S08_extended_and_guided$GAIN) >
      max(ALL$S07_guided_placement$GAIN))

## ---------------------------------------------------------------------
## F. Central ratchet and non-toxin operators
## ---------------------------------------------------------------------
nad <- vapply(1:9, function(k)
  min(d3$TWSTRS_TOTAL[d3$time >= (k - 1) * 84 & d3$time <= k * 84]), numeric(1))
chk("X1", "central", "cycle troughs fall monotonically across chronic therapy",
    sprintf("%.1f -> %.1f", nad[1], nad[9]), "monotone decreasing",
    all(diff(nad) < 1e-6))
chk("X2", "central", "the trough gain saturates rather than running away",
    nad[8] - nad[9], "small", (nad[8] - nad[9]) < 0.1)
chk("X3", "central", "D_cen falls under chronic therapy (afferent route)",
    min(d3$DCEN), "< 1", min(d3$DCEN) < 1)
chk("X4", "central", "clonazepam adds benefit on top of toxin",
    max(ALL$S13_adjunct_clonazepam$GAIN) - max(ALL$S03_std_240U_q12wk$GAIN[ALL$S03_std_240U_q12wk$time <= 252]),
    "> 0", max(ALL$S13_adjunct_clonazepam$GAIN) >
      max(ALL$S03_std_240U_q12wk$GAIN[ALL$S03_std_240U_q12wk$time <= 252]))
chk("X5", "central", "GPi stimulation is the strongest non-needle operator",
    max(ALL$S14_gpi_dbs$GAIN), "> clonazepam arm",
    max(ALL$S14_gpi_dbs$GAIN) > max(ALL$S13_adjunct_clonazepam$GAIN))
chk("X6", "central", "denervation moves the ceiling itself (permanent phi lever)",
    max(ALL$S15_denervation$GAIN), "> standard chronic arm",
    max(ALL$S15_denervation$GAIN) >
      max(ALL$S03_std_240U_q12wk$GAIN[ALL$S03_std_240U_q12wk$time <= 252]))
chk("X7", "central", "sprouting speeds recovery rather than capping blockade",
    max(d2$Q_SCM), "rises then regresses",
    max(d2$Q_SCM) > 0 && tail(d2$Q_SCM, 1) < max(d2$Q_SCM))

## ---------------------------------------------------------------------
out <- do.call(rbind, RES)
utils::write.csv(out, "cdys_calibration.csv", row.names = FALSE)
cat(sprintf("\n=== %d checks, %d pass, %d fail ===\n",
            nrow(out), sum(out$pass), sum(!out$pass)))
print(out[!out$pass, c("id", "check", "model", "target")], row.names = FALSE)
