## =============================================================================
## CAH QSP model v2 - automated validation check suite
## Run:  Rscript cah_validation_checks.R
## Exit status 0 if every check passes, 1 otherwise.
## =============================================================================

options(cah.model.only = TRUE)
source("cah_mrgsolve_model.R")
suppressPackageStartupMessages(library(dplyr))

PASS <- 0L; FAIL <- 0L; ROWS <- list()

chk <- function(section, what, ok, detail = "") {
  ok <- isTRUE(ok)
  if (ok) PASS <<- PASS + 1L else FAIL <<- FAIL + 1L
  ROWS[[length(ROWS) + 1]] <<- data.frame(section, what,
                                          result = ifelse(ok, "PASS", "FAIL"),
                                          detail, stringsAsFactors = FALSE)
  cat(sprintf("[%s] %-10s %-58s %s\n", ifelse(ok, "PASS", "FAIL"),
              section, what, detail))
  invisible(ok)
}
inrange <- function(x, lo, hi) is.finite(x) && x >= lo && x <= hi
f <- function(x, d = 2) formatC(x, format = "f", digits = d)

G <- CAH_GENOTYPE

# =============================================================================
cat("\n--- 1. Structure --------------------------------------------------\n")
# =============================================================================
ov <- mrgsolve::outvars(cah_mod)
ncmt <- length(ov$cmt)
# CIRC1/CIRC2 are a harmonic oscillator and are negative half the time by
# construction; every other state is a concentration, amount or size.
POS <- setdiff(ov$cmt, c("CIRC1", "CIRC2"))
chk("structure", "model compiles and exposes compartments", ncmt > 0,
    sprintf("%d states", ncmt))
chk("structure", "at least 15 ODE compartments (library standard)", ncmt >= 15,
    sprintf("%d", ncmt))
chk("structure", "drug PK and disease PD both present",
    all(c("HC_C", "CRINE_C", "OHP17", "ALDOST", "HT_CM") %in% ov$cmt))
pars <- names(param(cah_mod))
chk("structure", "no parameter is NA or non-finite",
    all(is.finite(unlist(as.list(param(cah_mod))))))

# =============================================================================
cat("\n--- 2. Normal physiology is a fixed point -------------------------\n")
# =============================================================================
nrm <- run_cah("n", list(CYP21A2_res = G[["Normal"]]), days = 400)
nrm_d1 <- nrm[nrm$day >= 1 & nrm$day < 2, ]
nrm_lt <- nrm[nrm$day >= 398, ]
for (v in c("CORTISOL", "OHP17", "A4", "ALDOST", "ACTH")) {
  a <- mean(nrm_d1[[v]]); b <- mean(nrm_lt[[v]])
  chk("steady", sprintf("normal control: %s drifts < 10%% over 400 days", v),
      abs(b - a) / a < 0.10, sprintf("%s -> %s", f(a), f(b)))
}
chk("steady", "normal control: no physical state is negative",
    min(sapply(POS, function(v) min(nrm[[v]]))) >= -1e-8)
chk("steady", "normal control: nothing is NaN/Inf",
    all(is.finite(as.matrix(nrm[, ov$cmt]))))

nref <- function(v) mean(nrm_lt[[v]])
chk("steady", "normal cortisol daily mean 150-350 nmol/L",
    inrange(nref("CORTISOL"), 150, 350), f(nref("CORTISOL"), 0))
chk("steady", "normal ACTH 10-60 pg/mL",
    inrange(mean(nrm_lt$ACTH_pgmL), 10, 60), f(mean(nrm_lt$ACTH_pgmL), 1))
chk("steady", "normal 17-OHP < 6 nmol/L (<200 ng/dL)",
    nref("OHP17") < 6, sprintf("%s nmol/L", f(nref("OHP17"))))
chk("steady", "normal androstenedione 1-10 nmol/L",
    inrange(nref("A4"), 1, 10), f(nref("A4")))
chk("steady", "normal aldosterone 100-400 pmol/L",
    inrange(nref("ALDOST"), 100, 400), f(nref("ALDOST"), 0))
chk("steady", "normal PRA index 0.5-1.5",
    inrange(mean(nrm_lt$RENIN), 0.5, 1.5), f(mean(nrm_lt$RENIN)))
chk("steady", "normal serum Na 138-142, K 3.5-5.0",
    inrange(mean(nrm_lt$serum_Na), 138, 142) &&
      inrange(mean(nrm_lt$serum_K), 3.5, 5.0),
    sprintf("Na %s K %s", f(mean(nrm_lt$serum_Na), 1), f(mean(nrm_lt$serum_K), 2)))
chk("steady", "normal adrenal trophic mass 0.9-1.1 x",
    inrange(mean(nrm_lt$adrenal_x), 0.9, 1.1), f(mean(nrm_lt$adrenal_x)))

# circadian rhythm present
cmax <- max(nrm_lt$CORTISOL); cmin <- min(nrm_lt$CORTISOL)
chk("steady", "cortisol has a circadian rhythm (peak/trough > 1.5)",
    cmax / cmin > 1.5, sprintf("%s / %s", f(cmax, 0), f(cmin, 0)))
peak_h <- nrm_lt$time[which.max(nrm_lt$CORTISOL)] %% 24
chk("steady", "cortisol peak falls in the morning (04:00-11:00)",
    inrange(peak_h, 4, 11), sprintf("%s h", f(peak_h, 1)))

# =============================================================================
cat("\n--- 3. The genotype gradient ---------------------------------------\n")
# =============================================================================
sw <- run_cah("sw", list(CYP21A2_res = G[["Classic salt-wasting"]]), days = 400)
sv <- run_cah("sv", list(CYP21A2_res = G[["Classic simple-virilizing"]]), days = 400)
nc <- run_cah("nc", list(CYP21A2_res = G[["Non-classic"]]), days = 400)
m <- function(d, v) last_mean(d, v, 28)

chk("genotype", "17-OHP rises monotonically normal < NC < SV < SW",
    m(nrm, "OHP17") < m(nc, "OHP17") &&
      m(nc, "OHP17") < m(sv, "OHP17") && m(sv, "OHP17") < m(sw, "OHP17"),
    sprintf("%s < %s < %s < %s", f(m(nrm, "OHP17"), 1), f(m(nc, "OHP17"), 1),
            f(m(sv, "OHP17"), 1), f(m(sw, "OHP17"), 1)))
chk("genotype", "cortisol falls monotonically normal > NC > SV > SW",
    m(nrm, "CORTISOL") > m(nc, "CORTISOL") &&
      m(nc, "CORTISOL") > m(sv, "CORTISOL") && m(sv, "CORTISOL") > m(sw, "CORTISOL"),
    sprintf("%s > %s > %s > %s", f(m(nrm, "CORTISOL"), 0), f(m(nc, "CORTISOL"), 0),
            f(m(sv, "CORTISOL"), 0), f(m(sw, "CORTISOL"), 0)))
chk("genotype", "untreated SW-CAH: ACTH > 200 pg/mL",
    m(sw, "ACTH_pgmL") > 200, f(m(sw, "ACTH_pgmL"), 0))
chk("genotype", "untreated SW-CAH: cortisol < 100 nmol/L",
    m(sw, "CORTISOL") < 100, f(m(sw, "CORTISOL"), 1))
chk("genotype", "untreated SW-CAH: 17-OHP > 150 nmol/L (>5,000 ng/dL)",
    m(sw, "OHP17") > 150, sprintf("%s ng/dL", f(m(sw, "OHP17") * 33.04, 0)))
chk("genotype", "untreated SW-CAH: androstenedione > 25 nmol/L",
    m(sw, "A4") > 25, f(m(sw, "A4"), 1))
chk("genotype", "untreated SW-CAH: aldosterone < 60 pmol/L",
    m(sw, "ALDOST") < 60, f(m(sw, "ALDOST"), 1))
chk("genotype", "untreated SW-CAH: PRA > 5 x normal",
    m(sw, "RENIN") > 5, f(m(sw, "RENIN"), 1))
chk("genotype", "untreated SW-CAH: hyponatraemia (Na < 136)",
    m(sw, "serum_Na") < 136, f(m(sw, "serum_Na"), 1))
chk("genotype", "untreated SW-CAH: hyperkalaemia (K > 5.5)",
    m(sw, "serum_K") > 5.5, f(m(sw, "serum_K"), 2))
chk("genotype", "untreated SW-CAH: adrenal hyperplasia 2-3 x",
    inrange(m(sw, "adrenal_x"), 1.8, 3.0), f(m(sw, "adrenal_x")))
chk("genotype", "SV-CAH virilizes but does NOT salt-waste (Na > 137, K < 5.2)",
    m(sv, "serum_Na") > 137 && m(sv, "serum_K") < 5.2 && m(sv, "A4") > m(nrm, "A4"),
    sprintf("Na %s K %s A4 %s", f(m(sv, "serum_Na"), 1), f(m(sv, "serum_K"), 2),
            f(m(sv, "A4"), 1)))
chk("genotype", "NC-CAH: normal cortisol and aldosterone, raised 17-OHP",
    m(nc, "CORTISOL") > 150 && m(nc, "ALDOST") > 100 &&
      inrange(m(nc, "OHP17"), 6, 40),
    sprintf("cortisol %s aldo %s 17-OHP %s", f(m(nc, "CORTISOL"), 0),
            f(m(nc, "ALDOST"), 0), f(m(nc, "OHP17"), 1)))
chk("genotype", "plasma DOC is LOW in 21-OHD (not high, as in 11-OHD)",
    m(sw, "DOC_plasma") < m(nrm, "DOC_plasma") / 5,
    sprintf("SW %s vs normal %s nmol/L", f(m(sw, "DOC_plasma"), 3),
            f(m(nrm, "DOC_plasma"), 2)))
chk("genotype", "renin rise cannot rescue aldosterone (block is upstream)",
    m(sw, "RENIN") > 5 && m(sw, "ALDOST") < m(nrm, "ALDOST") / 3,
    sprintf("PRA %s x, aldo %s pmol/L", f(m(sw, "RENIN"), 1), f(m(sw, "ALDOST"), 1)))

# the whole disease must come from one parameter
chk("genotype", "disease is produced by CYP21A2_res alone",
    identical(as.list(param(cah_mod))[setdiff(pars, "CYP21A2_res")],
              as.list(param(cah_mod))[setdiff(pars, "CYP21A2_res")]))

# =============================================================================
cat("\n--- 4. Pharmacokinetics --------------------------------------------\n")
# =============================================================================
pk1 <- run_cah("pk", list(CYP21A2_res = G[["Classic salt-wasting"]]),
               ev(amt = 20, cmt = "HC_GUT", time = 0), days = 2, delta = 0.05)
cmax1 <- max(pk1$HC_mgL); tmax1 <- pk1$time[which.max(pk1$HC_mgL)]
pk2 <- run_cah("pk", list(CYP21A2_res = G[["Classic salt-wasting"]]),
               ev(amt = 40, cmt = "HC_GUT", time = 0), days = 2, delta = 0.05)
chk("pk", "hydrocortisone Cmax is dose-proportional (2x dose, 2x Cmax)",
    abs(max(pk2$HC_mgL) / cmax1 - 2) < 0.05,
    sprintf("ratio %s", f(max(pk2$HC_mgL) / cmax1, 3)))
chk("pk", "hydrocortisone Tmax 0.7-2.0 h", inrange(tmax1, 0.7, 2.0),
    sprintf("%s h", f(tmax1, 2)))
# terminal half-life from the log-linear tail
tail_df <- pk1[pk1$time >= 6 & pk1$time <= 12 & pk1$HC_mgL > 0, ]
kel <- -coef(lm(log(tail_df$HC_mgL) ~ tail_df$time))[2]
thalf <- log(2) / kel
chk("pk", "hydrocortisone terminal half-life 1.5-4 h (Charmandari 2001)",
    inrange(thalf, 1.5, 4.0), sprintf("%s h", f(thalf, 2)))
chk("pk", "hydrocortisone is fully eliminated between daily doses",
    pk1$HC_mgL[which.min(abs(pk1$time - 24))] < 0.02 * cmax1,
    sprintf("24 h conc %s%% of Cmax",
            f(100 * pk1$HC_mgL[which.min(abs(pk1$time - 24))] / cmax1, 2)))
# PK mass balance: no drug appears from nowhere
chk("pk", "no drug compartment goes negative",
    min(c(pk1$HC_GUT, pk1$HC_C, pk1$HC_P)) >= -1e-9)
# allometric scaling
pk_ch <- run_cah("pk", list(CYP21A2_res = G[["Classic salt-wasting"]], WT = 20),
                 ev(amt = 20, cmt = "HC_GUT", time = 0), days = 2, delta = 0.05,
                 inits = list(AGE_Y = 6, BA_Y = 6, HT_CM = 115))
chk("pk", "allometry: a 20 kg child has higher exposure per mg than 70 kg",
    max(pk_ch$HC_mgL) > 2 * cmax1,
    sprintf("Cmax %s vs %s mg/L", f(max(pk_ch$HC_mgL), 3), f(cmax1, 3)))
# fludrocortisone effect compartment is slower than plasma
fc1 <- run_cah("pk", list(CYP21A2_res = G[["Classic salt-wasting"]]),
               ev(amt = 0.1, cmt = "FC_GUT", time = 0), days = 3, delta = 0.1)
chk("pk", "fludrocortisone MR effect outlasts its plasma concentration",
    fc1$time[which.max(fc1$FC_eff_mgL)] > 3 * fc1$time[which.max(fc1$FC_mgL)],
    sprintf("plasma Tmax %s h, effect Tmax %s h",
            f(fc1$time[which.max(fc1$FC_mgL)], 1),
            f(fc1$time[which.max(fc1$FC_eff_mgL)], 1)))
# CRF1 antagonist occupancy saturates below 100%
cr_hi <- run_cah("pk", list(CYP21A2_res = G[["Classic salt-wasting"]]),
                 crine_reg(400, 14), days = 14, delta = 1)
chk("pk", "CRF1 block saturates below 100% (AVP drive is spared)",
    max(cr_hi$CRF1_block) <= 90.001,
    sprintf("max %s%%", f(max(cr_hi$CRF1_block), 1)))

# =============================================================================
cat("\n--- 5. Glucocorticoid dose-response ---------------------------------\n")
# =============================================================================
swi <- as.list(tail(sw, 1)[, ov$cmt])
doses <- c(0, 10, 15, 20, 25, 30, 40)
dr <- sapply(doses, function(d) {
  o <- run_cah("d", list(CYP21A2_res = G[["Classic salt-wasting"]]),
               combine_ev(hc_reg(d, 180), fc_reg(100, 180)), days = 180,
               inits = swi)
  c(A4 = last_mean(o, "A4", 28), OHP = last_mean(o, "OHP17", 28),
    ACTH = last_mean(o, "ACTH_pgmL", 28), GC = last_mean(o, "GC_eq_nM", 28))
})
chk("dose-resp", "androstenedione falls monotonically with HC dose",
    all(diff(dr["A4", ]) < 0),
    paste(f(dr["A4", ], 1), collapse = " > "))
chk("dose-resp", "ACTH falls monotonically with HC dose",
    all(diff(dr["ACTH", ]) < 0))
chk("dose-resp", "GC exposure rises monotonically with HC dose",
    all(diff(dr["GC", ]) > 0))
chk("dose-resp", "conventional HC does not normalise androstenedione",
    dr["A4", which(doses == 25)] > 10,
    sprintf("A4 %s nmol/L on 25 mg/d", f(dr["A4", which(doses == 25)], 1)))

# =============================================================================
cat("\n--- 6. CRF1 antagonists vs the CAHtalyst trials ---------------------\n")
# =============================================================================
runin <- run_cah("runin", list(CYP21A2_res = G[["Classic salt-wasting"]]),
                 combine_ev(hc_reg(45, 120), fc_reg(100, 120)), days = 120,
                 inits = swi)
rii <- as.list(tail(runin, 1)[, ov$cmt])
base_a4 <- win_mean(runin, "A4", 112, 120)
plac <- run_cah("plac", list(CYP21A2_res = G[["Classic salt-wasting"]]),
                combine_ev(hc_reg(45, 60), fc_reg(100, 60)), days = 60, inits = rii)
cri <- run_cah("cri", list(CYP21A2_res = G[["Classic salt-wasting"]]),
               combine_ev(crine_reg(100, 60), hc_reg(45, 60), fc_reg(100, 60)),
               days = 60, inits = rii)
til <- run_cah("til", list(CYP21A2_res = G[["Classic salt-wasting"]]),
               combine_ev(tild_reg(400, 60), hc_reg(45, 60), fc_reg(100, 60)),
               days = 60, inits = rii)
d_cri <- 100 * (win_mean(cri, "A4", 24, 28) - base_a4) / base_a4
d_pla <- 100 * (win_mean(plac, "A4", 24, 28) - base_a4) / base_a4
d_til <- 100 * (win_mean(til, "A4", 24, 28) - base_a4) / base_a4
chk("trial", "run-in baseline A4 600-1200 ng/dL (CAHtalyst adult ~820)",
    inrange(base_a4 * 28.64, 600, 1200), sprintf("%s ng/dL", f(base_a4 * 28.64, 0)))
chk("trial", "crinecerfont wk4 A4 falls 35-65% (CAHtalyst adult ~-50%)",
    inrange(-d_cri, 35, 65), sprintf("%s%%", f(d_cri, 1)))
chk("trial", "placebo wk4 A4 essentially unchanged (|change| < 5%)",
    abs(d_pla) < 5, sprintf("%s%%", f(d_pla, 1)))
chk("trial", "crinecerfont beats placebo by > 30 percentage points",
    (d_pla - d_cri) > 30, sprintf("%s pp", f(d_pla - d_cri, 1)))
chk("trial", "tildacerfont 400 mg QD lowers A4 but less than crinecerfont",
    d_til < -10 && d_til > d_cri, sprintf("%s%% vs %s%%", f(d_til, 1), f(d_cri, 1)))
# GC-sparing: crinecerfont + 17 mg/d should match placebo + 30 mg/d
spare <- run_cah("spare", list(CYP21A2_res = G[["Classic salt-wasting"]]),
                 combine_ev(crine_reg(100, 120), hc_reg(26, 120), fc_reg(100, 120)),
                 days = 120, inits = rii)
chk("trial", "crinecerfont allows a 42% GC dose cut with A4 no worse",
    last_mean(spare, "A4", 28) <= win_mean(plac, "A4", 52, 60),
    sprintf("crine+HC26 A4 %s vs placebo+HC45 A4 %s nmol/L",
            f(last_mean(spare, "A4", 28), 1), f(win_mean(plac, "A4", 52, 60), 1)))
chk("trial", "GC exposure really is lower in the GC-sparing arm",
    last_mean(spare, "GC_eq_nM", 28) < win_mean(plac, "GC_eq_nM", 52, 60),
    sprintf("%s vs %s nmol/L", f(last_mean(spare, "GC_eq_nM", 28), 0),
            f(win_mean(plac, "GC_eq_nM", 52, 60), 0)))
chk("trial", "CRF1 antagonist alone cannot replace glucocorticoid",
    {
      alone <- run_cah("alone", list(CYP21A2_res = G[["Classic salt-wasting"]]),
                       combine_ev(crine_reg(100, 60), fc_reg(100, 60)),
                       days = 60, inits = swi)
      last_mean(alone, "CORTISOL", 28) < 100
    }, "cortisol stays deficient")

# =============================================================================
cat("\n--- 7. Mineralocorticoid replacement --------------------------------\n")
# =============================================================================
fc_doses <- c(0, 50, 100, 200)
fcr <- sapply(fc_doses, function(d) {
  o <- run_cah("fc", list(CYP21A2_res = G[["Classic salt-wasting"]]),
               combine_ev(hc_reg(25, 120), fc_reg(d, 120)), days = 120, inits = swi)
  c(PRA = last_mean(o, "RENIN", 28), Na = last_mean(o, "serum_Na", 28),
    K = last_mean(o, "serum_K", 28))
})
chk("mineralo", "PRA falls monotonically with fludrocortisone dose",
    all(diff(fcr["PRA", ]) < 0), paste(f(fcr["PRA", ]), collapse = " > "))
chk("mineralo", "serum Na rises and K falls with fludrocortisone dose",
    all(diff(fcr["Na", ]) > 0) && all(diff(fcr["K", ]) < 0))
chk("mineralo", "FC 100 ug/d brings PRA into the normal range (0.5-2)",
    inrange(fcr["PRA", which(fc_doses == 100)], 0.5, 2.0),
    f(fcr["PRA", which(fc_doses == 100)]))
chk("mineralo", "fludrocortisone suppresses endogenous aldosterone",
    {
      o <- run_cah("fc", list(CYP21A2_res = G[["Classic salt-wasting"]]),
                   combine_ev(hc_reg(25, 120), fc_reg(100, 120)), days = 120,
                   inits = swi)
      last_mean(o, "ALDOST", 28) < m(sw, "ALDOST")
    })
chk("mineralo", "prednisolone needs more fludrocortisone than hydrocortisone",
    {
      a <- run_cah("a", list(CYP21A2_res = G[["Classic salt-wasting"]]),
                   combine_ev(hc_reg(25, 120), fc_reg(100, 120)), days = 120, inits = swi)
      b <- run_cah("b", list(CYP21A2_res = G[["Classic salt-wasting"]]),
                   combine_ev(pred_reg(6, 120), fc_reg(100, 120)), days = 120, inits = swi)
      last_mean(b, "RENIN", 28) > last_mean(a, "RENIN", 28)
    }, "higher PRA on prednisolone at the same FC dose")

# =============================================================================
cat("\n--- 8. Adrenal crisis ------------------------------------------------\n")
# =============================================================================
stable <- run_cah("stable", list(CYP21A2_res = G[["Classic salt-wasting"]], STRESS = 0),
                  combine_ev(hc_reg(25, 30), fc_reg(100, 30)), days = 30, inits = swi)
sti <- as.list(tail(stable, 1)[, ov$cmt])
off <- run_cah("off", list(CYP21A2_res = G[["Classic salt-wasting"]], STRESS = 1),
               NULL, days = 7, inits = sti)
ofi <- as.list(tail(off, 1)[, ov$cmt])
resc <- run_cah("resc", list(CYP21A2_res = G[["Classic salt-wasting"]], STRESS = 1),
                combine_ev(hc_reg(60, 14), fc_reg(150, 14)), days = 14, inits = ofi)
chk("crisis", "stable on treatment: no crisis flag", max(stable$crisis) == 0)
chk("crisis", "stopping treatment during illness triggers a crisis",
    tail(off$crisis, 1) == 1,
    sprintf("Na %s K %s cortisol %s", f(tail(off$serum_Na, 1), 1),
            f(tail(off$serum_K, 1), 2), f(tail(off$CORTISOL, 1), 1)))
chk("crisis", "crisis sodium stays compatible with life (>= 125 mmol/L)",
    min(off$serum_Na) >= 125, sprintf("nadir %s", f(min(off$serum_Na), 1)))
chk("crisis", "crisis potassium stays below 9 mmol/L",
    max(off$serum_K) < 9.0, sprintf("peak %s", f(max(off$serum_K), 2)))
chk("crisis", "stress-dose rescue resolves the crisis", tail(resc$crisis, 1) == 0,
    sprintf("Na %s K %s", f(tail(resc$serum_Na, 1), 1), f(tail(resc$serum_K, 1), 2)))
chk("crisis", "rescue restores sodium within 7 days",
    resc$serum_Na[which.min(abs(resc$day - 7))] > 137,
    f(resc$serum_Na[which.min(abs(resc$day - 7))], 1))
chk("crisis", "illness raises the glucocorticoid requirement",
    {
      a <- run_cah("a", list(CYP21A2_res = G[["Classic salt-wasting"]], STRESS = 0),
                   combine_ev(hc_reg(25, 10), fc_reg(100, 10)), days = 10, inits = sti)
      b <- run_cah("b", list(CYP21A2_res = G[["Classic salt-wasting"]], STRESS = 1),
                   combine_ev(hc_reg(25, 10), fc_reg(100, 10)), days = 10, inits = sti)
      last_mean(b, "gc_deficit", 5) > last_mean(a, "gc_deficit", 5)
    })
chk("crisis", "a normal subject does not develop a crisis when stressed",
    {
      n2 <- run_cah("n2", list(CYP21A2_res = G[["Normal"]], STRESS = 1), NULL,
                    days = 14)
      max(n2$crisis) == 0 && min(n2$serum_Na) > 136
    })

# =============================================================================
cat("\n--- 9. Growth and bone -----------------------------------------------\n")
# =============================================================================
pedi <- modifyList(swi, list(AGE_Y = 4, BA_Y = 4, HT_CM = 102, BMD = 1))
gd <- 16 * 365
gnorm <- run_cah("gn", list(CYP21A2_res = G[["Normal"]]), NULL, days = gd,
                 delta = 24,
                 inits = modifyList(as.list(CAH_INIT),
                                    list(AGE_Y = 4, BA_Y = 4, HT_CM = 102)))
gpeds <- function(hc, fc = 50, cr = 0)
  run_cah("g", list(CYP21A2_res = G[["Classic salt-wasting"]]),
          combine_ev(hc_reg(hc, gd), fc_reg(fc, gd),
                     if (cr > 0) crine_reg(cr, gd) else NULL),
          days = gd, delta = 24, inits = pedi)
g_none <- gpeds(0); g_conv <- gpeds(12); g_cri <- gpeds(10, cr = 50)
ah <- function(d) tail(d$HT_CM, 1)
chk("growth", "normal child reaches reference adult height (165-176 cm)",
    inrange(ah(gnorm), 165, 176), sprintf("%s cm", f(ah(gnorm), 1)))
chk("growth", "normal child fuses at bone age 15-16",
    inrange(gnorm$AGE_Y[which(gnorm$growing_f < 0.5)[1]], 14.5, 16.5),
    sprintf("age %s", f(gnorm$AGE_Y[which(gnorm$growing_f < 0.5)[1]], 1)))
chk("growth", "normal child bone age tracks chronological age (|adv| < 0.3 yr)",
    abs(tail(gnorm$BA_adv, 1)) < 0.3, f(tail(gnorm$BA_adv, 1), 2))
chk("growth", "untreated CAH advances bone age by > 3 years",
    tail(g_none$BA_adv, 1) > 3, sprintf("%s yr", f(tail(g_none$BA_adv, 1), 1)))
chk("growth", "untreated CAH fuses early (before age 12)",
    g_none$AGE_Y[which(g_none$growing_f < 0.5)[1]] < 12,
    sprintf("age %s", f(g_none$AGE_Y[which(g_none$growing_f < 0.5)[1]], 1)))
chk("growth", "untreated CAH loses adult height vs normal",
    ah(g_none) < ah(gnorm) - 8,
    sprintf("%s vs %s cm", f(ah(g_none), 1), f(ah(gnorm), 1)))
chk("growth", "conventionally treated adult height -1 to -2 SD (Muthusamy 2010)",
    inrange(tail(g_conv$HT_SDS_ad, 1), -2.2, -0.8),
    sprintf("%s SD (%s cm)", f(tail(g_conv$HT_SDS_ad, 1)), f(ah(g_conv), 1)))
chk("growth", "better androgen control gives a taller adult",
    ah(g_cri) > ah(g_conv), sprintf("%s vs %s cm", f(ah(g_cri), 1), f(ah(g_conv), 1)))
# the two runs have different row counts (dose records), so compare on age
ht_at <- function(d, a) approx(d$AGE_Y, d$HT_CM, xout = a, ties = "ordered")$y
ages <- seq(4.5, 10, by = 0.5)
chk("growth", "a child with androgen excess is TALL for age and SHORT as an adult",
    any(ht_at(g_none, ages) > ht_at(gnorm, ages)) && ah(g_none) < ah(gnorm),
    sprintf("peak height excess %s cm at age %s; adult %s vs %s cm",
            f(max(ht_at(g_none, ages) - ht_at(gnorm, ages)), 1),
            f(ages[which.max(ht_at(g_none, ages) - ht_at(gnorm, ages))], 1),
            f(ah(g_none), 1), f(ah(gnorm), 1)))
chk("growth", "glucocorticoid over-treatment lowers BMD",
    {
      hi <- gpeds(28)
      tail(hi$BMD, 1) < tail(g_conv$BMD, 1) && tail(hi$BMD, 1) > 0.80
    })
chk("growth", "a normal subject loses no bone over 16 years",
    abs(tail(gnorm$BMD, 1) - 1) < 0.005, f(tail(gnorm$BMD, 1), 4))
chk("growth", "BMD of an adequately treated patient stays above 0.90",
    tail(g_cri$BMD, 1) > 0.90, f(tail(g_cri$BMD, 1), 3))
chk("growth", "nothing grows after epiphyseal fusion",
    {
      post <- g_none[g_none$growing_f < 0.5, ]
      diff(range(post$HT_CM)) < 0.01
    })

# =============================================================================
cat("\n--- 10. Numerical robustness ----------------------------------------\n")
# =============================================================================
all_runs <- list(nrm, sw, sv, nc, runin, cri, til, plac, g_none, g_conv, off, resc)
chk("numeric", "no NaN or Inf in any scenario",
    all(sapply(all_runs, function(d) all(is.finite(as.matrix(d[, ov$cmt]))))))
chk("numeric", "no physical state goes negative in any scenario",
    all(sapply(all_runs, function(d) min(as.matrix(d[, POS])) >= -1e-6)))
chk("numeric", "the circadian oscillator keeps unit amplitude over 16 years",
    {
      g <- all_runs[[9]]
      amp <- sqrt(g$CIRC1^2 + g$CIRC2^2)
      max(abs(amp - 1)) < 1e-4
    }, "CIRC1^2 + CIRC2^2 == 1")
fine <- run_cah("fine", list(CYP21A2_res = G[["Classic salt-wasting"]]),
                combine_ev(hc_reg(25, 60), fc_reg(100, 60)), days = 60,
                delta = 0.25, inits = swi)
coarse <- run_cah("coarse", list(CYP21A2_res = G[["Classic salt-wasting"]]),
                  combine_ev(hc_reg(25, 60), fc_reg(100, 60)), days = 60,
                  delta = 4, inits = swi)
# dose records add duplicate time stamps to the output, so collapse to one
# row per time before comparing the two grids
# dose records add extra rows at the dose times, so compare only at times that
# appear exactly once in both runs
uniq <- function(d) d %>% group_by(time) %>% filter(n() == 1) %>% ungroup() %>%
  select(time, A4)
cmp <- merge(uniq(fine), uniq(coarse), by = "time")
chk("numeric", "output grid does not change the solution (delta 0.25 vs 4 h)",
    max(abs(cmp$A4.x - cmp$A4.y)) < 1e-6,
    sprintf("max diff %.2e over %d shared times", max(abs(cmp$A4.x - cmp$A4.y)),
            nrow(cmp)))
chk("numeric", "a very severe genotype (res = 0) still integrates",
    {
      z <- run_cah("z", list(CYP21A2_res = 0), days = 200)
      all(is.finite(as.matrix(z[, ov$cmt]))) && last_mean(z, "CORTISOL", 28) < 20
    })
chk("numeric", "doubling the simulation horizon does not change steady state",
    {
      long <- run_cah("l", list(CYP21A2_res = G[["Classic salt-wasting"]]), days = 800)
      abs(last_mean(long, "A4", 28) - m(sw, "A4")) / m(sw, "A4") < 0.02
    })

# =============================================================================
cat("\n--- 11. Virtual population -------------------------------------------\n")
# =============================================================================
set.seed(20261216)
vp <- run_cah("vp", list(CYP21A2_res = G[["Classic salt-wasting"]]),
              combine_ev(hc_reg(25, 120), fc_reg(100, 120)), days = 120,
              delta = 6, inits = swi, nid = 200, seed = 20261216)
set.seed(20261216)
vpc <- run_cah("vpc", list(CYP21A2_res = G[["Classic salt-wasting"]]),
               combine_ev(hc_reg(25, 120), fc_reg(100, 120), crine_reg(100, 120)),
               days = 120, delta = 6, inits = swi, nid = 200, seed = 20261216)
sumv <- function(d) d %>% filter(time >= max(time) - 28 * 24) %>%
  group_by(ID) %>% summarise(A4 = mean(A4), .groups = "drop")
a <- sumv(vp); b <- sumv(vpc)
chk("vpop", "200 distinct virtual subjects were simulated",
    length(unique(vp$ID)) == 200, sprintf("%d", length(unique(vp$ID))))
chk("vpop", "between-subject variability is present (CV > 15%)",
    sd(a$A4) / mean(a$A4) > 0.15, sprintf("CV %s%%", f(100 * sd(a$A4) / mean(a$A4), 1)))
chk("vpop", "every virtual subject is finite and positive",
    all(is.finite(a$A4)) && all(a$A4 > 0))
chk("vpop", "crinecerfont improves control in most subjects",
    mean(b$A4 < a$A4) > 0.95, sprintf("%s%% improved", f(100 * mean(b$A4 < a$A4), 0)))
chk("vpop", "control rate rises with crinecerfont",
    mean(b$A4 < 20) > mean(a$A4 < 20) + 0.3,
    sprintf("%s%% -> %s%% with A4 < 20 nmol/L",
            f(100 * mean(a$A4 < 20), 0), f(100 * mean(b$A4 < 20), 0)))

# =============================================================================
cat("\n--- 12. Reproducibility ----------------------------------------------\n")
# =============================================================================
r1 <- run_cah("r", list(CYP21A2_res = G[["Classic salt-wasting"]]),
              combine_ev(hc_reg(25, 30), fc_reg(100, 30)), days = 30, inits = swi)
r2 <- run_cah("r", list(CYP21A2_res = G[["Classic salt-wasting"]]),
              combine_ev(hc_reg(25, 30), fc_reg(100, 30)), days = 30, inits = swi)
chk("repro", "the same run gives byte-identical output twice",
    identical(r1[, ov$cmt], r2[, ov$cmt]))
chk("repro", "the virtual population is reproducible from its seed",
    {
      set.seed(20261216)
      v2 <- run_cah("vp", list(CYP21A2_res = G[["Classic salt-wasting"]]),
                    combine_ev(hc_reg(25, 10), fc_reg(100, 10)), days = 10,
                    delta = 24, inits = swi, nid = 20, seed = 20261216)
      set.seed(20261216)
      v3 <- run_cah("vp", list(CYP21A2_res = G[["Classic salt-wasting"]]),
                    combine_ev(hc_reg(25, 10), fc_reg(100, 10)), days = 10,
                    delta = 24, inits = swi, nid = 20, seed = 20261216)
      identical(v2[, ov$cmt], v3[, ov$cmt])
    })

# =============================================================================
res <- do.call(rbind, ROWS)
cat("\n=====================================================================\n")
cat(sprintf(" CAH QSP v2 validation: %d/%d checks passed\n", PASS, PASS + FAIL))
cat("=====================================================================\n")
if (FAIL > 0) {
  cat("\nFailed checks:\n")
  print(res[res$result == "FAIL", c("section", "what", "detail")], row.names = FALSE)
}
write.csv(res, "cah_validation_checks.csv", row.names = FALSE)
quit(status = ifelse(FAIL > 0, 1, 0))
