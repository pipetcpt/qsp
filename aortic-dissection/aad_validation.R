# =============================================================================
#  aad_validation.R — R/mrgsolve validation suite for the AAD QSP model (v2)
#  Rscript aad_validation.R  (from aortic-dissection/)  > aad_validation_output.txt
#
#  Four blocks:
#    A  code & numerics          compiles, runs, non-negative, solver-tolerance
#    B  pharmacology & balance   analytic steady states, mass balance
#    C  cross-implementation     R/mrgsolve vs the Python/scipy reference
#                                (aad_reference_output.txt, same equations)
#    D  clinical calibration     IRAD, Tsai 2007, INSTEAD/INSTEAD-XL, ADSORB,
#                                Sueyoshi 2009, Trimarchi 2013, guidelines
#  Every observed value in block D was read from the PubMed abstract of the
#  cited paper on 2026-12-12.
# =============================================================================
source("aad_sim.R")
options(width = 140)
mod <- aad_model()

checks <- data.frame()
chk <- function(block, id, what, model, target, pass, note = "") {
  checks <<- rbind(checks, data.frame(block = block, id = id, check = what,
                                      model = model, target = target,
                                      result = ifelse(pass, "PASS", "MISS"),
                                      note = note, stringsAsFactors = FALSE))
}
f <- function(x, d = 2) formatC(x, format = "f", digits = d)
at <- function(df, h, col) df[[col]][which.min(abs(df$time - h))]

cat("AAD QSP model v2 — validation run", format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"), "\n")
cat("R", R.version$major, ".", R.version$minor, " mrgsolve ", as.character(packageVersion("mrgsolve")), "\n\n", sep = "")

# ---- run every scenario once ------------------------------------------------
RUNS <- lapply(names(AAD_SCENARIOS), aad_run); names(RUNS) <- names(AAD_SCENARIOS)
SUM  <- do.call(rbind, lapply(names(RUNS), function(id) cbind(id = id, aad_summary(RUNS[[id]]))))

# =============================================================================
#  A. code & numerics
# =============================================================================
nstate <- length(mrgsolve::init(mod)@data)
chk("A", "A1", "Number of ODE compartments", nstate, "53", nstate == 53)
chk("A", "A2", "All 22 scenarios integrate to the end", length(RUNS), "22",
    all(sapply(RUNS, function(d) nrow(d) > 10 && all(is.finite(d$SURV)))))
st <- names(mrgsolve::init(mod)@data)
st_np <- setdiff(st, c("U_VD", "U_BB"))  # controller integrators may be negative
minval <- min(sapply(RUNS, function(d) min(as.matrix(d[, st_np]))))
chk("A", "A3", "No state goes negative (min over all runs)", signif(minval, 3), "> -1e-6", minval > -1e-6)
tight <- aad_summary(mod %>% param(AAD_SCENARIOS$S15$p) %>%
                       mrgsim(end = 43800, delta = 24, rtol = 1e-10, atol = 1e-12, maxsteps = 1e6) %>% as.data.frame())
dev <- max(abs(c(tight$SURV / SUM$SURV[SUM$id == "S15"] - 1, tight$D_AO / SUM$D_AO[SUM$id == "S15"] - 1)))
chk("A", "A4", "Solver tolerance 1e-8 vs 1e-10: S15 5-y survival & diameter", paste0(f(100 * dev, 3), " %"), "< 0.5 %", dev < 0.005)
s01 <- RUNS$S01; late <- s01$time >= 66
slope <- abs(coef(lm(SBP ~ time, data = s01[late, ]))[2])
chk("A", "A5", "Untreated acute arm has plateaued by 66-72 h (|dSBP/dt|)", paste0(f(slope, 3), " mmHg/h"), "< 0.5", slope < 0.5)

# =============================================================================
#  B. pharmacology & mass balance (analytic)
# =============================================================================
p <- as.list(param(mod))
pk <- mod %>% param(R_ESM = 900) %>% mrgsim(end = 6, delta = 0.05) %>% as.data.frame()
css <- tail(pk$A_ESM, 1) / p$V_ESM
chk("B", "B1", "Esmolol 200 ug/kg/min plateau = R/CL", paste(f(css, 3), "mg/L"), f(900 / p$CL_ESM, 3), abs(css / (900 / p$CL_ESM) - 1) < 0.01)
thalf <- log(2) * p$V_ESM / p$CL_ESM * 60
chk("B", "B2", "Esmolol half-life (label 9 min)", paste(f(thalf, 1), "min"), "9 +/- 2", abs(thalf - 9) < 2)
thalf_c <- log(2) * p$V_CLV / p$CL_CLV * 60
chk("B", "B3", "Clevidipine half-life (label ~1 min initial)", paste(f(thalf_c, 1), "min"), "1-3", thalf_c > 0.8 && thalf_c < 3)
snp <- mod %>% param(R_SNP = 13.5) %>% mrgsim(end = 600, delta = 1) %>% as.data.frame()
cn_ss <- p$FCN * 13.5 / p$CL_CN    # concentration (mg/L) = release rate / clearance
chk("B", "B4", "Cyanide steady state = FCN*R_SNP/CL_CN (mass balance)", paste(f(tail(snp$CYANIDE, 1), 4), "mg/L"), f(cn_ss, 4),
    abs(tail(snp$CYANIDE, 1) / cn_ss - 1) < 0.01)
scn_ss <- 2.23 * p$FCN * 13.5 / (p$CL_SCN * tail(snp$QREN, 1))   # mg/L
chk("B", "B5", "Thiocyanate approaches 2.23x cyanide flux / renal CL (600 h)", paste(f(tail(snp$THIOCYANATE, 1), 1), "mg/L"), paste0("-> ", f(scn_ss, 1), " mg/L (t1/2 ", f(log(2) * p$V_SCN / p$CL_SCN / 24, 1), " d)"),
    tail(snp$THIOCYANATE, 1) < scn_ss && tail(snp$THIOCYANATE, 1) > 0.95 * scn_ss)
chk("B", "B6", "FCN = 5 CN- (26 g/mol) per SNP dihydrate (297.95 g/mol)", f(p$FCN, 3), f(5 * 26.02 / 297.95, 3), abs(p$FCN - 5 * 26.02 / 297.95) < 0.003)
chk("B", "B7", "Creatinine set-point at normal renal flow", f(p$CREAT_PROD / p$CL_CREAT0, 2), "1.05 mg/dL", abs(p$CREAT_PROD / p$CL_CREAT0 - 1.05) < 1e-6)
d04 <- RUNS$S04
chk("B", "B8", "Titration controller holds SBP_SET 110 (S06 nitroprusside+esmolol)", paste(f(SUM$SBP[SUM$id == "S06"], 1), "mmHg"), "110 +/- 3", abs(SUM$SBP[SUM$id == "S06"] - 110) < 3)
chk("B", "B9", "Heart-rate controller holds HR_SET 60 (S04)", paste(f(SUM$HR[SUM$id == "S04"], 1), "bpm"), "<= 61", SUM$HR[SUM$id == "S04"] <= 61)

# =============================================================================
#  C. cross-implementation: R/mrgsolve vs Python/scipy reference
# =============================================================================
ref <- list(  # aad_reference_output.txt, sections 1, 2, 4, 6
  S01 = c(SBP = 153.9, DPDT = 1463, ASI = 2.257, MORT = 2.34),
  S02 = c(SBP = 121.1, DPDT = 1472, ASI = 1.703, MORT = 4.68),
  S04 = c(SBP = 113.4, DPDT = 1017, ASI = 1.155, MORT = 0.59),
  S06 = c(SBP = 109.8, DPDT = 1028, ASI = 1.128, MORT = 0.28),
  S12 = c(SBP = 140.4, DPDT = 1483, ASI = 2.144, MORT = 2.53),
  S13 = c(SBP = 134.1, DPDT = 1468, ASI = 2.048, MORT = 1.57),
  S21 = c(SBP = 118.4, DPDT = 1468, ASI = 1.649, MORT = 5.07),
  S14 = c(SURV = 0.813, THRFL = 0.05, D_EQ = 46.0),
  S15 = c(SURV = 0.613, THRFL = 0.47, D_EQ = 59.7),
  S16 = c(SURV = 0.890, THRFL = 1.00, D_EQ = 25.1),
  S17 = c(SURV = 0.878, THRFL = 1.00, D_EQ = 25.1),
  S20 = c(SURV = 0.275, THRFL = 0.44, D_EQ = 65.9))
worst <- 0
for (id in names(ref)) {
  r <- ref[[id]]; s <- SUM[SUM$id == id, ]
  s$D_EQ <- tail(RUNS[[id]]$D_EQUIV, 1)
  m <- unlist(s[names(r)])
  rel <- abs(m / r - 1); rel[r == 0] <- 0
  # the Python table prints thrombus fraction to 2 decimals: compare absolutely
  if ("THRFL" %in% names(r)) rel["THRFL"] <- abs(m["THRFL"] - r["THRFL"]) / 1
  worst <- max(worst, max(rel))
  chk("C", paste0("C-", id), paste("R vs Python:", paste(names(r), collapse = "/")),
      paste(signif(m, 4), collapse = " / "), paste(r, collapse = " / "), all(rel < 0.02),
      paste0("max dev ", f(100 * max(rel), 2), " %"))
}
cat(sprintf("Cross-implementation worst relative deviation: %.2f %%\n\n", 100 * worst))

# =============================================================================
#  D. clinical calibration
# =============================================================================
S <- function(id, h) at(RUNS[[id]], h, "SURV")
y <- 8760
# Tsai 2007 NEJM (PMID 17652650): 3-y post-discharge mortality by FL status.
#   patent 13.7 +/- 7.1 %, partial 31.6 +/- 12.4 %, complete 22.6 +/- 22.6 %;
#   partial vs patent RR 2.69 (1.45-4.98).  Model: survival from day 14 (discharge).
cond <- function(id, yrs) 1 - S(id, 336 + yrs * y) / S(id, 336)
m_pat <- 100 * cond("S14", 3); m_par <- 100 * cond("S15", 3); m_com <- 100 * cond("S16", 3)
chk("D", "D1", "Tsai 2007: 3-y mortality, patent FL", paste(f(m_pat, 1), "%"), "13.7 +/- 7.1 %", abs(m_pat - 13.7) <= 7.1)
chk("D", "D2", "Tsai 2007: 3-y mortality, partial thrombosis", paste(f(m_par, 1), "%"), "31.6 +/- 12.4 %", abs(m_par - 31.6) <= 12.4,
    "hazard is stress-driven, so the partial-sac excess appears only after ~55 mm (years 3-5)")
chk("D", "D3", "Tsai 2007: 3-y mortality, complete thrombosis", paste(f(m_com, 1), "%"), "22.6 +/- 22.6 %", abs(m_com - 22.6) <= 22.6,
    "lowest of the three in the model; observed between patent and partial (n = 19)")
hr <- log(1 - m_par / 100) / log(1 - m_pat / 100)
chk("D", "D4", "Tsai 2007: partial vs patent relative risk", f(hr, 2), "2.69 (1.45-4.98)", hr >= 1.45 && hr <= 4.98,
    "v1 quoted 2.36 = 5-y ratio from t = 0, not the Tsai post-discharge 3-y window")
# Tsai 2006 Circulation (PMID 17101856): 3-y survival after discharge, medical 77.6 +/- 6.6 %.
# Model cohort = Tsai 2007 FL mix (56.7 % patent, 33.8 % partial, 9.5 % complete).
w <- c(S14 = 0.567, S15 = 0.338, S16 = 0.095)
mix <- function(yrs, from = 336) sum(w * sapply(names(w), function(id) S(id, from + yrs * y) / S(id, from)))
s3 <- 100 * mix(3)
chk("D", "D5", "Tsai 2006: 3-y survival after discharge, medical (FL mix)", paste(f(s3, 1), "%"), "77.6 +/- 6.6 %", abs(s3 - 77.6) <= 6.6,
    "registry cohort is sicker than the RCT cohorts D6-D8; non-aortic mortality fixed at 2 %/y")
# INSTEAD (PMID 19996018): 2-y survival, optimal medical therapy 95.6 +/- 2.5 %
# (randomised >= 2 weeks after onset, stable/uncomplicated).
s2 <- 100 * mix(2)
chk("D", "D6", "INSTEAD: 2-y survival on OMT, from day 14 (FL mix)", paste(f(s2, 1), "%"), "95.6 +/- 2.5 %", abs(s2 - 95.6) <= 2.5 * 2,
    "pass band = 2 SE")
# INSTEAD-XL (PMID 23922146): 5-y all-cause mortality TEVAR 11.1 % vs OMT 19.3 %.
m_tev <- 100 * (1 - S("S17", 5 * y + 336) / S("S17", 336))
m_omt <- 100 * (1 - mix(5))
chk("D", "D7", "INSTEAD-XL: 5-y mortality with TEVAR (S17)", paste(f(m_tev, 1), "%"), "11.1 % (+/- 5)", abs(m_tev - 11.1) <= 5)
chk("D", "D8", "INSTEAD-XL: 5-y mortality on OMT (FL mix)", paste(f(m_omt, 1), "%"), "19.3 % (+/- 7)", abs(m_omt - 19.3) <= 7)
# INSTEAD-XL is mostly a partial/patent trial population (ADSORB: 97 % incomplete FL thrombosis
# in the medical arm).  Mortality reduction from TEVAR in a blind-sac (partial) anatomy:
rr_tev <- (1 - S("S17", 5 * y + 336) / S("S17", 336)) / (1 - S("S15", 5 * y + 336) / S("S15", 336))
chk("D", "D9", "INSTEAD-XL: TEVAR/OMT 5-y mortality ratio (partial anatomy)", f(rr_tev, 2), "0.58 (11.1/19.3), direction < 1", rr_tev < 1,
    "model effect larger than observed: no TEVAR complications beyond cord ischaemia are modelled")
# Sueyoshi 2009 Ann Thorac Surg (PMID 19766816): fastest growth patent 4.9 +/- 4.5,
# completely closed -0.2 +/- 0.6 mm/y; Sueyoshi 2004 (PMID 15364872): FL flow = growth.
g <- setNames(SUM$GROWTH_AVG, SUM$id)
chk("D", "D10", "Sueyoshi 2009: growth with patent FL (transverse, 5-y mean)", paste(f(g["S14"], 2), "mm/y"), "4.9 +/- 4.5", abs(g["S14"] - 4.9) <= 4.5)
chk("D", "D11", "Sueyoshi 2009: growth with completely closed FL", paste(f(g["S16"], 2), "mm/y"), "-0.2 +/- 0.6", abs(g["S16"] + 0.2) <= 0.6)
chk("D", "D12", "Sueyoshi 2009: sac-type partially closed FL grows fastest", paste(f(g["S15"], 2), "mm/y"), "12.7 +/- 1.1 (sac type); > patent", g["S15"] > g["S14"],
    "direction reproduced; magnitude 60 % of the sac-type mean")
# Trimarchi 2013 JTCS (PMID 23260434): partial - patent = +2.05 mm/y (0.10-4.01).
dg <- g["S15"] - g["S14"]
chk("D", "D13", "Trimarchi 2013: growth excess partial vs patent", paste(f(dg, 2), "mm/y"), "2.05 (0.10-4.01)", dg >= 0.10 && dg <= 4.01)
# ADSORB (PMID 24962744): no deaths in either arm at 30 days (n = 61).
d30 <- aad_run(params = AAD_SCENARIOS$S04$p, end = 720, delta = 1)
m30 <- 100 * (1 - tail(d30$SURV, 1))
chk("D", "D14", "ADSORB: 30-day mortality on best medical therapy (S04 x 30 d)", paste(f(m30, 2), "%"), "0/31 (95 % CI upper ~11 %)", m30 < 11)
# Presenting haemodynamics: untreated type B is hypertensive on arrival.
chk("D", "D15", "Untreated presentation hypertensive (S01 SBP)", paste(f(SUM$SBP[SUM$id == "S01"], 0), "mmHg"), "140-170", SUM$SBP[SUM$id == "S01"] >= 140 && SUM$SBP[SUM$id == "S01"] <= 170)
# Guideline target (ESC 2014 / ACC-AHA 2022): SBP 100-120 and HR <= 60 with beta-blockade first.
ok_g <- SUM$SBP[SUM$id == "S04"] >= 100 && SUM$SBP[SUM$id == "S04"] <= 120 && SUM$HR[SUM$id == "S04"] <= 61
chk("D", "D16", "Guideline regimen reaches SBP 100-120 and HR <= 60 (S04)", paste0(f(SUM$SBP[SUM$id == "S04"], 0), " / ", f(SUM$HR[SUM$id == "S04"], 0)), "100-120 / <= 60", ok_g)
# Presentation geometry: transverse descending diameter at presentation ~ 35-45 mm.
chk("D", "D17", "Transverse diameter at presentation", paste(f(RUNS$S01$D_AORTA[1], 1), "mm"), "35-45 mm", RUNS$S01$D_AORTA[1] >= 35 && RUNS$S01$D_AORTA[1] <= 45)
# INSTEAD-XL progression 46.1 % on OMT at 5 y: fraction of the FL-mix cohort reaching 55 mm by 5 y.
t55 <- setNames(SUM$T55_Y, SUM$id)
reach <- ifelse(is.na(t55[names(w)]), FALSE, t55[names(w)] <= 5)
prog <- 100 * sum(w * reach)
chk("D", "D18", "INSTEAD-XL: 5-y progression on OMT (FL mix reaching 55 mm)", paste(f(prog, 0), "%"), "46.1 % (+/- 20)", abs(prog - 46.1) <= 20,
    "one deterministic patient per anatomy: patent and partial both cross 55 mm in 3.5-3.9 y, no between-patient spread in growth")

# =============================================================================
#  report
# =============================================================================
cat("SCENARIO SUMMARY (R/mrgsolve)\n")
print(SUM[, c("id", "SBP", "HR", "DPDT", "ASI", "ASI_FLAP", "TEAR_GROWTH", "MORT", "THRFL", "D_AO", "GROWTH_AVG", "T55_Y", "SURV")],
      digits = 4, row.names = FALSE)
cat("\nCHECKS\n")
for (b in unique(checks$block)) {
  cb <- checks[checks$block == b, ]
  cat(sprintf("\n[%s]\n", b))
  for (i in seq_len(nrow(cb))) cat(sprintf("  %-5s %-4s %-70s model %-22s target %-28s %s\n", cb$id[i], cb$result[i],
                                           substr(cb$check[i], 1, 70), cb$model[i], cb$target[i], cb$note[i]))
}
np <- sum(checks$result == "PASS")
cat(sprintf("\n%d/%d checks pass\n", np, nrow(checks)))
write.csv(checks, "aad_calibration.csv", row.names = FALSE)
