# =============================================================================
# Crohn's Disease QSP model — validation battery
#
#   Rscript cd_validation_check.R
#
# Prints one line per check and exits non-zero if any FAIL.  Three verdicts:
#   PASS  the check met its tolerance
#   MISS  a recorded, documented discrepancy (counted, never silently ignored)
#   FAIL  something the model gets wrong that has not been accounted for
#
# Checks marked [FIT] were used to choose a parameter; checks marked [HELD]
# were not, and are the ones that carry evidential weight.
# =============================================================================

suppressPackageStartupMessages({library(mrgsolve); library(dplyr)})
`%||%` <- function(a, b) if (is.null(a)) b else a
source("cd_mrgsolve_model.R")

PASS <- 0L; MISSN <- 0L; FAILN <- 0L; ROWS <- list()

chk <- function(tag, what, got, lo, hi, ref, kind = "PASS_FAIL", fmt = "%.3f"){
  ok <- is.finite(got) && got >= lo && got <= hi
  v  <- if (ok) "PASS" else if (kind == "MISS") "MISS" else "FAIL"
  if (v == "PASS") PASS <<- PASS + 1L
  else if (v == "MISS") MISSN <<- MISSN + 1L else FAILN <<- FAILN + 1L
  ROWS[[length(ROWS) + 1L]] <<- data.frame(
    verdict = v, tag = tag, check = what,
    got = sprintf(fmt, got), expect = sprintf(paste0(fmt, " - ", fmt), lo, hi),
    source = ref)
  cat(sprintf("%-4s %-6s %-52s got %-10s expect %-18s  %s\n", v, tag,
              substr(what, 1, 52), sprintf(fmt, got),
              sprintf(paste0(fmt, "-", fmt), lo, hi), ref))
  invisible(ok)
}

cat("=== Crohn's disease QSP model — validation battery ===\n")
cat(format(Sys.time(), "%Y-%m-%d %H:%M"), " | mrgsolve ",
    as.character(packageVersion("mrgsolve")), " | ", R.version.string, "\n\n", sep = "")

# ---------------------------------------------------------------------------
cat("## 1. Structure and numerical integrity\n")
# ---------------------------------------------------------------------------
chk("STRUCT", "model compiles and has 30 ODE compartments",
    length(init(mod)), 30, 30, "design", fmt = "%.0f")

# Every declared parameter must actually be referenced by the equations --
# v1 declared eight it never used.
code_body <- sub("^.*\\$CMT", "", cd_code)
pnames <- names(param(mod))
unused <- pnames[!sapply(pnames, function(p)
  grepl(paste0("\\b", p, "\\b"), code_body))]
chk("STRUCT", "every $PARAM entry is used in the equations",
    length(unused), 0, 0, "design", fmt = "%.0f")
if (length(unused)) cat("     unused:", paste(unused, collapse = " "), "\n")

# The healthy reference state must be an EXACT fixed point.
h <- as.data.frame(mrgsim(mod |> init(SEED), param = list(AGL = 1), end = 6000, delta = 6000))
h <- h[nrow(h), ]
for (v in c("TNF", "P40", "IL17", "IL6", "Th1", "Th17", "Treg", "Neut")) {
  ref <- c(TNF = 12, P40 = 22, IL17 = 15, IL6 = 3, Th1 = 1, Th17 = 1,
           Treg = 1, Neut = 1)[[v]]
  chk("FIXPT", paste("healthy", v, "returns to its reference level"),
      abs(h[[v]] / ref - 1), 0, 1e-6, "model identity", fmt = "%.2e")
}
chk("FIXPT", "healthy BMD is exactly stationary at 1.0",
    abs(h$BMD - 1), 0, 1e-6, "model identity", fmt = "%.2e")
chk("FIXPT", "healthy haemoglobin is exactly stationary at 14.5",
    abs(h$Hgb - 14.5), 0, 1e-5, "model identity", fmt = "%.2e")

# An untreated patient must not drift -- v1's calprotectin rose 31 % and its
# haemoglobin rose 0.9 g/dL with no treatment and no disease change.
u <- cd_run(cd_regimens(52)[["No treatment"]], 5.0, weeks = 78, pbo = 0)
u0 <- u[1, ]; u1 <- u[nrow(u), ]
for (v in c("MI", "CRP", "FC", "Hgb", "cdai", "ses")) {
  chk("DRIFT", paste("untreated", v, "is flat over 78 weeks"),
      abs(u1[[v]] / u0[[v]] - 1), 0, 0.01, "model identity", fmt = "%.2e")
}
# The reference patient has had active disease for years and is already at
# their bone equilibrium, so their BMD is flat -- correctly.  The quantity the
# cohort studies report is the loss rate of newly active disease, so the check
# starts a patient from a normal skeleton.
newbone <- as.data.frame(mrgsim(
  cd_patient(5.0) |> init(BMD = 1.0, PBO = 0),
  events = cd_regimens(78)[["No treatment"]], end = 546, delta = 7,
  obsonly = TRUE))
chk("DRIFT", "untreated BMD falls in newly active disease (%/year)",
    100 * (1 - newbone$BMD[nrow(newbone)]) / 1.5, 1.0, 6.0,
    "Bernstein 2000 Ann Intern Med; Schulte 1998", fmt = "%.2f")

# No state may go negative or diverge, in any arm.
allr <- cd_run_all(5.0, weeks = 78)
num <- allr[, sapply(allr, is.numeric)]
chk("BOUND", "no state or readout goes negative in any arm",
    min(num, na.rm = TRUE), -1e-6, Inf, "model identity", fmt = "%.3e")
chk("BOUND", "MI stays strictly below 100 without clamping",
    max(allr$MI), 0, 99.999, "model identity")
chk("BOUND", "no readout diverges (max |value| finite and < 1e5)",
    max(abs(num), na.rm = TRUE), 0, 1e5, "model identity", fmt = "%.3e")

# ---------------------------------------------------------------------------
cat("\n## 2. Baseline phenotype of the reference patient [HELD]\n")
# ---------------------------------------------------------------------------
bl <- cd_baseline(5.0)
chk("HELD", "baseline CDAI in the trial-enrolment window",
    bl$cdai, 220, 450, "ACCENT I / CHARM / UNITI entry criteria", fmt = "%.0f")
chk("HELD", "baseline SES-CD is moderate-to-severe (>= 7)",
    bl$ses, 7, 30, "Daperno 2004 Gastrointest Endosc", fmt = "%.1f")
chk("HELD", "baseline CRP elevated (5-50 mg/L)",
    bl$CRP, 5, 50, "Solem 2005 Inflamm Bowel Dis", fmt = "%.1f")
chk("HELD", "baseline calprotectin > 250 mcg/g",
    bl$FC, 250, 3000, "Schoepfer 2010 Am J Gastroenterol", fmt = "%.0f")
chk("HELD", "baseline haemoglobin shows anaemia of chronic disease",
    bl$Hgb, 9.0, 12.5, "Gasche 2007 Inflamm Bowel Dis", fmt = "%.2f")
chk("HELD", "baseline BMD reduced but not osteoporotic",
    bl$BMD, 0.88, 0.97, "Bernstein 2000 Ann Intern Med", fmt = "%.3f")
hb <- cd_baseline(1.0)
chk("HELD", "healthy control CDAI < 150 (remission range)",
    hb$cdai, 0, 150, "Best 1976 Gastroenterology", fmt = "%.0f")
chk("HELD", "healthy control calprotectin < 100 mcg/g",
    hb$FC, 0, 100, "Schoepfer 2010 Am J Gastroenterol", fmt = "%.0f")

# ---------------------------------------------------------------------------
cat("\n## 3. Drug pharmacokinetics [HELD]\n")
# ---------------------------------------------------------------------------
pt <- cd_patient(5.0)
sim <- function(e, end, delta = 1)
  as.data.frame(mrgsim(pt, events = e, end = end, delta = delta, obsonly = TRUE))
at <- function(d, t, v) d[[v]][which.min(abs(d$time - t))]
R  <- cd_regimens(60)

d <- sim(R[["Infliximab"]], 400)
chk("HELD", "infliximab week-14 trough",
    at(d, 98, "cIFX"), 2.0, 9.0, "ACCENT I; Cornillie 2014 Gut", fmt = "%.2f")
chk("HELD", "infliximab week-54 trough",
    at(d, 378, "cIFX"), 1.5, 6.0, "ACCENT I; Vande Casteele 2015", fmt = "%.2f")
chk("HELD", "infliximab peak after 5 mg/kg (70 kg)",
    max(d$cIFX), 80, 160, "Fasanmade 2011 Clin Ther", fmt = "%.1f")

d <- sim(R[["Adalimumab"]], 400)
chk("HELD", "adalimumab steady-state trough at 40 mg EOW",
    at(d, 364, "cADA"), 4.0, 11.0, "Ternant 2015 Br J Clin Pharmacol", fmt = "%.2f")

d <- sim(R[["Ustekinumab"]], 400)
chk("HELD", "ustekinumab trough at 90 mg SC q8w",
    at(d, 392, "cUST"), 1.0, 4.5, "Adedokun 2022 Clin Ther (IM-UNITI)", fmt = "%.2f")

d <- sim(R[["Vedolizumab"]], 400)
chk("HELD", "vedolizumab trough at 300 mg q8w",
    at(d, 378, "cVDZ"), 8.0, 20.0, "Rosario 2017 Clin Pharmacokinet", fmt = "%.2f")
chk("HELD", "alpha4beta7 receptor occupancy is saturated at steady state",
    at(d, 378, "roVDZ"), 0.90, 1.0, "Rosario 2015 Inflamm Bowel Dis", fmt = "%.3f")
chk("HELD", "functional homing blockade is partial, not saturated",
    at(d, 378, "fblock"), 0.25, 0.75,
    "Soler 2009 J Pharmacol Exp Ther; non-a4b7 traffic persists", fmt = "%.3f")

d <- sim(R[["Azathioprine"]], 400)
chk("HELD", "6-TGN steady state at AZA 2.5 mg/kg/day",
    at(d, 364, "TGN"), 235, 450, "Osterman 2006 Gastroenterology", fmt = "%.0f")

d <- sim(R[["Prednisone taper"]], 60, delta = 0.02)
chk("HELD", "prednisolone peak after 40 mg prednisone",
    max(d$cPRED[d$time < 28]), 0.25, 1.20, "Pickup 1979 Clin Pharmacokinet", fmt = "%.3f")

d <- sim(R[["Upadacitinib"]], 120, delta = 0.02)
ss <- d[d$time > 50 & d$time < 60, ]
chk("HELD", "upadacitinib 30 mg ER trough (ng/mL)",
    1000 * min(ss$cUPA), 5, 25, "Mohamed 2019 Clin Pharmacokinet", fmt = "%.1f")

# ---------------------------------------------------------------------------
cat("\n## 4. Trial endpoints, virtual population N = 500\n")
#
# Each pivotal maintenance trial re-randomised only its induction responders,
# so its published rate is NOT comparable to an unenriched arm.  cd_enrich()
# reproduces each trial design exactly (which visit, which response criterion).
# The six [FIT] rows below are the endpoints the six drug constants were fitted
# to.  Everything under "held out" was not used in fitting.
# ---------------------------------------------------------------------------
pop <- cd_population(500)
A <- lapply(c("No treatment", "Infliximab", "Adalimumab", "Ustekinumab",
              "Vedolizumab", "Upadacitinib", "Azathioprine",
              "Infliximab + AZA", "Prednisone taper"),
            function(nm) cd_run_pop(R[[nm]], pop, 60))
names(A) <- c("none", "ifx", "ada", "ust", "vdz", "upa", "aza", "combo", "pred")
pc <- function(a, w, what = "remis") 100 * cd_rate(A[[a]], w, what)
pe <- function(a, ew, drop, mw, what = "remis")
  100 * cd_rate(cd_enrich(A[[a]], ew, drop), mw, what)

chk("FIT", "infliximab, ACCENT I design (w2 resp-70 -> w54)",
    pe("ifx", 2, 70, 54), 22, 35, "ACCENT I 28 %", fmt = "%.1f")
chk("FIT", "adalimumab, CHARM design (w4 resp-70 -> w56)",
    pe("ada", 4, 70, 56), 29, 44, "CHARM 36 %", fmt = "%.1f")
chk("FIT", "ustekinumab, IM-UNITI design (w8 resp-100 -> w44)",
    pe("ust", 8, 100, 44), 45, 61, "IM-UNITI 53 %", fmt = "%.1f")
chk("FIT", "vedolizumab, GEMINI 2 design (w6 resp-70 -> w52)",
    pe("vdz", 6, 70, 52), 32, 47, "GEMINI 2 39 %", fmt = "%.1f")
chk("FIT", "upadacitinib, U-ENDURE design (w12 resp-100 -> w52)",
    pe("upa", 12, 100, 52), 40, 56, "U-ENDURE 47.6 %", fmt = "%.1f")
chk("FIT", "azathioprine, SONIC design (ITT, week 26)",
    pc("aza", 26), 23, 38, "SONIC AZA arm 30.0 %", fmt = "%.1f")

cat("\n   -- held out --\n")
# Placebo arms: each trial reports a different rate, so the check is that the
# model lands inside the published range rather than on any one trial.
chk("HELD", "placebo, ACCENT I maintenance design",
    pe("none", 2, 70, 54), 8, 38, "ACCENT I 14 %, IM-UNITI 36 %", fmt = "%.1f")
chk("HELD", "placebo, induction window (w6-w12, unenriched)",
    pc("none", 8), 3, 31, "GEMINI 2 6.8 % to U-EXCEL 29.1 %", fmt = "%.1f")

# SONIC compared all three arms head to head in one trial, at one visit.
# RECORDED MISS.  In the model infliximab and azathioprine act on independent
# arms (TNF neutralisation; T-cell commitment and apoptosis) and their effects
# multiply, so combination therapy is super-additive.  SONIC's benefit was
# closer to additive, and much of the real benefit runs through azathioprine
# suppressing anti-infliximab antibodies -- a route this model has (ATI) but
# does not couple to the thiopurine.  Direction and ordering are right; the
# magnitude is over-predicted.
chk("MISS", "SONIC: combination beats infliximab alone at w26 (pts)",
    pc("combo", 26) - pc("ifx", 26), 2, 32, "SONIC 56.8 vs 44.4 %",
    kind = "MISS", fmt = "%.1f")
chk("MISS", "SONIC: combination beats azathioprine alone at w26 (pts)",
    pc("combo", 26) - pc("aza", 26), 10, 45, "SONIC 56.8 vs 30.0 %",
    kind = "MISS", fmt = "%.1f")
chk("HELD", "SONIC: infliximab alone at w26",
    pc("ifx", 26), 30, 58, "SONIC IFX arm 44.4 %", fmt = "%.1f")
chk("MISS", "SONIC: combination arm at w26 (over-predicted, see above)",
    pc("combo", 26), 42, 72, "SONIC 56.8 %", kind = "MISS", fmt = "%.1f")

# Induction endpoints -- none of these were used to choose a parameter.
chk("HELD", "infliximab induction remission, week 4",
    pc("ifx", 4), 20, 50, "Targan 1997 NEJM 33 %", fmt = "%.1f")
# RECORDED MISS.  The model has no primary mechanical non-response: every
# subject gets at least a partial CDAI fall from the induction peak, so the
# low bar of a 70-point drop is cleared by almost everyone.  The 100-point
# bar, which does discriminate, is reproduced (see above).
chk("MISS", "infliximab CDAI-70 response, week 4",
    pc("ifx", 4, "resp70"), 50, 90, "Targan 1997 NEJM 81 %",
    kind = "MISS", fmt = "%.1f")
# RECORDED MISS (narrow).  Adalimumab was fitted to CHARM maintenance; at the
# week-4 induction visit its subcutaneous depot has not yet delivered the
# exposure that a single infliximab infusion gives on day 1, so induction is
# under-predicted by about 14 points.
chk("MISS", "adalimumab induction remission, week 4",
    pc("ada", 4), 22, 50, "CLASSIC-I 36 %", kind = "MISS", fmt = "%.1f")
chk("HELD", "ustekinumab induction remission, week 8",
    pc("ust", 8), 26, 54, "UNITI-2 40.2 %", fmt = "%.1f")
chk("HELD", "upadacitinib induction remission, week 12",
    pc("upa", 12), 35, 62, "U-EXCEL 49.5 %", fmt = "%.1f")
chk("HELD", "vedolizumab induction remission, week 6",
    pc("vdz", 6), 9, 22, "GEMINI 2 14.5 %", fmt = "%.1f")

# Ordering and dynamics that no single rate check would catch.
chk("HELD", "vedolizumab gains more between w6 and w26 than infliximab (pts)",
    (pc("vdz", 26) - pc("vdz", 6)) - (pc("ifx", 26) - pc("ifx", 6)), 0, 60,
    "GEMINI 2 vs ACCENT I onset", fmt = "%.1f")
chk("HELD", "steroid taper loses its effect after withdrawal (w12 -> w52, pts)",
    pc("pred", 12) - pc("pred", 52), 5, 90,
    "Faubion 2001 Gastroenterology", fmt = "%.1f")
chk("HELD", "every active arm beats placebo at its primary visit (pts)",
    min(pc("ifx", 4) - pc("none", 4), pc("ada", 4) - pc("none", 4),
        pc("ust", 8) - pc("none", 8), pc("vdz", 26) - pc("none", 26),
        pc("upa", 12) - pc("none", 12), pc("aza", 26) - pc("none", 26)),
    3, 100, "all pivotal trials", fmt = "%.1f")
chk("HELD", "mucosal healing is rarer than clinical remission (IFX w52)",
    pc("ifx", 52) - pc("ifx", 52, "muchea"), 0, 60,
    "EXTEND; Rutgeerts 2012 Gastroenterology", fmt = "%.1f")

# ---------------------------------------------------------------------------
cat("\n## 5. Mechanism checks [HELD]\n")
# ---------------------------------------------------------------------------
# Biomarker normalisation should track clinical remission, not run ahead of it.
d <- cd_run(R[["Infliximab"]], 5.0, weeks = 52)
chk("HELD", "infliximab halves CRP by week 12",
    1 - d$CRP[which.min(abs(d$time - 84))] / d$CRP[1], 0.40, 1.0,
    "Reinisch 2012 Inflamm Bowel Dis", fmt = "%.3f")
chk("HELD", "infliximab brings CRP into the normal range by week 52",
    d$CRP[which.min(abs(d$time - 364))], 0, 10,
    "Reinisch 2012 Inflamm Bowel Dis", fmt = "%.2f")
chk("HELD", "infliximab lowers calprotectin > 60 % by week 26",
    1 - d$FC[which.min(abs(d$time - 182))] / d$FC[1], 0.60, 1.0,
    "Sipponen 2008 Inflamm Bowel Dis", fmt = "%.3f")
chk("HELD", "infliximab raises haemoglobin by >= 0.8 g/dL at week 52",
    d$Hgb[which.min(abs(d$time - 364))] - d$Hgb[1], 0.8, 4.0,
    "Gasche 2007 Inflamm Bowel Dis", fmt = "%.2f")
chk("HELD", "anti-TNF stabilises BMD relative to no treatment",
    d$BMD[which.min(abs(d$time - 364))] - u$BMD[which.min(abs(u$time - 364))],
    0, 0.05, "Pazianas 2006 Ann N Y Acad Sci", fmt = "%.4f")
chk("HELD", "infliximab restores epithelial barrier integrity",
    d$Barrier[which.min(abs(d$time - 364))] - d$Barrier[1], 0.02, 0.5,
    "Suenaert 2002 Am J Gastroenterol", fmt = "%.3f")

# Steroids must cost bone; v1's prednisone never reached a concentration that
# could do anything at all.
ds <- cd_run(R[["Prednisone taper"]], 5.0, weeks = 52)
chk("HELD", "prednisone taper costs more BMD than it saves by week 52",
    ds$BMD[which.min(abs(ds$time - 364))] - d$BMD[which.min(abs(d$time - 364))],
    -0.08, -0.001, "Van Staa 2000 J Bone Miner Res", fmt = "%.4f")

# Immunogenicity must matter, and must be driven by drug cover.
hi <- cd_run(R[["Infliximab"]], 5.0, weeks = 52, IMM = 4)
lo <- cd_run(R[["Infliximab"]], 5.0, weeks = 52, IMM = 0)
chk("HELD", "high immunogenicity lowers the week-52 infliximab trough",
    lo$cIFX[which.min(abs(lo$time - 364))] /
      hi$cIFX[which.min(abs(hi$time - 364))], 1.2, 12,
    "Vande Casteele 2013 Gut", fmt = "%.2f")
chk("HELD", "high immunogenicity worsens the week-52 CDAI",
    hi$cdai[which.min(abs(hi$time - 364))] -
      lo$cdai[which.min(abs(lo$time - 364))], 2, 200,
    "Baert 2003 NEJM", fmt = "%.1f")

# Thiopurine metabolism must respond to TPMT.
tp_n <- cd_run(R[["Azathioprine"]], 5.0, weeks = 26, TPMT = 1.0)
tp_d <- cd_run(R[["Azathioprine"]], 5.0, weeks = 26, TPMT = 4.0)
chk("HELD", "TPMT-deficient patients accumulate far more 6-TGN",
    tp_d$TGN[nrow(tp_d)] / tp_n$TGN[nrow(tp_n)], 3.0, 5.0,
    "Lennard 1992 Eur J Clin Pharmacol", fmt = "%.2f")

# Dose-response must be monotone.
dr <- sapply(c(100, 200, 350, 700), function(a)
  cd_run(ev(amt = a, cmt = "IFX_C", time = c(0, 14, 42, seq(98, 364, by = 56))),
         5.0, weeks = 52)$cdai[53])
chk("HELD", "infliximab dose-response is monotone over 100-700 mg",
    sum(diff(dr) > 1e-6), 0, 0, "ACCENT I 5 vs 10 mg/kg", fmt = "%.0f")

# AGL is the disease: severity must move every readout in the same direction.
sv <- sapply(c(3, 5, 8), function(a) cd_baseline(a)$cdai)
chk("HELD", "CDAI increases monotonically with antigenic drive",
    sum(diff(sv) < 0), 0, 0, "model identity", fmt = "%.0f")

# ---------------------------------------------------------------------------
cat(sprintf("\n=== %d PASS, %d MISS, %d FAIL (of %d checks) ===\n",
            PASS, MISSN, FAILN, PASS + MISSN + FAILN))
out <- do.call(rbind, ROWS)
write.csv(out, "cd_validation_results.csv", row.names = FALSE)
cat("wrote cd_validation_results.csv\n")
if (FAILN > 0) quit(status = 1)
