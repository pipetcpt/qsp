## =============================================================================
##  hdv_validate.R -- validation harness for the chronic hepatitis D QSP model
##  2026-12-14, Claude Code (claude-opus-5-5)
##
##  Run:  Rscript hdv_validate.R            (from this directory)
##
##  What it does, in order
##    1. compiles hdv_mrgsolve_model.R in mrgsolve
##    2. checks that the back-solved untreated baseline is a genuine steady
##       state (d/dt at t = 0, and drift over 2 years)
##    3. checks the two CALIBRATION anchors that fix the bulevirtide PK /
##       NTCP binding (total bile acid fold-rise at 2 mg and 10 mg)
##    4. builds a virtual population and runs every trial arm, then scores
##       the model against the published endpoints, marking each anchor as
##       CALIBRATION (used in the fit) or HELD-OUT (a prediction)
##    5. writes hdv_validation_anchors.csv
##
##  Endpoint definitions follow MYR301: virologic response = HDV RNA
##  undetectable (< 6 IU/mL) or a fall of at least 2 log10 from baseline;
##  ALT normalisation = ALT at or below 40 U/L; combined = both.
## =============================================================================

suppressMessages({library(mrgsolve); library(dplyr)})

MODEL   <- "hdv_mrgsolve_model.R"
LOD     <- 6.0      # IU/mL, assay lower limit of detection
ULN     <- 40.0     # U/L
NPOP    <- 400
CV_RNA  <- 0.25     # log10 SD of a single HDV RNA visit
CV_ALT  <- 0.20     # log-normal CV of a single ALT visit

cat("== 1. BUILD ==============================================================\n")
t0  <- Sys.time()
mod <- mread(MODEL)
E   <- mod@envir
cat(sprintf("   compiled in %.1f s, %d compartments, %d parameters\n",
            as.numeric(difftime(Sys.time(), t0, units = "secs")),
            length(init(mod)), length(param(mod))))

## ---------------------------------------------------------------------------
cat("\n== 2. UNTREATED BASELINE IS A STEADY STATE ================================\n")
d_eps <- as.data.frame(mrgsim(update(mod, end = 0.02, delta = 0.01)))
states <- c("T","IB","IDH","RG","SAG","LAG","LAGP","VD","CCC","SSER","VB",
            "EC","EXH","ALT","HSCA","TBA","ISG","SOCS")
worst <- 0
for (n in states) {
  v <- d_eps[[n]]
  rel <- abs((v[3] - v[1]) / 0.02 / ifelse(v[1] == 0, 1, v[1]))
  worst <- max(worst, rel)
}
cat(sprintf("   worst |relative d/dt| at t = 0 : %.3e per day\n", worst))
d2y <- as.data.frame(mrgsim(update(mod, end = 730, delta = 1)))
drift <- sapply(states, function(n)
  abs(tail(d2y[[n]], 1) / d2y[[n]][1] - 1))
cat(sprintf("   worst 2-year drift           : %.3e (%s)\n",
            max(drift), names(which.max(drift))))
cat(sprintf("   fibrosis progression         : %.3f Ishak/year (lit. 0.15-0.25)\n",
            (tail(d2y$FIB, 1) - d2y$FIB[1]) / 2))
ss_ok <- worst < 1e-8 && max(drift) < 1e-4

## ---------------------------------------------------------------------------
cat("\n== 3. BULEVIRTIDE EXPOSURE AND NTCP OCCUPANCY =============================\n")
blv <- E$blv_dose
tba_of <- function(mg, m = mod) {
  d <- as.data.frame(mrgsim(update(m, end = 60, delta = 0.5),
                            events = blv(mg, 0, 60), Req = "TBAFLD,OCCUP,CBLV"))
  w <- d[d$time >= 45, ]
  c(fold = mean(w$TBAFLD), occ = mean(w$OCCUP), cbar = mean(w$CBLV))
}
tba2  <- tba_of(2); tba10 <- tba_of(10)
cat(sprintf("    2 mg: mean C %6.2f nM | NTCP occupancy %.3f | TBA x%5.2f (obs x3.2)\n",
            tba2[["cbar"]], tba2[["occ"]], tba2[["fold"]]))
cat(sprintf("   10 mg: mean C %6.2f nM | NTCP occupancy %.3f | TBA x%5.2f (obs x13.0)\n",
            tba10[["cbar"]], tba10[["occ"]], tba10[["fold"]]))

## ---------------------------------------------------------------------------
cat("\n== 4. VIRTUAL POPULATION ==================================================\n")
make_pop <- function(n, seed = 20261214) {
  set.seed(seed); p <- as.list(param(mod))
  ln <- function(mu, cv) { s <- sqrt(log(1 + cv^2)); mu * exp(rnorm(n, 0, s) - 0.5 * s^2) }
  pop <- data.frame(
    ID      = seq_len(n),
    DIMM    = ln(p$DIMM,   0.45),   # strength of the HDV-specific CTL response
    DHEP    = ln(p$DHEP,   0.40),   # hepatocyte turnover -> division floor
    KCURE   = ln(p$KCURE,  0.60),   # non-cytolytic intracellular clearance
    KDNTCP  = ln(p$KDNTCP, 0.35),   # PK / target-affinity variability
    CD      = ln(p$CD,     0.20),   # serum HDV RNA clearance
    FRACCC  = pmin(0.75, ln(p$FRACCC, 0.50)),
    PHINT   = pmin(0.95, pmax(0.05, p$PHINT * runif(n, 0.4, 1.6))),
    TGVD    = p$TGVD * 10^rnorm(n, 0, 0.90),
    TGALT   = pmax(45, p$TGALT * exp(rnorm(n, 0, 0.38))),
    TGFIB   = pmin(6, pmax(0, rnorm(n, 2.6, 1.5))),
    TGID    = pmin(0.30, pmax(0.02, p$TGID * exp(rnorm(n, 0, 0.45)))),
    ALTBASE = ln(p$ALTBASE, 0.45))
  r <- 0.35 / 0.55                       # keep the HBsAg+ : HBsAg- ratio
  pop$TGIB <- (1 - pop$TGID) * r / (1 + r)
  pop$TGT  <- (1 - pop$TGID) / (1 + r)
  pop
}
pop <- make_pop(NPOP)
cat(sprintf("   %d patients; baseline HDV RNA median %.2f log10, ALT median %.0f U/L,\n",
            NPOP, median(log10(pop$TGVD)), median(pop$TGALT)))
cat(sprintf("   HDAg+ hepatocytes median %.1f%%, Ishak median %.1f\n",
            100 * median(pop$TGID), median(pop$TGFIB)))

run_arm <- function(ev = NULL, tend = 336, pars = list(), stop_day = NULL) {
  m <- mod; if (length(pars)) m <- param(m, pars)
  m <- update(m, end = tend, delta = 7)
  req <- "VD,ALT,FIB,IDH,SSER,CH,OCCUP,TBAFLD,RG,PLT,NEU"
  out <- if (is.null(ev)) mrgsim(m, idata = pop, Req = req)
         else             mrgsim(m, idata = pop, events = ev, Req = req)
  as.data.frame(out)
}
TGS0 <- as.list(param(mod))$TGS
ends <- function(d, t, seed = 7919) {
  set.seed(seed + round(t))
  w <- d[abs(d$time - t) < 1e-6, ]; w <- w[order(w$ID), ]
  q <- pop[order(pop$ID), ]
  V <- w$VD * 10^rnorm(nrow(w), 0, CV_RNA)
  A <- w$ALT * exp(rnorm(nrow(w), 0, CV_ALT))
  dl <- log10(pmax(V, 1e-12)) - log10(q$TGVD)
  vr <- (V < LOD) | (dl <= -2)
  list(vr = 100 * mean(vr), alt = 100 * mean(A <= ULN),
       comb = 100 * mean(vr & (A <= ULN)), undet = 100 * mean(V < LOD),
       dlog = mean(dl), hbsag_dlog = mean(log10(w$SSER / TGS0)),
       hbsag_1log = 100 * mean(log10(w$SSER / TGS0) <= -1),
       fib = mean(w$FIB), hcc = 100 * mean(1 - exp(-w$CH)))
}

ifn <- E$ifn_dose; lnf <- E$lnf_dose; sirna <- E$sirna_dose; cmb <- E$combine_ev

cat("   running arms ...\n")
arms <- list()
arms$ctrl    <- run_arm(NULL, 336)
arms$blv2    <- run_arm(blv(2, 0, 336), 336)
arms$blv10   <- run_arm(blv(10, 0, 336), 336)
arms$blv2_96 <- run_arm(blv(2, 0, 672), 672)
arms$ifn48   <- run_arm(ifn(180, 0, 336), 504)
arms$ifn96   <- run_arm(ifn(180, 0, 672), 840)
arms$b10ifn  <- run_arm(cmb(blv(10, 0, 336), ifn(180, 0, 336)), 504)
arms$b2ifn   <- run_arm(cmb(blv(2, 0, 336), ifn(180, 0, 336)), 504)
arms$lnf     <- run_arm(lnf(50, 100, 0, 336), 504)
arms$lnfifn  <- run_arm(cmb(lnf(50, 100, 0, 336), ifn(180, 0, 336)), 504)
arms$lam     <- run_arm(ifn(180, 0, 336), 504, pars = list(LAMBDA = 1))
arms$perfect <- run_arm(NULL, 336, pars = list(OCCFIX = 1.0))
arms$ctrl5y  <- run_arm(NULL, 1820)
arms$blv5y   <- run_arm(blv(2, 0, 1820), 1820)

## ---------------------------------------------------------------------------
cat("\n== 5. ANCHORS =============================================================\n")
A <- list()
add <- function(id, src, endpoint, obs, mdl, tol, kind) {
  hit <- is.na(obs) || abs(mdl - obs) <= tol
  A[[length(A) + 1]] <<- data.frame(id = id, source = src, endpoint = endpoint,
    observed = obs, model = round(mdl, 2), tol = tol, kind = kind,
    verdict = ifelse(is.na(obs), "INFO", ifelse(hit, "HIT", "MISS")),
    stringsAsFactors = FALSE)
}
e_ctrl <- ends(arms$ctrl, 336); e2 <- ends(arms$blv2, 336); e10 <- ends(arms$blv10, 336)
e2_96 <- ends(arms$blv2_96, 672)

add("BA-2",  "Bulevirtide label / clin pharm", "total bile acid fold-rise, 2 mg",  3.2, tba2[["fold"]], 0.5, "CALIBRATION")
add("BA-10", "Bulevirtide label / clin pharm", "total bile acid fold-rise, 10 mg", 13.0, tba10[["fold"]], 2.0, "CALIBRATION")
add("M301-VR2",  "MYR301 wk48 (PMID 37345876)", "virologic response, 2 mg (%)",  71, e2$vr,  10, "CALIBRATION")
add("M301-ALT2", "MYR301 wk48 (PMID 37345876)", "ALT normalisation, 2 mg (%)",   51, e2$alt, 10, "CALIBRATION")

add("M301-COMB2",  "MYR301 wk48 (PMID 37345876)", "combined response, 2 mg (%)",   45, e2$comb, 10, "HELD-OUT")
add("M301-UND2",   "MYR301 wk48 (PMID 37345876)", "undetectable HDV RNA, 2 mg (%)", 12, e2$undet, 10, "HELD-OUT")
add("M301-VR10",   "MYR301 wk48 (PMID 37345876)", "virologic response, 10 mg (%)", 76, e10$vr, 10, "HELD-OUT")
add("M301-ALT10",  "MYR301 wk48 (PMID 37345876)", "ALT normalisation, 10 mg (%)",  56, e10$alt, 10, "HELD-OUT")
add("M301-COMB10", "MYR301 wk48 (PMID 37345876)", "combined response, 10 mg (%)",  48, e10$comb, 10, "HELD-OUT")
add("M301-UND10",  "MYR301 wk48 (PMID 37345876)", "undetectable HDV RNA, 10 mg (%)", 20, e10$undet, 10, "HELD-OUT")
add("M301-CVR",    "MYR301 wk48 (PMID 37345876)", "virologic response, no treatment (%)", 4, e_ctrl$vr, 5, "HELD-OUT")
add("M301-CALT",   "MYR301 wk48 (PMID 37345876)", "ALT normalisation, no treatment (%)", 12, e_ctrl$alt, 8, "HELD-OUT")
add("M301-CCOMB",  "MYR301 wk48 (PMID 37345876)", "combined response, no treatment (%)", 2, e_ctrl$comb, 4, "HELD-OUT")
add("M301-HBS",    "MYR301 wk48 (PMID 37345876)", "HBsAg fall >=1 log10 on bulevirtide (%)", 0, e2$hbsag_1log, 2, "HELD-OUT")
add("M301-96",     "MYR301 wk96 (Lampertico 2025)", "combined response, 2 mg, wk96 (%)", 55, e2_96$comb, 12, "HELD-OUT")

## off-treatment durability, 24 weeks after a 48- or 96-week course
e_ifn48 <- ends(arms$ifn48, 504); e_ifn96 <- ends(arms$ifn96, 840)
e_b10ifn <- ends(arms$b10ifn, 504); e_b2ifn <- ends(arms$b2ifn, 504)
e_lam <- ends(arms$lam, 504)
add("HIDIT1", "HIDIT-1 (PMID 21268724)", "HDV RNA undetectable 24 wk post peg-IFN 48 wk (%)", 27, e_ifn48$undet, 12, "HELD-OUT")
add("HIDIT2", "HIDIT-2 (PMID 30833068)", "HDV RNA undetectable 24 wk post peg-IFN 96 wk (%)", 31, e_ifn96$undet, 12, "HELD-OUT")
add("MYR204-C", "MYR204 (PMID 38842520)", "undetectable 24 wk after BLV 10 mg + peg-IFN (%)", 45, e_b10ifn$undet, 15, "HELD-OUT")
add("LIMT1", "LIMT-1 (peg-IFN lambda)", "HDV RNA response 24 wk post-treatment (%)", 36, e_lam$undet, 15, "HELD-OUT")

## lonafarnib
e_lnf <- ends(arms$lnf, 336); e_lnfifn <- ends(arms$lnfifn, 336)
add("DLIVR-1", "D-LIVR phase 3 (conference)", "composite response wk48, LNF/RTV (%)", 10, e_lnf$comb, 8, "HELD-OUT")
add("DLIVR-2", "D-LIVR phase 3 (conference)", "composite response wk48, LNF/RTV + peg-IFN (%)", 19, e_lnfifn$comb, 10, "HELD-OUT")

## natural history
e_c5 <- ends(arms$ctrl5y, 1820); e_b5 <- ends(arms$blv5y, 1820)
add("NH-FIB", "paired-biopsy progression, chronic hepatitis D",
    "fibrosis progression untreated (Ishak/year)", 0.20,
    (tail(d2y$FIB, 1) - d2y$FIB[1]) / 2, 0.06, "HELD-OUT")
add("NH-HCC", "non-cirrhotic chronic hepatitis D (PMID 32151618)",
    "HCC incidence untreated, 5 years (%)", 3.75, e_c5$hcc, 2.5, "HELD-OUT")

## structural predictions (no published number to score against)
w1 <- as.data.frame(mrgsim(update(mod, end = 7, delta = 1), events = blv(2, 0, 7), Req = "VD"))
slope_blv <- (log10(tail(w1$VD, 1)) - log10(w1$VD[1])) / 7
w2 <- as.data.frame(mrgsim(update(mod, end = 7, delta = 1), events = ifn(180, 0, 7), Req = "VD"))
slope_ifn <- (log10(tail(w2$VD, 1)) - log10(w2$VD[1])) / 7
w3 <- as.data.frame(mrgsim(update(mod, end = 336, delta = 7),
                           events = lnf(50, 100, 0, 336), Req = "RG,VD"))
add("SHAPE-BLV", "Bulevirtide has no first phase (class signature)",
    "week-1 slope on 2 mg (log10/day)", NA, slope_blv, 0, "INFO")
add("SHAPE-IFN", "Interferon blocks production -> first phase",
    "week-1 slope on peg-IFN (log10/day)", NA, slope_ifn, 0, "INFO")
add("LNF-PARADOX", "Assembly block traps genomes intracellularly",
    "intracellular HDV RNA fold at wk48 on LNF/RTV", NA, tail(w3$RG, 1) / 3000, 0, "INFO")

anc <- do.call(rbind, A)
print(anc[, c("id", "endpoint", "observed", "model", "verdict", "kind")], row.names = FALSE)
write.csv(anc, "hdv_validation_anchors.csv", row.names = FALSE)

scored <- anc[anc$kind != "INFO", ]
cat(sprintf("\n   steady state: %s\n", ifelse(ss_ok, "PASS", "FAIL")))
cat(sprintf("   anchors hit : %d / %d  (calibration %d/%d, held-out %d/%d)\n",
            sum(scored$verdict == "HIT"), nrow(scored),
            sum(scored$verdict == "HIT" & scored$kind == "CALIBRATION"),
            sum(scored$kind == "CALIBRATION"),
            sum(scored$verdict == "HIT" & scored$kind == "HELD-OUT"),
            sum(scored$kind == "HELD-OUT")))
cat("   misses: ", paste(scored$id[scored$verdict == "MISS"], collapse = ", "), "\n")
cat("\n   wrote hdv_validation_anchors.csv\n")
