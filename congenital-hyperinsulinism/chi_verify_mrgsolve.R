## =====================================================================
##  CHI QSP model -- verification run against the PUBLISHED mrgsolve model
##  ---------------------------------------------------------------------
##  Writes chi_verification_output.txt.  Until 2026-12-16 the committed
##  verification output came only from the pure-Python RK4 reference
##  (chi_verify_run.py), so three defects that existed ONLY in the R model
##  -- a missing $MAIN, a c()-merge that discarded every parameter
##  override, and an unequilibrated acute-challenge scenario -- were never
##  seen.  This script runs the real model file.
##
##  Usage:  Rscript chi_verify_mrgsolve.R
## =====================================================================
suppressMessages({library(mrgsolve); library(dplyr)})
code <- readLines("chi_mrgsolve_model.R")
cut  <- grep("^##  SCENARIO 1", code)
eval(parse(text = paste(code[seq_len(cut[1] - 3)], collapse = "\n")))

OUT <- character()
P <- function(...) { s <- sprintf(...); cat(s, "\n"); OUT <<- c(OUT, s) }
tl <- function(d, t = 36) filter(d, time > t)

P("%s", strrep("=", 100))
P("CHI QSP MODEL -- VERIFICATION RUN (mrgsolve / lsoda, the published model file)")
P("generated %s by chi_verify_mrgsolve.R", format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"))
P("%s", strrep("=", 100))

P("\n[1] NORMAL NEONATE, q3h enteral feeds (845 mg/kg systemic per feed)")
r <- run_chi("normal", end = 120); rr <- tl(r, 96)
P("    fed steady cycle: glucose %.1f-%.1f  insulin %.1f-%.1f  glycogen %.0f  ammonia %.1f",
  min(rr$GLU), max(rr$GLU), min(rr$INS), max(rr$INS), mean(rr$GLY), mean(rr$NH3))
f <- mod %>% param(geno$normal) %>% mrgsim(end = 24, delta = 0.1) %>% as_tibble()
for (h in c(4, 8, 12, 18)) { x <- f[which.min(abs(f$time - h)), ]
  P("    fast %2d h: G=%5.1f  INS=%5.2f  glycogen=%6.0f  BOHB=%.2f  fuel=%.3f",
    h, x$GLU, x$INS, x$GLY, x$BOHB, x$fuelrat) }

P("\n[1b] 30-DAY STATIONARITY of the fed limit cycle (day 4-6 mean vs day 28-30 mean)")
L <- mod %>% param(geno$normal) %>% ev(feeds(30)) %>% mrgsim(end = 720, delta = 0.25) %>% as_tibble()
d1 <- filter(L, time > 72, time <= 144); d2 <- filter(L, time > 648, time <= 720)
for (v in c("GLU","INS","GLY","BOHB","GCG","BMASS")) {
  a <- mean(d1[[v]]); b <- mean(d2[[v]])
  P("    %-6s %10.3f -> %10.3f   drift %+6.2f %%", v, a, b, 100*(b-a)/a) }

P("\n[2] THE DISEASE AXIS: residual beta-cell K_ATP conductance g")
P("        g   Vm(mV)   IV dextrose   total glc   insulin   BOHB   C-pep")
for (g in c(1, .8, .6, .4, .2, .1, .05, .02)) {
  d <- tl(run_chi("katp_recess_diff", end = 48, closed_loop = TRUE, extra = list(g_ab = g)))
  P("     %.2f   %6.1f   %10.2f  %10.2f  %8.1f  %5.2f  %6.2f",
    g, mean(d$Vm_ab), mean(d$GIRout), mean(d$TOTGLC), mean(d$INS), mean(d$BOHB), mean(d$CPEP)) }

P("\n[3] DIAZOXIDE vs OCTREOTIDE across g (reduction in IV dextrose requirement)")
P("        g     GIR0    +DZX 15    red%%    +OCT 30    red%%")
for (g in c(.4, .3, .2, .1, .05, .02)) {
  m <- function(rx) mean(tl(run_chi("katp_recess_diff", rx = rx, end = 72,
                                    closed_loop = TRUE, extra = list(g_ab = g)), 60)$GIRout)
  b <- m(NULL); d <- m(diazoxide(15)); o <- m(octreotide(30))
  P("     %.2f  %7.2f  %9.2f  %6.1f  %9.2f  %6.1f", g, b, d, 100*(b-d)/b, o, 100*(b-o)/b) }

P("\n[4] DIAZOXIDE DOSE-TITRATION BY GENOTYPE (mean glucose mg/dL, open loop)")
P("    %-22s %7s %7s %7s %7s %7s", "genotype", "0", "2.5", "5", "10", "15")
for (gt in c("normal","katp_dominant","hnf4a","gdh_hi","gck_activating","katp_recess_diff")) {
  v <- sapply(c(0, 2.5, 5, 10, 15), function(d)
    mean(tl(run_chi(gt, rx = if (d > 0) diazoxide(d) else NULL, end = 72), 60)$GLU))
  P("    %-22s %7.1f %7.1f %7.1f %7.1f %7.1f", gt, v[1], v[2], v[3], v[4], v[5]) }

P("\n[5] CEREBRAL FUEL: plasma glucose at which brain supply = demand, vs ketones")
p <- as.list(param(mod))
for (bo in c(0, 0.2, 0.5, 1, 2, 4)) {
  fn <- function(G) p$UbrMax*G/(p$Kbr+G)*(1 + p$acbf*max(0, p$Gcbf-G)/p$Gcbf) +
        p$VketMax*bo/(p$Kket+bo) + p$VlacMax*1.3/(p$Klac+1.3) - p$CMRreq
  P("    BOHB %.2f mM -> threshold glucose %.1f mg/dL", bo, uniroot(fn, c(1, 200))$root) }

P("\n[6] GLUCAGON STIMULATION TEST (0.03 mg/kg) -- *** FAILS, see note ***")
a <- run_chi("katp_recess_diff", rx = glucagon_bolus(0.03), end = 4,
             extra = list(GIR_fix = 5.0), warmup = 48)
b <- run_chi("normal", rx = glucagon_bolus(0.03), end = 4,
             warmup = 20, warmup_loop = FALSE, warmup_fed = FALSE)
P("    CHI g=0.02 (48 h run-in): G0=%.1f peak=%.1f  rise %+.1f  glycogen %.0f",
  a$GLU[1], max(a$GLU), max(a$GLU)-a$GLU[1], a$GLY[1])
P("    normal, 20 h fast      : G0=%.1f peak=%.1f  rise %+.1f  glycogen %.0f",
  b$GLU[1], max(b$GLU), max(b$GLU)-b$GLU[1], b$GLY[1])
P("    EXPECTED CHI >> normal.  The model gives the OPPOSITE: glucagon raises")
P("    gluconeogenesis 2.2x with no substrate ceiling, so the glycogen-depleted")
P("    normal child out-rises the glycogen-loaded CHI baby.  Scenario UNVALIDATED.")

P("\n[7] AGENT PANEL, severe recessive diffuse CHI (g = 0.02), 48 h closed loop")
b0 <- mean(tl(run_chi("katp_recess_diff", end = 48, closed_loop = TRUE))$GIRout)
P("    %-34s GIR=%6.2f", "no drug", b0)
pan <- list(
  "diazoxide 15 mg/kg/d"      = list(rx = diazoxide(15)),
  "octreotide 30 ug/kg/d"     = list(rx = octreotide(30)),
  "glucagon 15 ug/kg/h IV"    = list(ex = list(GCG_inf = 15)),
  "ersodetug 9 mg/kg IV"      = list(rx = ersodetug(9)),
  "sirolimus 0.06 mg/kg/d"    = list(rx = sirolimus(0.06)),
  "nifedipine 0.5 mg/kg q8h"  = list(rx = nifedipine(0.5)),
  "exendin(9-39) 100 ug/kg/h" = list(ex = list(EX9inf = 100)),
  "octreotide + glucagon"     = list(rx = octreotide(30), ex = list(GCG_inf = 15)))
for (n in names(pan)) { q <- pan[[n]]
  d <- tl(run_chi("katp_recess_diff", rx = q$rx, end = 48, closed_loop = TRUE,
                  extra = if (is.null(q$ex)) list() else q$ex))
  P("    %-34s GIR=%6.2f  INS=%6.1f  reduction %+6.1f %%",
    n, mean(d$GIRout), mean(d$INS), 100*(b0 - mean(d$GIRout))/b0) }

P("\n[8] RESECTION EXTENT (g stays 0.02 in the remnant)")
P("     remnant      GIR     INS    mean G   interpretation")
for (bm in c(1, .5, .3, .2, .1, .05, .02)) {
  d <- tl(run_chi("katp_recess_diff", end = 48, closed_loop = TRUE, extra = list(BMASS0 = bm)))
  g <- mean(d$GLU)
  P("     %7.2f  %7.2f %7.1f  %8.1f   %s", bm, mean(d$GIRout), mean(d$INS), g,
    if (mean(d$GIRout) > 0.05) "still dextrose-dependent" else if (g < 125) "euglycaemic" else "DIABETIC") }

P("\n[9] LEUCINE LOAD 150 mg/kg PO (48 h unfed run-in)")
for (gt in c("normal","gdh_hi","katp_dominant")) {
  d <- run_chi(gt, rx = leucine(1.10), end = 6, warmup = 48, warmup_loop = FALSE)
  P("    %-14s pre=%5.1f  nadir=%5.1f  drop=%5.1f  peak insulin=%5.1f",
    gt, d$GLU[1], min(d$GLU), d$GLU[1]-min(d$GLU), max(d$INS)) }

P("\n[10] AMMONIA in GDH-HI, and its diazoxide-independence")
P("    GDH-HI %.1f   GDH-HI + diazoxide %.1f   normal %.1f  umol/L",
  mean(tl(run_chi("gdh_hi", end = 48, closed_loop = TRUE))$NH3),
  mean(tl(run_chi("gdh_hi", rx = diazoxide(15), end = 48, closed_loop = TRUE))$NH3),
  mean(tl(run_chi("normal", end = 48, closed_loop = TRUE))$NH3))

P("\n[11] FOCAL LESION: severity depends on (burden x local density)")
P("      w_ab  density  product      GIR     INS")
for (wd in list(c(.02,1), c(.05,3), c(.10,5), c(.05,10), c(.10,10), c(1,1))) {
  d <- tl(run_chi("katp_focal", end = 48, closed_loop = TRUE,
                  extra = list(w_ab = wd[1], dens_a = wd[2])))
  P("    %6.2f %8.1f %8.2f %8.2f %7.1f", wd[1], wd[2], wd[1]*wd[2], mean(d$GIRout), mean(d$INS)) }

P("\n[12] NEGATIVE-STATE / FINITENESS CHECK over the 30-day run")
neg <- sapply(setdiff(names(L), c("ID","time","Vm_ab","Vm_norm")), function(v) min(L[[v]]))
P("    states going negative (excluding membrane potentials): %s",
  if (any(neg < -1e-6)) paste(names(neg)[neg < -1e-6], collapse = " ") else "none")
P("    non-finite values: %d", sum(!is.finite(as.matrix(L))))

writeLines(OUT, "chi_verification_output.txt")
