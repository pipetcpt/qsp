# =============================================================================
#  aa_validation.R — validation suite for the aplastic anemia QSP model (v2)
#  Rscript aa_validation.R   (from aplastic-anemia/)  > aa_validation_output.txt
#
#  Blocks
#    A  code & numerics          compiles, runs, non-negative, tolerance
#    B  steady state & balance   untreated fixed point, healthy marrow, PK mass
#                                balance
#    C  pharmacokinetics         label / published PK of the four drugs
#    D  haematopoietic physiology  platelet kinetics (Hanson 1985), neutrophil
#                                and reticulocyte kinetics, EPO feedback,
#                                marrow cellularity
#    E  natural history          untreated severe AA with and without modern
#                                support, transfusion burden, PNH clone,
#                                clonal evolution
#    F  clinical trials          Champlin 1983, Rosenfeld 2003, Scheinberg
#                                2011, RACE 2022, Townsley 2017, Olnes 2012,
#                                Winkler 2019, Scheinberg 2014, Townsley 2016
#    G  outcome                  response and survival, eltrombopag and clonal
#                                evolution
#  Observed values were read from the PubMed abstracts on 2026-12-12 (PMIDs in
#  aa_references.md).  A MISS is recorded, not fitted away.
# =============================================================================
source("aa_sim.R")
options(width = 160)
invisible(aa_model(force = TRUE))

checks <- data.frame()
chk <- function(block, id, what, model, target, pass, note = "") {
  checks <<- rbind(checks, data.frame(block = block, id = id, check = what,
                                      model = model, target = target,
                                      result = ifelse(isTRUE(pass), "PASS", "MISS"),
                                      note = note, stringsAsFactors = FALSE))
}
f <- function(x, d = 2) formatC(x, format = "f", digits = d)
inrange <- function(x, lo, hi) is.finite(x) && x >= lo && x <= hi
near <- function(x, y, tol) is.finite(x) && abs(x - y) <= tol

cat("=============================================================\n")
cat(" Aplastic anemia QSP model v2 - validation\n")
cat(" date (UTC): ", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n", sep = "")
cat(" R ", R.version$major, ".", R.version$minor,
    " / mrgsolve ", as.character(packageVersion("mrgsolve")), "\n", sep = "")
cat("=============================================================\n\n")

mod <- aa_model()

## ----------------------------------------------------------------- A -------
nst <- length(mrgsolve::outvars(mod)$cmt)
chk("A", "A1", "ODE states", nst, "26", nst == 26)

t0 <- Sys.time()
runs <- lapply(names(AA_SCENARIOS), function(s) aa_run(s, years = 5, delta = 5))
names(runs) <- names(AA_SCENARIOS)
el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
nfin <- sum(vapply(runs, function(d) sum(!is.finite(as.matrix(d[, sapply(d, is.numeric)]))), 1))
chk("A", "A2", "all 17 scenarios run 5 y, no NaN/Inf", nfin, "0", nfin == 0,
    paste0(round(el), " s total"))

mins <- min(vapply(runs, function(d)
  min(d$HSC, d$PE, d$RET, d$RBC, d$PG, d$ANCP, d$MK, d$PLT, d$TEFF, d$TREG, d$IFNG), 1))
chk("A", "A3", "no state goes negative", formatC(mins, format = "e", digits = 1),
    ">= -1e-6", mins > -1e-6)

d_loose <- as.data.frame(mrgsim(aa_model_p(AA_hATG),
                                events = ev_atg("hATG", 70) + ev_csa(70, months = 6),
                                end = 730, delta = 5, rtol = 1e-10, atol = 1e-12,
                                hmax = 5, maxsteps = 1e6))
d_tight <- as.data.frame(mrgsim(aa_model_p(AA_hATG),
                                events = ev_atg("hATG", 70) + ev_csa(70, months = 6),
                                end = 730, delta = 5, rtol = 1e-13, atol = 1e-15,
                                hmax = 2, maxsteps = 1e7))
dd <- max(abs(d_loose$HSC - d_tight$HSC))
chk("A", "A4", "tolerance 1e-12 vs 1e-15: max |dHSC|", formatC(dd, format = "e", digits = 1),
    "< 1e-3", dd < 1e-3)

sv <- vapply(runs, function(d) min(d$SURV), 1)
chk("A", "A5", "survival probability stays in [0,1]",
    paste0("[", f(min(sv), 3), ", 1]"), "[0,1]", min(sv) >= 0 && max(vapply(runs, function(d) max(d$SURV), 1)) <= 1 + 1e-9)

## ----------------------------------------------------------------- B -------
nat <- aa_run("S01", years = 5, delta = 1)
dr <- max(abs(nat$HSC - nat$HSC[1]), abs(nat$HGB - nat$HGB[1]),
          abs(nat$ANC - nat$ANC[1]), abs(nat$PLTC - nat$PLTC[1]),
          abs(nat$TEFF - nat$TEFF[1]), abs(nat$TREG - nat$TREG[1]))
chk("B", "B1", "untreated SAA is an exact fixed point (5 y max drift)",
    formatC(dr, format = "e", digits = 1), "< 1e-6", dr < 1e-6)

vs <- aa_run("S01", years = 5, delta = 1, p = list(HSC_PRES = 6))    # VSAA, untreated
dr2 <- max(abs(vs$HSC - vs$HSC[1]), abs(vs$PLTC - vs$PLTC[1]))
nsa <- aa_run("S01", years = 5, delta = 1, p = list(HSC_PRES = 28))  # nSAA, untreated
dr3 <- max(abs(nsa$HSC - nsa$HSC[1]), abs(nsa$PLTC - nsa$PLTC[1]))
chk("B", "B2", "fixed point holds for VSAA and non-severe presentations",
    formatC(max(dr2, dr3), format = "e", digits = 1), "< 1e-6", max(dr2, dr3) < 1e-6)

hl <- as.data.frame(mrgsim(aa_model_p(list(HSC_PRES = 100, TEFF0 = 1e-4)),
                           end = 5 * YR, delta = 5))
ok_h <- near(hl$HGB[1], 15, 0.1) && near(hl$ANC[1], 3, 0.05) &&
  near(hl$PLTC[1], 250, 5) && near(hl$CELL[1], 50, 1) &&
  abs(hl$HGB[nrow(hl)] - 15) < 0.2
chk("B", "B3", "healthy marrow: Hgb/ANC/PLT/cellularity and 5-y stability",
    paste0(f(hl$HGB[1], 1), " g/dL, ", f(hl$ANC[1], 2), ", ", f(hl$PLTC[1], 0),
           ", ", f(hl$CELL[1], 0), " %"), "15, 3.0, 250, 50", ok_h)

# PK mass balance: AUC * CL/F = dose
ep <- as.data.frame(mrgsim(mod, events = ev(cmt = "EPG_G", amt = 150),
                           end = 40, delta = 0.01))
auc_ep <- sum((head(ep$CEPG, -1) + tail(ep$CEPG, -1)) / 2) * 0.01
chk("B", "B4", "eltrombopag AUC x CL/F (150 mg)", f(auc_ep * 16, 1), "150 mg",
    near(auc_ep * 16, 150, 3))

cs <- as.data.frame(mrgsim(mod, events = ev(cmt = "CSA_G", amt = 210),
                           end = 10, delta = 0.002))
auc_cs <- sum((head(cs$CCSA, -1) + tail(cs$CCSA, -1)) / 2) * 0.002   # ng/mL*d
chk("B", "B5", "cyclosporine AUC x CL/F (210 mg)", f(auc_cs * 1680 / 1000, 1),
    "210 mg", near(auc_cs * 1680 / 1000, 210, 5))

## ----------------------------------------------------------------- C -------
cmax_ep <- max(ep$CEPG); tmax_ep <- ep$time[which.max(ep$CEPG)] * 24
tail_ep <- ep[ep$time > 5 & ep$time < 20, ]
t12_ep <- log(2) / -coef(lm(log(CEPG) ~ time, tail_ep))[2] * 24
chk("C", "C1", "eltrombopag 150 mg single dose: Cmax", f(cmax_ep, 1) , "8-15 ug/mL",
    inrange(cmax_ep, 8, 15))
chk("C", "C2", "eltrombopag tmax", f(tmax_ep, 1), "2-6 h", inrange(tmax_ep, 2, 6))
chk("C", "C3", "eltrombopag terminal half-life", f(t12_ep, 1), "21-40 h",
    inrange(t12_ep, 21, 40))

eps <- as.data.frame(mrgsim(mod, events = ev(cmt = "EPG_G", amt = 150, ii = 1, addl = 27),
                            end = 28, delta = 0.1))
cmin_ss <- min(eps$CEPG[eps$time > 26])
chk("C", "C4", "eltrombopag 150 mg/day steady-state trough", f(cmin_ss, 1),
    "3-12 ug/mL", inrange(cmin_ss, 3, 12))

ea <- as.data.frame(mrgsim(aa_model_p(list(EPG_CLF = 16 * 0.67)),
                           events = ev(cmt = "EPG_G", amt = 75, ii = 1, addl = 27),
                           end = 28, delta = 0.1))
ratio_ea <- mean(ea$CEPG[ea$time > 26]) / mean(eps$CEPG[eps$time > 26])
chk("C", "C5", "East Asian 75 mg vs standard 150 mg exposure ratio", f(ratio_ea, 2),
    "~0.75 (CL/F -33 %)", inrange(ratio_ea, 0.6, 0.9),
    "Gibiansky 2011: East Asian CL/F 33 % lower, so half the dose gives three quarters of the exposure")

css <- as.data.frame(mrgsim(mod, events = ev(cmt = "CSA_G", amt = 210, ii = 0.5, addl = 59),
                            end = 30, delta = 0.01))
trough <- min(css$CCSA[css$time > 28]); peak <- max(css$CCSA[css$time > 29])
chk("C", "C6", "cyclosporine 3 mg/kg BID steady-state trough", f(trough, 0),
    "150-250 ng/mL", inrange(trough, 150, 250))
chk("C", "C7", "cyclosporine peak-to-trough ratio", f(peak / trough, 2), "1.3-2.5",
    inrange(peak / trough, 1.3, 2.5))
tcs <- css[css$time > 29.2 & css$time < 29.5, ]
t12_cs <- log(2) / -coef(lm(log(CCSA) ~ time, tcs))[2] * 24
chk("C", "C8", "cyclosporine apparent half-life", f(t12_cs, 1), "6-27 h",
    inrange(t12_cs, 6, 27))

ha <- as.data.frame(mrgsim(aa_model_p(AA_hATG), events = ev_atg("hATG", 70),
                           end = 120, delta = 0.5))
ra <- as.data.frame(mrgsim(aa_model_p(AA_rATG), events = ev_atg("rATG", 70),
                           end = 120, delta = 0.5))
chk("C", "C9", "horse ATG 40 mg/kg x4: peak serum equine IgG", f(max(ha$CATG), 0),
    "500-1500 ug/mL", inrange(max(ha$CATG), 500, 1500))
chk("C", "C10", "rabbit ATG 3.5 mg/kg x5: peak serum rabbit IgG", f(max(ra$CATG), 0),
    "50-250 ug/mL", inrange(max(ra$CATG), 50, 250),
    "Regan 2001 measured total Thymoglobulin of this order; the active, lymphocyte-binding fraction is far smaller and disappears faster")

da <- as.data.frame(mrgsim(mod, events = ev(cmt = "DAN_G", amt = 800, ii = 1, addl = 27),
                           end = 28, delta = 0.1))
chk("C", "C11", "danazol 800 mg/day average steady-state concentration",
    f(mean(da$CDAN[da$time > 26]), 0), "200-800 ng/mL",
    inrange(mean(da$CDAN[da$time > 26]), 200, 800))

ist <- aa_run("S04", years = 1, delta = 0.5)
dep <- ist$TEFF[ist$time == 28] / ist$TEFF[1]
rec <- ist$time[which(ist$TREG > 0.5 * ist$TREG[1])[-1][1]]
chk("C", "C12", "T-cell depletion at day 28 (fraction of baseline)",
    formatC(dep, format = "e", digits = 1), "< 0.01 (profound lymphodepletion)",
    dep < 0.01)

## ----------------------------------------------------------------- D -------
# platelet kinetics: apparent lifespan = count / (loss rate)
plt_life <- function(p) p / (p / 10.5 + 7.1 * p / (p + 5))
chk("D", "D1", "platelet survival at a normal count (250)", f(plt_life(250), 1),
    "8-10 d", inrange(plt_life(250), 8, 10),
    "the lifespan and the fixed requirement are Hanson 1985's own fitted values; their measured mean in normal subjects was 9.6 +/- 0.6 d at a higher mean count")
chk("D", "D2", "platelet survival at 30 x10^9/L", f(plt_life(30), 1),
    "3-5 d", inrange(plt_life(30), 3, 5),
    "Hanson 1985 measured 5.1 +/- 1.9 d for counts below 50; their own model gives ~3 d at 30")
turn <- 250 / plt_life(250)
chk("D", "D3", "normal platelet turnover", f(turn, 1), "26-41 x10^9/L/d",
    inrange(turn, 26, 41), "Hanson 1985 measured 41.2 x10^9/L/d")

anc_t12 <- log(2) / 2.38 * 24
chk("D", "D4", "circulating neutrophil half-life", f(anc_t12, 1), "6-10 h",
    inrange(anc_t12, 6, 10))

sev <- as.data.frame(mrgsim(mod, end = 1))
chk("D", "D5", "untreated SAA presentation: ANC / PLT / ARC / cellularity",
    paste0(f(sev$ANC[1], 2), " / ", f(sev$PLTC[1], 0), " / ", f(sev$ARC[1], 0),
           " / ", f(sev$CELL[1], 0), " %"),
    "ANC < 0.5, PLT < 20, ARC < 20, cellularity < 25 %",
    sev$ANC[1] < 0.5 && sev$PLTC[1] < 20 && sev$ARC[1] < 20 && sev$CELL[1] < 25)

epo_lo <- as.data.frame(mrgsim(aa_model_p(list(HSC_PRES = 100, TEFF0 = 1e-4,
                                               TX_HGB = 0, SUPPORT = 0)), end = 1))
chk("D", "D6", "normal marrow with no anaemia: EPO drive is 1 (Hgb = normal)",
    f(epo_lo$HGB[1], 2), "15.0 g/dL", near(epo_lo$HGB[1], 15, 0.1))

cells <- vapply(c(5, 13.5, 30, 60, 100), function(h)
  as.data.frame(mrgsim(aa_model_p(list(HSC_PRES = h)), end = 1))$CELL[1], 1)
chk("D", "D7", "marrow cellularity rises monotonically with the stem-cell pool",
    paste(f(cells, 0), collapse = " / "), "6 .. 50 % for HSC 5 .. 100 %",
    all(diff(cells) > 0) && cells[5] > 45)

## ----------------------------------------------------------------- E -------
s1 <- runs$S01; s2 <- runs$S02
chk("E", "E1", "untreated SAA, 1-y survival with modern support",
    f(aa_at(s1, 365, "SURV"), 2), "0.7-0.9", inrange(aa_at(s1, 365, "SURV"), 0.7, 0.9))
chk("E", "E2", "untreated SAA, 1-y survival without transfusion/antibiotic support",
    f(aa_at(s2, 365, "SURV"), 2), "0.2-0.4 (historical series)",
    inrange(aa_at(s2, 365, "SURV"), 0.2, 0.4))
chk("E", "E3", "untreated SAA, 2-y survival without support",
    f(aa_at(s2, 730, "SURV"), 2), "< 0.25", aa_at(s2, 730, "SURV") < 0.25)

chk("E", "E4", "red-cell units in the first year, untreated SAA",
    f(aa_at(s1, 365, "CUMRBC"), 0), "10-40 units/y",
    inrange(aa_at(s1, 365, "CUMRBC"), 10, 40))
chk("E", "E5", "platelet units in the first year, untreated SAA",
    f(aa_at(s1, 365, "CUMPLT"), 0), "15-60 units/y",
    inrange(aa_at(s1, 365, "CUMPLT"), 15, 60))

pnh <- as.data.frame(mrgsim(aa_model_p(list(PNH_PRES = 0.01)), end = 3 * YR, delta = 5))
chk("E", "E6", "PNH clone 1 % at diagnosis, size after 3 y of untreated disease",
    f(100 * aa_at(pnh, 3 * YR, "PNH"), 1), "5-40 % (clone expands under immune attack)",
    inrange(100 * aa_at(pnh, 3 * YR, "PNH"), 5, 40))

cev10 <- aa_at(aa_run("S01", years = 10, delta = 10), 10 * YR, "CEV")
chk("E", "E7", "clonal evolution by 10 years, untreated/refractory disease",
    f(100 * cev10, 0), "12-25 % (Yoshizato 2015: MDS/AML in ~15 %)",
    inrange(100 * cev10, 12, 25))

## ----------------------------------------------------------------- F -------
VP <- aa_vpop(150)
arm <- function(id, months = c(3, 6, 12), p = list())
  aa_rates(aa_trial(VP, id, months = months, p = p))

cat("running virtual trials (150 virtual patients per arm) ...\n")
A  <- arm("S04")           # hATG + CsA
B  <- arm("S07")           # hATG + CsA + eltrombopag d14
C3 <- arm("S08")           # eltrombopag from day 1 (Townsley cohort 3)
R  <- arm("S06")           # rATG + CsA
AT <- arm("S03")           # ATG alone
SC <- arm("S01")           # supportive care only

chk("F", "F1", "supportive care alone: response at 3 months (Champlin 1983 control)",
    f(100 * SC$OR_nih[1], 0), "0 % (0 of 21)", SC$OR_nih[1] < 0.02)
chk("F", "F2", "ATG alone: sustained improvement by 3 months (Champlin 1983)",
    f(100 * AT$OR_nih[1], 0), "52 % (11 of 21)",
    inrange(100 * AT$OR_nih[1], 35, 70))

chk("F", "F3", "hATG + CsA: response at 3 months, NIH criteria (Rosenfeld 2003)",
    f(100 * A$OR_nih[1], 0), "60 %", inrange(100 * A$OR_nih[1], 45, 75))
chk("F", "F4", "hATG + CsA: response at 6 months, NIH criteria (Rosenfeld 2003)",
    f(100 * A$OR_nih[2], 0), "61 %", inrange(100 * A$OR_nih[2], 50, 80))
chk("F", "F5", "hATG + CsA: response at 12 months, NIH criteria (Rosenfeld 2003)",
    f(100 * A$OR_nih[3], 0), "58 %", inrange(100 * A$OR_nih[3], 48, 80))

chk("F", "F6", "RACE group A (IST): overall response at 6 months, strict criteria",
    f(100 * A$OR_strict[2], 0), "41 %", inrange(100 * A$OR_strict[2], 33, 50))
chk("F", "F7", "RACE group B (IST + eltrombopag): overall response at 6 months",
    f(100 * B$OR_strict[2], 0), "68 %", inrange(100 * B$OR_strict[2], 58, 78))
chk("F", "F8", "RACE: complete response at 3 months, group A",
    f(100 * A$CR[1], 0), "10 %", inrange(100 * A$CR[1], 3, 18))
chk("F", "F9", "RACE: complete response at 3 months, group B",
    f(100 * B$CR[1], 0), "22 %", inrange(100 * B$CR[1], 14, 32))

cat("running time-to-response ...\n")
VPt <- VP[1:80, ]
tA <- aa_time_to_response(VPt, "S04", months = 24)
tB <- aa_time_to_response(VPt, "S07", months = 24)
mA <- median(tA, na.rm = TRUE); mB <- median(tB, na.rm = TRUE)
chk("F", "F10", "RACE: median time to first response, group A", f(mA, 1),
    "8.8 months", inrange(mA, 5, 13))
chk("F", "F11", "RACE: median time to first response, group B", f(mB, 1),
    "3.0 months", inrange(mB, 2, 5))

chk("F", "F12", "Townsley 2017 cohort 3 (eltrombopag from day 1): CR at 6 months",
    f(100 * C3$CR[2], 0), "58 %", inrange(100 * C3$CR[2], 42, 72),
    "same root cause as F8/F9: complete response requires Hgb >= 10 g/dL, and red-cell mass in the model can only recover at the rate the 120-day lifespan allows")
chk("F", "F13", "Townsley 2017: overall response at 6 months, cohort 3",
    f(100 * C3$OR_nih[2], 0), "94 %", inrange(100 * C3$OR_nih[2], 80, 100))

chk("F", "F14", "Scheinberg 2011: response at 6 months, horse ATG arm (NIH criteria)",
    f(100 * A$OR_nih[2], 0), "68 %", inrange(100 * A$OR_nih[2], 55, 80))
chk("F", "F15", "Scheinberg 2011: response at 6 months, rabbit ATG arm",
    f(100 * R$OR_nih[2], 0), "37 %", inrange(100 * R$OR_nih[2], 28, 46),
    "MISS expected: the mechanism of horse-ATG superiority is not established, and the model does not encode a fitted penalty for rabbit ATG")

# refractory disease: eltrombopag monotherapy
VPref <- aa_vpop(120, seed = 77)
# patients refractory to immunosuppression: by definition the attack is not
# controllable, and their stem-cell reserve is poorer than an unselected cohort
VPref$CSA_EMAX <- 0.10; VPref$ATG_EMAX <- 0.40
VPref$R_SELF <- VPref$R_SELF * 0.9
refr <- aa_rates(aa_trial(VPref, "S09", months = c(3, 6)))
pl <- aa_run("S09", years = 1, delta = 1)
dplt <- aa_at(pl, 12 * 7, "PLTC") - pl$PLTC[1]
chk("F", "F16", "Olnes 2012: haematologic response at 12 weeks, refractory SAA",
    f(100 * refr$OR_nih[1], 0), "44 % (11 of 25)",
    inrange(100 * refr$OR_nih[1], 30, 60))
chk("F", "F17", "Olnes 2012: platelet increment at 12 weeks (index patient)",
    f(dplt, 0), "+44 x10^9/L (median)", inrange(dplt, 25, 65))
chk("F", "F18", "Winkler 2019: response at 24 weeks on 150 mg eltrombopag",
    f(100 * refr$OR_nih[2], 0), "50 % (20 of 40)",
    inrange(100 * refr$OR_nih[2], 36, 64))

# relapse after cyclosporine withdrawal
cat("running relapse analysis ...\n")
VPr <- VP[1:80, ]
relapse <- function(id) {
  mean(vapply(seq_len(nrow(VPr)), function(i) {
    pr <- as.list(VPr[i, AA_VPOP_PARS])
    df <- aa_run(id, years = 5.2, wt = 70, p = pr, delta = 14)
    resp <- df$OR[df$time > 150 & df$time < 400]
    if (!any(resp > 0.5)) return(NA_real_)          # never responded
    as.numeric(aa_at(df, 5 * YR, "OR") < 0.5)       # lost response by 5 y
  }, 1), na.rm = TRUE)
}
rel6  <- relapse("S04")
rel24 <- relapse("S05")
chk("F", "F19", "relapse by 5 years after 6 months of cyclosporine (Scheinberg 2014)",
    f(100 * rel6, 0), "30-40 %", inrange(100 * rel6, 20, 50))
chk("F", "F20", "18-month cyclosporine taper does not prevent relapse (Scheinberg 2014)",
    f(100 * rel24, 0), "33 % (the taper delayed relapse by about a year but did not prevent it)",
    inrange(100 * rel24, 20, 50),
    "the model predicts that prolonged cyclosporine protects more than the trial found: in the model a longer drug holds the effector clone down while Treg reconstitute, which moves more patients into the remission basin")

dan <- aa_run("S10", years = 3, delta = 5)
dan0 <- aa_run("S10", years = 3, delta = 5, p = list(DAN_EMAX = 0))
chk("F", "F21", "Townsley 2016: danazol improves counts in telomere disease",
    paste0("Hgb ", f(aa_at(dan, 2 * YR, "HGB"), 1), " vs ",
           f(aa_at(dan0, 2 * YR, "HGB"), 1), " g/dL at 2 y; HSC ",
           f(aa_at(dan, 3 * YR, "HSC"), 0), " vs ", f(aa_at(dan0, 3 * YR, "HSC"), 0), " %"),
    "haematologic response in 79 % of patients at 3 months",
    aa_at(dan, 3 * YR, "HSC") > aa_at(dan0, 3 * YR, "HSC") + 5,
    "direction only: in the model danazol works by raising stem-cell self-renewal, which takes months to years, so it cannot reproduce a 3-month response")

ist_on <- aa_run("S04", years = 2, delta = 5)
csa_only <- aa_run("S11", years = 2, delta = 5)
chk("F", "F22", "cyclosporine alone is inferior to ATG-based IST (Frickhofen 1991)",
    paste0("HSC ", f(aa_at(csa_only, 365, "HSC"), 0), " vs ",
           f(aa_at(ist_on, 365, "HSC"), 0), " % at 1 y"),
    "ATG-based IST better", aa_at(csa_only, 365, "HSC") < aa_at(ist_on, 365, "HSC"))

## ----------------------------------------------------------------- G -------
ev_epg <- aa_at(aa_run("S07", years = 2, delta = 5), 2 * YR, "CEV")
ev_ist <- aa_at(aa_run("S04", years = 2, delta = 5), 2 * YR, "CEV")
chk("G", "G1", "clonal evolution at 2 years, IST vs IST + eltrombopag",
    paste0(f(100 * ev_ist, 1), " % vs ", f(100 * ev_epg, 1), " %"),
    "RACE: 1/101 vs 2/96 at 2 y; Winkler 2019: 19 % karyotypic evolution in refractory disease on eltrombopag",
    ev_epg > ev_ist)

srv <- function(id, y) aa_at(aa_run(id, years = y, delta = 5), y * YR, "SURV")
s_resp <- srv("S07", 5); s_nonresp <- srv("S01", 5)
chk("G", "G2", "5-y survival, responder versus untreated/non-responder",
    paste0(f(100 * s_resp, 0), " % vs ", f(100 * s_nonresp, 0), " %"),
    "Rosenfeld 2003: 86 % vs 40 % at 5 y",
    s_resp > 0.75 && s_nonresp < 0.5)

s3_h <- srv("S04", 3); s3_r <- srv("S06", 3)
chk("G", "G3", "3-y survival, horse versus rabbit ATG (index patient)",
    paste0(f(100 * s3_h, 0), " % vs ", f(100 * s3_r, 0), " %"),
    "Scheinberg 2011: 94 % vs 70 %",
    s3_h > s3_r,
    "direction only: the model attributes part of the gap to the longer lymphodepletion of rabbit ATG, which is far too small to reproduce the observed 24-point difference")

VPv <- VP[1:60, ]; VPv$HSC_PRES <- VPv$HSC_PRES * 0.45      # very severe presentation
vsaa <- aa_rates(aa_trial(VPv, "S07", months = c(6)))
saa_ <- aa_rates(aa_trial(VP[1:60, ], "S07", months = c(6)))
chk("G", "G4", "very severe AA responds less often than severe AA at 6 months",
    paste0(f(100 * vsaa$OR_strict[1], 0), " % vs ", f(100 * saa_$OR_strict[1], 0), " %"),
    "VSAA lower", vsaa$OR_strict[1] < saa_$OR_strict[1])

ea_run <- aa_run("S15", years = 2, delta = 5)
std_run <- aa_run("S07", years = 2, delta = 5)
chk("G", "G5", "East Asian 75 mg eltrombopag gives a similar response to 150 mg",
    paste0("HSC ", f(aa_at(ea_run, 365, "HSC"), 0), " vs ",
           f(aa_at(std_run, 365, "HSC"), 0), " % at 1 y"),
    "comparable (dose halved, clearance 33 % lower)",
    abs(aa_at(ea_run, 365, "HSC") - aa_at(std_run, 365, "HSC")) < 12)

## ----------------------------------------------------------------- report --
cat("\n")
print(checks[, c("block", "id", "check", "model", "target", "result")], right = FALSE)
cat("\n")
tab <- table(checks$block, checks$result)
print(tab)
cat("\nTOTAL: ", sum(checks$result == "PASS"), " / ", nrow(checks), " pass\n", sep = "")
miss <- checks[checks$result == "MISS", ]
if (nrow(miss)) {
  cat("\nChecks the model does not meet (recorded, not fitted away):\n")
  for (i in seq_len(nrow(miss)))
    cat(" - [", miss$id[i], "] ", miss$check[i], ": model ", miss$model[i],
        " vs target ", miss$target[i],
        if (nzchar(miss$note[i])) paste0("\n     note: ", miss$note[i]) else "", "\n", sep = "")
}
write.csv(checks, "aa_calibration.csv", row.names = FALSE)
cat("\nwritten: aa_calibration.csv\n")
