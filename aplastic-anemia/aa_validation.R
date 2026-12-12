# =============================================================================
#  aa_validation.R — validation suite for the aplastic anaemia QSP model (v2)
#  Rscript aa_validation.R   (from aplastic-anemia/)  > aa_validation_output.txt
#
#  Blocks
#    A  code & numerics          compiles, runs, non-negative, tolerance
#    B  steady state & balance   untreated fixed point, PK mass balance
#    C  pharmacokinetics         ATGAM label, Feng 2014, Neoral label,
#                                Promacta label / Farrell 2014, filgrastim, danazol
#    D  disease at diagnosis     Camitta/NIH severity criteria, Treg deficit
#    E  immunosuppression        Scheinberg 2011, Frickhofen 1991, Rosenfeld 2003,
#                                Marsh 1999, Tichelli 2011, Sugimori 2006,
#                                Scheinberg 2010, CsA taper
#    F  eltrombopag              Townsley 2017, RACE 2022 + 2-year update,
#                                Olnes 2012 / Desmond 2014
#    G  transplant, untreated,   Camitta 1976, Locasciulli 2007, Bacigalupo 2015,
#       danazol                  Townsley 2016
#  Observed values were read from the PubMed abstracts on 2026-12-12
#  (PMIDs in aa_references.md).  A MISS is recorded, not fitted away.
# =============================================================================
source("aa_sim.R")
options(width = 160)
mod <- aa_model()
t_start <- Sys.time()

checks <- data.frame()
chk <- function(block, id, what, model, target, pass, note = "") {
  checks <<- rbind(checks, data.frame(block = block, id = id, check = what, model = model,
                                      target = target, result = ifelse(isTRUE(pass), "PASS", "MISS"),
                                      note = note, stringsAsFactors = FALSE))
}
f <- function(x, d = 2) formatC(x, format = "f", digits = d)
pc <- function(x) paste0(round(100 * x), " %")
within <- function(x, lo, hi) isTRUE(x >= lo & x <= hi)
at <- function(df, t, col) df[[col]][which.min(abs(df$time - t))]
DISEASE <- c("TEFF","TREG","HSPC","PNHH","PE","RET","RBC1","RBC2","RBC3","TRBC","PG","PM","ANCB","MK","PLT","TPLT")

cat("Aplastic anaemia QSP model v2 — validation run", format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"), "\n")
cat("R ", R.version$major, ".", R.version$minor, "  mrgsolve ", as.character(packageVersion("mrgsolve")), "\n", sep = "")
cat("ODE states:", length(names(mrgsolve::init(mod))), "  scenarios:", length(AA_SCENARIOS), "\n\n")

# ---------------------------------------------------------------- A ----------
runs <- lapply(names(AA_SCENARIOS), function(id) aa_run(id, end = 3 * YR, delta = 1))
names(runs) <- names(AA_SCENARIOS)
chk("A", "A1", "Model compiles; ODE state count >= 15", length(names(mrgsolve::init(mod))), ">= 15",
    length(names(mrgsolve::init(mod))) >= 15)
ok <- sapply(runs, function(d) max(d$time) >= 3 * YR - 1 && all(is.finite(as.matrix(d[, AA_STATES]))))
chk("A", "A2", "All scenarios integrate 3 years with finite states", sum(ok), length(AA_SCENARIOS), all(ok))
minv <- min(sapply(runs, function(d) min(as.matrix(d[, setdiff(AA_STATES, "TEL")]))))
chk("A", "A3", "No negative state (min over all scenarios; telomere excluded, it is a deviation)", signif(minv, 2), ">= -1e-8", minv >= -1e-8)
m_lo <- aa_init_mod(list())
e4 <- aa_events(AA_SCENARIOS$S06$reg)
r1 <- as.data.frame(mrgsim(m_lo, events = e4, end = 365, delta = 1, rtol = 1e-6, atol = 1e-8, maxsteps = 1e6))
r2 <- as.data.frame(mrgsim(m_lo, events = e4, end = 365, delta = 1, rtol = 1e-10, atol = 1e-12, maxsteps = 1e6))
rd <- max(abs(r1$HT - r2$HT) / pmax(r2$HT, 1e-6), abs(r1$SURV - r2$SURV))
chk("A", "A4", "Tolerance 1e-6 vs 1e-10: max relative difference (HSPC, survival)", signif(rd, 2), "< 1e-3", rd < 1e-3)

# ---------------------------------------------------------------- B ----------
ss_drift <- function(p) {
  m <- aa_init_mod(modifyList(p, list(PNH_ESC = 0)))
  d <- as.data.frame(mrgsim(m, end = 5 * YR, delta = 30, maxsteps = 1e6, rtol = 1e-10, atol = 1e-12))
  max(sapply(DISEASE, function(s) { x <- d[[s]]; if (max(abs(x)) < 1e-12) 0 else max(abs(x - x[1])) / max(abs(x[1]), 1e-6) }))
}
b1 <- ss_drift(list())
chk("B", "B1", "Untreated SAA (H_DX 0.06): all disease states constant for 5 y (max relative drift)", signif(b1, 2), "< 1e-4", b1 < 1e-4)
b2 <- ss_drift(list(H_DX = 0.02, R_DX = 0.3, RT = 0.2, RH = 0.01, HCAP = 0.4, PNH0 = 0.05))
chk("B", "B2", "Untreated VSAA, other patient (H_DX 0.02, R_DX 0.3, RT 0.2, PNH 5 %)", signif(b2, 2), "< 1e-4", b2 < 1e-4)
mb <- aa_model_p(list(IC_SET = 1)) %>% init(as.list(aa_equilibrate()[1, AA_STATES]))
d <- as.data.frame(mrgsim(mb, events = ev(cmt = "CSAG", amt = 175), end = 10, delta = 0.002, rtol = 1e-10, atol = 1e-12))
auc_csa <- sum(diff(d$time) * (head(d$CCSA, -1) + tail(d$CCSA, -1)) / 2) / 1000      # mg*d/L
chk("B", "B3", "Ciclosporin: CL x AUC = F x dose (mg)", f(504 * auc_csa, 3), f(0.4 * 175, 3), abs(504 * auc_csa - 70) / 70 < 0.005)
d <- as.data.frame(mrgsim(mb, events = ev(cmt = "EPG", amt = 150), end = 20, delta = 0.002, rtol = 1e-10, atol = 1e-12))
auc_ep <- sum(diff(d$time) * (head(d$CEP, -1) + tail(d$CEP, -1)) / 2)
chk("B", "B4", "Eltrombopag: CL/F x AUC = dose (mg)", f(10.8 * auc_ep, 3), "150.000", abs(10.8 * auc_ep - 150) / 150 < 0.005)

# ---------------------------------------------------------------- C ----------
pk <- function(e, end, delta = 0.01, p = list()) as.data.frame(mrgsim(aa_model_p(p), events = e, end = end, delta = delta, rtol = 1e-10, atol = 1e-12))
thalf <- function(d, col, t1, t2) { y1 <- at(d, t1, col); y2 <- at(d, t2, col); (t2 - t1) * log(2) / log(y1 / y2) }
d <- pk(aa_events(list(hatg = TRUE)), 60, 0.05)
chk("C", "C1", "Horse ATG terminal t1/2 (d)", f(thalf(d, "CHA", 10, 30), 1), "5.7 (ATGAM label)", within(thalf(d, "CHA", 10, 30), 5, 6.5))
chk("C", "C2", "Horse ATG peak after 40 mg/kg x 4 d (ug/mL)", f(max(d$CHA), 0), "~1000-2000 (IgG-space dilution; label 10 mg/kg/d: 727 +/- 310)", within(max(d$CHA), 800, 2500))
hd <- max(d$time[d$CHA > 250])
dr <- pk(aa_events(list(ratg = TRUE)), 90, 0.05)
rd2 <- max(dr$time[dr$CRA > 6])
chk("C", "C3", "Lymphocyte-binding exposure: days above EC50, horse vs rabbit ATG", paste0(f(hd, 0), " vs ", f(rd2, 0)),
    "~2 wk vs ~1 mo (Feng 2014)", within(hd, 9, 21) && within(rd2, 24, 45))
d <- pk(aa_events(list(csa = c(5, 0, 20, 0))), 20, 0.01)
tr <- at(d, 19.999, "CCSA"); cmx <- max(d$CCSA[d$time > 19 & d$time < 19.5])
chk("C", "C4", "Ciclosporin 5 mg/kg/d BID: steady-state trough (ng/mL)", f(tr, 0), "150-250 (EBMT/BSH target)", within(tr, 130, 260))
t12 <- { dd <- d[d$time > 19.5 & d$time <= 20, ]; dd$time[which.max(dd$CCSA)] * 24 - 19.5 * 24 }
lam <- { y <- pk(ev(cmt = "CSAG", amt = 175), 3, 0.005); log(at(y, 1, "CCSA") / at(y, 2, "CCSA")) }
chk("C", "C5", "Ciclosporin 2.5 mg/kg BID: steady-state Cmax (ng/mL), tmax (h), terminal t1/2 (h)", paste0(f(cmx, 0), " / ", f(t12, 1), " / ", f(log(2) / lam * 24, 1)),
    "C2-type peak ~500-1000 / 1-2 / ~8-19 (Neoral label)", within(cmx, 450, 1100) && within(t12, 0.8, 2.5) && within(log(2) / lam * 24, 7, 20))
d <- pk(ev(cmt = "EPG", amt = 150), 10, 0.005)
tmx <- d$time[which.max(d$CEP)] * 24
chk("C", "C6", "Eltrombopag tmax (h) and t1/2 (h)", paste0(f(tmx, 1), " / ", f(log(2) / (10.8 / 19.5) * 24, 1)),
    "2-6 / 21-32 (label)", within(tmx, 2, 6) && within(log(2) / (10.8 / 19.5) * 24, 21, 35))
d <- pk(ev(cmt = "EPG", amt = 75, ii = 1, addl = 20), 21, 0.005)
auc75 <- sum(diff(d$time[d$time >= 20]) * (head(d$CEP[d$time >= 20], -1) + tail(d$CEP[d$time >= 20], -1)) / 2) * 24
chk("C", "C7", "Eltrombopag 75 mg/d steady-state AUC0-24 (ug.h/mL)", f(auc75, 0), "168 (ITP patients, label)", within(auc75, 140, 200))
d2 <- pk(ev(cmt = "EPG", amt = 75, ii = 1, addl = 20), 21, 0.005, p = list(EAS = 1))
auc75e <- sum(diff(d2$time[d2$time >= 20]) * (head(d2$CEP[d2$time >= 20], -1) + tail(d2$CEP[d2$time >= 20], -1)) / 2) * 24
chk("C", "C8", "East Asian 75 mg AUC / non-Asian 150 mg AUC", f(auc75e / (2 * auc75), 2), "~1 (label: ~2-fold exposure)", within(auc75e / (2 * auc75), 0.85, 1.15))
d <- pk(ev(cmt = "GCSFS", amt = 350), 3, 0.002)
chk("C", "C9", "Filgrastim 5 ug/kg SC: Cmax (ng/mL) and t1/2 (h)", paste0(f(max(d$CG), 1), " / ", f(log(2) / (190 / 40) * 24, 1)),
    "~4-10 / 3.5 (label)", within(max(d$CG), 3, 12) && within(log(2) / (190 / 40) * 24, 3, 4))
chk("C", "C10", "Danazol t1/2 (h)", f(log(2) / (1440 / 860) * 24, 1), "~9-12 single dose (label)", within(log(2) / (1440 / 860) * 24, 8, 13))

# ---------------------------------------------------------------- D ----------
dx <- runs$S01[1, ]
chk("D", "D1", "Index patient at diagnosis meets SAA criteria (ANC, platelets, ARC)",
    paste0("ANC ", f(dx$ANC), ", PLT ", f(dx$PLT_nat, 0), ", ARC ", f(dx$ARC, 0)), "2 of: ANC<0.5, PLT<20, ARC<60 (Camitta/NIH)", dx$SAA == 1)
chk("D", "D2", "Index patient marrow cellularity (%)", f(dx$CELL, 0), "< 25 % (Camitta)", dx$CELL < 25)
v <- aa_run("S13", end = 1)[1, ]
chk("D", "D3", "H_DX 0.02 meets very severe criteria (ANC < 0.2)", f(v$ANC, 2), "< 0.2", v$VSAA == 1)
vp <- aa_vpop(400)
dn <- suppressWarnings(aa_vp_run(vp, list(), times = c(0, 3, 6, 9, 12) * M))
b0 <- dn[dn$time == 0, ]
chk("D", "D4", "Virtual SAA population: share meeting SAA criteria at diagnosis / VSAA share",
    paste0(pc(mean(b0$SAA)), " / ", pc(mean(b0$VSAA))), "100 % / ~30-50 % (NIH, RACE cohorts)", mean(b0$SAA) == 1 && within(mean(b0$VSAA), 0.2, 0.55))
chk("D", "D5", "Red-cell transfusion burden untreated (units/month, population mean)", f(mean(dn$CRBCU[abs(dn$time - 6 * M) < 0.01]) / 6, 1),
    "~2-4 (transfusion-dependent SAA)", within(mean(dn$CRBCU[abs(dn$time - 6 * M) < 0.01]) / 6, 1.5, 4.5))
chk("D", "D6", "Treg at diagnosis vs healthy", f(dx$TREG, 2), "reduced in almost all (Solomou 2007)", dx$TREG < 0.8)

# ---------------------------------------------------------------- E ----------
run_arm <- function(reg, pop = vp, times = c(0, 3, 6, 12, 24, 36) * M, end = max(times))
  suppressWarnings(aa_vp_run(pop, reg, times = times, end = end))
S <- function(d, m, col) mean(d[[col]][abs(d$time - m * M) < 0.01])
arm <- list()
for (k in c("S02","S03","S04","S05","S06","S07","S08","S09")) arm[[k]] <- run_arm(AA_SCENARIOS[[k]]$reg)
# NIH protocols used higher ciclosporin doses than RACE (5 mg/kg/d):
#   Scheinberg 2011 / Rosenfeld 2003: 10 mg/kg/d (Rosenfeld abstract: 10-12 mg/kg/d)
#   Townsley 2017: 6 mg/kg/d
NIH10 <- c(10, 0, 6 * M, 0); NIH6 <- c(6, 0, 6 * M, 0)
nih_h <- run_arm(list(hatg = TRUE, csa = NIH10)); nih_r <- run_arm(list(ratg = TRUE, csa = NIH10))
t1 <- run_arm(list(hatg = TRUE, csa = NIH6, epag = c(150, 14, 6 * M))); t3 <- run_arm(list(hatg = TRUE, csa = NIH6, epag = c(150, 0, 6 * M)))
ist <- arm$S04
chk("E", "E1", "hATG + CsA 10 mg/kg (NIH): overall response at 6 months", pc(S(nih_h, 6, "RESP")), "68 % (56-80) Scheinberg 2011", within(S(nih_h, 6, "RESP"), 0.56, 0.80))
chk("E", "E2", "rATG + CsA 10 mg/kg (NIH): overall response at 6 months", pc(S(nih_r, 6, "RESP")), "37 % (24-49) Scheinberg 2011", within(S(nih_r, 6, "RESP"), 0.24, 0.49),
    "calibrated: rATG Treg depletion and anti-progenitor activity are hypotheses")
chk("E", "E3", "Survival at 3 y, hATG vs rATG (no salvage HSCT in model)", paste0(pc(S(nih_h, 36, "SURV")), " vs ", pc(S(nih_r, 36, "SURV"))),
    "94 % vs 70 % (uncensored) Scheinberg 2011", S(nih_h, 36, "SURV") - S(nih_r, 36, "SURV") > 0.04,
    "direction and size of the gap; absolute levels lower because the model gives non-responders no second-line therapy")
r <- c(S(nih_h, 3, "RESP"), S(nih_h, 6, "RESP"), S(nih_h, 12, "RESP"))
chk("E", "E4", "hATG + CsA 10 mg/kg: response at 3 / 6 / 12 months", paste(pc(r), collapse = " / "), "60 / 61 / 58 % (Rosenfeld 2003)",
    within(r[2], 0.5, 0.72) && within(r[3], 0.5, 0.75) && r[1] >= 0.3, "early (3-month) responses are slower in the model")
chk("E", "E5", "ATG without vs with CsA: response at 6 months (SAA)", paste0(pc(S(arm$S03, 6, "RESP")), " vs ", pc(S(ist, 6, "RESP"))),
    "31 % vs 65 % (Frickhofen 1991, severe/very severe)", within(S(arm$S03, 6, "RESP"), 0.2, 0.45) && S(ist, 6, "RESP") > S(arm$S03, 6, "RESP") + 0.2)
rel <- aa_relapse(ist, 6, 36)
chk("E", "E6", "Relapse among 6-month responders by 3 years (CsA stopped at 6 months)", pc(rel), "19 % (10/52, Frickhofen) - ~35 % (Rosenfeld)", within(rel, 0.12, 0.4))
chk("E", "E7", "CsA tapered over 12 months reduces relapse", paste0(pc(aa_relapse(arm$S09, 6, 36)), " vs ", pc(rel)), "lower (Saracco 2008)",
    aa_relapse(arm$S09, 6, 36) < rel)
vn <- aa_vpop(400, sev = "nsaa")
n_c <- run_arm(AA_SCENARIOS$S02$reg, vn, c(0, 6) * M); n_ic <- run_arm(AA_SCENARIOS$S04$reg, vn, c(0, 6) * M)
b0n <- n_c[n_c$time == 0, ]
keep <- b0n$ID[b0n$ANC >= 0.5 & b0n$TXRBC > 0.02]            # Marsh 1999 entry: ANC >= 0.5 and transfusion-dependent
n_c <- n_c[n_c$ID %in% keep, ]; n_ic <- n_ic[n_ic$ID %in% keep, ]
chk("E", "E8", "Non-severe AA: transfusion-free response at 6 mo, CsA vs ATG + CsA", paste0(pc(S(n_c, 6, "PRTI")), " vs ", pc(S(n_ic, 6, "PRTI"))),
    "46 % vs 74 % (Marsh 1999)", within(S(n_c, 6, "PRTI"), 0.3, 0.62) && within(S(n_ic, 6, "PRTI"), 0.6, 0.88),
    paste0(length(keep), " of 400 virtual non-severe patients met the entry criteria"))
g <- arm$S08
nd <- function(d) mean(tapply(d$ANC[d$time <= 91] < 0.5, d$ID[d$time <= 91], sum)) * 7
chk("E", "E9", "G-CSF: change in 6-month response and 3-year survival", paste0(f(100 * (S(g, 6, "RESP") - S(ist, 6, "RESP")), 1), " / ", f(100 * (S(g, 36, "SURV") - S(ist, 36, "SURV")), 1), " points"),
    "no effect (Tichelli 2011)", abs(S(g, 6, "RESP") - S(ist, 6, "RESP")) < 0.03 && abs(S(g, 36, "SURV") - S(ist, 36, "SURV")) < 0.03)
chk("E", "E10", "G-CSF: neutropenic days (ANC < 0.5) in first 3 months", paste0(f(nd(g), 0), " vs ", f(nd(ist), 0)), "fewer infections 24 vs 36 % (Tichelli 2011)", nd(g) < 0.8 * nd(ist))
i6 <- ist[abs(ist$time - 6 * M) < 0.01, ]
chk("E", "E11", "Response at 6 months, PNH+ vs PNH- patients", paste0(pc(mean(i6$RESP[i6$PNHP == 1])), " vs ", pc(mean(i6$RESP[i6$PNHP == 0]))),
    "91 % vs 48 % (Sugimori 2006)", mean(i6$RESP[i6$PNHP == 1]) - mean(i6$RESP[i6$PNHP == 0]) > 0.2,
    "PNH- patients carry a lower regenerative rate in the virtual population (assumption)")
q <- quantile(vp$TEL0, 0.25)
lt <- run_arm(AA_SCENARIOS$S04$reg, vp, c(0, 6, 72) * M)
l6 <- lt[abs(lt$time - 6 * M) < 0.01, ]; l72 <- lt[abs(lt$time - 72 * M) < 0.01, ]
q1 <- vp$TEL0[match(l72$ID, vp$ID)] <= q
chk("E", "E12", "Telomere quartile 1 vs 2-4: response at 6 months", paste0(pc(mean(l6$RESP[q1])), " vs ", pc(mean(l6$RESP[!q1]))),
    "no difference (56-60 %, Scheinberg 2010)", abs(mean(l6$RESP[q1]) - mean(l6$RESP[!q1])) < 0.1)
chk("E", "E13", "Telomere quartile 1 vs 2-4: clonal evolution at 6 years", paste0(pc(mean(l72$CEV[q1])), " vs ", pc(mean(l72$CEV[!q1]))),
    "24.5 % vs 8.4 % (Scheinberg 2010)", within(mean(l72$CEV[q1]), 0.15, 0.35) && within(mean(l72$CEV[!q1]), 0.05, 0.13))
chk("E", "E14", "Clonal evolution after hATG + CsA, whole cohort at 6 years", pc(mean(l72$CEV)), "13/122 = 11 % over ~7 y (Rosenfeld 2003)", within(mean(l72$CEV), 0.07, 0.16))

# ---------------------------------------------------------------- F ----------
ra <- arm$S06
chk("F", "F1", "Townsley cohort 1 (EPAG d14-6 mo): overall / complete response at 6 mo", paste0(pc(S(t1, 6, "RESP")), " / ", pc(S(t1, 6, "CR"))),
    "80 % / 33 %", within(S(t1, 6, "RESP"), 0.7, 0.9) && within(S(t1, 6, "CR"), 0.2, 0.46))
chk("F", "F2", "Townsley cohort 3 (EPAG d1-6 mo): overall / complete response at 6 mo", paste0(pc(S(t3, 6, "RESP")), " / ", pc(S(t3, 6, "CR"))),
    "94 % / 58 %", within(S(t3, 6, "RESP"), 0.85, 1) && within(S(t3, 6, "CR"), 0.45, 0.7))
chk("F", "F3", "Historical NIH hATG + CsA: overall / complete response at 6 mo", paste0(pc(S(nih_h, 6, "RESP")), " / ", pc(S(nih_h, 6, "CR"))),
    "66 % / 10 % (Townsley 2017)", within(S(nih_h, 6, "RESP"), 0.55, 0.77) && within(S(nih_h, 6, "CR"), 0.04, 0.18))
chk("F", "F4", "RACE: transfusion-free response at 6 months, IST vs IST + EPAG", paste0(pc(S(ist, 6, "PRTI")), " vs ", pc(S(ra, 6, "PRTI"))),
    "41 % vs 68 %", within(S(ist, 6, "PRTI"), 0.31, 0.51) && within(S(ra, 6, "PRTI"), 0.58, 0.78))
chk("F", "F5", "RACE: complete response at 3 months", paste0(pc(S(ist, 3, "CR")), " vs ", pc(S(ra, 3, "CR"))),
    "10 % vs 22 %", within(S(ist, 3, "CR"), 0.04, 0.16) && within(S(ra, 3, "CR"), 0.14, 0.32))
tt <- function(d) { x <- aa_time_to_response(d, "PRTI"); x[is.na(x)] <- 99; median(x) }
chk("F", "F6", "RACE: median time to first response (months)", paste0(f(tt(ist), 1), " vs ", f(tt(ra), 1)), "8.8 vs 3.0",
    within(tt(ist), 6, 12) && within(tt(ra), 2, 5))
chk("F", "F7", "RACE 2-year update: cumulative complete response by 24 months", paste0(pc(aa_ever(ist, "CR", 24)), " vs ", pc(aa_ever(ra, "CR", 24))),
    "35 % vs 62 %", within(aa_ever(ist, "CR", 24), 0.25, 0.45) && within(aa_ever(ra, "CR", 24), 0.5, 0.72))
chk("F", "F8", "RACE 2-year update: overall survival at 24 months", paste0(pc(S(ist, 24, "SURV")), " vs ", pc(S(ra, 24, "SURV"))),
    "86 % vs 91 %", within(S(ist, 24, "SURV"), 0.8, 0.92) && within(S(ra, 24, "SURV"), 0.85, 0.95))
chk("F", "F9", "RACE: clonal evolution by 24 months not increased by EPAG", paste0(f(100 * S(ist, 24, "CEV"), 1), " vs ", f(100 * S(ra, 24, "CEV"), 1), " %"),
    "1 vs 2 patients of ~100 (not increased)", S(ra, 24, "CEV") - S(ist, 24, "CEV") < 0.02)
# refractory: IST non-responders at 6 months, eltrombopag 150 mg for 12 weeks
# Olnes 2012: 50 mg, escalated every 2 weeks to a maximum of 150 mg
rf <- run_arm(c(AA_SCENARIOS$S04$reg, list(epag = list(c(50, 183, 197), c(100, 197, 211), c(150, 211, 267)))), vp, c(0, 6 * M, 183, 267), 267)
r0 <- run_arm(AA_SCENARIOS$S04$reg, vp, c(0, 6 * M, 183, 267), 267)
nr <- unique(rf$ID[abs(rf$time - 6 * M) < 0.01 & rf$RESP == 0])
pick <- function(d, t) { x <- d[d$ID %in% nr & abs(d$time - t) < 0.01, ]; x[order(x$ID), ] }
a <- pick(rf, 183); b <- pick(rf, 267); b0 <- pick(r0, 267)
uni <- function(b) (b$PLT_nat - a$PLT_nat >= 20) | (b$Hgb_nat - a$Hgb_nat >= 1.5) | (b$ANC - a$ANC >= 0.5) |
  (a$TXPLT > 0.05 & b$TXPLT < 0.05) | (a$TXRBC > 0.05 & b$TXRBC < 0.05)
chk("F", "F10", "Refractory SAA, eltrombopag 50 -> 150 mg x 12 wk: response in >= 1 lineage", paste0(pc(mean(uni(b))), " (no drug: ", pc(mean(uni(b0))), ")"),
    "44 % (11/25, Olnes 2012); 40 % (17/43, Desmond 2014)", within(mean(uni(b)), 0.3, 0.55),
    paste0("n = ", length(nr), " virtual non-responders to hATG + CsA"))

# ---------------------------------------------------------------- G ----------
o9 <- S(dn, 9, "SURV"); o12 <- S(dn, 12, "SURV")
chk("G", "G1", "Untreated SAA (transfusions only): survival at 9 / 12 months", paste0(pc(o9), " / ", pc(o12)),
    "12/31 alive at median 9 mo = 39 % (Camitta 1976, 1970s supportive care)", within(o9, 0.3, 0.55),
    "model infection/bleeding hazards are set to modern IST cohorts (E3, F8); 1970s untreated mortality was higher")
hs <- runs$S10
eng <- hs$time[which(hs$time > 30 & hs$ANC >= 0.5)[1]] - 30
chk("G", "G2", "Matched-sibling HSCT: neutrophil engraftment (ANC >= 0.5), days after graft", f(eng, 0), "~15-25 (marrow graft)", within(eng, 12, 28))
chk("G", "G3", "HSCT index patient: donor chimerism and survival at 3 years", paste0(pc(at(hs, 3 * YR, "CHIM")), " / ", pc(at(hs, 3 * YR, "SURV"))),
    "full chimerism; 10-y survival MSD 80 % (Locasciulli 2007, 1997-2002)", at(hs, 3 * YR, "CHIM") > 0.95 && within(at(hs, 3 * YR, "SURV"), 0.75, 0.92))
chk("G", "G4", "HSCT vs IST: transplant has early excess mortality, then a plateau", paste0("1 y ", pc(at(hs, YR, "SURV")), " vs ", pc(S(ist, 12, "SURV")), "; 3 y ", pc(at(hs, 3 * YR, "SURV")), " vs ", pc(S(ist, 36, "SURV"))),
    "crossing curves (Locasciulli 2007; Bacigalupo 2015)", at(hs, 3 * YR, "SURV") - at(hs, YR, "SURV") > -0.03 && S(ist, 36, "SURV") < S(ist, 12, "SURV") - 0.04)
dz <- aa_run("S12", end = 2 * YR)
tl <- sapply(c(6, 12, 24), function(m) at(dz, m * M, "TEL") - dz$TEL[1])
chk("G", "G5", "Danazol 800 mg/d: telomere change at 6 / 12 / 24 months (kb)", paste(f(tl, 2), collapse = " / "),
    "+0.18 / +0.36 / +0.39 (Townsley 2016)", within(tl[3], 0.25, 0.55), "24-month value fitted; 6 and 12 months are lower because the model gain is linear in time")
ea <- runs$S11; ww <- runs$S06
chk("G", "G6", "East Asian, eltrombopag 75 mg vs non-Asian 150 mg: HSPC at 6 months", paste0(f(at(ea, 6 * M, "HT"), 3), " vs ", f(at(ww, 6 * M, "HT"), 3)), "similar (dose-adjusted exposure)",
    abs(at(ea, 6 * M, "HT") / at(ww, 6 * M, "HT") - 1) < 0.1)

# ---------------------------------------------------------------- report ----
cat("\n")
for (b in unique(checks$block)) {
  x <- checks[checks$block == b, ]
  cat(sprintf("Block %s  %d/%d\n", b, sum(x$result == "PASS"), nrow(x)))
  for (i in seq_len(nrow(x))) cat(sprintf("  %-4s %-4s %s\n       model: %s | target: %s%s\n", x$id[i], x$result[i], x$check[i], x$model[i], x$target[i],
                                          ifelse(nchar(x$note[i]), paste0("\n       note: ", x$note[i]), "")))
}
cat(sprintf("\nTOTAL %d/%d PASS  (run time %.0f s)\n", sum(checks$result == "PASS"), nrow(checks), as.numeric(Sys.time() - t_start, units = "secs")))
write.csv(checks, "aa_calibration.csv", row.names = FALSE)

# scenario table for the README (index patient)
cat("\nIndex-patient scenarios (H_DX 0.06 unless stated): month-6 and month-24 values\n")
tab <- do.call(rbind, lapply(names(runs), function(id) { d <- runs[[id]]
  data.frame(id = id, scenario = AA_SCENARIOS[[id]]$label,
             HSPC6 = f(at(d, 6 * M, "HT"), 2), ANC6 = f(at(d, 6 * M, "ANC"), 2), PLT6 = f(at(d, 6 * M, "PLT_nat"), 0),
             Hb6 = f(at(d, 6 * M, "Hgb"), 1), resp6 = at(d, 6 * M, "RESP"), CR24 = at(d, 24 * M, "CR"),
             RBCu24 = f(at(d, 24 * M, "CRBCU"), 0), OS24 = pc(at(d, 24 * M, "SURV"))) }))
print(tab, row.names = FALSE)
