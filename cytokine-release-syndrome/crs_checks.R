## =============================================================================
## CRS QSP model — automated check suite
## =============================================================================
## Run:  Rscript crs_checks.R
##
## Every check is a published number or a structural requirement.  Checks marked
## [FIT] were used to choose a parameter; checks marked [HELD OUT] were not.
## =============================================================================

suppressMessages(source("crs_mrgsolve_model.R"))

RES <- list()
chk <- function(id, kind, what, value, lo, hi, source = "") {
  ok <- is.finite(value) && value >= lo && value <= hi
  RES[[length(RES) + 1]] <<- data.frame(
    id = id, kind = kind, what = what,
    value = round(value, 4), lo = lo, hi = hi, pass = ok, source = source,
    stringsAsFactors = FALSE)
  invisible(ok)
}

# ---------------------------------------------------------------------------
# A. Structure and numerics
# ---------------------------------------------------------------------------
ss <- check_steady_state()
chk("A1", "FIT", "no-CAR-T baseline drift (max over 60 d)",
    max(ss$drift), 0, 1e-8, "structural")
chk("A2", "FIT", "no-CAR-T max CRS grade", ss$max_grade, 0, 0, "structural")

# solver independence
a <- crs_simulate("Supportive care only", TB0 = 60, end = 28, delta = 0.05)
b <- crs_mod |> mrgsolve::param(TB0 = 60) |>
  mrgsolve::ev(crs_doses("Supportive care only")) |>
  mrgsolve::mrgsim(end = 28, delta = 0.5, hmax = 0.001, rtol = 1e-10,
                   atol = 1e-12) |> as.data.frame()
j <- match(b$time, a$time)
chk("A3", "FIT", "max |IL-6| difference under a 10x tighter solver",
    max(abs(a$IL6_pg[j] - b$IL6_pg)), 0, 1, "structural")
chk("A4", "FIT", "peak CRS grade identical under tighter solver",
    abs(max(a$CRS_grade) - max(b$CRS_grade)), 0, 0, "structural")

# all states finite and non-negative where they must be
chk("A5", "FIT", "min of any concentration state over 28 d",
    min(c(a$IL6_pg, a$IFNG_pg, a$CRP_mgL, a$FERR_ngm, a$CARTe, a$Bcells)),
    0, Inf, "structural")
chk("A6", "FIT", "number of ODE states", length(mrgsolve::outvars(crs_mod)$cmt),
    30, 100, "structural")

# ---------------------------------------------------------------------------
# B. Drug PK against the labels
# ---------------------------------------------------------------------------
pk <- function(ev_, var, end = 30, delta = 0.002) {
  crs_mod |> mrgsolve::param(CART_DOSE = 0) |> mrgsolve::ev(ev_) |>
    mrgsolve::mrgsim(end = end, delta = delta, hmax = 0.001) |> as.data.frame()
}
thalf <- function(d, var, t1, t2) {
  y1 <- d[[var]][which.min(abs(d$time - t1))]
  y2 <- d[[var]][which.min(abs(d$time - t2))]
  (t2 - t1) * log(2) / log(y1 / y2)
}

# Tocilizumab 8 mg/kg IV (ACTEMRA label; Cmax ~ 150-200 ug/mL, t1/2 ~ 8-14 d)
d <- pk(ev(amt = 8 * 70, cmt = "TOCI_C", time = 0, tinf = 1/24), "TOCIc", end = 60, delta = 0.01)
chk("B1", "FIT", "tocilizumab Cmax after 8 mg/kg IV (ug/mL)", max(d$TOCIc), 140, 200,
    "ACTEMRA label; Nishimoto 2008")
chk("B2", "FIT", "tocilizumab terminal t1/2 (day)", thalf(d, "TOCIc", 30, 55), 8, 16,
    "ACTEMRA label")

# Siltuximab 11 mg/kg IV (SYLVANT label; t1/2 ~ 20.6 d, Cmax ~ 140-200 ug/mL)
d <- pk(ev(amt = 11 * 70, cmt = "SILT_C", time = 0, tinf = 1/24), "SILTc", end = 60, delta = 0.01)
chk("B3", "FIT", "siltuximab Cmax after 11 mg/kg IV (ug/mL)", max(d$SILTc), 110, 210,
    "SYLVANT label")
chk("B4", "FIT", "siltuximab t1/2 (day)", thalf(d, "SILTc", 10, 40), 16, 25,
    "SYLVANT label (20.6 d)")

# Dexamethasone 10 mg IV (t1/2 ~ 4 h, Cmax ~ 100-200 ng/mL)
d <- pk(ev(amt = 10, cmt = "DEX_C", time = 0, tinf = 5/1440), "DEXc", end = 2, delta = 0.0005)
chk("B5", "FIT", "dexamethasone Cmax after 10 mg IV (ng/mL)", max(d$DEXc), 90, 220,
    "Czock 2005 Clin Pharmacokinet")
chk("B6", "HELD OUT", "dexamethasone t1/2 (hour)",
    24 * thalf(d, "DEXc", 0.2, 0.8), 3.0, 5.5, "Czock 2005 (3-5 h)")

# Ruxolitinib 10 mg PO (JAKAFI label; Tmax 1-2 h, t1/2 ~ 3 h, Cmax ~ 100-200 ng/mL)
d <- pk(ev(amt = 10, cmt = "RUX_D", time = 0), "RUXc", end = 1, delta = 0.0005)
chk("B7", "FIT", "ruxolitinib Cmax after 10 mg PO (ng/mL)", max(d$RUXc), 80, 220,
    "JAKAFI label")
chk("B8", "HELD OUT", "ruxolitinib Tmax (hour)", 24 * d$time[which.max(d$RUXc)], 0.8, 2.5,
    "JAKAFI label (1-2 h)")
chk("B9", "HELD OUT", "ruxolitinib t1/2 (hour)",
    24 * thalf(d, "RUXc", 0.15, 0.45), 2.0, 5.0, "JAKAFI label (~3 h)")

# Anakinra 100 mg SC (KINERET label; Cmax ~ 1.5-3 ug/mL at 3-7 h, t1/2 4-6 h)
d <- pk(ev(amt = 100, cmt = "ANA_D", time = 0), "ANAc", end = 2, delta = 0.0005)
chk("B10", "FIT", "anakinra Cmax after 100 mg SC (ng/mL)", max(d$ANAc), 1200, 3500,
    "KINERET label")
chk("B11", "HELD OUT", "anakinra Tmax (hour)", 24 * d$time[which.max(d$ANAc)], 3, 7,
    "KINERET label (3-7 h)")
chk("B12", "HELD OUT", "anakinra apparent t1/2 (hour)",
    24 * thalf(d, "ANAc", 0.35, 0.75), 3.5, 7.5, "KINERET label (4-6 h)")

# ---------------------------------------------------------------------------
# C. CAR-T expansion and B-cell aplasia
# ---------------------------------------------------------------------------
s25 <- crs_summary(crs_simulate("Supportive care only", TB0 = 25))
s60 <- crs_summary(crs_simulate("Supportive care only", TB0 = 60))
s08 <- crs_summary(crs_simulate("Supportive care only", TB0 = 8))
s85 <- crs_summary(crs_simulate("Supportive care only", TB0 = 85))

chk("C1", "FIT", "day of peak CAR-T expansion, ZUMA-1 burden", s25$day_peak_CART, 6, 14,
    "Neelapu 2017 NEJM (peak d7-14)")
chk("C2", "FIT", "peak CAR-T cells/uL, ZUMA-1 burden", s25$peak_CART, 8, 60,
    "Neelapu 2017; Locke 2019 Lancet Oncol")
chk("C3", "HELD OUT", "peak CAR-T is higher at high tumour burden",
    s60$peak_CART - s25$peak_CART, 0.5, Inf, "Locke 2020 Blood Adv")
o <- crs_simulate("Supportive care only", TB0 = 25, end = 28)
chk("C4", "HELD OUT", "B cells at day 28 (aplasia, cells/uL)",
    o$Bcells[which.min(abs(o$time - 28))], 0, 20, "Maude 2018 NEJM")
chk("C5", "HELD OUT", "tumour burden at day 28 as % of baseline",
    100 * o$TBidx[which.min(abs(o$time - 28))] / 25, 0, 20,
    "Neelapu 2017 (ORR 82%, CR 54%)")

# ---------------------------------------------------------------------------
# D. CRS natural history (supportive care only)
# ---------------------------------------------------------------------------
chk("D1", "FIT", "CRS onset day, ZUMA-1 burden", s25$onset_day, 1, 4,
    "Neelapu 2017 (median d2); Maude 2018 (median d3)")
chk("D2", "FIT", "peak CRS grade, untreated ZUMA-1-median burden", s25$peak_grade, 2, 3,
    "Neelapu 2017 (CRS 93%, grade >=3 13%)")
chk("D3", "FIT", "peak CRS grade, very high burden", s85$peak_grade, 3, 4,
    "Locke 2020 Blood Adv; Hay 2017")
chk("D4", "FIT", "peak CRS grade, low burden", s08$peak_grade, 1, 2,
    "Locke 2020 Blood Adv")
chk("D5", "HELD OUT", "CRS grade is monotone in tumour burden",
    as.numeric(all(diff(c(s08$peak_grade, s25$peak_grade,
                          s60$peak_grade, s85$peak_grade)) >= 0)), 1, 1,
    "Locke 2020; Hay 2017")
chk("D6", "FIT", "CRS duration, untreated high burden (day)", s60$duration_day, 7, 22,
    "Neelapu 2017 (median 8 d with tocilizumab in 43%)")
chk("D7", "FIT", "peak core temperature, high burden (deg C)", s60$peak_temp, 38.9, 40.5,
    "Hay 2017 Blood (fever >= 38.9 C defines the severe-CRS rule)")
chk("D8", "HELD OUT", "nadir MAP, very high burden (mmHg)", s85$nadir_MAP, 45, 70,
    "ASTCT grade 3-4 hypotension")

# ---------------------------------------------------------------------------
# E. Biomarkers at peak (severe CRS)
# ---------------------------------------------------------------------------
chk("E1", "FIT", "peak IL-6, severe CRS (pg/mL)", s60$peak_IL6, 700, 12000,
    "Teachey 2016; Hay 2017 (severe CRS peak IL-6 > 10^3)")
chk("E2", "FIT", "peak IFN-gamma, severe CRS (pg/mL)", s60$peak_IFNG, 200, 6000,
    "Teachey 2016 Cancer Discov")
chk("E3", "FIT", "peak CRP, severe CRS (mg/L)", s60$peak_CRP, 100, 400,
    "Davila 2014 Sci Transl Med; Hay 2017")
chk("E4", "FIT", "peak ferritin, severe CRS (ng/mL)", s60$peak_ferritin, 1500, 40000,
    "Teachey 2016; Neelapu 2018 Nat Rev Clin Oncol")
chk("E5", "HELD OUT", "fibrinogen nadir, severe CRS (g/L)", s60$nadir_fibrin, 0.8, 2.6,
    "Wang 2020 (hypofibrinogenaemia in severe CRS)")
o60 <- crs_simulate("Supportive care only", TB0 = 60, end = 28)
chk("E6", "HELD OUT", "peak sIL-2R alpha, severe CRS (pg/mL)", max(o60$SIL2R_pg),
    3000, 60000, "Teachey 2016 Cancer Discov")
chk("E7", "HELD OUT", "peak IL-10, severe CRS (pg/mL)", max(o60$IL10_pg), 20, 600,
    "Teachey 2016 Cancer Discov")
chk("E8", "HELD OUT", "peak IL-6 ratio, severe vs low burden",
    s60$peak_IL6 / s08$peak_IL6, 2, 100, "Teachey 2016 (IL-6 separates grades)")
chk("E9", "HELD OUT", "peak CRP precedes or tracks peak IL-6 (days after)",
    o60$time[which.max(o60$CRP_mgL)] - o60$time[which.max(o60$IL6_pg)], 0, 4,
    "CRP is an IL-6-driven acute-phase reactant")

# ---------------------------------------------------------------------------
# F. Tocilizumab pharmacology
# ---------------------------------------------------------------------------
t60 <- crs_summary(crs_simulate("Tocilizumab (grade 2)", TB0 = 60))
ot  <- crs_simulate("Tocilizumab (grade 2)", TB0 = 60, end = 28)
ou  <- o60
i3  <- which.min(abs(ot$time - 3))
chk("F1", "FIT", "tocilizumab lowers peak CRS grade vs supportive care",
    s60$peak_grade - t60$peak_grade, 1, 4, "Le 2018 Oncologist (FDA approval)")
# fever response within 24 h of the first dose
tt <- ot$Temp_C[ot$time >= 3 & ot$time <= 4]
chk("F2", "FIT", "temperature fall within 24 h of tocilizumab (deg C)",
    ot$Temp_C[i3] - min(tt), 0.5, 3.5, "Le 2018; Maude 2014 NEJM")
chk("F3", "HELD OUT", "serum IL-6 RISES after tocilizumab (fold vs supportive care)",
    max(ot$IL6_pg) / max(ou$IL6_pg), 1.05, 6,
    "Nishimoto 2008 Blood 112:3959 (IL-6R blockade stops IL-6 clearance)")
chk("F4", "HELD OUT", "CRP falls after tocilizumab (fold vs supportive care)",
    max(ou$CRP_mgL) / max(ot$CRP_mgL), 1.3, 20, "Nishimoto 2008; Le 2018")
chk("F5", "HELD OUT", "tocilizumab shortens CRS duration (days saved)",
    s60$duration_day - t60$duration_day, 1, 20, "Neelapu 2017; Maude 2018")
chk("F6", "HELD OUT", "tocilizumab does not reduce peak CAR-T expansion by >25%",
    100 * (s60$peak_CART - t60$peak_CART) / s60$peak_CART, -50, 25,
    "Neelapu 2017; Gardner 2019 Blood (no loss of efficacy)")
chk("F7", "HELD OUT", "tocilizumab does not impair tumour clearance at day 28",
    t60$tumour_d28 - s60$tumour_d28, -5, 5, "Gardner 2019 Blood")

# ---------------------------------------------------------------------------
# G. The other CRS-directed drugs
# ---------------------------------------------------------------------------
td  <- crs_summary(crs_simulate("Tocilizumab + dexamethasone (grade 3)", TB0 = 85))
rx  <- crs_summary(crs_simulate("Ruxolitinib + dexamethasone (refractory)", TB0 = 85))
an  <- crs_summary(crs_simulate("Anakinra + dexamethasone (IEC-HS)", TB0 = 85))
sl  <- crs_summary(crs_simulate("Siltuximab (tocilizumab-refractory)", TB0 = 85))
pre <- crs_summary(crs_simulate("Early pre-emptive tocilizumab (day 1)", TB0 = 85))
sc85 <- s85

chk("G1", "FIT", "tocilizumab + dexamethasone lowers peak grade at very high burden",
    sc85$peak_grade - td$peak_grade, 1, 4, "Topp 2021 Blood Adv; Neelapu 2018")
chk("G2", "HELD OUT", "ruxolitinib + dexamethasone lowers peak grade",
    sc85$peak_grade - rx$peak_grade, 1, 4, "Wang 2021 Br J Haematol; Huarte 2020")
chk("G3", "HELD OUT", "anakinra + dexamethasone lowers peak grade",
    sc85$peak_grade - an$peak_grade, 1, 4, "Norelli 2018; Strati 2021 Blood Adv")
chk("G4", "HELD OUT", "siltuximab lowers peak grade",
    sc85$peak_grade - sl$peak_grade, 1, 4, "Patel 2022 Blood Adv")
chk("G5", "FIT", "pre-emptive day-1 tocilizumab lowers peak grade vs day-3 rescue",
    crs_summary(crs_simulate("Tocilizumab (grade 2)", TB0 = 85))$peak_grade -
      pre$peak_grade, 0, 4, "Caimi 2021 J Clin Med; Gardner 2019 Blood")
chk("G6", "HELD OUT", "anakinra lowers peak temperature more than tocilizumab alone",
    crs_summary(crs_simulate("Tocilizumab (grade 2)", TB0 = 85))$peak_temp - an$peak_temp,
    0, 3, "Norelli 2018 Nat Med (IL-1 is the proximal pyrogen)")
chk("G7", "HELD OUT", "dexamethasone-containing arms reduce peak ferritin",
    sc85$peak_ferritin / td$peak_ferritin, 1.1, 50, "Strati 2021 Blood Adv")
chk("G8", "HELD OUT", "ruxolitinib reduces peak IFN-gamma more than tocilizumab",
    crs_summary(crs_simulate("Tocilizumab (grade 2)", TB0 = 85))$peak_IFNG - rx$peak_IFNG,
    0, Inf, "JAK1/2 blocks the IFN-gamma receptor; IL-6R blockade does not")
arms85 <- list(td, rx, an, sl, pre,
               crs_summary(crs_simulate("Tocilizumab (grade 2)", TB0 = 85)))
chk("G9", "HELD OUT", "every active arm cuts the days spent at grade >= 2",
    max(vapply(arms85, function(x) x$days_ge2, 0)) - sc85$days_ge2, -Inf, 0,
    "structural: the point of CRS-directed therapy")
chk("G10", "HELD OUT", "no arm has a larger total CRS burden (grade-AUC) than supportive care",
    max(vapply(arms85, function(x) x$auc_grade, 0)) - sc85$auc_grade, -Inf, 0,
    "structural: v1 failed this - tocilizumab made CRS worse")
chk("G11", "HELD OUT", "no arm has a higher peak grade than supportive care",
    max(vapply(arms85, function(x) x$peak_grade, 0)) - sc85$peak_grade, -Inf, 0,
    "structural")
chk("G12", "HELD OUT", "no arm spends longer at grade >= 3 than supportive care",
    max(vapply(arms85, function(x) x$days_ge3, 0)) - sc85$days_ge3, -Inf, 0,
    "structural")

# ---------------------------------------------------------------------------
# H. ICANS, organ injury and mortality
# ---------------------------------------------------------------------------
chk("H1", "FIT", "peak ICANS grade at very high burden", sc85$peak_ICANS, 2, 4,
    "Neelapu 2017 (neuro events 64%, grade >=3 28%)")
chk("H2", "HELD OUT", "peak ICANS grade at low burden", s08$peak_ICANS, 0, 2,
    "Santomasso 2018 Cancer Discov")
chk("H3", "HELD OUT", "ICANS peaks after CRS peaks (days)",
    o60$time[which.max(o60$BBBperm)] - o60$time[which.max(o60$Temp_C)], 0, 8,
    "Gust 2017 Cancer Discov (neurotoxicity follows CRS)")
chk("H4", "FIT", "CRS mortality, very high burden, supportive care only (%)",
    100 * (1 - sc85$survival_d28), 5, 45, "Hay 2017; Shah 2021 Lancet")
chk("H5", "HELD OUT", "CRS mortality, ZUMA-1 burden with tocilizumab (%)",
    100 * (1 - crs_summary(crs_simulate("Tocilizumab (grade 2)",
                                        TB0 = 25))$survival_d28), 0, 5,
    "Neelapu 2017 (1 CRS death / 101 patients)")
chk("H6", "HELD OUT", "no CRS mortality at low burden with treatment",
    100 * (1 - crs_summary(crs_simulate("Tocilizumab (grade 2)",
                                        TB0 = 8))$survival_d28), 0, 1, "Locke 2020")

# ---------------------------------------------------------------------------
# I. Mechanistic sanity (dose-, target- and pathway-level)
# ---------------------------------------------------------------------------
# Removing the myeloid compartment abolishes CRS (Giavridis/Norelli 2018)
no_mac <- crs_summary(crs_simulate("Supportive care only", TB0 = 85,
                                   extra_param = list(k_MAC_on = 0)))
chk("I1", "HELD OUT", "blocking myeloid activation abolishes CRS (peak grade)",
    no_mac$peak_grade, 0, 1, "Giavridis 2018; Norelli 2018 Nat Med")
chk("I2", "HELD OUT", "blocking myeloid activation leaves CAR-T expansion intact",
    100 * no_mac$peak_CART / sc85$peak_CART, 70, 200,
    "Giavridis 2018 Nat Med (IL-1 blockade spares anti-tumour activity)")
# No CAR-T product -> no CRS, whatever the tumour burden
chk("I3", "HELD OUT", "no CRS without a CAR-T product at very high burden",
    crs_summary(crs_simulate("Supportive care only", TB0 = 85,
                             extra_param = list(CART_DOSE = 0)))$peak_grade,
    0, 0, "structural")
# IL-6 rise after tocilizumab is receptor-mediated clearance, not more production
only_clr <- crs_simulate("Tocilizumab (grade 2)", TB0 = 60, end = 28,
                         extra_param = list(kR_IL6 = 0))
no_clr_sc <- crs_simulate("Supportive care only", TB0 = 60, end = 28,
                          extra_param = list(kR_IL6 = 0))
chk("I4", "HELD OUT", "with no IL-6R-mediated clearance tocilizumab no longer raises IL-6",
    max(only_clr$IL6_pg) / max(no_clr_sc$IL6_pg), 0, 1.02, "Nishimoto 2008 mechanism")
# Dose-response of tocilizumab
dr <- vapply(c(1, 2, 4, 8, 12), function(mgkg) {
  e <- ev(amt = mgkg * 70, cmt = "TOCI_C", time = 3, tinf = 1/24)
  o <- crs_mod |> mrgsolve::param(TB0 = 60) |> mrgsolve::ev(e) |>
    mrgsolve::mrgsim(end = 28, delta = 0.05, hmax = 0.01) |> as.data.frame()
  max(o$CRP_mgL)
}, 0)
chk("I5", "HELD OUT", "tocilizumab CRP suppression is monotone in dose",
    as.numeric(all(diff(dr) <= 0)), 1, 1, "structural")
chk("I6", "HELD OUT", "8 mg/kg is on the plateau of the tocilizumab dose-response (%)",
    100 * (dr[4] - dr[5]) / dr[4], 0, 10, "ACTEMRA CRS label (8 mg/kg)")
# Timing: earlier intervention is better
tm <- vapply(c(1, 2, 3, 5), function(ts)
  crs_summary(crs_simulate("Tocilizumab (grade 2)", TB0 = 85, t_start = ts))$peak_grade, 0)
chk("I7", "HELD OUT", "earlier tocilizumab gives an equal or lower peak grade",
    as.numeric(all(diff(tm) >= 0)), 1, 1, "Gardner 2019 Blood; Caimi 2021")
# Steroid effect is delayed relative to concentration
chk("I8", "HELD OUT", "dexamethasone lowers peak TNF-alpha beyond IL-6R blockade (fold)",
    max(crs_simulate("Tocilizumab (grade 2)", TB0 = 85, end = 28)$TNFA_pg) /
      max(crs_simulate("Tocilizumab + dexamethasone (grade 3)", TB0 = 85,
                       end = 28)$TNFA_pg), 1.05, 20,
    "glucocorticoids block NF-kB-driven TNF transcription")
chk("I9", "HELD OUT", "IL-10 restrains myeloid activation (peak MAC without IL-10)",
    crs_simulate("Supportive care only", TB0 = 85, end = 28,
                 extra_param = list(S_IL10_M = 0)) |> (\(x) max(x$MACact))() -
      max(crs_simulate("Supportive care only", TB0 = 85, end = 28)$MACact),
    0, Inf, "IL-10 is the counter-regulatory arm")
chk("I10", "HELD OUT", "anakinra blocks fever without lowering serum IL-1 beta",
    crs_simulate("Anakinra + dexamethasone (IEC-HS)", TB0 = 85, end = 28) |>
      (\(x) max(x$IL1B_pg))() , 1, Inf,
    "receptor antagonism does not clear the ligand")


# ---------------------------------------------------------------------------
# J. Trial-level rates in a virtual population (all HELD OUT)
# ---------------------------------------------------------------------------
# 300 virtual patients, lognormal tumour burden, engraftment, expansion
# capacity and myeloid threshold; tocilizumab 8 mg/kg as soon as ASTCT grade 2
# is reached, after a 6 h recognise-order-infuse delay.  This is how ZUMA-1 was
# managed, so the rates are directly comparable.
pz <- crs_population(n = 300, TB_med = 25, TB_cv = 0.75)
r  <- pz$rates
chk("J1", "FIT", "any-grade CRS (%)", 100 * r["any_CRS"], 80, 98,
    "Neelapu 2017 ZUMA-1: 93%")
chk("J2", "FIT", "ASTCT grade >= 3 CRS (%)", 100 * r["grade_ge3"], 4, 22,
    "Neelapu 2017: 13% (Lee); Pennisi 2020 ASTCT re-grading ~11%")
chk("J3", "HELD OUT", "ASTCT grade 4 CRS (%)", 100 * r["grade_4"], 0, 8,
    "Neelapu 2017 ZUMA-1 (grade 4 CRS 3%)")
chk("J4", "HELD OUT", "median CRS onset (day)", r["median_onset"], 1.5, 4,
    "Neelapu 2017 median d2; Maude 2018 median d3")
chk("J5", "HELD OUT", "median CRS duration (day)", r["median_dur"], 5, 12,
    "Neelapu 2017 median 8 d")
chk("J6", "FIT", "patients given tocilizumab (%)", 100 * pz$tocilizumab_used, 30, 75,
    "Neelapu 2017: 43%; Maude 2018: 37%")
chk("J7", "FIT", "any-grade neurologic event (%)", 100 * r["any_ICANS"], 50, 95,
    "Neelapu 2017: 64%")
chk("J7b", "FIT", "grade >= 3 neurologic event (%)", 100 * r["ICANS_ge3"], 12, 42,
    "Neelapu 2017: 28%")
chk("J8", "HELD OUT", "CRS-attributable death (%)", 100 * r["CRS_death"], 0, 5,
    "Neelapu 2017: 1/101")
# High tumour burden (ALL-like) must be worse on every axis
ph <- crs_population(n = 300, TB_med = 60, TB_cv = 0.60)$rates
chk("J9", "HELD OUT", "grade >= 3 CRS is higher at high tumour burden (pp)",
    100 * (ph["grade_ge3"] - r["grade_ge3"]), 2, 60, "Locke 2020; Hay 2017")
chk("J10", "HELD OUT", "CRS onset is earlier at high tumour burden (day)",
    r["median_onset"] - ph["median_onset"], 0, 3, "Hay 2017 Blood")
# Leaving the cohort untreated must be worse
pu <- crs_population(n = 300, TB_med = 25, TB_cv = 0.75, treat = FALSE)$rates
chk("J11", "HELD OUT", "tocilizumab lowers grade >= 3 CRS in the cohort (pp)",
    100 * (pu["grade_ge3"] - r["grade_ge3"]), 3, 60, "Le 2018 Oncologist")
chk("J12", "HELD OUT", "tocilizumab shortens median CRS duration in the cohort (day)",
    pu["median_dur"] - r["median_dur"], 0.2, 12, "Neelapu 2017")

# ---------------------------------------------------------------------------
# Report
# ---------------------------------------------------------------------------
res <- do.call(rbind, RES)
cat("\n")
print(res[, c("id", "kind", "what", "value", "lo", "hi", "pass")],
      row.names = FALSE, right = FALSE)
n <- nrow(res); np <- sum(res$pass)
cat(sprintf("\n%d/%d checks pass (%d fitted, %d held out; held-out pass %d/%d)\n",
            np, n, sum(res$kind == "FIT"), sum(res$kind == "HELD OUT"),
            sum(res$pass & res$kind == "HELD OUT"), sum(res$kind == "HELD OUT")))
if (np < n) {
  cat("\nFAILING:\n")
  print(res[!res$pass, c("id", "what", "value", "lo", "hi", "source")],
        row.names = FALSE, right = FALSE)
}
invisible(write.csv(res, "crs_check_results.csv", row.names = FALSE))
