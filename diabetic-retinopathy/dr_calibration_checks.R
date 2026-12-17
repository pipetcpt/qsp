## =====================================================================
## DR QSP v2.0 — calibration and validation checks
## Run:  Rscript dr_calibration_checks.R
## Each check prints the model value, the published target band and
## PASS / MISS. Sources are listed in dr_references.md (section 9).
## =====================================================================
suppressPackageStartupMessages({ library(mrgsolve); library(dplyr) })
here <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) ".")
if (is.null(here) || !nzchar(here)) here <- "."
source(file.path(here, "dr_mrgsolve_model.R"))
## Reuse a compiled model when called from the Shiny app: recompiling the
## same model name would unload the app's shared object.
mod <- if (exists(".dr_mod")) get(".dr_mod") else dr_model(quiet = TRUE)
## optional override for sensitivity runs: DR_PAR="KD_APP=0.3, ..."
if (nzchar(Sys.getenv("DR_PAR")))
  mod <- param(mod, eval(parse(text = paste0("list(", Sys.getenv("DR_PAR"), ")"))))
if (nzchar(Sys.getenv("DR_DRUG")))
  eval(parse(text = Sys.getenv("DR_DRUG")))

checks <- list()
chk <- function(id, what, value, lo, hi, source) {
  ok <- !is.na(value) && value >= lo && value <= hi
  checks[[length(checks) + 1]] <<- data.frame(
    id = id, check = what, model = signif(value, 4),
    target = sprintf("[%s, %s]", format(lo), format(hi)),
    result = ifelse(ok, "PASS", "MISS"), source = source)
}
at <- function(d, t, v) d[[v]][which.min(abs(d$time - t))]

sim <- function(phen, drug = NULL, ev = NULL, end = 728, delta = 1,
                a1c = NULL, par = NULL) {
  m <- dr_patient(mod, phen, a1c_target = a1c)
  if (!is.null(drug)) m <- param(m, drug_par(drug))
  if (!is.null(par))  m <- param(m, par)
  if (is.null(ev)) mrgsim_df(m, end = end, delta = delta)
  else mrgsim_df(m, events = ev, end = end, delta = delta)
}

## 1. Healthy eye is a fixed point ------------------------------------
h <- mrgsim_df(dr_patient(mod, "healthy"), end = 3650, delta = 365)
st <- setdiff(names(init(mod)), c("DRUG_VIT","DRUG_PLAS","DRUG_PER","CPLX",
                                  "DEX_IMP","DEX_REL","DEX_VIT"))
drift <- max(sapply(st, function(s) {
  x <- h[[s]]; max(abs(x - x[1])) / max(abs(x[1]), 1) }))
chk("H1", "Healthy eye: max relative drift over 10 y", drift, 0, 1e-6,
    "construction")

## 2. Ocular PK / PD -----------------------------------------------------
vst <- function(drug, frac = 4 / 90) {
  d <- sim("dme", drug, ivt(drug, 0), end = 200, delta = 0.25)
  v0 <- d$VEGF[1]
  below <- d$time[d$VEGF < frac * v0 & d$time > 0.5]
  if (!length(below)) return(0)
  ## first time after suppression that VEGF climbs back above the limit
  up <- d$time[d$time > min(below) & d$VEGF >= frac * v0]
  if (length(up)) min(up) else 200
}
chk("PK1", "Ranibizumab 0.5 mg VEGF suppression time (d)", vst("ranibizumab"),
    29, 39, "Fauser & Muether 2016: 34 +/- 5 d")
chk("PK2", "Aflibercept 2 mg VEGF suppression time (d)", vst("aflibercept"),
    55, 85, "Fauser 2014: 71 +/- 18 d; Fauser & Muether 2016: 67 +/- 14 d")

fa <- sim("dme", "faricimab", ivt("faricimab", 0), end = 200, delta = 0.25)
t50 <- fa$time[fa$time > 1 & fa$VEGF >= 0.5 * fa$VEGF[1]]
chk("PK3", "Faricimab: VEGF > 50 % suppressed for (d)",
    if (length(t50)) min(t50) else 200, 56, 77,
    "Diack 2024 popPKPD: 9-10 weeks")
chk("PK4", "Faricimab: free Ang-2 suppression at week 8 (%)",
    100 * (1 - at(fa, 56, "ANG2_FREE") / at(fa, 56, "ANG2")), 70, 95,
    "Diack 2024: ~80 % at week 8")
chk("PK5", "Faricimab: free Ang-2 suppression at week 12 (%)",
    100 * (1 - at(fa, 84, "ANG2_FREE") / at(fa, 84, "ANG2")), 45, 100,
    "Diack 2024: > 50 % for >= 12 weeks")
chk("PK6", "Faricimab vitreous:plasma concentration ratio, day 14",
    at(fa, 14, "C_VIT") * 1000 / at(fa, 14, "C_PLAS"), 3000, 12000,
    "Diack 2024: plasma ~6000-fold below vitreous")
auc <- function(drug) {
  d <- sim("dme", drug, ivt(drug, 0), end = 120, delta = 0.1)
  sum(d$C_PLAS) * 0.1
}
a_r <- auc("ranibizumab")
chk("PK7", "Systemic AUC ratio aflibercept / ranibizumab", auc("aflibercept") / a_r,
    4.5, 18, "Avery 2014: 9-fold")
chk("PK8", "Systemic AUC ratio bevacizumab / ranibizumab", auc("bevacizumab") / a_r,
    17, 70, "Avery 2014: 35-fold")
dx <- sim("dme", ev = dex_implant(0), end = 240, delta = 0.5)
chk("PK9", "Dexamethasone implant: vitreous Tmax (d)",
    dx$time[which.max(dx$C_DEX)], 30, 60, "Chang-Lin 2011 (monkey): day 60")
chk("PK10", "Dexamethasone implant: C(180 d) / Cmax",
    at(dx, 180, "C_DEX") / max(dx$C_DEX), 0, 0.15,
    "Chang-Lin 2011: below LOQ after 6 months")

## 3. DME outcomes -------------------------------------------------------
sc <- dr_scenarios(1092)
r  <- lapply(sc, function(s) {
  if (!is.null(s$ev)) s$ev <- s$ev
  sim(s$phen, s$drug, s$ev, end = 1092, delta = 1, a1c = s$a1c, par = s$par)
})
d0 <- function(d, t, v) at(d, t, v) - at(d, 0, v)

chk("C1", "Untreated DME: BCVA change at 1 y (letters)", d0(r$S0_untreated, 364, "VA"),
    -5, 1, "VISTA/VIVID laser +0.2/+1.2; RISE/RIDE sham; untreated drift")
chk("C2", "Aflibercept 2q8: BCVA change week 52", d0(r$S2_afl_2q8, 364, "VA"),
    9, 12.5, "VISTA/VIVID: +10.7 / +10.7")
chk("C3", "Aflibercept 2q8: CST change week 52 (um)", d0(r$S2_afl_2q8, 364, "CST"),
    -215, -160, "VISTA/VIVID: -183.1 / -192.4")
chk("C4", "Faricimab q8w - aflibercept: BCVA change week 52",
    d0(r$S4_far_q8w, 364, "VA") - d0(r$S2_afl_2q8, 364, "VA"), -1.5, 2,
    "YOSEMITE -0.2, RHINE +1.5")
chk("C5", "Faricimab q8w - aflibercept: CST change week 52 (um)",
    d0(r$S4_far_q8w, 364, "CST") - d0(r$S2_afl_2q8, 364, "CST"), -50, -15,
    "YOSEMITE -206.6 vs -170.3; RHINE -195.8 vs -170.1")
chk("C6", "Faricimab q16w: BCVA change week 52 within 2 letters of q8w",
    d0(r$S5_far_q16w, 364, "VA") - d0(r$S4_far_q8w, 364, "VA"), -2, 2,
    "YOSEMITE/RHINE PTI arm non-inferior")
chk("C7", "Ranibizumab q4w: BCVA change month 24", d0(r$S3_rbz_q4w, 728, "VA"),
    9.5, 14, "RISE +11.9, RIDE +12.0 (0.5 mg)")
chk("C8", "Ranibizumab q4w: DRSS change month 24 (steps)",
    d0(r$S3_rbz_q4w, 728, "DRSS"), -2.5, -0.8,
    "RISE/RIDE: ~37-39 % improve >= 2 steps")
mead <- r$S7_dex %>% filter(time <= 1092)
mead_avg <- mean(mead$CST - mead$CST[1])
chk("C9", "Dexamethasone q24w: 3-y time-averaged CST change (um)", mead_avg,
    -145, -80, "MEAD 0.7 mg: -111.6")
pk_red <- min(r$S7_dex$CST[r$S7_dex$time <= 167]) - r$S7_dex$CST[1]
chk("C10", "Dexamethasone: fraction of peak CST reduction lost by day 167",
    1 - (at(r$S7_dex, 167, "CST") - r$S7_dex$CST[1]) / pk_red, 0.3, 0.9,
    "MEAD: recurrence before the 6-month retreatment window")
chk("C11", "Dexamethasone: peak IOP rise (mmHg)", max(r$S7_dex$IOP) - 15, 2, 6,
    "MEAD: mean IOP rise peaks ~3-4 mmHg")

## Protocol T: monthly dosing x 13 in year 1, better-vision entry
pt <- lapply(c("aflibercept", "ranibizumab", "bevacizumab"), function(dr)
  sim("dme_protT", dr, ivt(dr, seq(0, 336, 28)), end = 364, delta = 1))
names(pt) <- c("afl", "rbz", "bev")
chk("T1", "Protocol T: aflibercept BCVA change at 1 y", d0(pt$afl, 364, "VA"),
    10.5, 16, "Protocol T: +13.3")
chk("T2", "Protocol T: aflibercept - bevacizumab BCVA change",
    d0(pt$afl, 364, "VA") - d0(pt$bev, 364, "VA"), 1.5, 6,
    "Protocol T: 13.3 - 9.7 = 3.6")
chk("T3", "Protocol T: ranibizumab between aflibercept and bevacizumab",
    as.numeric(d0(pt$rbz, 364, "VA") <= d0(pt$afl, 364, "VA") + 1e-9 &&
               d0(pt$rbz, 364, "VA") >= d0(pt$bev, 364, "VA") - 1e-9), 1, 1,
    "Protocol T: 13.3 > 11.2 > 9.7")
chk("T4", "Protocol T: bevacizumab / aflibercept CST reduction",
    d0(pt$bev, 364, "CST") / d0(pt$afl, 364, "CST"), 0.45, 0.75,
    "Protocol T: -101 / -169 = 0.60")

## 4. DR severity --------------------------------------------------------
pan_sham <- sim("npdr", end = 1460, delta = 1)
pan_q8   <- sim("npdr", "aflibercept", ivt("aflibercept", reg_times(5, 28, 56, 728)))
pan_q16  <- sim("npdr", "aflibercept",
                ivt("aflibercept", c(0, 28, 56, 112, seq(224, 727, 112))))
chk("D1", "PANORAMA aflibercept 2q8: DRSS change week 52", d0(pan_q8, 364, "DRSS"),
    -4, -2, "PANORAMA: 79.9 % improve >= 2 steps")
chk("D2", "PANORAMA aflibercept 2q16: DRSS change week 52", d0(pan_q16, 364, "DRSS"),
    -2.6, -1.2, "PANORAMA: 65.2 % improve >= 2 steps")
chk("D3", "PANORAMA 2q16 effect smaller than 2q8",
    as.numeric(d0(pan_q16, 364, "DRSS") > d0(pan_q8, 364, "DRSS")), 1, 1,
    "PANORAMA: 65 % vs 80 %")
chk("D4", "PANORAMA sham: DRSS change week 52", d0(pan_sham, 364, "DRSS"),
    -0.5, 1, "PANORAMA: 15 % improve >= 2 steps on sham")
t_pdr <- pan_sham$time[pan_sham$NV > 0.05]
chk("D5", "Severe NPDR untreated: time to PDR (y)",
    if (length(t_pdr)) min(t_pdr) / 365.25 else 99, 0.75, 4,
    "Protocol W sham 33 % PDR at 2 y; PANORAMA sham 50 % VTC at 100 wk")
pw <- sim("npdr", "aflibercept",
          ivt("aflibercept", c(0, 28, 56, 112, seq(224, 727, 112))))
chk("D6", "Protocol W-type aflibercept: max NV over 2 y (DA)", max(pw$NV), 0, 0.05,
    "Protocol W: PDR 13.5 % vs 33.2 % at 2 y")

cl_afl <- r$S10_pdr_afl; cl_prp <- r$S11_pdr_prp
chk("D7", "CLARITY: aflibercept - PRP BCVA change week 52",
    d0(cl_afl, 364, "VA") - d0(cl_prp, 364, "VA"), 2.3, 5.6,
    "CLARITY: 3.9 letters (2.3-5.6)")
chk("D8", "CLARITY: NV remaining at week 12 on aflibercept (fraction)",
    at(cl_afl, 84, "NV") / cl_afl$NV[1], 0, 0.3, "CLARITY: rapid regression")
chk("D9", "PRP: NV remaining at week 52 (fraction)",
    at(cl_prp, 364, "NV") / cl_prp$NV[1], 0, 0.6, "Protocol S / CLARITY")

## DCCT secondary-intervention cohort over 6.5 years
dc_conv <- sim("dcct", end = 2374, delta = 7)
dc_int  <- sim("dcct", end = 2374, delta = 7, a1c = 7.2)
dconv <- d0(dc_conv, 2374, "DRSS"); dint <- d0(dc_int, 2374, "DRSS")
chk("D10", "DCCT conventional (HbA1c 9.1 %): DRSS change over 6.5 y", dconv,
    1, 4, "DCCT 1993/1995: progression in conventional arm")
chk("D11", "DCCT intensive / conventional DRSS progression", dint / dconv,
    0.24, 0.66, "DCCT: 34-76 % risk reduction")

res <- bind_rows(checks)
print(res[, c("id","model","target","result","check")], row.names = FALSE, right = FALSE)
cat(sprintf("\n%d / %d checks in band\n", sum(res$result == "PASS"), nrow(res)))
invisible(res)
