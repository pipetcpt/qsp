## carcsyn_validation.R — structural, PK, fitted and held-out checks of carcsyn_mrgsolve_model.R v2.0
## Independent VALIDATION population (seed 2026, n = 400 per arm), trial-protocol scan intervals.
## Run from carcinoid-syndrome/:  Rscript carcsyn_validation.R > carcsyn_validation_output.txt
## Writes carcsyn_calibration.csv (shown in tab 10 of the Shiny app).
suppressPackageStartupMessages(source("carcsyn_mrgsolve_model.R"))
options(width = 160)
fitv <- read.csv("carcsyn_fit.csv"); FV <- setNames(fitv$value, fitv$parameter)
SEED <- 2026; N <- 400
rows <- list()
chk <- function(group, id, what, source, target, model, pass, note = "") {
  rows[[length(rows) + 1]] <<- data.frame(group = group, id = id, check = what, source = source,
    target = target, model = model, verdict = ifelse(pass, "PASS", "MISS"), note = note, stringsAsFactors = FALSE)
  cat(sprintf("[%s] %-4s %-62s target %-22s model %-22s %s\n", ifelse(pass, "PASS", "MISS"), id, what, target, model, note))
}
f1 <- function(x, d = 1) formatC(x, format = "f", digits = d)
pop <- function(kgname) cs_population(N, FV[[kgname]], seed = SEED)
st_names <- names(init(mod))

## ---------------------------------------------------------------- structural
cat("\n== Structural ==\n")
ok <- TRUE; neg <- 0
for (k in cs_regimens$key) {
  o <- tryCatch(cs_sim(k, 730, delta = 1), error = function(e) NULL)
  if (is.null(o)) ok <- FALSE else neg <- min(neg, min(as.matrix(o[, st_names])))
}
chk("structural", "S1", "compiles; all 16 regimens run 2 years", "-", "16/16", ifelse(ok, "16/16", "fail"), ok)
chk("structural", "S2", "no state goes negative (all regimens, 2 y)", "-", ">= -1e-9", formatC(neg, format = "e", digits = 1), neg > -1e-9)
o <- cs_sim("NONE", 730, list(TUM0 = 0, HIAA0 = 4, KG = 0))
dr <- max(abs(sweep(as.matrix(o[, st_names]), 2, unlist(o[1, st_names]), "-")))
chk("structural", "S3", "tumour-free subject is an exact fixed point (730 d)", "-", "drift < 1e-9", formatC(dr, format = "e", digits = 1), dr < 1e-9)
o <- cs_sim("NONE", 730, list(KG = 0))
dr2 <- max(abs(sweep(as.matrix(o[, setdiff(st_names, c("FIB", "NTBNP"))]), 2, unlist(o[1, setdiff(st_names, c("FIB", "NTBNP"))]), "/") - 1), na.rm = TRUE)
chk("structural", "S4", "non-growing tumour: all states except valve fibrosis at rest", "-", "rel. drift < 1e-6", formatC(dr2, format = "e", digits = 1), dr2 < 1e-6,
    "FIB/NT-proBNP accrue by design (irreversible fibrosis)")
o <- cs_sim("OCT30", 448, list(KG = 0), delta = 0.05); w <- o$time > 420 & o$time <= 448
mb <- mean(o$HIAA[w]) / mean(0.9 * 1.085 * (4 / (0.9 * 1.085) + o$PROD[w]))
chk("structural", "S5", "5-HT mass balance on SSA: mean u5-HIAA = mean turnover over a dosing interval", "-", "ratio 1.000", f1(mb, 4), abs(mb - 1) < 2e-3)
chk("structural", "S6", "ODE states (>= 15)", "CLAUDE.md", ">= 15", length(st_names), length(st_names) >= 15)
o <- cs_sim("NONE", 1, list(TUM0 = 0, HIAA0 = 4))
chk("structural", "S7", "tumour-free u5-HIAA and whole-blood 5-HT in reference range", "lab ranges", "<10 mg; 50-200 ng/mL",
    paste(f1(o$HIAA[1]), "mg;", f1(o$WB[1], 0), "ng/mL"), o$HIAA[1] < 10 & o$WB[1] > 50 & o$WB[1] < 200)

## ---------------------------------------------------------------- PK
cat("\n== Pharmacokinetics ==\n")
o <- cs_sim("OCT30", 365, list(KG = 0), delta = 0.5)
ss <- mean(o$C_OCT[o$time > 308 & o$time <= 336]); d84 <- mean(o$C_OCT[o$time > 56 & o$time <= 84])
chk("PK", "P1", "octreotide LAR 30 mg: steady state by 3rd injection", "Rubin 1999 (2-3 months)", ">= 85 % of SS", paste0(f1(100 * d84 / ss), " %"), d84 / ss >= 0.85)
cmin <- min(o$C_OCT[o$time > 308 & o$time <= 336])
chk("PK", "P2", "octreotide LAR 30 mg trough", "RADIANT-2 PK ref. 4-6 ng/mL", "4-6 ng/mL", paste(f1(cmin, 2), "ng/mL"), cmin >= 4 & cmin <= 6,
    "label F 0.6 and CL 10 L/h give a lower trough; reference values in RADIANT-2 were partly on everolimus (x1.47)")
o <- cs_sim("LAN120", 365, list(KG = 0), delta = 0.5); w <- o$time > 308 & o$time <= 336
rt <- max(o$C_LAN[w]) / min(o$C_LAN[w])
chk("PK", "P3", "lanreotide 120 mg: Cmax,ss / Cmin,ss", "Bronstein 2005", "2-4", f1(rt, 2), rt >= 2 & rt <= 4)
for (dd in c(20, 40)) {
  ev1 <- ev(time = 0, amt = dd, cmt = "PAS_DEP", ii = 28, addl = 3)
  o <- as.data.frame(mrgsim(param(mod, KG = 0), events = ev1, end = 84, delta = 0.5)); tr <- o$C_PAS[o$time == 84]
  tg <- c(`20` = 4.82, `40` = 12.0)[as.character(dd)]
  chk("PK", ifelse(dd == 20, "P4", "P5"), sprintf("pasireotide LAR %d mg day-84 trough (60 mg fitted)", dd), "Wolin 2013",
      paste(tg, "ng/mL"), paste(f1(tr, 2), "ng/mL"), abs(tr / tg - 1) <= 0.4)
}
p <- param(mod)
th <- function(cl, v) log(2) / (cl / v) * 24
chk("PK", "P6", "LP-778902 half-life", "Xermelo label", "~5 h", paste(f1(th(p$CL_TEL, p$V_TEL)), "h"), abs(th(p$CL_TEL, p$V_TEL) - 5) < 1)
chk("PK", "P7", "everolimus half-life", "Afinitor label", "~30 h", paste(f1(th(p$CL_EVE, p$V_EVE)), "h"), abs(th(p$CL_EVE, p$V_EVE) - 30) < 5)
chk("PK", "P8", "cabozantinib half-life", "Cabometyx label", "~99 h", paste(f1(th(p$CL_CAB, p$V_CAB)), "h"), abs(th(p$CL_CAB, p$V_CAB) - 99) < 10)

## ---------------------------------------------------------------- telotristat & symptoms
cat("\n== Serotonin, symptoms (typical patient and TELESTAR-like population) ==\n")
tel_pct <- function(key) {
  a <- as.data.frame(mrgsim(param(mod, KG = 0), events = cs_events("OCT30", 252), end = 252, delta = 1))
  b <- as.data.frame(mrgsim(param(mod, KG = 0), events = cs_events(key, 252, tel_start = 168), end = 252, delta = 1))
  100 * (tail(b$HIAA, 1) / tail(a$HIAA, 1) - 1)
}
x <- tel_pct("OCT30_TEL250")
chk("fitted", "F1", "TELECAST 250 mg: u5-HIAA change vs placebo (wk 12)", "Pavel 2018", "-54.0 %", paste0(f1(x), " %"), abs(x + 54) < 5)
x5 <- tel_pct("OCT30_TEL500")
chk("held-out", "H1", "TELECAST 500 mg: u5-HIAA change vs placebo", "Pavel 2018", "-89.7 %", paste0(f1(x5), " %"), abs(x5 + 89.7) < 15,
    "single-site Emax: the 500 mg arm cannot exceed ~-70 %")
chk("held-out", "H2", "telotristat 500 mg single-arm u5-HIAA fall", "Pavel 2015", "-74.2 %", paste0(f1(x5), " %"), abs(x5 + 74.2) < 15)

set.seed(SEED)
tp <- data.frame(ID = 1:300, KG = 0, TUM0 = exp(runif(300, log(150), log(800))),
                 HIAA0 = exp(rnorm(300, log(150), 0.6)), BMSENS = exp(rnorm(300, 0, 0.35)))
tsim <- function(key) as.data.frame(mrgsim(mod, idata = tp, events = cs_events(key, 252, tel_start = 168), end = 252, delta = 1))
A <- tsim("OCT30"); B2 <- tsim("OCT30_TEL250"); B5 <- tsim("OCT30_TEL500")
base <- A$BM[A$time == 168]; keep <- tp$ID[base >= 4]
dl <- function(B, v = "BM") mean(B[[v]][B$ID %in% keep & B$time > 168]) - mean(A[[v]][A$ID %in% keep & A$time > 168])
d2 <- dl(B2); d5 <- dl(B5); f2 <- dl(B2, "FLUSH")
chk("fitted", "F2", "TELESTAR 250 mg: BM/day vs placebo (12-wk mean)", "Kulke 2017", "-0.81", f1(d2, 2), abs(d2 + 0.81) < 0.2)
chk("held-out", "H3", "TELESTAR 500 mg: BM/day vs placebo (12-wk mean)", "Kulke 2017", "-0.69", f1(d5, 2), abs(d5 + 0.69) < 0.3,
    "TELESTAR showed no dose response; the model's is monotone")
chk("held-out", "H4", "TELESTAR baseline BM/day in eligible patients (>= 4)", "Kulke 2017 (full text ~6)", "~5-6.5", f1(mean(base[base >= 4]), 2),
    mean(base[base >= 4]) >= 5 & mean(base[base >= 4]) <= 6.5, sprintf("%d/300 eligible", length(keep)))
chk("held-out", "H5", "telotristat does not reduce flushing", "Kulke 2017", "|change| < 0.2/day", f1(f2, 3), abs(f2) < 0.2,
    "structural: flushing is driven by tachykinins, not TPH1 output")

# octreotide LAR symptom response (Rubin 1999 30 mg: treatment success 61.9 %)
set.seed(SEED + 1)
up <- data.frame(ID = 1:300, KG = 0, TUM0 = exp(runif(300, log(100), log(1000))),
                 HIAA0 = exp(rnorm(300, log(120), 0.7)), BMSENS = exp(rnorm(300, 0, 0.35)), SSTRX = sample(c(1, 0.7, 0.4), 300, TRUE, c(0.6, 0.3, 0.1)))
U0 <- as.data.frame(mrgsim(mod, idata = up, events = cs_events("OCT30", 168), end = 168, delta = 168))
ss0 <- U0[U0$time == 0, ]; ss6 <- U0[U0$time == 168, ]
succ <- mean((ss6$FLUSH <= 0.5 * ss0$FLUSH) | (ss6$BM - 1.5 <= 0.5 * (ss0$BM - 1.5)))
chk("fitted", "F0", "octreotide LAR 30 mg: >= 50 % fall in flushing or excess stools", "Rubin 1999", "61.9 %", paste0(f1(100 * succ), " %"), abs(100 * succ - 61.9) < 15)
hr <- median(ss6$HIAA / ss0$HIAA - 1) * 100
cat(sprintf("       (information) octreotide LAR 30 mg: median u5-HIAA change at 6 months %.1f %%\n", hr))

# pasireotide vs octreotide 40 mg symptom control (Wolin 2015: 20.9 vs 26.7 %, n.s.)
ps <- function(k) { o <- cs_sim(k, 168, list(KG = 0)); c(o$BM[1] - tail(o$BM, 1), o$FLUSH[1] - tail(o$FLUSH, 1)) / c(o$BM[1] - 1.5, o$FLUSH[1]) }
a <- ps("PAS60"); b <- ps("OCT40")
chk("held-out", "H6", "pasireotide 60 vs octreotide 40: symptom control not superior", "Wolin 2015", "difference < 10 points",
    paste0(f1(100 * (a[2] - b[2])), " pts (flush)"), abs(100 * (a[2] - b[2])) < 10 & abs(100 * (a[1] - b[1])) < 10)

## ---------------------------------------------------------------- tumour trials
cat("\n== Virtual trials (validation population, protocol scans) ==\n")
run <- function(key, kgn, months, scan) cs_trial(key, pop(kgn), months = months, scan = scan)
pr0 <- run("NONE", "KG_PROMID", 36, 91); pr1 <- run("OCT30", "KG_PROMID", 36, 91)
chk("fitted", "F3", "PROMID placebo TTP (KG fitted)", "Rinke 2009", "6.0 mo", paste(f1(cs_km_median(pr0)), "mo"), abs(cs_km_median(pr0) / 6 - 1) < 0.25)
chk("fitted", "F4", "PROMID octreotide LAR 30 mg TTP (EG2 fitted)", "Rinke 2009", "14.3 mo", paste(f1(cs_km_median(pr1)), "mo"), abs(cs_km_median(pr1) / 14.3 - 1) < 0.25)
cl0 <- run("NONE", "KG_CLARINET", 30, 84); cl1 <- run("LAN120", "KG_CLARINET", 48, 84)
chk("fitted", "F5", "CLARINET placebo median PFS (KG fitted)", "Caplin 2014", "18.0 mo", paste(f1(cs_km_median(cl0)), "mo"), abs(cs_km_median(cl0) / 18 - 1) < 0.25)
chk("held-out", "H7", "CLARINET placebo 24-mo PFS", "Caplin 2014", "33.0 %", paste0(f1(100 * cs_km_at(cl0, 24)), " %"), abs(100 * cs_km_at(cl0, 24) - 33) < 12)
chk("held-out", "H8", "CLARINET lanreotide 24-mo PFS", "Caplin 2014", "65.1 %", paste0(f1(100 * cs_km_at(cl1, 24)), " %"), abs(100 * cs_km_at(cl1, 24) - 65.1) < 12)
m <- cs_km_median(cl1)
chk("held-out", "H9", "CLARINET lanreotide median PFS (OLE)", "Caplin 2016", "32.8 mo", paste(ifelse(is.na(m), "> 48", f1(m)), "mo"), !is.na(m) && abs(m / 32.8 - 1) < 0.25)
n0 <- run("OCT60", "KG_NETTER1", 30, 84); n1 <- run("OCT30_PRRT", "KG_NETTER1", 30, 84)
chk("fitted", "F6", "NETTER-1 control median PFS (KG fitted)", "Strosberg 2017", "8.4 mo", paste(f1(cs_km_median(n0)), "mo"), abs(cs_km_median(n0) / 8.4 - 1) < 0.25)
chk("fitted", "F7", "NETTER-1 177Lu 20-mo PFS (ALPHA_LU fitted)", "Strosberg 2017", "65.2 %", paste0(f1(100 * cs_km_at(n1, 20)), " %"), abs(100 * cs_km_at(n1, 20) - 65.2) < 12)
chk("held-out", "H10", "NETTER-1 control 20-mo PFS", "Strosberg 2017", "10.8 %", paste0(f1(100 * cs_km_at(n0, 20)), " %"), abs(100 * cs_km_at(n0, 20) - 10.8) < 12)
chk("fitted", "F7b", "NETTER-1 objective response, 177Lu arm (KDEAD fitted)", "Strosberg 2017", "18 %", paste0(f1(100 * mean(n1$orr)), " %"), abs(100 * mean(n1$orr) - 18) < 10)
chk("held-out", "H11", "NETTER-1 objective response, control arm", "Strosberg 2017", "3 %", paste0(f1(100 * mean(n0$orr)), " %"), abs(100 * mean(n0$orr) - 3) < 5)
t0 <- run("OCT60", "KG_NETTER2", 36, 84); t1 <- run("OCT30_PRRT", "KG_NETTER2", 36, 84)
chk("fitted", "F6b", "NETTER-2 control median PFS (KG fitted)", "Singh 2024", "8.5 mo", paste(f1(cs_km_median(t0)), "mo"), abs(cs_km_median(t0) / 8.5 - 1) < 0.25)
m2 <- cs_km_median(t1)
chk("held-out", "H12", "NETTER-2 177Lu + octreotide median PFS", "Singh 2024", "22.8 mo", paste(ifelse(is.na(m2), "> 36", f1(m2)), "mo"), !is.na(m2) && abs(m2 / 22.8 - 1) < 0.25)
r20 <- run("OCT30", "KG_RADIANT2", 36, 84); r21 <- run("OCT30_EVE10", "KG_RADIANT2", 36, 84)
chk("fitted", "F8", "RADIANT-2 control median PFS (KG fitted)", "Pavel 2011", "11.3 mo", paste(f1(cs_km_median(r20)), "mo"), abs(cs_km_median(r20) / 11.3 - 1) < 0.25)
chk("held-out", "H13", "RADIANT-2 everolimus + octreotide median PFS", "Pavel 2011", "16.4 mo", paste(f1(cs_km_median(r21)), "mo"), abs(cs_km_median(r21) / 16.4 - 1) < 0.25)
# RADIANT-4 / CABINET (no SSA): everolimus- and cabozantinib-only regimens
ev_only <- function(amt, cmt, kgn, months = 36, scan = 56) {
  days <- ceiling(months * 30.4375); e <- ev(time = 0, amt = amt, cmt = cmt, ii = 1, addl = days)
  out <- mrgsim(mod, idata = pop(kgn), events = e, end = days, delta = scan, obsonly = TRUE, output = "df")
  r <- do.call(rbind, lapply(split(out, out$ID), function(d) { nad <- c(d$VRAD[1], head(cummin(d$VRAD), -1))
    p <- which(d$VRAD >= 1.728 * nad & d$time > 0); data.frame(t_mo = if (length(p)) d$time[p[1]] / 30.4375 else months, event = length(p) > 0) }))
  r
}
r40 <- run("NONE", "KG_RADIANT4", 24, 56); r41 <- ev_only(10, "EVE_GUT", "KG_RADIANT4")
chk("fitted", "F9", "RADIANT-4 placebo median PFS (KG fitted)", "Yao 2016", "3.9 mo", paste(f1(cs_km_median(r40)), "mo"), abs(cs_km_median(r40) / 3.9 - 1) < 0.25)
chk("fitted", "F10", "RADIANT-4 everolimus median PFS (EC50_EVE fitted)", "Yao 2016", "11.0 mo", paste(f1(cs_km_median(r41)), "mo"), abs(cs_km_median(r41) / 11 - 1) < 0.25)
cb1 <- ev_only(60, "CAB_GUT", "KG_RADIANT4", scan = 84)
chk("fitted", "F11", "CABINET-ep cabozantinib median PFS (EC50_CAB fitted)", "Chan 2025", "8.4 mo", paste(f1(cs_km_median(cb1)), "mo"), abs(cs_km_median(cb1) / 8.4 - 1) < 0.25)
pa0 <- run("OCT40", "KG_PASIR3", 30, 84); pa1 <- run("PAS60", "KG_PASIR3", 30, 84)
chk("fitted", "F12", "pasireotide III octreotide 40 mg median PFS (KG fitted)", "Wolin 2015", "6.8 mo", paste(f1(cs_km_median(pa0)), "mo"), abs(cs_km_median(pa0) / 6.8 - 1) < 0.25)
chk("held-out", "H14", "pasireotide 60 mg median PFS", "Wolin 2015", "11.8 mo", paste(f1(cs_km_median(pa1)), "mo"), abs(cs_km_median(pa1) / 11.8 - 1) < 0.25,
    "receptor-occupancy model cannot separate two near-saturating SSAs")

## ---------------------------------------------------------------- carcinoid heart disease
cat("\n== Carcinoid heart disease ==\n")
yrs_chd <- function(h) { o <- cs_sim("NONE", 10 * 365, list(KG = 0, HIAA0 = h), delta = 7); t <- o$time[which(o$FIB > 0.3)[1]]; ifelse(is.na(t), Inf, t / 365.25) }
y57 <- yrs_chd(57); y135 <- yrs_chd(135); y270 <- yrs_chd(270)
chk("held-out", "H15", "no CHD within 5 y below the 300 umol/24 h (57 mg) threshold", "Bhattacharyya 2011", "> 5 y", ifelse(is.finite(y57), paste(f1(y57), "y"), "> 10 y"), y57 > 5)
chk("held-out", "H16", "CHD within 5 y at u5-HIAA 600-900 umol/24 h (115-170 mg)", "Bhattacharyya 2011", "< 5 y", paste(f1(y135), "y at 135 mg"), y135 < 5)
chk("held-out", "H17", "faster CHD at Pellikka's CHD-group u5-HIAA (270 vs 131 mg)", "Pellikka 1993", "t(270) < t(131)", paste(f1(y270), "vs", f1(yrs_chd(131)), "y"), y270 < yrs_chd(131))
o <- cs_sim("OCT30", 5 * 365, list(KG = 0, HIAA0 = 135), delta = 7)
chk("held-out", "H18", "SSA control of 5-HT delays CHD (135 mg untreated)", "Moller 2003; ENETS 2022", "later than untreated",
    ifelse(any(o$FIB > 0.3), paste(f1(o$time[which(o$FIB > 0.3)[1]] / 365.25), "y"), "> 5 y"), !any(o$FIB > 0.3) || o$time[which(o$FIB > 0.3)[1]] / 365.25 > y135)

## ---------------------------------------------------------------- crisis (illustrative)
cat("\n== Carcinoid crisis (illustrative, not calibrated) ==\n")
a <- cs_sim("CRISIS_NOCOVER", 32, delta = 0.01); b <- cs_sim("CRISIS_OCTIV", 32, delta = 0.01)
pa <- max(a$REL[a$time >= 30]) / a$REL[a$time == 29]; pb <- max(b$REL[b$time >= 30]) / b$REL[b$time == 29]
chk("held-out", "H19", "procedure triggers a release surge (crisis physiology)", "Condron 2019", "peak >> baseline", paste0("x", f1(pa)), pa > 5)
chk("held-out", "H20", "octreotide cover lowers absolute peak release", "Kinney 2001 (0/45 vs 8/73)", "lower peak", paste(f1(max(b$REL[b$time >= 30])), "vs", f1(max(a$REL[a$time >= 30])), "mg/d"),
    max(b$REL[b$time >= 30]) < max(a$REL[a$time >= 30]), "Massimino 2013 / Condron 2016: crises still occur on octreotide")

cal <- do.call(rbind, rows)
write.csv(cal, "carcsyn_calibration.csv", row.names = FALSE)
cat("\n== Summary ==\n")
print(table(cal$group, cal$verdict))
cat(sprintf("TOTAL %d/%d checks pass\n", sum(cal$verdict == "PASS"), nrow(cal)))
