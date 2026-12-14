## =====================================================================
## CHB QSP v2 — validation run
## Rscript chb_validate.R  ->  chb_validation_output.txt + chb_validation_anchors.csv
##
## Anchors marked CAL were used in chb_calibrate.R. Anchors marked TEST were
## held out: no parameter was adjusted to them.
## A check HITs when the model value is inside the tolerance of the target.
## =====================================================================
setwd(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1]))))
source("chb_mrgsolve_model.R")

N   <- as.numeric(Sys.getenv("N", 400))
LOG <- file("chb_validation_output.txt", open = "wt")
say <- function(...) { cat(..., "\n", file = LOG); cat(..., "\n"); flush(LOG) }
RES <- list()
add <- function(section, label, model, target, tol, kind, source) {
  hit <- is.finite(model) && abs(model - target) <= tol
  RES[[length(RES) + 1]] <<- data.frame(Section = section, Check = label, Model = round(model, 2),
    Target = target, Tol = tol, Verdict = ifelse(hit, "HIT", "MISS"), Kind = kind, Source = source)
  say(sprintf("  [%s] %-58s model %8.2f  target %8.2f (+-%.2f)  %s", kind, label, model, target, tol,
              ifelse(hit, "HIT", "MISS")))
}

pp  <- chb_pop_par
ep  <- chb_screen(chb_vp(N, "eplus", 101))
en  <- chb_screen(chb_vp(N, "eneg",  202))
say("CHB QSP v2 validation —", format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"))
say("mrgsolve", as.character(packageVersion("mrgsolve")), "| R", as.character(getRversion()))
say(sprintf("Virtual populations: HBeAg+ n=%d, HBeAg- n=%d (stability-screened)", nrow(ep), nrow(en)))

## ---------------------------------------------------------------- 1. numerics
say("\n== 1. Numerics and steady state ==")
for (nm in c("eplus", "eneg", "reveal")) {
  vp <- chb_screen(chb_vp(200, nm, 77))
  o  <- chb_run(vp, NULL, end = 3650, delta = 3650, par = list(FREEZE = 1))
  b  <- at_day(o, 0); e <- at_day(o, 3650)
  add("Numerics", paste0("Untreated 10-y drift, max |dlog10 HBV DNA| (", nm, ")"),
      max(abs(e$LOGV - b$LOGV)), 0, 0.05, "CAL", "set point solved in $MAIN")
  add("Numerics", paste0("Untreated 10-y drift, max |dlog10 HBsAg| (", nm, ")"),
      max(abs(e$LOGS - b$LOGS)), 0, 0.05, "CAL", "set point solved in $MAIN")
}
u <- chb_run(data.frame(ID = 1, V0 = 0, I0 = 0), NULL, end = 3650, delta = 3650)
add("Numerics", "Uninfected liver: hepatocyte mass drift over 10 y",
    abs(diff(u$TOTo)), 0, 1e-6, "CAL", "uninfected fixed point")
add("Numerics", "Uninfected liver: ALT at 10 y (IU/L)", at_day(u, 3650)$ALT, 22, 0.5, "CAL", "ALTN")
## daily dosing vs smoothed input
o1 <- chb_run(ep[1:60, ], chb_dose("ETV", 0, 336), end = 336)
o2 <- chb_run(ep[1:60, ], chb_dose("ETV", 0, 336, smooth = TRUE), end = 336)
add("Numerics", "Smoothed vs true daily ETV dosing: max |dlog10 HBV DNA| at wk48",
    max(abs(at_day(o1, 336)$LOGV - at_day(o2, 336)$LOGV)), 0, 0.02, "CAL", "internal consistency")

## ---------------------------------------------------------------- 2. PK
say("\n== 2. Pharmacokinetics ==")
hv <- data.frame(ID = 1, V0 = 0, I0 = 0)
o <- chb_run(hv, chb_dose("ETV", 0, 14), end = 14, delta = 1/48)
s <- o[o$time >= 13 & o$time <= 14, ]
add("PK", "Entecavir 0.5 mg: Cmax,ss (ng/mL)", max(s$CETVo), 4.2, 1.2, "TEST", "Yan 2006 / label (PMID 17050790)")
add("PK", "Entecavir 0.5 mg: Cmin,ss (ng/mL)", min(s$CETVo), 0.3, 0.25, "TEST", "label")
o <- chb_run(hv, chb_dose("TDF", 0, 14), end = 14, delta = 1/48)
s <- o[o$time >= 13 & o$time <= 14, ]
add("PK", "TDF 300 mg: TFV Cmax,ss (ng/mL)", max(s$CTFVo), 300, 90, "TEST", "Kearney 2004 (15217303)")
add("PK", "TDF 300 mg: TFV AUC0-24 (ng.h/mL)", sum(s$CTFVo)*24/nrow(s), 2290, 700, "TEST", "Kearney 2004")
o1 <- chb_run(hv, chb_dose("TDF", 0, 1), end = 4, delta = 1/48)
x <- o1[o1$time > 2, ]
add("PK", "TFV terminal half-life (h)", 24*log(2)/-coef(lm(log(CTFVo) ~ time, x))[[2]], 17, 6, "TEST", "Kearney 2004")
oT <- chb_run(hv, chb_dose("TAF", 0, 14), end = 14, delta = 1/48)
sT <- oT[oT$time >= 13 & oT$time <= 14, ]
add("PK", "TAF 25 mg: plasma TFV AUC as % of TDF 300 mg",
    100*sum(sT$CTFVo)/sum(s$CTFVo), 10, 7, "TEST", "Agarwal 2015 (25450717)")
add("PK", "TAF 25 mg: intrahepatic TFV-DP as % of TDF 300 mg",
    100*mean(sT$TFV_E)/mean(s$TFV_E), 100, 35, "TEST", "Agarwal 2015: similar antiviral activity")
o <- chb_run(hv, chb_dose("PEG", 0, 70), end = 70, delta = 1/24)
s <- o[o$time >= 62 & o$time <= 70, ]
add("PK", "Peg-IFN alfa-2a 180 ug: steady-state trough (ng/mL)", min(s$CPEGo), 16, 6, "TEST", "label; Bruno 2012 (22233411)")
add("PK", "Peg-IFN alfa-2a: steady-state peak:trough ratio", max(s$CPEGo)/min(s$CPEGo), 1.75, 0.6, "TEST", "label")
o <- chb_run(hv, chb_dose("PEG", 0, 7), end = 14, delta = 1/24)
add("PK", "Peg-IFN alfa-2a: time to peak after first dose (h)", 24*o$time[which.max(o$CPEGo)], 80, 40, "TEST", "label: 72-96 h")

## ---------------------------------------------------------------- 3. viral kinetics
say("\n== 3. Viral kinetics under potent NUC ==")
o <- chb_run(ep, chb_dose("ETV", 0, 336, smooth = TRUE), end = 336, delta = 1, add = c(1, 7, 14, 28))
b <- at_day(o, 0)
d1 <- median(at_day(o, 1)$LOGV - b$LOGV); d7 <- median(at_day(o, 7)$LOGV - b$LOGV)
add("Kinetics", "First-phase slope day 0-1 (log10/d)", d1, -0.26, 0.2, "TEST", "virion t1/2 1.1 d, eff 0.993 (Tsiang 1999)")
add("Kinetics", "Second-phase slope day 7-28 (log10/d)",
    (median(at_day(o, 28)$LOGV) - median(at_day(o, 7)$LOGV))/21, -0.0167, 0.012, "TEST",
    "infected-cell t1/2 18 d (Tsiang 1999, 10347131)")
add("Kinetics", "Median log10 drop at week 4", median(at_day(o, 28)$LOGV - b$LOGV), -4.3, 1.0, "TEST", "Lewin 2001 (11679973)")

## ---------------------------------------------------------------- 4. NUC trials
say("\n== 4. Nucleos(t)ide analogue trials ==")
o <- chb_run(ep, chb_dose("ETV", 0, 336, smooth = TRUE), end = 336, add = 336)
a <- at_day(o, 336); b <- at_day(o, 0)
add("NUC", "ETV HBeAg+ wk48: HBV DNA <300 copies/mL (%)", pct(a$V < LLOQ_300C), 67, 8, "CAL", "Chang 2006 (16525137)")
add("NUC", "ETV HBeAg+ wk48: mean change (log10 copies/mL)",
    mean(log10(pmax(a$V, LLOQ_300C/2)) - log10(b$V)), -6.9, 0.6, "CAL", "Chang 2006")
add("NUC", "ETV HBeAg+ wk48: ALT normalisation (%)", pct(a$ALT < 40), 68, 9, "CAL", "Chang 2006")
add("NUC", "ETV HBeAg+ wk48: HBeAg loss (%)", pct(a$EAG < HBEAG_LOSS), 22, 8, "CAL", "Chang 2006")
add("NUC", "ETV HBeAg+ wk48: HBsAg loss (%)", pct(a$S < HBSAG_LOSS), 2, 3, "CAL", "Chang 2006")
o <- chb_run(en, chb_dose("ETV", 0, 336, smooth = TRUE), end = 336, add = 336)
a <- at_day(o, 336); b <- at_day(o, 0)
add("NUC", "ETV HBeAg- wk48: HBV DNA <300 copies/mL (%)", pct(a$V < LLOQ_300C), 90, 8, "CAL", "Lai 2006 (16525138)")
add("NUC", "ETV HBeAg- wk48: mean change (log10 copies/mL)",
    mean(log10(pmax(a$V, LLOQ_300C/2)) - log10(b$V)), -5.0, 0.6, "CAL", "Lai 2006")
add("NUC", "ETV HBeAg- wk48: ALT normalisation (%)", pct(a$ALT < 40), 78, 9, "CAL", "Lai 2006")
## TDF (held out)
o <- chb_run(ep, chb_dose("TDF", 0, 336, smooth = TRUE), end = 336, add = 336); a <- at_day(o, 336)
add("NUC", "TDF HBeAg+ wk48: HBV DNA <400 copies/mL (%)", pct(a$V < LLOQ_400C), 76, 10, "TEST", "Marcellin 2008 (19052126)")
add("NUC", "TDF HBeAg+ wk48: ALT normalisation (%)", pct(a$ALT < 40), 68, 10, "TEST", "Marcellin 2008")
add("NUC", "TDF HBeAg+ wk48: HBsAg loss (%)", pct(a$S < HBSAG_LOSS), 3, 3.5, "TEST", "Marcellin 2008")
o <- chb_run(en, chb_dose("TDF", 0, 336, smooth = TRUE), end = 336, add = 336); a <- at_day(o, 336)
add("NUC", "TDF HBeAg- wk48: HBV DNA <400 copies/mL (%)", pct(a$V < LLOQ_400C), 93, 7, "TEST", "Marcellin 2008")
## TAF vs TDF (held out)
o <- chb_run(ep, chb_dose("TAF", 0, 336, smooth = TRUE), end = 336, add = 336); a <- at_day(o, 336)
add("NUC", "TAF HBeAg+ wk48: HBV DNA <29 IU/mL (%)", pct(a$V < 29), 64, 12, "TEST", "Chan 2016 (28404091)")
o <- chb_run(en, chb_dose("TAF", 0, 336, smooth = TRUE), end = 336, add = 336); a <- at_day(o, 336)
add("NUC", "TAF HBeAg- wk48: HBV DNA <29 IU/mL (%)", pct(a$V < 29), 94, 8, "TEST", "Buti 2016 (28404092)")
## entecavir dose-response (held out)
o <- chb_run(ep, chb_dose("ETV", 0, 154, dose = 0.1, smooth = TRUE), end = 154, add = 154)
lo <- median(at_day(o, 154)$LOGV - at_day(o, 0)$LOGV)
o <- chb_run(ep, chb_dose("ETV", 0, 154, dose = 0.5, smooth = TRUE), end = 154, add = 154)
hi <- median(at_day(o, 154)$LOGV - at_day(o, 0)$LOGV)
add("NUC", "ETV 0.5 vs 0.1 mg at wk22: extra log10 drop", hi - lo, -0.31, 0.5, "TEST", "Lai 2002 (12454840): 1.28 vs 0.97 vs LAM")
## long-term HBsAg decline (calibration)
o <- chb_run(en, chb_dose("ETV", 0, 1095, smooth = TRUE), end = 1095, delta = 365, add = c(365, 1095))
add("NUC", "HBsAg decline on NUC, y1-y3 (log10/year)",
    median(at_day(o, 1095)$LOGS - at_day(o, 365)$LOGS)/2, -0.12, 0.10, "CAL", "Zoutendijk 2011 (21742840)")

## ---------------------------------------------------------------- 5. interferon
say("\n== 5. Peginterferon alfa-2a ==")
o <- chb_run(ep, chb_dose("PEG", 0, 336), end = 504, add = c(336, 504)); a <- at_day(o, 504)
add("IFN", "Peg-IFN HBeAg+ wk72: HBeAg loss (%)", pct(a$EAG < HBEAG_LOSS), 32, 8, "CAL", "Lau 2005 (15987917)")
add("IFN", "Peg-IFN HBeAg+ wk72: HBV DNA <1e5 copies/mL (%)", pct(a$V < 1e5/COPIES_PER_IU), 32, 9, "CAL", "Lau 2005")
add("IFN", "Peg-IFN HBeAg+ wk72: HBsAg loss (%)", pct(a$S < HBSAG_LOSS), 3, 3, "CAL", "Lau 2005: 16/542")
o <- chb_run(en, chb_dose("PEG", 0, 336), end = 504, add = c(336, 504)); a <- at_day(o, 504)
add("IFN", "Peg-IFN HBeAg- wk72: HBV DNA <20,000 copies/mL (%)", pct(a$V < 2e4/COPIES_PER_IU), 43, 12, "TEST", "Marcellin 2004 (15371578)")
add("IFN", "Peg-IFN HBeAg- wk72: HBV DNA <400 copies/mL (%)", pct(a$V < LLOQ_400C), 19, 10, "TEST", "Marcellin 2004")
add("IFN", "Peg-IFN HBeAg- wk72: ALT normalisation (%)", pct(a$ALT < 40), 59, 14, "TEST", "Marcellin 2004")
## TDF + Peg-IFN (held out)
o <- chb_run(en, c(chb_dose("TDF", 0, 504, smooth = TRUE), chb_dose("PEG", 0, 336)), end = 504, add = 504)
add("IFN", "TDF + Peg-IFN 48 wk: HBsAg loss at wk72 (%)", pct(at_day(o, 504)$S < HBSAG_LOSS), 9.1, 6, "TEST", "Marcellin 2016 (26453773)")
o <- chb_run(en, chb_dose("TDF", 0, 504, smooth = TRUE), end = 504, add = 504)
add("IFN", "TDF alone: HBsAg loss at wk72 (%)", pct(at_day(o, 504)$S < HBSAG_LOSS), 0, 2, "TEST", "Marcellin 2016")

## ---------------------------------------------------------------- 6. knock-down
say("\n== 6. Transcript knock-down (siRNA / ASO) ==")
T0 <- 1095; ad <- c(T0, T0 + 84, T0 + 336, T0 + 504)
base <- chb_dose("ETV", 0, T0 + 504, smooth = TRUE)
run_kd <- function(ev, par = list()) chb_run(en, c(base, ev), end = T0 + 504, delta = 56, add = ad, par = par)
o0 <- chb_run(en, base, end = T0 + 504, delta = 56, add = ad)
elig <- at_day(o0, T0)$S >= HBSAG_LOSS
add("Knock-down", "NA alone: HBsAg loss 24 wk after wk48 (%)", pct(at_day(o0, T0 + 504)$S[elig] < HBSAG_LOSS), 0, 1.5, "CAL", "Hou 2024 group 5 (39774313)")
o <- run_kd(chb_dose("SIRNA", T0, 336, 100))
add("Knock-down", "siRNA 100 mg q4w 48 wk + NA: HBsAg loss 24 wk after EOT (%)",
    pct(at_day(o, T0 + 504)$S[elig] < HBSAG_LOSS), 7, 6, "CAL", "Hou 2024 group 1")
add("Knock-down", "siRNA 100 mg: median HBsAg drop at EOT (log10)",
    median(at_day(o, T0 + 336)$LOGS - at_day(o, T0)$LOGS), -1.8, 1.0, "TEST", "Yuen 2022 (35870702): >=1 log in 97.5 %")
add("Knock-down", "siRNA 100 mg: patients with >=1 log10 HBsAg drop at EOT (%)",
    pct(at_day(o, T0 + 336)$LOGS - at_day(o, T0)$LOGS <= -1), 97.5, 15, "TEST", "Yuen 2022")
o2 <- run_kd(c(chb_dose("SIRNA", T0, 336, 200), chb_dose("PEG", T0, 336)))
add("Knock-down", "siRNA 200 mg + Peg-IFN 48 wk: HBsAg loss 24 wk after EOT (%)",
    pct(at_day(o2, T0 + 504)$S[elig] < HBSAG_LOSS), 23, 14, "TEST", "Hou 2024 group 4")
o3 <- run_kd(chb_dose("ASO", T0, 168, 300), ASO_PAR)
sel <- elig & at_day(o0, T0)$S > 100 & at_day(o0, T0)$S < 3000
add("Knock-down", "ASO 300 mg weekly 24 wk, HBsAg 100-3000 IU/mL: HBsAg loss 24 wk after EOT (%)",
    pct(at_day(o3, T0 + 336)$S[sel] < HBSAG_LOSS), 19.5, 14, "TEST", "Hou 2026 B-Well 1/2 (42206582); Yuen 2022 (36346079) 9-10 %")

## ---------------------------------------------------------------- 7. natural history
say("\n== 7. Natural history (REVEAL) ==")
rv <- chb_screen(chb_vp(1200, "reveal", 303))
o  <- chb_run(rv, NULL, end = 4200, delta = 4200, add = c(4018, 4164))
b  <- at_day(o, 0); c11 <- at_day(o, 4018); h11 <- at_day(o, 4164)
st <- cut(b$V*COPIES_PER_IU, c(-Inf, 300, 1e4, 1e5, 1e6, Inf),
          labels = c("<300", "300-1e4", "1e4-1e5", "1e5-1e6", ">=1e6"), right = FALSE)
cir <- tapply(c11$FIB >= 3.5, st, mean)*100; hcc <- tapply(h11$PHCC, st, mean)*100
add("Natural history", "REVEAL cirrhosis, HBV DNA <300 copies/mL (% at 11 y)", cir[["<300"]], 4.5, 4, "CAL", "Iloeje 2006 (16530509)")
add("Natural history", "REVEAL cirrhosis, HBV DNA >=1e6 copies/mL (% at 11 y)", cir[[">=1e6"]], 36.2, 14, "CAL", "Iloeje 2006")
add("Natural history", "REVEAL cirrhosis, 1e4-1e5 copies/mL (% at 11 y)", cir[["1e4-1e5"]], 9.8, 8, "TEST", "Iloeje 2006 (middle stratum)")
add("Natural history", "REVEAL cirrhosis, 1e5-1e6 copies/mL (% at 11 y)", cir[["1e5-1e6"]], 23.5, 12, "TEST", "Iloeje 2006")
add("Natural history", "REVEAL HCC, HBV DNA <300 copies/mL (% at 11.4 y)", hcc[["<300"]], 1.3, 1.5, "CAL", "Chen 2006 (16391218)")
add("Natural history", "REVEAL HCC, HBV DNA >=1e6 copies/mL (% at 11.4 y)", hcc[[">=1e6"]], 14.9, 7, "CAL", "Chen 2006")
add("Natural history", "REVEAL HCC, 1e4-1e5 copies/mL (% at 11.4 y)", hcc[["1e4-1e5"]], 3.6, 3, "TEST", "Chen 2006 (middle stratum)")
add("Natural history", "REVEAL HCC, 1e5-1e6 copies/mL (% at 11.4 y)", hcc[["1e5-1e6"]], 12.2, 7, "TEST", "Chen 2006")
## treatment effect on outcomes (held out)
cirr <- chb_screen(chb_vp(400, "eneg", 909)); cirr$FIB0 <- runif(nrow(cirr), 3.0, 3.9); cirr$AGE <- 44
o_t <- chb_run(cirr, chb_dose("ETV", 0, 975, smooth = TRUE), end = 975, delta = 975, add = 975)
o_u <- chb_run(cirr, NULL, end = 975, delta = 975, add = 975)
add("Natural history", "Advanced fibrosis, 32 mo: HCC risk ratio NUC vs untreated",
    mean(at_day(o_t, 975)$PHCC)/mean(at_day(o_u, 975)$PHCC), 0.53, 0.3, "TEST", "Liaw 2004 (15470215): 3.9 % vs 7.4 %")
o5 <- chb_run(cirr, chb_dose("TDF", 0, 1825, smooth = TRUE), end = 1825, delta = 1825, add = 1825)
add("Natural history", "TDF 5 y in cirrhosis (F>=3.5 at baseline): no longer cirrhotic (%)",
    pct(at_day(o5, 1825)$FIB < 3.5), 74, 25, "TEST", "Marcellin 2013 (23234725)")
o5b <- chb_run(en, chb_dose("TDF", 0, 1825, smooth = TRUE), end = 1825, delta = 1825, add = 1825)
add("Natural history", "TDF 5 y: fibrosis regression >=1 stage (%)",
    pct(at_day(o5b, 1825)$FIB <= en$FIB0 - 1), 51, 25, "TEST", "Marcellin 2013")
## untreated HBeAg seroconversion over 1 year
o <- chb_run(ep, NULL, end = 365, delta = 365, add = 365)
add("Natural history", "Untreated HBeAg+ : HBeAg loss within 1 y (%)", pct(at_day(o, 365)$EAG < HBEAG_LOSS), 6, 6, "TEST", "Lai 1998 placebo arm (9654535)")

## ---------------------------------------------------------------- 8. off-treatment
say("\n== 8. Stopping therapy ==")
o <- chb_run(en, chb_dose("ETV", 0, 1825, smooth = TRUE), end = 1825 + 365, delta = 28, add = c(1825, 1825 + 180, 1825 + 365))
sup <- at_day(o, 1825)$V < LLOQ_300C
add("Off-treatment", "Stop NUC after 5 y: virological relapse >2000 IU/mL by 6 mo (%)",
    pct(at_day(o, 1825 + 180)$V[sup] > 2000), 100, 15, "TEST", "Hadziyannis 2012 (22659218): all relapsed")

## ---------------------------------------------------------------- summary
res <- bind_rows(RES)
write.csv(res, "chb_validation_anchors.csv", row.names = FALSE)
say("\n== Summary ==")
tab <- table(res$Kind, res$Verdict)
say(paste(capture.output(print(tab)), collapse = "\n"))
test <- subset(res, Kind == "TEST")
say(sprintf("\nHeld-out (TEST) anchors: %d/%d HIT", sum(test$Verdict == "HIT"), nrow(test)))
say(sprintf("All anchors: %d/%d HIT", sum(res$Verdict == "HIT"), nrow(res)))
miss <- subset(res, Verdict == "MISS")
if (nrow(miss)) { say("\nMisses:"); for (i in seq_len(nrow(miss)))
  say(sprintf("  [%s] %s: model %.2f vs target %.2f (%s)", miss$Kind[i], miss$Check[i], miss$Model[i], miss$Target[i], miss$Source[i])) }
close(LOG)
