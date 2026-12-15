##############################################################################
# CML v2 validation suite.            Rscript cml_validate.R
# Writes cml_validation_results.csv (group, id, check, model, target, pass).
# Groups: S structural, P pharmacokinetic, A fitted anchors, H held-out.
##############################################################################
suppressPackageStartupMessages({ library(mrgsolve); library(dplyr) })
source("cml_mrgsolve_model.R"); source("cml_vp.R")
mod <- cml_load_params(cml_model("cml_validate"))
om  <- attr(mod, "vp_omega")
N   <- 400
R   <- list()
add <- function(group, id, check, model, target, pass) {
  R[[length(R) + 1]] <<- data.frame(group = group, id = id, check = check,
                                     model = as.character(model), target = target, pass = isTRUE(pass))
  cat(sprintf("[%s] %-4s %-62s model=%-22s target=%s\n", if (isTRUE(pass)) "PASS" else "MISS",
              id, check, as.character(model), target))
}
f3 <- function(x) formatC(signif(x, 3), format = "g")
pc <- function(x) sprintf("%.1f %%", 100 * x)
reldrift <- function(o, cols) {
  m <- as.matrix(o[, cols]); b <- matrix(m[1, ], nrow(m), ncol(m), byrow = TRUE)
  max(abs(m - b) / pmax(abs(b), 1e-12))
}
cells <- c("H", "PN", "MN", "LQ", "LA", "LP", "LM", "RQ", "RA", "RP", "RM", "Z")

## ------------------------------------------------------------------ S ----
o <- mrgsim(mod, end = 3650, delta = 30) %>% as.data.frame()
add("Structural", "S1", "untreated chronic phase is a fixed point (10 y drift)", f3(reldrift(o, cells)), "< 1e-6",
    reldrift(o, cells) < 1e-6)
dr <- sapply(list(list(WBC0 = 12), list(WBC0 = 400), list(H0 = 0.02, FQ0 = 0.8), list(FR0 = 1e-3, RZ = 3)), function(p) {
  oo <- mrgsim(param(mod, p), end = 3650, delta = 90) %>% as.data.frame(); reldrift(oo, cells) })
add("Structural", "S2", "CP fixed point for WBC0 12/400, H0, FQ0, FR0, RZ variants", f3(max(dr)), "< 1e-6", max(dr) < 1e-6)
hl <- init(mod, H = 1, PN = param(mod)$KM / param(mod)$KPN, MN = 1, LQ = 0, LA = 0, LP = 0, LM = 0,
           RQ = 0, RA = 0, RP = 0, RM = 0, Z = 1)
oh <- mrgsim(hl, end = 3650, delta = 30) %>% as.data.frame()
add("Structural", "S3", "healthy haematopoiesis is a fixed point (no CML)", f3(reldrift(oh, cells[c(1:3, 12)])), "< 1e-6",
    reldrift(oh, cells[c(1:3, 12)]) < 1e-6)
oi <- mrgsim(init(hl, LA = 1e-6), end = 3650, delta = 30) %>% as.data.frame()
add("Structural", "S4", "one-in-a-million cycling LSC re-invades a healthy marrow (untreated)",
    paste0("IS ", f3(tail(oi$IS, 1)), " % at 10 y"), "> 50 %", tail(oi$IS, 1) > 50)
neg <- min(sapply(names(cml_regimens), function(r) {
  x <- run_cml(mod, r, 8, if (grepl("T315I", r)) list(FR0 = 1) else list(), delta = 7); min(as.matrix(x[, cells]))
}))
add("Structural", "S5", "all 9 regimens: no negative state, no NaN (8 y)", f3(neg), ">= -1e-12", is.finite(neg) && neg >= -1e-12)
mb <- sapply(list(c("IM", 400, 1), c("NIL", 400, 1), c("DAS", 100, 1), c("ASC", 40, 1)), function(z) {
  e <- ev(cmt = cml_cmt[[z[1]]], amt = as.numeric(z[2]))
  x <- mrgsim(mod, events = e, end = 10, delta = 1 / 96, rtol = 1e-10) %>% as.data.frame()
  C <- x[[c(IM = "CIM", NIL = "CNIL", DAS = "CDAS", ASC = "CASC")[[z[1]]]]]
  auc <- sum(diff(x$time) * (head(C, -1) + tail(C, -1)) / 2)          # mg*day/L
  p <- as.list(param(mod)); CL <- p[[paste0("CL_", z[1])]] * 24       # L/day
  auc * CL / as.numeric(z[2])
})
add("Structural", "S6", "PK mass balance: AUC x CL / (F x dose) for 4 drugs", paste(f3(mb), collapse = "/"),
    "1 +/- 0.01", all(abs(mb - 1) < 0.01))
d2 <- sapply(c(200, 400, 600, 800), function(dd) {
  x <- run_cml(mod, events = tki("IM", dd / ifelse(dd > 400, 2, 1), ifelse(dd > 400, 0.5, 1), 0, 365), years = 1)
  x$IS[nrow(x)] })
add("Structural", "S7", "imatinib dose-response monotone (IS at 12 mo, 200-800 mg)", paste(f3(d2), collapse = " > "),
    "strictly decreasing", all(diff(d2) < 0))
t3 <- run_cml(mod, "Imatinib 400 mg QD", 5, list(FR0 = 1e-2))
rf2 <- t3$RFRAC[which.min(abs(t3$time - 730))]
add("Structural", "S8", "T315I subclone (1 % of LSC) selected by imatinib",
    paste0("T315I share 2 y ", f3(rf2), ", IS 5 y ", f3(tail(t3$IS, 1)), " %"), "share > 0.5 and IS > 10 % at 5 y",
    rf2 > 0.5 && tail(t3$IS, 1) > 10)
t4 <- run_cml(mod, "Imatinib 400 mg QD", 8, list(FR0 = 1e-4))
cat(sprintf("  note: T315I at 1e-4 in the typical patient: IS %.3g %% at 8 y (held by the immune window)\n", tail(t4$IS, 1)))

## ------------------------------------------------------------------ P ----
ss <- function(drug, dose, ii, days = 14) {
  x <- mrgsim(mod, events = tki(drug, dose, ii, 0, days), end = days, delta = 1 / 96) %>% as.data.frame()
  C <- x[[c(IM = "CIM", NIL = "CNIL", DAS = "CDAS", ASC = "CASC")[[drug]]]]
  last <- x$time > days - 1 - 1e-9 & x$time <= days - 1 + ii
  list(cmax = max(C[last]) * 1000, cmin = min(C[last]) * 1000, auc = mean(C[last]) * 1000 * 24 * ii)
}
thalf <- function(drug) { p <- as.list(param(mod)); log(2) * p[[paste0("V_", drug)]] / p[[paste0("CL_", drug)]] }
im <- ss("IM", 400, 1)
add("PK", "P1", "imatinib 400 mg QD trough at steady state (ng/mL)", f3(im$cmin),
    "979 +/- 30 % (IRIS day-29 mean, Larson 2008)", abs(im$cmin / 979 - 1) < 0.3)
add("PK", "P2", "imatinib terminal t1/2 (h)", f3(thalf("IM")), "~18 h (12-22)", thalf("IM") > 12 && thalf("IM") < 22)
n4 <- ss("NIL", 400, 0.5); n3 <- ss("NIL", 300, 0.5)
add("PK", "P3", "nilotinib 400 mg BID Cmin (ng/mL)", f3(n4$cmin), "1025 +/- 30 %", abs(n4$cmin / 1025 - 1) < 0.3)
add("PK", "P4", "nilotinib 400 mg BID Cmax (ng/mL)", f3(n4$cmax), "2161 +/- 30 %", abs(n4$cmax / 2161 - 1) < 0.3)
add("PK", "P5", "nilotinib exposure 400 BID / 300 BID", f3(n4$auc / n3$auc), "1.115 +/- 0.05 (Larson 2012)",
    abs(n4$auc / n3$auc - 1.115) < 0.05)
add("PK", "P6", "dasatinib terminal t1/2 (h)", f3(thalf("DAS")), "3-4 h (+/-0.5)", thalf("DAS") > 2.5 && thalf("DAS") < 4.5)
add("PK", "P7", "asciminib terminal t1/2 (h)", f3(thalf("ASC")), "7-15 h", thalf("ASC") >= 7 && thalf("ASC") <= 15)
a40 <- ss("ASC", 40, 0.5); a80 <- ss("ASC", 80, 1)
add("PK", "P8", "asciminib 40 BID vs 80 QD daily AUC ratio", f3(2 * a40$auc / a80$auc), "~1 (Combes 2022)",
    abs(2 * a40$auc / a80$auc - 1) < 0.05)

## ------------------------------------------------------------------ VP ----
cat("\n-- virtual-population runs (N =", N, ") --\n")
vp <- make_vp(mod, N, omega = om)
TD <- function(drug) setNames(disc_time(vp$UDISC, drug), vp$ID)
runarm <- function(drug, dose, ii, years, disc = drug, m = mod, pop = vp)
  vp_metrics(vp_run(m, pop, tki(drug, dose, ii, 0, years * 365), years), setNames(disc_time(pop$UDISC, disc), pop$ID))
IM5  <- runarm("IM", 400, 1, 5)
NIL5 <- runarm("NIL", 300, 0.5, 5)
DAS5 <- runarm("DAS", 100, 1, 5)
IMD5 <- runarm("IM", 400, 1, 5, disc = "IM_DAS")
ASC1 <- runarm("ASC", 80, 1, 1, disc = "ASC")
N4   <- runarm("NIL", 400, 0.5, 1)
I8   <- runarm("IM", 400, 0.5, 1)
I4u  <- vp_metrics(vp_run(mod, vp, tki("IM", 400, 1, 0, 5 * 365), 5))        # on-treatment, no dropout
tfr  <- vp_tfr(mod, vp, "IM", 400, 1, years_on = 7, years_off = 2)
mean_ <- function(x) mean(x)

## ------------------------------------------------------------------ A ----
A <- list(
  list("A1", "ENESTnd imatinib BCR-ABL <=10 % at 3 mo", mean_(IM5$EMR3), 0.67),
  list("A2", "ENESTnd imatinib MMR at 12 mo", mean_(IM5$MMR12), 0.22),
  list("A3", "ENESTnd imatinib MR4.5 by 5 y", mean_(IM5$MR45by5), 0.31),
  list("A4", "ENESTnd imatinib CCyR by 12 mo (IS <= 1 % proxy)", mean_(IM5$CCyR12), 0.65),
  list("A5", "ENESTnd nilotinib 300 BID MMR at 12 mo", mean_(NIL5$MMR12), 0.44),
  list("A6", "DASISION dasatinib MMR by 12 mo", mean_(DAS5$MMR12), 0.46),
  list("A7", "ASC4FIRST asciminib 80 QD MMR at week 48", mean_(ASC1$MMR48w), 0.677),
  list("A8", "EURO-SKI molecular relapse-free survival 6 mo", tfr$MRFS6, 0.61),
  list("A9", "EURO-SKI molecular relapse-free survival 24 mo", tfr$MRFS24, 0.50))
for (a in A) add("Fitted", a[[1]], a[[2]], pc(a[[3]]), paste0(pc(a[[4]]), " +/- 4 pp"), abs(a[[3]] - a[[4]]) <= 0.04)

## ------------------------------------------------------------------ H ----
ty <- run_cml(mod, "Imatinib 400 mg QD", 3, delta = 1)
tyn <- run_cml(mod, "Nilotinib 300 mg BID", 3, delta = 1)
sl <- function(o, a, b) log(o$IS[o$time == a] / o$IS[o$time == b]) / (b - a)
s1 <- sl(ty, 91, 182); s2 <- sl(ty, 365, 730); s2n <- sl(tyn, 365, 730)
add("Held-out", "H1", "typical imatinib 1st slope, ln IS 3->6 mo (/day)", f3(s1), "0.034-0.070 (Tang 0.052+/-0.018; Michor 0.05)",
    s1 >= 0.034 && s1 <= 0.070)
add("Held-out", "H2", "typical imatinib 2nd slope, ln IS 12->24 mo (/day)", f3(s2), "0.0019-0.0095 (Tang 0.0057+/-0.0038; Michor 0.008)",
    s2 >= 0.0019 && s2 <= 0.0095)
add("Held-out", "H3", "nilotinib 2nd slope slower than imatinib (Tang 0.0019 vs 0.0057)", paste(f3(s2n), "vs", f3(s2)),
    "nilotinib < imatinib", s2n < s2)
H <- list(
  list("H4", "ENESTnd nilotinib BCR-ABL <=10 % at 3 mo", mean_(NIL5$EMR3), 0.91, 0.07),
  list("H5", "ENESTnd nilotinib CCyR by 12 mo (IS <= 1 % proxy)", mean_(NIL5$CCyR12), 0.80, 0.08),
  list("H6", "ENESTnd nilotinib 400 BID MMR at 12 mo", mean_(N4$MMR12), 0.43, 0.08),
  list("H7", "DASISION imatinib MMR by 12 mo", mean_(IMD5$MMR12), 0.28, 0.08),
  list("H8", "DASISION dasatinib confirmed CCyR (IS <= 1 % at 12 mo)", mean_(DAS5$CCyR12), 0.77, 0.08),
  list("H9", "ENESTnd imatinib MMR by 5 y", mean_(IM5$MMRby5), 0.60, 0.10),
  list("H10", "ENESTnd nilotinib MMR by 5 y", mean_(NIL5$MMRby5), 0.77, 0.10),
  list("H11", "ENESTnd nilotinib MR4.5 by 5 y", mean_(NIL5$MR45by5), 0.54, 0.10),
  list("H12", "DASISION dasatinib MMR by 5 y", mean_(DAS5$MMRby5), 0.76, 0.10),
  list("H13", "DASISION dasatinib MR4.5 by 5 y", mean_(DAS5$MR45by5), 0.42, 0.10),
  list("H14", "DASISION imatinib MR4.5 by 5 y", mean_(IMD5$MR45by5), 0.33, 0.10),
  list("H15", "ASC4FIRST imatinib stratum MMR at week 48", mean_(IM5$MMR48w), 0.402, 0.10),
  list("H16", "TOPS imatinib 800 mg/d MMR at 12 mo", mean_(I8$MMR12), 0.46, 0.10))
for (h in H) add("Held-out", h[[1]], h[[2]], pc(h[[3]]), paste0(pc(h[[4]]), " +/- ", 100 * h[[5]], " pp"),
                 abs(h[[3]] - h[[4]]) <= h[[5]])
dd <- mean_(I8$MMR12) - mean_(IM5$MMR12)
add("Held-out", "H17", "TOPS 800 minus 400 mg MMR at 12 mo (46 vs 40 %, NS)", paste(round(100 * dd, 1), "pp"),
    "0 to +15 pp", dd >= 0 && dd <= 0.15)
wbc3 <- vp_run(mod, vp, tki("IM", 400, 1, 0, 100), 0.3, delta = 1)
chr <- mean(sapply(split(wbc3, wbc3$ID), function(x) x$WBC[x$time == 91] < 10))
add("Held-out", "H18", "complete haematologic response (WBC < 10) at 3 mo, imatinib", pc(chr), ">= 90 % (IRIS CHR 95 %)", chr >= 0.90)
anc <- mean(I4u$ANCmin < 1.0)
add("Held-out", "H19", "imatinib grade 3-4 neutropenia (ANC < 1.0, first 6 mo)", pc(anc), "5-30 % (IRIS 14 %, DASISION 20 %)",
    anc >= 0.05 && anc <= 0.30)
des <- vp_destiny(mod, vp, "IM", 400, 1, 4)
add("Held-out", "H20", "DESTINY half dose 12 mo, recurrence in MR4 cohort", pc(des$MR4), "2 % (90 % CI 0.2-4.8; band 0-8 %)",
    des$MR4 <= 0.08)
add("Held-out", "H21", "DESTINY half dose 12 mo, recurrence in MMR-not-MR4 cohort", pc(des$MMR), "19 % (90 % CI 9.5-28)",
    des$MMR >= 0.095 && des$MMR <= 0.28)
stim <- vp_tfr(mod, vp, "IM", 400, 1, years_on = 6, years_off = 1, elig_thr = 0.001, elig_years = 2)
add("Held-out", "H22", "STIM: imatinib stop after >= 2 y undetectable (IS <= 0.001 %), MRFS 12 mo",
    pc(stim$MRFS12), "41 % (95 % CI 29-52)", stim$MRFS12 >= 0.29 && stim$MRFS12 <= 0.52)
add("Held-out", "H23", "STIM: share of 12-mo relapses occurring by 6 mo",
    pc(mean(stim$per_patient$t_relapse[stim$per_patient$eligible] <= 183) /
         max(1e-9, mean(stim$per_patient$t_relapse[stim$per_patient$eligible] <= 365))), ">= 85 % (40 of 41)",
    mean(stim$per_patient$t_relapse[stim$per_patient$eligible] <= 183) /
      max(1e-9, mean(stim$per_patient$t_relapse[stim$per_patient$eligible] <= 365)) >= 0.85)
noimm <- vp_tfr(param(mod, MZ = 0), vp, "IM", 400, 1, years_on = 7, years_off = 2)
add("Held-out", "H24", "without immune control, TFR fails (Hahnel 2020)", pc(noimm$MRFS24), "< 15 % MRFS at 24 mo",
    noimm$MRFS24 < 0.15)
vpT <- vp; vpT$FR0 <- 1
dT <- vp_run(mod, vpT, tki("ASC", 200, 0.5, 0, 2 * 365), 2)
v315 <- mean(sapply(split(dT, dT$ID), function(x) any(x$IS[x$time > 0 & x$time <= 672] <= 0.1)))
add("Held-out", "H25", "T315I (all LSC mutant): asciminib 200 BID MMR by 96 wk", pc(v315),
    "~48 % (Cortes 2024; band 30-65 %)", v315 >= 0.30 && v315 <= 0.65)
dI <- vp_run(mod, vpT, tki("IM", 400, 1, 0, 365), 1)
vI <- mean(sapply(split(dI, dI$ID), function(x) any(x$IS[x$time > 0] <= 10)))
add("Held-out", "H26", "T315I (all LSC mutant): imatinib gives no EMR within 1 y", pc(vI), "< 5 %", vI < 0.05)

res <- do.call(rbind, R)
write.csv(res, "cml_validation_results.csv", row.names = FALSE)
cat("\n"); print(res %>% group_by(group) %>% summarise(pass = sum(pass), n = n()))
cat(sprintf("TOTAL %d / %d\n", sum(res$pass), nrow(res)))
