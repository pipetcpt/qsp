## =============================================================================
## crc_validation.R — v2 verification and calibration checks
##   Rscript crc_validation.R   (about 5 min on 4 cores)
## Writes crc_validation_output.txt, crc_validation_results.csv,
##        crc_scenario_summary.csv
## =============================================================================
source("crc_mrgsolve_model.R")
suppressPackageStartupMessages(library(parallel))
NC <- max(1, min(4, detectCores()))
NV <- 400

res <- data.frame()
chk <- function(area, target, source, model, lo, hi, unit = "") {
  pass <- is.finite(model) && model >= lo && model <= hi
  res <<- rbind(res, data.frame(area = area, target = target, source = source,
    model = signif(model, 4), accept = sprintf("%g-%g %s", lo, hi, unit),
    result = ifelse(pass, "PASS", "MISS")))
  cat(sprintf("[%s] %-58s model %-10s accept %-16s %s\n", ifelse(pass, "PASS", "MISS"),
              target, format(signif(model, 4)), sprintf("%g-%g", lo, hi), source))
}
auc <- function(t, c) sum(diff(t) * (head(c, -1) + tail(c, -1)) / 2)

cat("=== 1. Structure and untreated state ===\n")
n_ode <- length(init(crc_mod))
chk("Structure", "ODE states", "CLAUDE.md >= 15", n_ode, 15, 100)
u <- crc_sim("None", horizon = 365)
r0 <- u$R[1] / u$S[1]; r1 <- u$R[366] / u$S[366]
chk("Fixed point", "R:S ratio drift over 1 y untreated (balanced growth)", "exact", abs(r1 / r0 - 1), 0, 1e-6)
chk("Fixed point", "ANC drift over 1 y untreated", "exact", abs(u$ANC[366] - u$ANC[1]), 0, 1e-8, "x10^9/L")
chk("Fixed point", "CD8 effector drift over 1 y untreated", "exact", abs(u$TE[366] - 1), 0, 1e-8)
cea_pred <- 2 + (30 - 2) * (u$S + u$R + u$X)        # quasi-steady CEA for exponential growth
chk("Fixed point", "CEA tracks viable burden (max rel. error, 1 y)", "quasi-steady, logistic slowing", max(abs(u$CEA / cea_pred - 1)), 0, 0.03)
chk("Natural history", "Untreated volume doubling time", "Claret 2009 KL; mCRC VDT", log(2) / log(u$BURDEN[101] / u$BURDEN[1]) * 100, 55, 110, "d")

cat("\n=== 2. Pharmacokinetics (typical 1.73 m2 / 70 kg patient) ===\n")
f <- crc_sim("FOLFOX", horizon = 15, delta = 0.005)
w <- f$time <= 2
chk("PK 5-FU", "5-FU infusion AUC (Css at 24 h x 46 h)", "Kaldate 2012; Saam 2011 (median ~20)", f$C_FU[which.min(abs(f$time - 1))] * 46, 15, 25, "mg*h/L")
d_fu <- data.frame(ID = 1, time = 0, cmt = "FU", amt = 400 * 1.73, rate = 0, evid = 1)
ob <- as.data.frame(mrgsim(crc_mod, data = d_fu, end = 0.03, delta = 0.0005, obsonly = TRUE))
ob <- ob[ob$time > 0 & ob$time <= 30 / 1440, ]
chk("PK 5-FU", "5-FU half-life over 30 min after a 400 mg/m2 bolus", "fluorouracil label ~16 min", 1440 * log(2) / -coef(lm(log(C_FU) ~ time, ob))[2], 8, 25, "min")
chk("PK oxaliplatin", "Ultrafilterable Pt Cmax", "Eloxatin label 0.814", max(f$C_PT), 0.73, 0.90, "ug/mL")
chk("PK oxaliplatin", "Ultrafilterable Pt AUC 0-48 h", "label 4.25", auc(f$time[w], f$C_PT[w]) * 24, 3.8, 4.7, "ug*h/mL")
d_ox <- reg_ox(1); d_ox$ID <- 1; d_ox$evid <- 1
o1 <- as.data.frame(mrgsim(crc_mod, data = d_ox, end = 400, delta = 0.02, obsonly = TRUE))
chk("Mass balance", "Pt: CL x AUC0-inf / dose (2-cmt)", "= 1", 360 * auc(o1$time, o1$C_PT) / (85 * 1.73 * 0.491), 0.98, 1.01)
d_iri <- as.data.frame(.inf(0, "IRIC", 125 * 1.73, 1.5)); d_iri$ID <- 1; d_iri$evid <- 1
oi <- as.data.frame(mrgsim(crc_mod, data = d_iri, end = 10, delta = 0.002, obsonly = TRUE))
chk("PK irinotecan", "Irinotecan Cmax 125 mg/m2", "Camptosar label 1.66", max(oi$C_IRI), 1.5, 1.85, "ug/mL")
chk("PK irinotecan", "SN-38 Cmax 125 mg/m2", "label 26.3", max(oi$C_SN38), 22, 31, "ng/mL")
chk("PK irinotecan", "SN-38 AUC 125 mg/m2", "label 229", auc(oi$time, oi$C_SN38) * 24, 195, 265, "ng*h/mL")
oi28 <- as.data.frame(mrgsim(param(crc_mod, UGT28 = 1), data = d_iri, end = 10, delta = 0.002, obsonly = TRUE))
chk("PK irinotecan", "SN-38 AUC ratio UGT1A1*28/*28 vs *1/*1", "Innocenti 2004 (~2-fold)", auc(oi28$time, oi28$C_SN38) / auc(oi$time, oi$C_SN38), 1.5, 2.5)
b <- crc_sim("Bevacizumab", horizon = 400, delta = 0.05)
bb <- b[b$time >= 300 & b$time <= 400, ]
t12b <- log(2) / -coef(lm(log(C_BEV) ~ time, data = crc_sim("None", horizon = 1)[0, ] |> rbind(NULL) |>
  (\(z) { d <- as.data.frame(.inf(0, "BEVC", 350, 0.5)); d$ID <- 1; d$evid <- 1
          as.data.frame(mrgsim(crc_mod, data = d, end = 120, delta = 1, obsonly = TRUE)) })() |>
  subset(time >= 40 & time <= 120)))[2]
chk("PK bevacizumab", "Bevacizumab terminal t1/2", "label ~20 d", t12b, 17, 23, "d")
chk("PK bevacizumab", "Bevacizumab trough at steady state (5 mg/kg q2w)", "label/Lu 2008 ~ 80-120", min(bb$C_BEV[bb$time > 300]), 60, 140, "ug/mL")
chk("PD bevacizumab", "Free VEGF-A fraction at trough", "Presta 1997 Kd; >99 % bound", min(1 - bb$FREEVEGF), 0.99, 1)
chk("Biomarker", "Total plasma VEGF at day 28 of bevacizumab (fold of baseline)", "complex accumulation; assumption", b$VEGFT[b$time == 28] / 100, 2, 50)
cx <- crc_sim("Cetuximab", horizon = 70, delta = 0.01)
wk <- cx$time >= 56 & cx$time < 63
chk("PK cetuximab", "Cetuximab steady-state peak (250 mg/m2 weekly)", "Erbitux label 168-235", max(cx$C_CTX[wk]), 168, 235, "ug/mL")
chk("PK cetuximab", "Cetuximab steady-state trough", "label 41-85", min(cx$C_CTX[wk]), 41, 85, "ug/mL")
pm <- crc_sim("Pembrolizumab", horizon = 400, delta = 0.05)
c1 <- min(pm$C_PEM[pm$time > 20.9 & pm$time < 21]); css <- min(pm$C_PEM[pm$time > 356.9 & pm$time < 357])
chk("PK pembrolizumab", "Pembrolizumab trough accumulation (steady state / dose 1)", "label 2.1-fold", css / c1, 1.8, 2.6)
chk("PK pembrolizumab", "Pembrolizumab steady-state trough 200 mg q3w", "label/Ahamadi 2017 ~25-35", css, 20, 40, "ug/mL")
chk("PD pembrolizumab", "PD-1 occupancy at trough", "saturating at >=1 mg/kg", min(pm$PD1OCC[pm$time > 21]), 0.99, 1)
rg <- crc_sim("Regorafenib", horizon = 28, delta = 0.005)
wr <- rg$time >= 20 & rg$time < 21
chk("PK regorafenib", "Regorafenib steady-state Cmax 160 mg", "Stivarga label 3.9", max(rg$C_REG[wr]), 3.0, 4.8, "ug/mL")
chk("PK regorafenib", "Regorafenib steady-state AUC 0-24 h", "label 70.4", auc(rg$time[wr], rg$C_REG[wr]) * 24, 60, 80, "ug*h/mL")

cat("\n=== 3. Typical-patient scenarios ===\n")
scen <- list(
  S1 = list("None", list()),
  S2 = list("5-FU/LV", list()),
  S3 = list("FOLFOX", list()),
  S4 = list("FOLFIRI", list()),
  S5 = list("FOLFOX+BEV", list()),
  S6 = list("FOLFIRI+CTX", list(RAS_MUT = 0)),
  S7 = list("FOLFIRI+CTX", list(RAS_MUT = 1)),
  S8 = list("Pembrolizumab", list(MSI_H = 1)),
  S9 = list("FOLFOX", list(MSI_H = 1, SENS = 0.55)),
  S10 = list("Regorafenib", list(G0 = 0.0154, FR0 = 0.5)),
  S11 = list("FOLFIRI", list(UGT28 = 1)),
  S12 = list("FOLFOX+BEV", list(), 6))
sumtab <- bind_rows(lapply(names(scen), function(k) {
  s <- scen[[k]]; oxc <- if (length(s) > 2) s[[3]] else 52
  o <- crc_sim(s[[1]], s[[2]], horizon = 730, ox_cycles = oxc)
  e <- crc_endpoints(o$time, o$SLD, o$BURDEN)
  data.frame(scenario = k, regimen = s[[1]], modifiers = paste(names(s[[2]]), unlist(s[[2]]), sep = "=", collapse = ";"),
             ox_cycles = ifelse(grepl("FOLFOX", s[[1]]), oxc, NA),
             best_pct = round(e$best, 1), bor = e$bor, pfs_mo = round(e$pfs / 30.44, 1),
             anc_nadir = round(min(o$ANC[o$time <= 182]), 2), neuro_max = round(max(o$NEURO)),
             cea_d56 = round(o$CEA[57], 1), ctdna_d14_rel = round(o$CTDNA[15] / o$CTDNA[1], 2),
             resist_frac_end = round(o$FRES[731], 3))
}))
print(sumtab, row.names = FALSE)
write.csv(sumtab, "crc_scenario_summary.csv", row.names = FALSE)
chk("Scenario", "RAS-mutant: cetuximab adds nothing to FOLFIRI (PFS diff, mo)", "CRYSTAL RAS-mut", abs(sumtab$pfs_mo[7] - sumtab$pfs_mo[4]), 0, 0.5, "mo")
chk("Scenario", "UGT1A1*28/*28 lowers FOLFIRI ANC nadir (ratio)", "Innocenti 2004", sumtab$anc_nadir[11] / sumtab$anc_nadir[4], 0.3, 0.9)

cat("\n=== 4. Virtual-population calibration (n = ", NV, " per arm) ===\n", sep = "")
vp1 <- crc_vpop(NV, seed = 1)
vpm <- crc_vpop(NV, seed = 2, msi = 1)
vpms <- crc_vpop(NV, seed = 2, msi = 1, sens = 0.55)
vpr <- crc_vpop_refractory(NV)
jobs <- list(
  none = list(vp1, "None"), fu = list(vp1, "5-FU/LV"), fox = list(vp1, "FOLFOX"),
  firi = list(vp1, "FOLFIRI"), foxb = list(vp1, "FOLFOX+BEV"), firic = list(vp1, "FOLFIRI+CTX"),
  firib = list(vp1, "FOLFIRI+BEV"),
  firim = list(transform(vp1, RAS_MUT = 1), "FOLFIRI"), firicm = list(transform(vp1, RAS_MUT = 1), "FOLFIRI+CTX"),
  pem = list(vpm, "Pembrolizumab"), chemo_msi = list(vpms, "FOLFOX"),
  plac = list(vpr, "None", TRUE), rego = list(vpr, "Regorafenib", TRUE), ctxmono = list(vpr, "Cetuximab", TRUE))
VP <- mclapply(jobs, function(j) {
  if (length(j) > 2) crc_run_vpop(j[[1]], j[[2]], h0 = CRC_H0, gh = CRC_GH) else crc_run_vpop(j[[1]], j[[2]])
}, mc.cores = NC)
orr <- function(x) 100 * mean(x$bor %in% c("PR", "CR"))
mp  <- function(x) km_median(x$pfs, x$event) / 30.44
mos <- function(x) km_median(x$os, is.finite(x$os)) / 30.44
g34 <- function(x) 100 * mean(x$anc_nadir < 1)
dcr <- function(x) 100 * mean((x$dc8 & x$pfs > 56) | x$bor %in% c("PR", "CR"))

chk("5-FU/LV", "LV5FU2 ORR", "de Gramont 2000: 22.3 %", orr(VP$fu), 14, 30, "%")
chk("5-FU/LV", "LV5FU2 median PFS", "de Gramont 2000: 6.2 mo", mp(VP$fu), 5.0, 7.5, "mo")
chk("FOLFOX", "FOLFOX ORR", "de Gramont 2000 50.7 %; Tournigand 2004 54 %", orr(VP$fox), 44, 62, "%")
chk("FOLFOX", "FOLFOX median PFS", "de Gramont 9.0; Tournigand 8.0 mo", mp(VP$fox), 7.5, 9.8, "mo")
chk("FOLFOX", "FOLFOX PFS at 24 months", "published FOLFOX PFS curves: ~10 %", 100 * km_surv(VP$fox$pfs, VP$fox$event, 730), 3, 18, "%")
chk("FOLFIRI", "FOLFIRI ORR", "Tournigand 2004: 56 %", orr(VP$firi), 46, 64, "%")
chk("FOLFIRI", "FOLFIRI median PFS", "Tournigand 2004: 8.5 mo", mp(VP$firi), 7.2, 9.8, "mo")
chk("FOLFIRI", "FOLFIRI ORR vs CRYSTAL RAS-WT control", "Van Cutsem 2015: 38.6 %", orr(VP$firi), 30, 47, "%")
chk("Bevacizumab", "FOLFOX+BEV / FOLFOX median PFS ratio", "Saltz 2008: 9.4/8.0 = 1.18", mp(VP$foxb) / mp(VP$fox), 1.08, 1.30)
chk("Bevacizumab", "FOLFOX+BEV minus FOLFOX ORR", "Saltz 2008: 47 vs 49 % (no gain)", orr(VP$foxb) - orr(VP$fox), -5, 8, "pp")
chk("Bevacizumab", "FOLFIRI+BEV / FOLFIRI median PFS ratio", "Hurwitz 2004 IFL: 10.6/6.2 = 1.71", mp(VP$firib) / mp(VP$firi), 1.4, 2.0)
chk("Cetuximab", "FOLFIRI+CTX ORR, RAS-WT", "Van Cutsem 2015: 66.3 %", orr(VP$firic), 58, 75, "%")
chk("Cetuximab", "FOLFIRI+CTX minus FOLFIRI ORR, RAS-WT", "CRYSTAL: +27.7 pp", orr(VP$firic) - orr(VP$firi), 15, 35, "pp")
chk("Cetuximab", "FOLFIRI+CTX / FOLFIRI median PFS ratio, RAS-WT", "CRYSTAL: 11.4/8.4 = 1.36", mp(VP$firic) / mp(VP$firi), 1.15, 1.6)
chk("Cetuximab", "RAS-mutant: FOLFIRI+CTX / FOLFIRI PFS ratio", "CRYSTAL RAS-mut: no benefit", mp(VP$firicm) / mp(VP$firim), 0.95, 1.05)
chk("Cetuximab", "Cetuximab monotherapy ORR, refractory KRAS-WT", "Karapetis 2008: 12.8 %", orr(VP$ctxmono), 7, 20, "%")
chk("Cetuximab", "Cetuximab monotherapy median PFS, refractory KRAS-WT", "Karapetis 2008: 3.7 mo", mp(VP$ctxmono), 3.0, 4.5, "mo")
chk("Cetuximab", "Cetuximab monotherapy median OS, refractory KRAS-WT", "Karapetis 2008: 9.5 mo", mos(VP$ctxmono), 7.6, 11.4, "mo")
chk("Pembrolizumab", "Pembrolizumab ORR, MSI-H", "Andre 2020: 43.8 %", orr(VP$pem), 36, 52, "%")
chk("Pembrolizumab", "Pembrolizumab PD as best response, MSI-H", "Andre 2020: 29.4 %", 100 * mean(VP$pem$bor == "PD"), 20, 38, "%")
chk("Pembrolizumab", "Pembrolizumab PFS at 24 months, MSI-H", "Andre 2020: 48.3 %", 100 * km_surv(VP$pem$pfs, VP$pem$event, 730), 40, 56, "%")
chk("Pembrolizumab", "Pembrolizumab complete response, MSI-H", "Andre 2020: 11.1 %", 100 * mean(VP$pem$bor == "CR"), 6, 16, "%")
chk("Pembrolizumab", "Chemotherapy ORR, MSI-H", "Andre 2020: 33.1 %", orr(VP$chemo_msi), 25, 41, "%")
chk("Pembrolizumab", "Chemotherapy median PFS, MSI-H", "Andre 2020: 8.2 mo", mp(VP$chemo_msi), 6.8, 9.8, "mo")
chk("Pembrolizumab", "Chemotherapy PD as best response, MSI-H", "Andre 2020: 12.3 %", 100 * mean(VP$chemo_msi$bor == "PD"), 6, 20, "%")
chk("Regorafenib", "Placebo disease control, refractory", "Grothey 2013: 15 %", dcr(VP$plac), 9, 22, "%")
chk("Regorafenib", "Regorafenib disease control", "Grothey 2013: 41 %", dcr(VP$rego), 33, 50, "%")
chk("Regorafenib", "Placebo median PFS", "Grothey 2013: 1.7 mo", mp(VP$plac), 1.5, 2.0, "mo")
chk("Regorafenib", "Regorafenib median PFS", "Grothey 2013: 1.9 mo", mp(VP$rego), 1.7, 2.3, "mo")
chk("Regorafenib", "Placebo median OS", "Grothey 2013: 5.0 mo", mos(VP$plac), 4.4, 5.6, "mo")
chk("Regorafenib", "Regorafenib median OS", "Grothey 2013: 6.4 mo", mos(VP$rego), 5.6, 7.2, "mo")
chk("Toxicity", "Grade 3-4 neutropenia, LV5FU2", "de Gramont 2000: 5.3 %", g34(VP$fu), 2, 10, "%")
chk("Toxicity", "Grade 3-4 neutropenia, FOLFOX", "de Gramont 41.7 %; Tournigand 44 %", g34(VP$fox), 34, 50, "%")
chk("Toxicity", "Grade 3-4 neutropenia, FOLFIRI", "Tournigand 2004: 24 %", g34(VP$firi), 17, 31, "%")
chk("Toxicity", "Grade 3 neuropathy, FOLFOX until progression", "Tournigand 2004 FOLFOX6: 34 %", 100 * mean(VP$fox$neuro_g3), 18, 40, "%")
## MOSAIC: 12 adjuvant cycles, neuropathy grade 3 during treatment 12.4 %
vpa <- crc_vpop(NV, seed = 11)
neu12 <- unlist(mclapply(seq_len(NV), function(i) {
  o <- crc_sim("FOLFOX", list(ANC0 = vpa$ANC0[i]), horizon = 170, ox_cycles = 12)
  max(o$NEURO) >= vpa$NT[i] }, mc.cores = NC))
chk("Toxicity", "Grade 3 neuropathy after 12 cycles (adjuvant)", "Andre 2004 MOSAIC: 12.4 %", 100 * mean(neu12), 7, 18, "%")
## Biomarkers
resp <- VP$fox$bor %in% c("PR", "CR")
chk("Biomarker", "CEA at week 8 (rel.), FOLFOX responders", "falls with response (Nagai 2014)", median(VP$fox$cea_d56[resp]), 0.2, 0.8)
chk("Biomarker", "ctDNA day 14 (rel.), responders minus non-responders", "Garlan 2017: deeper early fall in responders", median(VP$fox$ctdna_d14[resp]) - median(VP$fox$ctdna_d14[!resp]), -1, -0.005)

cat("\n=== Summary ===\n")
cat(sprintf("%d / %d checks PASS\n", sum(res$result == "PASS"), nrow(res)))
print(res[res$result == "MISS", c("target", "source", "model", "accept")], row.names = FALSE)
write.csv(res, "crc_validation_results.csv", row.names = FALSE)
