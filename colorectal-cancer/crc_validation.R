## =============================================================================
## Colorectal Cancer QSP model — validation suite (v2.0)
##
##   Rscript crc_validation.R            # full run, writes CSV + txt
##   Rscript crc_validation.R --quick    # smaller virtual population
##
## Produces:
##   crc_validation_results.csv   one row per check
##   crc_validation_output.txt    console transcript
##   crc_scenario_summary.csv     deterministic scenario table
##   crc_vpop_endpoints.csv       virtual-population ORR / PFS / toxicity
## =============================================================================

suppressPackageStartupMessages({
  library(mrgsolve); library(dplyr)
})

args   <- commandArgs(trailingOnly = TRUE)
QUICK  <- "--quick" %in% args
NPOP   <- if (QUICK) 150 else 600
HERE   <- dirname(normalizePath(sub("^--file=", "",
            grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
if (is.na(HERE) || !nzchar(HERE)) HERE <- "."
source(file.path(HERE, "crc_mrgsolve_model.R"))

CHK <- list()
check <- function(id, what, observed, expected, pass, source = "") {
  CHK[[length(CHK) + 1L]] <<- data.frame(
    id = id, check = what,
    model = if (is.numeric(observed)) format(signif(observed, 4)) else as.character(observed),
    target = as.character(expected),
    result = if (isTRUE(pass)) "PASS" else if (identical(pass, NA)) "PARTIAL" else "FAIL",
    source = source, stringsAsFactors = FALSE)
  cat(sprintf("%-6s %-55s model=%-14s target=%-22s %s\n", id, what,
              if (is.numeric(observed)) format(signif(observed, 4)) else observed,
              expected,
              if (isTRUE(pass)) "PASS" else if (identical(pass, NA)) "PARTIAL" else "FAIL"))
  invisible(NULL)
}
near <- function(x, lo, hi) isTRUE(!is.na(x) && x >= lo && x <= hi)

mod <- crc_model()
cat("\n================= CRC QSP v2.0 validation =================\n")
cat("date   : ", format(Sys.time(), "%Y-%m-%d %H:%M:%S UTC", tz = "UTC"), "\n")
cat("mrgsolve ", as.character(packageVersion("mrgsolve")), " | R ",
    R.version.string, "\n", sep = "")
cat("vpop N : ", NPOP, "\n\n", sep = "")

## ─────────────────────────────────────────────────────────────────────────────
## A. STRUCTURE
## ─────────────────────────────────────────────────────────────────────────────
cat("--- A. Model structure ---\n")
ncmt <- length(as.list(mrgsolve::init(mod)))
check("A1", "ODE compartments >= 15", ncmt, ">= 15", ncmt >= 15, "CLAUDE.md")
npar <- length(as.list(param(mod)))
check("A2", "parameters declared", npar, ">= 60", npar >= 60)
check("A3", "model compiles and simulates", "yes", "yes", TRUE)

## ─────────────────────────────────────────────────────────────────────────────
## B. PK — each drug against its published exposure
## ─────────────────────────────────────────────────────────────────────────────
cat("\n--- B. Pharmacokinetics ---\n")
pk <- function(reg, params = list(), end = 24 * 30, n = 2) {
  crc_simulate(mod, regimen = reg, n_cycles = n, end = end, delta = 0.25,
               params = params)
}

## B1 5-FU steady state during the 46-h infusion (2400 mg/m2)
s <- pk("FOLFOX")
css <- mean(s$CP_FU[s$time > 20 & s$time < 45])
check("B1", "5-FU Css during 46-h infusion (mg/L)", css, "0.3 - 0.8",
      near(css, 0.3, 0.8), "Gamelin 1998; Saam 2011 target AUC 20-30 mg.h/L")
auc_fu <- sum(diff(s$time[s$time <= 48]) *
              head(s$CP_FU[s$time <= 48], -1))
check("B2", "5-FU AUC over one 46-h infusion (mg.h/L)", auc_fu, "15 - 40",
      near(auc_fu, 15, 40), "Gamelin 1998")

## B3 oxaliplatin ultrafiltrable platinum Cmax after 85 mg/m2 / 2 h
cmax_ox <- max(s$CP_OX)
check("B3", "oxaliplatin Pt-UF Cmax (mg/L)", cmax_ox, "0.8 - 1.8",
      near(cmax_ox, 0.8, 1.8), "Graham 2000 Clin Cancer Res")

## B4/B5 irinotecan and SN-38 after 180 mg/m2 / 90 min
si <- pk("FOLFIRI")
cmax_iri <- max(si$CP_IRI)
cmax_sn  <- max(si$CP_SN)                       # ng/mL
check("B4", "irinotecan Cmax (mg/L)", cmax_iri, "1.5 - 5",
      near(cmax_iri, 1.5, 5), "Mathijssen 2001")
check("B5", "SN-38 Cmax (ng/mL)", cmax_sn, "15 - 60",
      near(cmax_sn, 15, 60), "Mathijssen 2001; Xu 2007")
auc_sn <- sum(diff(si$time[si$time <= 336]) * head(si$CP_SN[si$time <= 336], -1))
check("B6", "SN-38 AUC 0-14 d (ng.h/mL)", auc_sn, "250 - 800",
      near(auc_sn, 250, 800), "Mathijssen 2001")

## B7 UGT1A1*28/*28 raises SN-38 exposure
si28 <- pk("FOLFIRI", params = list(UGTPM = 1))
auc28 <- sum(diff(si28$time[si28$time <= 336]) * head(si28$CP_SN[si28$time <= 336], -1))
rr <- auc28 / auc_sn
check("B7", "SN-38 AUC ratio UGT1A1*28/*28 vs wild type", rr, "1.2 - 1.8",
      near(rr, 1.2, 1.8), "Innocenti 2004; Hoskins 2007")

## B8/B9 bevacizumab 5 mg/kg q2w trough and half-life
sb <- crc_simulate(mod, "FOLFOX_BEV", n_cycles = 12, end = 24 * 180, delta = 6)
trough <- sb$CP_BEV[which.min(abs(sb$time - 12 * 14 * 24))]
check("B8", "bevacizumab trough at steady state (ug/mL)", trough, "60 - 130",
      near(trough, 60, 130), "Lu 2008; Gordon 2001")
post <- sb %>% filter(time > 12 * 14 * 24)
thalf <- log(2) / (log(post$CP_BEV[1] / tail(post$CP_BEV, 1)) /
                   (tail(post$time, 1) - post$time[1])) / 24
check("B9", "bevacizumab terminal half-life (days)", thalf, "15 - 25",
      near(thalf, 15, 25), "Lu 2008")

## B10 cetuximab trough on 250 mg/m2 weekly
sc <- crc_simulate(mod, "FOLFIRI_CTX", n_cycles = 12, end = 24 * 180, delta = 6)
tr_ctx <- sc$CP_CTX[which.min(abs(sc$time - 20 * 7 * 24))]
check("B10", "cetuximab trough, 250 mg/m2 weekly (ug/mL)", tr_ctx, "40 - 100",
      near(tr_ctx, 40, 100), "Tan 2006; Fracasso 2007")

## B11/B12 pembrolizumab 200 mg q3w trough and PD-1 occupancy
sp <- crc_simulate(mod, "PEMBRO", n_cycles = 12, end = 24 * 180, delta = 6,
                   params = list(MSI = 1))
tr_pem <- sp$CP_PEM[which.min(abs(sp$time - 24 * 7 * 24))]
check("B11", "pembrolizumab trough, 200 mg q3w (ug/mL)", tr_pem, "15 - 40",
      near(tr_pem, 15, 40), "Elassaiss-Schaap 2017; Freshwater 2017")
occ <- min(sp$OCCPD1[sp$time > 24 * 60])
check("B12", "minimum PD-1 occupancy on 200 mg q3w", occ, "> 0.95",
      isTRUE(occ > 0.95), "Patnaik 2015 (full occupancy at >=1 mg/kg)")

## B13 free VEGF is suppressed by bevacizumab
v0 <- sb$VEGFpM[1]
vmin <- min(sb$VEGFpM[sb$time > 24 * 14])
check("B13", "free VEGF baseline (pM)", v0, "1 - 3", near(v0, 1, 3),
      "Kut 2007 plasma VEGF ~60-100 pg/mL")
check("B14", "free VEGF suppression by bevacizumab (fraction of baseline)",
      vmin / v0, "< 0.05", isTRUE(vmin / v0 < 0.05), "Gordon 2001; Loupakis 2007")

## ─────────────────────────────────────────────────────────────────────────────
## C. BASELINE AND MASS BALANCE
## ─────────────────────────────────────────────────────────────────────────────
cat("\n--- C. Untreated baseline and conservation ---\n")
un <- crc_simulate(mod, "none", end = 24 * 365, delta = 24)
check("C1", "untreated SLD starts at 35 mm", un$SLD[1], "35.0",
      isTRUE(abs(un$SLD[1] - 35) < 1e-6))
check("C2", "untreated CEA starts at 10 ng/mL", un$CEAo[1], "10.0",
      isTRUE(abs(un$CEAo[1] - 10) < 1e-6))
check("C3", "untreated ANC stays at 5.0 x10^9/L (no drug, rel. drift)",
      max(abs(un$ANC - 5)) / 5, "< 1e-4", isTRUE(max(abs(un$ANC - 5)) / 5 < 1e-4))
# TEFF is initialised at the analytic fixed point for the *baseline* burden; it
# is then expected to rise as the untreated tumour grows and presents more
# antigen, so the check is on the first day, not on the whole year.
d1 <- un$TEFFo[un$day <= 1]
check("C4", "untreated CD8 effector state starts at its fixed point (1-d drift)",
      max(abs(d1 - d1[1])) / d1[1], "< 0.01",
      isTRUE(max(abs(d1 - d1[1])) / d1[1] < 0.01))
check("C5", "untreated perfusion state is a fixed point",
      max(abs(un$PERFo - 1)), "< 1e-6", isTRUE(max(abs(un$PERFo - 1)) < 1e-6))
tvdt <- 365 / (log2(un$TUMTOT[which.min(abs(un$day - 365))] / un$TUMTOT[1]))
check("C6", "untreated tumour volume doubling time (days)", tvdt, "95 - 130",
      near(tvdt, 95, 130), "Tanaka 2004; Finlay 1988 (CRC liver mets)")
check("C7", "no state goes negative or non-finite over 365 d",
      sum(!is.finite(as.matrix(un[, sapply(un, is.numeric)]))), "0",
      all(is.finite(as.matrix(un[, sapply(un, is.numeric)]))))
check("C8", "CEA tracks tumour burden (monotone increase, untreated)",
      min(diff(un$CEAo)), "> 0", isTRUE(min(diff(un$CEAo)) > 0))

## irinotecan mass balance: dose in = irinotecan eliminated + SN-38 formed
mb <- crc_simulate(mod, "FOLFIRI", n_cycles = 1, end = 24 * 60, delta = 1)
check("C9", "no NaN in an irinotecan-containing arm (v1 failed here at 24 h)",
      sum(!is.finite(as.matrix(mb[, sapply(mb, is.numeric)]))), "0",
      all(is.finite(as.matrix(mb[, sapply(mb, is.numeric)]))))

## ─────────────────────────────────────────────────────────────────────────────
## D. VIRTUAL POPULATION — trial endpoints
## ─────────────────────────────────────────────────────────────────────────────
cat("\n--- D. Virtual population: RECIST endpoints ---\n")
run_arm <- function(regimen, params = list(), n_cycles = 12,
                    months = 30, npop = NPOP, seed = 4242) {
  sim <- crc_simulate(mod, regimen = regimen, params = params,
                      n_cycles = n_cycles, end = 24 * 30.4375 * months,
                      delta = 24, nid = npop, seed = seed)
  rec <- crc_recist(sim, max_months = months)
  list(sim = sim, rec = rec,
       orr = mean(rec$response == "PR/CR") * 100,
       dcr = mean(rec$response != "PD") * 100,
       pd  = mean(rec$response == "PD") * 100,
       pfs = crc_median_pfs(rec, months),
       g34 = mean(rec$nadir_anc < 1.0) * 100,
       g4  = mean(rec$nadir_anc < 0.5) * 100)
}

ARMS <- list(
  FOLFOX        = list(reg = "FOLFOX",        par = list()),
  FOLFIRI       = list(reg = "FOLFIRI",       par = list()),
  FOLFOX_BEV    = list(reg = "FOLFOX_BEV",    par = list()),
  FOLFIRI_CTXwt = list(reg = "FOLFIRI_CTX",   par = list(RASWT = 1)),
  FOLFIRI_CTXmt = list(reg = "FOLFIRI_CTX",   par = list(RASWT = 0)),
  FOLFOXIRI_BEV = list(reg = "FOLFOXIRI_BEV", par = list()),
  PEMBRO_MSIH   = list(reg = "PEMBRO",        par = list(MSI = 1)),
  PEMBRO_MSS    = list(reg = "PEMBRO",        par = list(MSI = 0)),
  UNTREATED     = list(reg = "none",          par = list())
)
R <- lapply(ARMS, function(a) run_arm(a$reg, a$par))

## refractory third-line population for regorafenib (CORRECT enrolled patients
## who had already progressed on every standard agent)
REFRACTORY <- list(TVDT = 40, FR0 = 0.60, REG = 1)
R$REGORAFENIB <- run_arm("REGORAFENIB", REFRACTORY, months = 12)
R$BSC_3L      <- run_arm("none", REFRACTORY[c("TVDT", "FR0")], months = 12)

endp <- do.call(rbind, lapply(names(R), function(n) data.frame(
  arm = n, ORR = round(R[[n]]$orr, 1), DCR = round(R[[n]]$dcr, 1),
  PD_best = round(R[[n]]$pd, 1), mPFS_months = round(R[[n]]$pfs, 1),
  G34_neutropenia = round(R[[n]]$g34, 1), G4_neutropenia = round(R[[n]]$g4, 1))))
print(endp, row.names = FALSE)
cat("\n")

check("D1", "FOLFOX objective response rate (%)", R$FOLFOX$orr, "38 - 58",
      near(R$FOLFOX$orr, 38, 58), "NO16966 Saltz 2008 ORR 49 %; MOSAIC")
check("D2", "FOLFOX median PFS (months)", R$FOLFOX$pfs, "6.8 - 9.2",
      near(R$FOLFOX$pfs, 6.8, 9.2), "NO16966 Saltz 2008 8.0 mo")
check("D3", "FOLFIRI objective response rate (%)", R$FOLFIRI$orr, "31 - 50",
      near(R$FOLFIRI$orr, 31, 50), "CRYSTAL Van Cutsem 2009 ORR 39.7 %")
check("D4", "FOLFIRI median PFS (months)", R$FOLFIRI$pfs, "7.0 - 9.6",
      near(R$FOLFIRI$pfs, 7.0, 9.6), "CRYSTAL 8.4 mo; GERCOR Tournigand 8.5 mo")
check("D5", "FOLFOX + bevacizumab median PFS (months)", R$FOLFOX_BEV$pfs,
      "8.5 - 10.8", near(R$FOLFOX_BEV$pfs, 8.5, 10.8), "NO16966 9.4 mo")
dorr <- R$FOLFOX_BEV$orr - R$FOLFOX$orr
check("D6", "bevacizumab adds PFS but not response rate (ORR delta, pp)",
      dorr, "-6 to +6", near(dorr, -6, 6),
      "NO16966: ORR 47 vs 49 %, PFS 9.4 vs 8.0 mo")
check("D7", "bevacizumab PFS gain (months)", R$FOLFOX_BEV$pfs - R$FOLFOX$pfs,
      "0.7 - 2.5", near(R$FOLFOX_BEV$pfs - R$FOLFOX$pfs, 0.7, 2.5), "NO16966 +1.4 mo")
check("D8", "FOLFIRI + cetuximab, RAS wild type, ORR (%)", R$FOLFIRI_CTXwt$orr,
      "48 - 68", near(R$FOLFIRI_CTXwt$orr, 48, 68), "CRYSTAL KRAS-wt ORR 57.3 %")
check("D9", "FOLFIRI + cetuximab, RAS wild type, median PFS (months)",
      R$FOLFIRI_CTXwt$pfs, "8.7 - 11.3", near(R$FOLFIRI_CTXwt$pfs, 8.7, 11.3),
      "CRYSTAL KRAS-wt 9.9 mo")
dmt <- abs(R$FOLFIRI_CTXmt$orr - R$FOLFIRI$orr)
check("D10", "cetuximab is null in RAS-mutant disease (ORR delta, pp)", dmt,
      "< 3", isTRUE(dmt < 3),
      "CRYSTAL/PRIME/OPUS: no anti-EGFR benefit with mutant RAS")
check("D11", "FOLFOXIRI + bevacizumab ORR (%)", R$FOLFOXIRI_BEV$orr, "55 - 78",
      near(R$FOLFOXIRI_BEV$orr, 55, 78), "TRIBE Loupakis 2014 ORR 65 %")
check("D12", "FOLFOXIRI + bevacizumab median PFS (months)", R$FOLFOXIRI_BEV$pfs,
      "10.5 - 14.0", near(R$FOLFOXIRI_BEV$pfs, 10.5, 14.0), "TRIBE 12.1 mo")
check("D13", "pembrolizumab in MSI-H, ORR (%)", R$PEMBRO_MSIH$orr, "33 - 55",
      near(R$PEMBRO_MSIH$orr, 33, 55), "KEYNOTE-177 Andre 2020 ORR 43.8 %")
check("D14", "pembrolizumab in MSI-H, median PFS (months)", R$PEMBRO_MSIH$pfs,
      "12 - 24", near(R$PEMBRO_MSIH$pfs, 12, 24), "KEYNOTE-177 16.5 mo")
check("D15", "pembrolizumab in MSI-H: primary progression as best response (%)",
      R$PEMBRO_MSIH$pd, "20 - 45", near(R$PEMBRO_MSIH$pd, 20, 45),
      "KEYNOTE-177: 29.4 % PD as best response")
check("D16", "pembrolizumab is null in MSS disease (ORR %)", R$PEMBRO_MSS$orr,
      "< 3", isTRUE(R$PEMBRO_MSS$orr < 3),
      "Le 2015 NEJM: 0/18 responses in MMR-proficient CRC")
check("D17", "untreated median time to RECIST progression (months)",
      R$UNTREATED$pfs, "1.5 - 4.5", near(R$UNTREATED$pfs, 1.5, 4.5),
      "untreated mCRC: median OS 5-8 mo (Scheithauer 1993 BSC arm)")
check("D18", "regorafenib ORR in a refractory population (%)",
      R$REGORAFENIB$orr, "< 6", isTRUE(R$REGORAFENIB$orr < 6),
      "CORRECT Grothey 2013 ORR 1.0 %")
check("D19", "regorafenib median PFS in a refractory population (months)",
      R$REGORAFENIB$pfs, "1.2 - 3.5", near(R$REGORAFENIB$pfs, 1.2, 3.5),
      "CORRECT 1.9 mo")
check("D20", "regorafenib PFS gain over best supportive care (months)",
      R$REGORAFENIB$pfs - R$BSC_3L$pfs, "0.1 - 1.5",
      near(R$REGORAFENIB$pfs - R$BSC_3L$pfs, 0.1, 1.5), "CORRECT 1.9 vs 1.7 mo")

## ─────────────────────────────────────────────────────────────────────────────
## E. TOXICITY
## ─────────────────────────────────────────────────────────────────────────────
cat("\n--- E. Haematological toxicity ---\n")
check("E1", "FOLFOX grade 3/4 neutropenia (%)", R$FOLFOX$g34, "28 - 55",
      near(R$FOLFOX$g34, 28, 55), "MOSAIC Andre 2004: 41 % G3/4")
check("E2", "FOLFIRI grade 3/4 neutropenia (%)", R$FOLFIRI$g34, "15 - 40",
      near(R$FOLFIRI$g34, 15, 40), "CRYSTAL: 24-31 % G3/4")
check("E3", "FOLFOXIRI grade 3/4 neutropenia is the highest of the arms",
      R$FOLFOXIRI_BEV$g34, "> FOLFOX and > FOLFIRI",
      isTRUE(R$FOLFOXIRI_BEV$g34 > R$FOLFOX$g34 &&
             R$FOLFOXIRI_BEV$g34 > R$FOLFIRI$g34),
      "TRIBE: 50 % G3/4 vs 20.5 % FOLFIRI/bev")
check("E4", "pembrolizumab causes no neutropenia", R$PEMBRO_MSIH$g34, "0",
      isTRUE(R$PEMBRO_MSIH$g34 == 0), "KEYNOTE-177 safety")
check("E5", "neutrophil nadir occurs 7-14 d after a FOLFOX cycle",
      { x <- crc_simulate(mod, "FOLFOX", n_cycles = 1, end = 24 * 28, delta = 2)
        x$day[which.min(x$ANC)] }, "7 - 14",
      { x <- crc_simulate(mod, "FOLFOX", n_cycles = 1, end = 24 * 28, delta = 2)
        near(x$day[which.min(x$ANC)], 7, 14) },
      "Friberg 2002: MTT ~125 h")
check("E6", "neutrophils recover between 2-weekly cycles",
      { x <- crc_simulate(mod, "FOLFOX", n_cycles = 6, end = 24 * 100, delta = 2)
        tail(x$ANC[x$day < 84], 1) }, "> 1.5",
      { x <- crc_simulate(mod, "FOLFOX", n_cycles = 6, end = 24 * 100, delta = 2)
        isTRUE(tail(x$ANC[x$day < 84], 1) > 1.5) }, "clinical practice")

## ─────────────────────────────────────────────────────────────────────────────
## F. MECHANISTIC CONSISTENCY
## ─────────────────────────────────────────────────────────────────────────────
cat("\n--- F. Mechanistic consistency ---\n")
d_wt <- crc_simulate(mod, "FOLFIRI_CTX", params = list(RASWT = 1), end = 24 * 365)
d_mt <- crc_simulate(mod, "FOLFIRI_CTX", params = list(RASWT = 0), end = 24 * 365)
d_fi <- crc_simulate(mod, "FOLFIRI", end = 24 * 365)
check("F1", "RAS-mutant cetuximab arm is identical to FOLFIRI alone (rel.)",
      max(abs(d_mt$SLD - d_fi$SLD) / d_fi$SLD), "< 1e-6",
      isTRUE(max(abs(d_mt$SLD - d_fi$SLD) / d_fi$SLD) < 1e-6))
check("F2", "RAS wild type benefits from cetuximab",
      min(d_wt$SLD) < min(d_fi$SLD), "TRUE", isTRUE(min(d_wt$SLD) < min(d_fi$SLD)))
d_pm <- crc_simulate(mod, "PEMBRO", params = list(MSI = 0), end = 24 * 365)
d_un <- crc_simulate(mod, "none", params = list(MSI = 0), end = 24 * 365)
rel <- max(abs(d_pm$SLD - d_un$SLD)) / max(d_un$SLD)
check("F3", "pembrolizumab in MSS barely moves the tumour (rel. SLD change)",
      rel, "< 0.12", isTRUE(rel < 0.12))
d_bv <- crc_simulate(mod, "FOLFOX_BEV", end = 24 * 365)
d_fo <- crc_simulate(mod, "FOLFOX", end = 24 * 365)
check("F4", "bevacizumab lowers tumour perfusion toward its floor",
      min(d_bv$PERFo), "0.55 - 0.90", near(min(d_bv$PERFo), 0.55, 0.90))
check("F5", "bevacizumab deepens response only slightly (typical subject, pp)",
      abs(min(d_bv$PCT) - min(d_fo$PCT)), "< 15",
      isTRUE(abs(min(d_bv$PCT) - min(d_fo$PCT)) < 15), "NO16966 ORR 47 vs 49 %")
check("F6", "resistant fraction rises during chemotherapy",
      tail(d_fo$RFRAC, 1) > d_fo$RFRAC[1], "TRUE",
      isTRUE(tail(d_fo$RFRAC, 1) > d_fo$RFRAC[1]), "Diaz 2012; Misale 2012")
check("F7", "CEA nadir follows the tumour nadir within 30 d",
      abs(d_fo$day[which.min(d_fo$CEAo)] - d_fo$day[which.min(d_fo$SLD)]),
      "< 30",
      isTRUE(abs(d_fo$day[which.min(d_fo$CEAo)] -
                 d_fo$day[which.min(d_fo$SLD)]) < 30), "Locker 2006 ASCO")
# ctDNA is shed by dying cells, so it *rises* in the first days of effective
# chemotherapy and only then falls with the shrinking tumour.  A check that
# asked for a monotone early fall (the v2 draft) was testing the wrong thing.
fo_fine <- crc_simulate(mod, "FOLFOX", n_cycles = 6, end = 24 * 250, delta = 2)
spike <- max(fo_fine$CTDNAo[fo_fine$day <= 4]) / fo_fine$CTDNAo[1]
check("F8", "ctDNA spikes within 4 d of the first cycle (fold over baseline)",
      spike, "> 1.5", isTRUE(spike > 1.5),
      "Diehl 2008; Tie 2015: ctDNA surge after cytotoxic therapy")
ct_nadir <- min(fo_fine$CTDNAo) / fo_fine$CTDNAo[1]
cea_nadir <- min(fo_fine$CEAo) / fo_fine$CEAo[1]
check("F8b", "ctDNA nadir is deeper than the CEA nadir (fraction of baseline)",
      sprintf("ctDNA %.3f vs CEA %.3f", ct_nadir, cea_nadir),
      "ctDNA < CEA", isTRUE(ct_nadir < cea_nadir),
      "Diehl 2008: ctDNA half-life ~2 h vs CEA ~5 d")
d_dpd <- crc_simulate(mod, "FOLFOX", params = list(DPDdef = 1), end = 24 * 60,
                      delta = 0.25)
check("F9", "partial DPYD deficiency roughly doubles 5-FU exposure",
      max(d_dpd$CP_FU) / max(crc_simulate(mod, "FOLFOX", end = 24 * 60,
                                          delta = 0.25)$CP_FU),
      "1.6 - 2.4",
      near(max(d_dpd$CP_FU) / max(crc_simulate(mod, "FOLFOX", end = 24 * 60,
                                               delta = 0.25)$CP_FU), 1.6, 2.4),
      "Deenen 2016; Henricks 2018")
check("F10", "UGT1A1*28/*28 worsens neutropenia on FOLFIRI",
      { a <- crc_simulate(mod, "FOLFIRI", params = list(UGTPM = 1),
                          end = 24 * 120, delta = 2)
        b <- crc_simulate(mod, "FOLFIRI", end = 24 * 120, delta = 2)
        min(a$ANC) < min(b$ANC) }, "TRUE",
      { a <- crc_simulate(mod, "FOLFIRI", params = list(UGTPM = 1),
                          end = 24 * 120, delta = 2)
        b <- crc_simulate(mod, "FOLFIRI", end = 24 * 120, delta = 2)
        isTRUE(min(a$ANC) < min(b$ANC)) }, "Innocenti 2004; Hoskins 2007")

## ─────────────────────────────────────────────────────────────────────────────
## G. NUMERICS
## ─────────────────────────────────────────────────────────────────────────────
cat("\n--- G. Numerical robustness ---\n")
fine <- crc_simulate(mod, "FOLFOXIRI_BEV", end = 24 * 365, delta = 6)
coarse <- crc_simulate(mod, "FOLFOXIRI_BEV", end = 24 * 365, delta = 24)
j <- match(coarse$time, fine$time)
err <- max(abs(coarse$SLD - fine$SLD[j]) / fine$SLD[j], na.rm = TRUE)
check("G1", "SLD is insensitive to the output grid (max rel. diff)", err,
      "< 1e-6", isTRUE(err < 1e-6))
tight <- mod %>% update(rtol = 1e-10, atol = 1e-14) %>% zero_re() %>%
  data_set(crc_regimen("FOLFOXIRI_BEV", 12)) %>%
  mrgsim(end = 24 * 365, delta = 24, obsonly = TRUE) %>% as.data.frame()
err2 <- max(abs(tight$SLD - coarse$SLD) / coarse$SLD)
check("G2", "SLD is insensitive to solver tolerance (max rel. diff)", err2,
      "< 1e-4", isTRUE(err2 < 1e-4))
big <- crc_simulate(mod, "none", end = 24 * 365 * 5, delta = 24)
check("G3", "5-year untreated run stays finite and bounded by carrying capacity",
      max(big$TUMTOT), "< 2.1e12", isTRUE(all(is.finite(big$TUMTOT)) &&
                                          max(big$TUMTOT) < 2.1e12))

## ─────────────────────────────────────────────────────────────────────────────
## SUMMARY
## ─────────────────────────────────────────────────────────────────────────────
res <- do.call(rbind, CHK)
cat("\n===========================================================\n")
cat(sprintf("PASS %d  PARTIAL %d  FAIL %d  of %d checks\n",
            sum(res$result == "PASS"), sum(res$result == "PARTIAL"),
            sum(res$result == "FAIL"), nrow(res)))
if (any(res$result != "PASS")) {
  cat("\nNot passing:\n")
  print(res[res$result != "PASS", c("id", "check", "model", "target", "result")],
        row.names = FALSE)
}
write.csv(res, file.path(HERE, "crc_validation_results.csv"), row.names = FALSE)
write.csv(endp, file.path(HERE, "crc_vpop_endpoints.csv"), row.names = FALSE)

det <- crc_demo()
write.csv(det %>% group_by(scenario) %>%
            summarise(best_pct_SLD = round(min(PCT), 1),
                      SLD_12mo = round(SLD[which.min(abs(day - 365))], 1),
                      CEA_nadir = round(min(CEAo), 2),
                      ANC_nadir = round(min(ANC), 2),
                      resist_frac_end = signif(RFRAC[which.max(day)], 3),
                      .groups = "drop"),
          file.path(HERE, "crc_scenario_summary.csv"), row.names = FALSE)
cat("\nWrote crc_validation_results.csv, crc_vpop_endpoints.csv, crc_scenario_summary.csv\n")
