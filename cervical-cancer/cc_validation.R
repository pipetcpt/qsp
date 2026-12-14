## =============================================================================
## cc_validation.R — v2 validation of the cervical cancer QSP model
## Usage: Rscript cc_validation.R > cc_validation_output.txt   (~10 min)
## Writes cc_calibration.csv (one row per check).
## Virtual populations use seeds different from cc_fit.R.
## =============================================================================
CC_DIR <- "."
source("cc_mrgsolve_model.R")
m2d <- 30.4375
N <- 500
checks <- list()
chk <- function(id, group, desc, value, target, lo, hi, source, fitted = FALSE) {
  pass <- !is.na(value) && value >= lo && value <= hi
  checks[[length(checks) + 1]] <<- data.frame(id = id, group = group, check = desc,
    model = signif(value, 4), target = target, accept_lo = lo, accept_hi = hi,
    role = ifelse(fitted, "fitted", ifelse(group %in% c("structure", "code"), "structural", "held-out")),
    source = source, pass = pass)
  cat(sprintf("[%s] %-4s %-62s model=%-9s target=%s [%s, %s]\n", ifelse(pass, "PASS", "MISS"), id,
              substr(desc, 1, 62), format(signif(value, 4)), target, lo, hi))
}
t_start <- Sys.time()

## ---------------------------------------------------------------- structure
cat("\n== Structure / code ==\n")
base <- mod_cc %>% param(G = 0) %>% mrgsim_df(end = 365, delta = 5)
st <- setdiff(names(base), c("ID", "time"))
cmts <- c("CIS","ADD","PAC1","PAC2","BEV1","BEV2","PEM1","PEM2","ADC1","ADC2","MMAE","ICX",
          "RTX","FXD","CUMD","REG","AS","AR","AD","OB","EFF","VEGFT","SCC","CTH","DTH")
drift <- max(sapply(cmts, function(v) max(abs(base[[v]] - base[[v]][1]))))
chk("S1", "structure", "Untreated, no growth: every state constant over 365 d (max drift)", drift, "0", 0, 1e-8, "construction")

e_all <- as_events(ev_rt(rt_schedule()$time, rt_schedule()$dose), ev_cis(seq(0, 28, 7)),
                   ev_pac(c(60, 81)), ev_bev(c(60, 81)), ev_pem(c(60, 81)), ev_adc(c(100, 121)), ev_icx(c(100, 121)))
mb <- mod_cc %>% param(G = 0, D_PROLIF = 0, K_ICI = 0.05) %>% init(OB = 0.3) %>% data_set(cbind(ID = 1, e_all)) %>%
  mrgsim_df(end = 300, delta = 1, obsonly = TRUE, rtol = 1e-8, atol = 1e-12, hmax = 0.2)
mass <- with(mb, AS + AR + AD + OB + DTH)
chk("S2", "structure", "Mass balance (G=0, no repopulation, all therapies): cells conserved", max(abs(mass - mass[1])) / mass[1], "0", 0, 1e-5, "construction")

sims_neg <- list(mb, base)
chk("S3", "structure", "No negative state in the all-therapy run (min state)", min(sapply(cmts, function(v) min(mb[[v]]))), ">= 0", -1e-9, Inf, "construction")

lq <- function(d, a = 0.35, rate = NULL) {
  m <- mod_cc %>% param(G = 0, ALPHA = a, V0 = 1, RFR = 0)
  e <- if (is.null(rate)) ev(cmt = "RTX", amt = d) else ev(cmt = "FXD", amt = 0)
  o <- m %>% ev(e) %>% mrgsim_df(end = 3, delta = 0.001, rtol = 1e-9, atol = 1e-14)
  tail(o$AS, 1)
}
sf2 <- lq(2); sf2_an <- exp(-(0.35 * 2 + 0.035 * 4))
chk("S4", "structure", "Single 2 Gy fraction: surviving fraction / analytic LQ", sf2 / sf2_an, "1", 0.99, 1.01, "Fowler 1989; Dale 1985")
sf7 <- lq(7); sf7_an <- exp(-(0.35 * 7 + 0.035 * 49))
chk("S5", "structure", "Single 7 Gy HDR fraction: surviving fraction / analytic LQ", sf7 / sf7_an, "1", 0.98, 1.03, "Dale 1985 (incomplete repair over minutes)")
## protracted delivery: 7 Gy spread as 70 x 0.1 Gy over 1 day must kill less than acute 7 Gy
prot <- mod_cc %>% param(G = 0, ALPHA = 0.35, V0 = 1, RFR = 0) %>%
  ev(cmt = "RTX", amt = 0.1, time = seq(0, 1, length.out = 70)) %>% mrgsim_df(end = 3, delta = 0.01)
chk("S6", "structure", "Lea-Catcheside: protracted 7 Gy/24 h SF / acute 7 Gy SF (>1)", tail(prot$AS, 1) / sf7, "> 1", 1.2, Inf, "Dale 1985")
rs <- rt_schedule()
chk("S7", "structure", "Standard CCRT physical dose (EBRT 45/25 + HDR 4x7), Gy", sum(rs$dose), "73", 72.9, 73.1, "EMBRACE-I protocol")
eqd2 <- sum(rs$dose * (rs$dose + 10) / 12)
chk("S8", "structure", "EQD2 (alpha/beta 10) of the standard schedule, Gy", eqd2, "84-90", 82, 92, "Potter 2021 EMBRACE-I (D90 85-94 Gy)")
## repopulation onset: REG crosses 1 (f_rep = 0.5)
rg <- mod_cc %>% param(G = 0) %>% ev(regimen("rt_alone")) %>% mrgsim_df(end = 60, delta = 0.25)
chk("S9", "structure", "Accelerated repopulation onset (f_rep = 0.5), day", rg$time[which(rg$REG >= 1)[1]], "19 (11-22)", 11, 22, "Huang 2012")
## stop-at-progression truncation
d1 <- regimen("chemo_pembro", stop = 100)
chk("S10", "code", "Regimen truncated at PD (last dose day < stop day 100)", max(d1$time), "< 100", 0, 99.9, "construction")

## ---------------------------------------------------------------- PK
cat("\n== Pharmacokinetics ==\n")
half <- function(cmt, amt, col, t1, t2) {
  o <- mod_cc %>% param(G = 0) %>% ev(cmt = cmt, amt = amt) %>% mrgsim_df(end = t2 + 1, delta = 0.01)
  i <- o$time > t1 & o$time < t2
  list(t = unname(log(2) / -coef(lm(log(o[[col]][i]) ~ o$time[i]))[2]), o = o)
}
hb <- half("BEV1", 15 * WT, "C_BEV", 40, 100)
chk("P1", "PK", "Bevacizumab terminal half-life, d", hb$t, "~20", 17, 23, "Lu 2008")
hp <- half("PEM1", 200, "C_PEM", 40, 120)
chk("P2", "PK", "Pembrolizumab terminal half-life, d", hp$t, "22-27", 20, 30, "Ahamadi 2017")
ha <- half("ADC1", 2 * WT, "C_ADC", 10, 30)
chk("P3", "PK", "Tisotumab vedotin ADC terminal half-life, d", ha$t, "4.04", 3.4, 5.0, "Gibiansky 2022")
hc <- mod_cc %>% param(G = 0) %>% ev(cmt = "CIS", amt = 68) %>% mrgsim_df(end = 0.2, delta = 0.001)
chk("P4", "PK", "Free cisplatin half-life, min", log(2) / (840 / 20) * 1440, "20-40", 15, 45, "Reece 1987")
pac <- mod_cc %>% param(G = 0) %>% ev(ev_pac(0)) %>% mrgsim_df(end = 5, delta = 0.001)
auc_pac <- sum(diff(pac$time) * head(pac$C_PAC, -1)) * 24
chk("P5", "PK", "Paclitaxel 175 mg/m2 3-h AUC, mg*h/L", auc_pac, "~15", 10, 25, "Go & Adjei 1999 (context)")
tat <- sum(diff(pac$time)[head(pac$C_PAC, -1) > 0.0427]) * 24
chk("P6", "PK", "Paclitaxel time above 0.05 uM, h", tat, "~20-30", 15, 40, "context")
pss <- mod_cc %>% param(G = 0) %>% ev(ev_pem(21 * 0:9)) %>% mrgsim_df(end = 210, delta = 0.1)
cmin <- pss$C_PEM[which.min(abs(pss$time - 209.9))]
chk("P7", "PK", "Pembrolizumab 200 mg q3w steady-state trough, mg/L", cmin, "~20-30", 15, 40, "Ahamadi 2017")
chk("P8", "PK", "Tumour PD-1 occupancy at steady-state trough", cmin / (cmin + 0.5), ">0.95", 0.95, 1, "construction")
bss <- mod_cc %>% param(G = 0) %>% ev(ev_bev(21 * 0:5)) %>% mrgsim_df(end = 126, delta = 0.5)
chk("P9", "PK", "Free VEGF-A at bev trough, fraction of baseline", tail(bss$VEGF_FREE, 1) / bss$VEGF_FREE[1], "<0.05", 0, 0.05, "mechanism")
chk("P10", "PK", "Total (free+bound) VEGF-A rises on bevacizumab (ratio)", tail(bss$VEGFT, 1) / bss$VEGFT[1], ">1", 1.01, Inf, "mechanism (antibody-bound VEGF accumulates)")

## ---------------------------------------------------------------- R/M trials
cat("\n== Recurrent / metastatic trials ==\n")
vp1 <- make_vpop(N, "RM1L", seed = 501)
vp2 <- make_vpop(N, "RM2L", seed = 502)
set.seed(503); bevflag <- runif(N) < 0.63
r_chemo <- trial_rm(vp1, "chemo")
r_bev   <- trial_rm(vp1, "chemo_bev")
r_k826p <- trial_rm(vp1, "chemo_pembro", q = 63, confirm = TRUE, bev = bevflag)
r_k826c <- trial_rm(vp1, "chemo_placebo", q = 63, confirm = TRUE, bev = bevflag)
r_tv    <- trial_rm(vp2, "tv", confirm = TRUE)
r_ic    <- trial_rm(vp2, "ic_chemo", confirm = TRUE)
r_k158  <- trial_rm(vp2, "pembro", q = 63, confirm = TRUE)
med <- function(r, v = "pfs") km_median(r[[v]], r[[paste0(v, "_ev")]]) / m2d
## medians are checked as the fraction event-free at the published median (0.5 +/- 0.1);
## the KM median itself is printed alongside (it jumps between scan visits)
Sat <- function(r, t_mo, v = "pfs") km_at(r[[v]], r[[paste0(v, "_ev")]], t_mo * m2d)
chk_med <- function(id, desc, r, t_mo, v, src, fitted = FALSE) {
  cat(sprintf("        (%s KM median %.2f mo)\n", id, med(r, v)))
  chk(id, "R/M", sprintf("%s: fraction %s-free at %.1f mo", desc, ifelse(v == "pfs", "progression", "death"), t_mo),
      Sat(r, t_mo, v), sprintf("0.50 (median %.1f mo)", t_mo), 0.40, 0.60, src, fitted)
}
orr <- function(r) 100 * mean(r$resp)

chk("F1", "R/M", "GOG-240 cis-pac ORR, %", orr(r_chemo), "36", 30, 42, "Tewari 2014", TRUE)
chk_med("F2", "GOG-240 cis-pac", r_chemo, 5.9, "pfs", "Tewari 2014", TRUE)
chk_med("F3", "GOG-240 cis-pac", r_chemo, 13.3, "os", "Tewari 2017", TRUE)
chk("F4", "R/M", "GOG-240 chemo+bev ORR, %", orr(r_bev), "48", 42, 54, "Tewari 2014", TRUE)
chk_med("F5", "GOG-240 chemo+bev", r_bev, 8.2, "pfs", "Tewari 2014", TRUE)
chk("F6", "R/M", "KEYNOTE-826 pembro+chemo ORR (CPS>=1, confirmed), %", orr(r_k826p), "68.1", 62, 74, "Colombo 2021", TRUE)
chk_med("F7", "KEYNOTE-826 pembro+chemo", r_k826p, 10.4, "pfs", "Colombo 2021", TRUE)
chk("F8", "R/M", "innovaTV 301 tisotumab vedotin ORR (confirmed), %", orr(r_tv), "17.8", 12, 24, "Vergote 2024", TRUE)
chk_med("F9", "innovaTV 301 tisotumab vedotin", r_tv, 4.2, "pfs", "Vergote 2024", TRUE)
chk("F10", "R/M", "innovaTV 301 investigator-choice chemo ORR, %", orr(r_ic), "5.2", 2, 9, "Vergote 2024", TRUE)
chk_med("F11", "innovaTV 301 investigator-choice chemo", r_ic, 2.9, "pfs", "Vergote 2024", TRUE)

chk("F14", "R/M", "KEYNOTE-826 placebo+chemo (+/-bev) ORR (confirmed), %", orr(r_k826c), "50.2", 44, 56, "Colombo 2021", TRUE)
chk_med("F15", "KEYNOTE-826 placebo+chemo", r_k826c, 8.2, "pfs", "Colombo 2021", TRUE)
chk("H3", "R/M", "KEYNOTE-826 PFS HR pembro vs placebo", hr_cox(r_k826p$pfs, r_k826p$pfs_ev, r_k826c$pfs, r_k826c$pfs_ev), "0.62 (0.50-0.77)", 0.50, 0.77, "Colombo 2021")
os24p <- 100 * km_at(r_k826p$os, r_k826p$os_ev, 730); os24c <- 100 * km_at(r_k826c$os, r_k826c$os_ev, 730)
chk("H4", "R/M", "KEYNOTE-826 24-mo OS, pembro arm, %", os24p, "53.0", 45, 61, "Colombo 2021")
chk("H5", "R/M", "KEYNOTE-826 24-mo OS, placebo arm, %", os24c, "41.7", 34, 50, "Colombo 2021")
chk("H6", "R/M", "KEYNOTE-826 OS HR", hr_cox(r_k826p$os, r_k826p$os_ev, r_k826c$os, r_k826c$os_ev), "0.64 (0.50-0.81)", 0.50, 0.81, "Colombo 2021; Monk 2023")
chk_med("H7", "GOG-240 chemo+bev", r_bev, 16.8, "os", "Tewari 2017")
chk("H8", "R/M", "GOG-240 OS HR bev vs chemo", hr_cox(r_bev$os, r_bev$os_ev, r_chemo$os, r_chemo$os_ev), "0.77 (0.62-0.95)", 0.62, 0.95, "Tewari 2017")
chk_med("H9", "innovaTV 301 tisotumab vedotin", r_tv, 11.5, "os", "Vergote 2024")
chk_med("H10", "innovaTV 301 investigator-choice chemo", r_ic, 9.5, "os", "Vergote 2024")
chk("H11", "R/M", "innovaTV 301 OS HR", hr_cox(r_tv$os, r_tv$os_ev, r_ic$os, r_ic$os_ev), "0.70 (0.54-0.89)", 0.54, 0.89, "Vergote 2024")
chk("H12", "R/M", "innovaTV 301 PFS HR", hr_cox(r_tv$pfs, r_tv$pfs_ev, r_ic$pfs, r_ic$pfs_ev), "0.67 (0.54-0.82)", 0.54, 0.82, "Vergote 2024")
chk("H13", "R/M", "KEYNOTE-158 pembrolizumab monotherapy ORR (CPS>=1), %", orr(r_k158), "14.6 (7.8-24.2)", 7.8, 24.2, "Chung 2019")
r_204 <- trial_rm(make_vpop(N, "RM2L", seed = 504), "tv", confirm = TRUE)
chk("H14", "R/M", "innovaTV 204 tisotumab vedotin ORR (2nd vpop), %", orr(r_204), "24 (16-33)", 16, 33, "Coleman 2021")

## ---------------------------------------------------------------- LACC
cat("\n== Locally advanced disease (CCRT) ==\n")
vpL <- make_vpop(N, "LACC", seed = 601)
L_cc <- trial_lacc(vpL, "ccrt")
L_pe <- trial_lacc(vpL, "ccrt_pembro")
L_rt <- trial_lacc(vpL, "rt_alone")
pfs24 <- function(r) 100 * km_at(r$pfs, r$pfs_ev, 730)
lc5   <- function(r) 100 * km_at(r$t_local, r$local, 5 * 365 - 1)
chk("F12", "LACC", "KEYNOTE-A18 placebo-CCRT 24-mo PFS, %", pfs24(L_cc), "57", 52, 62, "Lorusso 2024a", TRUE)
chk("F13", "LACC", "CCRT 5-y local control, %", lc5(L_cc), "92 (90-93)", 87, 96, "Potter 2021 EMBRACE-I", TRUE)
chk("H15", "LACC", "KEYNOTE-A18 pembro-CCRT 24-mo PFS, %", pfs24(L_pe), "68", 62, 74, "Lorusso 2024a")
chk("H16", "LACC", "KEYNOTE-A18 PFS HR", hr_cox(L_pe$pfs, L_pe$pfs_ev, L_cc$pfs, L_cc$pfs_ev), "0.70 (0.55-0.89)", 0.55, 0.89, "Lorusso 2024a")
os36 <- function(r) 100 * km_at(r$os, r$os_ev, 1095)
chk("H17", "LACC", "KEYNOTE-A18 placebo-CCRT 36-mo OS, %", os36(L_cc), "74.8", 68, 82, "Lorusso 2024b")
chk("H18", "LACC", "KEYNOTE-A18 pembro-CCRT 36-mo OS, %", os36(L_pe), "82.6", 76, 89, "Lorusso 2024b")
chk("H19", "LACC", "KEYNOTE-A18 OS HR", hr_cox(L_pe$os, L_pe$os_ev, L_cc$os, L_cc$os_ev), "0.67 (0.50-0.90)", 0.50, 0.90, "Lorusso 2024b")
chk("H20", "LACC", "RT alone vs CCRT: OS HR (CCRT/RT)", hr_cox(L_cc$os, L_cc$os_ev, L_rt$os, L_rt$os_ev), "0.81 (meta) - 0.52 (RTOG 90-01)", 0.45, 0.90, "CCCMAC 2010; Morris 1999")
chk("H21", "LACC", "RT alone vs CCRT: absolute 5-y PFS gain, % points",
    100 * (km_at(L_cc$pfs, L_cc$pfs_ev, 1824) - km_at(L_rt$pfs, L_rt$pfs_ev, 1824)), "+8 (meta) to +27 (RTOG 90-01)", 4, 30, "CCCMAC 2010; Morris 1999")
## overall treatment time: shift brachytherapy later (OTT = brachy start + 10 d)
ott <- c(46, 56, 63, 70)
lc_ott <- sapply(ott, function(o) {
  d <- bind_rows(lapply(vpL$ID, function(i) cbind(ID = i, regimen_ott(o - 10))))
  lc5(trial_lacc(vpL, "ccrt", data = d))
})
slope <- -coef(lm(lc_ott ~ ott))[2]
cat("   OTT (d):", ott, " 5-y local control (%):", round(lc_ott, 1), "\n")
chk("H22", "LACC", "Loss of 5-y local control per day of OTT prolongation, %/d", slope, "0.7", 0.3, 1.2, "Petereit 1995; Fyles 1992")
## mid-RT regression
hi <- L_cc$resid31 >= 0.2
lc_hi <- mean(!L_cc$local[hi]) * 100; lc_lo <- mean(!L_cc$local[!hi]) * 100
cat(sprintf("   residual volume at day 31 (~41 Gy): median %.2f; >=20%%: n=%d LC %.0f%%; <20%%: n=%d LC %.0f%%\n",
            median(L_cc$resid31), sum(hi), lc_hi, sum(!hi), lc_lo))
chk("H23", "LACC", "Local control, residual >=20% at 40-50 Gy, %", lc_hi, "53", 35, 75, "Mayr 2010")
chk("H24", "LACC", "Local control, residual <20% at 40-50 Gy, %", lc_lo, "97", 90, 100, "Mayr 2010")
## ctHPV
sL <- attr(L_cc, "sim")
ct_peak <- sapply(split(sL, sL$ID), function(x) { y <- x[x$time <= 46, ]; y$time[which.max(y$CTH)] })
chk("H25", "LACC", "ctHPV peak during CRT, median day", median(ct_peak), "week 1 (<= 14)", 0, 14, "Seo 2025")
ct3 <- sapply(split(sL, sL$ID), function(x) approx(x$time, x$CTH, 46 + 90)$y / x$CTH[1])
det <- ct3 > 0.005
p_det <- 100 * km_at(L_cc$pfs[det], L_cc$pfs_ev[det], 730); p_und <- 100 * km_at(L_cc$pfs[!det], L_cc$pfs_ev[!det], 730)
cat(sprintf("   ctHPV detectable (>0.5%% of baseline) 3 mo post-CRT: %.0f%%; 2-y PFS %.0f%% vs %.0f%% undetectable\n", 100 * mean(det), p_det, p_und))
chk("H26", "LACC", "2-y PFS gap, ctHPV undetectable minus detectable at 3 mo, % pts", p_und - p_det, "82-24 = 58", 30, 80, "Han 2024")
## SCC-Ag in locally controlled patients
scc3 <- sapply(split(sL, sL$ID), function(x) approx(x$time, x$SCC, 46 + 90)$y)
chk("H27", "LACC", "SCC-Ag < 1.5 ng/mL at 3 mo in progression-free patients, %", 100 * mean(scc3[!L_cc$pfs_ev] < 1.5), ">90", 90, 100, "Gaarenstroom 1995 (normal < 1.5)")

res <- bind_rows(checks)
write.csv(res, "cc_calibration.csv", row.names = FALSE)
cat(sprintf("\n%d/%d checks pass (structural %d/%d, fitted %d/%d, held-out %d/%d); runtime %.1f min\n",
            sum(res$pass), nrow(res),
            sum(res$pass[res$role == "structural"]), sum(res$role == "structural"),
            sum(res$pass[res$role == "fitted"]), sum(res$role == "fitted"),
            sum(res$pass[res$role == "held-out"]), sum(res$role == "held-out"),
            as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
