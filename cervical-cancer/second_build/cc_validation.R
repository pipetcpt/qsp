## =============================================================================
## Cervical cancer QSP v2 - validation checks
## Rscript cc_validation.R > cc_validation_output.txt   (writes cc_calibration.csv)
## =============================================================================
source("cc_mrgsolve_model.R")
options(width = 160)
N <- 400
mod <- cc_build()
chk <- list()
add <- function(id, group, what, model, target, pass, source = "") {
  chk[[length(chk) + 1]] <<- data.frame(id = id, group = group, check = what,
    model = as.character(model), target = target, pass = pass, source = source)
  cat(sprintf("[%s] %-4s %-62s model=%-18s target=%s\n", ifelse(pass, "PASS", "MISS"),
              id, what, as.character(model), target))
}
r2 <- function(x) signif(x, 3)
one <- function(ev = NULL, end = 60, delta = 0.01, ...) {
  vp <- data.frame(ID = 1, LL0 = log(40), G = (log(2)/60 + 0.006/2.5)/log(1500/40), KIM = 0.006, ...)
  cc_sim(mod, vp, ev, end = end, delta = delta)
}
auc <- function(t, y) sum(diff(t)*(head(y, -1) + tail(y, -1))/2)

cat("== Structural / code ==\n")
## S1 every scenario runs, no NaN, no negative volumes
vps <- cc_vpops(N)
res <- list(); ok <- TRUE
for (nm in names(cc_scenarios)) {
  s <- cc_scenarios[[nm]]
  sim <- cc_sim(mod, vps[[s$setting]], s$ev(), end = if (s$setting %in% c("LACC", "A18")) 1825 else 1095)
  bad <- any(!is.finite(as.matrix(sim[, c("V_TOTAL", "ANC", "SCC", "HPV", "TEF")]))) || any(sim$V_TOTAL < 0)
  ok <- ok && !bad
  res[[nm]] <- if (s$setting %in% c("LACC", "A18")) cc_lacc_endpoints(sim, vps[[s$setting]], t0 = s$t0 %||% 0)
               else cc_rm_endpoints(sim, s$scan[1] %||% 42, s$scan[2] %||% 42)
  if (nm == "ccrt") sim_ccrt <- sim
  if (nm == "untreated") sim_unt <- sim
}
add("S1", "code", "all 14 scenarios x 400 patients run; no NaN / negative state", ok, "TRUE", ok)

## S2 baseline steady state of host states (no tumour growth: G = 0, KIM = 0)
b <- one(NULL, end = 100, delta = 1, G = 0)
b$KIM <- NULL
dev <- max(abs(c(diff(range(b$ANC))/4, diff(range(b$TEF)), diff(range(b$VEGF_FREE))/b$VEGF_FREE[1],
                 diff(range(b$SCC))/b$SCC[1], diff(range(b$HPV))/b$HPV[1])))
## with G = 0 the tumour shrinks only by baseline immune kill; use KIM = 0 as well
b <- cc_sim(mod, data.frame(ID = 1, LL0 = log(40), G = 0, KIM = 0), NULL, end = 100, delta = 1)
dev <- max(abs(c(diff(range(b$ANC))/4, diff(range(b$TEF)), diff(range(b$VEGF_FREE))/b$VEGF_FREE[1],
                 diff(range(b$SCC))/b$SCC[1], diff(range(b$HPV))/b$HPV[1], diff(range(b$V_TOTAL))/40)))
add("S2", "code", "frozen tumour: every non-drug state stays at its initial value", r2(dev), "< 1e-6", dev < 1e-6)

## S3 PK mass balance: dose = CL x AUC (cisplatin, carboplatin, pembrolizumab, bevacizumab)
p <- one(cis_weekly(0, 1), end = 3, delta = 0.0005)
mb1 <- auc(p$time, p$C_CIS)*720/68
p <- one(carbo(0, 1, 5), end = 4, delta = 0.001)
auc_cb <- auc(p$time, p$C_CARB)*1440/1000      # mg*min/mL
p <- one(pembro(0, 1), end = 400, delta = 0.05)
mb3 <- auc(p$time, p$C_PEM)*0.22/200
p <- one(bev(0, 1), end = 400, delta = 0.05)
mb4 <- auc(p$time, p$C_BEV)*0.207/975
mb <- max(abs(c(mb1, mb3, mb4) - 1))
add("S3", "code", "PK mass balance CL*AUC/dose (cis, pembro, bev)", paste(r2(c(mb1, mb3, mb4)), collapse = "/"), "1 +/- 0.01", mb < 0.01)
add("P6", "PK", "carboplatin AUC after Calvert AUC5 dose (mg*min/mL)", r2(auc_cb), "5.0 +/- 0.05", abs(auc_cb - 5) < 0.05, "Calvert 1989")

## S4 exact LQ: one 2 Gy fraction with no growth, repopulation, chemo or immune effect
q <- cc_sim(mod, data.frame(ID = 1, LL0 = log(40), G = 0, KIM = 0, LREP = 0), cc_ev(0, "DR", 2), end = 1, delta = 0.001)
hf <- 0.5*40/(40 + 50); omf <- 1 - hf*(1 - 1/2.5)
pred <- 0.30*omf*2 + 0.03*omf^2*4
obs <- log(40) - log(q$N_LOCAL[nrow(q)]/1e8)
add("S4", "code", "one 2 Gy fraction: ln-kill equals alpha*d + beta*d^2 (OMF)", r2(obs), paste0(r2(pred), " +/- 0.5%"), abs(obs/pred - 1) < 0.005, "LQ (Fowler 1989)")

## S5 cumulative physical dose
add("S5", "code", "physical dose of the standard schedule (Gy)", r2(max(sim_ccrt$GY)), "45 + 28 = 73", abs(max(sim_ccrt$GY) - 73) < 0.01)

## S6 floor: viable local volume never below one clonogen (-0.5 ln tolerance)
lmin <- min(log(sim_ccrt$V_LOCAL - 0 + 1e-300))
fl <- min(sapply(split(sim_ccrt, sim_ccrt$ID), function(d) min(log(pmax(d$V_LOCAL, 1e-300)))))
add("S6", "code", "floored local volume stays >= one clonogen (ln cm3)", r2(fl), "> -18.92", fl > -18.92)

## S7 concurrency (v1 used ev_seq, which delayed 'concurrent' drugs)
p <- one(rbind(rt_schedule(), cis_weekly(), pembro_a18()), end = 3, delta = 0.1)
add("S7", "code", "pembrolizumab present on day 1 of CCRT + pembro", r2(p$C_PEM[p$time == 1]), "> 30 mg/L", p$C_PEM[p$time == 1] > 30)

cat("== Pharmacokinetics / toxicity ==\n")
p <- one(pac(0, 1), end = 21, delta = 0.005)
cmax_um <- max(p$C_PAC)/0.8539
tab <- sum(p$C_PAC > 0.05*0.8539)*0.005*24
add("P1", "PK", "paclitaxel 175 mg/m2/3 h Cmax (uM)", r2(cmax_um), "2-5", cmax_um > 2 & cmax_um < 5, "Gianni 1995")
add("P2", "PK", "paclitaxel time above 0.05 uM (h)", r2(tab), "15-35", tab > 15 & tab < 35, "Gianni 1995")
nad <- min(p$ANC); tn <- p$time[which.min(p$ANC)]
add("P3", "tox", "ANC nadir after paclitaxel 175 + 0 cis (10^9/L)", r2(nad), "0.8-2.0", nad > 0.8 & nad < 2.0, "Friberg 2002; GOG-240 G3-4 neutropenia")
add("P4", "tox", "day of ANC nadir", r2(tn), "8-12", tn >= 8 & tn <= 12, "Friberg 2002")
p <- one(pembro(0, 12), end = 252, delta = 0.1)
tr <- p$C_PEM[p$time == 231 - 0.1]
add("P5", "PK", "pembrolizumab 200 mg q3w trough at cycle 12 (mg/L)", r2(tr), "15-40", tr > 15 & tr < 40, "Ahamadi 2017")
add("P7", "PK", "PD-1 occupancy at that trough", r2(tr/(tr + 0.5)), "> 0.95", tr/(tr + 0.5) > 0.95, "Patnaik 2015 (saturation >= 1 mg/kg)")
p <- one(bev(0, 12), end = 252, delta = 0.1)
trb <- p$C_BEV[p$time == 231 - 0.1]
add("P8", "PK", "bevacizumab 15 mg/kg q3w trough at cycle 12 (mg/L)", r2(trb), "80-250", trb > 80 & trb < 250, "Lu 2008")
vs <- 1 - p$VEGF_FREE[p$time == 231 - 0.1]/p$VEGF_FREE[1]
add("P9", "PD", "free VEGF-A suppression at bevacizumab trough", r2(vs), "> 0.8", vs > 0.8, "Gordon 2001")
p <- one(tisotumab(0, 1), end = 21, delta = 0.01)
add("P10", "PK", "tisotumab vedotin ADC Cmax (mg/L)", r2(max(p$C_ADC)), "30-60", max(p$C_ADC) > 30 & max(p$C_ADC) < 60, "Gibiansky 2022 / label")
add("P11", "PK", "free MMAE Cmax (ng/mL)", r2(max(p$C_MMAE)), "2-10", max(p$C_MMAE) > 2 & max(p$C_MMAE) < 10, "Gibiansky 2022 / label")
p <- one(cis_weekly(0, 1), end = 1, delta = 0.001)
k <- coef(lm(log(C_CIS) ~ time, data = p[p$time > 0.15 & p$time < 0.5, ]))[2]
th <- log(2)/(-k)*24
add("P12", "PK", "ultrafiltrable platinum half-life after 40 mg/m2 (h)", r2(th), "0.3-1.5", th > 0.3 & th < 1.5, "Reece 1987")

cat("== Natural history ==\n")
u <- one(NULL, end = 120, delta = 1)
td <- approx(u$V_LOCAL, u$time, 80)$y
add("N1", "natural", "untreated typical tumour 40 -> 80 cm3 (days)", r2(td), "45-80", td > 45 & td < 80, "Kurosaki 2021 (assumption)")
eu <- res$untreated
add("N2", "natural", "untreated LACC: 1-year PFS (%)", r2(100*surv_at(eu$t_pfs, 365)), "< 5", surv_at(eu$t_pfs, 365) < 0.05)
scc0 <- median(sim_unt$SCC[sim_unt$time == 0])
add("N3", "biomarker", "median pretreatment SCC-Ag (ng/mL)", r2(scc0), "3-10", scc0 > 3 & scc0 < 10, "Choi 2020; Gaarenstroom 1995")

cat("== Locally advanced disease ==\n")
er <- res$rt_alone; ec <- res$ccrt; eg <- res$ccrt_gap
ea <- res$ccrt_a18; ep <- res$ccrt_pembro_a18; ei <- res$interlace
v21 <- median(sapply(split(sim_ccrt, sim_ccrt$ID), function(d) d$V_LOCAL[d$time == 21]/d$V_LOCAL[1]))
add("L1", "LACC", "median relative tumour volume after 27 Gy (day 21)", r2(v21), "0.35-0.70", v21 > 0.35 & v21 < 0.70, "van de Bunt 2006 (-46 % at 30 Gy); Huang 2010")
v35 <- median(ec$vrel_d35)
add("L2", "LACC", "median relative volume at end of EBRT (day 35)", r2(v35), "0.15-0.45", v35 > 0.15 & v35 < 0.45, "Wang 2010; Mayr 2002")
add("L3", "LACC", "complete response 3-4 months after CCRT (%)", r2(100*mean(ec$CR120)), "70-92", mean(ec$CR120) > 0.70 & mean(ec$CR120) < 0.92, "Schwarz 2007 PET CR ~70-80 %")
add("L4", "LACC", "RT alone: local/pelvic failure (%)", r2(100*mean(er$local_fail)), "28-42 (35)", mean(er$local_fail) > 0.28 & mean(er$local_fail) < 0.42, "Eifel 2004")
add("L5", "LACC", "CCRT: local/pelvic failure (%)", r2(100*mean(ec$local_fail)), "12-24 (18)", mean(ec$local_fail) > 0.12 & mean(ec$local_fail) < 0.24, "Eifel 2004")
gain <- 100*(surv_at(ec$t_pfs, 1825) - surv_at(er$t_pfs, 1825))
add("L6", "LACC", "5-y PFS gain CCRT vs RT (points)", r2(gain), "5-27 (CCCMAC 8; RTOG 27)", gain >= 5 & gain <= 27, "CCCMAC 2008; Morris 1999")
add("L7", "LACC", "5-y PFS after CCRT, RTOG-like population (%)", r2(100*surv_at(ec$t_pfs, 1825)), "55-70", surv_at(ec$t_pfs, 1825) > 0.55 & surv_at(ec$t_pfs, 1825) < 0.70, "Morris 1999 (67 %); Rose 2007")
dm <- 100*(mean(er$dist_fail) - mean(ec$dist_fail))
add("L8", "LACC", "distant failure reduction CCRT vs RT (points)", r2(dm), ">= 8 (RTOG 35 -> 20)", dm >= 8, "Eifel 2004")
lpd <- 100*(mean(eg$local_fail) - mean(ec$local_fail))/14
add("L9", "LACC", "pelvic-control loss per day of prolongation (%/d)", r2(lpd), "0.4-1.5", lpd >= 0.4 & lpd <= 1.5, "Petereit 1995")
add("L10", "LACC", "KEYNOTE-A18 CCRT arm 24-mo PFS (%)", r2(100*surv_at(ea$t_pfs, 730)), "52-62 (57)", surv_at(ea$t_pfs, 730) > 0.52 & surv_at(ea$t_pfs, 730) < 0.62, "Lorusso 2024")
add("L11", "LACC", "KEYNOTE-A18 CCRT + pembro 24-mo PFS (%)", r2(100*surv_at(ep$t_pfs, 730)), "63-73 (68)", surv_at(ep$t_pfs, 730) > 0.63 & surv_at(ep$t_pfs, 730) < 0.73, "Lorusso 2024")
hra <- hr_exp(ep$t_pfs, ea$t_pfs, 730)
add("L12", "LACC", "KEYNOTE-A18 PFS hazard ratio (to 24 mo)", r2(hra), "0.55-0.85 (0.70)", hra > 0.55 & hra < 0.85, "Lorusso 2024")
gi <- 100*(surv_at(ei$t_pfs, 1825) - surv_at(ec$t_pfs, 1825))
add("L13", "LACC", "INTERLACE 5-y PFS gain (points)", r2(gi), "3-15 (9)", gi >= 3 & gi <= 15, "McCormack 2024")
nonprog <- ec$t_pfs > 365
sccn <- mean(ec$scc_end[nonprog] < 1.5)
add("L14", "biomarker", "SCC-Ag < 1.5 ng/mL 3 months after CCRT (non-progressors, %)", r2(100*sccn), "> 80", sccn > 0.8, "Choi 2020")
hpvd <- median(sapply(split(sim_ccrt, sim_ccrt$ID), function(d) d$HPV[d$time == 60]/d$HPV[1]))
add("L15", "biomarker", "median ctHPV-DNA at end of CCRT / baseline", r2(hpvd), "< 0.1", hpvd < 0.1, "Cabel 2021; Jeannot 2021")
cat("== Recurrent / metastatic disease ==\n")
rm1 <- function(e) c(ORR = 100*mean(e$resp), mPFS = km_median(e$t_pfs)/30.44)
a <- rm1(res$tp); bb <- rm1(res$tp_bev); cc <- rm1(res$tp_bev_pem)
add("R1", "R/M", "GOG-240 TP: confirmed ORR (%)", r2(a[1]), "28-44 (36)", a[1] > 28 & a[1] < 44, "Tewari 2014")
add("R2", "R/M", "GOG-240 TP: median PFS (mo)", r2(a[2]), "4.5-7.5 (5.9)", a[2] > 4.5 & a[2] < 7.5, "Tewari 2014")
add("R3", "R/M", "GOG-240 TP + bev: ORR (%)", r2(bb[1]), "40-56 (48)", bb[1] > 40 & bb[1] < 56, "Tewari 2014")
add("R4", "R/M", "GOG-240 TP + bev: median PFS (mo)", r2(bb[2]), "7-9.5 (8.2)", bb[2] > 7 & bb[2] < 9.5, "Tewari 2014")
hb <- hr_exp(res$tp_bev$t_pfs, res$tp$t_pfs)
add("R5", "R/M", "GOG-240 PFS hazard ratio bev vs none", r2(hb), "0.55-0.80 (0.67)", hb > 0.55 & hb < 0.80, "Tewari 2014")
## KEYNOTE-826 control: placebo + TP +/- bev (63 % bev): mix S7/S8 per patient
set.seed(9); usebev <- runif(N) < 0.63
ctl <- res$tp; ctl[usebev, ] <- res$tp_bev[usebev, ]
## experimental arm: same patients, + pembrolizumab (TP+bev+pembro, or TP+pembro)
tpp <- cc_run("tp_bev_pem", mod, vps$RM1)  # bev users
sc_tp_pem <- list(label = "TP + pembro", setting = "RM1", ev = function() rbind(pac(), cis_q3w(), pembro()), scan = c(63, 63))
cc_scenarios$tp_pem <- sc_tp_pem
tpn <- cc_run("tp_pem", mod, vps$RM1)
ctl63 <- cc_rm_endpoints(cc_sim(mod, vps$RM1, rbind(pac(), cis_q3w()), end = 1095), 63, 63)
ctlb63 <- cc_rm_endpoints(cc_sim(mod, vps$RM1, rbind(pac(), cis_q3w(), bev()), end = 1095), 63, 63)
ctl <- ctl63; ctl[usebev, ] <- ctlb63[usebev, ]
exp <- tpn; exp[usebev, ] <- tpp[usebev, ]
cps <- vps$RM1$CPS1 == 1
c1 <- rm1(ctl[cps, ]); e1 <- rm1(exp[cps, ])
add("R6", "R/M", "KEYNOTE-826 control (CPS>=1): ORR (%)", r2(c1[1]), "42-58 (50.8)", c1[1] > 42 & c1[1] < 58, "Colombo 2021")
add("R7", "R/M", "KEYNOTE-826 pembro arm (CPS>=1): ORR (%)", r2(e1[1]), "60-76 (68.1)", e1[1] > 60 & e1[1] < 76, "Colombo 2021")
add("R8", "R/M", "KEYNOTE-826 control (CPS>=1): median PFS (mo)", r2(c1[2]), "6.5-10 (8.2)", c1[2] > 6.5 & c1[2] < 10, "Colombo 2021")
add("R9", "R/M", "KEYNOTE-826 pembro arm (CPS>=1): median PFS (mo)", r2(e1[2]), "8.5-12.5 (10.4)", e1[2] > 8.5 & e1[2] < 12.5, "Colombo 2021")
h1 <- hr_exp(exp$t_pfs[cps], ctl$t_pfs[cps]); h0 <- hr_exp(exp$t_pfs[!cps], ctl$t_pfs[!cps])
add("R10", "R/M", "KEYNOTE-826 PFS HR, CPS>=1", r2(h1), "0.50-0.75 (0.62)", h1 > 0.5 & h1 < 0.75, "Colombo 2021")
add("R11", "R/M", "pembrolizumab benefit smaller when CPS<1 (HR CPS<1 > HR CPS>=1)", paste(r2(h0), ">", r2(h1)), "TRUE", h0 > h1, "Colombo 2021; Monk 2023")
k158 <- rm1(res$pembro_2l[vps$RM2$CPS1 == 1, ])
add("R12", "R/M", "KEYNOTE-158 pembro 2L, CPS>=1: ORR (%)", r2(k158[1]), "8-20 (14.3)", k158[1] > 8 & k158[1] < 20, "Chung 2019")
add("R13", "R/M", "KEYNOTE-158: median PFS (mo)", r2(k158[2]), "1.5-3 (2.1)", k158[2] > 1.5 & k158[2] < 3, "Chung 2019")
tv <- rm1(res$tv_2l); ic <- rm1(res$icc_2l)
add("R14", "R/M", "innovaTV 301 tisotumab: ORR (%)", r2(tv[1]), "12-24 (17.8)", tv[1] > 12 & tv[1] < 24, "Vergote 2024")
add("R15", "R/M", "innovaTV 301 tisotumab: median PFS (mo)", r2(tv[2]), "3-5.6 (4.2)", tv[2] > 3 & tv[2] < 5.6, "Vergote 2024")
add("R16", "R/M", "innovaTV 301 chemo: ORR (%)", r2(ic[1]), "0-10 (5.2)", ic[1] >= 0 & ic[1] < 10, "Vergote 2024")
add("R17", "R/M", "innovaTV 301 chemo: median PFS (mo)", r2(ic[2]), "2-4 (2.9)", ic[2] > 2 & ic[2] < 4, "Vergote 2024")
ht <- hr_exp(res$tv_2l$t_pfs, res$icc_2l$t_pfs)
add("R18", "R/M", "innovaTV 301 PFS HR", r2(ht), "0.5-0.85 (0.67)", ht > 0.5 & ht < 0.85, "Vergote 2024")
## tisotumab effect depends on tissue factor (mechanistic expectation)
rt <- res$tv_2l$resp; tfh <- vps$RM2$TF > median(vps$RM2$TF)
add("R19", "R/M", "tisotumab ORR TF-high vs TF-low half (%)", paste(r2(100*mean(rt[tfh])), "vs", r2(100*mean(rt[!tfh]))), "high > low", mean(rt[tfh]) > mean(rt[!tfh]))

out <- do.call(rbind, chk)
write.csv(out, "cc_calibration.csv", row.names = FALSE)
cat(sprintf("\n%d/%d checks pass\n", sum(out$pass), nrow(out)))
print(table(out$group, out$pass))

## scenario summary table (also in README)
cat("\n== Scenario summary ==\n")
tab <- do.call(rbind, lapply(names(res), function(nm) cbind(scenario = cc_scenarios[[nm]]$label, round(cc_summary(res[[nm]]), 1))))
print(tab, right = FALSE)
