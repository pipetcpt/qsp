suppressMessages({library(mrgsolve); library(dplyr)})
mod <- mread_cache("emc", project=".", file="emc_mrgsolve_model.R")
ev_chemo <- function(cycles=6) ev(amt=625, cmt="CARB_C", ii=21, addl=cycles-1) +
  ev(amt=300, cmt="PTX_C", rate=300/0.125, ii=21, addl=cycles-1)
ev_dost <- function(end_d) ev(amt=500, cmt="IO_C", ii=21, addl=3) +
  ev(amt=1000, cmt="IO_C", time=84, ii=42, addl=max(floor((end_d-84)/42),0))
ev_pembro<- function(end_d) ev(amt=200, cmt="IO_C", ii=21, addl=max(floor(end_d/21)-1,0))
ev_lenva <- function(end_d,dose=20) ev(amt=dose, cmt="LEN_G", ii=1, addl=max(end_d-1,0))
ev_megace<- function(end_d,dose=160) ev(amt=dose, cmt="PRG_G", ii=1, addl=max(end_d-1,0))
ev_ius   <- function(end_d) ev(amt=0.020, cmt="PRG_G", ii=1, addl=max(end_d-1,0))
ev_letro <- function(end_d) ev(amt=2.5, cmt="LTZ_G", ii=1, addl=max(end_d-1,0))
ev_evero <- function(end_d) ev(amt=10, cmt="EVE_G", ii=1, addl=max(end_d-1,0))
ev_none  <- ev(amt=0, cmt="CARB_C", time=0)
run <- function(e, end=730, delta=1, ...) {
  p <- list(...); m <- if(length(p)) do.call(param,c(list(mod),p)) else mod
  as.data.frame(mrgsim(m, e, end=end, delta=delta))
}
best <- function(d) min(d$Pct_change_baseline)
ttp  <- function(d) {                   # smoothed RECIST progression (21-day MA)
  k <- 21; x <- stats::filter(d$Tumor_total_mm, rep(1/k,k), sides=2)
  ok <- !is.na(x); x <- x[ok]; tt <- d$time[ok]
  nad <- cummin(x); i <- which(x >= 1.2*nad & x >= nad+5)
  if(!length(i)) NA_real_ else tt[i[1]]
}
P <- function(...) cat(sprintf(...), "\n", sep="")

P("### A. EXACT UNTREATED STEADY STATE (tumour frozen: KG_TUM=0 and KKILL_IMM=0, 5 years)")
d <- run(ev_none, 1825, KG_TUM=0, KKILL_IMM=0, MOLCLASS=2)
vs <- c("Estradiol_free","ERa_activity","PRB_expression","PI3K_activity","CD8_effector",
        "CD8_exhausted","Treg_density","MDSC_density","VEGFA_level","Microvessel_density",
        "Neoantigen_load","Antigenicity","CA125_UmL","ctDNA_VAF","ANC_10e9L","SBP_mmHg","Tumor_total_mm")
mx <- 0
for (v in vs) { r <- abs(tail(d[[v]],1)/d[[v]][1]-1); mx <- max(mx,r)
  P("  %-20s t0=%12.5f  t1825=%12.5f  |drift|=%.2e", v, d[[v]][1], tail(d[[v]],1), r) }
P("  WORST 5-YEAR DRIFT ACROSS ALL 36 STATES = %.3e", mx)

P("\n### B. TMB -> IMMUNOGENICITY (parameterised, not fitted)")
for (cl in 1:4) { d <- run(ev_none, 1, MOLCLASS=cl)
  P("  class %d  TMB=%6.1f  Immunogenicity=%.3f", cl, d$TMB_mutMb[1], d$Immunogenicity[1]) }

P("\n### C. UNTREATED NATURAL HISTORY (60 mm at diagnosis)")
for (cl in 1:4) { d <- run(ev_none, 730, MOLCLASS=cl)
  P("  class %d  d180=%6.1f  d365=%6.1f  d730=%6.1f mm", cl, d$Tumor_total_mm[181],
    d$Tumor_total_mm[366], d$Tumor_total_mm[731]) }

P("\n### D. FIRST-LINE TRIAL ANCHORS (60 mm, BMI 34, grade 2)")
for (cl in c(2,3,4)) {
  a <- run(ev_chemo(6), 730, MOLCLASS=cl)
  b <- run(ev_chemo(6)+ev_dost(730), 730, MOLCLASS=cl)
  c2<- run(ev_chemo(6)+ev_pembro(730), 730, MOLCLASS=cl)
  P("  class %d  chemo: best%%=%6.1f TTP=%4.0f d | +dostarlimab: best%%=%6.1f TTP=%4.0f d | +pembro: best%%=%6.1f TTP=%4.0f d",
    cl, best(a), ttp(a), best(b), ttp(b), best(c2), ttp(c2))
}
P("  RUBY dMMR: dostarlimab+chemo vs chemo, TTP %0.0f vs %0.0f d (ratio %.2f; trial PFS HR 0.28)",
  ttp(run(ev_chemo(6)+ev_dost(730),730,MOLCLASS=2)), ttp(run(ev_chemo(6),730,MOLCLASS=2)),
  ttp(run(ev_chemo(6),730,MOLCLASS=2))/ttp(run(ev_chemo(6)+ev_dost(730),730,MOLCLASS=2)))

P("\n### E. GARNET (dostarlimab monotherapy, ORR requires best%% <= -30)")
for (cl in c(2,3)) { d <- run(ev_dost(730),730,MOLCLASS=cl)
  P("  class %d  best%%=%6.1f  TTP=%4.0f d", cl, best(d), ttp(d)) }

P("\n### F. KEYNOTE-775 (pembrolizumab + lenvatinib, pMMR = class 3)")
k0 <- run(ev_pembro(730),730,MOLCLASS=3)
k1 <- run(ev_pembro(730)+ev_lenva(730),730,MOLCLASS=3)
k2 <- run(ev_pembro(730)+ev_lenva(730),730,MOLCLASS=3,LEN_MDSC=0,LEN_NORM=0)
P("  pembrolizumab alone                     best%%=%6.1f  TTP=%4.0f d", best(k0), ttp(k0))
P("  pembrolizumab + lenvatinib (full)       best%%=%6.1f  TTP=%4.0f d", best(k1), ttp(k1))
P("  pembro + lenvatinib, immune terms OFF   best%%=%6.1f  TTP=%4.0f d", best(k2), ttp(k2))
P("  class 4 (p53abn) pembro + lenvatinib    best%%=%6.1f  TTP=%4.0f d",
  best(run(ev_pembro(730)+ev_lenva(730),730,MOLCLASS=4)), ttp(run(ev_pembro(730)+ev_lenva(730),730,MOLCLASS=4)))

P("\n### G. IMMUNOEDITING: what ends an immune response")
for (cl in c(2,3)) { d <- run(ev_pembro(730)+ev_lenva(730),730,MOLCLASS=cl)
  P("  class %d  antigenicity d0=%.2f d180=%.2f d365=%.2f d730=%.2f", cl,
    d$Antigenicity[1], d$Antigenicity[181], d$Antigenicity[366], d$Antigenicity[731]) }
d1 <- run(ev_pembro(730)+ev_lenva(730),730,MOLCLASS=3)
d2 <- run(ev_pembro(730)+ev_lenva(730),730,MOLCLASS=3,K_EDIT=0)
P("  class 3 with immunoediting OFF: TTP %s d (vs %0.0f d with it on)",
  ifelse(is.na(ttp(d2)),"none in 730",sprintf("%0.0f",ttp(d2))), ttp(d1))

P("\n### H. HORMONAL ARMS")
le <- run(ev_letro(730)+ev_evero(730),730,ERPR_POS=1,MOLCLASS=3)
lo <- run(ev_letro(730),730,ERPR_POS=1,MOLCLASS=3)
mg <- run(ev_megace(360),360,ERPR_POS=1,MOLCLASS=3)
mt <- run(ev_megace(360),360,ERPR_POS=1,MOLCLASS=3,TAM_PULSE=1)
iu <- run(ev_ius(360),360,GRADE=1,TUM0=12,POSTMENO=0,LOCAL_IUS=1,ERPR_POS=1,MOLCLASS=3)
P("  letrozole alone            best%%=%6.1f   (trial ORR ~9%%)", best(lo))
P("  letrozole + everolimus     best%%=%6.1f   (Slomovitz 2015 ORR 32%%)", best(le))
P("  megestrol 160 mg           best%%=%6.1f   (GOG-81 ORR ~25%%)", best(mg))
P("  megestrol + tamoxifen alt  best%%=%6.1f   (GOG-153 ORR 27%%)", best(mt))
P("  LNG-IUS, grade 1, 12 mm    best%%=%6.1f   (feMMe pCR 67%% at 6 m)", best(iu))
P("  PR-B at day 180 on megestrol = %.2f (acquired resistance clock); with tamoxifen = %.2f",
  mg$PRB_expression[181], mt$PRB_expression[181])
P("  ER+ gate: letro+evero in an ER-negative tumour best%%=%6.1f (must be >= 0)",
  best(run(ev_letro(730)+ev_evero(730),730,ERPR_POS=0,MOLCLASS=3)))

P("\n### I. POLEmut DE-ESCALATION (adjuvant, 8 mm micrometastatic, 3 years)")
P("  no adjuvant chemotherapy  3-y burden = %.2f mm", tail(run(ev_none,1095,MOLCLASS=1,TUM0=8)$Tumor_total_mm,1))
P("  carboplatin-paclitaxel x6 3-y burden = %.2f mm", tail(run(ev_chemo(6),1095,MOLCLASS=1,TUM0=8)$Tumor_total_mm,1))
P("  same comparison in p53abn: %.1f vs %.1f mm",
  tail(run(ev_none,1095,MOLCLASS=4,TUM0=8)$Tumor_total_mm,1),
  tail(run(ev_chemo(6),1095,MOLCLASS=4,TUM0=8)$Tumor_total_mm,1))

P("\n### J. PK / TOXICITY")
d <- run(ev_chemo(1)+ev_pembro(100)+ev_lenva(100)+ev_letro(100)+ev_evero(100), 100, delta=0.01, MOLCLASS=3)
pp <- mod@param@data
P("  carboplatin Cmax=%.1f mg/L, AUC = dose/CL = %.1f mg*h/L (Calvert target for AUC 5 = 83.3)",
  max(d$Carboplatin_conc), 625/pp$CL_CARB*24)
P("  paclitaxel  Cmax=%.2f mg/L (3-h infusion; reported clinical Cmax 3-6 mg/L), time>0.05 mg/L = %.1f h",
  max(d$Paclitaxel_conc), sum(d$Paclitaxel_conc > 0.05)*0.01*24)
P("  anti-PD-1   Cmax=%.1f mg/L, Ctrough(d21)=%.1f mg/L, PD-1 blockade at trough = %.3f",
  max(d$AntiPD1_conc), d$AntiPD1_conc[2101], d$PD1_blockade[2101])
P("  lenvatinib  Css=%.3f mg/L, VEGFR-2 inhibition=%.2f, SBP day 100 = %.0f mmHg (trial dSBP ~+15)",
  d$Lenvatinib_conc[9999], d$VEGFR2_inhibition[9999], d$SBP_mmHg[9999])
P("  letrozole   Css=%.3f mg/L -> aromatase inhibition %.3f; everolimus Css=%.4f mg/L -> mTORC1 %.3f",
  d$Letrozole_conc[9999], pp$EMAX_LTZ*d$Letrozole_conc[9999]/(pp$IC50_LTZ+d$Letrozole_conc[9999]),
  d$Everolimus_conc[9999], pp$EMAX_EVE*d$Everolimus_conc[9999]/(pp$IC50_EVE+d$Everolimus_conc[9999]))
ch <- run(ev_chemo(6),730,MOLCLASS=3)
P("  ANC nadir on carboplatin-paclitaxel = %.2f x10^9/L at day %.0f (grade %s)",
  min(ch$ANC_10e9L), ch$time[which.min(ch$ANC_10e9L)],
  ifelse(min(ch$ANC_10e9L)<0.5,"4",ifelse(min(ch$ANC_10e9L)<1.0,"3",ifelse(min(ch$ANC_10e9L)<1.5,"2","1"))))

P("\n### K. SPECIAL GATES")
P("  trastuzumab in HER2-normal tumour, delta best%% = %.3f (must be 0)",
  best(run(ev_chemo(6),730,MOLCLASS=4,HER2_AMP=0,HER2_TX=1)) - best(run(ev_chemo(6),730,MOLCLASS=4)))
P("  trastuzumab in HER2-amplified serous: best%% %.1f -> %.1f",
  best(run(ev_chemo(6),730,MOLCLASS=4,HER2_AMP=1,HER2_TX=0)),
  best(run(ev_chemo(6),730,MOLCLASS=4,HER2_AMP=1,HER2_TX=1)))
P("  B2M loss in dMMR under dostarlimab+chemo: best%% %.1f -> %.1f",
  best(run(ev_chemo(6)+ev_dost(730),730,MOLCLASS=2)),
  best(run(ev_chemo(6)+ev_dost(730),730,MOLCLASS=2,B2M_LOSS=1)))
P("  obesity penalty, dostarlimab+chemo dMMR at BMI 22 vs 45: best%% %.1f vs %.1f",
  best(run(ev_chemo(6)+ev_dost(730),730,MOLCLASS=2,BMI=22)),
  best(run(ev_chemo(6)+ev_dost(730),730,MOLCLASS=2,BMI=45)))
P("  negative control, all doses zero: best%% = %.3f (must be 0)", best(run(ev_none,730,MOLCLASS=3)))

P("\n### L. TMB SWEEP (dostarlimab + chemo, everything else fixed, class-3 host)")
for (t in c(1,2,3,5,8,13,20,30,50,100,200)) {
  d <- run(ev_chemo(6)+ev_dost(730),730,MOLCLASS=3,TMB_OVR=t)
  P("  TMB %5.0f  I=%.3f  best%%=%6.1f  TTP=%s d", t, d$Immunogenicity[1], best(d),
    ifelse(is.na(ttp(d)),">730",sprintf("%4.0f",ttp(d))))
}

P("\n### M. MASS / SIGN SANITY")
d <- run(ev_chemo(6)+ev_dost(730)+ev_lenva(730)+ev_megace(730)+ev_letro(730)+ev_evero(730),730,MOLCLASS=2)
neg <- sapply(names(d)[-(1:2)], function(v) min(d[[v]], na.rm=TRUE))
P("  states/outputs going negative: %s",
  paste(names(neg)[neg < -1e-8], collapse=", "))
P("  any NaN/Inf: %s", any(!is.finite(as.matrix(d[,-1]))))
P("  antigenicity stays in [0,1]: min=%.4f max=%.4f", min(d$Antigenicity), max(d$Antigenicity))
