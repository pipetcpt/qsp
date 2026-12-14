##  cin_validate.R — reproducible validation of cin_mrgsolve_model.R (v1.1)
##  Run from this directory:  Rscript cin_validate.R > cin_validation_output.txt
suppressMessages({library(mrgsolve); library(dplyr)})
mod <- mread("cin_mrgsolve_model.R", quiet = TRUE)
source("cin_scenarios.R")
cat("mrgsolve", as.character(packageVersion("mrgsolve")), "|", R.version.string, "\n")
cat("compartments:", length(mrgsolve:::Cmt(mod)), "\n\n")

## ---------------------------------------------------------------- 1. baseline
cat("== 1. Drug-free steady state (60 d) ==\n")
b <- mod %>% mrgsim(end = 1440, delta = 24) %>% as.data.frame()
st <- setdiff(names(b), c("ID", "time"))
drift <- sapply(st, function(s) max(abs(b[[s]] - b[[s]][1])))
cat("max |drift| over all states/outputs, excluding counters & tumour:",
    signif(max(drift[!names(drift) %in% c("DSN_H","CUMHAZ","P_FN","TUMS","TUMR","TUMOUR","DSN_D")]), 3), "\n")
cat("ANC", range(b$ANC), " PLT", range(b$PLT), " HB", range(b$HB), " TEMP", range(b$TEMP), "\n")
cat("P(FN) from baseline hazard alone over 21 d:", signif(1 - exp(-21*24*1.99411e-05), 3), "\n\n")

## ---------------------------------------------------------------- 2. PK checks
cat("== 2. PK checks ==\n")
pk1 <- function(regimen, ...) { d <- CIN_run(mod, regimen, ..., delta = 0.1); d }
d <- pk1("docetaxel100")
cat(sprintf("docetaxel 100 mg/m2 1-h: Cmax %.2f umol/L (%.2f ug/mL); AUC %.2f umol*h/L; dose/CL %.2f\n",
            max(d$CDOCE), max(d$CDOCE)*0.8079, max(d$AUC_A), 100*1.75*1000/807.9/37.8))
d <- pk1("EP", trilaciclib = TRUE)
cat(sprintf("trilaciclib 240 mg/m2 0.5-h: Cmax %.2f mg/L; AUC (3 doses) %.2f mg*h/L; dose/CL per dose %.2f (label CL 158 L/h)\n",
            max(d$CTRIL), max(d$AUC_T), 240*1.75/158))
d <- pk1("docetaxel100", gcsf = "pegfilgrastim")
cat(sprintf("pegfilgrastim 6 mg SC d2: Cmax %.0f ng/mL at %.0f h post-dose; conc < 1 ng/mL from day %.1f\n",
            max(d$CGCSF), d$time[which.max(d$CGCSF)] - 24,
            min(d$time[d$time > d$time[which.max(d$CGCSF)] & d$CGCSF < 1])/24))
d <- pk1("docetaxel100", gcsf = "filgrastim", gcsf_days = 1)
cat(sprintf("filgrastim 5 ug/kg SC single: Cmax %.1f ng/mL at %.1f h post-dose\n",
            max(d$CGCSF), d$time[which.max(d$CGCSF)] - 24))
## intact marrow (no chemo): filgrastim 5 ug/kg/d x 5 d
ev <- do.call(rbind, lapply(0:4, function(k) data.frame(ID=1, time=24*k, cmt="G_DEP", amt=350000, evid=1)))
h <- mod %>% param(GTYPE = 1) %>% data_set(ev) %>% mrgsim(end = 240, delta = 1) %>% as.data.frame()
cat(sprintf("intact marrow + filgrastim 5 ug/kg x5 d: ANC peak %.1f (%.1f-fold) on day %.1f\n\n",
            max(h$ANC), max(h$ANC)/5, h$time[which.max(h$ANC)]/24))

## ---------------------------------------------------------------- 3. scenarios
cat("== 3. 20 prebuilt scenarios (cycle-1 metrics) ==\n")
t0 <- Sys.time(); df <- CIN_simulate_scenarios(mod); el <- Sys.time() - t0
sm <- as.data.frame(CIN_summary(df))
num <- sapply(df[, setdiff(names(df), "scenario")], is.numeric)
cat("run time", format(el), "; non-finite values:", sum(!is.finite(as.matrix(df[, names(num)[num]]))),
    "; min ANC/PLT/HB across all:", signif(min(df$ANC),3), signif(min(df$PLT),3), signif(min(df$HB),3), "\n")
print(sm, digits = 3, row.names = FALSE)

## ---------------------------------------------------------------- 4. anchors
cat("\n== 4. Clinical anchors ==\n")
g <- function(nm) sm[sm$scenario == nm, ]
cae6  <- CIN_run(mod, "CAE", n_cycles = 6, delta = 2)
cae6g <- CIN_run(mod, "CAE", n_cycles = 6, gcsf = "filgrastim", gcsf_start = 72, gcsf_days = 14, delta = 2)
carb  <- CIN_run(mod, "carbo_mono"); gem <- CIN_run(mod, "gem_mono")
A <- data.frame(
  anchor = c("docetaxel 100 q3w, P(FN) c1, placebo", "docetaxel 100 q3w + peg d2, P(FN) c1",
             "CAE, DSN c1 (d)", "CAE + filgrastim d4-17, DSN c1 (d)",
             "CAE x6, P(>=1 FN), placebo", "CAE x6 + filgrastim, P(>=1 FN)",
             "AT + peg, DSN c1 (d)", "AT + daily filgrastim, DSN c1 (d)",
             "EP (carbo AUC5/etop), DSN c1 (d)", "EP + trilaciclib, DSN c1 (d)",
             "TAC, P(FN) c1 (band >0.20)", "AC q3w, P(FN) c1 (band 0.10-0.20)",
             "intact marrow + filgrastim x5d, ANC fold", "carboplatin AUC5 mono, PLT nadir",
             "gemcitabine 1000 d1,8 mono, PLT nadir", "CAE x6, Hb nadir (g/dL)"),
  source = c("Vogel 2005 (fit)", "Vogel 2005 (fit)", "Crawford 1991", "Crawford 1991",
             "Crawford 1991", "Crawford 1991", "Green 2003", "Green 2003",
             "Daniel 2021", "Daniel 2021 (fit)", "NCCN / BCIRG 001", "NCCN",
             "Dale 2018 / Lord 1989", "ref. impl. anchor", "ref. impl. anchor (fit)",
             "ref. impl. soft anchor"),
  observed = c(0.17, 0.01, 6.0, 1.0, 0.77, 0.40, 1.8, 1.6, 4, 0, 0.20, 0.15, 5, 110, 130, 9.5),
  model = c(g("S01_natural")$P_FN_c1, g("S02_peg_day2")$P_FN_c1,
            g("S07_crawford_CAE")$DSN_c1_d, g("S08_crawford_CAE_G")$DSN_c1_d,
            max(cae6$P_FN), max(cae6g$P_FN),
            g("S09_green_AT_peg")$DSN_c1_d, g("S09b_green_AT_filg")$DSN_c1_d,
            g("S10_EP_sclc")$DSN_c1_d, g("S11_EP_trilaciclib")$DSN_c1_d,
            g("S20_TAC_q3w")$P_FN_c1, g("S19_AC_q3w")$P_FN_c1,
            max(h$ANC)/5, min(carb$PLT), min(gem$PLT), min(cae6$HB)))
A$ratio <- ifelse(A$observed > 0, A$model / A$observed, NA)
A$verdict <- with(A, ifelse(observed == 0, ifelse(model < 0.5, "HIT", "MISS"),
                     ifelse(ratio >= 1/1.5 & ratio <= 1.5, "HIT (within 1.5x)", "MISS")))
A$verdict[A$anchor == "TAC, P(FN) c1 (band >0.20)"] <- if (g("S20_TAC_q3w")$P_FN_c1 > 0.20) "HIT (in band)" else "MISS"
A$verdict[A$anchor == "AC q3w, P(FN) c1 (band 0.10-0.20)"] <- if (abs(g("S19_AC_q3w")$P_FN_c1 - 0.15) <= 0.05) "HIT (in band)" else "MISS"
print(A, digits = 3, row.names = FALSE)
cat("\nhits:", sum(grepl("HIT", A$verdict)), "/", nrow(A), "\n")

## ---------------------------------------------------------------- 5. solver
cat("\n== 5. Solver sensitivity (CAE, cycle 1) ==\n")
for (hm in c(0.25, 0.05)) {
  b <- CIN_build("CAE")
  o <- mod %>% param(b$param) %>% data_set(b$events) %>%
    mrgsim(end = 516, delta = 0.5, hmax = hm, rtol = 1e-10, atol = 1e-12, maxsteps = 1e6) %>% as.data.frame()
  cat(sprintf("hmax %.2f rtol 1e-10: nadir %.5f DSN %.4f d  CUMHAZ %.5f\n", hm, min(o$ANC),
              (max(o$DSN_H) - o$DSN_H[o$time == 0])/24, max(o$CUMHAZ)))
}

## ---------------------------------------------------------------- 6. cross-check vs Python reference (A3)
cat("\n== 6. Cross-check against cin_reference_impl.py analysis A3 (nadir, DSN, P(FN)) ==\n")
py <- data.frame(reg = c("docetaxel100","docetaxel75","AT","AC","TAC","CAE","EP","GCb","topotecan","pac175q3w","pac80wk"),
                 py_nadir = c(0.234,0.239,0.202,0.212,0.205,0.169,0.190,0.210,0.098,0.383,0.848),
                 py_DSN = c(4.01,3.94,4.41,4.29,4.36,4.69,4.48,6.53,5.35,2.52,0.00),
                 py_PFN = c(0.170,0.163,0.217,0.198,0.211,0.265,0.225,0.268,0.406,0.038,0.010))
py$R_nadir <- py$R_DSN <- py$R_PFN <- NA
for (i in seq_len(nrow(py))) { d <- CIN_run(mod, py$reg[i])
  py$R_nadir[i] <- min(d$ANC); py$R_DSN[i] <- max(d$DSN_D); py$R_PFN[i] <- max(d$P_FN) }
print(py[, c("reg","py_nadir","R_nadir","py_DSN","R_DSN","py_PFN","R_PFN")], digits = 3, row.names = FALSE)
