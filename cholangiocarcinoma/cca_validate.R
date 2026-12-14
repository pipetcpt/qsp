# =============================================================================
#  cca_validate.R — reproducible validation of cca_mrgsolve_model.R (v1.1)
#  Rscript cca_validate.R > cca_validation_output.txt      (~3 min)
# =============================================================================
CCA_NO_DEMO <- TRUE
suppressPackageStartupMessages(source("cca_mrgsolve_model.R"))
options(width = 160)
hdr <- function(x) cat("\n", strrep("=", 100), "\n", x, "\n", strrep("=", 100), "\n", sep = "")
cat("mrgsolve", as.character(packageVersion("mrgsolve")), "|", R.version.string, "\n")
cat("compartments:", length(init(mod)), " parameters:", length(as.list(param(mod))), "\n")

# -----------------------------------------------------------------------------
hdr("1. Numerics: host steady state, mass balance, solver tolerance")
# host compartments must not drift with no drug and a negligible tumour
d0 <- sim_patient(list(RESECT = 1 - 1e-9, LAM0 = 0, KMET = 0, FHILAR = 0), tend = 1000)
drift <- sapply(c("ANC", "PLT", "CRCL", "LBM", "ALB", "BILI", "PROL", "TRN3"),
                function(v) max(abs(d0[[v]] - d0[[v]][1])))
endv  <- sapply(c("ANC", "PLT", "CRCL", "LBM", "ALB", "BILI", "PROL", "TRN3"),
                function(v) abs(tail(d0[[v]], 1) - d0[[v]][1]))
cat("max |x(t) - x(0)| over 1000 d (LBM/ALB: transient from the CAF/IL-6 initial condition):\n")
print(signif(drift, 3))
cat("|x(1000) - x(0)| (return to baseline):\n")
print(signif(endv, 3))
cat(sprintf("micro-environment at t = 0 vs its quasi-steady state for TT0 = 100: CAF %.2f vs %.2f, IL6 0 vs %.2f, SUPP 0 vs %.2f\n",
            0.9, 0.05 * 100 / 160 / 0.03, 0.02 * (0.05 * 100 / 160 / 0.03 + 100 / 60) / 0.09,
            0.05 * (0.05 * 100 / 160 / 0.03 + 0.02 * (0.05 * 100 / 160 / 0.03 + 100 / 60) / 0.09) / 0.04))
# chemotherapy mass balance: delivered = eliminated + remaining
d2 <- sim_patient(c(ADV, SCENARIOS$S2$reg), tend = 400)
cat(sprintf("cisplatin delivered (eliminated + in body) %.2f mg vs prescribed 16 x 25 x 1.72 = %.1f mg x RDI %.3f\n",
            tail(d2$CUMCIS, 1) + tail(d2$CIS_C, 1) + tail(d2$CIS_P, 1), 16 * 25 * 1.72,
            tail(d2$RDI_PC, 1) / 100))
cat(sprintf("min state over S2 (should be >= -1e-6): %.2e\n",
            min(as.matrix(d2[, names(init(mod))]))))
d2t <- as.data.frame(mrgsim(param(mod, c(ADV, SCENARIOS$S2$reg)), end = 400, delta = 1,
                            rtol = 1e-10, atol = 1e-12, maxsteps = 1e6))
cat(sprintf("S(365) default tol %.6f vs rtol 1e-10 %.6f\n",
            d2$SURV[d2$time == 365], d2t$SURV[d2t$time == 365]))

# -----------------------------------------------------------------------------
hdr("2. PK checks against labels / literature")
pk <- function(par, tend = 30) sim_patient(par, tend = tend, delta = 0.01)
g <- pk(list(GEM_MGM2 = 1000, CIS_MGM2 = 25, NCYCLE = 1), tend = 2)
cat(sprintf("gemcitabine 1000 mg/m2 30 min: Cmax %.1f mg/L at %.2f h; plasma t1/2 (central) %.1f min\n",
            max(g$GEM_C) / 22, 24 * g$time[which.max(g$GEM_C)], log(2) / (3800 / 22) * 1440))
cat(sprintf("free platinum 25 mg/m2: Cmax %.2f mg/L\n", max(g$CIS_C) / 18))
iv <- pk(list(IVO_MG = 500, IDH1 = 1), tend = 30)
cat(sprintf("ivosidenib 500 mg QD day 30: Css %.2f mg/L (label Cmax,ss 4.8; Cavg ~3.6); 2-HG %.1f%% of untreated IDH1 level\n",
            tail(iv$CIVO, 1), 100 * tail(iv$HG2, 1) / 10))
pm <- pk(SCENARIOS$S6$reg, tend = 14)
cat(sprintf("pemigatinib 13.5 mg day 14: Cmax %.3f mg/L (label 0.115), Cavg %.3f mg/L (label 0.053), phosphate %.2f mg/dL\n",
            max(pm$CFGI[pm$time > 13]), mean(pm$CFGI[pm$time > 13]), tail(pm$PHOS, 1)))
fu <- pk(SCENARIOS$S7$reg, tend = 14)
cat(sprintf("futibatinib 20 mg day 14: Cmax %.3f mg/L (label 0.144), Cavg %.3f (label 0.033), covalent occupancy %.2f\n",
            max(fu$CFGI[fu$time > 13]), mean(fu$CFGI[fu$time > 13]), tail(fu$COV, 1)))
du <- pk(list(DUR_MG = 1500), tend = 21)
cat(sprintf("durvalumab 1500 mg: Cmax %.0f mg/L, C(21 d) %.0f mg/L\n",
            max(du$DUR_C) / 5.6, tail(du$DUR_C, 1) / 5.6))

# -----------------------------------------------------------------------------
hdr("3. R v1.1 vs the Python twin (v1 covariate layout, v1 ivosidenib/futibatinib PK, n = 60)")
cat("Python numbers: README v1 / cca_reference_output_v1.txt.  R differs from the twin by\n",
    "(i) the metastatic-growth ceiling and (ii) ORR assessed only before progression;\n",
    "the R rows below include both, so ORR and 24-month OS are expected to differ.\n", sep = "")
V1PK <- list(CL_IVO = 6.5, V_IVO = 180, IC50_IVO = 0.9)
V1FUT <- list(KA_FGI = 12, CL_FGI = 254, V_FGI = 235)
py <- list(S1 = c(5.8, 1.7, 0.0, 6.6, 0.0), S2 = c(11.0, 7.4, 31.7, 45.5, 4.0),
           S3 = c(13.1, 7.6, 45.0, 54.0, 20.3), S4 = c(10.2, 6.0, 28.3, 43.7, 18.4),
           S5 = c(10.9, 7.4, 30.0, 45.6, 4.0), S6 = c(10.9, 6.2, 40.0, 43.1, 0.0),
           S7 = c(11.8, 6.4, 80.0, 49.2, 0.1), S8 = c(8.1, 4.4, 0.0, 25.1, 0.0),
           S11 = c(11.6, 6.4, 65.0, 47.6, 0.1), S9 = c(31.2, 19.5, NA, 92.0, 84.1),
           S10 = c(27.0, 14.8, NA, 91.9, 72.9))
tw <- do.call(rbind, lapply(names(py), function(k) {
  r <- run_scenario(SCENARIOS[[k]], n = 60, layout = "v1",
                    par = c(V1PK, if (k == "S7") V1FUT))
  data.frame(arm = k, py_mOS = py[[k]][1], R_mOS = round(r$mOS, 1),
             py_mPFS = py[[k]][2], R_mPFS = round(r$mPFS, 1),
             py_ORR = py[[k]][3], R_ORR = round(r$ORR, 1),
             py_OS12 = py[[k]][4], R_OS12 = round(r$OS12, 1),
             py_OS24 = py[[k]][5], R_OS24 = round(r$OS24, 1))
}))
print(tw, row.names = FALSE)

# -----------------------------------------------------------------------------
hdr("4. v1.1 virtual trials (n = 120 per arm, independent covariate dimensions)")
res <- list()
for (k in c(names(SCENARIOS), names(FALSIFIERS))) {
  s <- if (k %in% names(SCENARIOS)) SCENARIOS[[k]] else FALSIFIERS[[k]]
  res[[k]] <- run_scenario(s, n = 120)
  cat(fmt_row(s$name, res[[k]]), sprintf("| stent exchanges %.2f\n", res[[k]]$NREV))
}

# -----------------------------------------------------------------------------
hdr("5. Clinical anchors (HIT = model/observed within 1.5x; an ORR counts as HIT if both observed and model are < 5%)")
A <- function(trial, ep, obs, mod, role) data.frame(trial, endpoint = ep, observed = obs,
                                                    model = round(mod, 1), role)
an <- rbind(
  A("ABC-02 gem/cis", "mOS (mo)", 11.7, res$S2$mOS, "FIT"),
  A("ABC-02 gem/cis", "mPFS (mo)", 8.0, res$S2$mPFS, "FIT"),
  A("ABC-02 gem/cis", "ORR (%)", 26.1, res$S2$ORR, "FIT"),
  A("TOPAZ-1 durvalumab", "mOS (mo)", 12.8, res$S3$mOS, "FIT (KIMM, PI_IMMUNE)"),
  A("TOPAZ-1 durvalumab", "24-mo OS (%)", 24.9, res$S3$OS24, "FIT (KIMM, PI_IMMUNE)"),
  A("TOPAZ-1 placebo", "mOS (mo)", 11.5, res$S2$mOS, "TEST"),
  A("TOPAZ-1 placebo", "24-mo OS (%)", 10.4, res$S2$OS24, "TEST"),
  A("TOPAZ-1 placebo", "mPFS (mo)", 5.7, res$S2$mPFS, "TEST"),
  A("TOPAZ-1 placebo", "ORR (%)", 18.7, res$S2$ORR, "TEST"),
  A("TOPAZ-1 durvalumab", "mPFS (mo)", 7.2, res$S3$mPFS, "TEST"),
  A("TOPAZ-1 durvalumab", "ORR (%)", 26.7, res$S3$ORR, "TEST"),
  A("FIGHT-202 pemigatinib", "ORR (%)", 35.5, res$S6$ORR, "TEST"),
  A("FIGHT-202 pemigatinib", "mPFS (mo)", 6.9, res$S6$mPFS, "TEST"),
  A("FIGHT-202 pemigatinib", "mOS (mo)", 21.1, res$S6$mOS, "TEST"),
  A("FOENIX-CCA2 futibatinib", "ORR (%)", 42.0, res$S7$ORR, "TEST"),
  A("FOENIX-CCA2 futibatinib", "mPFS (mo)", 9.0, res$S7$mPFS, "TEST"),
  A("FOENIX-CCA2 futibatinib", "mOS (mo)", 21.7, res$S7$mOS, "TEST"),
  A("ClarIDHy ivosidenib", "ORR (%)", 2.4, res$S8$ORR, "TEST"),
  A("ClarIDHy ivosidenib", "mPFS (mo)", 2.7, res$S8$mPFS, "TEST"),
  A("ClarIDHy placebo", "mPFS (mo)", 1.4, res$S8P$mPFS, "TEST"),
  A("ClarIDHy ivosidenib", "mOS (mo)", 10.3, res$S8$mOS, "TEST"),
  A("ClarIDHy placebo (RPSFT)", "mOS (mo)", 5.1, res$S8P$mOS, "TEST"),
  A("BILCAP capecitabine (ITT)", "mOS (mo)", 51.1, res$S9$mOS, "TEST"),
  A("BILCAP observation (ITT)", "mOS (mo)", 36.4, res$S10$mOS, "TEST"),
  A("BILCAP capecitabine (ITT)", "mRFS (mo)", 24.4, res$S9$mPFS, "TEST"),
  A("BILCAP observation (ITT)", "mRFS (mo)", 17.5, res$S10$mPFS, "TEST"),
  A("ABC-06 active symptom control", "mOS (mo)", 5.3, res$S1$mOS, "TEST (2nd-line BSC)")
)
an$ratio <- round(an$model / an$observed, 2)
an$verdict <- ifelse(grepl("ORR", an$endpoint) & an$observed < 5 & an$model < 5, "HIT",
                     ifelse(an$ratio >= 1 / 1.5 & an$ratio <= 1.5, "HIT", "MISS"))
print(an, row.names = FALSE)
tst <- grepl("^TEST", an$role)
cat(sprintf("\nTEST anchors hit: %d / %d    FIT anchors reproduced: %d / %d\n",
            sum(an$verdict[tst] == "HIT"), sum(tst),
            sum(an$verdict[!tst] == "HIT"), sum(!tst)))

# -----------------------------------------------------------------------------
hdr("6. Falsifiers")
cat(sprintf("F1 GATE_ON = 0 on delayed drainage: mOS %.1f -> %.1f mo, RDI %.0f%% -> %.0f%%  (S3 with drainage at entry: %.1f mo)\n",
            res$S4$mOS, res$F1$mOS, res$S4$RDI, res$F1$RDI, res$S3$mOS))
cat(sprintf("F2 MU_RES = 0 on pemigatinib: mPFS %.1f -> %.1f mo, mOS %.1f -> %.1f mo (negative result, as v1 reported)\n",
            res$S6$mPFS, res$F2$mPFS, res$S6$mOS, res$F2$mOS))
cat(sprintf("F3 PI_IMMUNE = 1: 24-mo OS %.1f%% -> %.1f%%; median %s\n",
            res$S3$OS24, res$F3$OS24, ifelse(is.na(res$F3$mOS), "beyond the 1100-d horizon", sprintf("%.1f", res$F3$mOS))))
cat(sprintf("F4 FPEN_MIN = 1: ORR %.1f%% -> %.1f%%, mOS %.1f -> %.1f mo\n",
            res$S2$ORR, res$F4$ORR, res$S2$mOS, res$F4$mOS))
