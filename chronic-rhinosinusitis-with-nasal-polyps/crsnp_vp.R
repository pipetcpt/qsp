## =============================================================================
## CRSwNP QSP model v2  -  virtual population
##
##   Rscript crsnp_vp.R [n]
##
## Builds a virtual CRSwNP trial population by sampling the phenotype
## parameters that vary between patients at trial entry, then runs the five
## pivotal-trial arms through it and reports responder rates, which the
## single-patient model cannot produce.
##
## IMPORTANT - why this samples PARAMETERS and not baseline levels.
## Every driver in the model is written as x / BL_x and every production
## constant is back-solved as kout * BL_x. That makes the reference patient an
## exact fixed point, but it also makes the model scale-free in those states:
## giving a patient twice the mucosal IL-13 or twice the tissue eosinophils
## changes the reported biomarker and nothing else - the NPS trajectory is
## identical (validation check F12 pins this down). Between-patient response
## heterogeneity therefore has to live in parameters, and the ones that
## actually move the response are:
##   BL_POL    polyp burden at entry (enters the POLMAX ceiling and the score)
##   FIB_POL   irreversible fibrotic share of the polyp  <- the strongest one
##   TPA_MAX   how far fibrinolysis recovers once IL-4Ra is blocked
##   KOUT_POL  polyp regression rate
##   W_ALB_MC  how mast-cell dependent this patient's oedema is
##   EMAXDUP   attainable IL-4Ra blockade
##   CL_*      clearance of the biologic (exposure variability)
##   BL_IGE    total IgE (absolute, so it really does change omalizumab)
## Biomarker levels (BL_EOSB, BL_EOST, BL_IL13) are sampled too, so the
## reported distributions look like a real trial population, but they do not
## by themselves change who responds.
##
## Each sampled patient is relaxed to their OWN untreated steady state before
## dosing, because a patient whose parameters differ from the reference is not
## at the reference fixed point.
## =============================================================================

suppressPackageStartupMessages({library(mrgsolve); library(dplyr)})

here <- tryCatch({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
}, error = function(e) getwd())
source(file.path(here, "crsnp_mrgsolve_model.R"))

args <- commandArgs(trailingOnly = TRUE)
N <- if (length(args)) as.integer(args[1]) else 300
set.seed(20261215)

mod <- crsnp_model()

rln <- function(n, med, cv) rlnorm(n, log(med), sqrt(log(1 + cv^2)))

make_vp <- function(n) {
  d <- data.frame(
    ID       = seq_len(n),
    BL_POL   = rln(n, 3.0, 0.22),
    BL_EOSB  = rln(n, 400, 0.60),
    BL_EOST  = rln(n, 1200, 0.55),
    BL_IGE   = rln(n, 240, 1.10),
    BL_IL13  = rln(n, 60, 0.35),
    FIB_POL  = rln(n, 0.43, 0.55),
    TPA_MAX  = pmax(1.02, rln(n, 1.5, 0.30)),
    KOUT_POL = rln(n, 0.0165, 0.35),
    W_ALB_MC = pmin(0.75, pmax(0.05, rnorm(n, 0.45, 0.14))),
    CLF      = rln(n, 1.0, 0.25),
    EMAXDUP  = pmin(0.99, pmax(0.60, rnorm(n, 0.95, 0.05)))
  )
  d$W_ALB_13 <- pmax(0.05, 1 - d$W_ALB_MC - 0.03)
  ## trial entry: bilateral polyps with NPS >= 5 of 8
  d$NPS0 <- 8 * d$BL_POL^1.3 / (1.29^1.3 + d$BL_POL^1.3)
  d[d$NPS0 >= 5.0, ]
}

vp <- make_vp(round(N * 1.6))
vp <- vp[seq_len(min(N, nrow(vp))), ]
cat(sprintf("Virtual population: %d patients meeting NPS >= 5 at entry\n", nrow(vp)))
cat(sprintf("  baseline NPS   median %.2f (IQR %.2f-%.2f)\n",
            median(vp$NPS0), quantile(vp$NPS0, .25), quantile(vp$NPS0, .75)))
cat(sprintf("  blood eos      median %.0f (IQR %.0f-%.0f) cells/uL\n",
            median(vp$BL_EOSB), quantile(vp$BL_EOSB, .25), quantile(vp$BL_EOSB, .75)))
cat(sprintf("  total IgE      median %.0f (IQR %.0f-%.0f) kU/L\n\n",
            median(vp$BL_IGE), quantile(vp$BL_IGE, .25), quantile(vp$BL_IGE, .75)))

CLPAR <- c(dupilumab = "CL_DUP", mepolizumab = "CL_MEP", benralizumab = "CL_BEN",
           omalizumab = "CL_OMA", tezepelumab = "CL_TEZ")
CLREF <- c(CL_DUP = 0.17, CL_MEP = 0.26, CL_BEN = 0.29, CL_OMA = 0.30, CL_TEZ = 0.17)

run_one <- function(row, arm, weeks) {
  p <- list(BL_POL = row$BL_POL, BL_EOSB = row$BL_EOSB, BL_EOST = row$BL_EOST,
            BL_IGE = row$BL_IGE, BL_IL13 = row$BL_IL13,
            FIB_POL = row$FIB_POL, TPA_MAX = row$TPA_MAX,
            KOUT_POL = row$KOUT_POL, W_ALB_MC = row$W_ALB_MC,
            W_ALB_13 = row$W_ALB_13, EMAXDUP = row$EMAXDUP)
  if (arm != "none") {
    cp <- unname(CLPAR[arm]); p[[cp]] <- unname(CLREF[cp]) * row$CLF
  }
  d <- do.call(crsnp_sim, c(list(mod, arm = arm, weeks = weeks, relax = TRUE), p))
  i <- nrow(d)
  data.frame(ID = row$ID, arm = arm,
             NPS0 = d$NPS[1], NPS = d$NPS[i], dNPS = d$NPS[i] - d$NPS[1],
             NCS0 = d$NCS[1], dNCS = d$NCS[i] - d$NCS[1],
             dSNOT = d$SNOT22[i] - d$SNOT22[1],
             dLMK = d$LMK[i] - d$LMK[1],
             dLOS = d$LOS[i] - d$LOS[1],
             EOSB = d$EOSB[i], IGE_TOT = d$IGE_TOT[i], IGE_FREE = d$IGE_FREE[i])
}

ARM_WEEKS <- c(none = 52, dupilumab = 24, mepolizumab = 52,
               benralizumab = 40, omalizumab = 24, tezepelumab = 52)

res <- list()
for (arm in names(ARM_WEEKS)) {
  cat("simulating", arm, "...\n")
  res[[arm]] <- bind_rows(lapply(seq_len(nrow(vp)),
                                 function(i) run_one(vp[i, ], arm, ARM_WEEKS[[arm]])))
}
R <- bind_rows(res)
write.csv(R, file.path(here, "crsnp_vp_results.csv"), row.names = FALSE)

## placebo arm at the matching week for each comparison
pl <- function(weeks) bind_rows(lapply(seq_len(nrow(vp)),
                                       function(i) run_one(vp[i, ], "none", weeks)))

cat("\n=== Virtual trial results (within-arm change; the model has no placebo response) ===\n")
summ <- R %>% group_by(arm) %>%
  summarise(n = n(),
            NPS0 = round(median(NPS0), 2),
            dNPS_mean = round(mean(dNPS), 2),
            dNPS_median = round(median(dNPS), 2),
            `dNPS >= 1 point (%)` = round(100 * mean(dNPS <= -1), 1),
            `NPS <= 4 (%)` = round(100 * mean(NPS <= 4), 1),
            `SNOT-22 MID 8.9 (%)` = round(100 * mean(dSNOT <= -8.9), 1),
            dSNOT_mean = round(mean(dSNOT), 1),
            dLMK_mean = round(mean(dLMK), 2),
            .groups = "drop")
print(as.data.frame(summ), row.names = FALSE)

cat("\n=== Response by irreversible fibrotic share of the polyp (FIB_POL tertile) ===\n")
vp$tert <- cut(vp$FIB_POL, quantile(vp$FIB_POL, c(0, 1/3, 2/3, 1)),
               labels = c("mostly oedema", "mixed", "mostly fibrotic"),
               include.lowest = TRUE)
RT <- R %>% left_join(vp[, c("ID", "tert")], by = "ID")
print(as.data.frame(
  RT %>% filter(arm != "none") %>% group_by(arm, tert) %>%
    summarise(dNPS = round(mean(dNPS), 2), .groups = "drop")), row.names = FALSE)

cat("\n=== Response by baseline blood eosinophil tertile ===\n")
cat("(flat by construction: see the header note on scale invariance)\n")
vp$et <- cut(vp$BL_EOSB, quantile(vp$BL_EOSB, c(0, 1/3, 2/3, 1)),
             labels = c("low", "mid", "high"), include.lowest = TRUE)
print(as.data.frame(
  R %>% left_join(vp[, c("ID", "et")], by = "ID") %>%
    filter(arm %in% c("mepolizumab", "dupilumab")) %>%
    group_by(arm, et) %>%
    summarise(dNPS = round(mean(dNPS), 2), .groups = "drop")), row.names = FALSE)

cat("\nWritten: crsnp_vp_results.csv\n")
