## cgast_calibrate.R — re-derives every fitted/solved parameter of the v2 model.
## Rscript cgast_calibrate.R > cgast_calibration_output.txt     (~20-40 min on 4 cores)
## Stage 1 acid suppression, stage 2 eradication, stage 3 natural history and cancer.
## Starts from the values in cgast_mrgsolve_model.R; the printed estimates are the ones written there.
source("cgast_mrgsolve_model.R")
P0 <- as.list(param(cgast_mod))

## ---------------- Stage 1: pH>4 holding time, Kagami 2016 (genotype mix 10 RM / 11 IM / 7 PM) ----------------
cat("=== Stage 1: acid suppression (Kagami 2016) ===\n")
htr7 <- function(m, reg) {
  o <- m %>% ev(cgast_regimen_ev(reg)) %>% idata_set(tibble(ID = 1:3, GENO = 1:3)) %>%
    mrgsim(start = 6, end = 7, delta = 1/48, output = "df", obsonly = TRUE)
  sum(tapply(o$HTR4, o$ID, mean) * c(10, 11, 7) / 28)
}
regs <- list(eso_bid = list(days = 7, ppi = list(drug = "esomeprazole", dose = 20, ii = 0.5)),
             eso_qd  = list(days = 7, ppi = list(drug = "esomeprazole", dose = 20, ii = 1)),
             vpz_bid = list(days = 7, vpz = list(dose = 20, ii = 0.5)),
             vpz_qd  = list(days = 7, vpz = list(dose = 20, ii = 1)))
obs1 <- c(0.91, 0.68, 0.995, 0.95)   # 100 % entered as 99.5 % (logit scale)
f1 <- function(lp) {
  m <- param(cgast_mod, KINACT = exp(lp[1]), VIC50 = exp(lp[2]), S50 = exp(lp[3]), NH = exp(lp[4]))
  sapply(regs, function(r) htr7(m, r))
}
fit1 <- optim(log(c(P0$KINACT, P0$VIC50, P0$S50, P0$NH)),
              function(lp) sum((qlogis(pmin(f1(lp), 0.999)) - qlogis(obs1))^2), control = list(maxit = 300))
est1 <- setNames(exp(fit1$par), c("KINACT", "VIC50", "S50", "NH"))
print(signif(est1, 4)); print(round(rbind(observed = obs1, model = f1(fit1$par)), 3))

## ---------------- Stage 2: eradication ----------------
cat("\n=== Stage 2: eradication (Furuta 2001, Chey 2022, Zhang 2015, Malfertheiner 2011) ===\n")
EAS <- c(0.35, 0.47, 0.18); WES <- c(0.70, 0.27, 0.03)
R <- list(
  furuta = list(days = 14, ppi = list(drug = "rabeprazole", dose = 10, ii = BID), amx = list(dose = 500, ii = TID)),
  chey_lpz = cgast_regimens[[1]], chey_dual = cgast_regimens[[6]], chey_vpz = cgast_regimens[[5]],
  zhang_clr = list(days = 14, ppi = list(drug = "lansoprazole", dose = 30, ii = BID), bis = list(dose = 220, ii = BID),
                   amx = list(dose = 1000, ii = BID), clr = list(dose = 500, ii = BID)),
  pylera = cgast_regimens[[3]])
obs2 <- c(furuta_homEM = .606, furuta_hetEM = .917, furuta_PM = .938, chey_lpz_S = .788, chey_lpz_R = .319,
          chey_dual_S = .785, chey_vpz_S = .847, zhang_S = .986, zhang_R = .769, pylera_ITT = .80)
pred2 <- function(lp) {
  par <- list(EA = exp(lp[1]), EC = exp(lp[2]), EM = P0$EM, EB = exp(lp[4]), FMIN = plogis(lp[5]), EC50A = exp(lp[7]))   # EM fixed (unidentifiable)
  omk <- exp(lp[6]); pitt <- plogis(lp[8])
  tb <- parallel::mclapply(R, cgast_cure_table, par = par, iter = 11, mc.cores = 4)
  c(sapply(1:3, function(g) cgast_cure_prob(tb$furuta, diag(3)[g, ], 0, 0, omk = omk)),
    pitt * cgast_cure_prob(tb$chey_lpz, WES, 0, omk = omk), pitt * cgast_cure_prob(tb$chey_lpz, WES, 1, omk = omk),
    pitt * cgast_cure_prob(tb$chey_dual, WES, 0, omk = omk), pitt * cgast_cure_prob(tb$chey_vpz, WES, 0, omk = omk),
    cgast_cure_prob(tb$zhang_clr, EAS, 0, omk = omk), cgast_cure_prob(tb$zhang_clr, EAS, 1, omk = omk),
    pitt * cgast_cure_prob(tb$pylera, WES, 0.175, 0.35, omk = omk))
}
obj2 <- function(lp) sum((qlogis(pmin(pmax(pred2(lp), 1e-4), 1 - 1e-4)) - qlogis(obs2))^2)
lp2 <- c(log(c(P0$EA, P0$EC, P0$EM, P0$EB)), qlogis(P0$FMIN), log(P0$OMK), log(P0$EC50A), qlogis(cgast_PITT))
fit2 <- optim(lp2[-3], function(l) obj2(append(l, lp2[3], 2)),
              control = list(maxit = as.numeric(Sys.getenv("CGAST_MAXIT2", "150")), reltol = 1e-6))
fit2$par <- append(fit2$par, lp2[3], 2)
est2 <- c(EA = exp(fit2$par[1]), EC = exp(fit2$par[2]), EM = exp(fit2$par[3]), EB = exp(fit2$par[4]),
          FMIN = plogis(fit2$par[5]), OMK = exp(fit2$par[6]), EC50A = exp(fit2$par[7]), PITT = plogis(fit2$par[8]))
print(signif(est2, 4)); cat(sprintf("objective (sum of squared logit errors) %.3f\n", fit2$value))
print(round(rbind(observed = obs2, model = pred2(fit2$par)), 3))

## ---------------- Stage 3: natural history, biomarkers and cancer ----------------
cat("\n=== Stage 3: atrophy (Kuipers 1995), markers (Ohkusa 2004), cancer (Uemura 2001, Ohata 2004) ===\n")
hp <- cgast_hostpop(1500)
solve_markers <- function(m) {
  nat <- cgast_natural(tibble(ID = 1, ETAA = 1), ages = 50, mod = m); p <- as.list(param(m))
  glc <- 1 - nat$ATR - nat$IM; s <- glc * (1 - p$IINF * nat$ACT)
  inf1 <- p$FACT1 * nat$ACT + (1 - p$FACT1) * nat$CHR; inf2 <- p$FACT2 * nat$ACT + (1 - p$FACT2) * nat$CHR
  list(GI = (131.9 / (p$G0 * ((1 + p$SG50) / (s + p$SG50))^p$GAMG) - 1) / nat$CHR,
       PI1 = (81.3 / (p$P10 * glc) - 1) / inf1, PI2 = (25.9 / (p$P20 * (1 - 0.5 * nat$IM)) - 1) / inf2)
}
kuip <- function(m) { nat <- cgast_natural(hp, ages = c(45, 56.5), mod = m)   # 2 biopsies per visit
  a <- 1 - (1 - nat$LESION[nat$AGE < 50])^2; b <- 1 - (1 - nat$LESION[nat$AGE > 50])^2; mean((1 - a) * b) }
o3 <- optimize(function(l) (kuip(param(cgast_mod, KA = exp(l))) - 0.28)^2, log(c(8e-6, 6e-5)), tol = 0.02)
m3 <- param(cgast_mod, KA = exp(o3$minimum)); m3 <- param(m3, solve_markers(m3))
cat(sprintf("KA %.3e: Kuipers development %.3f (target 0.28; maximum attainable)\n", exp(o3$minimum), kuip(m3)))
set.seed(11); hpO <- hp %>% mutate(AGEIN = runif(n(), 40, 60))
ohata <- function(m) {
  r <- bind_rows(lapply(split(hpO, cut(hpO$AGEIN, 4)), function(d) cgast_longterm(d, age_tx = mean(d$AGEIN), fu = 7.7, mod = m)))
  b <- r %>% group_by(ID) %>% summarise(pg = PGPOS[fu == 0], h = CUMH[fu == max(fu)] - CUMH[fu == 0])
  mean(b$h[b$pg == 1]) / mean(b$h[b$pg == 0])
}
uemura <- function(m) { r <- cgast_longterm(hp, age_tx = 52, fu = 7.8, mod = m); mean(r$pcan_fu[r$fu > 7]) }
w <- uniroot(function(lw) ohata(param(m3, WINF = exp(lw))) - 14.85 / 7.13, log(c(0.005, 2)), tol = 0.01)
m3 <- param(m3, WINF = exp(w$root)); hc <- as.list(param(m3))$HC
for (i in 1:3) { hc <- hc * (-log(1 - 0.029)) / (-log(1 - uemura(m3))); m3 <- param(m3, HC = hc) }
p3 <- as.list(param(m3))
est3 <- c(KA = p3$KA, GI = p3$GI, PI1 = p3$PI1, PI2 = p3$PI2, WINF = p3$WINF, HC = p3$HC)
print(signif(est3, 4))
cat(sprintf("checks: Uemura %.4f (0.029), Ohata C/B %.3f (2.083)\n", uemura(m3), ohata(m3)))
