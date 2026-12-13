## carcsyn_fit.R — estimates the [FIT] parameters of carcsyn_mrgsolve_model.R,
## one parameter per published number, on a TRAINING population (seed 11).
## Run from carcinoid-syndrome/:  Rscript carcsyn_fit.R > carcsyn_fit_output.txt
## Writes carcsyn_fit.csv (read automatically by the model file).
suppressPackageStartupMessages(source("carcsyn_mrgsolve_model.R"))
if (file.exists("carcsyn_fit.csv")) invisible(file.remove("carcsyn_fit.csv"))
mod <- mcode_cache("carcsyn_v2", carcsyn_code, quiet = TRUE)   # defaults, no previous fit
fit <- list()
SEED <- 11; N <- 200; SCAN <- 7     # continuous read-out for fitting

med <- function(key, kg, pars = list(), months = 48) {
  pop <- cs_population(N, kg, seed = SEED)
  cs_km_median(cs_trial(key, pop, months = months, scan = SCAN, pars = c(fit, pars)))
}
solve_kg <- function(key, target, pars = list(), lo = 1e-4, hi = 0.05)
  exp(uniroot(function(l) { m <- med(key, exp(l), pars); if (is.na(m)) m <- 99; m - target },
              c(log(lo), log(hi)), tol = 1e-3)$root)
line <- function(...) cat(sprintf(...), "\n")

## 0. E2_SEC: octreotide LAR 30 mg treatment success 61.9 % (Rubin 1999): >= 50 % fall in flushing
##    or in excess stools at 6 months, in a mixed carcinoid-syndrome population
rubin_pop <- function(seed = SEED) { set.seed(seed)
  data.frame(ID = 1:300, KG = 0, TUM0 = exp(runif(300, log(100), log(1000))), HIAA0 = exp(rnorm(300, log(120), 0.7)),
             BMSENS = exp(rnorm(300, 0, 0.35)), SSTRX = sample(c(1, 0.7, 0.4), 300, TRUE, c(0.6, 0.3, 0.1))) }
rubin_succ <- function(e2, pop = rubin_pop()) {
  m <- param(mod, c(fit, list(E2_SEC = e2)))
  U <- mrgsim(m, idata = pop, events = cs_events("OCT30", 168), end = 168, delta = 168, output = "df")
  a <- U[U$time == 0, ]; b <- U[U$time == 168, ]
  mean((b$FLUSH <= 0.5 * a$FLUSH) | (b$BM - 1.5 <= 0.5 * (a$BM - 1.5)))
}
fit$E2_SEC <- tryCatch(uniroot(function(e) rubin_succ(e) - 0.619, c(0.3, 0.999), tol = 1e-3)$root, error = function(e) 0.999)
line("E2_SEC = %.3f (Rubin 1999 LAR 30 mg success 61.9 %%; model %.1f %%)", fit$E2_SEC, 100 * rubin_succ(fit$E2_SEC))

## 1. Telotristat IC50: TELECAST 250 mg tid, median u5-HIAA change vs placebo -54.0 % (12 wk)
hiaa_chg <- function(ic50, key = "OCT30_TEL250") {
  p <- c(fit, list(IC50_TEL = ic50, KG = 0))
  m <- param(mod, p)
  base <- as.data.frame(mrgsim(m, events = cs_events("OCT30", 252), end = 252, delta = 1))
  trt  <- as.data.frame(mrgsim(m, events = cs_events(key, 252, tel_start = 168), end = 252, delta = 1))
  # both arms on octreotide for 168 d before randomisation; read week 12 after telotristat start
  100 * (tail(trt$HIAA, 1) / tail(base$HIAA, 1) - 1)
}
fit$IC50_TEL <- uniroot(function(x) hiaa_chg(x) + 54.0, c(5, 5000), tol = 0.01)$root
line("IC50_TEL = %.1f ng/mL  (TELECAST 250 mg: -54.0 %%; model %.1f %%)", fit$IC50_TEL, hiaa_chg(fit$IC50_TEL))

## 2. EMAX_BM: TELESTAR 250 mg tid, placebo-adjusted BM/day change -0.81 (on SSA, BM >= 4)
telestar_pop <- function(n = 200, seed = SEED) {
  set.seed(seed)
  data.frame(ID = seq_len(n), KG = 0, TUM0 = exp(runif(n, log(150), log(800))),
             HIAA0 = exp(rnorm(n, log(150), 0.6)), BMSENS = exp(rnorm(n, 0, 0.35)))
}
telestar_sim <- function(dose_key, ec50, pop = telestar_pop()) {
  # BM is linear in EMAX_BM*BMSENS (BM - BM_N = BMSENS*EMAX_BM*g(t)), so simulate once per EC50_BM
  # with EMAX_BM = 1, BMSENS = 1 and rescale per patient afterwards
  m <- param(mod, c(fit, list(EMAX_BM = 1, EC50_BM = ec50)))
  p1 <- pop; p1$BMSENS <- 1
  mrgsim(m, idata = p1, events = cs_events(dose_key, 252, tel_start = 168), end = 252, delta = 1, output = "df")[, c("ID", "time", "BM", "HIAA")]
}
telestar_delta <- function(emax, ec50, dose_key = "OCT30_TEL250", pop = telestar_pop(), sims = NULL) {
  if (is.null(sims)) sims <- list(a = telestar_sim("OCT30", ec50, pop), b = telestar_sim(dose_key, ec50, pop))
  sc <- function(d) { s <- pop$BMSENS[match(d$ID, pop$ID)]; d$BM <- 1.5 + s * emax * (d$BM - 1.5); d }
  a <- sc(sims$a); b <- sc(sims$b)
  # SSA run-in to day 168 (baseline), then 12 weeks (days 168-252) of telotristat vs placebo
  base <- a$BM[a$time == 168]; keep <- pop$ID[base >= 4]
  if (length(keep) < 5) return(list(delta = 0, n = length(keep), bm0 = 0, hiaa = NA))
  da <- a[a$ID %in% keep & a$time > 168, ]; db <- b[b$ID %in% keep & b$time > 168, ]
  list(delta = mean(db$BM) - mean(da$BM), n = length(keep), bm0 = mean(base[base >= 4]),
       hiaa = 100 * median(db$HIAA[db$time == 252] / da$HIAA[da$time == 252] - 1))
}
## two targets, two parameters: eligible baseline ~6.0 BM/day (TELESTAR full text) fixes EMAX_BM
## for a given EC50_BM; the placebo-adjusted change -0.81 then fixes EC50_BM
emax_for <- function(ec50, sims) uniroot(function(e) telestar_delta(e, ec50, sims = sims)$bm0 - 6.0, c(2, 200), tol = 0.01)$root
gap <- function(lec50) {
  ec50 <- exp(lec50); sims <- list(a = telestar_sim("OCT30", ec50), b = telestar_sim("OCT30_TEL250", ec50))
  e <- emax_for(ec50, sims); telestar_delta(e, ec50, sims = sims)$delta + 0.81
}
fit$EC50_BM <- exp(uniroot(gap, c(log(0.05), log(50)), tol = 0.01)$root)
sims <- list(a = telestar_sim("OCT30", fit$EC50_BM), b = telestar_sim("OCT30_TEL250", fit$EC50_BM))
fit$EMAX_BM <- emax_for(fit$EC50_BM, sims)
r <- telestar_delta(fit$EMAX_BM, fit$EC50_BM, sims = sims)
line("EC50_BM = %.3f x normal, EMAX_BM = %.2f BM/day (TELESTAR 250 mg: -0.81; model %.2f; %d/200 eligible, baseline %.2f BM/d)",
     fit$EC50_BM, fit$EMAX_BM, r$delta, r$n, r$bm0)

## 3. PROMID: placebo TTP 6.0 mo -> KG population median; octreotide LAR 30 mg 14.3 mo -> EG2
kg_promid <- solve_kg("NONE", 6.0)
fit$EG2 <- uniroot(function(e) med("OCT30", kg_promid, list(EG2 = e)) - 14.3, c(0.2, 0.99), tol = 1e-3)$root
line("PROMID: KG median %.5f /d; EG2 = %.3f (oct 14.3 mo; model %.1f)", kg_promid, fit$EG2, med("OCT30", kg_promid))

## 4. RADIANT-4 (no SSA): placebo 3.9 mo -> KG; everolimus 10 mg 11.0 mo -> EC50_EVE
eve_only <- function(kg, ec50) {
  pop <- cs_population(N, kg, seed = SEED)
  ev10 <- ev(time = 0, amt = 10, cmt = "EVE_GUT", ii = 1, addl = 48 * 31)
  m <- param(mod, c(fit, list(EC50_EVE = ec50)))
  out <- mrgsim(m, idata = pop, events = ev10, end = 48 * 30.4375, delta = SCAN, obsonly = TRUE, output = "df")
  r <- do.call(rbind, lapply(split(out, out$ID), function(d) {
    nad <- c(d$VRAD[1], head(cummin(d$VRAD), -1)); p <- which(d$VRAD >= 1.728 * nad & d$time > 0)
    data.frame(t_mo = if (length(p)) d$time[p[1]] / 30.4375 else 48, event = length(p) > 0) }))
  cs_km_median(r)
}
kg_r4 <- solve_kg("NONE", 3.9)
fit$EC50_EVE <- exp(uniroot(function(l) eve_only(kg_r4, exp(l)) - 11.0, c(log(0.1), log(500)), tol = 1e-3)$root)
line("RADIANT-4: KG median %.5f /d; EC50_EVE = %.2f ng/mL (model %.1f mo)", kg_r4, fit$EC50_EVE, eve_only(kg_r4, fit$EC50_EVE))

## 5. CABINET extrapancreatic: placebo 3.9 mo -> KG (same as RADIANT-4); cabozantinib 8.4 mo -> EC50_CAB
fit$EC50_CAB <- exp(uniroot(function(l) med("CAB60", kg_r4, list(EC50_CAB = exp(l))) - 8.4, c(log(10), log(1e5)), tol = 1e-3)$root)
line("CABINET-ep: EC50_CAB = %.0f ng/mL (model %.1f mo)", fit$EC50_CAB, med("CAB60", kg_r4))

## 6. NETTER-1: control (octreotide LAR 60 mg) median PFS 8.4 mo -> KG; 177Lu arm 20-mo PFS 65.2 % -> ALPHA_LU
kg_n1 <- solve_kg("OCT60", 8.4)
nt1 <- function(a, kd) { pop <- cs_population(N, kg_n1, seed = SEED)
  cs_trial("OCT30_PRRT", pop, months = 30, scan = SCAN, pars = c(fit, list(ALPHA_LU = a, KDEAD = kd))) }
## two targets, two parameters: 20-mo PFS 65.2 % fixes ALPHA_LU for a given KDEAD; ORR 18 % then fixes KDEAD
alpha_for <- function(kd) uniroot(function(a) cs_km_at(nt1(a, kd), 20) - 0.652, c(0.001, 0.5), tol = 1e-4)$root
orr_gap <- function(lkd) { kd <- exp(lkd); mean(nt1(alpha_for(kd), kd)$orr) - 0.18 }
fit$KDEAD <- exp(uniroot(orr_gap, c(log(1e-4), log(0.0116)), tol = 0.02)$root)
fit$ALPHA_LU <- alpha_for(fit$KDEAD)
r <- nt1(fit$ALPHA_LU, fit$KDEAD)
line("NETTER-1: KG median %.5f /d; KDEAD = %.5f /d; ALPHA_LU = %.4f /Gy (20-mo PFS %.1f %%, ORR %.1f %%)",
     kg_n1, fit$KDEAD, fit$ALPHA_LU, 100 * cs_km_at(r, 20), 100 * mean(r$orr))

## 7. CLARINET placebo median 18.0 mo -> KG (population descriptor for held-out lanreotide arm)
kg_cl <- solve_kg("NONE", 18.0, hi = 0.01)
line("CLARINET: KG median %.5f /d", kg_cl)
## 8. RADIANT-2 control (octreotide LAR 30 + placebo) 11.3 mo -> KG (held-out everolimus arm)
kg_r2 <- solve_kg("OCT30", 11.3)
line("RADIANT-2: KG median %.5f /d", kg_r2)
## 9. Pasireotide phase III comparator (octreotide LAR 40 mg) 6.8 mo -> KG (held-out pasireotide arm)
kg_pas <- solve_kg("OCT40", 6.8)
line("Pasireotide III: KG median %.5f /d", kg_pas)
## 10. NETTER-2 control (octreotide LAR 60 mg) 8.5 mo -> KG (held-out 177Lu arm, 22.8 mo)
kg_n2 <- solve_kg("OCT60", 8.5)
line("NETTER-2: KG median %.5f /d", kg_n2)

out <- data.frame(parameter = c(names(fit), "KG_PROMID", "KG_RADIANT4", "KG_NETTER1", "KG_CLARINET", "KG_RADIANT2", "KG_PASIR3", "KG_NETTER2"),
                  value = c(unlist(fit), kg_promid, kg_r4, kg_n1, kg_cl, kg_r2, kg_pas, kg_n2),
                  target = c("Rubin 1999 octreotide LAR 30 mg success 61.9 %", "TELECAST 250 mg u5-HIAA -54.0 %", "TELESTAR 250 mg BM/day -0.81 vs placebo", "TELESTAR eligible baseline ~6 BM/day",
                             "PROMID octreotide TTP 14.3 mo", "RADIANT-4 everolimus PFS 11.0 mo", "CABINET-ep cabozantinib PFS 8.4 mo",
                             "NETTER-1 177Lu ORR 18 %", "NETTER-1 177Lu 20-mo PFS 65.2 %", "PROMID placebo TTP 6.0 mo", "RADIANT-4/CABINET placebo PFS 3.9 mo",
                             "NETTER-1 control PFS 8.4 mo", "CLARINET placebo PFS 18.0 mo", "RADIANT-2 control PFS 11.3 mo",
                             "Pasireotide III octreotide 40 mg PFS 6.8 mo", "NETTER-2 control PFS 8.5 mo"))
write.csv(out, "carcsyn_fit.csv", row.names = FALSE)
print(out, digits = 4)
