# =============================================================================
# blca_calibrate.R -- re-fit the [F] parameters of blca_mrgsolve_model.R
# Each parameter is fitted to ONE published number by log-scale bisection on a
# 300-patient virtual population (seed 31, different from blca_validation.R).
# Prints the values; paste them into $PARAM / blca_pop.  ~15 min.
#   F1 H0 <- BSC median OS 4.6 mo        F2 KG <- docetaxel median PFS 3.3 mo
#   F3 S_DOC <- docetaxel ORR 11.4 %     F4 S_CIS/EMAX_TP <- GC ORR 49 %
#   F5 KIMM <- pembrolizumab ORR 21.1 %  F6 EMAX_EV <- EV ORR 40.6 %
#   F7 KE_ERD <- erdafitinib ORR 40 %    (F9-F12: see blca_validation_report.md)
# =============================================================================
source("blca_mrgsolve_model.R")
N <- 300
m0 <- param(blca_mod())
P <- list(S_DOC = m0$S_DOC, S_CIS = m0$S_CIS, EMAX_TP = m0$EMAX_TP,
          EMAX_EV = m0$EMAX_EV, KE_ERD = m0$KE_ERD, H0 = m0$H0)
pop <- blca_pop
ep1 <- function(arm, setting, hz = 730) {
  vp <- blca_vpop(N, setting, 31, pop = pop)
  blca_endpoints(blca_sim(vp, arm, hz, extra_param = P), vp, hz)
}
orr <- function(a, s) mean(ep1(a, s)$resp)
bis <- function(f, target, lo, hi, it = 8, incr = TRUE) {
  for (k in 1:it) { m <- sqrt(lo * hi); v <- f(m)
    if ((v < target) == incr) lo <- m else hi <- m }
  sqrt(lo * hi)
}
rounds <- as.integer(Sys.getenv("BLCA_ROUNDS", "1"))
for (rep in seq_len(rounds)) {
  pop$KG <- bis(function(x) { pop$KG <<- x; km_median(ep1("DOC", "2L")$pfs) }, 3.3,
                pop$KG / 3, pop$KG * 3, incr = FALSE)
  pop$KIMM <- bis(function(x) { pop$KIMM <<- x; orr("PEM", "2L") }, 0.211, pop$KIMM / 4, pop$KIMM * 4)
  P$S_DOC <- bis(function(x) { P$S_DOC <<- x; orr("DOC", "2L") }, 0.114, P$S_DOC / 4, P$S_DOC * 4)
  s0 <- c(P$S_CIS, P$EMAX_TP)
  sc <- bis(function(x) { P$S_CIS <<- s0[1] * x; P$EMAX_TP <<- s0[2] * x; orr("GC", "1L") }, 0.49, 0.25, 4)
  P$S_CIS <- s0[1] * sc; P$EMAX_TP <- s0[2] * sc
  P$EMAX_EV <- bis(function(x) { P$EMAX_EV <<- x; orr("EV", "2L") }, 0.406, P$EMAX_EV / 4, P$EMAX_EV * 4)
  P$KE_ERD <- bis(function(x) { P$KE_ERD <<- x; orr("ERD", "FGFR") }, 0.40, P$KE_ERD / 6, P$KE_ERD * 4)
  P$H0 <- bis(function(x) { P$H0 <<- x; km_median(ep1("none", "2L", 1826)$os) }, 4.6,
              P$H0 / 3, P$H0 * 3, incr = FALSE)
  cat("round", rep, "\n"); print(signif(unlist(P), 3)); print(signif(unlist(pop[c("KG", "KIMM")]), 3))
}
