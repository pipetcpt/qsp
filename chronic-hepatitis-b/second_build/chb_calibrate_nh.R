## =====================================================================
## CHB QSP v2 — stage 2 calibration: natural history (fibrosis and HCC)
##   Rscript chb_calibrate_nh.R   ->  appends to chb_calibration_output.txt
##
## Fibrosis and the HCC hazard do not feed back on virology, so they are
## fitted after the virological stage. Fitted to the two REVEAL extremes only
##   Iloeje 2006 (PMID 16530509): cirrhosis at 11 y, 4.5 % (<300 copies/mL)
##                                and 36.2 % (>=1e6 copies/mL)
##   Chen 2006 (16391218): HCC at 11.4 y, 1.3 % and 14.9 % in the same strata
## The middle strata, the NUC treatment effect (Liaw 2004) and fibrosis
## regression (Marcellin 2013) are held out and checked in chb_validate.R.
## =====================================================================
setwd(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1]))))
source("chb_mrgsolve_model.R")

N  <- as.numeric(Sys.getenv("N", 1500))
rv <- chb_screen(chb_vp(N, "reveal", 303))
strata <- function(V) cut(V*COPIES_PER_IU, c(-Inf, 300, 1e4, 1e5, 1e6, Inf),
                          labels = c("<300", "300-1e4", "1e4-1e5", "1e5-1e6", ">=1e6"), right = FALSE)

nh <- function(par, fsd = NULL) {
  if (!is.null(fsd)) { set.seed(55); rv$FPROP <- exp(rnorm(nrow(rv), 0, fsd)) }
  o <- chb_run(rv, NULL, end = 4200, delta = 4200, add = c(4018, 4164), par = par)
  b <- at_day(o, 0); st <- strata(b$V)
  list(cirr = tapply(at_day(o, 4018)$FIB >= 3.5, st, mean)*100,
       hcc  = tapply(at_day(o, 4164)$PHCC, st, mean)*100)
}
target <- c(cirr_lo = 4.5, cirr_hi = 36.2, hcc_lo = 1.3, hcc_hi = 14.9)
scale  <- c(cirr_lo = 2.0, cirr_hi = 6.0, hcc_lo = 0.7, hcc_hi = 3.0)

unpack <- function(th) list(KFIB = exp(th[1]), WVF = exp(th[2]), KREG = exp(th[3]),
                            H0 = exp(th[4]), BV = exp(th[5]), BF = exp(th[6]))
FPROP_SD <- function(th) exp(th[7])
metrics <- function(par, fsd = NULL) {
  r <- nh(par, fsd)
  c(cirr_lo = r$cirr[["<300"]], cirr_hi = r$cirr[[">=1e6"]],
    hcc_lo = r$hcc[["<300"]], hcc_hi = r$hcc[[">=1e6"]])
}
LOG <- file("chb_calibration_output.txt", open = "at")
say <- function(...) { cat(..., "\n", file = LOG); cat(..., "\n"); flush(LOG) }
say("\n\n== Stage 2: natural history (REVEAL) ==")
say("Fitted:", format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"), "| virtual cohort n =", nrow(rv))

best <- Inf
obj <- function(th) {
  p <- unpack(th)
  m <- tryCatch(metrics(p, FPROP_SD(th)), error = function(e) NULL)
  if (is.null(m) || any(!is.finite(m))) return(1e6)
  f <- sum(((m - target)/scale)^2)
  if (f < best) { best <<- f; saveRDS(th, "chb_theta_nh.rds"); say(sprintf("  SSE %.2f", f)) }
  f
}
th0 <- c(log(5.27e-4), log(0.64), log(8.6e-4), log(8.5e-7), log(0.21), log(0.64), log(1.0))
if (file.exists("chb_theta_nh.rds")) th0 <- readRDS("chb_theta_nh.rds")
fit <- optim(th0, obj, method = "Nelder-Mead",
             control = list(maxit = as.numeric(Sys.getenv("MAXIT", 400)), reltol = 1e-4))
th <- readRDS("chb_theta_nh.rds"); p <- unpack(th); fsd <- FPROP_SD(th); m <- metrics(p, fsd)
say("\nFitted natural-history parameters:")
for (k in names(p)) say(sprintf("  %-5s = %.5g", k, p[[k]]))
say("\nAnchors (model vs target):")
for (k in names(target)) say(sprintf("  %-8s model %7.2f  target %7.2f", k, m[[k]], target[[k]]))
say(sprintf("  FPROP_SD = %.4g (population)", fsd))
r <- nh(p, fsd)
say("\nAll strata (held out except the two extremes):")
for (s in names(r$cirr)) say(sprintf("  %-9s cirrhosis %6.2f %%   HCC %6.2f %%", s, r$cirr[[s]], r$hcc[[s]]))
say(sprintf("\nFinal SSE %.2f (convergence code %d)", best, fit$convergence))
close(LOG)

## write the fitted values into the model defaults
mf <- readLines("chb_mrgsolve_model.R")
for (nm in names(p)) {
  k <- grep(sprintf("^%s\\s*:", nm), mf); stopifnot(length(k) == 1)
  parts <- strsplit(mf[k], ":", fixed = TRUE)[[1]]
  mf[k] <- sprintf("%-6s: %-6s :%s", nm, format(signif(p[[nm]], 5), scientific = FALSE),
                   paste(parts[-(1:2)], collapse = ":"))
}
stopifnot(is.finite(fsd))
mf <- sub("(FPROP_SD = )[0-9.NA]+", sprintf("\\1%-4s", signif(fsd, 4)), mf)
writeLines(mf, "chb_mrgsolve_model.R")
cat("Synced 6 natural-history parameters into chb_mrgsolve_model.R\n")
