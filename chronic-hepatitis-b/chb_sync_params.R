## =====================================================================
## Write the fitted parameters from chb_calibrate.R into the defaults of
## chb_mrgsolve_model.R, so the model file itself carries the calibrated
## values and chb_validate.R needs no overrides.
##   Rscript chb_sync_params.R
## =====================================================================
setwd(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1]))))
stopifnot(file.exists("chb_theta_best.rds"))

## unpack() needs chb_pop_par and the model helpers
source("chb_mrgsolve_model.R")

## unpack() lives in chb_calibrate.R; read it without running the fit
src <- readLines("chb_calibrate.R")
i <- grep("^th_names <- ", src)[1]; j <- grep("^th0 <- ", src)[1]
eval(parse(text = paste(src[i:(j - 1)], collapse = "\n")))

th <- readRDS("chb_theta_best.rds")
u  <- unpack(th)

mf <- readLines("chb_mrgsolve_model.R")
set_param <- function(lines, name, value) {
  k <- grep(sprintf("^%s\\s*:", name), lines)
  stopifnot(length(k) == 1)
  parts <- strsplit(lines[k], ":", fixed = TRUE)[[1]]
  desc  <- paste(parts[-(1:2)], collapse = ":")
  lines[k] <- sprintf("%-6s: %-6s :%s", name, format(signif(value, 5), scientific = FALSE), desc)
  lines
}
for (nm in names(u$par)) mf <- set_param(mf, nm, u$par[[nm]])

set_pop <- function(lines, name, value) {
  k <- grep(sprintf("\\b%s *= *[-0-9.]+", name), lines)
  k <- k[k > grep("^chb_pop_par <- list", lines)[1] & k < grep("^chb_vp <- function", lines)[1]]
  stopifnot(length(k) == 1)
  lines[k] <- sub(sprintf("(\\b%s *= *)[-0-9.]+", name), sprintf("\\1%s", signif(value, 4)), lines[k])
  lines
}
for (nm in c("E_MED", "E_SD", "X_EPLUS", "X_ENEG", "ALTN_SD")) mf <- set_pop(mf, nm, u$pp[[nm]])

writeLines(mf, "chb_mrgsolve_model.R")
cat("Synced", length(u$par), "model parameters and 5 population parameters.\n")
for (nm in names(u$par)) cat(sprintf("  %-8s %.5g\n", nm, u$par[[nm]]))
for (nm in c("E_MED", "E_SD", "X_EPLUS", "X_ENEG", "ALTN_SD")) cat(sprintf("  %-8s %.5g (population)\n", nm, u$pp[[nm]]))
