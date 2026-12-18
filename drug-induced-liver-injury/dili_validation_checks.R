# =============================================================================
# DILI QSP model - validation check suite
# =============================================================================
# 72 assertions over the committed mrgsolve model. Run with:
#     Rscript dili_validation_checks.R
# Groups:
#   A  the untreated baseline is an exact steady state in all 33 states
#   B  all 13 scenarios run and return finite summaries
#   C  the NAC antidote window is monotone in start time for every host
#   D  the dose threshold is emergent and lands between 280 and 300 mg/kg
#   E  injury depends on the RATE of delivery, not the total dose
#   F  the isolated JNK-Sab loop is bistable in the right redox band
#   G  Hy's Law separates into a rate arm (ALT) and a reserve arm (TBIL)
#   H  the injury phenotype follows from the drug archetype, not a parameter
#   I  therapeutic dosing is harmless
#   J  severing the JNK-Sab loop abolishes injury (Sab-null phenotype)
# Added by the 2026-12-18 validation.
# =============================================================================

source("dili_mrgsolve_model.R"); options(width=200)
P<-0; F<-0
ck <- function(name, cond, got="") { if (isTRUE(cond)) { P<<-P+1 }
  else { F<<-F+1; cat("  [FAIL]", name, got, "\n") } }

# --- A. baseline is an exact steady state (33 states) -----------------------
b <- as.data.frame(mrgsim(mod, end=2000, delta=500))
sts <- c("AGUT","AC","AP","ALIV","PAPS","UDPGA","RM","GSH","CYS","ADD","ROS","NRF2",
 "MITO","ATP","JNK","BAH","BAP","HEP","HEPS","NECR","DAMP","KC","TNF","IL10",
 "TCELL","TREG","ALT","AST","TBIL","ALP","FV","MIR","NACC")
for (s in sts) { a<-b[[s]][1]; z<-b[[s]][nrow(b)]
  d <- if (abs(a)>1e-9) abs((z-a)/a) else abs(z)
  ck(paste("steady:",s), d < 1e-3, sprintf("(%.5g -> %.5g)", a, z)) }

# --- B. all 13 scenarios run and give finite output -------------------------
sc <- scenarios()
for (k in names(sc)) {
  r <- try(summarise_run(do.call(sim_dili, sc[[k]]$args)), silent=TRUE)
  ck(paste("scenario", k), !inherits(r,"try-error") && all(is.finite(as.matrix(r[,sapply(r,is.numeric)]))))
}

# --- C. NAC window monotone in every host (the defect fixed today) ----------
nw <- analysis_nac_window(c(2,4,6,8,10,12,14,16,20,24,32,48))
for (h in unique(nw$host)) {
  v <- nw$lost_mass[nw$host==h & !is.na(nw$nac_start)]
  ck(paste("NAC monotone:", h), all(diff(v) >= -1e-9), paste(round(v,4), collapse=" "))
}
# untreated must be the worst in each host
for (h in unique(nw$host)) {
  v <- nw$lost_mass[nw$host==h]; un <- nw$lost_mass[nw$host==h & is.na(nw$nac_start)]
  ck(paste("NAC: untreated worst:", h), un >= max(v)-1e-9)
}

# --- D. dose threshold is emergent and in the right place -------------------
dt <- analysis_dose_threshold(seq(200,400,by=10))
ck("threshold: 250 mg/kg benign", dt$lost_mass[dt$dose_mgkg==250] < 0.01)
ck("threshold: 350 mg/kg severe", dt$lost_mass[dt$dose_mgkg==350] > 0.5)
ck("threshold: monotone in dose", all(diff(dt$lost_mass) > -1e-9))
kn <- dt$dose_mgkg[which(dt$lost_mass > 0.05)[1]]
ck("threshold: knee in 280-300", kn >= 280 && kn <= 300, paste("knee =",kn))

# --- E. rate, not dose ------------------------------------------------------
rv <- analysis_rate_vs_dose()
ck("rate: bolus worst", rv$lost_mass[1] == max(rv$lost_mass))
ck("rate: 48 h spread benign", rv$lost_mass[nrow(rv)] < 0.001)
ck("rate: monotone in spread", all(diff(rv$lost_mass) < 1e-9))

# --- F. bistability of the isolated JNK-Sab loop ----------------------------
bs <- analysis_bistability(seq(0.6,1.6,by=0.05))
ck("bistable window exists", any(bs$regime=="bistable"))
ck("high redox = OFF", all(bs$regime[bs$g>=0.95]=="monostable-OFF"))
ck("low redox = ON",  all(bs$regime[bs$g<=0.80]=="monostable-ON"))

# --- G. Hy's Law is a rate arm AND a reserve arm ----------------------------
hy <- analysis_hy_law(seq(100,600,by=10))
ck("Hy: ALT arm crosses first", hy$alt_arm_first_at$dose_mgkg < hy$bil_arm_first_at$dose_mgkg)
ck("Hy: reserve needs >10x the lost mass", hy$reserve_to_rate_ratio > 10,
   sprintf("(ratio %.1f)", hy$reserve_to_rate_ratio))

# --- H. phenotype comes from the archetype, not a 'pattern' parameter -------
sB <- summarise_run(do.call(sim_dili, sc$S10$args))
sA <- summarise_run(do.call(sim_dili, sc$S4$args))
sC <- summarise_run(do.call(sim_dili, sc$S11$args))
ck("Drug B is cholestatic (R<=2)", sB$R_ratio <= 2, sprintf("(R=%.2f)", sB$R_ratio))
ck("Drug A is hepatocellular (R>=5)", sA$R_ratio >= 5, sprintf("(R=%.2f)", sA$R_ratio))
ck("Drug B raises ALP", sB$peak_ALP > 300, sprintf("(ALP=%.0f)", sB$peak_ALP))
ck("Drug C: immune, GSH untouched", sC$GSH_nadir > 95, sprintf("(GSH=%.1f)", sC$GSH_nadir))
sC0 <- summarise_run(do.call(sim_dili, c(sc$S11$args[names(sc$S11$args)!="HLA"], list(HLA=0))))
ck("Drug C needs the HLA allele (mass)", sC0$lost_mass < 1e-4 && sC0$lost_mass < sC$lost_mass/100,
   sprintf("(non-carrier %.3g vs carrier %.3g)", sC0$lost_mass, sC$lost_mass))
ck("Drug C non-carrier ALT stays normal", sC0$peak_ALT < 40, sprintf("(ALT=%.2f)", sC0$peak_ALT))

# --- I. therapeutic dosing is safe -----------------------------------------
ck("therapeutic 4 g/d x 7 d harmless", summarise_run(do.call(sim_dili, sc$S1$args))$lost_mass < 1e-6)

# --- J. JNK-Sab loop is load-bearing (Sab-null mice are protected) ---------
l_on  <- summarise_run(sim_dili(dose_mgkg=310, tend=336))$lost_mass
l_off <- summarise_run(sim_dili(dose_mgkg=310, tend=336, KROS_SAB=0))$lost_mass
ck("cutting the loop abolishes injury at 310", l_off < 0.05 && l_on > 0.3,
   sprintf("(on %.3f off %.3f)", l_on, l_off))

cat(sprintf("\n==== CHECKS: %d/%d pass, %d fail ====\n", P, P+F, F))
