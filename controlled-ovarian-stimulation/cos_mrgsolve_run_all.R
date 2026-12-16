## Driver that reproduces cos_mrgsolve_run_output.txt from the mrgsolve model.
## Run from this directory:  LANG=C.UTF-8 Rscript cos_mrgsolve_run_all.R
options(warn = -1)
suppressMessages(source("cos_mrgsolve_model.R"))
TE <- 34
row <- function(tag, pt, pr) {
  r <- cos_endpoints(run_cos(mod, pt, pr, tend = TE)); r[is.na(r)] <- 0
  cat(sprintf("%-46s %5.1f %6.0f %6.2f %5.1f %5.1f %5.1f %6.2f %5.1f %5.2f %4.0f | %5.1f %5.2f %5.2f %5.1f\n",
    tag, r$stim_days, r$E2_trig, r$P4_trig, r$foll11, r$oocytes, r$MII,
    r$AUC_vegf, r$HCT_max, r$ASC_max, r$OHSS, r$MII, r$blast, r$euploid, 100*r$CLBR))
  invisible(r)
}
cat(sprintf("%-46s %5s %6s %6s %5s %5s %5s %6s %5s %5s %4s | %5s %5s %5s %5s\n",
  "scenario","dstim","E2trg","P4trg","foll","OPU","MII","AUCveg","Hct","asc","OHSS","MII","blast","eupl","CLBR"))
row("S0  natural cycle (no drugs)", PT_NORMAL, cos_protocol(fsh_dose=0, ant_start=0, trigger="none", fresh=FALSE, name="natural"))
row("S1  antagonist + rFSH 150 + hCG 10000", PT_NORMAL, cos_protocol(luteal_p4=600, name="standard-150"))
row("S2  individualised low dose (rFSH 100)", PT_NORMAL, cos_protocol(fsh_dose=100, luteal_p4=600, name="indiv-100"))
row("S3  high responder, rFSH 150 + hCG", PT_PCOS, cos_protocol(luteal_p4=600, name="hi-hcg"))
row("S4  high responder, agonist trigger + freeze-all", PT_PCOS, cos_protocol(trigger="ago", fresh=FALSE, name="hi-ago-freeze"))
row("S5  high responder, rFSH 75 + hCG", PT_PCOS, cos_protocol(fsh_dose=75, luteal_p4=600, name="hi-75"))
row("S6  high responder, hCG + cabergoline 0.5 mg", PT_PCOS, cos_protocol(cab=TRUE, luteal_p4=600, name="hi-cab"))
row("S7  high responder, coasting (FSH stop CD8)", PT_PCOS, cos_protocol(fsh_stop=8, luteal_p4=600, name="hi-coast"))
row("S8  poor responder, rFSH 300", PT_POOR, cos_protocol(fsh_dose=300, luteal_p4=600, name="poor-300"))
row("S9  poor responder, rFSH 225 + hMG LH 75", PT_POOR, cos_protocol(fsh_dose=225, hmg_lh=75, luteal_p4=600, name="poor-LH"))
row("S10 corifollitropin alfa 150 ug single", PT_NORMAL, cos_protocol(cori=150, luteal_p4=600, name="cori"))
row("S11 NO antagonist (premature LH surge)", PT_NORMAL, cos_protocol(ant_start=0, luteal_p4=600, name="no-ant"))
row("S12 dual trigger (agonist + hCG 1500)", PT_PCOS, cos_protocol(trigger="dual", luteal_p4=600, name="dual"))
row("S13 agonist trigger + FRESH transfer", PT_PCOS, cos_protocol(trigger="ago", fresh=TRUE, luteal_p4=600, name="ago-fresh"))
row("S14 hCG trigger, retrieval delayed to 40 h", PT_NORMAL, cos_protocol(opu_delay=40/24, luteal_p4=600, name="opu40"))
row("S15 age 41, AFC 8, rFSH 300", PT_OLDER, cos_protocol(fsh_dose=300, luteal_p4=600, name="age41"))
row("S16 high responder, hCG + freeze-all", PT_PCOS, cos_protocol(fresh=FALSE, name="hi-hcg-freeze"))
row("S17 high responder, PPOS + agonist trigger", PT_PCOS, cos_protocol(ppos=TRUE, ant_start=0, trigger="ago", fresh=FALSE, name="PPOS"))
row("S18 AFC 32, hCG 10000 + fresh transfer", PT_EXTREME, cos_protocol(luteal_p4=600, name="xs-hcg"))
row("S19 AFC 32, agonist trigger + freeze-all", PT_EXTREME, cos_protocol(trigger="ago", fresh=FALSE, name="xs-ago"))
row("S20 AFC 32, hCG + cabergoline + freeze-all", PT_EXTREME, cos_protocol(cab=TRUE, fresh=FALSE, name="xs-cab"))
row("S21 AFC 32, hCG 10000 + freeze-all", PT_EXTREME, cos_protocol(fresh=FALSE, name="xs-fa"))

cat("\nA. FSH DOSE SWEEP\n"); TE <- 30
for (a in c(12,25)) for (d in c(75,112,150,225,300,450))
  row(sprintf("AFC %d / %d IU", a, d), list(AFC=a, T50=9, TONE=ifelse(a==12,1.0,1.8), AGE=ifelse(a==12,32,31)),
      cos_protocol(fsh_dose=d, luteal_p4=600, name="sweepA"))

cat("\nB. TRIGGER SWEEP (AFC 32, freeze-all)\n")
for (h in c(10000,5000,2500,1500))
  row(sprintf("hCG %d IU", h), PT_EXTREME, cos_protocol(hcg_dose=h, fresh=FALSE, name="B"))
row("dual (ago + hCG 1500)", PT_EXTREME, cos_protocol(trigger="dual", fresh=FALSE, name="B"))
row("agonist 0.2 mg alone", PT_EXTREME, cos_protocol(trigger="ago", fresh=FALSE, name="B"))

cat("\nB2. luteal day-7 P4 (freeze-all arms, no exogenous P4)\n")
for (nm in c("hcg","dual","ago")) {
  pr <- cos_protocol(trigger=nm, fresh=FALSE, name=nm)
  o <- run_cos(mod, PT_EXTREME, pr, tend=TE)
  cat(sprintf("  %-6s  LHEQ peak %6.1f   P4 lut7 %6.2f\n", nm, max(o$LHEQOUT), cos_endpoints(o)$P4_lut7))
}

cat("\nC. RETRIEVAL TIMING (AFC 12)\n")
for (h in c(28,32,34,36,38,40,44))
  row(sprintf("%d h", h), PT_NORMAL, cos_protocol(opu_delay=h/24, luteal_p4=600, name="C"))

cat("\nD. RESERVE SWEEP\n")
for (a in c(4,6,9,12,16,20,25,32))
  row(sprintf("AFC %d", a), list(AFC=a, T50=9, TONE=1, AGE=32), cos_protocol(luteal_p4=600, name="D"))

cat("\nE. ANTAGONIST START DAY (AFC 12)\n")
for (s in c(0,4,5,6,7,8)) {
  pr <- cos_protocol(ant_start=s, luteal_p4=600, name="E")
  o <- run_cos(mod, PT_NORMAL, pr, tend=TE); r <- cos_endpoints(o)
  cat(sprintf("  ant CD%-3d  LHmax %5.1f  surge %-3s  dstim %5.1f  OPU %5.1f  MII %5.1f\n",
      s, max(o$LH[o$time < o$ttrig[1]]), ifelse(max(o$LH[o$time < o$ttrig[1]])>12,"YES","no"), r$stim_days, r$oocytes, r$MII))
}

cat("\nF. AGE SWEEP (AFC 12)\n")
for (ag in c(28,32,36,39,42,44))
  row(sprintf("age %d", ag), list(AFC=12, T50=9, TONE=1, AGE=ag), cos_protocol(luteal_p4=600, name="F"))

cat("\nG. NATURAL CYCLE DETAIL\n"); TE <- 34
o <- run_cos(mod, PT_NORMAL, cos_protocol(fsh_dose=0, ant_start=0, trigger="none", fresh=FALSE, name="nat"), tend=32)
i <- which.max(o$E2); cat(sprintf("  E2 peak %.0f pg/mL at day %.1f\n", o$E2[i], o$time[i]))
i <- which.max(o$LH); cat(sprintf("  LH peak %.1f IU/L at day %.1f\n", o$LH[i], o$time[i]))
cat(sprintf("  FSH day1 %.1f -> min %.2f IU/L\n", o$FSHTOTAL[1], min(o$FSHTOTAL[o$time<14])))
cat(sprintf("  max follicle diameter %.1f mm; NF11 max %.2f\n", max(o$D1,o$D2,o$D3,o$D4,o$D5,o$D6,o$D7,o$D8,o$D9,o$D10), max(o$NF11)))
cat(sprintf("  mid-luteal P4 (day 21) %.1f ng/mL ; luteal LH %.2f\n",
    approx(o$time,o$P4,21)$y, approx(o$time,o$LH,21)$y))
cat("\ndone.\n")
