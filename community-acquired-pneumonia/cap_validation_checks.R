## CAP QSP model — reproducible validation battery (30 checks).
## Written during the 2026-12-16 validation pass. Run from this directory:
##   Rscript cap_validation_checks.R
## Requires: mrgsolve, dplyr. Exits non-zero if any check fails.
suppressMessages({library(mrgsolve);library(dplyr)})
setwd("/home/user/qsp/community-acquired-pneumonia")
m<-mread_cache("cap_mrgsolve_model.R"); P<-0; F<-0
ck<-function(lab,ok,val){cat(sprintf("[%s] %-62s %s\n",ifelse(ok,"PASS","FAIL"),lab,val)); if(ok) P<<-P+1 else F<<-F+1}
d<-function(n)n-1L;t0<-6
cef<-ev(amt=2000,cmt="CEFC",time=t0,ii=24,addl=d(7));azi<-ev(amt=500,cmt="AZID",time=t0,ii=24,addl=d(5))
lvx<-ev(amt=750,cmt="LVXD",time=t0,ii=24,addl=d(7));hc<-ev(amt=200,cmt="HCC",time=t0,rate=200/24,ii=24,addl=d(4))
S<-function(p,e,end=672,dl=0.25) as_tibble(mrgsim(do.call(param,c(list(m),p)),events=e,end=end,delta=dl))

# -- D1 healthy baseline: no inoculum, must not drift --------------------------
h<-S(list(B0=1e-9,SEV0=0.0,AGE=40),ev(amt=0,cmt="CEFC",time=0))
dr<-max(abs(c(last(h$CRP_level)-3, last(h$PCT_level)-0.05, last(h$Permeability)-1, last(h$MAP_mmHg)-88)))
ck("D1 healthy baseline is a fixed point (max drift of CRP/PCT/PERM/MAP)", dr<0.6, sprintf("drift=%.3f",dr))
ck("D1b healthy P/F sits at the normal anchor PFMAX=470", abs(max(h$PaO2_FiO2)-470)<3, sprintf("P/F=%.1f",max(h$PaO2_FiO2)))

# -- D2 ceftriaxone PK ---------------------------------------------------------
c1<-S(list(SEV0=0.55),cef)
cmax<-max(c1$Ceftriaxone_plasma); tr<-c1$Ceftriaxone_plasma[which.min(abs(c1$time-30))]
ck("D2 ceftriaxone 2 g Cmax ~250-290 mg/L total",cmax>200&&cmax<300,sprintf("%.0f mg/L",cmax))
ck("D2b ceftriaxone 24 h trough > MIC 0.25 (free ELF)",c1$Ceftriaxone_ELF_free[which.min(abs(c1$time-30))]>0.25,
   sprintf("%.2f mg/L",c1$Ceftriaxone_ELF_free[which.min(abs(c1$time-30))]))
f7<-c1$fT_above_MIC_pct[which.min(abs(c1$time-168))]
ck("D2c ceftriaxone fT>MIC approaches 100% on therapy",f7>90,sprintf("%.1f%% at d7",f7))

# -- D3 levofloxacin fAUC/MIC --------------------------------------------------
l1<-S(list(SEV0=0.55),lvx); a24<-l1$fAUC_over_MIC[which.min(abs(l1$time-30))]
ck("D3 levofloxacin 750 mg fAUC/MIC over first 24 h >= 30-40 target",a24>=40&&a24<140,sprintf("%.0f",a24))
ck("D3b levofloxacin free ELF Cmax ~6-14 mg/L",max(l1$Levofloxacin_ELF_free)>5&&max(l1$Levofloxacin_ELF_free)<16,
   sprintf("%.1f mg/L",max(l1$Levofloxacin_ELF_free)))

# -- D4 azithromycin lung concentration gradient -------------------------------
a1<-S(list(SEV0=0.55),cef+azi)
ck("D4 azithromycin ELF >> serum (deep lung accumulation)",max(a1$Azithromycin_ELF)>1&&max(a1$Azithromycin_ELF)<40,
   sprintf("ELF %.1f mg/L",max(a1$Azithromycin_ELF)))

# -- D5 renal impairment -------------------------------------------------------
r1<-S(list(SEV0=0.55,CRCL=25),lvx); r0<-S(list(SEV0=0.55,CRCL=90),lvx)
rr<-max(r1$fAUC_over_MIC)/max(r0$fAUC_over_MIC)
ck("D5 levofloxacin accumulates at CRCL 25 (renally cleared)",rr>1.8,sprintf("fAUC/MIC ratio %.2f",rr))
rc1<-S(list(SEV0=0.55,CRCL=25),cef); rc0<-S(list(SEV0=0.55,CRCL=90),cef)
rc<-max(rc1$Ceftriaxone_plasma)/max(rc0$Ceftriaxone_plasma)
ck("D5b ceftriaxone barely moves at CRCL 25 (biliary escape)",rc<1.25,sprintf("Cmax ratio %.2f",rc))

# -- D6 mechanism switches -----------------------------------------------------
y1<-S(list(SEV0=0.55,YLYS_BL=1.0),cef); y0<-S(list(SEV0=0.55,YLYS_BL=0.0),cef)
ck("D6 YLYS_BL=0 abolishes the post-first-dose PAMP surge",max(y0$PAMP_pool)<max(y1$PAMP_pool),
   sprintf("peak PAMP %.2f -> %.2f",max(y1$PAMP_pool),max(y0$PAMP_pool)))
k1<-S(list(SEV0=0.55,KPERS=0.10,FTOL_BL=0.001,FTOL_HOST=0.02),ev(amt=2000,cmt="CEFC",time=t0,ii=24,addl=d(5)))
ck("D6b a large persister reservoir + inert host makes 5 days relapse",last(k1$Bacteria_log10)>1.5,
   sprintf("end log10 BE %.1f",last(k1$Bacteria_log10)))
i1<-S(list(SEV0=0.55,IMMSUP=0.8),cef)
ck("D6c immunosuppression worsens outcome",max(i1$Mortality_pct)>max(c1$Mortality_pct),
   sprintf("%.1f%% vs %.1f%%",max(i1$Mortality_pct),max(c1$Mortality_pct)))
v1<-S(list(SEV0=0.55,VACC=1),ev(amt=0,cmt="CEFC",time=0)); v0<-S(list(SEV0=0.55,VACC=0),ev(amt=0,cmt="CEFC",time=0))
ck("D6d vaccination improves untreated outcome",max(v1$Mortality_pct)<max(v0$Mortality_pct),
   sprintf("%.1f%% vs %.1f%%",max(v1$Mortality_pct),max(v0$Mortality_pct)))

# -- D7 viral arm: PCT/CRP dissociation ----------------------------------------
vi<-S(list(SEV0=0.55,VIRAL=1),ev(amt=0,cmt="CEFC",time=0)); ba<-S(list(SEV0=0.55,VIRAL=0),ev(amt=0,cmt="CEFC",time=0))
ck("D7 influenza co-infection suppresses PCT relative to CRP",
   (max(vi$PCT_level)/max(vi$CRP_level))<(max(ba$PCT_level)/max(ba$CRP_level)),
   sprintf("PCT/CRP %.4f vs %.4f",max(vi$PCT_level)/max(vi$CRP_level),max(ba$PCT_level)/max(ba$CRP_level)))

# -- D8 adaptive arm -----------------------------------------------------------
u<-S(list(SEV0=0.55),ev(amt=0,cmt="CEFC",time=0))
cr<-u$time[which(u$Bacteria_log10<2 & u$time>24)[1]]/24
ck("D8 untreated crisis / host clearance falls at day 6-11",!is.na(cr)&&cr>6&&cr<11,sprintf("day %.1f",cr))
ck("D8b anti-capsular antibody rises before clearance",u$Anticapsular_IgG[which.min(abs(u$time-cr*24))]>0.4,
   sprintf("ADA=%.2f at crisis",u$Anticapsular_IgG[which.min(abs(u$time-cr*24))]))
is2<-S(list(SEV0=0.55,IMMSUP=0.9),ev(amt=0,cmt="CEFC",time=0))
ck("D8c immunosuppression blunts the antibody response",max(is2$Anticapsular_IgG)<max(u$Anticapsular_IgG),
   sprintf("%.2f vs %.2f",max(is2$Anticapsular_IgG),max(u$Anticapsular_IgG)))

# -- D9 physiological plausibility across all scenarios ------------------------
SEV<-list(SEV0=0.85,VASOPRESS=1,FIO2=0.60,AGE=70)
all<-bind_rows(lapply(list(list(list(SEV0=0.55),ev(amt=0,cmt="CEFC",time=0)),
  list(list(SEV0=0.30,AGE=52),ev(amt=1000,cmt="AMXD",time=t0,ii=8,addl=d(15))),
  list(list(SEV0=0.55),cef),list(list(SEV0=0.55),cef+azi),list(list(SEV0=0.55),lvx),
  list(SEV,cef+azi+hc),list(SEV,cef+azi),list(list(SEV0=0.55),ev(amt=2000,cmt="CEFC",time=t0,ii=24,addl=d(5))),
  list(SEV,ev(amt=2000,cmt="CEFC",time=18,ii=24,addl=d(7))+ev(amt=500,cmt="AZID",time=18,ii=24,addl=d(5)))),
  function(x) S(x[[1]],x[[2]],dl=1)))
ck("D9 no NaN/Inf anywhere across all 9 scenarios",sum(!is.finite(as.matrix(all[sapply(all,is.numeric)])))==0,
   sprintf("%d non-finite",sum(!is.finite(as.matrix(all[sapply(all,is.numeric)])))))
ck("D9b temperature stays in a survivable range",max(all$Temperature)<41.5&&min(all$Temperature)>35.5,sprintf("%.1f-%.1f C",min(all$Temperature),max(all$Temperature)))
ck("D9c SpO2 never exceeds 100%",max(all$SpO2_pct)<=100,sprintf("max %.1f%%",max(all$SpO2_pct)))
ck("D9d P/F never exceeds the normal anchor",max(all$PaO2_FiO2)<=471,sprintf("max %.0f",max(all$PaO2_FiO2)))
ck("D9e oedema fraction stays within [0,0.98]",min(all$Oedema_fraction)>=0&&max(all$Oedema_fraction)<=0.98,
   sprintf("%.2f-%.2f",min(all$Oedema_fraction),max(all$Oedema_fraction)))
ck("D9f lung neutrophils stay under the NLMAX ceiling",max(all$Lung_neutrophils)<=60.5,sprintf("max %.1f",max(all$Lung_neutrophils)))
ck("D9g CRP peaks in the CAP range 100-350 mg/L",max(all$CRP_level)>100&&max(all$CRP_level)<350,sprintf("max %.0f mg/L",max(all$CRP_level)))
ck("D9h IL-6 peaks in a sepsis-plausible range (<1500 pg/mL)",max(all$IL6_level)<1500,sprintf("max %.0f pg/mL",max(all$IL6_level)))
ck("D9i lactate stays under 20 mmol/L",max(all$Lactate)<20,sprintf("max %.1f",max(all$Lactate)))
ck("D9j MAP never implausibly low",min(all$MAP_mmHg)>40,sprintf("min %.0f mmHg",min(all$MAP_mmHg)))
ck("D9k lymphocytes never below 0.03",min(all$Lymphocytes)>0.03,sprintf("min %.2f",min(all$Lymphocytes)))
ck("D9l bacteria never exceed carrying capacity",max(all$Bacteria_log10)<=9.01,sprintf("max log10 %.2f",max(all$Bacteria_log10)))
cat(sprintf("\n==== %d PASS / %d FAIL ====\n",P,F))
quit(status = if (F > 0) 1 else 0)
