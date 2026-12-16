## CAP v2 validation suite — run from the disease directory
suppressMessages({library(mrgsolve); library(dplyr)})
SO  <- tempdir()
mod <- mread("cap_mrgsolve_model.R", project=".", soloc=SO)
sim <- function(ev=NULL, p=list(), end=720, delta=0.5){
  m <- mod; if(length(p)) m <- do.call(param, c(list(m), p))
  if(is.null(ev)) ev <- mrgsolve::ev(amt=0, cmt="CEFC", time=0)
  as.data.frame(mrgsim(m, events=ev, end=end, delta=delta))
}
d<-function(n) n-1L; t0<-78
EV <- list(
  none   = ev(amt=0,cmt="CEFC",time=0),
  cef    = ev(amt=2000,cmt="CEFC",time=t0,ii=24,addl=d(7)),
  cefazi = ev(amt=2000,cmt="CEFC",time=t0,ii=24,addl=d(7))+ev(amt=500,cmt="AZID",time=t0,ii=24,addl=d(5)),
  lvx    = ev(amt=750,cmt="LVXD",time=t0,ii=24,addl=d(7)),
  amx    = ev(amt=1000,cmt="AMXD",time=t0,ii=8,addl=d(45)),
  cef5   = ev(amt=2000,cmt="CEFC",time=t0,ii=24,addl=d(5)),
  cef3   = ev(amt=2000,cmt="CEFC",time=t0,ii=24,addl=d(3)))
hc   <- ev(amt=200,cmt="HCC",time=t0,rate=200/24,ii=24,addl=d(7))
SEVP <- list(LUNGINV=0.55, AMFUN=0.22, SEV0=0.95, VASOPRESS=1, FIO2=0.60, AGE=70)
OUTP <- list(LUNGINV=0.12, AMFUN=0.50, SEV0=0.30, AGE=52)
USEV <- list(LUNGINV=0.55, AMFUN=0.22, SEV0=0.95, AGE=70)

R <- list(); n<-0
chk <- function(group, name, value, lo, hi, src=""){
  n <<- n+1
  ok <- is.finite(value) && value>=lo && value<=hi
  R[[n]] <<- data.frame(i=n, group=group, check=name, value=round(value,3),
                        lo=lo, hi=hi, pass=ok, src=src, stringsAsFactors=FALSE)
  invisible(ok)
}
ttstab <- function(o){ s<-o$time[o$Clinically_stable==1 & o$time>t0]
  if(!length(s)) return(NA_real_); (min(s)-72)/24 }

## ---------------------------------------------------------------- A. STRUCTURE
h <- sim(p=list(B0=0), end=720, delta=720)
vv <- c("TNF_alpha","IL6_level","IL8_level","IL10_level","CRP_level","PCT_level",
        "Lung_neutrophils","Blood_neutrophils","Permeability","Oedema_fraction",
        "Surfactant_function","PaO2_FiO2","Temperature","MAP_mmHg","Lactate",
        "Lymphocytes","Alveolar_macrophage","SPM_level","Mortality_pct")
drift <- max(abs(unlist(h[nrow(h),vv]) - unlist(h[1,vv]))/pmax(abs(unlist(h[1,vv])),1e-9))
chk("structure","healthy state is an exact equilibrium (max |rel drift| over 30 d)",drift,0,1e-6,"model")
hc0 <- sim(p=list(AMFUN=1.0, B0=1e5), end=400, delta=4)
chk("structure","competent host (AMFUN 1) clears a 1e5 inoculum: peak CRP",max(hc0$CRP_level),3,10,"tipping point")
chk("structure","...and never becomes febrile",max(hc0$Temperature),36.6,37.3,"tipping point")
u <- sim(EV$none, end=720, delta=1)
chk("structure","impaired host (AMFUN 0.34) does establish disease: peak burden log10",max(u$Bacteria_log10),8.5,9.1,"tipping point")
allo <- sim(EV$cefazi+hc, SEVP, end=720, delta=0.5)
chk("structure","no NaN/Inf anywhere in the richest scenario",sum(!is.finite(as.matrix(allo))),0,0,"numerics")
chk("structure","mass: bacteraemia never exceeds alveolar burden (log10)",
    max(allo$Bacteraemia_log10 - allo$Bacteria_log10),-99,0,"mass balance")
chk("structure","oedema fraction never exceeds lung involvement",max(allo$Oedema_fraction)-0.55,-99,0,"mass balance")

## ---------------------------------------------------------------------- B. PK
o<-sim(EV$cef,end=300,delta=0.1); w<-o$time>=78 & o$time<=102
chk("PK","ceftriaxone 2 g IV Cmax (mg/L)",max(o$Ceftriaxone_plasma[w]),180,300,"ref 35,36")
chk("PK","ceftriaxone 24-h trough (mg/L)",o$Ceftriaxone_plasma[abs(o$time-101.9)<0.01][1],10,40,"ref 35,36")
chk("PK","ceftriaxone free-ELF Cmax (mg/L)",max(o$Ceftriaxone_ELF_free[w]),6,16,"ref 38")
chk("PK","ceftriaxone fT>MIC at MIC 0.25 (% of therapy)",o$fT_above_MIC_pct[o$time==264][1],90,100,"ref 36")
for(m in c(2,4,8)){ oo<-sim(EV$cef,p=list(MIC_CEF=m),end=300,delta=0.05)
  chk("PK",sprintf("fT>MIC falls with MIC: MIC %g (%%)",m),oo$fT_above_MIC_pct[oo$time==264][1],
      c(`2`=25,`4`=8,`8`=0)[as.character(m)], c(`2`=55,`4`=30,`8`=15)[as.character(m)],"ref 36") }
o<-sim(EV$lvx,end=300,delta=0.1); w<-o$time>=78 & o$time<=102
chk("PK","levofloxacin 750 mg Cmax (mg/L)",max(o$Levofloxacin_plasma[w]),7,13,"ref 34")
chk("PK","levofloxacin 24-h free-ELF AUC/MIC at MIC 1",o$fAUC_over_MIC[abs(o$time-101.9)<0.01][1],55,95,"ref 34,35")
o<-sim(EV$cefazi,end=300,delta=0.1)
chk("PK","azithromycin serum Cmax (mg/L)",max(o$Azithromycin_plasma[o$time>=78&o$time<=102]),0.2,0.7,"ref 37")
chk("PK","azithromycin ELF on day 5 (mg/L)",max(o$Azithromycin_ELF[o$time>=174&o$time<=198]),1,3,"ref 37")
o<-sim(EV$amx,OUTP,end=200,delta=0.05)
chk("PK","amoxicillin 1 g PO Cmax (mg/L)",max(o$Amoxicillin_plasma[o$time>=78&o$time<=86]),9,18,"ref 33,35")
o<-sim(EV$cefazi+hc,SEVP,end=300,delta=0.5)
chk("PK","hydrocortisone 200 mg/d infusion Css (mg/L)",max(o$Hydrocortisone_plasma),0.3,0.6,"ref 39,42")
a<-sim(EV$lvx,end=130,delta=0.1); b<-sim(EV$lvx,p=list(CRCL=25),end=130,delta=0.1)
chk("PK","renal impairment raises levofloxacin Cmax (ratio CRCL25/90)",
    max(b$Levofloxacin_plasma)/max(a$Levofloxacin_plasma),1.3,2.2,"ref 34")
a<-sim(EV$cef,end=130,delta=0.1); b<-sim(EV$cef,p=list(CRCL=25),end=130,delta=0.1)
chk("PK","...but barely moves ceftriaxone (biliary escape, ratio)",
    max(b$Ceftriaxone_plasma)/max(a$Ceftriaxone_plasma),1.0,1.25,"ref 35")

## ------------------------------------------------- C. PRESENTATION PHENOTYPE
w <- sim(EV$cefazi, end=720, delta=0.5); p<-which.min(abs(w$time-72))
chk("presentation","ward CAP admission CRP (mg/L)",w$CRP_level[p],80,250,"ref 47-49")
chk("presentation","ward CAP admission PCT (ng/mL)",w$PCT_level[p],0.5,10,"ref 47-49")
chk("presentation","ward CAP admission temperature (degC)",w$Temperature[p],38.0,39.5,"clinical")
chk("presentation","ward CAP admission IL-6 (pg/mL)",w$IL6_level[p],50,350,"ref 50-52")
chk("presentation","ward CAP admission TNF-a (pg/mL)",w$TNF_alpha[p],10,80,"ref 50-52")
chk("presentation","ward CAP admission SpO2 on air (%)",w$SpO2_pct[p],88,96,"clinical")
chk("presentation","ward CAP admission blood neutrophils (10^9/L)",w$Blood_neutrophils[p],8,20,"clinical")
chk("presentation","ward CAP admission lymphocytes (10^9/L)",w$Lymphocytes[p],0.4,1.4,"ref 51")
s <- sim(EV$cefazi, SEVP, end=720, delta=0.5)
chk("presentation","severe CAP admission CRP (mg/L)",s$CRP_level[p],150,400,"ref 47-49")
chk("presentation","severe CAP admission PCT (ng/mL)",s$PCT_level[p],5,50,"ref 47-49")
chk("presentation","severe CAP admission PaO2/FiO2",s$PaO2_FiO2[p],100,250,"ref 55-57")
chk("presentation","severe CAP admission lactate (mmol/L)",s$Lactate[p],2,6,"clinical")
chk("presentation","severe CAP admission SOFA",s$SOFA_score[p],5,11,"ref 11")
chk("presentation","severe CAP admission IL-6 (pg/mL)",s$IL6_level[p],300,1200,"ref 50-52")
o<-sim(EV$amx,OUTP,end=720,delta=0.5)
chk("presentation","outpatient CAP admission CRP (mg/L)",o$CRP_level[p],30,150,"ref 47-49")
chk("presentation","outpatient CAP CURB-65",o$CURB65[p],0,1,"ref 10")

## ------------------------------------------- D. NATURAL HISTORY (no antibiotic)
for(tag in c("ward","severe")){
  uu <- sim(EV$none, if(tag=="ward") list() else USEV, end=720, delta=1)
  cr <- uu$time[uu$Bacteria_log10 < 4]; cr <- if(length(cr)) min(cr)/24 else NA_real_
  chk("natural history",sprintf("%s: untreated crisis / turnover (day from inoculation)",tag),cr,5.5,10,"ref 2,3")
  chk("natural history",sprintf("%s: burden plateau before the crisis (log10)",tag),
      uu$Bacteria_log10[uu$time==120],8.4,9.1,"ref 2,3")
  chk("natural history",sprintf("%s: survivors are afebrile by day 12",tag),
      uu$Temperature[uu$time==288],36.5,37.5,"ref 2,3")
}
uw <- sim(EV$none, end=720, delta=1); us <- sim(EV$none, USEV, end=720, delta=1)
chk("natural history","untreated non-severe 28-d mortality (%)",max(uw$Mortality_pct),5,25,"ref 2,3,58")
chk("natural history","untreated severe 28-d mortality (%)",max(us$Mortality_pct),60,90,"ref 2,3,58")
chk("natural history","opsonic arm peaks between day 6 and day 12",
    us$time[which.max(us$Opsonic_capacity)]/24,5.5,12,"ref 20-23")
na <- sim(EV$none, c(USEV, list(ADMAX=0)), end=720, delta=4)
chk("natural history","falsifier: with ADMAX = 0 the host never clears (day-20 burden log10)",
    na$Bacteria_log10[na$time==480],8,9.2,"falsifier")

## ------------------------------------------------- E. ANTIBIOTIC EFFECTIVENESS
w <- sim(EV$cefazi, end=720, delta=0.5)
ster <- w$time[w$Bacteria_log10 < 2]; ster <- (min(ster)-t0)/24
chk("antibiotic","ceftriaxone+azithro sterilises the alveolus (days from 1st dose)",ster,0.5,3,"ref 24-26")
chk("antibiotic","time to clinical stability, ward CAP (days from presentation)",ttstab(w),1.5,4.5,"Halm 1998")
chk("antibiotic","...and in severe CAP",ttstab(sim(EV$cefazi,SEVP,end=720,delta=0.5)),3,7,"Halm 1998")
chk("antibiotic","CRP half-life after sterilisation (h)",
    { cr<-w[w$time>=150&w$time<=250,]; -log(2)/coef(lm(log(cr$CRP_level-3)~cr$time))[2] },15,24,"ref 47")
chk("antibiotic","PCT half-life after sterilisation (h)",
    { pc<-w[w$time>=150&w$time<=250,]; -log(2)/coef(lm(log(pc$PCT_level-0.05)~pc$time))[2] },18,30,"ref 48,49")
chk("antibiotic","PCT falls faster than CRP (ratio of day-5 to peak)",
    (w$PCT_level[w$time==192]/max(w$PCT_level)) / (w$CRP_level[w$time==192]/max(w$CRP_level)),0,1,"ref 48,49")
c8<-sim(EV$cef,end=720,delta=1); c5<-sim(EV$cef5,end=720,delta=1); c3<-sim(EV$cef3,end=720,delta=1)
chk("antibiotic","8-day course: no relapse (day-28 burden log10)",c8$Bacteria_log10[c8$time==720],0,0.5,"Uranga 2016")
chk("antibiotic","5-day course: no relapse (day-28 burden log10)",c5$Bacteria_log10[c5$time==720],0,0.5,"Uranga 2016")
chk("antibiotic","3-day course leaves a larger persister reservoir than 5 days",
    max(c3$Persisters_log10[c3$time>200]) - max(c5$Persisters_log10[c5$time>200]),0,99,"Dinh 2021")
c5n<-sim(EV$cef5,p=list(ADMAX=0),end=720,delta=1)
chk("antibiotic","falsifier: ADMAX = 0 makes the 5-day course relapse (day-28 log10)",
    c5n$Bacteria_log10[c5n$time==720],6,9.2,"falsifier")
chk("antibiotic","levofloxacin clears by the concentration-dependent route (day-7 log10)",
    sim(EV$lvx,end=720,delta=1)$Bacteria_log10[241],0,0.5,"ref 34")
chk("antibiotic","amoxicillin cures outpatient CAP (day-14 log10)",
    sim(EV$amx,OUTP,end=720,delta=1)$Bacteria_log10[409],0,0.5,"ref 33")
chk("antibiotic","fully resistant isolate (MIC 16): burden unchanged 48 h after the 1st dose",
    sim(EV$cef,p=list(MIC_CEF=16),end=720,delta=1)$Bacteria_log10[127],8,9.2,"ref 36")

## ------------------------------------------------------- F. LYSIS / MACROLIDE
a <- sim(EV$cef, end=140, delta=0.25)
b <- sim(EV$cef, p=list(YLYS_BL=0.05), end=140, delta=0.25)
surge_a <- max(a$PAMP_pool[a$time>t0 & a$time<t0+12]) / a$PAMP_pool[abs(a$time-t0)<0.01][1]
surge_b <- max(b$PAMP_pool[b$time>t0 & b$time<t0+12]) / b$PAMP_pool[abs(b$time-t0)<0.01][1]
chk("lysis/macrolide","beta-lactam gives a post-first-dose PAMP surge (peak/pre ratio)",surge_a,1.1,3,"ref 24-26")
chk("lysis/macrolide","falsifier: the surge disappears with YLYS_BL = 0.05",surge_b,0.5,1.02,"falsifier")
ca <- sim(EV$cef, SEVP, end=720, delta=1); cz <- sim(EV$cefazi, SEVP, end=720, delta=1)
chk("lysis/macrolide","adding azithromycin lowers the day-3 IL-8 in severe CAP (% reduction)",
    100*(1-cz$IL8_level[cz$time==150]/ca$IL8_level[ca$time==150]),3,45,"ref 27-32")
czr <- sim(EV$cefazi, c(SEVP, list(MIC_AZI=64)), end=720, delta=1)
ben_s <- max(ca$Mortality_pct) - max(cz$Mortality_pct)
ben_r <- max(ca$Mortality_pct) - max(czr$Mortality_pct)
chk("lysis/macrolide","macrolide helps in severe CAP (absolute mortality points)",ben_s,0.3,8,"ref 27-32")
chk("lysis/macrolide","MACROLIDE PARADOX: most of the benefit survives ermB resistance (fraction kept)",
    ben_r/ben_s,0.6,1.05,"ref 27-32")
chk("lysis/macrolide","falsifier: with IMAX_MAC/IMAX_PLY = 0 the resistant macrolide does nothing",
    { m0<-sim(EV$cefazi, c(SEVP,list(MIC_AZI=64, IMAX_MAC=0, IMAX_PLY=0, IMAX_MIGM=0)), end=720, delta=1)
      abs(max(ca$Mortality_pct) - max(m0$Mortality_pct)) },0,0.3,"falsifier")

## ------------------------------------------------------------- G. CORTICOSTEROID
ss <- sim(EV$cefazi, SEVP, end=720, delta=1); sh <- sim(EV$cefazi+hc, SEVP, end=720, delta=1)
chk("corticosteroid","CAPE-COD: severe CAP 28-d mortality without steroid (%)",max(ss$Mortality_pct),8,16,"Dequin 2023")
chk("corticosteroid","CAPE-COD: with hydrocortisone (%)",max(sh$Mortality_pct),4,9,"Dequin 2023")
chk("corticosteroid","hydrocortisone shortens vasopressor use (days saved)",
    (sum(ss$On_vasopressor>0.5) - sum(sh$On_vasopressor>0.5))/24,0.2,5,"Dequin 2023")
chk("corticosteroid","hydrocortisone improves day-5 PaO2/FiO2 (mmHg gained)",
    sh$PaO2_FiO2[sh$time==192]-ss$PaO2_FiO2[ss$time==192],20,160,"Torres 2015")
chk("corticosteroid","hydrocortisone lowers day-5 CRP (% reduction)",
    100*(1-sh$CRP_level[sh$time==192]/ss$CRP_level[ss$time==192]),5,55,"Torres 2015")
chk("corticosteroid","steroid hyperglycaemia (peak glucose mmol/L)",max(sh$Glucose),6.5,9.5,"ref 44-46")
rs <- sim(EV$cefazi, c(SEVP,list(MIC_CEF=16,MIC_AZI=64)), end=720, delta=1)
rh <- sim(EV$cefazi+hc, c(SEVP,list(MIC_CEF=16,MIC_AZI=64)), end=720, delta=1)
chk("corticosteroid","SIGN FLIP: with an untreatable isolate the same steroid is HARMFUL (points added)",
    max(rh$Mortality_pct)-max(rs$Mortality_pct),5,60,"ref 40-43")
rh0 <- sim(EV$cefazi+hc, c(SEVP,list(MIC_CEF=16,MIC_AZI=64,IMAX_GCP=0)), end=720, delta=1)
chk("corticosteroid","falsifier: removing the adverse arm (IMAX_GCP = 0) abolishes the harm",
    max(rh0$Mortality_pct)-max(rs$Mortality_pct),-60,0.5,"falsifier")
vs <- sim(EV$cefazi, c(SEVP,list(VIRAL=1)), end=720, delta=1)
vh <- sim(EV$cefazi+hc, c(SEVP,list(VIRAL=1)), end=720, delta=1)
chk("corticosteroid","viral co-infection: PCT stays lower than the bacterial case at admission",
    vs$PCT_level[p]/s$PCT_level[p],0,0.9,"ref 48,49")
chk("corticosteroid","viral co-infection: CRP is NOT suppressed in the same way",
    vs$CRP_level[p]/s$CRP_level[p],0.7,1.6,"ref 48,49")

## --------------------------------------------------------------- H. OUTCOMES
chk("outcomes","promptly treated ward CAP 28-d mortality (%)",max(w$Mortality_pct),1,9,"ref 10,59")
chk("outcomes","outpatient CAP 28-d mortality (%)",max(sim(EV$amx,OUTP,end=720,delta=1)$Mortality_pct),0,3,"Lim 2003")
dl <- sim(ev(amt=2000,cmt="CEFC",time=90,ii=24,addl=6)+ev(amt=500,cmt="AZID",time=90,ii=24,addl=4), SEVP, end=720, delta=1)
chk("outcomes","a 12-h antibiotic delay costs mortality (points added)",
    max(dl$Mortality_pct)-max(ss$Mortality_pct),0.5,20,"Kumar 2006; Houck 2004")
chk("outcomes","...and the extra hazard is never recovered (day-28 gap >= day-10 gap)",
    (max(dl$Mortality_pct)-max(ss$Mortality_pct)) -
    (dl$Mortality_pct[dl$time==312]-ss$Mortality_pct[ss$time==312]),-0.5,99,"Kumar 2006")
im <- sim(EV$cefazi, c(SEVP,list(IMMSUP=1)), end=720, delta=1)
chk("outcomes","immunosuppression worsens severe CAP (points added)",
    max(im$Mortality_pct)-max(ss$Mortality_pct),1,45,"ref 7-9")
vc <- sim(EV$none, c(list(VACC=1), USEV), end=720, delta=1)
chk("outcomes","prior anti-capsular immunity (VACC) blunts untreated disease (points saved)",
    max(us$Mortality_pct)-max(vc$Mortality_pct),2,60,"ref 68-71")
chk("outcomes","fibroproliferative index is higher after severe than after ward CAP",
    max(ss$Fibroproliferation)-max(w$Fibroproliferation),0,99,"ref 60-63")
chk("outcomes","surfactant function recovers by day 28 in survivors",
    ss$Surfactant_function[ss$time==720],0.9,1.0,"ref 60-63")

## ------------------------------------------------------------------ REPORT
res <- do.call(rbind, R)
cat(sprintf("\n==== CAP v2 VALIDATION: %d / %d checks pass ====\n\n", sum(res$pass), nrow(res)))
for(g in unique(res$group)){
  sub <- res[res$group==g,]
  cat(sprintf("-- %s (%d/%d) --\n", g, sum(sub$pass), nrow(sub)))
  for(k in seq_len(nrow(sub))) cat(sprintf("  [%s] %-72s %10.3f  [%g, %g]  %s\n",
    ifelse(sub$pass[k],"PASS","FAIL"), substr(sub$check[k],1,72), sub$value[k], sub$lo[k], sub$hi[k], sub$src[k]))
  cat("\n")
}
write.csv(res, "cap_validation_results.csv", row.names=FALSE)
