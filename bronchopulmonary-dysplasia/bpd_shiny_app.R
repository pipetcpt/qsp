## =============================================================================
## bpd_shiny_app.R — interactive dashboard for the BPD QSP model v2
## Run from bronchopulmonary-dysplasia/:  shiny::runApp("bpd_shiny_app.R")
## The app sources bpd_mrgsolve_model.R and bpd_trials.R, so every number it
## shows comes from the validated model (no second copy of the equations).
## Packages: shiny, mrgsolve, dplyr (base graphics only).
## =============================================================================
suppressPackageStartupMessages({ library(shiny) })
.app_dir <- if (file.exists("bpd_mrgsolve_model.R")) "." else dirname(sys.frame(1)$ofile)
local({ owd <- setwd(.app_dir); on.exit(setwd(owd))
  source("bpd_mrgsolve_model.R", local = FALSE); source("bpd_trials.R", local = FALSE) })
cal_file <- file.path(.app_dir, "bpd_calibration.csv")

trial_menu <- c(
  "CAP caffeine (Schmidt 2006)" = "C4", "VTV (Klingenberg 2017)" = "C5", "PREMILOC (Baud 2016)" = "C6",
  "SUPPORT SpO2 (Carlo 2010)" = "C7", "Vitamin A (Tyson 1999)" = "C8")

ui <- fluidPage(
  titlePanel("Bronchopulmonary dysplasia QSP model v2 · 기관지폐이형성증"),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Infant"),
      sliderInput("ga", "Gestational age (weeks)", 23, 31, 25, step = 1/7, ticks = FALSE),
      numericInput("bw", "Birth weight (kg)", 0.75, 0.35, 2, 0.05),
      checkboxInput("chorio", "Chorioamnionitis", TRUE),
      checkboxInput("ans", "Antenatal steroids", TRUE),
      checkboxInput("urea", "Ureaplasma colonised", FALSE),
      checkboxInput("pda", "Haemodynamically significant PDA", TRUE),
      sliderInput("pdatc", "Spontaneous PDA closure (day)", 3, 60, 21),
      sliderInput("etal", "Lung injury susceptibility (log)", -1.5, 1.5, 0, 0.1),
      h4("Care strategy"),
      checkboxInput("lisa", "LISA / CPAP (no delivery-room intubation)", FALSE),
      checkboxInput("vtv", "Volume-targeted ventilation", FALSE),
      checkboxInput("spo2lo", "Low SpO2 target 85-89 %", FALSE),
      h4("Drugs"),
      checkboxInput("caf", "Caffeine citrate 20 then 5 mg/kg/d", TRUE),
      sliderInput("caft0", "Caffeine start day", 1, 30, 3),
      checkboxInput("hcp", "Early hydrocortisone (PREMILOC)", FALSE),
      checkboxInput("dart", "Low-dose dexamethasone (DART)", FALSE),
      sliderInput("dartt0", "DART start day", 7, 42, 23),
      checkboxInput("dexe", "Early high-dose dexamethasone", FALSE),
      checkboxInput("budit", "Intratracheal budesonide + surfactant", FALSE),
      checkboxInput("budinh", "Inhaled budesonide (NEUROSIS)", FALSE),
      checkboxInput("vita", "Vitamin A 5000 IU IM x12", FALSE),
      checkboxInput("azi", "Azithromycin (AZTEC regimen)", FALSE),
      numericInput("pdatx", "Pharmacological PDA closure day (999 = none)", 999, 1, 999),
      numericInput("ino", "Inhaled NO ppm, days 10-34", 0, 0, 40),
      checkboxInput("furo", "Furosemide days 21-35", FALSE),
      sliderInput("endpma", "Simulate to PMA (weeks)", 34, 52, 40),
      actionButton("go", "Run", class = "btn-primary")
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("Patient profile", br(), tableOutput("ptab"), plotOutput("p_window", height = 320)),
        tabPanel("PK", plotOutput("p_pk", height = 560), tableOutput("pk_tab")),
        tabPanel("PD: lung programme", plotOutput("p_pd", height = 560)),
        tabPanel("Clinical endpoints", plotOutput("p_clin", height = 560), tableOutput("clin_tab")),
        tabPanel("Scenario comparison", plotOutput("p_cmp", height = 420), tableOutput("cmp_tab")),
        tabPanel("Biomarkers", plotOutput("p_bio", height = 560)),
        tabPanel("Virtual trial",
                 fluidRow(column(4, selectInput("trial", "Trial", trial_menu)),
                          column(3, numericInput("ntr", "Infants", 120, 20, 600)),
                          column(3, numericInput("seed", "Seed", 2026))),
                 actionButton("go_tr", "Run trial"), br(), tableOutput("trial_tab"), plotOutput("p_trial", height = 320)),
        tabPanel("Calibration", br(), tableOutput("cal_tab"))
      )
    )
  )
)

server <- function(input, output, session) {
  infant <- reactive({
    input$go
    isolate(data.frame(ID = 1, GA = round(input$ga * 7) / 7, BW = input$bw, CHORIO = as.integer(input$chorio),
                       ANS = as.integer(input$ans), MALE = 1, IUGR = 0, UREA0 = as.integer(input$urea),
                       PDA0 = as.integer(input$pda), PDA_TC = input$pdatc, ETAL = input$etal,
                       ETAA = 0, ETAD = 0, ETAR = 0))
  })
  arm <- reactive({
    input$go
    isolate({
      e <- NULL; addev <- function(x) e <<- if (is.null(e)) x else e + x
      if (input$caf)    addev(bpd_ev$caffeine(input$caft0))
      if (input$hcp)    addev(bpd_ev$hc_premiloc())
      if (input$dart)   addev(bpd_ev$dex_dart(input$dartt0))
      if (input$dexe)   addev(bpd_ev$dex_early(1))
      if (input$budit)  addev(bpd_ev$bud_it(0.1, 2))
      if (input$budinh) addev(bpd_ev$bud_inh())
      if (input$vita)   addev(bpd_ev$vitA(2))
      if (input$azi)    addev(bpd_ev$azi_aztec(1))
      par <- list(LISA = as.integer(input$lisa), VTV = as.integer(input$vtv), SPO2LO = as.integer(input$spo2lo),
                  PDA_TX = input$pdatx, INO_PPM = input$ino, INO_T0 = 10, INO_T1 = 34,
                  FURO_T0 = if (input$furo) 21 else 999, FURO_T1 = if (input$furo) 35 else 999)
      list(par = par, ev = e)
    })
  })
  sim <- reactive({
    inf <- infant(); a <- arm()
    bpd_sim_pop(inf, a, tend = (isolate(input$endpma) - inf$GA) * 7, delta = 0.25)
  })
  ref <- reactive({   # same infant, usual care only (caffeine), for comparison
    inf <- infant()
    bpd_sim_pop(inf, list(ev = bpd_ev$caffeine(3)), tend = (isolate(input$endpma) - inf$GA) * 7, delta = 0.25)
  })
  at36 <- reactive({ bpd_at(sim(), infant()) })

  output$ptab <- renderTable({
    r <- at36(); inf <- infant()
    data.frame(Item = c("GA / birth weight", "Day of 36 wk PMA", "Alveolar surface (% of ideal) at 36 wk",
                        "Lost window (LOSTW)", "FiO2 at 36 wk", "P(BPD) at 36 wk", "P(moderate/severe BPD)",
                        "P(survival to 36 wk)", "Ventilator days", "Oxygen days", "Weight at 36 wk (kg)",
                        "Systemic dex-equivalent exposure (mg/kg)"),
               Value = c(sprintf("%.1f wk / %.2f kg", inf$GA, inf$BW), r$time, sprintf("%.1f", r$ALV_PCT),
                         sprintf("%.3f", r$LOSTW), sprintf("%.2f", r$FIO2), sprintf("%.2f", r$PBPD),
                         sprintf("%.2f", r$PMOD), sprintf("%.3f", r$PSURV), sprintf("%.1f", r$VDAYS),
                         sprintf("%.1f", r$O2D), sprintf("%.2f", r$WT), sprintf("%.3f", r$DEXEQ)))
  })
  output$p_window <- renderPlot({
    s <- sim(); par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
    plot(s$PMAo, s$SDEVo, type = "l", lwd = 2, xlab = "PMA (weeks)", ylab = "Septation drive S_dev",
         main = "The developmental window"); abline(v = 36, lty = 3)
    plot(s$PMAo, s$ALV_ID, type = "l", lty = 2, ylim = c(0, max(s$ALV_ID)), xlab = "PMA (weeks)",
         ylab = "Alveolar surface", main = "Surface built vs uninjured ideal")
    lines(s$PMAo, s$ALV, lwd = 2, col = "steelblue"); abline(v = 36, lty = 3)
    legend("topleft", c("ideal", "this infant"), lty = c(2, 1), col = c(1, "steelblue"), bty = "n")
  })
  output$p_pk <- renderPlot({
    s <- sim(); par(mfrow = c(3, 2), mar = c(4, 4, 2, 1))
    plot(s$time, s$Ccaf_o, type = "l", lwd = 2, xlab = "Day", ylab = "mg/L", main = "Caffeine")
    abline(h = c(5, 25), lty = 3)
    plot(s$time, s$Cdex_o, type = "l", lwd = 2, xlab = "Day", ylab = "mg/L", main = "Dexamethasone")
    plot(s$time, s$Chc_o, type = "l", lwd = 2, xlab = "Day", ylab = "mg/L", main = "Hydrocortisone (exogenous)")
    plot(s$time, s$Cbl_o, type = "l", lwd = 2, xlab = "Day", ylab = "mg/L", main = "Budesonide, lung")
    plot(s$time, s$Cret_o, type = "l", lwd = 2, xlab = "Day", ylab = "umol/L", main = "Plasma retinol")
    abline(h = 0.7, lty = 3)
    plot(s$time, s$Caz_o, type = "l", lwd = 2, xlab = "Day", ylab = "mg/L", main = "Azithromycin")
  })
  output$pk_tab <- renderTable({
    s <- sim()
    data.frame(Drug = c("Caffeine", "Dexamethasone", "Hydrocortisone", "Budesonide lung", "Retinol", "Azithromycin"),
               Cmax = signif(c(max(s$Ccaf_o), max(s$Cdex_o), max(s$Chc_o), max(s$Cbl_o), max(s$Cret_o), max(s$Caz_o)), 3),
               Unit = c("mg/L", "mg/L", "mg/L", "mg/L", "umol/L", "mg/L"))
  })
  output$p_pd <- renderPlot({
    s <- sim(); r <- ref(); par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))
    plot(s$PMAo, s$INF, type = "l", lwd = 2, ylim = c(0, 1), xlab = "PMA", ylab = "index", main = "Inflammation / TGF-beta / oxidants")
    lines(s$PMAo, s$TGF, col = 2, lwd = 2); lines(s$PMAo, s$OX, col = 4, lwd = 2)
    legend("topright", c("inflammation", "TGF-beta", "oxidant"), col = c(1, 2, 4), lwd = 2, bty = "n")
    plot(s$PMAo, s$ALV_PCT, type = "l", lwd = 2, col = "steelblue", ylim = c(30, 105), xlab = "PMA", ylab = "% of ideal",
         main = "Alveolar and capillary surface"); lines(s$PMAo, s$CAP_PCT, lwd = 2, col = "darkred")
    lines(r$PMAo, r$ALV_PCT, lty = 2, col = "steelblue")
    legend("bottomleft", c("alveolar", "capillary", "alveolar, usual care"), lty = c(1, 1, 2), col = c("steelblue", "darkred", "steelblue"), bty = "n")
    plot(s$PMAo, s$LOSTW, type = "l", lwd = 2, xlab = "PMA", ylab = "LOSTW", main = "Lost developmental window")
    lines(r$PMAo, r$LOSTW, lty = 2)
    plot(s$PMAo, s$FIB, type = "l", lwd = 2, ylim = c(0, max(c(s$FIB, s$EDM, s$RDS), 0.1)), xlab = "PMA", ylab = "index",
         main = "Fibrosis, lung water, RDS"); lines(s$PMAo, s$EDM, col = 4, lwd = 2); lines(s$PMAo, s$RDS, col = 3, lwd = 2)
    legend("topright", c("septal fibrosis", "lung water", "surfactant deficiency"), col = c(1, 4, 3), lwd = 2, bty = "n")
  })
  output$p_clin <- renderPlot({
    s <- sim(); r <- ref(); par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))
    plot(s$PMAo, s$SUP, type = "l", lwd = 2, xlab = "PMA", ylab = "need", main = "Respiratory support need")
    lines(r$PMAo, r$SUP, lty = 2); abline(h = c(mod@param$RES, mod@param$THPP), lty = 3, col = c(2, 4))
    plot(s$PMAo, s$MV, type = "l", lwd = 2, ylim = c(0, 1), xlab = "PMA", ylab = "probability", main = "Invasive ventilation")
    lines(r$PMAo, r$MV, lty = 2)
    plot(s$PMAo, s$FIO2, type = "l", lwd = 2, ylim = c(0.2, 1), xlab = "PMA", ylab = "FiO2", main = "FiO2 needed")
    lines(r$PMAo, r$FIO2, lty = 2); abline(v = 36, lty = 3)
    plot(s$PMAo, s$PSURV, type = "l", lwd = 2, ylim = c(0, 1), xlab = "PMA", ylab = "probability", main = "Survival and P(BPD)")
    lines(s$PMAo, s$PBPD, col = 2, lwd = 2); abline(v = 36, lty = 3)
    legend("bottomleft", c("survival", "P(BPD)", "dashed = usual care"), col = c(1, 2, 1), lty = c(1, 1, 2), bty = "n")
  })
  output$clin_tab <- renderTable({
    a <- bpd_at(sim(), infant()); b <- bpd_at(ref(), infant())
    data.frame(Endpoint = c("P(BPD)", "P(mod/sev BPD)", "P(survival)", "Ventilator days", "Oxygen days", "Weight (kg)"),
               `This regimen` = round(c(a$PBPD, a$PMOD, a$PSURV, a$VDAYS, a$O2D, a$WT), 3),
               `Usual care` = round(c(b$PBPD, b$PMOD, b$PSURV, b$VDAYS, b$O2D, b$WT), 3), check.names = FALSE)
  })
  cmp <- reactive({ BPD_simulate_scenarios(BPD_scenarios, infant()) })
  output$cmp_tab <- renderTable(cmp())
  output$p_cmp <- renderPlot({
    d <- cmp(); par(mar = c(4, 20, 2, 1))
    barplot(rev(d$P_BPD), names.arg = rev(d$scenario), horiz = TRUE, las = 1, xlim = c(0, 1),
            xlab = "P(BPD at 36 weeks) for this infant", col = "steelblue")
  })
  output$p_bio <- renderPlot({
    s <- sim(); par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))
    plot(s$PMAo, s$VEGF, type = "l", lwd = 2, ylim = c(0, 1.2), xlab = "PMA", ylab = "relative", main = "Growth-gate factors")
    lines(s$PMAo, s$IGF, col = 2, lwd = 2); lines(s$PMAo, s$RA, col = 3, lwd = 2)
    legend("bottomright", c("VEGF", "IGF-1", "retinoate"), col = 1:3, lwd = 2, bty = "n")
    plot(s$PMAo, s$PVRo, type = "l", lwd = 2, xlab = "PMA", ylab = "relative", main = "Pulmonary vascular resistance")
    abline(h = 2, lty = 3)
    plot(s$PMAo, s$UREA, type = "l", lwd = 2, ylim = c(0, 1), xlab = "PMA", ylab = "burden", main = "Ureaplasma")
    plot(s$PMAo, s$WT, type = "l", lwd = 2, xlab = "PMA", ylab = "kg", main = "Body weight")
  })
  trial <- eventReactive(input$go_tr, {
    tg <- bpd_cal[[input$trial]]
    pop <- .mk_pop(tg$pop, input$ntr, input$seed)
    r <- bpd_trial(pop, tg$ctl, tg$trt)
    list(tg = tg, r = r, stat = tg$stat(r))
  }, ignoreNULL = FALSE)
  output$trial_tab <- renderTable({
    t <- trial(); r <- t$r
    data.frame(Endpoint = names(r$ctl)[1:7], Control = round(r$ctl[1:7], 3), Treated = round(r$trt[1:7], 3))
  })
  output$p_trial <- renderPlot({
    t <- trial(); par(mar = c(4, 4, 3, 1))
    barplot(c(model = t$stat, observed = t$tg$obs), col = c("steelblue", "grey60"),
            main = paste(t$tg$label, sprintf("(n = %d)", t$r$n)), ylab = "statistic")
  })
  output$cal_tab <- renderTable({
    if (file.exists(cal_file)) read.csv(cal_file)[, c("group", "id", "check", "model", "observed", "accept", "pass")]
    else data.frame(note = "Run bpd_validation.R to create bpd_calibration.csv")
  })
}

shinyApp(ui, server)
