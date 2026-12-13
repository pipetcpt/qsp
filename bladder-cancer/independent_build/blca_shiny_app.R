## =============================================================================
##  blca_shiny_app.R -- Bladder cancer (urothelial carcinoma) QSP dashboard v2.0
##
##  Front-end for blca_mrgsolve_model.R (sourced, not copied). Needs shiny,
##  ggplot2 and mrgsolve. Run from the bladder-cancer/ directory:
##    shiny::runApp("blca_shiny_app.R")
##
##  Tabs: 1 Patient profile · 2 Pharmacokinetics · 3 Immune mechanism
##        4 Tumour & clinical endpoints · 5 Scenario comparison
##        6 Biomarkers · 7 NMIBC / BCG · 8 Virtual trial · 9 Calibration
## =============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
})
if (!exists("blca_code")) source("blca_mrgsolve_model.R")
cal_tab <- if (file.exists("blca_calibration.csv"))
  read.csv("blca_calibration.csv", stringsAsFactors = FALSE) else NULL

ARMS <- c("No treatment" = "none",
          "Gemcitabine + cisplatin (q28d x6)" = "GC",
          "GC + pembrolizumab" = "GCP",
          "Docetaxel 75 mg/m2 q3w (2L chemo)" = "DOC",
          "Pembrolizumab 200 mg q3w" = "PEM",
          "Atezolizumab 1200 mg q3w" = "ATZ",
          "Enfortumab vedotin 1.25 mg/kg d1,8,15 q28d" = "EV",
          "EV + pembrolizumab (EV-302)" = "EVP",
          "Erdafitinib 8 mg QD (FGFR3-altered)" = "ERD")
NM_ARMS <- c("TURBT alone" = "none", "BCG induction only" = "BCG_ind",
             "BCG induction + SWOG maintenance" = "BCG_maint")

theme_set(theme_bw(base_size = 13))
long <- function(d, cols, labels = cols) {
  do.call(rbind, lapply(seq_along(cols), function(i)
    data.frame(day = d$time, value = d[[cols[i]]], series = labels[i])))
}

ui <- fluidPage(
  titlePanel("Bladder Cancer QSP Model v2.0: chemotherapy, checkpoint blockade, ADC, FGFR inhibition and BCG"),
  sidebarLayout(
    sidebarPanel(width = 3,
      selectInput("arm", "Regimen (metastatic setting)", ARMS, "EVP"),
      sliderInput("months", "Simulation length (months)", 3, 36, 18, 1),
      hr(), h5("Patient (1 = population median)"),
      sliderInput("sld0", "Baseline SLD (mm)", 15, 250, 70, 5),
      sliderInput("kg", "Untreated growth rate (x median)", 0.2, 4, 1, 0.1),
      sliderInput("chems", "Chemosensitivity (x median)", 0.1, 5, 1, 0.1),
      sliderInput("evs", "Nectin-4 / EV sensitivity (x median)", 0.1, 4, 1, 0.1),
      sliderInput("fr0", "Regimen-resistant fraction", 0, 0.9, 0.1, 0.01),
      sliderInput("kimm", "Immune kill at baseline (x median)", 0.1, 10, 1, 0.1),
      sliderInput("p0", "Tumour PD-L1 (x median)", 0.1, 5, 1, 0.1),
      sliderInput("ffg", "FGFR3 dependence (0 = wild-type)", 0, 1, 0, 0.05),
      radioButtons("erd", "Erdafitinib dose (mg QD)", c(8, 9), 8, inline = TRUE)
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("1 Patient profile",
          h4("Patient and regimen"), tableOutput("profile"),
          h4("Baseline immune fixed point"), tableOutput("baseline")),
        tabPanel("2 Pharmacokinetics",
          plotOutput("pk_mab", height = 300), plotOutput("pk_small", height = 300),
          tableOutput("pk_tab")),
        tabPanel("3 Immune mechanism",
          plotOutput("imm", height = 330), plotOutput("ro", height = 260)),
        tabPanel("4 Tumour & endpoints",
          plotOutput("sld", height = 330), plotOutput("comp", height = 260),
          tableOutput("endp")),
        tabPanel("5 Scenario comparison",
          plotOutput("cmp_sld", height = 360), tableOutput("cmp_tab")),
        tabPanel("6 Biomarkers",
          plotOutput("bio", height = 360),
          helpText("Serum phosphate is the erdafitinib target-engagement marker (up-titrate 8 -> 9 mg if < 5.5 mg/dL on day 14);",
                   "PD-L1 and IFN-gamma rise with effector-T-cell activity.")),
        tabPanel("7 NMIBC / BCG",
          selectInput("nm_arm", "NMIBC regimen", NM_ARMS, "BCG_maint"),
          sliderInput("nmb0", "Residual burden after TURBT (1 = visible)", 0.001, 0.9, 0.05, 0.001),
          sliderInput("bcgs", "BCG responsiveness (x median)", 0.1, 4, 1, 0.1),
          plotOutput("nm", height = 360), tableOutput("nm_tab")),
        tabPanel("8 Virtual trial",
          checkboxGroupInput("vt_arms", "Arms", ARMS[-1], c("PEM", "EV")),
          selectInput("vt_set", "Population", c("1L (chemo-naive)" = "1L", "2L (post-platinum)" = "2L",
                                                 "FGFR3-altered" = "FGFR")),
          numericInput("vt_n", "Virtual patients per arm", 60, 20, 400, 20),
          actionButton("vt_go", "Run virtual trial"),
          plotOutput("vt_km", height = 320), tableOutput("vt_tab")),
        tabPanel("9 Calibration",
          helpText("C = fitted (one parameter to one number), H = held-out prediction, P = PK, S = structural, F = falsifier."),
          tableOutput("cal"))
      )
    )
  )
)

server <- function(input, output, session) {
  patient <- reactive({
    data.frame(ID = 1, SLD0 = input$sld0, KG = blca_pop$KG * input$kg,
               CHEMS = input$chems, EVS = input$evs, FR0 = input$fr0,
               KIMM = blca_pop$KIMM * input$kimm, P0 = input$p0, FFG = input$ffg,
               NMB0 = 0.05, KGN = 0, BCGS = 1)
  })
  hz <- reactive(round(input$months * 30.4375))
  sim_arm <- function(arm, vp = patient(), delta = 1)
    blca_sim(vp, arm, horizon = hz(), delta = delta, erd_dose = as.numeric(input$erd))
  sim <- reactive(sim_arm(input$arm))
  simf <- reactive(sim_arm(input$arm, delta = 1 / 8))

  output$profile <- renderTable({
    p <- patient()
    data.frame(Item = c("Regimen", "Baseline SLD (mm)", "Net growth (1/d)", "Doubling time (d)",
                        "Resistant fraction", "Baseline immune kill (1/d)", "PD-L1 (x median)",
                        "FGFR3 dependence"),
               Value = c(names(ARMS)[ARMS == input$arm], p$SLD0, signif(p$KG, 3),
                         round(log(2) / p$KG), p$FR0, signif(p$KIMM, 3), p$P0, p$FFG))
  })
  output$baseline <- renderTable({
    s <- sim()[1, ]
    data.frame(State = c("Effector CD8 (TEFF)", "Exhausted CD8 (TEX)", "TEX/TEFF", "Treg", "PD-L1"),
               Value = signif(c(s$TEFF, s$TEX, s$TEX / s$TEFF, s$TREG, s$PDL1), 3))
  })
  output$pk_mab <- renderPlot({
    s <- simf()
    ggplot(long(s, c("C_PEM", "C_ATZ", "C_EV"), c("Pembrolizumab (ug/mL)", "Atezolizumab (ug/mL)", "EV ADC (ug/mL)")),
           aes(day, value, colour = series)) + geom_line() +
      labs(x = "Day", y = "Concentration", colour = NULL, title = "Biologics")
  })
  output$pk_small <- renderPlot({
    s <- simf()
    ggplot(long(s, c("C_CIS", "C_GEM", "TP", "C_ERD", "C_MMAE"),
                c("Cisplatin unbound (mg/L)", "Gemcitabine (mg/L)", "dFdCTP (uM)", "Erdafitinib (ng/mL)", "MMAE (ng/mL)")),
           aes(day, value)) + geom_line(colour = "steelblue") +
      facet_wrap(~series, scales = "free_y", nrow = 1) + labs(x = "Day", y = NULL, title = "Small molecules and payload")
  })
  output$pk_tab <- renderTable({
    s <- simf()
    data.frame(Analyte = c("Pembrolizumab", "Atezolizumab", "EV ADC", "MMAE", "Erdafitinib", "Cisplatin unbound"),
               Cmax = signif(c(max(s$C_PEM), max(s$C_ATZ), max(s$C_EV), max(s$C_MMAE), max(s$C_ERD), max(s$C_CIS)), 3),
               Unit = c("ug/mL", "ug/mL", "ug/mL", "ng/mL", "ng/mL", "mg/L"))
  })
  output$imm <- renderPlot({
    s <- sim()
    ggplot(long(s, c("TEFF_rel", "TEX", "TREG", "IFNG"), c("Effector CD8 (x baseline)", "Exhausted CD8", "Treg", "IFN-gamma")),
           aes(day, value, colour = series)) + geom_line(linewidth = 1) +
      labs(x = "Day", y = "Relative level", colour = NULL)
  })
  output$ro <- renderPlot({
    s <- simf()
    ggplot(long(s, c("RO1", "ROL", "FGFR_INH"), c("PD-1 blockade", "PD-L1 blockade", "FGFR inhibition")),
           aes(day, value, colour = series)) + geom_line() + ylim(0, 1) +
      labs(x = "Day", y = "Target engagement", colour = NULL)
  })
  output$sld <- renderPlot({
    s <- sim()
    ggplot(s, aes(time, SLDchg)) + geom_line(linewidth = 1, colour = "firebrick") +
      geom_hline(yintercept = c(-30, 20), linetype = 2) +
      labs(x = "Day", y = "SLD change from baseline (%)", title = "RECIST: -30 % PR, +20 % PD")
  })
  output$comp <- renderPlot({
    s <- sim()
    ggplot(long(s, c("TS", "TR", "TD1", "SURV"), c("Sensitive", "Resistant", "Damaged (stage 1)", "Survival probability")),
           aes(day, value, colour = series)) + geom_line() + scale_y_log10() +
      labs(x = "Day", y = "Fraction of baseline (log)", colour = NULL)
  })
  output$endp <- renderTable({
    s <- sim()
    data.frame(Endpoint = c("Best SLD change (%)", "Day of nadir", "SLD at end (mm)", "Survival probability at end"),
               Value = signif(c(min(s$SLDchg), s$time[which.min(s$SLDchg)], tail(s$SLD, 1), tail(s$SURV, 1)), 3))
  })
  cmp <- reactive({
    do.call(rbind, lapply(ARMS, function(a) { s <- sim_arm(a); s$arm <- names(ARMS)[ARMS == a]; s }))
  })
  output$cmp_sld <- renderPlot({
    ggplot(cmp(), aes(time, SLDchg, colour = arm)) + geom_line() +
      geom_hline(yintercept = c(-30, 20), linetype = 2) +
      labs(x = "Day", y = "SLD change (%)", colour = NULL, title = "Same patient, every regimen")
  })
  output$cmp_tab <- renderTable({
    x <- cmp()
    do.call(rbind, lapply(split(x, x$arm), function(s)
      data.frame(Regimen = s$arm[1], BestChange = round(min(s$SLDchg)),
                 EndSLD_mm = round(tail(s$SLD, 1)), Survival_end = round(tail(s$SURV, 1), 2))))
  })
  output$bio <- renderPlot({
    s <- sim()
    ggplot(long(s, c("PI", "PDL1", "IFNG", "SLD"), c("Serum phosphate (mg/dL)", "Tumour PD-L1", "IFN-gamma", "SLD (mm)")),
           aes(day, value)) + geom_line(colour = "darkgreen") +
      facet_wrap(~series, scales = "free_y") + labs(x = "Day", y = NULL)
  })
  nm <- reactive({
    vp <- patient(); vp$KG <- 0; vp$NMB0 <- input$nmb0; vp$BCGS <- input$bcgs; vp$KGN <- blca_pop$KGN
    blca_sim(vp, input$nm_arm, horizon = 5 * 365)
  })
  output$nm <- renderPlot({
    s <- nm()
    ggplot(long(s, c("NMB", "LIMM", "SENS", "NMP22"), c("NMIBC burden (1 = visible)", "Local Th1 inflammation", "Sensitisation", "Urinary NMP22 (U/mL)")),
           aes(day / 30.4375, value)) + geom_line(colour = "purple") +
      facet_wrap(~series, scales = "free_y") + labs(x = "Month", y = NULL)
  })
  output$nm_tab <- renderTable({
    s <- nm()
    rec <- s$time[which(s$NMB >= 1 & s$time > 30)[1]]
    data.frame(Item = c("Minimum burden", "Eradicated (< 1e-9)", "First day burden >= 1 (recurrence)"),
               Value = c(signif(min(s$NMB), 3), min(s$NMB) < 1e-9, ifelse(is.na(rec), "none in 5 y", rec)))
  })
  vt <- eventReactive(input$vt_go, {
    shiny::req(length(input$vt_arms) > 0)
    withProgress(message = "Simulating virtual patients", value = 0, {
      lapply(input$vt_arms, function(a) {
        incProgress(1 / length(input$vt_arms))
        blca_trial(a, input$vt_set, n = input$vt_n, horizon = 1096)
      })
    })
  })
  output$vt_km <- renderPlot({
    tr <- vt()
    d <- do.call(rbind, lapply(tr, function(x) {
      t <- sort(pmin(x$ep$os, 1096)); data.frame(month = c(0, t / 30.4375), S = c(1, 1 - seq_along(t) / length(t)),
                                                 arm = names(ARMS)[ARMS == x$arm])
    }))
    ggplot(d, aes(month, S, colour = arm)) + geom_step() + labs(x = "Month", y = "Overall survival", colour = NULL)
  })
  output$vt_tab <- renderTable({
    do.call(rbind, lapply(vt(), function(x) {
      s <- blca_summary(x); s$arm <- names(ARMS)[ARMS == x$arm]; s
    }))
  }, digits = 2)
  output$cal <- renderTable({
    if (is.null(cal_tab)) data.frame(note = "Run blca_validation.R to create blca_calibration.csv") else cal_tab
  })
}

shinyApp(ui, server)
