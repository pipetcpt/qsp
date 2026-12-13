## =============================================================================
##  bd_shiny_app.R — Behçet's Disease QSP dashboard (v2)
##
##  Front-end for bd_mrgsolve_model.R (sourced, not copied). Base shiny +
##  ggplot2 only. 8 tabs:
##    1 Patient profile        phenotype, activity, sex, HLA-B51, regimen builder
##    2 Pharmacokinetics       concentrations and target engagement per drug
##    3 Immune PD              neutrophil, IL-1b, TNF, Th1, Th17, IL-17A, endothelium
##    4 Clinical endpoints     oral/genital/skin lesions, ocular attacks, BDCAF-like score
##    5 Scenario comparison    12 preset regimens side by side
##    6 Biomarkers             CRP, endothelial activation, drive indices
##    7 RELIEF trial simulator oral-ulcer trial with entry selection
##    8 Vision & validation    loss of useful vision; calibration table
##
##  Run:  setwd("behcet-disease"); shiny::runApp("bd_shiny_app.R")
## =============================================================================

library(shiny)
library(ggplot2)
library(dplyr)

if (!exists("bd")) source("bd_mrgsolve_model.R")

COL <- c(base = "#7A7A7A", drug = "#2E6FA7", alt = "#B4553F", ok = "#4C8C5A", warn = "#C0392B")
theme_bd <- function() theme_minimal(base_size = 13) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"),
        legend.position = "bottom")

cal_file <- "bd_calibration.csv"
cal_tab <- if (file.exists(cal_file)) read.csv(cal_file) else NULL

ui <- fluidPage(
  titlePanel("Behçet's disease QSP model (v2)"),
  sidebarLayout(
    sidebarPanel(width = 3,
      selectInput("pheno", "Phenotype", c("Ocular (uveitis)" = "ocular", "Mucocutaneous only" = "muco")),
      sliderInput("sev", "Disease activity (SEV; 1 = reference active BD)", 0, 2, 1, 0.05),
      radioButtons("sex", "Sex", c(Male = 0, Female = 1), inline = TRUE),
      checkboxInput("b51", "HLA-B51 carrier", TRUE),
      numericInput("bw", "Body weight (kg)", 70, 35, 150),
      sliderInput("days", "Simulation length (days)", 28, 730, 365, 7),
      tags$hr(), tags$b("Regimen"),
      checkboxInput("col", "Colchicine 0.5 mg BID", FALSE),
      checkboxInput("apr", "Apremilast 30 mg BID (titrated)", FALSE),
      checkboxInput("pre", "Prednisolone 60 mg, tapered", FALSE),
      checkboxInput("aza", "Azathioprine", FALSE),
      conditionalPanel("input.aza", sliderInput("aza_dose", "Azathioprine (mg/kg/day)", 1, 3, 2.5, 0.25)),
      selectInput("tnf", "Anti-TNF", c(None = "none", "Infliximab 5 mg/kg wk 0,2,6 q8w" = "ifx5",
                                        "Infliximab 10 mg/kg wk 0,2,6 q8w" = "ifx10",
                                        "Adalimumab 40 mg q2w" = "ada", "Adalimumab 160/80/40 q2w" = "adaL")),
      checkboxInput("sec", "Secukinumab 300 mg q2w (SHIELD regimen)", FALSE),
      checkboxInput("can", "Canakinumab 150 mg q4w", FALSE),
      tags$small("Model for teaching and research; not for clinical decisions.")),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("1 Patient profile",
          h4("Patient and regimen"), tableOutput("profile"),
          h4("Untreated steady state for this patient"), tableOutput("steady"),
          p("Each mediator sits at h + (1 - h) x SEV at the untreated fixed point (h = 0.33 = healthy level).",
            "Lesions appear at a rate proportional to the excess drive raised to a cooperativity of 2 and heal at first order; ocular attacks are a hazard.")),
        tabPanel("2 Pharmacokinetics", plotOutput("pk_plot", height = 520), tableOutput("pk_tab")),
        tabPanel("3 Immune PD", plotOutput("pd_plot", height = 560)),
        tabPanel("4 Clinical endpoints", plotOutput("clin_plot", height = 560), tableOutput("clin_tab")),
        tabPanel("5 Scenario comparison",
          selectInput("sc_out", "Output", c("Oral ulcers (count)" = "OU", "Genital ulcers" = "GU",
                                             "Skin lesions" = "SK", "Ocular attacks (cumulative)" = "ATT",
                                             "BDCAF-like 5-item score" = "BDCAF5", "CRP (mg/L)" = "CRP")),
          plotOutput("sc_plot", height = 480), tableOutput("sc_tab")),
        tabPanel("6 Biomarkers", plotOutput("bm_plot", height = 520)),
        tabPanel("7 RELIEF trial simulator",
          fluidRow(column(4, sliderInput("tr_entry", "Entry criterion: oral ulcers at baseline >=", 0, 4, 2, 1)),
                   column(4, sliderInput("tr_weeks", "Trial length (weeks)", 4, 24, 12, 1)),
                   column(4, sliderInput("tr_sigma", "Between-patient SD (log scale)", 0.2, 1.5, SIGMA_M, 0.01))),
          plotOutput("tr_plot", height = 420), tableOutput("tr_tab"),
          p("Patients enrol at a flare (count >= entry criterion), so the placebo arm improves by regression to the mean.",
            "RELIEF (Hatemi 2019): AUC 129.5 vs 222.1; complete response at week 12 52.9 % vs 22.3 %.")),
        tabPanel("8 Vision & validation",
          plotOutput("vis_plot", height = 360),
          p("Loss of useful vision in an ocular cohort with natural burn-out (fitted to Tugal-Tutkun 2004, untreated era)."),
          h4("Calibration checks (bd_validation.R)"), tableOutput("cal_tab"))
      ))))

server <- function(input, output, session) {
  pars <- reactive(list(SEV = input$sev, FEMALE = as.numeric(input$sex), HLAB51 = as.numeric(input$b51),
                        BW = input$bw, EYE = as.numeric(input$pheno == "ocular")))
  regimen <- reactive({
    d <- input$days; bw <- input$bw
    bd_combine(
      if (input$col) dose_colchicine(1, 2, days = d),
      if (input$apr) dose_apremilast(30, days = d),
      if (input$pre) dose_prednisolone(days = d),
      if (input$aza) dose_azathioprine(input$aza_dose, bw, days = d),
      switch(input$tnf, none = NULL, ifx5 = dose_infliximab(5, bw, days = d),
             ifx10 = dose_infliximab(10, bw, days = d), ada = dose_adalimumab(40, 14, days = d),
             adaL = dose_adalimumab(40, 14, load = TRUE, days = d)),
      if (input$sec) dose_secukinumab(300, 14, days = d),
      if (input$can) dose_canakinumab(150, 28, days = d))
  })
  sim <- reactive({
    p <- pars(); e <- regimen()
    m <- param(bd, p)
    out <- if (is.null(e)) mrgsim(m, end = input$days, delta = 0.25, obsonly = TRUE)
           else mrgsim(m, events = e, end = input$days, delta = 0.25, obsonly = TRUE, maxsteps = 1e6)
    as.data.frame(out)
  })
  base <- reactive(as.data.frame(mrgsim(param(bd, pars()), end = input$days, delta = 1, obsonly = TRUE)))
  drugs_on <- reactive(c(Colchicine = input$col, Apremilast = input$apr, Prednisolone = input$pre,
                         Azathioprine = input$aza, `Anti-TNF` = input$tnf != "none",
                         Secukinumab = input$sec, Canakinumab = input$can))

  output$profile <- renderTable({
    data.frame(Item = c("Phenotype", "Disease activity (SEV)", "Sex", "HLA-B51", "Body weight", "Drugs"),
               Value = c(ifelse(input$pheno == "ocular", "Ocular", "Mucocutaneous"), input$sev,
                         ifelse(input$sex == 1, "Female", "Male"), ifelse(input$b51, "Carrier", "Non-carrier"),
                         paste(input$bw, "kg"),
                         if (any(drugs_on())) paste(names(drugs_on())[drugs_on()], collapse = ", ") else "None"))
  })
  output$steady <- renderTable({
    b <- base()[1, ]
    data.frame(Quantity = c("Oral ulcers (mean count)", "Genital ulcers", "Skin lesions",
                            "Ocular attacks per year", "CRP (mg/L)", "BDCAF-like 5-item score"),
               Value = round(c(b$OU, b$GU, b$SK, b$ATT_RATE, b$CRP, b$BDCAF5), 2))
  })

  pk_long <- reactive({
    s <- sim()
    v <- c(C_COL = "Colchicine (ng/mL)", C_APR = "Apremilast (ng/mL)", C_PRE = "Prednisolone (ng/mL)",
           TGN = "6-TGN (pmol/8e8 RBC)", C_ADA = "Adalimumab (ug/mL)", C_IFX = "Infliximab (ug/mL)",
           C_SEC = "Secukinumab (ug/mL)", C_CAN = "Canakinumab (ug/mL)")
    keep <- names(v)[sapply(names(v), function(n) max(s[[n]]) > 1e-6)]
    validate(need(length(keep) > 0, "Select at least one drug in the sidebar to see its pharmacokinetics."))
    do.call(rbind, lapply(keep, function(n) data.frame(time = s$time, value = s[[n]], drug = v[[n]])))
  })
  output$pk_plot <- renderPlot({
    ggplot(pk_long(), aes(time, value)) + geom_line(colour = COL["drug"]) +
      facet_wrap(~drug, scales = "free_y") + labs(x = "Day", y = NULL, title = "Drug concentrations") + theme_bd()
  })
  output$pk_tab <- renderTable({
    s <- sim(); n <- nrow(s); last <- s$time > max(s$time) - 28
    data.frame(Effect = c("Colchicine: neutrophil inhibition", "Apremilast: cytokine inhibition",
                          "Glucocorticoid effect", "Azathioprine: T-cell inhibition",
                          "TNF neutralisation", "IL-17A neutralisation", "IL-1b neutralisation"),
               `Mean, last 28 days` = round(c(mean(s$I_COL[last]), mean(s$I_APR[last]), mean(s$E_GC[last]),
                                             mean(s$E_AZA[last]), mean(s$I_TNF[last]), mean(s$I_IL17[last]),
                                             mean(s$I_IL1[last])), 3), check.names = FALSE)
  })

  output$pd_plot <- renderPlot({
    s <- sim(); b <- base()
    v <- c(NEU = "Neutrophil activation", IL1 = "IL-1b", TNF = "TNF (total)", TH1 = "Th1",
           TH17 = "Th17", IL17 = "IL-17A (total)", ENDO = "Endothelial activation")
    d <- rbind(do.call(rbind, lapply(names(v), function(n) data.frame(time = s$time, value = s[[n]], var = v[[n]], arm = "Regimen"))),
               do.call(rbind, lapply(names(v), function(n) data.frame(time = b$time, value = b[[n]], var = v[[n]], arm = "Untreated"))))
    ggplot(d, aes(time, value, colour = arm)) + geom_line() + facet_wrap(~var, scales = "free_y") +
      geom_hline(yintercept = 0.33, linetype = 3) + scale_colour_manual(values = c(Regimen = COL[["drug"]], Untreated = COL[["base"]])) +
      labs(x = "Day", y = "Relative to reference active BD (dotted = healthy)", colour = NULL,
           title = "Immune core (total cytokine shown; antibody-bound fraction is inactive)") + theme_bd()
  })

  output$clin_plot <- renderPlot({
    s <- sim(); b <- base()
    v <- c(OU = "Oral ulcers (count)", GU = "Genital ulcers (count)", SK = "Papulopustular / nodular lesions",
           ATT = "Cumulative ocular attacks", OCI = "Ocular inflammation", BDCAF5 = "BDCAF-like score (5 items)")
    d <- rbind(do.call(rbind, lapply(names(v), function(n) data.frame(time = s$time, value = s[[n]], var = v[[n]], arm = "Regimen"))),
               do.call(rbind, lapply(names(v), function(n) data.frame(time = b$time, value = b[[n]], var = v[[n]], arm = "Untreated"))))
    ggplot(d, aes(time, value, colour = arm)) + geom_line() + facet_wrap(~var, scales = "free_y") +
      scale_colour_manual(values = c(Regimen = COL[["drug"]], Untreated = COL[["base"]])) +
      labs(x = "Day", y = NULL, colour = NULL, title = "Clinical endpoints (expected values per patient)") + theme_bd()
  })
  output$clin_tab <- renderTable({
    s <- sim(); b <- base(); n <- nrow(s); m <- nrow(b)
    data.frame(Endpoint = c("Oral ulcers", "Genital ulcers", "Skin lesions", "Ocular attacks (cumulative)", "BDCAF-like score"),
               Untreated = round(c(b$OU[m], b$GU[m], b$SK[m], b$ATT[m], b$BDCAF5[m]), 2),
               Regimen = round(c(s$OU[n], s$GU[n], s$SK[n], s$ATT[n], s$BDCAF5[n]), 2))
  })

  scen <- reactive({
    p <- pars()
    pt <- if (input$pheno == "ocular") (if (input$sex == 1) "ocular_female" else "ocular_male") else "mucocutaneous"
    bd_run_all(days = input$days, patient = pt, pars = p[c("SEV", "HLAB51", "BW")], delta = 2)
  })
  output$sc_plot <- renderPlot({
    ggplot(scen(), aes(time, .data[[input$sc_out]], colour = scenario)) + geom_line() +
      labs(x = "Day", y = input$sc_out, colour = NULL, title = "Preset regimens") + theme_bd() +
      guides(colour = guide_legend(ncol = 3))
  })
  output$sc_tab <- renderTable({
    scen() %>% group_by(scenario) %>% filter(time == max(time)) %>%
      summarise(oral = OU, genital = GU, skin = SK, attacks = ATT, BDCAF5 = BDCAF5, CRP = CRP, .groups = "drop") %>%
      arrange(attacks)
  }, digits = 2)

  output$bm_plot <- renderPlot({
    s <- sim(); b <- base()
    v <- c(CRP = "CRP (mg/L)", ENDO = "Endothelial activation", MOU = "Mucosal drive index",
           MEYE = "Ocular drive index", ATT_RATE = "Ocular attack rate (/year)", P_VISLOSS = "P(loss of useful vision)")
    d <- rbind(do.call(rbind, lapply(names(v), function(n) data.frame(time = s$time, value = s[[n]], var = v[[n]], arm = "Regimen"))),
               do.call(rbind, lapply(names(v), function(n) data.frame(time = b$time, value = b[[n]], var = v[[n]], arm = "Untreated"))))
    ggplot(d, aes(time, value, colour = arm)) + geom_line() + facet_wrap(~var, scales = "free_y") +
      scale_colour_manual(values = c(Regimen = COL[["drug"]], Untreated = COL[["base"]])) +
      labs(x = "Day", y = NULL, colour = NULL, title = "Biomarkers (CRP level is an assumption, not calibrated)") + theme_bd()
  })

  trial <- reactive({
    w <- input$tr_weeks
    pl <- bd_trial_oral(NULL, weeks = w, min_entry = input$tr_entry, sigma = input$tr_sigma, n = 20000)
    ap <- bd_trial_oral(dose_apremilast(30, days = w * 7), weeks = w, min_entry = input$tr_entry, sigma = input$tr_sigma, n = 20000)
    list(pl = pl, ap = ap)
  })
  output$tr_plot <- renderPlot({
    t <- trial()
    d <- rbind(data.frame(day = t$pl$time, ulcers = t$pl$mean, arm = "Placebo"),
               data.frame(day = t$ap$time, ulcers = t$ap$mean, arm = "Apremilast 30 mg BID"))
    ggplot(d, aes(day, ulcers, colour = arm)) + geom_line(linewidth = 1) +
      scale_colour_manual(values = c(Placebo = COL[["base"]], `Apremilast 30 mg BID` = COL[["drug"]])) +
      labs(x = "Day", y = "Mean oral ulcers per patient", colour = NULL, title = "Simulated oral-ulcer trial") + theme_bd()
  })
  output$tr_tab <- renderTable({
    t <- trial()
    data.frame(Readout = c("Mean ulcers at entry", "Mean ulcers at end", "AUC (ulcer-days)", "Complete response at end"),
               Placebo = c(t$pl$baseline, t$pl$wk_end, t$pl$auc, t$pl$cr),
               Apremilast = c(t$ap$baseline, t$ap$wk_end, t$ap$auc, t$ap$cr))
  }, digits = 3)

  output$vis_plot <- renderPlot({
    yrs <- 1:10
    d <- rbind(data.frame(year = yrs, p = bd_vision(NULL, yrs, female = 0, n = 5000), group = "Male, untreated"),
               data.frame(year = yrs, p = bd_vision(NULL, yrs, female = 1, n = 5000), group = "Female, untreated"))
    obs <- data.frame(year = c(5, 10, 5, 10), p = c(0.21, 0.30, 0.10, 0.17),
                      group = c("Male, untreated", "Male, untreated", "Female, untreated", "Female, untreated"))
    ggplot(d, aes(year, p, colour = group)) + geom_line(linewidth = 1) + geom_point(data = obs, size = 3, shape = 4, stroke = 1.5) +
      scale_y_continuous(labels = scales::percent) +
      labs(x = "Years since uveitis onset", y = "Loss of useful vision", colour = NULL,
           title = "Vision outcome (crosses: Tugal-Tutkun 2004)") + theme_bd()
  })
  output$cal_tab <- renderTable({
    validate(need(!is.null(cal_tab), "Run bd_validation.R to create bd_calibration.csv."))
    cal_tab[, c("id", "type", "check", "model", "lo", "hi", "pass", "source")]
  })
}

shinyApp(ui, server)
