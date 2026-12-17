##############################################################################
# Dilated Cardiomyopathy (DCM) QSP — Shiny dashboard v2.0
#
#   shiny::runApp("dcm_shiny_app.R")
#
# The app SOURCES dcm_mrgsolve_model.R, so the dashboard and the published
# model can never drift apart (v1 carried its own copy of the model code).
#
# Tabs: Patient profile | Pharmacokinetics | Target engagement |
#       Cardiac remodelling | Neurohormones & fibrosis |
#       Clinical endpoints | Scenario comparison | Virtual trial | About
##############################################################################

suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(DT)
})

# --- locate and source the model ------------------------------------------
.app_dir <- tryCatch({
  f <- normalizePath(sys.frames()[[1]]$ofile, mustWork = FALSE)
  if (is.na(f) || !nzchar(f)) getwd() else dirname(f)
}, error = function(e) getwd())
if (!file.exists(file.path(.app_dir, "dcm_mrgsolve_model.R")))
  .app_dir <- getwd()
source(file.path(.app_dir, "dcm_mrgsolve_model.R"), local = FALSE)

DRUGS <- c("Enalapril (ACE inhibitor)"            = "enalapril",
           "Sacubitril/valsartan (ARNI)"          = "arni",
           "Carvedilol (beta-blocker)"            = "carvedilol",
           "Spironolactone (MRA)"                 = "spironolactone",
           "Dapagliflozin (SGLT2 inhibitor)"      = "dapagliflozin",
           "Ivabradine (If inhibitor)"            = "ivabradine",
           "Furosemide (loop diuretic)"           = "furosemide")

theme_dcm <- function() {
  theme_bw(base_size = 13) +
    theme(legend.position = "bottom",
          plot.title = element_text(face = "bold"),
          panel.grid.minor = element_blank())
}

line_plot <- function(df, ycol, ylab, title, hline = NULL, hlab = NULL,
                      colour = "scenario") {
  p <- ggplot(df, aes(x = .data$week, y = .data[[ycol]]))
  p <- if (colour %in% names(df))
    p + geom_line(aes(colour = .data[[colour]]), linewidth = 1.1) else
    p + geom_line(linewidth = 1.1, colour = "#1f77b4")
  if (!is.null(hline))
    p <- p + geom_hline(yintercept = hline, linetype = "dashed",
                        colour = "grey40")
  p + labs(title = title, x = "Time (weeks)", y = ylab, colour = NULL) +
    theme_dcm()
}

# ===========================================================================
# UI
# ===========================================================================
ui <- fluidPage(
  titlePanel("Dilated Cardiomyopathy — QSP model v2.0"),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      h4("Patient"),
      sliderInput("lvef0", "Baseline LVEF (%)", 10, 45, 28, 1),
      sliderInput("lvedv0", "Baseline LVEDV (mL)", 150, 400, 240, 5),
      sliderInput("hr0", "Baseline heart rate (bpm)", 55, 110, 75, 1),
      sliderInput("ntbnp0", "Baseline NT-proBNP (pg/mL)", 200, 8000, 1600, 100),
      sliderInput("gfr0", "Baseline eGFR (mL/min/1.73m2)", 20, 110, 65, 1),
      sliderInput("fib0", "Baseline fibrosis (fraction)", 0.02, 0.45, 0.18,
                  0.01),
      sliderInput("prog", "Progression rate (1 = reference DCM)", 0, 3, 1, 0.1),
      sliderInput("recov", "Reverse-remodelling capacity", 0.2, 2, 1, 0.1),
      hr(),
      h4("Therapy"),
      checkboxGroupInput("drugs", NULL, choices = DRUGS,
                         selected = c("furosemide", "arni", "carvedilol",
                                      "spironolactone", "dapagliflozin")),
      sliderInput("dose_car", "Carvedilol dose (mg BID)", 3.125, 25, 25,
                  3.125),
      sliderInput("dose_sac", "Sacubitril dose (mg BID)", 24, 97, 97, 1),
      sliderInput("years", "Simulation length (years)", 0.25, 5, 1, 0.25),
      helpText("Doses are oral; ARNI gives the sacubitril and valsartan",
               "components together.")
    ),
    mainPanel(
      width = 9,
      tabsetPanel(
        id = "tabs",
        tabPanel("Patient profile",
                 br(), DT::dataTableOutput("tbl_profile"),
                 br(), plotOutput("plot_profile", height = "330px")),
        tabPanel("Pharmacokinetics",
                 br(), plotOutput("plot_pk", height = "420px"),
                 br(), DT::dataTableOutput("tbl_pk")),
        tabPanel("Target engagement",
                 br(), plotOutput("plot_engage", height = "420px")),
        tabPanel("Cardiac remodelling",
                 br(), plotOutput("plot_ef", height = "300px"),
                 plotOutput("plot_vol", height = "300px")),
        tabPanel("Neurohormones & fibrosis",
                 br(), plotOutput("plot_neuro", height = "320px"),
                 plotOutput("plot_fib", height = "300px")),
        tabPanel("Clinical endpoints",
                 br(), plotOutput("plot_bnp", height = "300px"),
                 plotOutput("plot_func", height = "300px"),
                 br(), DT::dataTableOutput("tbl_endpoints")),
        tabPanel("Scenario comparison",
                 br(), plotOutput("plot_scen_ef", height = "320px"),
                 plotOutput("plot_scen_surv", height = "320px"),
                 br(), DT::dataTableOutput("tbl_scen")),
        tabPanel("Virtual trial",
                 br(),
                 fluidRow(
                   column(6, selectInput("trial", "Trial to reproduce",
                     choices = c("PARADIGM-HF (ARNI vs enalapril)" = "paradigm",
                                 "DAPA-HF (dapagliflozin added)"   = "dapa",
                                 "COPERNICUS (carvedilol added)"   = "copernicus",
                                 "RALES (spironolactone added)"    = "rales",
                                 "SHIFT (ivabradine added)"        = "shift"))),
                   column(6, numericInput("trial_days", "Follow-up (days)",
                                          821, 90, 2000, 30))),
                 plotOutput("plot_trial", height = "340px"),
                 br(), DT::dataTableOutput("tbl_trial")),
        tabPanel("About",
                 br(), htmlOutput("about"))
      )
    )
  )
)

# ===========================================================================
# SERVER
# ===========================================================================
server <- function(input, output, session) {

  patient <- reactive({
    list(LVEF0 = input$lvef0, LVEDV0 = input$lvedv0, HR0 = input$hr0,
         NTBNP0 = input$ntbnp0, GFR0 = input$gfr0, FIB0 = input$fib0,
         PROG = input$prog, RECOV = input$recov)
  })

  doses <- reactive(list(carvedilol = input$dose_car,
                         sacubitril = input$dose_sac))

  sim <- reactive({
    days <- round(input$years * 365)
    out <- dcm_sim(input$drugs, days = days,
                   delta = max(3, days / 400),
                   params = patient(), doses = doses())
    out$week <- out$time / 168
    out
  })

  sim_untreated <- reactive({
    days <- round(input$years * 365)
    out <- dcm_sim("furosemide", days = days, delta = max(3, days / 400),
                   params = patient())
    out$week <- out$time / 168
    out
  })

  # ---------------- Patient profile ----------------------------------------
  output$tbl_profile <- DT::renderDataTable({
    s <- sim(); last <- s[nrow(s), ]
    data.frame(
      Variable = c("LVEF (%)", "LVEDV (mL)", "LVESV (mL)",
                   "Heart rate (bpm)", "Cardiac index (L/min/m2)",
                   "NT-proBNP (pg/mL)", "BNP (pg/mL)",
                   "eGFR (mL/min/1.73m2)", "6MWT (m)", "KCCQ",
                   "NYHA (modelled)", "Survival", "HF-hospitalisation free"),
      Baseline = round(c(s$EF[1], s$LVEDV[1], s$LVESV[1], s$HRATE[1],
                         s$CARDIDX[1], s$NTBNP[1], s$BNP[1], s$GFR[1],
                         s$SIXMWT[1], s$KCCQ[1], s$NYHA[1], 1, 1), 2),
      End = round(c(last$EF, last$LVEDV, last$LVESV, last$HRATE,
                    last$CARDIDX, last$NTBNP, last$BNP, last$GFR,
                    last$SIXMWT, last$KCCQ, last$NYHA, last$SURV,
                    last$HFHFREE), 2),
      check.names = FALSE)
  }, options = list(dom = "t", pageLength = 15), rownames = FALSE)

  output$plot_profile <- renderPlot({
    df <- bind_rows(mutate(sim(), arm = "Selected therapy"),
                    mutate(sim_untreated(), arm = "Diuretic only"))
    ggplot(df, aes(week, EF, colour = arm)) +
      geom_line(linewidth = 1.2) +
      labs(title = "LV ejection fraction", x = "Time (weeks)",
           y = "LVEF (%)", colour = NULL) + theme_dcm()
  })

  # ---------------- Pharmacokinetics ---------------------------------------
  pk_long <- reactive({
    s <- sim()
    s %>%
      select(week, Enalaprilat = CENA, Carvedilol = CCAR, Canrenone = CCAN,
             LBQ657 = CLBQ, Valsartan = CVAL, Dapagliflozin = CDAP,
             Ivabradine = CIVA, Furosemide = CFUR) %>%
      pivot_longer(-week, names_to = "Drug", values_to = "Conc") %>%
      group_by(Drug) %>% filter(max(Conc) > 0) %>% ungroup()
  })

  output$plot_pk <- renderPlot({
    df <- pk_long()
    validate(need(nrow(df) > 0, "No drug selected."))
    ggplot(df, aes(week, Conc, colour = Drug)) +
      geom_line(linewidth = 0.9) +
      facet_wrap(~Drug, scales = "free_y") +
      labs(title = "Plasma concentrations (active moiety)",
           x = "Time (weeks)", y = "Concentration (mg/L)") +
      theme_dcm() + theme(legend.position = "none")
  })

  output$tbl_pk <- DT::renderDataTable({
    df <- pk_long()
    validate(need(nrow(df) > 0, "No drug selected."))
    df %>% group_by(Drug) %>%
      summarise(`Cmax (mg/L)` = round(max(Conc), 4),
                `Css mean (mg/L)` = round(mean(Conc[week > max(week) / 2]), 4),
                .groups = "drop")
  }, options = list(dom = "t"), rownames = FALSE)

  # ---------------- Target engagement --------------------------------------
  output$plot_engage <- renderPlot({
    s <- sim()
    df <- s %>%
      select(week, `ACE inhibition` = EACEI, `AT1 blockade` = EARB,
             `beta1 blockade` = EBB, `MR blockade` = EMRA,
             `Neprilysin inhibition` = ENEP, `SGLT2 inhibition` = ESGL,
             `If inhibition` = EIVAC) %>%
      pivot_longer(-week, names_to = "Target", values_to = "Engagement") %>%
      group_by(Target) %>% filter(max(Engagement) > 0) %>% ungroup()
    validate(need(nrow(df) > 0, "No drug selected."))
    ggplot(df, aes(week, Engagement, colour = Target)) +
      geom_line(linewidth = 1) + ylim(0, 1) +
      labs(title = "Fractional target engagement",
           x = "Time (weeks)", y = "Fraction of maximal effect",
           colour = NULL) + theme_dcm()
  })

  # ---------------- Cardiac remodelling ------------------------------------
  output$plot_ef <- renderPlot({
    line_plot(sim(), "EF", "LVEF (%)",
              "LV ejection fraction", hline = 35, colour = "none") +
      annotate("text", x = Inf, y = 35, hjust = 1.05, vjust = -0.5,
               label = "ICD threshold 35 %", size = 3.4, colour = "grey30")
  })

  output$plot_vol <- renderPlot({
    s <- sim()
    df <- s %>% select(week, `LVEDV (mL)` = LVEDV, `LVESV (mL)` = LVESV,
                       `Stroke volume (mL)` = SVOL) %>%
      pivot_longer(-week, names_to = "Measure", values_to = "mL")
    ggplot(df, aes(week, mL, colour = Measure)) +
      geom_line(linewidth = 1) +
      labs(title = "Ventricular volumes", x = "Time (weeks)", y = "mL",
           colour = NULL) + theme_dcm()
  })

  # ---------------- Neurohormones & fibrosis -------------------------------
  output$plot_neuro <- renderPlot({
    s <- sim()
    df <- s %>%
      transmute(week,
                `Renin (x baseline)` = REN,
                `Angiotensin II (/baseline)` = ANGII / ANGII[1],
                `Aldosterone (/baseline)` = ALDO / ALDO[1],
                `Norepinephrine (/baseline)` = NE / NE[1],
                `Congestion index` = VOL) %>%
      pivot_longer(-week, names_to = "Mediator", values_to = "Value")
    ggplot(df, aes(week, Value, colour = Mediator)) +
      geom_line(linewidth = 1) +
      geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") +
      labs(title = "Neurohormonal axes (relative to baseline)",
           x = "Time (weeks)", y = "Relative level", colour = NULL) +
      theme_dcm()
  })

  output$plot_fib <- renderPlot({
    s <- sim()
    df <- s %>% transmute(week, `Fibrosis (%)` = 100 * FIB,
                          `TGF-beta (x baseline)` = 10 * TGFB,
                          `IL-6 (x baseline)` = 10 * IL6) %>%
      pivot_longer(-week, names_to = "Measure", values_to = "Value")
    ggplot(df, aes(week, Value, colour = Measure)) +
      geom_line(linewidth = 1) +
      labs(title = "Fibrosis and inflammation (cytokines scaled x10)",
           x = "Time (weeks)", y = "Value", colour = NULL) + theme_dcm()
  })

  # ---------------- Clinical endpoints -------------------------------------
  output$plot_bnp <- renderPlot({
    s <- sim()
    df <- s %>% select(week, `NT-proBNP (pg/mL)` = NTBNP, `BNP (pg/mL)` = BNP) %>%
      pivot_longer(-week, names_to = "Peptide", values_to = "pg/mL")
    ggplot(df, aes(week, .data[["pg/mL"]], colour = Peptide)) +
      geom_line(linewidth = 1) +
      labs(title = "Natriuretic peptides (neprilysin inhibition raises BNP while NT-proBNP falls)",
           x = "Time (weeks)", y = "pg/mL", colour = NULL) + theme_dcm()
  })

  output$plot_func <- renderPlot({
    s <- sim()
    df <- s %>% select(week, `6MWT (m)` = SIXMWT, `KCCQ (points)` = KCCQ,
                       `eGFR (mL/min/1.73m2)` = GFR) %>%
      pivot_longer(-week, names_to = "Measure", values_to = "Value")
    ggplot(df, aes(week, Value, colour = Measure)) +
      geom_line(linewidth = 1) + facet_wrap(~Measure, scales = "free_y") +
      labs(title = "Functional capacity, symptoms and renal function",
           x = "Time (weeks)", y = NULL) +
      theme_dcm() + theme(legend.position = "none")
  })

  output$tbl_endpoints <- DT::renderDataTable({
    s <- sim(); last <- s[nrow(s), ]
    data.frame(
      Endpoint = c("LVEF change (points)", "LVEDV change (mL)",
                   "NT-proBNP change (%)", "6MWT change (m)",
                   "KCCQ change (points)", "eGFR change (mL/min/1.73m2)",
                   "Modelled survival", "Modelled HF-hospitalisation-free"),
      Value = round(c(last$EF - s$EF[1], last$LVEDV - s$LVEDV[1],
                      100 * (last$NTBNP / s$NTBNP[1] - 1),
                      last$SIXMWT - s$SIXMWT[1], last$KCCQ - s$KCCQ[1],
                      last$GFR - s$GFR[1], last$SURV, last$HFHFREE), 2))
  }, options = list(dom = "t"), rownames = FALSE)

  # ---------------- Scenario comparison ------------------------------------
  scen <- reactive({
    days <- round(input$years * 365)
    dcm_run_scenarios(days = days, delta = max(6, days / 200),
                      params = patient())
  })

  output$plot_scen_ef <- renderPlot({
    line_plot(scen(), "EF", "LVEF (%)", "LVEF by treatment strategy")
  })
  output$plot_scen_surv <- renderPlot({
    line_plot(scen(), "SURV", "Modelled survival",
              "Modelled survival by treatment strategy")
  })
  output$tbl_scen <- DT::renderDataTable({
    scen() %>% group_by(scenario) %>% slice_tail(n = 1) %>%
      transmute(scenario, `LVEF (%)` = round(EF, 1),
                `LVEDV (mL)` = round(LVEDV),
                `NT-proBNP` = round(NTBNP), `BNP` = round(BNP),
                `HR (bpm)` = round(HRATE), `6MWT (m)` = round(SIXMWT),
                KCCQ = round(KCCQ), `eGFR` = round(GFR, 1),
                Survival = round(SURV, 3)) %>% ungroup()
  }, options = list(dom = "t", scrollX = TRUE), rownames = FALSE)

  # ---------------- Virtual trial ------------------------------------------
  trial <- reactive({
    p <- patient()
    switch(input$trial,
      paradigm = dcm_trial(c("furosemide", "enalapril", "carvedilol",
                             "spironolactone"),
                           arm_a = c("furosemide", "enalapril", "carvedilol",
                                     "spironolactone"),
                           arm_b = c("furosemide", "arni", "carvedilol",
                                     "spironolactone"),
                           runin_days = 180, trial_days = input$trial_days,
                           params = p),
      dapa = dcm_trial(c("furosemide", "enalapril", "carvedilol",
                         "spironolactone"),
                       arm_a = c("furosemide", "enalapril", "carvedilol",
                                 "spironolactone"),
                       arm_b = c("furosemide", "enalapril", "carvedilol",
                                 "spironolactone", "dapagliflozin"),
                       runin_days = 180, trial_days = input$trial_days,
                       params = p),
      copernicus = dcm_trial(c("furosemide", "enalapril"),
                             arm_a = c("furosemide", "enalapril"),
                             arm_b = c("furosemide", "enalapril", "carvedilol"),
                             runin_days = 30, trial_days = input$trial_days,
                             params = p),
      rales = dcm_trial(c("furosemide", "enalapril"),
                        arm_a = c("furosemide", "enalapril"),
                        arm_b = c("furosemide", "enalapril",
                                  "spironolactone"),
                        runin_days = 30, trial_days = input$trial_days,
                        params = p),
      shift = dcm_trial(c("furosemide", "enalapril", "carvedilol"),
                        arm_a = c("furosemide", "enalapril", "carvedilol"),
                        arm_b = c("furosemide", "enalapril", "carvedilol",
                                  "ivabradine"),
                        runin_days = 90, trial_days = input$trial_days,
                        params = p))
  })

  output$plot_trial <- renderPlot({
    tr <- trial()
    df <- bind_rows(mutate(tr$a, arm = "Control arm"),
                    mutate(tr$b, arm = "Intervention arm")) %>%
      mutate(week = time / 168)
    ggplot(df, aes(week, SURV, colour = arm)) +
      geom_line(linewidth = 1.1) +
      geom_vline(xintercept = tr$runin_h / 168, linetype = "dashed",
                 colour = "grey40") +
      labs(title = "Modelled survival (dashed line = randomisation)",
           x = "Time (weeks)", y = "Survival", colour = NULL) + theme_dcm()
  })

  output$tbl_trial <- DT::renderDataTable({
    tr <- trial()
    data.frame(
      Endpoint = c("All-cause death HR", "HF hospitalisation HR",
                   "Composite HR"),
      `Model` = round(c(dcm_hr(tr, "death"), dcm_hr(tr, "hfh"),
                        dcm_hr(tr, "composite")), 3),
      `Published` = c(
        switch(input$trial, paradigm = 0.84, dapa = 0.83, copernicus = 0.65,
               rales = 0.70, shift = 0.90),
        switch(input$trial, paradigm = 0.79, dapa = 0.70, copernicus = 0.73,
               rales = 0.65, shift = 0.74),
        switch(input$trial, paradigm = 0.80, dapa = 0.74, copernicus = 0.69,
               rales = 0.68, shift = 0.82)),
      check.names = FALSE)
  }, options = list(dom = "t"), rownames = FALSE)

  # ---------------- About ---------------------------------------------------
  output$about <- renderUI({
    HTML(paste0(
      "<p>This dashboard drives the dilated-cardiomyopathy QSP model ",
      "(<code>dcm_mrgsolve_model.R</code>, 35 compartments, hours).<br>",
      "The untreated patient is a steady state by construction; all ",
      "progression is carried by the intrinsic injury state, so setting the ",
      "progression slider to 0 gives a stationary heart.</p>",
      "<p>Calibration: PARADIGM-HF, PROVE-HF, EVALUATE-HF, DAPA-HF, ",
      "EMPEROR-Reduced, COPERNICUS, CIBIS-II, MERIT-HF, RALES, SOLVD, ",
      "CONSENSUS, SHIFT, the Australia-New Zealand carvedilol trial and ",
      "TRED-HF. The achieved values for every anchor are in ",
      "<code>dcm_validation_report.md</code>; run ",
      "<code>Rscript dcm_calibration_checks.R</code> to reproduce them.</p>",
      "<p><b>Educational / research use only — not for clinical ",
      "decision-making.</b></p>"))
  })
}

shinyApp(ui, server)
