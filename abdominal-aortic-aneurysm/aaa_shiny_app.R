## ============================================================================
## AAA QSP Shiny Application (v2.0, validated 2026-12-09)
## Run from the repository root or from this directory:
##   shiny::runApp("abdominal-aortic-aneurysm/aaa_shiny_app.R")
## The app sources aaa_mrgsolve_model.R so that the dashboard and the script
## always use the identical ODE system.
## Tabs: Patient profile · PK · PD (wall biology) · Clinical endpoints ·
##       Scenario comparison · Biomarkers · Trial validation · About
## ============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(mrgsolve)
  library(dplyr)
  library(ggplot2)
  library(tidyr)
})

AAA_SOURCE_ONLY <- TRUE
.model_file <- c("aaa_mrgsolve_model.R",
                 file.path("abdominal-aortic-aneurysm", "aaa_mrgsolve_model.R"))
.model_file <- .model_file[file.exists(.model_file)][1]
if (is.na(.model_file)) stop("aaa_mrgsolve_model.R not found next to the app")
source(.model_file, local = TRUE)

drug_choices <- c("Doxycycline" = "doxy", "Simvastatin" = "statin",
                  "Propranolol" = "propranolol", "Telmisartan" = "telmisartan")

theme_set(theme_bw(base_size = 13))

ui <- navbarPage(
  "AAA QSP model",
  ## ---------------------------------------------------------------- 1
  tabPanel("Patient profile",
    sidebarLayout(
      sidebarPanel(
        sliderInput("D0", "Baseline maximal diameter (mm)", 30, 54, 42, 1),
        sliderInput("SBP0", "Systolic BP (mmHg)", 100, 180, 140, 5),
        sliderInput("HR0", "Heart rate (bpm)", 50, 100, 72, 1),
        sliderInput("ELAST0", "Residual medial elastin (fraction of normal)", 0.1, 0.6, 0.3, 0.05),
        checkboxInput("SMOKER", "Current smoker", FALSE),
        checkboxInput("DIABETES", "Diabetes mellitus", FALSE),
        radioButtons("FEMALE", "Sex", c("Male" = 0, "Female" = 1), inline = TRUE),
        sliderInput("years", "Simulation horizon (years)", 1, 10, 5, 1)
      ),
      mainPanel(
        h4("Natural history for this patient"),
        tableOutput("profile_tab"),
        plotOutput("profile_plot", height = 330),
        p("Growth law: dD/dt = G40 · (LOAD/CAPACITY)^0.84 + 0.35·smoker − 0.51·diabetes (mm/y). ",
          "Rupture hazard 0.6 %/y at 50 mm (men), ×1.91 per +5 mm, ×4 women, ×2 smokers.")
      ))),
  ## ---------------------------------------------------------------- 2
  tabPanel("PK",
    sidebarLayout(
      sidebarPanel(
        selectInput("pk_drug", "Drug", drug_choices),
        numericInput("pk_dose", "Dose (mg)", 100, 1, 500),
        numericInput("pk_ii", "Dosing interval (h)", 12, 4, 48),
        sliderInput("pk_days", "Days", 1, 21, 7, 1)
      ),
      mainPanel(plotOutput("pk_plot", height = 420), tableOutput("pk_tab")))),
  ## ---------------------------------------------------------------- 3
  tabPanel("PD: wall biology",
    sidebarLayout(
      sidebarPanel(
        checkboxGroupInput("pd_drugs", "Treatment", drug_choices, selected = "doxy"),
        helpText("Standard regimens: doxycycline 100 mg q12h, simvastatin 40 mg q24h, ",
                 "propranolol 40 mg q8h, telmisartan 40 mg q24h.")
      ),
      mainPanel(plotOutput("pd_plot", height = 560)))),
  ## ---------------------------------------------------------------- 4
  tabPanel("Clinical endpoints",
    fluidRow(column(12, plotOutput("clin_plot", height = 380))),
    fluidRow(column(12, tableOutput("clin_tab")))),
  ## ---------------------------------------------------------------- 5
  tabPanel("Scenario comparison",
    fluidRow(column(12, checkboxGroupInput("scen_sel", "Scenarios", names(aaa_scenarios),
                                           selected = names(aaa_scenarios), inline = TRUE))),
    fluidRow(column(6, plotOutput("scen_diam", height = 380)),
             column(6, plotOutput("scen_rupt", height = 380))),
    fluidRow(column(12, tableOutput("scen_tab")))),
  ## ---------------------------------------------------------------- 6
  tabPanel("Biomarkers",
    sidebarLayout(
      sidebarPanel(selectInput("bm_scen", "Scenario", names(aaa_scenarios),
                               selected = names(aaa_scenarios)[2])),
      mainPanel(plotOutput("bm_plot", height = 520),
                helpText("Indices are normalised to a reference AAA (40 mm, 140 mmHg) = 1.")))),
  ## ---------------------------------------------------------------- 7
  tabPanel("Trial validation",
    h4("Model replay of published trials (same baseline diameter and duration)"),
    tableOutput("val_tab"),
    plotOutput("val_plot", height = 360)),
  ## ---------------------------------------------------------------- 8
  tabPanel("About",
    h4("Model"),
    p("21 ODEs: doxycycline (gut, central, peripheral, aortic wall), simvastatin acid, ",
      "propranolol, telmisartan (2-cmt), and wall macrophages, ROS, MMP-9, MMP-2, VSMC, ",
      "elastin, collagen, intraluminal thrombus, maximal diameter and cumulative rupture hazard."),
    p("Calibrated to RESCAN growth/rupture (Bown 2013), Sweeting 2012 covariates, and the ",
      "null drug trials N-TA3CT, PHAST, PAT and TEDY. See aaa_validation_report.md."),
    p("Educational/research model; not for clinical decisions."))
)

server <- function(input, output, session) {

  pt <- reactive(list(D0 = input$D0, SBP0 = input$SBP0, HR0 = input$HR0,
                      ELAST0 = input$ELAST0, SMOKER = as.numeric(input$SMOKER),
                      DIABETES = as.numeric(input$DIABETES),
                      FEMALE = as.numeric(input$FEMALE)))
  run <- function(regimens, years = input$years, delta = 24 * 7)
    do.call(aaa_simulate, c(list(regimens = regimens, years = years, delta = delta), pt()))

  std <- list(doxy = c("doxy", 100, 12), statin = c("statin", 40, 24),
              propranolol = c("propranolol", 40, 8), telmisartan = c("telmisartan", 40, 24))

  nh <- reactive(run(list()))

  t55 <- function(d) if (any(d$DIAM >= 55)) round(min(d$year[d$DIAM >= 55]), 2) else NA

  output$profile_tab <- renderTable({
    d <- nh()
    data.frame(Measure = c("Growth now (mm/y)", "Rupture hazard now (%/y)",
                           "Years to 55 mm", paste0("Diameter at ", input$years, " y (mm)"),
                           paste0("Cumulative rupture risk at ", input$years, " y (%)")),
               Value = c(round(d$GROWTH_MMY[1], 2), round(d$HAZ_PCT_Y[1], 3),
                         ifelse(is.na(t55(d)), paste0(">", input$years), t55(d)),
                         round(tail(d$DIAM, 1), 1), round(100 * tail(d$P_RUPT, 1), 2)))
  })
  output$profile_plot <- renderPlot({
    ggplot(nh(), aes(year, DIAM)) + geom_line(linewidth = 1.1, colour = "firebrick") +
      geom_hline(yintercept = c(55, if (input$FEMALE == "1") 50), linetype = 2) +
      labs(x = "Years", y = "Maximal diameter (mm)",
           title = "Natural history (dashed: repair thresholds 55 mm men / 50 mm women)")
  })

  output$pk_plot <- renderPlot({
    d <- aaa_simulate(regimens = list(c(input$pk_drug, input$pk_dose, input$pk_ii)),
                      years = input$pk_days / 365, delta = 0.25)
    col <- c(doxy = "CP_D", statin = "CP_S", propranolol = "CP_B", telmisartan = "CP_T")[[input$pk_drug]]
    d$conc <- d[[col]]
    g <- ggplot(d, aes(time, conc)) + geom_line(linewidth = 1, colour = "steelblue") +
      labs(x = "Time (h)", y = "Plasma concentration (ng/mL)")
    if (input$pk_drug == "doxy")
      g <- g + geom_line(aes(y = CW_D), colour = "darkorange", linewidth = 1, linetype = 2) +
        labs(subtitle = "dashed: aortic wall")
    g
  })
  output$pk_tab <- renderTable({
    d <- aaa_simulate(regimens = list(c(input$pk_drug, input$pk_dose, input$pk_ii)),
                      years = input$pk_days / 365, delta = 0.25)
    col <- c(doxy = "CP_D", statin = "CP_S", propranolol = "CP_B", telmisartan = "CP_T")[[input$pk_drug]]
    last <- d[d$time >= max(d$time) - input$pk_ii, ]
    data.frame(`Cmax last interval (ng/mL)` = max(last[[col]]),
               `Cmin last interval (ng/mL)` = min(last[[col]]),
               `Cavg last interval (ng/mL)` = mean(last[[col]]), check.names = FALSE)
  }, digits = 2)

  pd_sim <- reactive({
    regs <- unname(std[input$pd_drugs])
    bind_rows(run(list()) %>% mutate(arm = "No treatment"),
              run(regs) %>% mutate(arm = "Treated"))
  })
  output$pd_plot <- renderPlot({
    pd_sim() %>% select(year, arm, MAC, ROS, MMP9, MMP2, VSMC, COLL, ELAST, CAP) %>%
      pivot_longer(-c(year, arm)) %>%
      ggplot(aes(year, value, colour = arm)) + geom_line(linewidth = 1) +
      facet_wrap(~name, scales = "free_y", ncol = 4) + labs(x = "Years", y = NULL)
  })

  scen <- reactive({
    bind_rows(lapply(names(aaa_scenarios), function(nm)
      run(aaa_scenarios[[nm]]) %>% mutate(scenario = nm)))
  })
  output$clin_plot <- renderPlot({
    scen() %>% filter(scenario %in% names(aaa_scenarios)[c(1, 2, 4, 6)]) %>%
      select(year, scenario, DIAM, GROWTH_MMY, SBP, `P_RUPT`) %>%
      mutate(P_RUPT = 100 * P_RUPT) %>%
      pivot_longer(-c(year, scenario)) %>%
      ggplot(aes(year, value, colour = scenario)) + geom_line(linewidth = 1) +
      facet_wrap(~name, scales = "free_y", ncol = 4) + labs(x = "Years", y = NULL) +
      theme(legend.position = "bottom")
  })
  scen_summary <- reactive({
    scen() %>% group_by(scenario) %>%
      summarise(`Diameter at end (mm)` = round(last(DIAM), 1),
                `Mean growth (mm/y)` = round((last(DIAM) - first(DIAM)) / last(year), 2),
                `Years to 55 mm` = if (any(DIAM >= 55)) round(min(year[DIAM >= 55]), 2) else NA_real_,
                `Cumulative rupture (%)` = round(100 * last(P_RUPT), 2),
                `SBP (mmHg)` = round(last(SBP), 0), .groups = "drop")
  })
  output$clin_tab <- renderTable(scen_summary())
  output$scen_diam <- renderPlot({
    scen() %>% filter(scenario %in% input$scen_sel) %>%
      ggplot(aes(year, DIAM, colour = scenario)) + geom_line(linewidth = 1) +
      geom_hline(yintercept = 55, linetype = 2) + labs(x = "Years", y = "Diameter (mm)") +
      theme(legend.position = "none")
  })
  output$scen_rupt <- renderPlot({
    scen() %>% filter(scenario %in% input$scen_sel) %>%
      ggplot(aes(year, 100 * P_RUPT, colour = scenario)) + geom_line(linewidth = 1) +
      labs(x = "Years", y = "Cumulative rupture probability (%)", colour = NULL)
  })
  output$scen_tab <- renderTable(scen_summary() %>% filter(scenario %in% input$scen_sel))

  output$bm_plot <- renderPlot({
    run(aaa_scenarios[[input$bm_scen]], years = min(input$years, 2), delta = 24) %>%
      select(year, MAC, MMP9, MMP2, ROS, ILT, CW_D) %>%
      mutate(CW_D = CW_D / 1000) %>% rename(`Doxycycline wall (mg/L)` = CW_D,
                                            `ILT thickness (mm)` = ILT) %>%
      pivot_longer(-year) %>%
      ggplot(aes(year, value)) + geom_line(linewidth = 1, colour = "purple4") +
      facet_wrap(~name, scales = "free_y") + labs(x = "Years", y = NULL)
  })

  val <- reactive({
    tr <- list(
      list("N-TA3CT: doxy 100 mg BID", list(c("doxy", 100, 12)), 2, 43, 3.6, 3.6),
      list("PHAST: doxy 100 mg QD", list(c("doxy", 100, 24)), 1.5, 43, 3.3, 4.1),
      list("PAT: propranolol", list(c("propranolol", 40, 8)), 2.5, 38, 2.6 * 2.5, 2.2 * 2.5),
      list("TEDY: telmisartan 40 mg", list(c("telmisartan", 40, 24)), 2, 40, 1.78 * 2, 1.68 * 2))
    bind_rows(lapply(tr, function(x) {
      pl <- aaa_simulate(years = x[[3]], D0 = x[[4]])
      dr <- aaa_simulate(regimens = x[[2]], years = x[[3]], D0 = x[[4]])
      data.frame(Trial = x[[1]], `Years` = x[[3]], `D0 (mm)` = x[[4]],
                 `Model placebo (mm)` = round(tail(pl$DIAM, 1) - x[[4]], 2),
                 `Model drug (mm)` = round(tail(dr$DIAM, 1) - x[[4]], 2),
                 `Model drug/placebo` = round((tail(dr$DIAM, 1) - x[[4]]) / (tail(pl$DIAM, 1) - x[[4]]), 2),
                 `Observed placebo (mm)` = x[[5]], `Observed drug (mm)` = x[[6]],
                 `Observed drug/placebo` = round(x[[6]] / x[[5]], 2), check.names = FALSE)
    }))
  })
  output$val_tab <- renderTable(val())
  output$val_plot <- renderPlot({
    val() %>% select(Trial, Model = `Model drug/placebo`, Observed = `Observed drug/placebo`) %>%
      pivot_longer(-Trial) %>%
      ggplot(aes(Trial, value, fill = name)) + geom_col(position = "dodge") +
      geom_hline(yintercept = 1, linetype = 2) + coord_flip() +
      labs(y = "Growth ratio, drug / placebo", x = NULL, fill = NULL)
  })
}

shinyApp(ui, server)
