## ============================================================================
##  Ankylosing Spondylitis QSP v2 — interactive dashboard
##  Run from the ankylosing-spondylitis/ directory:
##      shiny::runApp("as_shiny_app.R")
##  The app compiles as_mrgsolve_model.R through as_sim.R (no inline copy of
##  the model, so the app and the validation suite always use the same ODEs).
##
##  Tabs: Patient profile · PK · Inflammation (PD) · Clinical endpoints
##        (virtual trial) · Scenario comparison · Biomarkers · Structure
## ============================================================================
library(shiny)
library(ggplot2)
library(tidyr)
local({
  here <- if (file.exists("as_sim.R")) "." else "ankylosing-spondylitis"
  source(file.path(here, "as_sim.R"), local = globalenv())
})
suppressPackageStartupMessages(library(dplyr))

MOD <- as_load_model()
ARM_CHOICES <- setNames(names(AS_ARMS), AS_ARMS)
PK_VARS <- c(ADA = "C_ADA", ETA = "C_ETA", SEC = "C_SEC", RZB = "C_RZB",
             TOF = "C_TOF", UPA = "C_UPA", NAP = "C_NAP", ADA_NAP = "C_ADA")
PK_UNIT <- c(C_ADA = "ug/mL", C_ETA = "ug/mL", C_SEC = "ug/mL", C_RZB = "ug/mL",
             C_TOF = "ng/mL", C_UPA = "ng/mL", C_NAP = "ug/mL")
ARM_COL <- c(PBO = "#7f8c8d", NAP = "#27ae60", ADA = "#2e86c1", ETA = "#1a5276",
             SEC = "#e74c3c", TOF = "#f39c12", UPA = "#8e44ad", RZB = "#16a085",
             IL6R = "#d35400", ADA_NAP = "#34495e")
TRIAL_OBS <- data.frame(
  arm = c("PBO", "ADA", "ETA", "SEC", "TOF", "UPA", "RZB"),
  trial = c("pooled placebo", "ATLAS wk12", "Davis 2003 wk12", "MEASURE 2 wk16",
            "Deodhar 2021 wk16", "SELECT-AXIS 1 wk14", "Baeten 2018 wk12"),
  ASAS20 = c(24.5, 58.2, 59, 61, 56.4, NA, NA),
  ASAS40 = c(15, NA, NA, 36, 40.6, 52, 15.0))

ui <- fluidPage(
  titlePanel("Ankylosing spondylitis QSP model (v2)"),
  sidebarLayout(
    sidebarPanel(width = 3,
      selectInput("arm", "Treatment", ARM_CHOICES, selected = "ADA"),
      sliderInput("weeks", "Simulation length (weeks)", 4, 104, 24, step = 4),
      h4("Patient"),
      sliderInput("D", "Disease drive D (1 = typical)", 0.2, 3, 1, step = 0.05),
      sliderInput("CRPA", "CRP responsiveness (mg/L per unit IL-6)", 0, 40, 11, step = 1),
      sliderInput("BFLOOR", "Non-inflammatory symptom floor (BASDAI)", 0, 5, 1, step = 0.1),
      sliderInput("BSPAN", "Inflammatory symptom span (BASDAI)", 1, 9, 6.5, step = 0.1),
      sliderInput("PMAX", "Placebo/context response", -0.2, 0.6, 0.17, step = 0.01),
      h4("Mechanism switches"),
      sliderInput("W23", "IL-23-dependent share of axial IL-17A", 0, 1, 0.15, step = 0.05),
      sliderInput("GDK", "TNF-DKK1 brake on Wnt (0 = off)", 0, 1, 0.3, step = 0.05),
      sliderInput("WPG", "PGE2-EP4 share of new bone formation", 0, 0.8, 0.3, step = 0.05),
      sliderInput("IL6RB", "Extra IL-6R blockade (all arms)", 0, 1, 0, step = 0.05)
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("Patient profile",
          br(), tableOutput("profile"),
          plotOutput("profile_plot", height = 300),
          helpText("Untreated values are the model's closed-form steady state for this patient.")),
        tabPanel("PK",
          br(), plotOutput("pk_plot", height = 330), plotOutput("inh_plot", height = 260),
          tableOutput("pk_table")),
        tabPanel("Inflammation (PD)",
          br(), plotOutput("pd_plot", height = 480)),
        tabPanel("Clinical endpoints",
          br(),
          fluidRow(column(4, numericInput("vp_n", "Virtual patients", 300, 100, 1500, 100)),
                   column(4, numericInput("vp_week", "Primary endpoint week", 12, 2, 52, 1)),
                   column(4, br(), actionButton("run_trial", "Run virtual trial"))),
          plotOutput("trial_plot", height = 320), tableOutput("trial_table"),
          helpText("ASAS20/40 use the four ASAS domains with patient-level domain scaling and visit noise; placebo is simulated in parallel.")),
        tabPanel("Scenario comparison",
          br(), checkboxGroupInput("cmp_arms", "Arms", ARM_CHOICES,
                                   selected = c("PBO", "NAP", "ADA", "SEC", "UPA", "RZB"),
                                   inline = TRUE),
          plotOutput("cmp_plot", height = 420), tableOutput("cmp_table")),
        tabPanel("Biomarkers",
          br(), plotOutput("bio_plot", height = 480)),
        tabPanel("Structure",
          br(), sliderInput("years", "Years", 2, 12, 8, step = 1),
          plotOutput("struct_plot", height = 340), tableOutput("struct_table"),
          helpText("Typical patient (PROG = 1). Resolving lesions keep repair tissue for ~2 years, so TNF blockade slows mSASSS only after a lag."))
      )
    )
  )
)

server <- function(input, output, session) {
  pars <- reactive(list(D = input$D, CRPA = input$CRPA, BFLOOR = input$BFLOOR,
                        BSPAN = input$BSPAN, PMAX = input$PMAX, W23 = input$W23,
                        GDK = input$GDK, WPG = input$WPG, IL6RB = input$IL6RB))
  run1 <- function(arm, days, p, delta = 0.5) {
    pp <- p; if (arm == "IL6R") pp$IL6RB <- max(p$IL6RB, 0.9)
    as_typical(MOD, if (arm == "IL6R") "PBO" else arm, days, par = pp, delta = delta) %>%
      mutate(arm = arm)
  }
  sim <- reactive(run1(input$arm, input$weeks * 7, pars()))
  sim_pbo <- reactive(run1("PBO", input$weeks * 7, pars()))

  output$profile <- renderTable({
    o <- sim_pbo()[1, ]
    data.frame(Quantity = c("Disease drive D", "Entheseal lesion (ENT)", "CRP (mg/L)",
                            "BASDAI (before placebo)", "ASDAS-CRP", "Lumbar BMD (% young adult)",
                            "Untreated mSASSS rate (units/yr)"),
               Value = c(input$D, round(o$ENT, 2), round(o$CRP, 1), round(o$SYM, 2),
                         round(o$ASDAS, 2), round(o$BMD_pct, 1),
                         round(1.0 * o$FM * o$WNT, 2)))
  })
  output$profile_plot <- renderPlot({
    o <- sim_pbo()[1, ]
    d <- data.frame(mediator = c("IL-23", "Th17", "innate IL-17", "IL-17A", "TNF", "IL-6", "lesion", "PGE2"),
                    v = c(o$IL23, o$TH17, o$INN, o$IL17, o$TNF, o$IL6, o$ENT, o$PGE2))
    ggplot(d, aes(mediator, v)) + geom_col(fill = "#2e86c1") +
      geom_hline(yintercept = 1, linetype = 2) +
      labs(x = NULL, y = "excess activity (1 = typical untreated AS)") + theme_bw(13)
  })

  output$pk_plot <- renderPlot({
    o <- sim(); a <- input$arm
    if (!a %in% names(PK_VARS)) {
      return(ggplot() + annotate("text", 0, 0, label = "No drug PK in this arm") + theme_void())
    }
    v <- PK_VARS[[a]]
    p <- ggplot(o, aes(week, .data[[v]])) + geom_line(colour = ARM_COL[[a]], linewidth = 1) +
      labs(x = "week", y = paste0(v, " (", PK_UNIT[[v]], ")"), title = AS_ARMS[[a]]) + theme_bw(13)
    if (a == "ADA_NAP") p <- p + geom_line(aes(y = C_NAP / 20), colour = ARM_COL[["NAP"]]) +
      labs(subtitle = "green: naproxen / 20 (ug/mL)")
    p
  })
  output$inh_plot <- renderPlot({
    o <- sim() %>% select(week, INH_TNF, INH_17, INH_23, INH_JAK, INH_COX) %>%
      pivot_longer(-week)
    ggplot(o, aes(week, value, colour = name)) + geom_line(linewidth = 0.9) +
      labs(x = "week", y = "fractional inhibition", colour = NULL) + ylim(0, 1) + theme_bw(13)
  })
  output$pk_table <- renderTable({
    o <- sim(); a <- input$arm
    if (!a %in% names(PK_VARS)) return(data.frame(note = "no drug"))
    v <- PK_VARS[[a]]; last <- o[o$week >= max(o$week) - 4, ]
    data.frame(arm = AS_ARMS[[a]], Cmax = signif(max(last[[v]]), 3),
               Cmin = signif(min(last[[v]]), 3), unit = PK_UNIT[[v]])
  })

  output$pd_plot <- renderPlot({
    o <- bind_rows(sim(), sim_pbo()) %>%
      select(arm, week, IL23, TH17, INN, IL17, TNF, IL6, ENT, PGE2) %>%
      pivot_longer(-c(arm, week))
    ggplot(o, aes(week, value, colour = arm)) + geom_line(linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y", ncol = 4) +
      scale_colour_manual(values = ARM_COL) +
      labs(x = "week", y = "excess activity", colour = NULL) + theme_bw(12)
  })

  trial <- eventReactive(input$run_trial, ignoreNULL = FALSE, {
    vp <- as_vpop(input$vp_n, seed = 1)
    p <- pars()[c("W23", "GDK", "WPG", "IL6RB")]
    arm <- input$arm
    bind_rows(as_rates(as_trial(MOD, arm, vp, input$vp_week, par = p)),
              if (arm != "PBO") as_rates(as_trial(MOD, "PBO", vp, input$vp_week, par = p)))
  })
  output$trial_plot <- renderPlot({
    r <- trial() %>% select(arm, ASAS20, ASAS40, BASDAI50, ASDAS_CII) %>%
      pivot_longer(-arm) %>% mutate(value = 100 * value)
    obs <- TRIAL_OBS %>% filter(arm %in% r$arm) %>%
      pivot_longer(c(ASAS20, ASAS40)) %>% filter(!is.na(value))
    ggplot(r, aes(name, value, fill = arm)) +
      geom_col(position = position_dodge(0.8), width = 0.7) +
      geom_point(data = obs, aes(name, value, group = arm), shape = 4, size = 4, stroke = 1.5,
                 position = position_dodge(0.8)) +
      scale_fill_manual(values = ARM_COL) +
      labs(x = NULL, y = "% of patients", fill = NULL,
           subtitle = "x = published trial value (week may differ from the one simulated)") +
      theme_bw(13)
  })
  output$trial_table <- renderTable({
    trial() %>% mutate(across(c(ASAS20, ASAS40, BASDAI50, ASDAS_CII, ASDAS_ID), ~ round(100 * .x, 1)),
                       across(where(is.double) & !c(ASAS20, ASAS40, BASDAI50, ASDAS_CII, ASDAS_ID), ~ round(.x, 2))) %>%
      select(arm, week, n, BASDAI0, dBASDAI, CRP_ratio, dASDAS, ASAS20, ASAS40, BASDAI50, ASDAS_CII)
  })

  cmp <- reactive({
    shiny::req(length(input$cmp_arms) > 0)  # mrgsolve also exports req()
    bind_rows(lapply(input$cmp_arms, function(a) run1(a, input$weeks * 7, pars(), delta = 1)))
  })
  output$cmp_plot <- renderPlot({
    o <- cmp() %>% select(arm, week, BASDAI, ASDAS, CRP, ENT) %>% pivot_longer(-c(arm, week))
    ggplot(o, aes(week, value, colour = arm)) + geom_line(linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y") + scale_colour_manual(values = ARM_COL) +
      labs(x = "week", y = NULL, colour = NULL) + theme_bw(13)
  })
  output$cmp_table <- renderTable({
    cmp() %>% group_by(arm) %>% summarise(
      `BASDAI end` = round(last(BASDAI), 2), `ASDAS end` = round(last(ASDAS), 2),
      `CRP end (mg/L)` = round(last(CRP), 1), `lesion ratio` = round(last(ENT) / first(ENT), 2))
  })

  output$bio_plot <- renderPlot({
    o <- bind_rows(sim(), sim_pbo()) %>%
      select(arm, week, CRP, BMD_pct, DKK1, WNT, RANKL, FM) %>% pivot_longer(-c(arm, week))
    ggplot(o, aes(week, value, colour = arm)) + geom_line(linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y", ncol = 3) + scale_colour_manual(values = ARM_COL) +
      labs(x = "week", y = NULL, colour = NULL) + theme_bw(12)
  })

  st <- reactive({
    arms <- unique(c("PBO", input$arm))
    bind_rows(lapply(arms, function(a) {
      pp <- pars(); pp$PMAX <- 0; if (a == "IL6R") pp$IL6RB <- max(pp$IL6RB, 0.9)
      as_typical(MOD, if (a == "IL6R") "PBO" else a, input$years * 365, par = pp, delta = 30) %>%
        mutate(arm = a, year = time / 365, dMS = MSASSS - first(MSASSS))
    }))
  })
  output$struct_plot <- renderPlot({
    ggplot(st(), aes(year, dMS, colour = arm)) + geom_line(linewidth = 1.1) +
      scale_colour_manual(values = ARM_COL) +
      labs(x = "year", y = "mSASSS change from baseline", colour = NULL) + theme_bw(13)
  })
  output$struct_table <- renderTable({
    st() %>% group_by(arm) %>% summarise(
      `0-2 y` = round(dMS[which.min(abs(year - 2))], 2),
      `total` = round(last(dMS), 2),
      `BMD change (%)` = round(100 * (last(BMD) / first(BMD) - 1), 1))
  })
}

shinyApp(ui, server)
