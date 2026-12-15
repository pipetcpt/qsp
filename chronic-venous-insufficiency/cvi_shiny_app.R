## =============================================================================
## Chronic Venous Insufficiency (CVI) QSP model — Shiny dashboard
## =============================================================================
## Rebuilt 2026-12-15 during scheduled validation.
##
## The previous version of this app did not use the QSP model at all: it
## carried its own closed-form curves, its own PK constants (MPFF ke 0.055/h
## against the model's 0.25/h, F 0.72 against 0.90), and a drug the ODE model
## never contained. Every number shown here now comes from the mrgsolve model
## in cvi_mrgsolve_model.R, so the dashboard, the ODEs and the mechanistic map
## describe one system.
##
## Run with:  shiny::runApp("cvi_shiny_app.R")
## =============================================================================

options(cvi.load_only = TRUE)   # load the model, skip its demo run
## shiny::runApp() sets the working directory to the app's folder; when the
## file is sourced directly, fall back to this script's own location.
cvi_model_file <- "cvi_mrgsolve_model.R"
if (!file.exists(cvi_model_file)) {
  here <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)),
                   error = function(e) ".")
  cvi_model_file <- file.path(here, "cvi_mrgsolve_model.R")
}
source(cvi_model_file)

suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
  library(tidyr)
})

CVI_PAL <- c("#1565C0", "#C62828", "#2E7D32", "#EF6C00",
             "#6A1B9A", "#00838F", "#AD1457", "#4E342E")

cvi_theme <- theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        legend.position  = "bottom",
        legend.title     = element_blank(),
        strip.background = element_rect(fill = "#ECEFF1", colour = NA),
        plot.title       = element_text(face = "bold", size = 12))

## Compression classes: interface pressure at the ankle (mmHg)
CVI_COMPRESSION <- c("None" = 0, "Class I (15-21 mmHg)" = 18,
                     "Class II (23-32 mmHg)" = 28,
                     "Class III (34-46 mmHg)" = 40,
                     "Four-layer bandage (~40 mmHg)" = 40)

CVI_DRUGS <- c("MPFF (Daflon) 500 mg bid"        = "MPFF",
               "Pentoxifylline 400 mg tid"       = "PTX",
               "Enoxaparin 4000 IU anti-Xa daily"= "LMWH",
               "Sulodexide 500 LSU bid"          = "SULO")

## -----------------------------------------------------------------------------
## UI
## -----------------------------------------------------------------------------

ui <- navbarPage(
  title = "CVI QSP dashboard",
  header = tags$head(tags$style(HTML(
    ".well{background:#FAFAFA} .nav-tabs{font-size:13px}
     .shiny-notification{position:fixed;top:60px;right:20px}"))),

  tabPanel(
    "1. Patient",
    sidebarLayout(
      sidebarPanel(
        width = 4,
        h4("Limb"),
        selectInput("preset", "Clinical picture",
                    choices = names(cvi_presets), selected = "C6 active ulcer"),
        sliderInput("vfi", "Venous filling index (mL/s)",
                    min = 1.5, max = 14, value = 11, step = 0.5),
        helpText("Air plethysmography: <2 competent, 2-4 mild, 4-7 moderate, >7 severe."),
        sliderInput("pump", "Calf pump efficiency", min = 0.45, max = 1.0,
                    value = 0.65, step = 0.05),
        sliderInput("ulcer", "Ulcer area at baseline (cm2)",
                    min = 0, max = 30, value = 6, step = 0.5),
        hr(),
        h4("Treatment"),
        selectInput("comp", "Compression", choices = names(CVI_COMPRESSION),
                    selected = "Four-layer bandage (~40 mmHg)"),
        checkboxGroupInput("drugs", "Drugs", choices = CVI_DRUGS,
                           selected = "PTX"),
        sliderInput("horizon", "Follow-up (days)", min = 30, max = 730,
                    value = 365, step = 5),
        actionButton("go", "Simulate", class = "btn-primary btn-block")
      ),
      mainPanel(
        width = 8,
        h4("Baseline state of this limb"),
        p(tags$em(paste(
          "Each preset is solved to the model's own untreated fixed point, so a",
          "simulation with no treatment stays where it starts apart from the slow",
          "progression of reflux."))),
        tableOutput("baseline_tbl"),
        hr(),
        h4("What changes over the follow-up"),
        plotOutput("overview_plot", height = "380px")
      )
    )
  ),

  tabPanel(
    "2. Pharmacokinetics",
    fluidRow(
      column(8, plotOutput("pk_plot", height = "420px")),
      column(4, h4("Steady state"), tableOutput("pk_tbl"),
             helpText(HTML(paste(
               "Diosmetin is the circulating active moiety of MPFF.",
               "Pentoxifylline is modelled as the parent + M1 active moiety.",
               "Enoxaparin is expressed as anti-Xa IU/mL and sulodexide as an",
               "exposure index in LSU/L."))))
    ),
    hr(),
    h4("First 3 days in detail"),
    plotOutput("pk_zoom", height = "300px")
  ),

  tabPanel(
    "3. Haemodynamics & oedema",
    fluidRow(
      column(6, plotOutput("avp_plot", height = "320px")),
      column(6, plotOutput("oedema_plot", height = "320px"))
    ),
    hr(),
    fluidRow(
      column(6, h4("Ambulatory venous pressure against reflux"),
             plotOutput("avp_curve", height = "300px")),
      column(6, h4("Compression dose-response"),
             plotOutput("comp_curve", height = "300px"))
    )
  ),

  tabPanel(
    "4. Biomarkers",
    p(tags$em(paste(
      "The inflammatory chain is a cascade of first-order transfers driven by",
      "venous pressure, so at steady state every index equals the pressure",
      "stimulus (AVP - 25 mmHg)/40."))),
    plotOutput("biomarker_plot", height = "420px"),
    hr(),
    fluidRow(column(6, h4("Baseline vs end of follow-up"),
                    tableOutput("biomarker_tbl")),
             column(6, h4("Pericapillary fibrin cuff"),
                    plotOutput("fibrin_plot", height = "260px")))
  ),

  tabPanel(
    "5. Clinical endpoints",
    fluidRow(
      column(4, plotOutput("ulcer_plot", height = "300px")),
      column(4, plotOutput("vcss_plot", height = "300px")),
      column(4, plotOutput("civiq_plot", height = "300px"))
    ),
    hr(),
    h4("Venous Clinical Severity Score components at the end of follow-up"),
    plotOutput("vcss_components", height = "280px")
  ),

  tabPanel(
    "6. Scenario comparison",
    p("Ten treatment strategies simulated from the same baseline limbs."),
    actionButton("run_sc", "Run the ten scenarios", class = "btn-primary"),
    hr(),
    plotOutput("scenario_plot", height = "420px"),
    hr(),
    tableOutput("scenario_tbl")
  ),

  tabPanel(
    "7. Virtual trial",
    sidebarLayout(
      sidebarPanel(
        width = 3,
        h4("Ulcer-healing trial"),
        sliderInput("n_pop", "Patients per arm", min = 50, max = 400,
                    value = 150, step = 50),
        sliderInput("area_med", "Median ulcer area (cm2)", min = 1, max = 15,
                    value = 5, step = 0.5),
        selectInput("trial_comp", "Background compression",
                    choices = names(CVI_COMPRESSION),
                    selected = "Four-layer bandage (~40 mmHg)"),
        actionButton("run_trial", "Run trial", class = "btn-primary btn-block"),
        helpText("Each arm reuses the same simulated patients, so the arms differ only in treatment.")
      ),
      mainPanel(
        width = 9,
        plotOutput("km_plot", height = "400px"),
        hr(),
        h4("Complete healing and risk ratios against compression alone"),
        tableOutput("trial_tbl"),
        helpText(HTML(paste(
          "Reference values &mdash; compression alone at 24 weeks 65 % (ESCHAR,",
          "Barwell 2004); pentoxifylline added to compression RR 1.56 and without",
          "compression RR 2.25 (Jull 2012 Cochrane); MPFF added to compression",
          "RR 1.32 (Coleridge-Smith 2005); sulodexide at 3 months RR 1.62",
          "(Coccheri 2002)."))))
    )
  ),

  tabPanel(
    "About",
    fluidRow(column(9,
      h3("Chronic venous insufficiency QSP model, v2"),
      p(HTML(paste(
        "Eighteen ordinary differential equations in days: eight for the",
        "pharmacokinetics of MPFF, pentoxifylline, enoxaparin and sulodexide,",
        "and ten for the disease &mdash; venous reflux, endothelial activation,",
        "leukocyte trapping, cytokines, MMP/TIMP imbalance, the pericapillary",
        "fibrin cuff, interstitial fluid, lipodermatosclerosis, ulcer area and",
        "the CIVIQ-20 quality-of-life score."))),
      h4("Things this dashboard will not pretend"),
      tags$ul(
        tags$li("Compression does not normalise ambulatory venous pressure; it lowers it by 10-15 %."),
        tags$li("No drug here repairs an incompetent valve, so reflux keeps progressing slowly on treatment."),
        tags$li("A fraction of simulated ulcers never close, as in every real trial."),
        tags$li("Stopping a drug returns the limb towards its untreated state.")),
      h4("Validation"),
      p(HTML(paste(
        "The model reproduces 39 of 39 pre-registered checks, 25 of which were",
        "held out from calibration. Run <code>cvi_run_validation()</code> to",
        "reproduce them, and see <code>../validation.md</code> for the record."))),
      p(tags$strong("For education and research only. Not for clinical use."))))
  )
)

## -----------------------------------------------------------------------------
## Server
## -----------------------------------------------------------------------------

server <- function(input, output, session) {

  ## Keep the sliders in step with the chosen preset.
  observeEvent(input$preset, {
    p <- cvi_presets[[input$preset]]
    updateSliderInput(session, "vfi",  value = p$vfi)
    updateSliderInput(session, "pump", value = p$pump)
    updateSliderInput(session, "ulcer",
                      value = if (grepl("C6", input$preset)) 6 else 0)
  }, ignoreInit = TRUE)

  p_int <- reactive(unname(CVI_COMPRESSION[[input$comp]]))

  baseline <- reactive({
    cvi_baseline(input$vfi, input$pump, ulcer = input$ulcer)
  })

  sim <- eventReactive(input$go, {
    withProgress(message = "Integrating the ODE system", value = 0.4, {
      cvi_simulate(baseline(), drugs = input$drugs, p_int = p_int(),
                   end = input$horizon, delta = 1)
    })
  }, ignoreNULL = FALSE)

  ## ---- Tab 1 ---------------------------------------------------------------
  output$baseline_tbl <- renderTable({
    b <- baseline()
    o <- cvi_simulate(b, character(), p_int(), end = 1, delta = 1)
    data.frame(
      Quantity = c("Venous filling index (mL/s)",
                   "Ambulatory venous pressure (mmHg)",
                   "Endothelial activation index",
                   "Pericapillary fibrin cuff",
                   "Ankle circumference excess (cm)",
                   "Lipodermatosclerosis (0-10)",
                   "Ulcer area (cm2)",
                   "VCSS (0-30)", "CIVIQ-20 (0 best, 100 worst)"),
      Value = c(sprintf("%.1f", b$BL_VFI), sprintf("%.1f", o$AVP[1]),
                sprintf("%.3f", b$BL_ENDO), sprintf("%.3f", b$BL_FIB),
                sprintf("%.2f", b$BL_IFV / 118), sprintf("%.2f", b$BL_LDS),
                sprintf("%.2f", b$BL_ULC), sprintf("%.1f", o$VCSS[1]),
                sprintf("%.1f", o$CIVIQ[1])),
      check.names = FALSE)
  }, striped = TRUE, width = "100%")

  output$overview_plot <- renderPlot({
    d <- sim() %>%
      select(time, AVP, OEDEMA, ULC_AREA, VCSS, CIVIQ, FIBCUFF) %>%
      pivot_longer(-time) %>%
      mutate(name = factor(name,
        levels = c("AVP", "OEDEMA", "FIBCUFF", "ULC_AREA", "VCSS", "CIVIQ"),
        labels = c("AVP (mmHg)", "Ankle excess (cm)", "Fibrin cuff",
                   "Ulcer area (cm2)", "VCSS", "CIVIQ-20")))
    ggplot(d, aes(time, value)) +
      geom_line(colour = CVI_PAL[1], linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y", nrow = 2) +
      labs(x = "Day", y = NULL) + cvi_theme
  })

  ## ---- Tab 2 ---------------------------------------------------------------
  pk_long <- function(d) {
    d %>% select(time, CDIOS, CPTX, CAXA, CSULO) %>%
      pivot_longer(-time) %>%
      mutate(name = factor(name, levels = c("CDIOS", "CPTX", "CAXA", "CSULO"),
        labels = c("Diosmetin (mg/L)", "Pentoxifylline moiety (mg/L)",
                   "Anti-Xa (IU/mL)", "Sulodexide (LSU/L)")))
  }
  output$pk_plot <- renderPlot({
    ggplot(pk_long(sim()), aes(time, value, colour = name)) +
      geom_line(linewidth = 0.8) +
      facet_wrap(~name, scales = "free_y") +
      scale_colour_manual(values = CVI_PAL) + guides(colour = "none") +
      labs(title = "Plasma exposure over the whole follow-up",
           x = "Day", y = NULL) + cvi_theme
  })
  output$pk_zoom <- renderPlot({
    d <- cvi_simulate(baseline(), input$drugs, p_int(), end = 3, delta = 0.02)
    ggplot(pk_long(d), aes(time, value, colour = name)) +
      geom_line(linewidth = 0.8) +
      facet_wrap(~name, scales = "free_y", nrow = 1) +
      scale_colour_manual(values = CVI_PAL) + guides(colour = "none") +
      labs(x = "Day", y = NULL) + cvi_theme
  })
  output$pk_tbl <- renderTable({
    d <- sim(); n <- nrow(d); w <- d[d$time > max(d$time) - 7, ]
    data.frame(
      Analyte = c("Diosmetin", "Pentoxifylline moiety", "Anti-Xa", "Sulodexide"),
      Cmax = sprintf("%.3f", c(max(w$CDIOS), max(w$CPTX), max(w$CAXA), max(w$CSULO))),
      Cmin = sprintf("%.3f", c(min(w$CDIOS), min(w$CPTX), min(w$CAXA), min(w$CSULO))),
      check.names = FALSE)
  }, striped = TRUE)

  ## ---- Tab 3 ---------------------------------------------------------------
  output$avp_plot <- renderPlot({
    ggplot(sim(), aes(time, AVP)) +
      geom_hline(yintercept = 30, linetype = "dashed", colour = "grey50") +
      annotate("text", x = 0, y = 31, label = "normal AVP", hjust = 0,
               size = 3, colour = "grey40") +
      geom_line(colour = CVI_PAL[2], linewidth = 1) +
      labs(title = "Ambulatory venous pressure", x = "Day", y = "mmHg") +
      cvi_theme
  })
  output$oedema_plot <- renderPlot({
    ggplot(sim(), aes(time, OEDEMA)) +
      geom_line(colour = CVI_PAL[1], linewidth = 1) +
      labs(title = "Ankle circumference above normal", x = "Day", y = "cm") +
      cvi_theme
  })
  output$avp_curve <- renderPlot({
    v <- seq(1.5, 14, by = 0.5)
    a <- vapply(v, function(x)
      cvi_simulate(cvi_baseline(x, input$pump), character(), 0,
                   end = 1, delta = 1)$AVP[1], 0)
    ggplot(data.frame(v, a), aes(v, a)) +
      geom_line(colour = CVI_PAL[3], linewidth = 1) +
      geom_point(data = data.frame(v = input$vfi,
        a = cvi_simulate(baseline(), character(), 0, end = 1, delta = 1)$AVP[1]),
        colour = CVI_PAL[2], size = 3) +
      labs(x = "Venous filling index (mL/s)", y = "AVP (mmHg)") + cvi_theme
  })
  output$comp_curve <- renderPlot({
    p <- seq(0, 50, by = 2)
    d <- do.call(rbind, lapply(p, function(x) {
      o <- cvi_simulate(baseline(), character(), x, end = 90, delta = 90)
      data.frame(p = x, AVP = o$AVP[1], oedema = o$OEDEMA[2])
    }))
    ggplot(pivot_longer(d, -p), aes(p, value, colour = name)) +
      geom_line(linewidth = 1) +
      facet_wrap(~name, scales = "free_y",
                 labeller = as_labeller(c(AVP = "AVP (mmHg)",
                                          oedema = "Ankle excess at 90 d (cm)"))) +
      scale_colour_manual(values = CVI_PAL[c(2, 1)]) + guides(colour = "none") +
      labs(x = "Interface pressure (mmHg)", y = NULL) + cvi_theme
  })

  ## ---- Tab 4 ---------------------------------------------------------------
  output$biomarker_plot <- renderPlot({
    d <- sim() %>% select(time, ENDO, WBC, CYT, MMP) %>%
      pivot_longer(-time) %>%
      mutate(name = factor(name, levels = c("ENDO", "WBC", "CYT", "MMP"),
        labels = c("Endothelial activation", "Leukocyte trapping",
                   "TNF-alpha / IL-1", "MMP / TIMP imbalance")))
    ggplot(d, aes(time, value, colour = name)) +
      geom_line(linewidth = 0.9) +
      scale_colour_manual(values = CVI_PAL) +
      labs(x = "Day", y = "Index (1.0 = the level reached at AVP 65 mmHg)") +
      cvi_theme
  })
  output$fibrin_plot <- renderPlot({
    ggplot(sim(), aes(time, FIBCUFF)) +
      geom_line(colour = CVI_PAL[4], linewidth = 1) +
      ylim(0, 1) + labs(x = "Day", y = "0 none, 1 confluent") + cvi_theme
  })
  output$biomarker_tbl <- renderTable({
    d <- sim(); a <- d[1, ]; b <- d[nrow(d), ]
    data.frame(
      Marker = c("Endothelial activation", "Leukocyte trapping",
                 "TNF-alpha / IL-1", "MMP / TIMP", "Fibrin cuff",
                 "Lipodermatosclerosis"),
      Baseline = sprintf("%.3f", c(a$ENDO, a$WBC, a$CYT, a$MMP, a$FIBCUFF, a$LDS)),
      End      = sprintf("%.3f", c(b$ENDO, b$WBC, b$CYT, b$MMP, b$FIBCUFF, b$LDS)),
      check.names = FALSE)
  }, striped = TRUE)

  ## ---- Tab 5 ---------------------------------------------------------------
  output$ulcer_plot <- renderPlot({
    ggplot(sim(), aes(time, ULC_AREA)) +
      geom_line(colour = CVI_PAL[2], linewidth = 1) +
      labs(title = "Ulcer area", x = "Day", y = "cm2") + cvi_theme
  })
  output$vcss_plot <- renderPlot({
    ggplot(sim(), aes(time, VCSS)) +
      geom_line(colour = CVI_PAL[5], linewidth = 1) + ylim(0, 30) +
      labs(title = "VCSS", x = "Day", y = "0-30") + cvi_theme
  })
  output$civiq_plot <- renderPlot({
    ggplot(sim(), aes(time, CIVIQ)) +
      geom_line(colour = CVI_PAL[3], linewidth = 1) + ylim(0, 100) +
      labs(title = "CIVIQ-20 (lower is better)", x = "Day", y = "0-100") +
      cvi_theme
  })
  output$vcss_components <- renderPlot({
    d <- sim(); b <- d[nrow(d), ]
    comp <- c(
      "Pain" = min(3, 2 * max(0, b$CYT)),
      "Varicose veins" = min(3, 3 * (b$VFI - 1.5) / 13.5 * 2.2),
      "Oedema" = min(3, b$OEDEMA / 1.1),
      "Pigmentation" = min(3, 3 * (b$LDS / 10) * 1.4),
      "Inflammation" = min(3, 2.4 * (b$LDS / 10) + 0.6 * min(1, max(0, b$CYT))),
      "Induration" = min(3, 3 * (b$LDS / 10)),
      "Ulcer number" = if (b$ULC_AREA > 0.05) 1 else 0,
      "Ulcer size" = if (b$ULC_AREA > 0.05) min(3, 1 + b$ULC_AREA / 4) else 0,
      "No compression" = if (p_int() > 0) 0 else 2)
    ggplot(data.frame(part = factor(names(comp), levels = rev(names(comp))),
                      v = as.numeric(comp)),
           aes(part, v)) +
      geom_col(fill = CVI_PAL[5], width = 0.65) + coord_flip() + ylim(0, 3) +
      labs(x = NULL, y = "Component score (0-3)") + cvi_theme
  })

  ## ---- Tab 6 ---------------------------------------------------------------
  scen <- eventReactive(input$run_sc, {
    withProgress(message = "Running the ten scenarios", value = 0.5,
                 cvi_scenarios(end = 365))
  })
  output$scenario_plot <- renderPlot({
    d <- scen() %>% select(scenario, time, ULC_AREA, OEDEMA, VCSS, CIVIQ) %>%
      pivot_longer(c(-scenario, -time)) %>%
      mutate(name = factor(name,
        levels = c("ULC_AREA", "OEDEMA", "VCSS", "CIVIQ"),
        labels = c("Ulcer area (cm2)", "Ankle excess (cm)", "VCSS", "CIVIQ-20")))
    ggplot(d, aes(time, value, colour = scenario)) +
      geom_line(linewidth = 0.8) +
      facet_wrap(~name, scales = "free_y") +
      scale_colour_manual(values = rep(CVI_PAL, 2)) +
      guides(colour = guide_legend(ncol = 2)) +
      labs(x = "Day", y = NULL) + cvi_theme +
      theme(legend.text = element_text(size = 8))
  })
  output$scenario_tbl <- renderTable({
    cvi_scenario_summary(scen(), 182)
  }, striped = TRUE, width = "100%")

  ## ---- Tab 7 ---------------------------------------------------------------
  trial <- eventReactive(input$run_trial, {
    withProgress(message = "Simulating the trial arms", value = 0.2, {
      p <- unname(CVI_COMPRESSION[[input$trial_comp]])
      vp <- cvi_virtual_population(n = input$n_pop, area_median = input$area_med,
                                   p_int = p)
      arms <- list("Compression alone" = character(),
                   "+ pentoxifylline"  = "PTX",
                   "+ MPFF"            = "MPFF",
                   "+ sulodexide"      = "SULO",
                   "No compression"    = character())
      out <- list()
      for (i in seq_along(arms)) {
        incProgress(1 / length(arms))
        id <- vp
        if (names(arms)[i] == "No compression") id$P_INT <- 0
        out[[names(arms)[i]]] <- cvi_simulate_pop(id, arms[[i]], end = 365,
                                                  delta = 7)
      }
      out
    })
  })
  output$km_plot <- renderPlot({
    tr <- trial()
    wk <- seq(0, 52, by = 2)
    d <- do.call(rbind, lapply(names(tr), function(nm)
      data.frame(arm = nm, week = wk,
                 healed = 100 * vapply(wk, function(w) cvi_healed_by(tr[[nm]], w), 0))))
    ggplot(d, aes(week, healed, colour = arm)) +
      geom_step(linewidth = 1) +
      geom_vline(xintercept = 24, linetype = "dashed", colour = "grey55") +
      annotate("text", x = 24.5, y = 3, label = "24 weeks", hjust = 0,
               size = 3, colour = "grey40") +
      scale_colour_manual(values = CVI_PAL) + ylim(0, 100) +
      labs(title = "Cumulative proportion with a completely healed ulcer",
           x = "Week", y = "%") + cvi_theme
  })
  output$trial_tbl <- renderTable({
    tr <- trial()
    ref <- cvi_healed_by(tr[["Compression alone"]], 24)
    data.frame(
      Arm = names(tr),
      `12 weeks` = sprintf("%.1f %%", 100 * vapply(tr, cvi_healed_by, 0, week = 12)),
      `24 weeks` = sprintf("%.1f %%", 100 * vapply(tr, cvi_healed_by, 0, week = 24)),
      `52 weeks` = sprintf("%.1f %%", 100 * vapply(tr, cvi_healed_by, 0, week = 52)),
      `RR at 24 weeks` = sprintf("%.2f",
        vapply(tr, cvi_healed_by, 0, week = 24) / ref),
      check.names = FALSE)
  }, striped = TRUE, width = "100%")
}

shinyApp(ui, server)
