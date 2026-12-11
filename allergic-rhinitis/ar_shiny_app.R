################################################################################
##  Allergic Rhinitis QSP — Shiny dashboard (v2, validated 2026-12-11)
##
##  Run:  shiny::runApp("ar_shiny_app.R")   (from the allergic-rhinitis/ dir)
##
##  v2 sources ar_mrgsolve_model.R, so the app always runs the validated
##  model.  v1 embedded its own copy of the (non-compiling) v1 model and
##  needed shinydashboard and DT; v2 uses only shiny + ggplot2.
##
##  Tabs: 1 Patient profile · 2 PK · 3 PD / mediators · 4 Clinical endpoints
##        5 Scenario comparison · 6 Biomarkers · 7 Validation & map
################################################################################

suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
})
app_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) ".")
mf <- if (file.exists("ar_mrgsolve_model.R")) "ar_mrgsolve_model.R" else file.path(app_dir, "ar_mrgsolve_model.R")
source(mf, local = TRUE)

DRUGS <- c("Cetirizine 10 mg qd" = "cet", "Fluticasone propionate 200 ug qd" = "fp",
           "Montelukast 10 mg qd" = "mlk", "Omalizumab 300 mg q4w" = "oma")

theme_ar <- theme_bw(base_size = 13) + theme(legend.position = "bottom")

run_user <- function(inp, drugs) {
  pars <- list(IGE0 = inp$ige_iu * 0.0126, EB0 = inp$eb0)
  ar_run("custom", drugs = drugs, season_d = inp$season_d, rand_d = inp$rand_d,
         oma_start_d = -inp$oma_lead,
         pollen = inp$pollen, param = pars, trial = as.numeric(inp$trial),
         pre_d = max(35, inp$oma_lead + 7), delta = 1)
}

ui <- navbarPage(
  "Allergic rhinitis QSP (v2)",
  header = fluidRow(column(12,
    wellPanel(fluidRow(
      column(3, checkboxGroupInput("drugs", "Regimen", DRUGS, selected = "fp")),
      column(3, sliderInput("pollen", "Pollen exposure (1 = typical peak day)", 0.2, 3, 1, 0.1),
                sliderInput("season_d", "Season length (days)", 14, 84, 56, 7)),
      column(3, sliderInput("rand_d", "Start of oral/nasal drug (season day)", -7, 28, 14, 1),
                sliderInput("oma_lead", "Omalizumab start (days before season)", 0, 56, 28, 7)),
      column(3, numericInput("ige_iu", "Baseline total IgE (IU/mL)", 150, 30, 700, 10),
                numericInput("eb0", "Off-season blood eosinophils (/uL)", 250, 50, 800, 10),
                checkboxInput("trial", "Include placebo (expectation) response", TRUE))
    ))
  )),
  tabPanel("1 Patient profile",
    fluidRow(column(6, h4("Simulated patient"), tableOutput("profile")),
             column(6, h4("Disease course without treatment"), plotOutput("nat_plot", height = 320)))),
  tabPanel("2 PK",
    plotOutput("pk_plot", height = 520), tableOutput("pk_table")),
  tabPanel("3 PD / mediators",
    plotOutput("pd_plot", height = 560)),
  tabPanel("4 Clinical endpoints",
    plotOutput("tnss_plot", height = 340), plotOutput("items_plot", height = 340),
    tableOutput("endpoint_table")),
  tabPanel("5 Scenario comparison",
    plotOutput("cmp_plot", height = 420), tableOutput("cmp_table")),
  tabPanel("6 Biomarkers",
    plotOutput("bio_plot", height = 560)),
  tabPanel("7 Validation & map",
    h4("Calibration and held-out checks (ar_validate())"),
    tableOutput("val_table"),
    h4("Mechanistic map"),
    p("See ar_qsp_model.svg in this folder (12 clusters; legend: green arrows stimulate, red tee arrows inhibit)."))
)

server <- function(input, output, session) {
  sim <- reactive({
    validate(need(input$season_d >= 14, "season must be at least 14 days"))
    o <- run_user(input, input$drugs)
    ref <- run_user(input, character())
    list(o = o, ref = ref)
  })

  output$profile <- renderTable({
    o <- sim()$ref
    data.frame(
      Item = c("Free IgE at start (IU/mL)", "Blood eosinophils off-season (/uL)",
               "Pollen exposure scale", "Season length (d)", "Regimen",
               "Mean TNSS days 14-28 without treatment"),
      Value = c(round(o$FREE_IGE_IU[1]), round(o$EOSB[1]), input$pollen, input$season_d,
                if (length(input$drugs)) paste(names(DRUGS)[DRUGS %in% input$drugs], collapse = " + ") else "none",
                round(mean_tnss(o, 14, min(28, input$season_d)), 2)))
  })

  output$nat_plot <- renderPlot({
    d <- daily_tnss(sim()$ref)
    ggplot(d, aes(day, TNSS)) + geom_step(colour = "#B23A48", linewidth = 1) +
      annotate("rect", xmin = 0, xmax = input$season_d, ymin = -Inf, ymax = Inf, alpha = 0.08, fill = "orange") +
      labs(x = "Season day", y = "Daily mean TNSS (0-12)", title = "No drug (pollen season shaded)") +
      coord_cartesian(ylim = c(0, 12)) + theme_ar
  })

  output$pk_plot <- renderPlot({
    o <- sim()$o
    long <- rbind(
      data.frame(day = o$day, value = o$CET, what = "Cetirizine plasma (ng/mL)"),
      data.frame(day = o$day, value = o$MLK, what = "Montelukast plasma (ng/mL)"),
      data.frame(day = o$day, value = o$FP_N, what = "Fluticasone on nasal mucosa (ug)"),
      data.frame(day = o$day, value = o$OMA_UG, what = "Omalizumab total serum (ug/mL)"))
    ggplot(long, aes(day, value)) + geom_line(colour = "#2E5EAA") +
      facet_wrap(~what, scales = "free_y") + labs(x = "Season day", y = NULL) + theme_ar
  })
  output$pk_table <- renderTable({
    o <- sim()$o; s <- o$day >= input$season_d - 2 & o$day < input$season_d - 1
    data.frame(Drug = c("Cetirizine", "Montelukast", "Omalizumab"),
               `Last-day Cmax` = c(max(o$CET[s]), max(o$MLK[s]), max(o$OMA_UG[s])),
               `Last-day Cmin` = c(min(o$CET[s]), min(o$MLK[s]), min(o$OMA_UG[s])),
               Units = c("ng/mL", "ng/mL", "ug/mL"), check.names = FALSE)
  }, digits = 1)

  output$pd_plot <- renderPlot({
    o <- sim()$o
    long <- rbind(
      data.frame(day = o$day, value = o$H1_OCC, what = "H1 receptor occupancy (%)"),
      data.frame(day = o$day, value = o$LT1_OCC, what = "CysLT1 receptor occupancy (%)"),
      data.frame(day = o$day, value = o$GR_PCT, what = "Nasal GR genomic effect (%)"),
      data.frame(day = o$day, value = o$HIS, what = "Nasal histamine (rel.)"),
      data.frame(day = o$day, value = o$LT, what = "Nasal cysteinyl-LT (rel.)"),
      data.frame(day = o$day, value = o$GRAN * 100, what = "Mast-cell granule content (%)"))
    ggplot(long, aes(day, value)) + geom_line(colour = "#4A7C59") +
      facet_wrap(~what, scales = "free_y", ncol = 2) + labs(x = "Season day", y = NULL) + theme_ar
  })

  output$tnss_plot <- renderPlot({
    a <- daily_tnss(sim()$o); a$arm <- "Selected regimen"
    b <- daily_tnss(sim()$ref); b$arm <- "No drug (same placebo setting)"
    ggplot(rbind(a, b), aes(day, TNSS, colour = arm)) + geom_step(linewidth = 1) +
      geom_vline(xintercept = input$rand_d, linetype = 2) +
      labs(x = "Season day", y = "Daily mean TNSS (0-12)", colour = NULL) +
      coord_cartesian(ylim = c(0, 12)) + theme_ar
  })
  output$items_plot <- renderPlot({
    o <- sim()$o
    long <- do.call(rbind, lapply(c("SNEEZE", "ITCH", "RHINO", "CONGEST"), function(v)
      data.frame(day = o$day, value = o[[v]], item = v)))
    ggplot(long, aes(day, value, colour = item)) + geom_line(alpha = 0.8) +
      labs(x = "Season day", y = "Item score (0-3)", colour = NULL) + theme_ar
  })
  output$endpoint_table <- renderTable({
    o <- sim()$o; r <- sim()$ref; a <- max(0, input$rand_d); b <- min(input$season_d, a + 14)
    data.frame(Window = sprintf("Season days %d-%d", a, b),
               `TNSS regimen` = mean_tnss(o, a, b), `TNSS no drug` = mean_tnss(r, a, b),
               Difference = mean_tnss(o, a, b) - mean_tnss(r, a, b),
               `Relative (%)` = 100 * (mean_tnss(o, a, b) / mean_tnss(r, a, b) - 1), check.names = FALSE)
  }, digits = 2)

  cmp <- reactive({
    arms <- c("placebo", "cet", "fp", "mlk", "cet_mlk", "cet_fp", "triple")
    do.call(rbind, lapply(arms, function(n) {
      o <- ar_run(n, pollen = input$pollen, season_d = input$season_d,
                  param = list(IGE0 = input$ige_iu * 0.0126, EB0 = input$eb0), delta = 1)
      d <- daily_tnss(o); d$arm <- AR_SCENARIOS[[n]]$label; d
    }))
  })
  output$cmp_plot <- renderPlot({
    ggplot(cmp(), aes(day, TNSS, colour = arm)) + geom_step() +
      geom_vline(xintercept = 14, linetype = 2) +
      labs(x = "Season day (randomised day 14)", y = "Daily mean TNSS", colour = NULL) +
      coord_cartesian(ylim = c(0, 12)) + theme_ar + guides(colour = guide_legend(ncol = 2))
  })
  output$cmp_table <- renderTable({
    d <- cmp(); d <- d[d$day >= 14 & d$day < 28, ]
    m <- tapply(d$TNSS, d$arm, mean)
    data.frame(Arm = names(m), `Mean TNSS wk 1-2` = as.numeric(m),
               `Difference vs placebo` = as.numeric(m) - m[["Placebo (trial)"]], check.names = FALSE)
  }, digits = 2)

  output$bio_plot <- renderPlot({
    o <- sim()$o
    long <- rbind(
      data.frame(day = o$day, value = o$FREE_IGE_IU, what = "Free IgE (IU/mL)"),
      data.frame(day = o$day, value = o$TOT_IGE_IU, what = "Total IgE (IU/mL)"),
      data.frame(day = o$day, value = o$FCE_PCT, what = "Mast-cell FceRI-IgE (% baseline)"),
      data.frame(day = o$day, value = o$EOSB, what = "Blood eosinophils (/uL)"),
      data.frame(day = o$day, value = o$EOSN, what = "Nasal eosinophils (x off-season)"),
      data.frame(day = o$day, value = o$TH2, what = "Nasal IL-4/IL-13 (x off-season)"))
    ggplot(long, aes(day, value)) + geom_line(colour = "#7A4E9C") +
      facet_wrap(~what, scales = "free_y", ncol = 2) + labs(x = "Season day", y = NULL) + theme_ar
  })

  output$val_table <- renderTable({
    v <- ar_validate()
    v$pass <- ifelse(v$pass, "pass", "MISS")
    v
  }, digits = 3)
}

shinyApp(ui, server)
