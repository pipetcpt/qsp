## ============================================================================
##  Anorexia Nervosa (AN) QSP v2 — Shiny dashboard
##  Tabs: 1 Patient profile · 2 Energy & body composition · 3 Neuroendocrine
##        axes · 4 Drug PK · 5 Refeeding safety · 6 Bone · 7 Clinical
##        endpoints · 8 Scenario comparison · 9 Virtual trials · 10 About
##  Run:  shiny::runApp("an_shiny_app.R")   (from anorexia-nervosa/)
##  Needs: shiny, mrgsolve, dplyr, ggplot2. The app sources an_sim.R, which
##  compiles an_mrgsolve_model.R, so it always runs the validated v2 model.
##  EDUCATIONAL / RESEARCH USE ONLY — not a refeeding protocol.
## ============================================================================
suppressPackageStartupMessages({
  library(shiny); library(mrgsolve); library(dplyr); library(ggplot2)
})
here <- if (file.exists("an_sim.R")) "." else "anorexia-nervosa"
source(file.path(here, "an_sim.R"), local = globalenv())
MOD <- an_load_model(here)

SC_KEYS <- names(AN_SCENARIOS)
names(SC_KEYS) <- an_scenario_labels()

theme_an <- function() theme_minimal(base_size = 13) +
  theme(legend.position = "bottom", legend.title = element_blank(),
        panel.grid.minor = element_blank())
line_plot <- function(d, vars, labs, ylab, h = NULL) {
  dd <- do.call(rbind, lapply(seq_along(vars), function(i)
    data.frame(time = d$time, value = d[[vars[i]]], var = labs[i])))
  dd$var <- factor(dd$var, levels = labs)
  p <- ggplot(dd, aes(time, value, colour = var)) + geom_line(linewidth = 0.9) +
    labs(x = "Days", y = ylab) + theme_an()
  if (!is.null(h)) p <- p + geom_hline(yintercept = h, linetype = 2, colour = "grey40")
  p
}

ui <- fluidPage(
  titlePanel("Anorexia nervosa — QSP model v2"),
  sidebarLayout(
    sidebarPanel(width = 3,
      selectInput("scen", "Scenario", choices = SC_KEYS, selected = "inpatient_hcr"),
      numericInput("days", "Horizon (days, 0 = scenario default)", 0, min = 0, max = 1460),
      tags$hr(), tags$b("Patient overrides"),
      sliderInput("bmi", "Presenting BMI (0 = scenario patient)", 0, 19, 0, step = 0.1),
      sliderInput("sev", "Trait severity (0 = scenario patient)", 0, 1, 0, step = 0.05),
      selectInput("age", "Age group", c("scenario" = "", "Adolescent" = "1", "Adult" = "0")),
      checkboxInput("purge", "Binge/purge subtype", FALSE),
      sliderInput("dur", "Illness duration (years)", 0.5, 15, 1.5, step = 0.5),
      sliderInput("txr", "Psychotherapy responsiveness (x)", 0.25, 3, 1, step = 0.05),
      tags$hr(), tags$b("Add-on treatment"),
      checkboxInput("proph", "Phosphate/Mg/thiamine prophylaxis", FALSE),
      numericInput("olz", "Olanzapine mg/day (0 = none)", 0, min = 0, max = 15, step = 2.5),
      numericInput("flx", "Fluoxetine mg/day (0 = none)", 0, min = 0, max = 80, step = 20),
      checkboxInput("e2", "Transdermal estradiol 100 ug/day", FALSE),
      checkboxInput("tptd", "Teriparatide 20 ug/day", FALSE),
      checkboxInput("ris", "Risedronate 35 mg/week", FALSE),
      checkboxInput("ocp", "Oral contraceptive (ethinyl estradiol)", FALSE),
      checkboxInput("smoker", "Smoker (olanzapine CL x 1.5)", FALSE)
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("1 Patient profile", br(), tableOutput("profile"), plotOutput("p_drive", height = 300)),
        tabPanel("2 Energy & body composition", plotOutput("p_wt", height = 300), plotOutput("p_energy", height = 300)),
        tabPanel("3 Neuroendocrine", plotOutput("p_lep", height = 300), plotOutput("p_endo", height = 300)),
        tabPanel("4 Drug PK", plotOutput("p_pk", height = 300), plotOutput("p_pk2", height = 300)),
        tabPanel("5 Refeeding safety", plotOutput("p_lytes", height = 300), plotOutput("p_qtc", height = 300)),
        tabPanel("6 Bone", plotOutput("p_bone", height = 300), plotOutput("p_markers", height = 300)),
        tabPanel("7 Clinical endpoints", br(), tableOutput("endpoints"), plotOutput("p_hr", height = 300)),
        tabPanel("8 Scenario comparison",
                 checkboxGroupInput("cmp", NULL, choices = SC_KEYS,
                                    selected = c("inpatient_hcr", "inpatient_lcr", "untreated"), inline = TRUE),
                 selectInput("cmpvar", "Variable", c("BMI", "pmBMI", "EDEQ_global", "PHOS", "HR",
                                                    "BMD_Z", "E2_total", "LEP", "IGF1")),
                 plotOutput("p_cmp", height = 380)),
        tabPanel("9 Virtual trials",
                 p("Re-runs the calibrated virtual trials (takes a few seconds)."),
                 actionButton("go_vt", "Run Lock 2010 and Attia 2019 virtual trials"),
                 tableOutput("vt")),
        tabPanel("10 About", br(),
                 p("v2 model (validated 2026-12-11). Set-point restriction with starvation-perpetuated",
                   "cognition, Forbes body composition, starvation neuroendocrine cascade, bone accrual and",
                   "remodelling, refeeding electrolyte shifts, and PK-PD for olanzapine, fluoxetine,",
                   "transdermal estradiol, teriparatide and risedronate."),
                 p("Calibration and limitations: an_validation_report.md. References: an_references.md."),
                 p(tags$b("Research and education only. Not a refeeding protocol.")))
      )
    )
  )
)

server <- function(input, output, session) {
  user_par <- reactive({
    p <- list(ILLNESS_DUR = input$dur, TXR = input$txr, PURGE = as.numeric(input$purge),
              PROPH = as.numeric(input$proph), OCP_ORAL = as.numeric(input$ocp),
              SMOKER = as.numeric(input$smoker))
    if (input$bmi > 0) p$BASE_BMI <- input$bmi
    if (input$sev > 0) p$SEV <- input$sev
    if (nzchar(input$age)) p$ADOLESCENT <- as.numeric(input$age)
    p
  })
  sim <- reactive({
    s <- AN_SCENARIOS[[input$scen]]
    hz <- if (isTRUE(input$days > 0)) input$days else s$end
    pp <- modifyList(modifyList(AN_PATIENTS[[s$patient]], s$par), user_par())
    m <- .setp(MOD, pp)
    e <- s$ev(m)
    if (input$olz > 0)  e <- .add(e, ev_olz(input$olz, hz))
    if (input$flx > 0)  e <- .add(e, ev_flx(input$flx, hz))
    if (input$e2)       e <- .add(e, ev_e2(hz))
    if (input$tptd)     e <- .add(e, ev_tptd(hz))
    if (input$ris)      e <- .add(e, ev_ris(m, hz))
    out <- if (is.null(e)) mrgsim(m, end = hz, delta = 0.5) else
      mrgsim(m, events = as.ev(e), end = hz, delta = 0.5)
    as.data.frame(out) %>% distinct(time, .keep_all = TRUE)
  })

  output$profile <- renderTable({
    d <- sim()[1, ]
    data.frame(Quantity = c("BMI (kg/m2)", "% median BMI", "Weight (kg)", "Body fat (%)",
                            "EDE-Q global (model)", "Energy intake (kcal/day)", "Leptin (ng/mL)",
                            "Estradiol (pg/mL)", "IGF-1 (ng/mL)", "Free T3 (pg/mL)", "Cortisol (ug/dL)",
                            "Heart rate (bpm)", "BMD Z-score", "Occult phosphate deficit (0-1)"),
               Presentation = c(d$BMI, d$pmBMI, d$Weight, d$FatPct, d$EDEQ_global, d$EI, d$LEP,
                                d$E2_total, d$IGF1, d$T3, d$CORT, d$HR, d$BMD_Z, d$DEPL))
  }, digits = 2)
  output$p_drive <- renderPlot(line_plot(sim(), c("DRIVE", "COG"),
    c("ED cognition drive", "Consolidated cognitive change"), "0-1"))
  output$p_wt <- renderPlot(line_plot(sim(), c("BMI"), c("BMI"), "kg/m2"))
  output$p_energy <- renderPlot(line_plot(sim(), c("EI", "EB_kcal"),
    c("Energy intake", "Energy balance"), "kcal/day", h = 0))
  output$p_lep <- renderPlot(line_plot(sim(), c("LEP"), c("Leptin"), "ng/mL", h = 1.85))
  output$p_endo <- renderPlot(line_plot(sim(), c("E2_total", "IGF1", "CORT", "T3"),
    c("Estradiol (pg/mL)", "IGF-1 (ng/mL)", "Cortisol (ug/dL)", "Free T3 (pg/mL)"), "level") +
    scale_y_log10())
  output$p_pk <- renderPlot(line_plot(sim(), c("Cp_OLZ", "Cp_FLX", "Cp_NFLX"),
    c("Olanzapine", "Fluoxetine", "Norfluoxetine"), "ng/mL"))
  output$p_pk2 <- renderPlot(line_plot(sim(), c("SERT_occ"), c("SERT occupancy (%)"), "%"))
  output$p_lytes <- renderPlot(line_plot(sim(), c("PHOS", "POT", "MG"),
    c("Phosphate (mg/dL)", "Potassium (mEq/L)", "Magnesium (mg/dL)"), "serum level", h = 3.0))
  output$p_qtc <- renderPlot(line_plot(sim(), c("QTc"), c("QTc"), "ms", h = 460))
  output$p_bone <- renderPlot(line_plot(sim(), c("BMD_Z"), c("Lumbar BMD Z-score"), "Z"))
  output$p_markers <- renderPlot(line_plot(sim(), c("P1NP", "CTX"),
    c("P1NP / norm (formation)", "CTX / norm (resorption)"), "ratio", h = 1))
  output$endpoints <- renderTable({
    d <- sim(); f <- function(v) { i <- which(d[[v]] == 1); if (length(i)) d$time[i[1]] else NA }
    data.frame(Endpoint = c("Days to medical stability (HR >= 45, %mBMI >= 75)",
                            "Days to %mBMI >= 95", "Days to resumption of menses",
                            "Phosphate nadir (mg/dL)", "Final BMI", "Final EDE-Q global",
                            "In full remission at the end (1 = yes)", "BMD Z-score change"),
               Value = c(f("Stable"), { i <- which(d$pmBMI >= 95); if (length(i)) d$time[i[1]] else NA },
                         f("Menses"), min(d$PHOS), tail(d$BMI, 1), tail(d$EDEQ_global, 1),
                         tail(d$Remission, 1), tail(d$BMD_Z, 1) - d$BMD_Z[1]))
  }, digits = 2)
  output$p_hr <- renderPlot(line_plot(sim(), c("HR"), c("Heart rate"), "bpm", h = 45))
  output$p_cmp <- renderPlot({
    shiny::req(length(input$cmp) > 0)  # mrgsolve also exports req()
    dd <- do.call(rbind, lapply(input$cmp, function(k) an_run(MOD, k, par = user_par())))
    ggplot(dd, aes(time, .data[[input$cmpvar]], colour = scenario)) + geom_line(linewidth = 0.9) +
      labs(x = "Days", y = input$cmpvar) + theme_an() + guides(colour = guide_legend(ncol = 1))
  })
  vt <- eventReactive(input$go_vt, {
    vp <- an_vpop(150, "lock", seed = 11)
    r <- sapply(c(FBT = 1, AFT = 0), function(f) {
      o <- an_vp_sim(MOD, vp, par = list(FBT = f, EI_START = 2600),
                     events = ev_sessions(sess_lock()), end = 730, delta = 365)
      c(100 * mean(o$Remission[o$time == 365]), 100 * mean(o$Remission[o$time == 730]))
    })
    va <- an_vpop(150, "attia", seed = 12); sup <- ev_sessions(sess_weekly(8, every = 14))
    sl <- function(e) { o <- an_vp_sim(MOD, va, events = e, end = 112, delta = 112)
      mean(o$BMI[o$time == 112] - o$BMI[o$time == 0]) / (112 / 30.44) }
    data.frame(Trial = c("Lock 2010 FBT remission 12 mo / 24 mo (%)", "Lock 2010 AFT remission 12 mo / 24 mo (%)",
                         "Attia 2019 BMI slope, placebo / olanzapine (per month)"),
               Observed = c("42 / 49", "23 / 23", "0.095 / 0.259"),
               Model = c(sprintf("%.0f / %.0f", r[1, 1], r[2, 1]), sprintf("%.0f / %.0f", r[1, 2], r[2, 2]),
                         sprintf("%.3f / %.3f", sl(sup), sl(.add(sup, ev_olz_attia(112)))))
    )
  })
  output$vt <- renderTable(vt())
}

shinyApp(ui, server)
