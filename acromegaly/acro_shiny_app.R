# =====================================================================
# Acromegaly QSP — Shiny dashboard (v2, 2026-12-09 validation)
#
# The app sources acro_mrgsolve_model.R, so the dashboard and the script
# use one model. Run from this directory:
#     shiny::runApp("acro_shiny_app.R")
# Packages: shiny, mrgsolve, dplyr, ggplot2, tidyr
# =====================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(mrgsolve)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

.app_dir <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) ".")
.model_file <- file.path(.app_dir, "acro_mrgsolve_model.R")
if (!file.exists(.model_file)) .model_file <- "acro_mrgsolve_model.R"
ACRO_NO_RUN <- TRUE
source(.model_file, local = TRUE)

.cal_file <- file.path(dirname(.model_file), "acro_calibration.csv")

theme_acro <- theme_bw(base_size = 13) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold"))

ssa_choices <- c("None" = "none", "Octreotide LAR" = "oct",
                 "Lanreotide Autogel" = "lan", "Pasireotide LAR" = "pas")
ssa_doses <- list(oct = c(10, 20, 30, 40), lan = c(60, 90, 120),
                  pas = c(20, 40, 60))

# ---------------------------------------------------------------------
ui <- fluidPage(
  titlePanel("Acromegaly QSP model (v2) — GH / IGF-1 / adenoma / glucose"),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Patient"),
      sliderInput("age", "Age (y)", 20, 80, 45),
      sliderInput("ghb", "Untreated mean GH (ng/mL)", 1, 60, 8, step = 0.5),
      sliderInput("tum0", "Adenoma volume (cm³)", 0.05, 6, 1.5, step = 0.05),
      selectInput("pheno", "Adenoma phenotype",
                  c("Densely granulated (SSTR2-rich)" = "dense",
                    "Intermediate" = "mid",
                    "Sparsely granulated (SSTR5 > SSTR2)" = "sparse",
                    "Custom" = "custom"), "mid"),
      conditionalPanel("input.pheno == 'custom'",
        sliderInput("s2", "SSTR2 max response S2", 0, 1, 0.8, 0.05),
        sliderInput("s5", "SSTR5 max response S5", 0, 1, 0.35, 0.05),
        sliderInput("sd2", "D2 max response SD2", 0, 1, 0.5, 0.05)),
      sliderInput("gb", "Glucose with normal GH (mg/dL)", 75, 120, 90),
      hr(), h4("Treatment"),
      selectInput("surg", "Transsphenoidal surgery at t = 0",
                  c("None" = "none", "Complete resection" = "cure",
                    "Residual tumour" = "resid")),
      conditionalPanel("input.surg == 'resid'",
        sliderInput("resid", "Residual fraction", 0.02, 0.8, 0.3, 0.02)),
      selectInput("ssa", "Somatostatin analogue (q28d)", ssa_choices, "oct"),
      uiOutput("ssa_dose_ui"),
      sliderInput("peg", "Pegvisomant (mg/day)", 0, 40, 0, 5),
      sliderInput("cab", "Cabergoline (mg/week, 2 doses)", 0, 3.5, 0, 0.5),
      checkboxInput("rt", "Pituitary radiotherapy", FALSE),
      conditionalPanel("input.rt", sliderInput("rtt", "Radiotherapy start (month)", 0, 24, 3)),
      sliderInput("years", "Simulation length (years)", 1, 10, 2)
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("Patient profile",
          br(), tableOutput("profile"),
          plotOutput("gh_igf_curve", height = 360),
          helpText("Steady-state IGF-1 vs mean GH (no drug). The dashed line is the ULN; the point is this patient.")),
        tabPanel("PK",
          plotOutput("pk_plot", height = 330),
          plotOutput("occ_plot", height = 300)),
        tabPanel("PD: GH & IGF-1",
          plotOutput("pd_plot", height = 520),
          tableOutput("pd_tab")),
        tabPanel("Clinical endpoints",
          plotOutput("clin_plot", height = 560)),
        tabPanel("Scenario comparison",
          sliderInput("cmp_month", "Read-out month", 1, 24, 12),
          plotOutput("cmp_plot", height = 420),
          tableOutput("cmp_tab")),
        tabPanel("Biomarkers & safety",
          plotOutput("bio_plot", height = 560)),
        tabPanel("Virtual population",
          fluidRow(column(4, numericInput("vp_n", "Patients", 200, 50, 600, 50)),
                   column(4, numericInput("vp_gh", "Median untreated GH (ng/mL)", 9, 1, 40)),
                   column(4, numericInput("vp_seed", "Seed", 2026))),
          actionButton("vp_run", "Run population with the current treatment"),
          br(), br(), plotOutput("vp_plot", height = 360), tableOutput("vp_tab")),
        tabPanel("Trial validation",
          br(), p("Model vs published trials (virtual population, n = 500).",
                  "The stored table is written each time acro_mrgsolve_model.R is run;",
                  "recomputing takes about one minute."),
          actionButton("val_run", "Recompute now"), br(), br(),
          tableOutput("val_tab")),
        tabPanel("About",
          br(), htmlOutput("about"))
      )
    )
  )
)

# ---------------------------------------------------------------------
server <- function(input, output, session) {

  output$ssa_dose_ui <- renderUI({
    if (input$ssa == "none") return(NULL)
    d <- ssa_doses[[input$ssa]]
    selectInput("ssa_dose", "SSA dose (mg)", d, selected = d[length(d) - (input$ssa != "lan")])
  })

  pheno <- reactive({
    switch(input$pheno,
      dense  = list(S2 = 0.90, S5 = 0.30, SD2 = 0.5),
      mid    = list(S2 = 0.80, S5 = 0.35, SD2 = 0.5),
      sparse = list(S2 = 0.40, S5 = 0.65, SD2 = 0.5),
      custom = list(S2 = input$s2, S5 = input$s5, SD2 = input$sd2))
  })

  pars <- reactive({
    c(list(AGE = input$age, GHB = input$ghb, TUM0 = input$tum0, GB = input$gb,
           RTT = if (isTRUE(input$rt)) input$rtt * H_MO else -1), pheno())
  })

  end_h <- reactive(input$years * H_Y)

  events <- reactive({
    end <- end_h()
    l <- list()
    if (input$surg == "cure")  l <- c(l, list(acro_surgery(0.01 * input$tum0)))
    if (input$surg == "resid") l <- c(l, list(acro_surgery(input$resid * input$tum0)))
    if (input$ssa != "none" && !is.null(input$ssa_dose))
      l <- c(l, list(acro_dose(input$ssa, as.numeric(input$ssa_dose), end = end)))
    if (input$peg > 0) l <- c(l, list(acro_dose("peg", input$peg, end = end)))
    if (input$cab > 0) l <- c(l, list(acro_dose("cab", input$cab / 2, end = end)))
    do.call(acro_ev, l)
  })

  sim <- reactive({
    acro_sim(events(), param = pars(), end = end_h(), delta = 12) %>%
      mutate(month = time / H_MO)
  })

  # ---- profile ----
  output$profile <- renderTable({
    b <- sim()[1, ]
    data.frame(
      Quantity = c("Mean GH (ng/mL)", "IGF-1 (ng/mL)", "IGF-1 ULN for age (ng/mL)",
                   "IGF-1 (x ULN)", "IGFBP-3 (mg/L)", "Fasting glucose (mg/dL)",
                   "HbA1c (%)", "LV mass index (g/m²)", "Adenoma volume (cm³)",
                   "SMR read-out (Holdaway 2008)"),
      Untreated = c(sprintf("%.1f", b$GH), sprintf("%.0f", b$IGF1), sprintf("%.0f", b$ULN),
                    sprintf("%.2f", b$IGF1_ULN), sprintf("%.1f", b$IGFBP3),
                    sprintf("%.0f", b$FPG), sprintf("%.2f", b$HBA1C), sprintf("%.0f", b$LVMI),
                    sprintf("%.2f", b$TVOL), sprintf("%.2f", b$SMR)))
  })

  output$gh_igf_curve <- renderPlot({
    p <- as.list(param(acro_mod))
    gh <- exp(seq(log(0.2), log(60), length.out = 120))
    d <- data.frame(GHB = gh)
    y <- acro_igf_base(d, p)
    b <- sim()[1, ]
    ggplot(data.frame(gh, y), aes(gh, y)) + geom_line(linewidth = 1, colour = "#2c7fb8") +
      geom_hline(yintercept = 1, linetype = 2) +
      geom_point(data = data.frame(gh = b$GH, y = b$IGF1_ULN), size = 4, colour = "#d95f02") +
      scale_x_log10() + labs(x = "Mean GH (ng/mL, log)", y = "IGF-1 (x ULN)") + theme_acro
  })

  # ---- PK ----
  output$pk_plot <- renderPlot({
    s <- sim() %>% select(month, `SSA octreotide (ng/mL)` = C_OCT,
                          `SSA lanreotide (ng/mL)` = C_LAN, `SSA pasireotide (ng/mL)` = C_PAS,
                          `Pegvisomant (ug/mL)` = C_PEG, `Cabergoline (pg/mL)` = C_CAB) %>%
      pivot_longer(-month) %>% group_by(name) %>% filter(max(value) > 0) %>% ungroup()
    if (!nrow(s)) return(ggplot() + annotate("text", 0, 0, label = "No drug selected") + theme_void())
    ggplot(s, aes(month, value)) + geom_line(colour = "#1b9e77") +
      facet_wrap(~name, scales = "free_y") + labs(x = "Month", y = NULL,
      title = "Plasma concentrations") + theme_acro
  })
  output$occ_plot <- renderPlot({
    s <- sim() %>% select(month, `SSTR2 occupancy` = OCC2, `SSTR5 occupancy` = OCC5,
                          `GH secretion inhibition (SSA)` = E_SSA, `D2 inhibition` = E_CAB,
                          `GHR signal (GH vs pegvisomant)` = GHR_SIG) %>% pivot_longer(-month)
    ggplot(s, aes(month, value, colour = name)) + geom_line(linewidth = 0.9) +
      labs(x = "Month", y = "Fraction", colour = NULL, title = "Receptor occupancy and effect") +
      ylim(0, 1) + theme_acro
  })

  # ---- PD ----
  output$pd_plot <- renderPlot({
    s <- sim() %>% select(month, `Mean GH (ng/mL)` = GH, `IGF-1 (x ULN)` = IGF1_ULN) %>%
      pivot_longer(-month)
    ref <- data.frame(name = c("Mean GH (ng/mL)", "Mean GH (ng/mL)", "IGF-1 (x ULN)"),
                      y = c(2.5, 1, 1))
    ggplot(s, aes(month, value)) + geom_line(linewidth = 1, colour = "#7570b3") +
      geom_hline(data = ref, aes(yintercept = y), linetype = 2, colour = "grey40") +
      facet_wrap(~name, ncol = 1, scales = "free_y") + expand_limits(y = 0) +
      labs(x = "Month", y = NULL, title = "GH and IGF-1 (dashed: GH 2.5 and 1.0 ng/mL; IGF-1 ULN)") +
      theme_acro
  })
  output$pd_tab <- renderTable({
    s <- sim(); ms <- unique(c(0, 3, 6, 12, 24, 60, 120)); ms <- ms[ms <= max(s$month)]
    s %>% filter(sapply(month, function(m) any(abs(m - ms) < 1e-6) )) %>%
      transmute(Month = round(month), `GH (ng/mL)` = round(GH, 2), `IGF-1 x ULN` = round(IGF1_ULN, 2),
                `GH < 2.5` = ifelse(GH_C == 1, "yes", "no"), `GH < 1` = ifelse(GH_C1 == 1, "yes", "no"),
                `IGF-1 normal` = ifelse(IGF_N == 1, "yes", "no"))
  })

  # ---- clinical ----
  output$clin_plot <- renderPlot({
    s <- sim() %>% select(month, `Adenoma volume (cm³)` = TVOL, `LV mass index (g/m²)` = LVMI,
                          `Fasting glucose (mg/dL)` = FPG, `HbA1c (%)` = HBA1C,
                          `SMR read-out` = SMR, `Cumulative IGF-1 excess (ULN-years)` = IGFEXP) %>%
      pivot_longer(-month)
    ggplot(s, aes(month, value)) + geom_line(linewidth = 1, colour = "#d95f02") +
      facet_wrap(~name, scales = "free_y", ncol = 2) +
      labs(x = "Month", y = NULL) + theme_acro
  })

  # ---- scenarios ----
  scen <- reactive({
    acro_scenarios(end = 2 * H_Y, delta = 24, param = pars()) %>% mutate(month = time / H_MO)
  })
  output$cmp_plot <- renderPlot({
    ggplot(scen(), aes(month, IGF1_ULN, colour = scenario)) + geom_line(linewidth = 0.8) +
      geom_hline(yintercept = 1, linetype = 2) +
      labs(x = "Month", y = "IGF-1 (x ULN)", colour = NULL,
           title = "Standard scenarios for this patient") + theme_acro +
      guides(colour = guide_legend(ncol = 3))
  })
  output$cmp_tab <- renderTable({
    m <- input$cmp_month
    scen() %>% group_by(scenario) %>% filter(abs(month - m) == min(abs(month - m))) %>% slice(1) %>%
      ungroup() %>% transmute(Scenario = scenario, `GH` = round(GH, 2), `IGF-1 xULN` = round(IGF1_ULN, 2),
        `Controlled` = ifelse(CONTROL == 1, "yes", "no"), `Tumour (cm³)` = round(TVOL, 2),
        `FPG` = round(FPG), `HbA1c` = round(HBA1C, 2), `LVMI` = round(LVMI))
  })

  # ---- biomarkers ----
  output$bio_plot <- renderPlot({
    s <- sim() %>% select(month, `IGFBP-3 (mg/L)` = IGFBP3, `Insulin secretion (rel.)` = BETAC,
                          `Insulin sensitivity (rel.)` = SI, `Portal insulin (rel.)` = INSREL,
                          `Hepatic GHR-STAT5 signal` = SIG, `Diabetes-range glucose (0/1)` = DM) %>%
      pivot_longer(-month)
    ggplot(s, aes(month, value)) + geom_line(linewidth = 1, colour = "#e7298a") +
      facet_wrap(~name, scales = "free_y", ncol = 2) + labs(x = "Month", y = NULL) + theme_acro
  })

  # ---- virtual population ----
  vp_res <- eventReactive(input$vp_run, {
    vp <- acro_vpop(input$vp_n, input$vp_seed, gh_med = input$vp_gh)
    vp$GB <- input$gb
    o <- acro_sim(events(), idata = vp, end = end_h(), delta = 24 * 7,
                  param = list(RTT = if (isTRUE(input$rt)) input$rtt * H_MO else -1))
    o %>% mutate(month = time / H_MO)
  })
  output$vp_plot <- renderPlot({
    o <- vp_res()
    s <- o %>% group_by(month) %>% summarise(`GH < 2.5` = mean(GH_C), `IGF-1 normal` = mean(IGF_N),
                                             `Both (control)` = mean(CONTROL), `Diabetes range` = mean(DM)) %>%
      pivot_longer(-month)
    ggplot(s, aes(month, 100 * value, colour = name)) + geom_line(linewidth = 1) +
      labs(x = "Month", y = "% of patients", colour = NULL, title = "Population response") + theme_acro
  })
  output$vp_tab <- renderTable({
    o <- vp_res(); a <- acro_at(o, max(o$time))
    data.frame(Endpoint = c("GH < 2.5 ng/mL", "GH < 1 ng/mL", "IGF-1 normal", "GH < 2.5 and IGF-1 normal",
                            "Tumour shrinkage >= 20 %", "Diabetes-range glucose"),
               `Percent` = round(100 * c(mean(a$GH_C), mean(a$GH_C1), mean(a$IGF_N), mean(a$CONTROL),
                                         mean(a$TVOL_PCT <= -20), mean(a$DM)), 1), check.names = FALSE)
  })

  # ---- validation ----
  val <- reactiveVal(if (file.exists(.cal_file)) read.csv(.cal_file) else NULL)
  observeEvent(input$val_run, {
    withProgress(message = "Running trial simulations", value = 0.3, val(acro_validate()))
  })
  output$val_tab <- renderTable({
    v <- val(); if (is.null(v)) return(data.frame(Message = "Run the model file or press Recompute."))
    v %>% transmute(Study = study, Endpoint = endpoint, Observed = observed, Model = model, Note = note)
  })

  output$about <- renderUI(HTML(paste0(
    "<p><b>Model.</b> 24 ODEs in hours: PK of octreotide LAR, lanreotide Autogel, pasireotide LAR, ",
    "pegvisomant and cabergoline; adenoma cell mass, doomed (irradiated) cells and cell volume; ",
    "GH; hepatic GHR-STAT5 signal; IGF-1; IGFBP-3; insulin sensitivity; fasting glucose; HbA1c; ",
    "LV mass index; cumulative IGF-1 excess.</p>",
    "<p><b>Key assumptions.</b> GH is the 24-h mean (pulses not modelled). SSA effect = SSTR2/SSTR5 ",
    "occupancy x tumour-specific maximal responses (S2, S5). Portal insulin scales hepatic GH ",
    "sensitivity, which gives pasireotide its IGF-1 advantage at equal GH. Pegvisomant competes with GH ",
    "at GHR; IGF-1 feeds back on adenoma GH secretion. Read-outs use modern-assay thresholds ",
    "(GH < 2.5 or < 1 ng/mL; IGF-1 below the age-specific ULN).</p>",
    "<p><b>Known misses</b> (see acro_validation_report.md): PAOLA control on pasireotide is about half ",
    "of observed; mean octreotide tumour shrinkage is lower than in the LAR meta-analysis; IGF-1 ",
    "normalisation on pegvisomant 10-20 mg is 9-13 points low.</p>",
    "<p>Educational research model; not for clinical decisions.</p>")))
}

shinyApp(ui, server)
