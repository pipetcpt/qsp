## =============================================================================
## Congenital Adrenal Hyperplasia (21-hydroxylase deficiency)
## Interactive QSP dashboard  --  VERSION 2 (2026-12-16 rebuild)
## =============================================================================
##
## Run with:   shiny::runApp("cah_shiny_app.R")
##
## This app does NOT carry its own copy of the model. v1 embedded a second,
## *different* model inside the app (fewer compartments, different parameter
## names), so the dashboard and the published model could not agree and neither
## could be trusted. The app now sources `cah_mrgsolve_model.R` with
## `options(cah.model.only = TRUE)`, which builds the model and the dosing
## helpers without running the scenario report. Whatever the model says, the
## app says.
## =============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(DT)
})

# ---- load the one and only model -------------------------------------------
.app_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) ".")
.model_file <- file.path(.app_dir, "cah_mrgsolve_model.R")
if (!file.exists(.model_file)) .model_file <- "cah_mrgsolve_model.R"
options(cah.model.only = TRUE)
source(.model_file, local = FALSE)

GENO <- CAH_GENOTYPE

PALETTE <- c(
  "Current regimen"  = "#1F6FB4",
  "Comparator"       = "#D1495B",
  "Untreated"        = "#8A8A8A",
  "Normal physiology" = "#2E8B57"
)

TARGETS <- data.frame(
  marker = c("17-OHP (nmol/L)", "Androstenedione (nmol/L)", "ACTH (pg/mL)",
             "PRA (x normal)", "Serum Na (mmol/L)", "Serum K (mmol/L)"),
  column = c("OHP17", "A4", "ACTH_pgmL", "RENIN", "serum_Na", "serum_K"),
  low    = c(NA, NA, NA, 0.5, 135, 3.5),
  high   = c(36, 20, 100, 2.0, 145, 5.2),
  note   = c("under-suppression is accepted; normal 17-OHP means over-treatment",
             "about 2x the upper limit of normal is the usual therapeutic target",
             "complete ACTH suppression indicates glucocorticoid excess",
             "upper half of the normal range is the mineralocorticoid target",
             "hyponatraemia signals mineralocorticoid deficiency",
             "hyperkalaemia signals mineralocorticoid deficiency"),
  stringsAsFactors = FALSE
)

theme_cah <- function() {
  theme_bw(base_size = 12) +
    theme(panel.grid.minor = element_blank(),
          legend.position = "bottom",
          strip.background = element_rect(fill = "#EEF2F6", colour = NA),
          plot.title = element_text(face = "bold", size = 13))
}

# -----------------------------------------------------------------------------
# UI
# -----------------------------------------------------------------------------
regimen_inputs <- function(ns_prefix, hc = 25, fc = 100, pred = 0, dex = 0,
                           crine = 0, tild = 0) {
  tagList(
    sliderInput(paste0(ns_prefix, "_hc"), "Hydrocortisone (mg/day, TID)",
                0, 80, hc, step = 2.5),
    sliderInput(paste0(ns_prefix, "_fc"), "Fludrocortisone (mcg/day)",
                0, 300, fc, step = 25),
    sliderInput(paste0(ns_prefix, "_pred"), "Prednisolone (mg/day, BID)",
                0, 15, pred, step = 0.5),
    sliderInput(paste0(ns_prefix, "_dex"), "Dexamethasone (mg at night)",
                0, 1, dex, step = 0.05),
    sliderInput(paste0(ns_prefix, "_crine"), "Crinecerfont (mg per dose, BID)",
                0, 200, crine, step = 25),
    sliderInput(paste0(ns_prefix, "_tild"), "Tildacerfont (mg/day, QD)",
                0, 600, tild, step = 50)
  )
}

ui <- navbarPage(
  title = "CAH QSP dashboard  ·  선천성 부신 과형성",
  id = "nav",
  header = tags$style(HTML(
    ".well{background:#F7F9FB;} .nav-tabs>li>a{font-size:13px;}")),

  tabPanel(
    "1 · Patient profile",
    sidebarLayout(
      sidebarPanel(
        width = 4,
        h4("Genotype"),
        selectInput("geno", "CYP21A2 genotype", names(GENO),
                    selected = "Classic salt-wasting"),
        sliderInput("res_adj", "Residual 21-hydroxylase activity (x preset)",
                    0.2, 5, 1, step = 0.1),
        hr(),
        h4("Patient"),
        sliderInput("age", "Age (years)", 1, 60, 25, step = 1),
        numericInput("wt", "Weight (kg); 0 = predict from age", 0, 0, 120),
        sliderInput("stress", "Intercurrent illness (0 = well, 1 = major)",
                    0, 1, 0, step = 0.1),
        hr(),
        h4("Current regimen"),
        regimen_inputs("a"),
        hr(),
        sliderInput("days", "Simulation length (days)", 14, 365, 120, step = 7),
        actionButton("go", "Run simulation", class = "btn-primary")
      ),
      mainPanel(
        width = 8,
        h4("Baseline, untreated, for this genotype"),
        tableOutput("profile_tbl"),
        br(),
        h4("What the genotype parameter does"),
        plotOutput("geno_plot", height = "330px"),
        helpText(paste(
          "A single parameter, the residual 21-hydroxylase activity, moves the",
          "model from normal physiology through non-classic and simple-virilizing",
          "disease to classic salt-wasting disease. Nothing else is changed."))
      )
    )
  ),

  tabPanel(
    "2 · Drug PK",
    fluidRow(
      column(12, h4("Plasma concentrations over the last three simulated days"),
             plotOutput("pk_plot", height = "420px"),
             helpText(paste(
               "Hydrocortisone given three times a day leaves the circulation",
               "almost completely between doses; the glucocorticoid-equivalent",
               "trace shows how much of the day is actually covered."))),
      column(12, h4("Exposure summary"), tableOutput("pk_tbl"))
    )
  ),

  tabPanel(
    "3 · Steroid biomarkers",
    fluidRow(
      column(12, plotOutput("steroid_plot", height = "520px")),
      column(12, helpText(paste(
        "17-OHP and androstenedione accumulate above the enzyme block;",
        "cortisol and aldosterone are produced below it. Androgens come from",
        "the 17-OHP that cannot be 21-hydroxylated.")))
    )
  ),

  tabPanel(
    "4 · Clinical endpoints",
    fluidRow(
      column(12, plotOutput("endpoint_plot", height = "480px")),
      column(12, h4("Target attainment (mean over the final 28 days)"),
             DT::dataTableOutput("target_tbl"))
    )
  ),

  tabPanel(
    "5 · Scenario comparison",
    sidebarLayout(
      sidebarPanel(
        width = 4,
        h4("Comparator regimen"),
        regimen_inputs("b", hc = 15, fc = 100, crine = 100),
        helpText(paste(
          "The default comparator is the CAHtalyst-style regimen: a reduced",
          "glucocorticoid dose with a CRF1 antagonist added.")),
        checkboxInput("show_untreated", "Also show untreated", TRUE),
        checkboxInput("show_normal", "Also show normal physiology", TRUE)
      ),
      mainPanel(
        width = 8,
        plotOutput("compare_plot", height = "480px"),
        h4("Endpoint comparison (final 28 days)"),
        tableOutput("compare_tbl")
      )
    )
  ),

  tabPanel(
    "6 · Biomarker dashboard",
    fluidRow(
      column(12, h4("Androstenedione response surface"),
             helpText(paste(
               "Mean androstenedione after 120 days for every combination of",
               "hydrocortisone dose and crinecerfont dose, at the selected",
               "genotype. This is the glucocorticoid-sparing trade-off."))),
      column(12, plotOutput("heat_plot", height = "470px")),
      column(12, tableOutput("heat_tbl"))
    )
  ),

  tabPanel(
    "7 · Growth and bone",
    sidebarLayout(
      sidebarPanel(
        width = 4,
        sliderInput("g_start_age", "Start age (years)", 2, 10, 4, step = 1),
        sliderInput("g_hc", "Hydrocortisone (mg/day)", 0, 40, 12, step = 1),
        sliderInput("g_fc", "Fludrocortisone (mcg/day)", 0, 200, 50, step = 25),
        sliderInput("g_crine", "Crinecerfont (mg per dose, BID)", 0, 100, 0,
                    step = 25),
        helpText(paste(
          "Height velocity is a function of BONE age, so androgen excess buys",
          "height now and pays for it with early epiphyseal fusion."))
      ),
      mainPanel(
        width = 8,
        plotOutput("growth_plot", height = "470px"),
        tableOutput("growth_tbl")
      )
    )
  ),

  tabPanel(
    "8 · Virtual population",
    fluidRow(
      column(4,
             sliderInput("n_vp", "Number of virtual patients", 20, 300, 100,
                         step = 20),
             numericInput("vp_seed", "Random seed", 20261216),
             actionButton("go_vp", "Simulate population", class = "btn-primary")),
      column(8, helpText(paste(
        "Between-subject variability is applied to residual enzyme activity,",
        "hydrocortisone clearance and adherence. The two arms are the current",
        "regimen (tab 1) and the comparator (tab 5), simulated in the same",
        "subjects.")))
    ),
    fluidRow(
      column(12, plotOutput("vp_plot", height = "420px")),
      column(12, tableOutput("vp_tbl"))
    )
  ),

  tabPanel(
    "About",
    fluidRow(column(
      10,
      h3("Congenital adrenal hyperplasia QSP model, version 2"),
      p(paste(
        "40 ordinary differential equations: a circadian oscillator, the CRH",
        "and ACTH axis with closed cortisol feedback, an adrenal trophic",
        "compartment, separate zona fasciculata/reticularis and zona",
        "glomerulosa steroidogenic chains that share the CYP21A2 block, renin",
        "and sodium balance, bone age, height and bone mineral density, and",
        "pharmacokinetics for hydrocortisone, prednisolone, dexamethasone,",
        "fludrocortisone, crinecerfont and tildacerfont.")),
      p(paste(
        "The model is calibrated against normal adult endocrine reference",
        "ranges, the untreated classic and non-classic phenotypes, the",
        "CAHtalyst crinecerfont phase 3 programme and published adult-height",
        "outcomes. See cah_references.md and cah_validation_report.md.")),
      p(strong("This is a research model. It is not a clinical decision tool."))
    ))
  )
)

# -----------------------------------------------------------------------------
# Server
# -----------------------------------------------------------------------------
server <- function(input, output, session) {

  res_value <- reactive(unname(GENO[[input$geno]]) * input$res_adj)

  pars <- reactive({
    list(CYP21A2_res = res_value(),
         WT = if (is.null(input$wt) || is.na(input$wt) || input$wt <= 0) 0 else input$wt,
         STRESS = input$stress)
  })

  start_state <- reactive({
    base <- as.list(CAH_INIT)
    base$AGE_Y <- input$age
    base$BA_Y <- input$age
    base$HT_CM <- if (input$age >= 18) 170 else 102
    o <- run_cah("ss", pars(), NULL, days = 365, delta = 24, inits = base)
    as.list(tail(o, 1)[, mrgsolve::outvars(cah_mod)$cmt])
  })

  regimen_ev <- function(p, days) {
    combine_ev(
      if (input[[paste0(p, "_hc")]]    > 0) hc_reg(input[[paste0(p, "_hc")]], days) else NULL,
      if (input[[paste0(p, "_fc")]]    > 0) fc_reg(input[[paste0(p, "_fc")]], days) else NULL,
      if (input[[paste0(p, "_pred")]]  > 0) pred_reg(input[[paste0(p, "_pred")]], days) else NULL,
      if (input[[paste0(p, "_dex")]]   > 0) dex_reg(input[[paste0(p, "_dex")]], days) else NULL,
      if (input[[paste0(p, "_crine")]] > 0) crine_reg(input[[paste0(p, "_crine")]], days) else NULL,
      if (input[[paste0(p, "_tild")]]  > 0) tild_reg(input[[paste0(p, "_tild")]], days) else NULL
    )
  }

  sim_a <- eventReactive(input$go, ignoreNULL = FALSE, {
    run_cah("Current regimen", pars(), regimen_ev("a", input$days),
            days = input$days, delta = 0.5, inits = start_state())
  })
  sim_b <- reactive({
    run_cah("Comparator", pars(), regimen_ev("b", input$days),
            days = input$days, delta = 0.5, inits = start_state())
  })
  sim_untreated <- reactive({
    run_cah("Untreated", pars(), NULL, days = input$days, delta = 0.5,
            inits = start_state())
  })
  sim_normal <- reactive({
    run_cah("Normal physiology", list(CYP21A2_res = GENO[["Normal"]]), NULL,
            days = input$days, delta = 0.5, inits = as.list(CAH_INIT))
  })

  # ---- tab 1 ---------------------------------------------------------------
  output$profile_tbl <- renderTable({
    u <- sim_untreated()
    data.frame(
      Quantity = c("Residual 21-hydroxylase activity", "ACTH (pg/mL)",
                   "Cortisol (nmol/L)", "17-OHP (nmol/L)", "17-OHP (ng/dL)",
                   "Androstenedione (nmol/L)", "Testosterone (nmol/L)",
                   "Aldosterone (pmol/L)", "PRA (x normal)",
                   "Serum Na (mmol/L)", "Serum K (mmol/L)",
                   "Adrenal size (x normal)"),
      Value = c(sprintf("%.4f", res_value()),
                sprintf("%.0f", last_mean(u, "ACTH_pgmL")),
                sprintf("%.0f", last_mean(u, "CORTISOL")),
                sprintf("%.1f", last_mean(u, "OHP17")),
                sprintf("%.0f", last_mean(u, "OHP17_ngdL")),
                sprintf("%.1f", last_mean(u, "A4")),
                sprintf("%.2f", last_mean(u, "TESTO")),
                sprintf("%.0f", last_mean(u, "ALDOST")),
                sprintf("%.2f", last_mean(u, "RENIN")),
                sprintf("%.1f", last_mean(u, "serum_Na")),
                sprintf("%.2f", last_mean(u, "serum_K")),
                sprintf("%.2f", last_mean(u, "adrenal_x"))),
      stringsAsFactors = FALSE)
  }, striped = TRUE, width = "100%")

  geno_curve <- reactive({
    rs <- c(0.0005, 0.002, 0.005, 0.015, 0.05, 0.15, 0.3, 0.6, 1.0)
    do.call(rbind, lapply(rs, function(r) {
      o <- run_cah("g", list(CYP21A2_res = r), NULL, days = 300, delta = 24)
      data.frame(res = r,
                 `17-OHP` = last_mean(o, "OHP17"),
                 Cortisol = last_mean(o, "CORTISOL"),
                 Androstenedione = last_mean(o, "A4"),
                 Aldosterone = last_mean(o, "ALDOST"),
                 check.names = FALSE)
    }))
  })

  output$geno_plot <- renderPlot({
    d <- geno_curve() %>%
      pivot_longer(-res, names_to = "Marker", values_to = "Value")
    ggplot(d, aes(res, Value)) +
      geom_line(linewidth = 1, colour = "#1F6FB4") +
      geom_point(size = 1.6, colour = "#1F6FB4") +
      geom_vline(xintercept = res_value(), linetype = "dashed",
                 colour = "#D1495B") +
      facet_wrap(~Marker, scales = "free_y") +
      scale_x_log10() +
      labs(x = "Residual 21-hydroxylase activity (fraction of normal, log)",
           y = NULL, title = "One parameter spans the whole phenotype") +
      theme_cah()
  })

  # ---- tab 2 ---------------------------------------------------------------
  last3 <- function(d) d[d$day >= max(d$day) - 3, ]

  output$pk_plot <- renderPlot({
    d <- last3(sim_a())
    pk <- d %>%
      select(day, Hydrocortisone = HC_mgL, Prednisolone = PRED_mgL,
             Dexamethasone = DEX_mgL, Fludrocortisone = FC_mgL,
             Crinecerfont = CRINE_mgL, Tildacerfont = TILD_mgL) %>%
      pivot_longer(-day, names_to = "Drug", values_to = "mgL") %>%
      group_by(Drug) %>% filter(max(mgL) > 0) %>% ungroup()
    gc <- d %>% select(day, `GC equivalent (nmol/L)` = GC_eq_nM,
                       `24 h average` = GC_avg_nM) %>%
      pivot_longer(-day, names_to = "Trace", values_to = "nM")
    p1 <- ggplot(pk, aes(day, mgL, colour = Drug)) +
      geom_line(linewidth = 0.8) +
      labs(x = "Day", y = "Plasma concentration (mg/L)",
           title = "Drug concentrations") + theme_cah()
    p2 <- ggplot(gc, aes(day, nM, colour = Trace)) +
      geom_line(linewidth = 0.8) +
      geom_hline(yintercept = 250, linetype = "dashed", colour = "grey40") +
      labs(x = "Day", y = "nmol/L cortisol-equivalent",
           title = "Glucocorticoid exposure (dashed = physiologic daily mean)") +
      theme_cah()
    gridExtra_arrange(p1, p2)
  })

  output$pk_tbl <- renderTable({
    d <- last3(sim_a())
    data.frame(
      Quantity = c("GC-equivalent daily mean (nmol/L)",
                   "GC-equivalent peak (nmol/L)",
                   "Hours per day above 100 nmol/L",
                   "CRF1 receptor blockade (%)",
                   "Fludrocortisone effect-site (mg/L)"),
      Value = c(sprintf("%.0f", mean(d$GC_eq_nM)),
                sprintf("%.0f", max(d$GC_eq_nM)),
                sprintf("%.1f", 24 * mean(d$GC_eq_nM > 100)),
                sprintf("%.1f", mean(d$CRF1_block)),
                sprintf("%.5f", mean(d$FC_eff_mgL))),
      stringsAsFactors = FALSE)
  }, striped = TRUE)

  # ---- tab 3 ---------------------------------------------------------------
  output$steroid_plot <- renderPlot({
    d <- sim_a() %>%
      select(day, `17-OHP (nmol/L)` = OHP17,
             `Androstenedione (nmol/L)` = A4,
             `Testosterone (nmol/L)` = TESTO,
             `Cortisol (nmol/L)` = CORTISOL,
             `ACTH (pg/mL)` = ACTH_pgmL,
             `Aldosterone (pmol/L)` = ALDOST,
             `Progesterone (nmol/L)` = PROG,
             `DOC (nmol/L)` = DOC_plasma,
             `DHEA (nmol/L)` = DHEA) %>%
      pivot_longer(-day, names_to = "Marker", values_to = "Value")
    ggplot(d, aes(day, Value)) +
      geom_line(colour = "#1F6FB4", linewidth = 0.7) +
      facet_wrap(~Marker, scales = "free_y") +
      labs(x = "Day", y = NULL, title = "Steroid trajectories on the current regimen") +
      theme_cah()
  })

  # ---- tab 4 ---------------------------------------------------------------
  output$endpoint_plot <- renderPlot({
    d <- sim_a() %>%
      select(day, `Serum sodium (mmol/L)` = serum_Na,
             `Serum potassium (mmol/L)` = serum_K,
             `Plasma renin activity (x normal)` = RENIN,
             `Adrenal size (x normal)` = adrenal_x,
             `GC excess index` = gc_excess,
             `GC deficit index` = gc_deficit) %>%
      pivot_longer(-day, names_to = "Endpoint", values_to = "Value")
    ggplot(d, aes(day, Value)) +
      geom_line(colour = "#D1495B", linewidth = 0.7) +
      facet_wrap(~Endpoint, scales = "free_y") +
      labs(x = "Day", y = NULL, title = "Clinical endpoints") + theme_cah()
  })

  output$target_tbl <- DT::renderDataTable({
    d <- sim_a()
    vals <- sapply(TARGETS$column, function(cc) last_mean(d, cc))
    ok <- mapply(function(v, lo, hi) {
      (is.na(lo) || v >= lo) && (is.na(hi) || v <= hi)
    }, vals, TARGETS$low, TARGETS$high)
    DT::datatable(
      data.frame(Marker = TARGETS$marker,
                 Value = round(vals, 2),
                 Target = ifelse(is.na(TARGETS$low),
                                 paste("<=", TARGETS$high),
                                 paste(TARGETS$low, "-", TARGETS$high)),
                 Status = ifelse(ok, "in target", "outside target"),
                 Comment = TARGETS$note,
                 stringsAsFactors = FALSE),
      rownames = FALSE, options = list(dom = "t", pageLength = 10))
  })

  # ---- tab 5 ---------------------------------------------------------------
  compare_set <- reactive({
    out <- list(sim_a(), sim_b())
    if (isTRUE(input$show_untreated)) out <- c(out, list(sim_untreated()))
    if (isTRUE(input$show_normal))    out <- c(out, list(sim_normal()))
    bind_rows(out)
  })

  output$compare_plot <- renderPlot({
    d <- compare_set() %>%
      select(day, scenario, `17-OHP (nmol/L)` = OHP17,
             `Androstenedione (nmol/L)` = A4, `ACTH (pg/mL)` = ACTH_pgmL,
             `Cortisol (nmol/L)` = CORTISOL, `PRA (x normal)` = RENIN,
             `Serum Na (mmol/L)` = serum_Na) %>%
      pivot_longer(-c(day, scenario), names_to = "Marker", values_to = "Value")
    ggplot(d, aes(day, Value, colour = scenario)) +
      geom_line(linewidth = 0.7) +
      scale_colour_manual(values = PALETTE) +
      facet_wrap(~Marker, scales = "free_y") +
      labs(x = "Day", y = NULL, colour = NULL,
           title = "Regimen comparison in the same patient") +
      theme_cah()
  })

  output$compare_tbl <- renderTable({
    d <- compare_set()
    d %>% group_by(scenario) %>%
      summarise(
        `17-OHP (nmol/L)` = round(mean(OHP17[day >= max(day) - 28]), 1),
        `A4 (nmol/L)` = round(mean(A4[day >= max(day) - 28]), 1),
        `ACTH (pg/mL)` = round(mean(ACTH_pgmL[day >= max(day) - 28]), 0),
        `GC daily mean (nmol/L)` = round(mean(GC_avg_nM[day >= max(day) - 28]), 0),
        `PRA (x normal)` = round(mean(RENIN[day >= max(day) - 28]), 2),
        `Serum Na` = round(mean(serum_Na[day >= max(day) - 28]), 1),
        .groups = "drop") %>%
      as.data.frame()
  }, striped = TRUE, width = "100%")

  # ---- tab 6 ---------------------------------------------------------------
  heat_data <- reactive({
    hc_grid <- c(0, 10, 15, 20, 25, 30, 40)
    cr_grid <- c(0, 25, 50, 100, 200)
    grid <- expand.grid(hc = hc_grid, crine = cr_grid)
    grid$A4 <- mapply(function(h, cr) {
      o <- run_cah("h", pars(),
                   combine_ev(if (h > 0) hc_reg(h, 120) else NULL,
                              fc_reg(100, 120),
                              if (cr > 0) crine_reg(cr, 120) else NULL),
                   days = 120, delta = 12, inits = start_state())
      last_mean(o, "A4", 28)
    }, grid$hc, grid$crine)
    grid
  })

  output$heat_plot <- renderPlot({
    g <- heat_data()
    ggplot(g, aes(factor(hc), factor(crine), fill = A4)) +
      geom_tile(colour = "white", linewidth = 0.6) +
      geom_text(aes(label = sprintf("%.0f", A4)), size = 3.4, colour = "white") +
      scale_fill_viridis_c(option = "magma", direction = -1, name = "A4 (nmol/L)") +
      labs(x = "Hydrocortisone (mg/day)", y = "Crinecerfont (mg per dose, BID)",
           title = "Mean androstenedione after 120 days") +
      theme_cah()
  })

  output$heat_tbl <- renderTable({
    g <- heat_data()
    ok <- g[g$A4 < 20, ]
    if (!nrow(ok)) return(data.frame(Note = "No combination reaches A4 < 20 nmol/L"))
    best <- ok[which.min(ok$hc), ]
    data.frame(
      Quantity = c("Lowest hydrocortisone dose reaching A4 < 20 nmol/L",
                   "Crinecerfont dose required there",
                   "Androstenedione achieved (nmol/L)",
                   "Hydrocortisone needed without crinecerfont"),
      Value = c(sprintf("%.0f mg/day", best$hc),
                sprintf("%.0f mg BID", best$crine),
                sprintf("%.1f", best$A4),
                {
                  no_cr <- g[g$crine == 0 & g$A4 < 20, ]
                  if (nrow(no_cr)) sprintf("%.0f mg/day", min(no_cr$hc)) else
                    "not reached at any dose tested"
                }),
      stringsAsFactors = FALSE)
  }, striped = TRUE)

  # ---- tab 7 ---------------------------------------------------------------
  growth_sims <- reactive({
    gd <- 16 * 365
    init0 <- modifyList(as.list(CAH_INIT),
                        list(AGE_Y = input$g_start_age, BA_Y = input$g_start_age,
                             HT_CM = 85 + 6.5 * input$g_start_age))
    sw0 <- run_cah("x", pars(), NULL, days = 365, delta = 24, inits = init0)
    pedi <- as.list(tail(sw0, 1)[, mrgsolve::outvars(cah_mod)$cmt])
    pedi$AGE_Y <- input$g_start_age
    pedi$BA_Y <- input$g_start_age
    pedi$HT_CM <- 85 + 6.5 * input$g_start_age
    sel <- run_cah("Selected regimen", pars(),
                   combine_ev(if (input$g_hc > 0) hc_reg(input$g_hc, gd) else NULL,
                              if (input$g_fc > 0) fc_reg(input$g_fc, gd) else NULL,
                              if (input$g_crine > 0) crine_reg(input$g_crine, gd) else NULL),
                   days = gd, delta = 24, inits = pedi)
    untr <- run_cah("Untreated", pars(), NULL, days = gd, delta = 24, inits = pedi)
    norm <- run_cah("Normal physiology", list(CYP21A2_res = GENO[["Normal"]]),
                    NULL, days = gd, delta = 24, inits = init0)
    bind_rows(sel, untr, norm)
  })

  output$growth_plot <- renderPlot({
    d <- growth_sims() %>%
      select(AGE_Y, scenario, `Height (cm)` = HT_CM, `Bone age (yr)` = BA_Y,
             `Androstenedione (nmol/L)` = A4, `BMD (x normal)` = BMD) %>%
      pivot_longer(-c(AGE_Y, scenario), names_to = "Outcome", values_to = "Value")
    ggplot(d, aes(AGE_Y, Value, colour = scenario)) +
      geom_line(linewidth = 0.8) +
      scale_colour_manual(values = c("Selected regimen" = "#1F6FB4",
                                     "Untreated" = "#8A8A8A",
                                     "Normal physiology" = "#2E8B57")) +
      facet_wrap(~Outcome, scales = "free_y") +
      labs(x = "Chronological age (years)", y = NULL, colour = NULL,
           title = "Growth, skeletal maturation and bone density") +
      theme_cah()
  })

  output$growth_tbl <- renderTable({
    growth_sims() %>% group_by(scenario) %>%
      summarise(`Adult height (cm)` = round(last(HT_CM), 1),
                `Adult height SDS` = round(last(HT_SDS_ad), 2),
                `Age at fusion (yr)` = round(AGE_Y[which(growing_f < 0.5)[1]], 1),
                `Bone age advance (yr)` = round(max(BA_adv), 2),
                `Final BMD` = round(last(BMD), 3),
                .groups = "drop") %>% as.data.frame()
  }, striped = TRUE, width = "100%")

  # ---- tab 8 ---------------------------------------------------------------
  vp <- eventReactive(input$go_vp, ignoreNULL = FALSE, {
    n <- input$n_vp
    sd <- input$vp_seed
    set.seed(sd)
    a <- run_cah("Current regimen", pars(), regimen_ev("a", 120), days = 120,
                 delta = 12, inits = start_state(), nid = n, seed = sd)
    set.seed(sd)
    b <- run_cah("Comparator", pars(), regimen_ev("b", 120), days = 120,
                 delta = 12, inits = start_state(), nid = n, seed = sd)
    bind_rows(a, b) %>% filter(day >= 92) %>%
      group_by(scenario, ID) %>%
      summarise(A4 = mean(A4), OHP17 = mean(OHP17), ACTH = mean(ACTH_pgmL),
                GC = mean(GC_avg_nM), .groups = "drop")
  })

  output$vp_plot <- renderPlot({
    d <- vp()
    ggplot(d, aes(A4, fill = scenario)) +
      geom_histogram(bins = 30, alpha = 0.6, position = "identity") +
      geom_vline(xintercept = 20, linetype = "dashed", colour = "grey30") +
      scale_fill_manual(values = PALETTE) +
      labs(x = "Mean androstenedione over the final 28 days (nmol/L)",
           y = "Virtual patients", fill = NULL,
           title = "Dashed line: about twice the upper limit of normal") +
      theme_cah()
  })

  output$vp_tbl <- renderTable({
    vp() %>% group_by(scenario) %>%
      summarise(n = n(),
                `A4 median` = round(median(A4), 1),
                `A4 IQR low` = round(quantile(A4, 0.25), 1),
                `A4 IQR high` = round(quantile(A4, 0.75), 1),
                `% with A4 < 20 nmol/L` = round(100 * mean(A4 < 20), 0),
                `GC daily mean (nmol/L)` = round(median(GC), 0),
                .groups = "drop") %>% as.data.frame()
  }, striped = TRUE, width = "100%")
}

# small helper so the app does not depend on gridExtra
gridExtra_arrange <- function(p1, p2) {
  if (requireNamespace("patchwork", quietly = TRUE)) {
    return(patchwork::wrap_plots(p1, p2, ncol = 1))
  }
  if (requireNamespace("gridExtra", quietly = TRUE)) {
    return(gridExtra::grid.arrange(p1, p2, ncol = 1))
  }
  print(p1)
}

shinyApp(ui, server)
