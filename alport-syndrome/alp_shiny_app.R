## ============================================================================
## Alport syndrome QSP explorer (Shiny) — v2.0, 2026-12-11
## Sources alp_mrgsolve_model.R so the app always runs the validated model.
## Requires: shiny, mrgsolve, dplyr, ggplot2
## Run: shiny::runApp("alp_shiny_app.R")  (from the alport-syndrome directory)
## ============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
})

app_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) getwd())
if (!file.exists(file.path(app_dir, "alp_mrgsolve_model.R"))) app_dir <- getwd()
source(file.path(app_dir, "alp_mrgsolve_model.R"))
MOD <- alp_mod()

GENO_CHOICES <- setNames(ALP_GENOTYPES$key, ALP_GENOTYPES$label)
DRUG_LABELS <- c(ramipril = "Ramipril (ACEi)", losartan = "Losartan (ARB)",
                 sparsentan = "Sparsentan (DEARA)", dapagliflozin = "Dapagliflozin (SGLT2i)",
                 finerenone = "Finerenone (nsMRA)", bardoxolone = "Bardoxolone methyl (Nrf2)",
                 lademirsen = "Lademirsen (anti-miR-21)")
PK_COL <- c(ramipril = "C_RAMIPRILAT", losartan = "C_E3174", sparsentan = "C_SPARSENTAN",
            dapagliflozin = "C_DAPA", finerenone = "C_FIN", bardoxolone = "C_BARD",
            lademirsen = "LAD_K")
PK_UNIT <- c(ramipril = "ramiprilat (ng/mL)", losartan = "E-3174 (ng/mL)",
             sparsentan = "sparsentan (ng/mL)", dapagliflozin = "dapagliflozin (ng/mL)",
             finerenone = "finerenone (ng/mL)", bardoxolone = "bardoxolone (ng/mL)",
             lademirsen = "lademirsen in kidney (mg)")
PK_EFF <- c(ramipril = "ACE_INH", losartan = "AT1_BLOCK", sparsentan = "ETA_BLOCK",
            dapagliflozin = NA, finerenone = NA, bardoxolone = "BEFF", lademirsen = "MIR21_KD")

theme_set(theme_minimal(base_size = 13))

drug_row <- function(id, label, start, dose, on = FALSE) {
  fluidRow(
    column(5, checkboxInput(paste0("use_", id), label, on)),
    column(3, numericInput(paste0("start_", id), "start age", start, 0, 80, 0.5)),
    column(4, numericInput(paste0("dose_", id), "adult dose (mg)", dose, 0, 1000))
  )
}

ui <- navbarPage(
  "Alport syndrome QSP explorer v2",
  header = tags$p(style = "margin:0 15px;color:#555",
    "Mechanistic model of COL4A3/4/5 disease; outputs are model predictions, not clinical advice. ",
    "Validation: 43/43 checks (alp_validation_report.md)."),

  tabPanel("1. Patient profile",
    sidebarLayout(
      sidebarPanel(width = 4,
        selectInput("geno", "Genotype class", GENO_CHOICES),
        sliderInput("col", "Functional alpha345(IV) network (COL)", 0, 1, 0, 0.01),
        sliderInput("eta", "Individual progression speed (log-scale random effect)", -0.8, 0.8, 0, 0.05),
        sliderInput("horizon", "Simulate to age (y)", 20, 85, 60, 1),
        h4("Treatment (paediatric doses scale with body-surface area)"),
        drug_row("ramipril", DRUG_LABELS["ramipril"], 11, 10, TRUE),
        drug_row("losartan", DRUG_LABELS["losartan"], 11, 100),
        drug_row("sparsentan", DRUG_LABELS["sparsentan"], 18, 400),
        drug_row("dapagliflozin", DRUG_LABELS["dapagliflozin"], 14, 10),
        drug_row("finerenone", DRUG_LABELS["finerenone"], 14, 20),
        drug_row("bardoxolone", DRUG_LABELS["bardoxolone"], 18, 20),
        drug_row("lademirsen", DRUG_LABELS["lademirsen"], 18, 110)
      ),
      mainPanel(width = 8,
        h4("Predicted milestones"),
        tableOutput("milestones"),
        plotOutput("profile_plot", height = 380),
        p("Dashed line: untreated course of the same patient.")
      )
    )
  ),

  tabPanel("2. PK",
    sidebarLayout(
      sidebarPanel(width = 3,
        selectInput("pk_drug", "Drug", setNames(names(DRUG_LABELS), DRUG_LABELS)),
        numericInput("pk_dose", "Dose (mg; lademirsen weekly, others daily)", 10, 0, 1000),
        numericInput("pk_age", "Age (y)", 30, 2, 80),
        numericInput("pk_days", "Days of dosing", 14, 1, 84)
      ),
      mainPanel(width = 9,
        plotOutput("pk_plot", height = 330),
        plotOutput("pk_eff_plot", height = 260),
        tableOutput("pk_table")
      )
    )
  ),

  tabPanel("3. Kidney PD",
    plotOutput("pd_struct", height = 330),
    plotOutput("pd_mediators", height = 330)
  ),

  tabPanel("4. Clinical endpoints",
    plotOutput("egfr_plot", height = 340),
    plotOutput("uacr_plot", height = 300),
    tableOutput("ckd_table")
  ),

  tabPanel("5. Scenario comparison",
    sidebarLayout(
      sidebarPanel(width = 3,
        checkboxGroupInput("sc_pick", "Scenarios", names(alp_scenarios()),
                           selected = names(alp_scenarios())[c(1, 6, 7, 8, 10, 15)])
      ),
      mainPanel(width = 9,
        plotOutput("sc_plot", height = 420),
        tableOutput("sc_table")
      )
    )
  ),

  tabPanel("6. Biomarkers",
    plotOutput("bio_plot", height = 520)
  ),

  tabPanel("7. Ear and eye",
    plotOutput("extra_plot", height = 360),
    tableOutput("extra_table"),
    p("Hearing loss = pure-tone average > 25 dB HL; lenticonus flagged when lens damage > 0.5.",
      "Sparsentan's effect on the stria vascularis (ETA) comes from Alport mice and is a prediction.")
  ),

  tabPanel("8. Virtual cohort",
    sidebarLayout(
      sidebarPanel(width = 3,
        selectInput("pop_geno", "Genotype class", GENO_CHOICES),
        numericInput("pop_n", "Patients", 150, 20, 400),
        checkboxInput("pop_acei", "Ramipril from overt proteinuria (UACR > 300 mg/g)", FALSE),
        actionButton("pop_go", "Run cohort", class = "btn-primary")
      ),
      mainPanel(width = 9,
        plotOutput("km_plot", height = 380),
        tableOutput("pop_table")
      )
    )
  ),

  tabPanel("9. Validation",
    tableOutput("val_table"),
    p("Re-run with Rscript -e 'source(\"alp_mrgsolve_model.R\"); main_alp(\".\")'.")
  )
)

server <- function(input, output, session) {

  observeEvent(input$geno, {
    updateSliderInput(session, "col", value = ALP_GENOTYPES$COL[ALP_GENOTYPES$key == input$geno])
  })

  regimen <- reactive({
    evs <- lapply(names(DRUG_LABELS), function(d) {
      if (!isTRUE(input[[paste0("use_", d)]])) return(NULL)
      st <- input[[paste0("start_", d)]]
      if (is.null(st) || st >= input$horizon) return(NULL)
      alp_dose(d, st, input$horizon + 1, dose = input[[paste0("dose_", d)]],
               bsa_scale = !(d %in% c("bardoxolone", "lademirsen")))
    })
    do.call(alp_events, evs)
  })

  pars <- reactive(list(COL = input$col, ETA_PRO = input$eta))

  sim <- reactive({
    suppressWarnings(alp_run(input$geno, events = regimen(), end_age = input$horizon,
                             delta = 30, param = pars(), mod = MOD))
  })
  sim0 <- reactive({
    suppressWarnings(alp_run(input$geno, end_age = input$horizon, delta = 30,
                             param = pars(), mod = MOD))
  })

  milestones <- function(d) c(
    "Microalbuminuria (UACR > 30)" = alp_first_age(d, d$UACR > 30),
    "Overt proteinuria (UACR > 300)" = alp_first_age(d, d$UACR > 300),
    "eGFR < 60" = alp_first_age(d, d$GFR < 60 & d$AGE > 2),
    "Kidney failure (eGFR < 15)" = alp_eskd_age(d),
    "Hearing loss (PTA > 25 dB)" = alp_first_age(d, d$PTA > 25),
    "Lenticonus" = alp_first_age(d, d$LENS > 0.5))

  output$milestones <- renderTable({
    a <- milestones(sim()); b <- milestones(sim0())
    f <- function(x) ifelse(is.na(x), paste0("not by ", input$horizon), sprintf("%.1f", x))
    data.frame(Milestone = names(a), `With treatment (age, y)` = f(a),
               `Untreated (age, y)` = f(b), check.names = FALSE)
  })

  output$profile_plot <- renderPlot({
    d <- sim(); d0 <- sim0()
    ggplot(d, aes(AGE, GFR)) +
      geom_line(data = d0, linetype = 2, colour = "grey45") +
      geom_line(colour = "#1f5f99", linewidth = 1.1) +
      geom_hline(yintercept = c(60, 15), linetype = 3, colour = "#b03030") +
      labs(x = "Age (y)", y = "eGFR (mL/min/1.73 m2)", title = "Kidney function")
  })

  ## ---- PK ----
  pk_sim <- reactive({
    d <- input$pk_drug
    e <- alp_dose(d, input$pk_age, input$pk_age + input$pk_days / YR, age0 = input$pk_age,
                  mode = "daily", dose = input$pk_dose)
    suppressWarnings(alp_run("xl_male_trunc", events = e, age0 = input$pk_age,
                             end_age = input$pk_age + (input$pk_days + 7) / YR,
                             delta = 1 / 48, mod = MOD))
  })
  observeEvent(input$pk_drug, {
    updateNumericInput(session, "pk_dose", value = ALP_DRUGS[[input$pk_drug]]$dose)
  })
  output$pk_plot <- renderPlot({
    d <- pk_sim(); col <- PK_COL[[input$pk_drug]]
    ggplot(d, aes(time, .data[[col]])) + geom_line(colour = "#7a3b9a", linewidth = 1) +
      labs(x = "Day", y = PK_UNIT[[input$pk_drug]],
           title = paste(DRUG_LABELS[[input$pk_drug]], "- concentration"))
  })
  output$pk_eff_plot <- renderPlot({
    d <- pk_sim(); ef <- PK_EFF[[input$pk_drug]]
    if (is.na(ef)) {
      plot.new(); title("This drug acts through occupancy terms inside the ODEs (see Kidney PD)")
      return(invisible())
    }
    if (ef == "BEFF") d$BEFF <- 100 * d$BEFF
    ggplot(d, aes(time, .data[[ef]])) + geom_line(colour = "#2a7f62", linewidth = 1) +
      labs(x = "Day", y = "% of maximal effect", title = "Target engagement")
  })
  output$pk_table <- renderTable({
    d <- pk_sim(); col <- PK_COL[[input$pk_drug]]
    last <- d[d$time > input$pk_days - 1 & d$time <= input$pk_days, ]
    data.frame(Metric = c("Cmax over course", "Last-day mean", "Last-day trough"),
               Value = signif(c(max(d[[col]]), mean(last[[col]]), min(last[[col]])), 3))
  })

  ## ---- PD ----
  output$pd_struct <- renderPlot({
    d <- sim()
    long <- rbind(data.frame(AGE = d$AGE, v = d$GBM, s = "GBM damage"),
                  data.frame(AGE = d$AGE, v = d$POD, s = "Podocytes"),
                  data.frame(AGE = d$AGE, v = d$NEPH, s = "Nephrons"),
                  data.frame(AGE = d$AGE, v = d$FIB, s = "Interstitial fibrosis"))
    ggplot(long, aes(AGE, v, colour = s)) + geom_line(linewidth = 1) +
      labs(x = "Age (y)", y = "Fraction", colour = NULL, title = "Structural states")
  })
  output$pd_mediators <- renderPlot({
    d <- sim()
    long <- rbind(data.frame(AGE = d$AGE, v = d$ANG, s = "Ang II"),
                  data.frame(AGE = d$AGE, v = d$ET1, s = "ET-1"),
                  data.frame(AGE = d$AGE, v = d$ROS, s = "ROS"),
                  data.frame(AGE = d$AGE, v = d$TGF, s = "TGF-beta1"),
                  data.frame(AGE = d$AGE, v = d$MIR21, s = "miR-21"),
                  data.frame(AGE = d$AGE, v = d$MMP, s = "MMP"))
    ggplot(long, aes(AGE, v, colour = s)) + geom_line(linewidth = 1) +
      labs(x = "Age (y)", y = "Relative to health (1)", colour = NULL, title = "Mediators")
  })

  ## ---- clinical ----
  output$egfr_plot <- renderPlot({
    d <- sim(); d0 <- sim0()
    ggplot(d, aes(AGE, GFR)) + geom_line(data = d0, linetype = 2, colour = "grey45") +
      geom_line(colour = "#1f5f99", linewidth = 1.1) +
      geom_hline(yintercept = c(90, 60, 30, 15), linetype = 3, colour = "#b03030") +
      labs(x = "Age (y)", y = "eGFR (mL/min/1.73 m2)", title = "eGFR (dashed: untreated)")
  })
  output$uacr_plot <- renderPlot({
    d <- sim(); d0 <- sim0()
    ggplot(d, aes(AGE, UACR)) + geom_line(data = d0, linetype = 2, colour = "grey45") +
      geom_line(colour = "#9a5a1f", linewidth = 1.1) + scale_y_log10() +
      geom_hline(yintercept = c(30, 300), linetype = 3) +
      labs(x = "Age (y)", y = "UACR (mg/g, log)", title = "Albuminuria (stage I > 30, stage II > 300)")
  })
  output$ckd_table <- renderTable({
    d <- sim()
    ages <- intersect(c(10, 15, 20, 25, 30, 40, 50, 60, 70, 80), seq(0, input$horizon))
    data.frame(Age = ages,
               eGFR = round(sapply(ages, function(a) alp_at(d, a, "GFR")), 1),
               UACR = round(sapply(ages, function(a) alp_at(d, a, "UACR"))),
               `CKD stage` = sapply(ages, function(a) alp_at(d, a, "CKD_STAGE")),
               check.names = FALSE)
  })

  ## ---- scenarios ----
  sc_sim <- reactive({
    shiny::req(length(input$sc_pick) > 0)
    suppressWarnings(alp_run_scenarios(end_age = 60, delta = 91, which = input$sc_pick))
  })
  output$sc_plot <- renderPlot({
    s <- sc_sim()
    ggplot(s, aes(AGE, GFR, colour = Scenario)) + geom_line(linewidth = 1) +
      geom_hline(yintercept = 15, linetype = 3) +
      labs(x = "Age (y)", y = "eGFR (mL/min/1.73 m2)", colour = NULL) +
      theme(legend.position = "bottom", legend.direction = "vertical")
  })
  output$sc_table <- renderTable(alp_scenario_summary(sc_sim()))

  ## ---- biomarkers ----
  output$bio_plot <- renderPlot({
    d <- sim()
    long <- rbind(data.frame(AGE = d$AGE, v = d$UACR, s = "UACR (mg/g)"),
                  data.frame(AGE = d$AGE, v = d$PODO_LOSS, s = "Podocyte loss (%)"),
                  data.frame(AGE = d$AGE, v = d$TGF, s = "TGF-beta1 (rel.)"),
                  data.frame(AGE = d$AGE, v = d$MIR21, s = "miR-21 (rel.)"),
                  data.frame(AGE = d$AGE, v = d$MMP, s = "Urinary MMP proxy (rel.)"),
                  data.frame(AGE = d$AGE, v = 100 * d$FIB, s = "Fibrosis (% cortex)"))
    ggplot(long, aes(AGE, v)) + geom_line(colour = "#1f5f99", linewidth = 1) +
      facet_wrap(~s, scales = "free_y", ncol = 3) + labs(x = "Age (y)", y = NULL)
  })

  ## ---- extrarenal ----
  output$extra_plot <- renderPlot({
    d <- sim()
    long <- rbind(data.frame(AGE = d$AGE, v = d$PTA, s = "Hearing: pure-tone average (dB HL)"),
                  data.frame(AGE = d$AGE, v = 100 * d$LENS, s = "Lens/retina damage (%)"))
    ggplot(long, aes(AGE, v)) + geom_line(colour = "#2a7f62", linewidth = 1) +
      facet_wrap(~s, scales = "free_y") + labs(x = "Age (y)", y = NULL)
  })
  output$extra_table <- renderTable({
    a <- milestones(sim())
    data.frame(Feature = c("Hearing loss", "Lenticonus"),
               `Age (y)` = ifelse(is.na(a[5:6]), "not reached", sprintf("%.1f", a[5:6])),
               check.names = FALSE)
  })

  ## ---- cohort ----
  pop_res <- eventReactive(input$pop_go, {
    pop <- alp_pop(input$pop_geno, n = input$pop_n)
    if (input$pop_acei) {
      base <- suppressWarnings(alp_trial(pop, mod = MOD, end_age = 85, delta = 91))
      pa <- alp_event_ages(base, UACR > 300)
      dd <- do.call(rbind, lapply(seq_len(nrow(pop)), function(i) {
        if (is.na(pa[i])) return(NULL)
        e <- as.data.frame(alp_dose("ramipril", pa[i], 86, bsa_scale = TRUE)); e$ID <- pop$ID[i]; e }))
      s <- as.data.frame(mrgsim(param(MOD, AGE0 = 0), data = dd, idata = pop,
                                end = 85 * YR, delta = 91, maxsteps = 1e6))
      ## IDs that never reach proteinuria are absent from data: add untreated runs
      miss <- setdiff(pop$ID, unique(s$ID))
      if (length(miss)) s <- rbind(s[, names(base)], base[base$ID %in% miss, ])
    } else s <- suppressWarnings(alp_trial(pop, mod = MOD, end_age = 85, delta = 91))
    list(ek = alp_event_ages(s, GFR < 15 & AGE > 2), hl = alp_event_ages(s, PTA > 25))
  })
  output$km_plot <- renderPlot({
    r <- pop_res(); ages <- 0:85
    km <- function(a) sapply(ages, function(x) mean(is.na(a) | a > x))
    df <- rbind(data.frame(age = ages, s = km(r$ek), what = "Free of kidney failure"),
                data.frame(age = ages, s = km(r$hl), what = "Free of hearing loss"))
    ggplot(df, aes(age, s, colour = what)) + geom_step(linewidth = 1) +
      labs(x = "Age (y)", y = "Fraction", colour = NULL, title = "Virtual cohort survival curves")
  })
  output$pop_table <- renderTable({
    r <- pop_res(); f <- function(a, x) mean(!is.na(a) & a < x)
    data.frame(Metric = c("Median age at kidney failure", "Kidney failure by 30 y",
                          "Kidney failure by 40 y", "Kidney failure by 60 y", "Hearing loss by 30 y"),
               Value = c(sprintf("%.1f", alp_km_median(r$ek, 85)),
                         sprintf("%.0f %%", 100 * c(f(r$ek, 30), f(r$ek, 40), f(r$ek, 60), f(r$hl, 30)))))
  })

  output$val_table <- renderTable({
    f <- file.path(app_dir, "alp_calibration.csv")
    if (!file.exists(f)) return(data.frame(note = "Run main_alp() to create alp_calibration.csv"))
    v <- read.csv(f)
    v$pass <- ifelse(v$pass, "PASS", "FAIL")
    v[, c("check", "observed", "model", "lower", "upper", "pass", "source", "kind")]
  }, digits = 3)
}

shinyApp(ui, server)
