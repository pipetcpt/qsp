## =============================================================================
## Asymptomatic Hyperuricemia (AHY) — Shiny dashboard, v2
## 무증상 고요산혈증 인터랙티브 QSP 대시보드
##
## Sources ahy_mrgsolve_model.R (single source of truth; v1 embedded a second,
## different copy of the model and needed shinydashboard/plotly/DT).
## Run:  shiny::runApp("ahy_shiny_app.R")   or   Rscript -e 'shiny::runApp("ahy_shiny_app.R", port = 8080)'
## Tabs: Patient profile · PK · Urate PD · Clinical endpoints · Scenario
##       comparison · Biomarkers · Calibration · About
## =============================================================================

library(shiny)
library(ggplot2)
library(dplyr)

.ahy_dir <- local({
  f <- tryCatch(normalizePath(sys.frame(1)$ofile), error = function(e) NULL)
  if (!is.null(f)) dirname(f) else getwd()
})
if (!exists("ahy_run")) {
  mf <- file.path(.ahy_dir, "ahy_mrgsolve_model.R")
  if (!file.exists(mf)) mf <- "ahy_mrgsolve_model.R"
  source(mf, local = FALSE)
}

theme_ahy <- theme_bw(base_size = 12) + theme(legend.position = "bottom")
pal <- c("Untreated" = "#B0413E", "Treated" = "#1F6FB2")

ui <- navbarPage(
  title = "Asymptomatic hyperuricaemia QSP (v2)",
  id = "tabs",
  header = tags$div(style = "padding:0 15px;", tags$small(
    "Model v2 (validated 2026-12-12). Every output below is simulated by ahy_mrgsolve_model.R; ",
    "the urate-lowering, gout and trial checks are listed in the Calibration tab.")),

  tabPanel("1 Patient profile",
    sidebarLayout(
      sidebarPanel(width = 3,
        h4("Patient"),
        numericInput("sua0", "Untreated serum urate (mg/dL)", 8.2, 5, 13, 0.1),
        numericInput("gfr0", "Baseline eGFR (mL/min/1.73 m²)", 80, 15, 130, 1),
        numericInput("sbp0", "Baseline SBP (mmHg)", 134, 100, 190, 1),
        numericInput("bw", "Body weight (kg)", 70, 40, 160, 1),
        sliderInput("abcg2", "ABCG2 function (1 = normal)", 0.25, 1, 1, 0.05),
        numericInput("huy", "Years of hyperuricaemia before today", 5, 0, 40, 1),
        numericInput("kg0", "eGFR decline not due to urate (mL/min/y)", 0.8, 0, 6, 0.1),
        numericInput("hcv0", "Baseline MACE risk (%/year)", 1.2, 0.1, 10, 0.1),
        h4("Lifestyle change at day 0"),
        numericInput("alc0", "Drinks/day now", 0, 0, 10, 1),
        numericInput("alc1", "Drinks/day after change", 0, 0, 10, 1),
        numericInput("fru0", "Excess fructose g/day now", 0, 0, 300, 10),
        numericInput("fru1", "Excess fructose g/day after change", 0, 0, 300, 10),
        h4("Treatment"),
        selectInput("allo", "Allopurinol (mg/day)", c(0, 100, 200, 300, 400, 600, 900), 0),
        selectInput("feb", "Febuxostat (mg/day)", c(0, 10, 20, 40, 80, 120), 40),
        selectInput("dot", "Dotinurad (mg/day)", c(0, 0.5, 1, 2, 4), 0),
        selectInput("empa", "Empagliflozin (mg/day)", c(0, 10, 25), 0),
        numericInput("years", "Horizon (years)", 5, 1, 20, 1),
        h4("Causal hypotheses"),
        sliderInput("phi", "Causal share of urate-MACE association", 0, 1, 0, 0.1),
        numericInput("beta", "SBP change per mg/dL urate (mmHg)", 0.15, 0, 3, 0.05),
        actionButton("run", "Simulate", class = "btn-primary")
      ),
      mainPanel(width = 9,
        h4("Risk profile (untreated vs selected treatment)"),
        tableOutput("profile_tbl"),
        plotOutput("profile_sua", height = 320),
        helpText("Treated = the regimen in the sidebar from day 0; untreated = same patient, no drug, same lifestyle change.")
      ))),

  tabPanel("2 PK",
    fluidRow(column(6, plotOutput("pk_plasma", height = 380)),
             column(6, plotOutput("pk_xo", height = 380))),
    tableOutput("pk_tbl")),

  tabPanel("3 Urate PD",
    fluidRow(column(6, plotOutput("pd_sua", height = 360)),
             column(6, plotOutput("pd_fe", height = 360))),
    fluidRow(column(6, plotOutput("pd_excr", height = 340)),
             column(6, plotOutput("pd_dose", height = 340)))),

  tabPanel("4 Clinical endpoints",
    fluidRow(column(6, plotOutput("ce_gout", height = 340)),
             column(6, plotOutput("ce_dep", height = 340))),
    fluidRow(column(4, plotOutput("ce_gfr", height = 300)),
             column(4, plotOutput("ce_sbp", height = 300)),
             column(4, plotOutput("ce_mace", height = 300))),
    tableOutput("ce_tbl")),

  tabPanel("5 Scenario comparison",
    helpText("Ten predefined scenarios for a 5-year horizon in a patient with untreated SUA 8.2 mg/dL, eGFR 80 (scenario 9 changes the phenotype, scenario 10 the causal hypothesis)."),
    actionButton("run_sc", "Run scenarios (~10 s)"),
    plotOutput("sc_sua", height = 380),
    fluidRow(column(6, plotOutput("sc_gout", height = 320)),
             column(6, plotOutput("sc_gfr", height = 320))),
    tableOutput("sc_tbl")),

  tabPanel("6 Biomarkers",
    fluidRow(column(6, plotOutput("bm_uue", height = 340)),
             column(6, plotOutput("bm_pool", height = 340))),
    fluidRow(column(6, plotOutput("bm_haz", height = 320)),
             column(6, tableOutput("bm_tbl")))),

  tabPanel("7 Calibration",
    helpText("Checks from ahy_validate(); 'fitted' targets were used to set parameters, 'held-out' were not. Two rows are expected misses and one row is a falsifier that must fail."),
    tableOutput("cal_tbl")),

  tabPanel("8 About",
    tags$div(style = "max-width:900px",
      h4("What this model says"),
      tags$ul(
        tags$li("Serum urate is the balance of XO-dependent production and renal (GFR × FEUA) plus intestinal (ABCG2) excretion. FEUA is solved from the untreated urate, so the untreated patient is a fixed point."),
        tags$li("Monosodium urate deposits grow only while urate exceeds ~6.0 mg/dL and dissolve below it; the first-gout hazard rises with the deposit. This reproduces the 15-year incidence by urate band in the Dalbeth 2018 cohorts."),
        tags$li("Kidney, blood-pressure and cardiovascular effects carry only what randomised trials allow: a small, non-significant eGFR benefit (pooled FEATHER and CKD-FIX), no adult BP effect (Gaffo 2021), and no MACE benefit by default (Mendelian randomisation; ALL-HEART). Switching the causal share to 1 reproduces the observational association and is refuted by ALL-HEART."),
        tags$li("Consequence: in asymptomatic hyperuricaemia the model's clear benefit of urate lowering is prevention of gout; benefits for kidney and heart are small or absent, which matches current ACR/EULAR advice not to treat asymptomatic hyperuricaemia routinely.")),
      h4("Limits"),
      tags$p("See ahy_validation_report.md: the febuxostat dose-response in gout trials is steeper in the model than in CONFIRMS; FEATHER's gout rate is underpredicted; FREED's renal composite is not reproduced; the adolescent BP response of Feig 2008 is not reproduced with the adult coefficient.")))
)

server <- function(input, output, session) {

  pars <- reactive({
    input$run
    isolate(list(SUA0 = input$sua0, GFR0 = input$gfr0, SBP0 = input$sbp0, BW = input$bw,
                 ABCG2_FN = input$abcg2, HU_YEARS = input$huy, KG0 = input$kg0,
                 HCV0 = input$hcv0 / 100, PHI_CV = input$phi, BETA_BP = input$beta,
                 ALC0 = input$alc0, ALC1 = input$alc1, FRU0 = input$fru0, FRU1 = input$fru1, LS_T = 0))
  })
  reg <- reactive({
    input$run
    isolate({
      D <- 365 * input$years
      r <- list()
      for (d in c("allo", "feb", "dot", "empa")) {
        mg <- as.numeric(input[[d]])
        if (mg > 0) r[[length(r) + 1]] <- list(d, mg, 0, D)
      }
      do.call(ahy_regimen, r)
    })
  })
  yrs <- reactive({ input$run; isolate(input$years) })

  sims <- reactive({
    p <- pars(); D <- 365 * yrs()
    tr <- ahy_run(p, reg(), days = D, delta = 24); tr$arm <- "Treated"
    un <- ahy_run(p, NULL, days = D, delta = 24); un$arm <- "Untreated"
    rbind(tr, un)
  })
  pk <- reactive({
    ahy_run(pars(), reg(), days = 7, delta = 0.25)
  })

  ## ---- tab 1 ----
  output$profile_tbl <- renderTable({
    s <- sims()
    s %>% group_by(arm) %>% summarise(
      `SUA wk 12 (mg/dL)` = SUA[which.min(abs(DAY - 84))],
      `SUA end` = last(SUA), `FEUA %` = last(FEUA),
      `Gout risk at end (%)` = last(P_GOUT), `eGFR end` = last(EGFR),
      `SBP end` = last(SBP), `MACE risk (%)` = last(P_MACE), .groups = "drop")
  }, digits = 2)
  output$profile_sua <- renderPlot({
    ggplot(sims(), aes(YEAR, SUA, colour = arm)) + geom_line(linewidth = 1) +
      geom_hline(yintercept = c(6, 6.8), linetype = c("dashed", "dotted")) +
      scale_colour_manual(values = pal) +
      labs(x = "Years", y = "Serum urate (mg/dL)", colour = NULL,
           title = "Serum urate (dashed: 6.0 target; dotted: 6.8 solubility at 37 °C)") + theme_ahy
  })

  ## ---- tab 2 ----
  output$pk_plasma <- renderPlot({
    d <- pk()
    long <- rbind(
      data.frame(h = d$time, conc = d$OXY_mgL * 1000, drug = "Oxypurinol"),
      data.frame(h = d$time, conc = d$FEB_ngmL, drug = "Febuxostat"),
      data.frame(h = d$time, conc = d$DOT_ngmL, drug = "Dotinurad"),
      data.frame(h = d$time, conc = d$EMPA_ngmL, drug = "Empagliflozin"))
    long <- long[ave(long$conc, long$drug, FUN = max) > 0, ]
    if (!nrow(long)) return(ggplot() + annotate("text", 0, 0, label = "No drug selected") + theme_void())
    ggplot(long, aes(h, conc, colour = drug)) + geom_line(linewidth = 0.9) +
      labs(x = "Hours", y = "Plasma concentration (ng/mL)", colour = NULL, title = "Plasma concentrations, first 7 days") + theme_ahy
  })
  output$pk_xo <- renderPlot({
    d <- pk()
    ggplot(d, aes(time)) + geom_line(aes(y = XO_INH, colour = "XO occupied (%)"), linewidth = 0.9) +
      geom_line(aes(y = URAT1_OCC, colour = "URAT1 occupied (%)"), linewidth = 0.9) +
      labs(x = "Hours", y = "%", colour = NULL, title = "Target engagement") + theme_ahy
  })
  output$pk_tbl <- renderTable({
    d <- pk(); d <- d[d$DAY >= 6, ]
    data.frame(Analyte = c("Oxypurinol (mg/L)", "Febuxostat (ng/mL)", "Dotinurad (ng/mL)", "Empagliflozin (ng/mL)", "XO occupied (%)", "URAT1 occupied (%)"),
               Cmax = c(max(d$OXY_mgL), max(d$FEB_ngmL), max(d$DOT_ngmL), max(d$EMPA_ngmL), max(d$XO_INH), max(d$URAT1_OCC)),
               Ctrough = c(min(d$OXY_mgL), min(d$FEB_ngmL), min(d$DOT_ngmL), min(d$EMPA_ngmL), min(d$XO_INH), min(d$URAT1_OCC)))
  }, digits = 2)

  ## ---- tab 3 ----
  output$pd_sua <- renderPlot({
    d <- sims(); d <- d[d$DAY <= 120, ]
    ggplot(d, aes(DAY, SUA, colour = arm)) + geom_line(linewidth = 1) + geom_hline(yintercept = 6, linetype = "dashed") +
      scale_colour_manual(values = pal) + labs(x = "Days", y = "SUA (mg/dL)", colour = NULL, title = "Serum urate, first 120 days") + theme_ahy
  })
  output$pd_fe <- renderPlot({
    ggplot(sims(), aes(YEAR, FEUA, colour = arm)) + geom_line(linewidth = 1) + scale_colour_manual(values = pal) +
      labs(x = "Years", y = "FEUA (%)", colour = NULL, title = "Fractional excretion of urate") + theme_ahy
  })
  output$pd_excr <- renderPlot({
    d <- sims()[sims()$arm == "Treated", ]
    ggplot(d, aes(YEAR)) + geom_line(aes(y = UUE, colour = "Urinary")) + geom_line(aes(y = GUTEX, colour = "Intestinal (ABCG2)")) +
      labs(x = "Years", y = "mg/day", colour = NULL, title = "Urate excretion routes (treated)") + theme_ahy
  })
  output$pd_dose <- renderPlot({
    p <- pars()
    drugs <- list(allo = c(100, 200, 300, 450, 600, 900), feb = c(10, 20, 40, 80, 120), dot = c(0.5, 1, 2, 4))
    lab <- c(allo = "Allopurinol", feb = "Febuxostat", dot = "Dotinurad")
    dd <- do.call(rbind, lapply(names(drugs), function(k) data.frame(drug = lab[[k]], mg = drugs[[k]],
          pct = sapply(drugs[[k]], function(m) ahy_pct_change(p, k, m, obs = 28)))))
    ggplot(dd, aes(mg, pct, colour = drug)) + geom_point() + geom_line() + scale_x_log10() + facet_wrap(~drug, scales = "free_x") +
      labs(x = "Daily dose (mg, log scale)", y = "% change in SUA at 4 weeks", title = "Dose-response for this patient") + theme_ahy + theme(legend.position = "none")
  })

  ## ---- tab 4 ----
  output$ce_gout <- renderPlot({
    ggplot(sims(), aes(YEAR, P_GOUT, colour = arm)) + geom_line(linewidth = 1) + scale_colour_manual(values = pal) +
      labs(x = "Years", y = "Cumulative probability (%)", colour = NULL, title = "First gout flare") + theme_ahy
  })
  output$ce_dep <- renderPlot({
    ggplot(sims(), aes(YEAR, DEP, colour = arm)) + geom_line(linewidth = 1) + scale_colour_manual(values = pal) +
      labs(x = "Years", y = "Deposit index", colour = NULL, title = "MSU crystal deposit") + theme_ahy
  })
  output$ce_gfr <- renderPlot({
    ggplot(sims(), aes(YEAR, EGFR, colour = arm)) + geom_line(linewidth = 1) + scale_colour_manual(values = pal) +
      labs(x = "Years", y = "mL/min/1.73 m²", colour = NULL, title = "eGFR") + theme_ahy
  })
  output$ce_sbp <- renderPlot({
    ggplot(sims(), aes(YEAR, SBP, colour = arm)) + geom_line(linewidth = 1) + scale_colour_manual(values = pal) +
      labs(x = "Years", y = "mmHg", colour = NULL, title = "Systolic BP") + theme_ahy
  })
  output$ce_mace <- renderPlot({
    ggplot(sims(), aes(YEAR, P_MACE, colour = arm)) + geom_line(linewidth = 1) + scale_colour_manual(values = pal) +
      labs(x = "Years", y = "%", colour = NULL, title = "Cumulative MACE") + theme_ahy
  })
  output$ce_tbl <- renderTable({
    s <- sims(); e <- s %>% group_by(arm) %>% summarise(g = last(P_GOUT), k = last(EGFR), m = last(P_MACE), .groups = "drop")
    u <- e[e$arm == "Untreated", ]; t <- e[e$arm == "Treated", ]
    data.frame(Endpoint = c("Gout (%)", "eGFR (mL/min/1.73 m²)", "MACE (%)"),
               Untreated = c(u$g, u$k, u$m), Treated = c(t$g, t$k, t$m),
               `Absolute difference` = c(t$g - u$g, t$k - u$k, t$m - u$m),
               NNT = c(ifelse(u$g > t$g, 100 / (u$g - t$g), NA), NA, ifelse(u$m > t$m, 100 / (u$m - t$m), NA)), check.names = FALSE)
  }, digits = 2)

  ## ---- tab 5 ----
  sc <- eventReactive(input$run_sc, ahy_scenarios(years = 5, delta = 72), ignoreNULL = FALSE)
  output$sc_sua <- renderPlot({
    ggplot(sc(), aes(YEAR, SUA, colour = scenario)) + geom_line(linewidth = 0.8) + geom_hline(yintercept = 6, linetype = "dashed") +
      labs(x = "Years", y = "SUA (mg/dL)", colour = NULL, title = "Serum urate by scenario") + theme_ahy +
      guides(colour = guide_legend(ncol = 2))
  })
  output$sc_gout <- renderPlot({
    ggplot(sc(), aes(YEAR, P_GOUT, colour = scenario)) + geom_line(linewidth = 0.8) +
      labs(x = "Years", y = "%", title = "Cumulative first gout") + theme_ahy + theme(legend.position = "none")
  })
  output$sc_gfr <- renderPlot({
    ggplot(sc(), aes(YEAR, EGFR, colour = scenario)) + geom_line(linewidth = 0.8) +
      labs(x = "Years", y = "mL/min/1.73 m²", title = "eGFR") + theme_ahy + theme(legend.position = "none")
  })
  output$sc_tbl <- renderTable(ahy_scenario_summary(sc()), digits = 2)

  ## ---- tab 6 ----
  output$bm_uue <- renderPlot({
    ggplot(sims(), aes(YEAR, UUE, colour = arm)) + geom_line(linewidth = 1) + geom_hline(yintercept = 800, linetype = "dotted") +
      scale_colour_manual(values = pal) + labs(x = "Years", y = "mg/day", colour = NULL, title = "24-h urinary urate (dotted: 800 mg/day hyperuricosuria)") + theme_ahy
  })
  output$bm_pool <- renderPlot({
    ggplot(sims(), aes(YEAR, POOL, colour = arm)) + geom_line(linewidth = 1) + scale_colour_manual(values = pal) +
      labs(x = "Years", y = "mg", colour = NULL, title = "Miscible urate pool") + theme_ahy
  })
  output$bm_haz <- renderPlot({
    ggplot(sims(), aes(YEAR, GOUT_HAZ, colour = arm)) + geom_line(linewidth = 1) + scale_colour_manual(values = pal) +
      labs(x = "Years", y = "%/year", colour = NULL, title = "Instantaneous gout hazard (spike = mobilisation flares)") + theme_ahy
  })
  output$bm_tbl <- renderTable({
    s <- sims()
    s %>% group_by(arm) %>% summarise(`FEUA %` = last(FEUA), `Urinary urate mg/d` = last(UUE),
      `Gut urate mg/d` = last(GUTEX), `Renal share %` = 100 * last(UUE) / (last(UUE) + last(GUTEX)),
      `Pool mg` = last(POOL), .groups = "drop")
  }, digits = 1)

  ## ---- tab 7 ----
  output$cal_tbl <- renderTable({
    f <- file.path(.ahy_dir, "ahy_calibration.csv")
    if (!file.exists(f)) f <- "ahy_calibration.csv"
    if (!file.exists(f)) return(data.frame(note = "Run Rscript ahy_mrgsolve_model.R to create ahy_calibration.csv"))
    read.csv(f)
  }, digits = 3)
}

shinyApp(ui, server)
