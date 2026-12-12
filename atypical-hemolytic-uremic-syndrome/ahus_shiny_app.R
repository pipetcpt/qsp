## =============================================================================
## Atypical haemolytic uraemic syndrome (aHUS) — Shiny dashboard, v2
## 비정형 용혈성 요독 증후군 인터랙티브 QSP 대시보드
##
## Sources ahus_mrgsolve_model.R (single source of truth). v1 embedded a second,
## different copy of the model and needed shinydashboard, plotly and DT; this
## app uses base shiny + ggplot2 only.
##
## Run:  shiny::runApp("ahus_shiny_app.R")
##       Rscript -e 'shiny::runApp("ahus_shiny_app.R", port = 8080)'
##
## Tabs: Patient · PK · Complement · TMA & haematology · Kidney ·
##       Scenario comparison · Trial emulation · Calibration · About
## =============================================================================

library(shiny)
library(ggplot2)

.ahus_dir <- local({
  f <- tryCatch(normalizePath(sys.frame(1)$ofile), error = function(e) NULL)
  if (!is.null(f)) dirname(f) else getwd()
})
if (!exists("ahus_run")) {
  mf <- file.path(.ahus_dir, "ahus_mrgsolve_model.R")
  if (!file.exists(mf)) mf <- "ahus_mrgsolve_model.R"
  source(mf, local = FALSE)
}

theme_ahus <- theme_bw(base_size = 12) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 12))
pal <- c("Untreated" = "#B0413E", "Treated" = "#1F6FB2")

.geno_choices <- c("CFH loss of function" = "CFH", "MCP / CD46" = "MCP",
                   "CFI" = "CFI", "C3 or CFB gain of function" = "C3GF",
                   "Anti-factor-H antibody" = "ANTIFH",
                   "No rare variant identified" = "NONE",
                   "Healthy control" = "NORMAL")
.drug_choices <- c("None" = "none", "Eculizumab" = "ecu", "Ravulizumab" = "rav",
                   "Iptacopan 200 mg bd" = "ipt", "Plasma exchange" = "pex")

lineplot <- function(d, y, title, ylab, hline = NULL, logy = FALSE) {
  p <- ggplot(d, aes(x = .data$time, y = .data[[y]], colour = .data$arm)) +
    geom_line(linewidth = 0.9) +
    scale_colour_manual(values = pal, name = NULL) +
    labs(title = title, x = "Days from TMA onset", y = ylab) + theme_ahus
  if (!is.null(hline))
    p <- p + geom_hline(yintercept = hline, linetype = "dashed",
                        colour = "grey40", linewidth = 0.4)
  if (logy) p <- p + scale_y_log10()
  p
}

ui <- navbarPage(
  title = "aHUS QSP (v2)",
  header = tags$head(tags$style(HTML(
    ".well{background:#f7f9fb} .nav-tabs{margin-bottom:8px}"))),

  tabPanel("Patient",
    sidebarLayout(
      sidebarPanel(width = 4,
        selectInput("geno", "Genotype / 유전형", .geno_choices, "CFH"),
        sliderInput("trig", "Trigger intensity (infection, pregnancy)",
                    0, 1, 0.9, 0.05),
        sliderInput("ktrg", "Trigger half-life (days)", 4, 25, 7, 1),
        sliderInput("wt", "Body weight (kg)", 5, 120, 70, 1),
        sliderInput("age", "Age (years)", 0.5, 80, 40, 0.5),
        selectInput("drug", "Treatment / 치료", .drug_choices, "ecu"),
        sliderInput("start", "Treatment started on day", 0, 60, 10, 1),
        sliderInput("days", "Simulate for (days)", 60, 730, 365, 5),
        checkboxInput("stop26", "Stop treatment at 6 months", FALSE),
        helpText("The untreated arm (red) is the same patient with no therapy.")
      ),
      mainPanel(width = 8,
        h4("Patient profile / 환자 프로파일"),
        tableOutput("profile"),
        plotOutput("overview", height = "430px"),
        verbatimTextOutput("summary_txt")
      ))),

  tabPanel("PK", fluidRow(
    column(6, plotOutput("pk_drug", height = "330px")),
    column(6, plotOutput("pk_block", height = "330px")),
    column(12, plotOutput("pk_free", height = "300px")),
    column(12, helpText(paste(
      "Eculizumab: 1-compartment with parallel linear and Michaelis-Menten",
      "elimination (Ter Avest 2023). Ravulizumab: linear, t1/2 ~50 d.",
      "Iptacopan: oral, t1/2 ~19 h. Free C5 is solved from tight 1:1 binding",
      "(Kd 0.12 nM), so ~58 mg/L of antibody is needed to titrate 395 nM C5."))))),

  tabPanel("Complement", fluidRow(
    column(6, plotOutput("c_c3b", height = "320px")),
    column(6, plotOutput("c_mac", height = "320px")),
    column(6, plotOutput("c_sc59", height = "320px")),
    column(6, plotOutput("c_c3", height = "320px")))),

  tabPanel("TMA & haematology", fluidRow(
    column(6, plotOutput("h_plt", height = "320px")),
    column(6, plotOutput("h_ldh", height = "320px")),
    column(6, plotOutput("h_hgb", height = "320px")),
    column(6, plotOutput("h_hpt", height = "320px")),
    column(6, plotOutput("h_sch", height = "320px")),
    column(6, plotOutput("h_endo", height = "320px")))),

  tabPanel("Kidney", fluidRow(
    column(6, plotOutput("k_gfr", height = "330px")),
    column(6, plotOutput("k_scr", height = "330px")),
    column(12, plotOutput("k_pools", height = "330px")),
    column(12, helpText(paste(
      "Renal injury has a fast component (resolves over weeks), a slow one",
      "(months) and irreversible scarring, which only accumulates while the",
      "kidney is severely injured AND microthrombosis continues."))))),

  tabPanel("Scenario comparison",
    sidebarLayout(
      sidebarPanel(width = 3,
        helpText("Eight pre-defined arms for the same CFH patient."),
        actionButton("run_sc", "Run scenarios", class = "btn-primary"),
        br(), br(),
        selectInput("sc_y", "Variable",
                    c("Platelets" = "PLT", "LDH (x ULN)" = "LDHX",
                      "eGFR" = "GFR", "Haemoglobin" = "HGB",
                      "sC5b-9" = "SC59", "C5 blockade (%)" = "C5BLOCK"))),
      mainPanel(width = 9,
        plotOutput("sc_plot", height = "430px"),
        tableOutput("sc_tab")))),

  tabPanel("Trial emulation",
    sidebarLayout(
      sidebarPanel(width = 3,
        selectInput("trial", "Trial",
          c("Fakhouri 2016 (adults, eculizumab)" = "FAKH16",
            "Legendre 2013 C08 (eculizumab)" = "C08",
            "Greenbaum 2016 (children, eculizumab)" = "GREEN16",
            "Rondeau 2020 (adults, ravulizumab)" = "ROND20",
            "Ariceta 2021 (children, ravulizumab)" = "ARIC21",
            "Natural history, adults" = "NATHX")),
        selectInput("tdrug", "Treatment", .drug_choices, "ecu"),
        sliderInput("tn", "Patients", 6, 40, 16, 2),
        actionButton("run_tr", "Run trial", class = "btn-primary"),
        helpText("Patients are sampled by genotype, screened against the trial",
                 "entry criteria, then treated after their own diagnostic delay.")),
      mainPanel(width = 9,
        plotOutput("tr_plot", height = "330px"),
        h4("Endpoints"), tableOutput("tr_tab"),
        h4("Population"), tableOutput("tr_pop")))),

  tabPanel("Calibration",
    fluidRow(column(12,
      h4("Calibration, held-out and structural checks"),
      helpText("From ahus_calibration.csv, written by ahus_validate()."),
      tableOutput("cal_sum"),
      plotOutput("cal_plot", height = "300px"),
      tableOutput("cal_tab")))),

  tabPanel("About", fluidRow(column(10, htmlOutput("about"))))
)

server <- function(input, output, session) {

  patient <- reactive({
    g <- ahus_genotypes()[[input$geno]]
    par <- ahus_params(input$geno, trigger = input$trig, wt = input$wt,
                       age = input$age,
                       extra = list(KTRG = round(log(2) / input$ktrg, 4)))
    par
  })

  sim <- reactive({
    par <- patient()
    days <- input$days
    wk <- if (input$stop26) 26 else max(1, ceiling((days - input$start) / 7))
    ecu <- rav <- ipt <- pex <- NULL
    if (input$drug == "ecu") ecu <- ahus_ecu_regimen(input$start, wk, input$wt)
    if (input$drug == "rav") rav <- ahus_rav_regimen(input$start, wk, input$wt)
    if (input$drug == "ipt") ipt <- ahus_ipt_regimen(input$start, wk)
    if (input$drug == "pex")
      pex <- ahus_pex_regimen(input$start + c(0:4, seq(7, wk * 7, by = 7)))
    tr <- ahus_run(par, ecu = ecu, rav = rav, ipt = ipt, pex = pex,
                   days = days, delta = 1)
    un <- ahus_run(par, days = days, delta = 1)
    tr$arm <- "Treated"; un$arm <- "Untreated"
    if (input$drug == "none") tr$arm <- "Untreated"
    d <- rbind(un, tr)
    d$arm <- factor(d$arm, levels = c("Untreated", "Treated"))
    d
  })

  output$profile <- renderTable({
    g <- ahus_genotypes()[[input$geno]]
    data.frame(
      Field = c("Genotype", "Factor H function", "MCP function",
                "Factor I function", "C3 gain of function",
                "Anti-factor-H antibody", "Weight (kg)", "Age (y)",
                "Normal GFR (mL/min/1.73m2)", "Treatment", "Start day"),
      Value = c(g$label, g$FH, g$MCP, g$CFI, g$C3GF,
                if (is.null(g$ABF0)) 0 else g$ABF0, input$wt, input$age,
                round(patient()$GFRN, 1),
                names(.drug_choices)[match(input$drug, .drug_choices)],
                input$start))
  })

  output$overview <- renderPlot({
    d <- sim()
    dd <- rbind(
      data.frame(time = d$time, arm = d$arm, value = d$PLT,
                 panel = "Platelets (10^9/L)"),
      data.frame(time = d$time, arm = d$arm, value = d$LDHX,
                 panel = "LDH (x ULN)"),
      data.frame(time = d$time, arm = d$arm, value = d$GFR,
                 panel = "eGFR (mL/min/1.73m2)"),
      data.frame(time = d$time, arm = d$arm, value = d$HGB,
                 panel = "Haemoglobin (g/dL)"))
    ref <- data.frame(panel = c("Platelets (10^9/L)", "LDH (x ULN)",
                                "eGFR (mL/min/1.73m2)", "Haemoglobin (g/dL)"),
                      y = c(150, 1, 15, 10))
    ggplot(dd, aes(.data$time, .data$value, colour = .data$arm)) +
      geom_line(linewidth = 0.9) +
      geom_hline(data = ref, aes(yintercept = .data$y), linetype = "dashed",
                 colour = "grey40", linewidth = 0.4) +
      facet_wrap(~panel, scales = "free_y") +
      scale_colour_manual(values = pal, name = NULL) +
      labs(x = "Days from TMA onset", y = NULL) + theme_ahus
  })

  output$summary_txt <- renderPrint({
    d <- sim()
    tr <- d[d$arm == "Treated", ]; un <- d[d$arm == "Untreated", ]
    if (!nrow(tr)) tr <- un
    f <- function(x) sprintf("%.1f", x)
    cat("Untreated : platelet nadir", f(min(un$PLT)), "x10^9/L | LDH peak",
        f(max(un$LDHX)), "x ULN | eGFR at end", f(tail(un$GFR, 1)),
        "| days with TMA", sum(un$TMA), "\n")
    if (input$drug != "none")
      cat("Treated   : platelet nadir", f(min(tr$PLT)), "x10^9/L | LDH peak",
          f(max(tr$LDHX)), "x ULN | eGFR at end", f(tail(tr$GFR, 1)),
          "| days with TMA", sum(tr$TMA), "\n")
  })

  output$pk_drug <- renderPlot({
    d <- sim()
    d <- d[d$arm == "Treated", ]
    if (!nrow(d))
      return(ggplot() + labs(title = "No drug given in this arm") + theme_ahus)
    dd <- rbind(
      data.frame(time = d$time, conc = d$CECU, arm = "Treated", drug = "Eculizumab"),
      data.frame(time = d$time, conc = d$CRAV, arm = "Treated", drug = "Ravulizumab"),
      data.frame(time = d$time, conc = d$CIPT, arm = "Treated", drug = "Iptacopan"))
    dd <- dd[dd$conc > 1e-6, ]
    if (!nrow(dd)) dd <- data.frame(time = 0, conc = NA, arm = "Treated", drug = "none")
    ggplot(dd, aes(.data$time, .data$conc, colour = .data$drug)) +
      geom_line(linewidth = 0.9) +
      geom_hline(yintercept = 50, linetype = "dashed", colour = "grey40") +
      labs(title = "Drug concentration", x = "Day", y = "mg/L", colour = NULL) +
      theme_ahus
  })
  output$pk_block <- renderPlot(
    lineplot(sim(), "C5BLOCK", "C5 blockade", "% of C5 bound", 99))
  output$pk_free <- renderPlot(
    lineplot(sim(), "C5FREE", "Free C5", "nM", 0))

  output$c_c3b <- renderPlot(lineplot(sim(), "C3B", "AP convertase (C3b)", "nM"))
  output$c_mac <- renderPlot(lineplot(sim(), "MAC", "Endothelial MAC burden",
                                      "fold of normal", 1))
  output$c_sc59 <- renderPlot(lineplot(sim(), "SC59", "sC5b-9", "ng/mL", 244))
  output$c_c3 <- renderPlot(lineplot(sim(), "C3", "Plasma C3", "nM", 6500))

  output$h_plt  <- renderPlot(lineplot(sim(), "PLT", "Platelets", "10^9/L", 150))
  output$h_ldh  <- renderPlot(lineplot(sim(), "LDH", "LDH", "U/L", 250))
  output$h_hgb  <- renderPlot(lineplot(sim(), "HGB", "Haemoglobin", "g/dL", c(7.5, 12)))
  output$h_hpt  <- renderPlot(lineplot(sim(), "HPT", "Haptoglobin", "g/L", 0.3))
  output$h_sch  <- renderPlot(lineplot(sim(), "SCH", "Schistocytes", "%", 1))
  output$h_endo <- renderPlot(lineplot(sim(), "ENDO", "Injured endothelium",
                                       "fraction"))

  output$k_gfr <- renderPlot(lineplot(sim(), "GFR", "eGFR", "mL/min/1.73m2",
                                      c(15, 60)))
  output$k_scr <- renderPlot(lineplot(sim(), "SCR", "Serum creatinine",
                                      "umol/L", 90))
  output$k_pools <- renderPlot({
    d <- sim()
    dd <- rbind(
      data.frame(time = d$time, arm = d$arm, value = d$FAC, pool = "Fast (weeks)"),
      data.frame(time = d$time, arm = d$arm, value = d$FAS, pool = "Slow (months)"),
      data.frame(time = d$time, arm = d$arm, value = d$FCH, pool = "Irreversible"))
    ggplot(dd, aes(.data$time, .data$value, colour = .data$pool,
                   linetype = .data$arm)) +
      geom_line(linewidth = 0.9) +
      labs(title = "Components of renal functional loss", x = "Day",
           y = "fraction of GFR lost", colour = NULL, linetype = NULL) +
      theme_ahus
  })

  scen <- eventReactive(input$run_sc, { ahus_scenarios(days = 365) },
                        ignoreNULL = FALSE)
  output$sc_plot <- renderPlot({
    d <- scen()
    ggplot(d, aes(.data$time, .data[[input$sc_y]], colour = .data$scenario)) +
      geom_line(linewidth = 0.8) +
      labs(title = "Scenario comparison", x = "Day", y = input$sc_y,
           colour = NULL) +
      theme_ahus + theme(legend.text = element_text(size = 8))
  })
  output$sc_tab <- renderTable(ahus_scenario_summary(scen()))

  trial <- eventReactive(input$run_tr, {
    pop <- ahus_trial_pop(input$trial, n = input$tn)
    sim <- ahus_run_trial(pop, drug = input$tdrug, weeks = 26)
    list(pop = pop, sim = sim, end = ahus_endpoints(sim))
  }, ignoreNULL = FALSE)

  output$tr_plot <- renderPlot({
    t <- trial()
    d <- t$sim
    ggplot(d, aes(.data$rel, .data$PLT, group = .data$id, colour = .data$geno)) +
      geom_line(alpha = 0.8) +
      geom_hline(yintercept = 150, linetype = "dashed", colour = "grey40") +
      labs(title = "Platelet count from the first dose", x = "Days on treatment",
           y = "10^9/L", colour = "Genotype") + theme_ahus
  })
  output$tr_tab <- renderTable({
    e <- trial()$end
    data.frame(
      Endpoint = c("Complete TMA response", "Platelet normalisation",
                   "LDH normalisation", "Creatinine fall >= 25 %",
                   "On dialysis at baseline", "Dialysis discontinued",
                   "Mean eGFR gain (mL/min)"),
      Value = c(sprintf("%.0f %%", 100 * mean(e$ctma)),
                sprintf("%.0f %%", 100 * mean(e$plt_norm)),
                sprintf("%.0f %%", 100 * mean(e$ldh_norm)),
                sprintf("%.0f %%", 100 * mean(e$scr25)),
                sprintf("%.0f %%", 100 * mean(e$dial_base)),
                sprintf("%.0f %%", 100 * mean(e$dial_base & !e$dial_end) /
                          max(1e-9, mean(e$dial_base))),
                sprintf("%.1f", mean(e$gfr_gain))))
  })
  output$tr_pop <- renderTable({
    p <- trial()$pop
    data.frame(Genotype = names(table(p$geno)),
               n = as.integer(table(p$geno)),
               `Median delay (d)` = as.numeric(tapply(p$lead, p$geno, median)),
               check.names = FALSE)
  })

  cal <- reactive({
    f <- file.path(.ahus_dir, "ahus_calibration.csv")
    if (file.exists(f)) utils::read.csv(f) else ahus_validate(write = FALSE,
                                                              quick = TRUE)
  })
  output$cal_sum <- renderTable({
    v <- cal()
    d <- as.data.frame(table(v$type, v$pass))
    names(d) <- c("Type", "Pass", "n")
    stats::reshape(d, idvar = "Type", timevar = "Pass", direction = "wide")
  })
  output$cal_plot <- renderPlot({
    v <- cal()
    v$ok <- ifelse(v$pass, "pass", "miss")
    ggplot(v, aes(x = .data$area, fill = .data$ok)) +
      geom_bar() +
      scale_fill_manual(values = c(pass = "#2E7D5B", miss = "#B0413E"),
                        name = NULL) +
      labs(title = "Checks by area", x = NULL, y = "checks") +
      theme_ahus + theme(axis.text.x = element_text(angle = 30, hjust = 1))
  })
  output$cal_tab <- renderTable({
    v <- cal()
    v$range <- paste(v$lower, "-", v$upper)
    v[, c("area", "target", "model", "range", "pass", "type", "source")]
  })

  output$about <- renderUI(HTML(paste0(
    "<h4>aHUS QSP model, version 2.0</h4>",
    "<p>24 ODE states in days: eculizumab (non-linear), ravulizumab and oral ",
    "iptacopan PK; C3/C3b alternative-pathway amplification with factor H, ",
    "MCP and factor I regulation; tight 1:1 anti-C5 binding; MAC deposition on ",
    "endothelium with a sublytic threshold set by surface regulators; ULVWF, ",
    "microthrombi, platelets, haemolysis, LDH, haptoglobin, schistocytes; and a ",
    "three-component renal module (fast, slow and irreversible loss).</p>",
    "<p>The healthy, fully regulated subject is an exact fixed point. A trigger ",
    "alone does not cause TMA in a normal subject, and a regulator defect alone ",
    "does not in MCP or no-variant patients: the two-hit requirement is a ",
    "property of the equations, not an assumption added afterwards.</p>",
    "<p>Calibrated against Legendre 2013, Fakhouri 2016, Greenbaum 2016, ",
    "Rondeau 2020, Ariceta 2021, Licht 2015, Fakhouri 2017/2021, Noris 2010, ",
    "Fremeaux-Bacchi 2013, Volokhina 2017, Ter Avest 2023 and Baltcheva 2026. ",
    "See <code>ahus_validation_report.md</code> and ",
    "<code>ahus_references.md</code>.</p>",
    "<p><b>This model is for research and teaching. It must not be used for ",
    "clinical decisions.</b></p>")))
}

shinyApp(ui, server)
