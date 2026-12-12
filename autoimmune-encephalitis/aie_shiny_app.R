## =============================================================================
## Anti-NMDA receptor encephalitis (AIE) — Shiny dashboard, v2
## 항NMDA 수용체 뇌염 인터랙티브 QSP 대시보드
##
## Sources aie_mrgsolve_model.R (single source of truth). v1 embedded a second,
## different deSolve copy of the model and needed shinydashboard, plotly, DT and
## deSolve; this app uses base shiny + ggplot2 only.
##
## Run:  shiny::runApp("aie_shiny_app.R")
##       Rscript -e 'shiny::runApp("aie_shiny_app.R", port = 8080)'
##
## Tabs: Patient · PK · Immunology & antibodies · Brain & clinical ·
##       Scenario comparison · Biomarkers · Cohort & calibration · About
## =============================================================================

library(shiny)
library(ggplot2)

.aie_app_dir <- local({
  f <- tryCatch(normalizePath(sys.frame(1)$ofile), error = function(e) NULL)
  if (!is.null(f)) dirname(f) else getwd()
})
if (!exists("aie_run")) {
  mf <- file.path(.aie_app_dir, "aie_mrgsolve_model.R")
  if (!file.exists(mf)) mf <- "aie_mrgsolve_model.R"
  source(mf, local = FALSE)
}

theme_aie <- theme_bw(base_size = 12) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 12))
pal <- c("Untreated" = "#B0413E", "Treated" = "#1F6FB2")

long <- function(d, vars, labels = vars) {
  do.call(rbind, lapply(seq_along(vars), function(i)
    data.frame(time = d$time, arm = d$arm, var = labels[i], value = d[[vars[i]]])))
}

ui <- fluidPage(
  titlePanel("Anti-NMDA receptor encephalitis — QSP model v2 (항NMDA 수용체 뇌염)"),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Patient"),
      selectInput("ptype", "Trigger", c("Idiopathic / post-infectious" = "idiopathic",
                                         "Ovarian teratoma" = "teratoma")),
      sliderInput("trg", "Trigger strength (TRG0)", 0.3, 2, 1, 0.1),
      sliderInput("ter", "Teratoma antigen load (TER0)", 0, 2, 1, 0.1),
      sliderInput("krec", "Intrathecal homing (K_REC)", 0.02, 0.2, 0.08, 0.01),
      sliderInput("rcns", "CNS B-cell expansion (R_CNS)", 0.2, 1.2, 0.6, 0.05),
      sliderInput("delay", "Diagnostic delay after onset (days)", 0, 90, 21, 1),
      h4("Treatment"),
      checkboxInput("mp", "IV methylprednisolone 1 g x5 + oral taper", TRUE),
      checkboxInput("ivig", "IVIG 2 g/kg over 5 days", TRUE),
      checkboxInput("pe", "Plasma exchange x5 (before IVIG)", FALSE),
      checkboxInput("resect", "Teratoma resection", TRUE),
      sliderInput("resect_d", "Resection, days after treatment start", 0, 120, 7, 1),
      selectInput("second", "Second line", c("None" = "none",
        "Rituximab 375 mg/m2 x4" = "rtx", "Rituximab 1 g x2" = "rtx1g",
        "Rituximab + cyclophosphamide" = "rtxcyc", "Cyclophosphamide monthly x6" = "cyc")),
      sliderInput("second_d", "Second line, days after treatment start", 0, 120, 28, 1),
      selectInput("third", "Escalation", c("None" = "none", "Tocilizumab 8 mg/kg q4w x6" = "tcz",
                                          "Bortezomib 1.3 mg/m2, 2 cycles" = "btz")),
      sliderInput("third_d", "Escalation, days after treatment start", 0, 180, 56, 1),
      sliderInput("days", "Simulation length (days)", 180, 1095, 730, 5)
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("Patient",
          br(), tableOutput("profile"), plotOutput("p_overview", height = 380),
          helpText("Untreated = same patient without any therapy. Day 0 = antigen trigger; onset = first day the continuous mRS reaches 2.")),
        tabPanel("PK",
          plotOutput("p_pk", height = 520), tableOutput("pk_tab")),
        tabPanel("Immunology & antibodies",
          plotOutput("p_bcell", height = 330), plotOutput("p_ab", height = 330)),
        tabPanel("Brain & clinical",
          plotOutput("p_brain", height = 330), plotOutput("p_clin", height = 330),
          tableOutput("clin_tab")),
        tabPanel("Scenario comparison",
          br(), actionButton("run_sc", "Run the 11 reference scenarios"),
          plotOutput("p_sc", height = 420), tableOutput("sc_tab")),
        tabPanel("Biomarkers",
          plotOutput("p_bio", height = 460), tableOutput("bio_tab")),
        tabPanel("Cohort & calibration",
          br(), actionButton("run_cal", "Run validation (virtual cohort, ~20 s)"),
          tableOutput("cal_sum"), plotOutput("p_cohort", height = 320), tableOutput("cal_tab")),
        tabPanel("About",
          br(),
          p("Mechanism: antigen (ovarian teratoma or a transient trigger) drives autoreactive B cells to plasmablasts and long-lived plasma cells (serum anti-GluN1 IgG) and, through CXCL13-dependent homing and local expansion, to intrathecal B cells and plasma cells that make most of the CSF antibody. CSF antibody cross-links and internalises surface NMDA receptors (reversible); receptor loss drives circuit dysfunction, and prolonged severe dysfunction adds slowly reversible and irreversible injury. Severity maps to a continuous mRS (0-5) and CASE (0-27)."),
          p("Drugs: methylprednisolone/prednisone (effect compartment), IVIG (FcRn-saturable IgG catabolism plus Fc immunomodulation), plasma exchange (removes plasma IgG, antibody and therapeutic antibodies), rituximab (CD20+ depletion; limited CNS penetration), cyclophosphamide (proliferating lymphocytes), tocilizumab (IL-6R occupancy: plasmablast differentiation and plasma-cell survival), bortezomib (plasma-cell kill, poor CNS penetration) and teratoma resection."),
          p("See README.md, aie_validation_report.md and aie_calibration.csv for sources, checks and known misses. Research and teaching use only; not for clinical decisions.")))
    )
  )
)

server <- function(input, output, session) {

  par_r <- reactive({
    ter <- if (input$ptype == "teratoma") input$ter else 0
    trg <- if (input$ptype == "teratoma") 0.3 * input$trg else input$trg
    list(TER0 = ter, TRG0 = trg, K_REC = input$krec, R_CNS = input$rcns, K_TRG = 0.02)
  })

  nat <- reactive(aie_run(par_r(), end = input$days))
  t0_r <- reactive({
    on <- aie_onset(nat())
    if (is.na(on)) on <- 30
    on + input$delay
  })

  ev_r <- reactive({
    t0 <- t0_r()
    sec <- switch(input$second,
      none = NULL, rtx = aie_rtx(t0 + input$second_d),
      rtx1g = aie_rtx(t0 + input$second_d, "1gx2"),
      rtxcyc = .cmb(list(aie_rtx(t0 + input$second_d), aie_cyc(t0 + input$second_d))),
      cyc = aie_cyc(t0 + input$second_d))
    thr <- switch(input$third, none = NULL, tcz = aie_tcz(t0 + input$third_d),
                  btz = aie_btz(t0 + input$third_d))
    .cmb(list(
      if (input$mp) .cmb(list(aie_mp(t0), aie_pred(t0 + 5))),
      if (input$ivig) aie_ivig(t0 + if (input$pe) 10 else 0),
      if (input$pe) aie_pe(t0),
      if (input$resect && input$ptype == "teratoma") aie_resect(t0 + input$resect_d),
      sec, thr))
  })

  sim <- reactive({
    tr <- aie_run(par_r(), ev_r(), end = input$days)
    nt <- nat()
    tr$arm <- "Treated"; nt$arm <- "Untreated"
    rbind(nt, tr)
  })
  trt <- reactive(subset(sim(), arm == "Treated"))

  vline <- function() geom_vline(xintercept = t0_r(), linetype = "dashed", colour = "grey40")

  output$profile <- renderTable({
    s <- sim(); u <- subset(s, arm == "Untreated"); t <- trt()
    f <- function(d, v, tt) approx(d$time, d[[v]], tt, rule = 2)$y
    on <- aie_onset(u); t0 <- t0_r()
    data.frame(
      Item = c("Symptom onset (day, mRS >= 2)", "Treatment start (day)",
               "Peak mRS, untreated / treated", "mRS at 12 months after onset, untreated / treated",
               "CSF titre at treatment start", "Serum titre at treatment start",
               "Surface NMDAR at treatment start (%)", "CSF CXCL13 at treatment start (pg/mL)"),
      Value = c(sprintf("%.0f", on), sprintf("%.0f", t0),
                sprintf("%.1f / %.1f", max(u$mRS), max(t$mRS)),
                sprintf("%.1f / %.1f", f(u, "mRS", on + 365), f(t, "mRS", on + 365)),
                sprintf("1:%.0f", f(t, "C_TIT", t0)), sprintf("1:%.0f", f(t, "S_TIT", t0)),
                sprintf("%.0f", f(t, "NMDAR", t0)), sprintf("%.1f", f(t, "CXCL13", t0))))
  })

  output$p_overview <- renderPlot({
    ggplot(sim(), aes(time, mRS, colour = arm)) + geom_line(linewidth = 1) + vline() +
      geom_hline(yintercept = 2, linetype = "dotted") + scale_colour_manual(values = pal) +
      labs(title = "Continuous modified Rankin Scale", x = "Day", y = "mRS", colour = NULL) + theme_aie
  })

  output$p_pk <- renderPlot({
    d <- trt()
    l <- long(d, c("C_MP", "EFF_GC", "C_IGG", "C_RTX", "C_TCZ", "C_CYC"),
              c("Methylprednisolone (mg/L)", "Steroid genomic effect (0-1)", "Total IgG (g/L)",
                "Rituximab (mg/L)", "Tocilizumab (mg/L)", "Cyclophosphamide (mg/L)"))
    ggplot(l, aes(time, value)) + geom_line(colour = "#1F6FB2") + vline() +
      facet_wrap(~var, scales = "free_y", ncol = 2) +
      labs(title = "Drug exposure", x = "Day", y = NULL) + theme_aie
  })

  output$pk_tab <- renderTable({
    d <- trt()
    data.frame(Drug = c("Methylprednisolone", "Total IgG", "Rituximab", "Tocilizumab", "Cyclophosphamide"),
               Cmax = signif(c(max(d$C_MP), max(d$C_IGG), max(d$C_RTX), max(d$C_TCZ), max(d$C_CYC)), 3),
               Unit = c("mg/L", "g/L", "mg/L", "mg/L", "mg/L"))
  })

  output$p_bcell <- renderPlot({
    l <- long(sim(), c("CD19", "BA", "PB", "LLPC", "BC", "PCS", "PCL"),
              c("CD19 B cells (/uL)", "Activated/GC B", "Plasmablasts", "Long-lived plasma cells",
                "CNS B cells", "CNS short-lived ASC", "CNS long-lived plasma cells"))
    ggplot(l, aes(time, value, colour = arm)) + geom_line() + vline() +
      facet_wrap(~var, scales = "free_y", ncol = 4) + scale_colour_manual(values = pal) +
      labs(title = "B-cell lineage (relative units)", x = "Day", y = NULL, colour = NULL) + theme_aie
  })

  output$p_ab <- renderPlot({
    l <- long(sim(), c("S_TIT", "C_TIT", "CSF_SER"),
              c("Serum titre", "CSF titre", "CSF:serum ratio"))
    ggplot(l, aes(time, value, colour = arm)) + geom_line(linewidth = 0.9) + vline() +
      facet_wrap(~var, scales = "free_y") + scale_colour_manual(values = pal) +
      labs(title = "Anti-GluN1 IgG", x = "Day", y = NULL, colour = NULL) + theme_aie
  })

  output$p_brain <- renderPlot({
    l <- long(sim(), c("NMDAR", "NDYS", "INJ", "INJP"),
              c("Surface NMDAR (%)", "Circuit dysfunction", "Reversible injury", "Irreversible injury"))
    ggplot(l, aes(time, value, colour = arm)) + geom_line(linewidth = 0.9) + vline() +
      facet_wrap(~var, scales = "free_y", ncol = 4) + scale_colour_manual(values = pal) +
      labs(title = "Brain", x = "Day", y = NULL, colour = NULL) + theme_aie
  })

  output$p_clin <- renderPlot({
    l <- long(sim(), c("mRS", "CASE"), c("mRS (0-5)", "CASE score (0-27)"))
    ggplot(l, aes(time, value, colour = arm)) + geom_line(linewidth = 1) + vline() +
      facet_wrap(~var, scales = "free_y") + scale_colour_manual(values = pal) +
      labs(title = "Clinical endpoints", x = "Day", y = NULL, colour = NULL) + theme_aie
  })

  output$clin_tab <- renderTable({
    d <- trt(); t0 <- t0_r()
    f <- function(tt) approx(d$time, d$mRS, tt, rule = 2)$y
    g <- d$time[d$time >= t0 & d$mRS <= 2]
    data.frame(
      Endpoint = c("mRS 4 weeks after treatment start", "Improved >= 1 grade within 4 weeks",
                   "Days from treatment start to mRS <= 2", "mRS at 24 months after onset"),
      Value = c(sprintf("%.2f", f(t0 + 28)),
                ifelse(round(f(t0 + 28)) <= round(max(d$mRS[d$time >= t0 & d$time <= t0 + 28])) - 1, "yes", "no"),
                if (length(g)) sprintf("%.0f", g[1] - t0) else "not reached",
                sprintf("%.2f", f(aie_onset(nat()) + 730))))
  })

  sc <- eventReactive(input$run_sc, aie_scenarios(days = 730, delta = 2), ignoreNULL = FALSE)
  output$p_sc <- renderPlot({
    d <- sc()
    ggplot(d, aes(time, mRS, colour = factor(sid))) + geom_line() +
      scale_colour_discrete(labels = aie_scenario_defs()$scenario, name = NULL) +
      labs(title = "Reference scenarios (harder-than-median patient)", x = "Day", y = "mRS") +
      theme_aie + theme(legend.position = "right")
  })
  output$sc_tab <- renderTable(aie_scenario_summary(sc()))

  output$p_bio <- renderPlot({
    l <- long(sim(), c("CXCL13", "IL6C", "WBC", "QALB"),
              c("CSF CXCL13 (pg/mL)", "CSF IL-6 (pg/mL)", "CSF white cells (/uL)", "Albumin quotient (x10^-3)"))
    ggplot(l, aes(time, value, colour = arm)) + geom_line(linewidth = 0.9) + vline() +
      facet_wrap(~var, scales = "free_y") + scale_colour_manual(values = pal) +
      labs(title = "CSF biomarkers", x = "Day", y = NULL, colour = NULL) + theme_aie
  })
  output$bio_tab <- renderTable({
    d <- trt(); t0 <- t0_r()
    f <- function(v, tt) approx(d$time, d[[v]], tt, rule = 2)$y
    tt <- t0 + c(0, 28, 91, 182, 365)
    data.frame(Day_after_start = c(0, 28, 91, 182, 365),
               CSF_titre = round(f("C_TIT", tt)), Serum_titre = round(f("S_TIT", tt)),
               CXCL13 = round(f("CXCL13", tt), 1), CSF_WBC = round(f("WBC", tt), 1),
               CD19 = round(f("CD19", tt)))
  })

  cal <- eventReactive(input$run_cal, {
    f <- file.path(.aie_app_dir, "aie_calibration.csv")
    if (input$run_cal == 0 && file.exists(f)) utils::read.csv(f) else aie_validate(write = FALSE, n = 200)
  }, ignoreNULL = FALSE)
  output$cal_sum <- renderTable({
    v <- cal()
    data.frame(Type = c("structural", "fitted", "held-out", "falsifier", "all"),
               Pass = c(sapply(c("structural", "fitted", "held-out", "falsifier"),
                               function(t) sum(v$pass[v$type == t])), sum(v$pass)),
               Total = c(sapply(c("structural", "fitted", "held-out", "falsifier"),
                                function(t) sum(v$type == t)), nrow(v)))
  })
  output$p_cohort <- renderPlot({
    v <- cal()
    v$rel <- with(v, ifelse(upper > lower, (model - lower) / (upper - lower), 0.5))
    v$rel <- pmin(pmax(v$rel, -0.5), 1.5)
    ggplot(v, aes(rel, reorder(substr(target, 1, 60), rel), colour = pass)) + geom_point() +
      geom_vline(xintercept = c(0, 1), linetype = "dashed") +
      scale_colour_manual(values = c("TRUE" = "#1F6FB2", "FALSE" = "#B0413E")) +
      labs(title = "Position of each check inside its acceptance band (0 = lower, 1 = upper)",
           x = NULL, y = NULL) + theme_aie + theme(axis.text.y = element_text(size = 6))
  })
  output$cal_tab <- renderTable(cal()[, c("area", "target", "model", "lower", "upper", "pass", "type", "source")])
}

shinyApp(ui, server)
