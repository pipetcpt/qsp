## =============================================================================
## Type 1 autoimmune pancreatitis (AIP) — Shiny dashboard, v2
## 1형 자가면역 췌장염 인터랙티브 QSP 대시보드
##
## Sources aip_mrgsolve_model.R (single source of truth). v1 embedded its own
## copy of the equations and needed shinydashboard, plotly, DT and deSolve.
## This app uses base shiny + ggplot2.
##
## Run:  shiny::runApp("aip_shiny_app.R")
##       Rscript -e 'shiny::runApp("aip_shiny_app.R", port = 8080)'
##
## Tabs: Patient · PK · Immunology (PD) · Pancreas & bile duct · Clinical
##       endpoints · Scenario comparison · Biomarkers · Cohort & calibration · About
## =============================================================================

library(shiny)
library(ggplot2)

.aip_app_dir <- local({
  f <- tryCatch(normalizePath(sys.frame(1)$ofile), error = function(e) NULL)
  if (!is.null(f)) dirname(f) else getwd()
})
if (!exists("aip_run")) {
  mf <- file.path(.aip_app_dir, "aip_mrgsolve_model.R")
  if (!file.exists(mf)) mf <- "aip_mrgsolve_model.R"
  source(mf, local = FALSE)
}

theme_aip <- theme_bw(base_size = 12) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 12))
pal <- c("Untreated" = "#B0413E", "Treated" = "#1F6FB2")

long <- function(d, vars, labels = vars) {
  do.call(rbind, lapply(seq_along(vars), function(i)
    data.frame(time = d$time, arm = d$arm, var = labels[i], value = d[[vars[i]]])))
}

ui <- fluidPage(
  titlePanel("Type 1 autoimmune pancreatitis — QSP model v2 (1형 자가면역 췌장염)"),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Patient"),
      sliderInput("wt", "Body weight (kg)", 40, 120, 65, 1),
      sliderInput("drv", "Autoreactive drive (DRV)", 0.8, 1.6, 1, 0.01),
      sliderInput("th", "Activation threshold TH (low = relapse-prone)", 0.03, 0.6, 0.2, 0.01),
      sliderInput("wb", "B-cell dependence of T-cell activation (WB)", 0, 1, 0.8, 0.05),
      sliderInput("binv", "Bile-duct involvement (IgG4-SC; 0 = none)", 0, 2, 1, 0.05),
      sliderInput("gi", "IgG4 gain (low = seronegative)", 0.1, 3, 1, 0.05),
      sliderInput("fib", "Fibrosis at diagnosis (fraction)", 0.02, 0.6, 0.15, 0.01),
      sliderInput("bres", "Beta-cell reserve (< 0.75: pre-existing diabetes)", 0.4, 1.15, 1, 0.01),
      sliderInput("gs", "Steroid insensitivity (EC50 x)", 0.3, 6, 1, 0.1),
      selectInput("tpmt", "TPMT genotype", c("Wild type" = 1, "Heterozygous" = 0.5, "Deficient" = 0.05)),
      h4("Treatment"),
      selectInput("gc", "Glucocorticoid", c("Prednisolone 0.6 mg/kg -> taper (Japanese consensus)" = "jp",
                                             "Prednisolone 20 mg -> taper (low dose, Buijs 2014)" = "low",
                                             "8-week taper to zero (MITIGATE)" = "short",
                                             "None" = "none")),
      sliderInput("maint", "Maintenance prednisolone (mg/day)", 0, 10, 5, 2.5),
      sliderInput("gc_stop", "Stop glucocorticoid at (day; 0 = never)", 0, 1095, 0, 7),
      checkboxInput("aza", "Azathioprine", FALSE),
      sliderInput("aza_mgkg", "Azathioprine (mg/kg/day)", 0.5, 2.5, 2, 0.25),
      sliderInput("aza_d", "Azathioprine start (day)", 0, 730, 14, 7),
      selectInput("bcd", "B-cell depletion", c("None" = "none", "Rituximab 1 g x2" = "rtx",
                                               "Rituximab induction + 650 mg q3 mo for 2 y" = "rtxm",
                                               "Inebilizumab 300 mg d1, d15, wk 26" = "ineb")),
      sliderInput("bcd_d", "B-cell depletion start (day)", 0, 730, 0, 7),
      sliderInput("days", "Simulation length (days)", 182, 1825, 1095, 7)
    ),
    mainPanel(width = 9,
      tabsetPanel(
        tabPanel("Patient",
          fluidRow(column(5, h4("Untreated state at diagnosis"), tableOutput("profile")),
                   column(7, plotOutput("p_overview", height = 380)))),
        tabPanel("PK",
          p("Oral drugs are simulated as once-daily doses for the first 14 days to show the PK profile ",
            "(the disease simulations use daily-average input)."),
          plotOutput("p_pk", height = 460), tableOutput("pk_tab")),
        tabPanel("Immunology (PD)",
          plotOutput("p_imm", height = 460), plotOutput("p_drug", height = 300)),
        tabPanel("Pancreas & bile duct",
          plotOutput("p_panc", height = 420), plotOutput("p_endo", height = 300)),
        tabPanel("Clinical endpoints",
          p("Remission: pancreatic and bile-duct inflammation < 0.3 and bilirubin < 1.2 mg/dL. ",
            "Relapse: after remission, inflammation in either organ above 0.5."),
          tableOutput("clin_tab"), plotOutput("p_resp", height = 260)),
        tabPanel("Scenario comparison",
          actionButton("run_sc", "Run the 10 reference scenarios (3 years)"),
          plotOutput("p_sc", height = 430), tableOutput("sc_tab")),
        tabPanel("Biomarkers",
          plotOutput("p_bio", height = 460), tableOutput("bio_tab")),
        tabPanel("Cohort & calibration",
          p("Runs the full calibration suite (virtual population of 400 patients, ~25 s)."),
          actionButton("run_cal", "Run calibration"),
          tableOutput("cal_sum"), plotOutput("p_cal", height = 700), tableOutput("cal_tab")),
        tabPanel("About",
          h4("Model"),
          p("24 ODE states in days: prednisolone with an effect compartment, azathioprine -> 6-MP -> RBC 6-TGN with ",
            "TPMT-dependent partitioning, rituximab (anti-CD20) and inebilizumab (anti-CD19) 2-compartment PK; ",
            "autoreactive CD4 T cells (Tfh2 + cytotoxic CD4, bistable expansion that needs B cells as antigen-presenting cells), ",
            "a memory reservoir (memory B + T cells) that reseeds them, CD20+ B cells, CD19-low plasmablasts, long-lived ",
            "plasma cells, serum IgG4, pancreatic and bile-duct inflammation, bilirubin, activated stellate cells, fibrosis, ",
            "acinar mass (faecal elastase-1), beta-cell function and HbA1c."),
          p("See README.md, aip_validation_report.md and aip_calibration.csv for sources, checks and limitations. ",
            "Research and teaching use only; not for clinical decisions.")))
    )
  )
)

server <- function(input, output, session) {

  par_r <- reactive({
    p <- aip_ref_par()
    p$WT <- input$wt; p$DRV <- input$drv; p$TH <- input$th; p$WB <- input$wb; p$BINV <- input$binv
    p$GI <- input$gi; p$BRES <- input$bres; p$GS <- input$gs; p$TPMT <- as.numeric(input$tpmt)
    p
  })
  x0_r <- reactive(aip_steady(par_r(), fib = input$fib))

  ev_fun <- function(bolus_days = 0) {
    end <- input$days
    gstop <- if (input$gc_stop > 0) input$gc_stop else end
    b <- bolus_days > 0
    if (b) gstop <- min(gstop, bolus_days)
    start <- round(0.6 * input$wt / 5) * 5
    gc <- switch(input$gc,
      jp    = aip_pred(0, "jp", gstop, input$maint, start = start, bolus = b),
      low   = aip_pred(0, "low", gstop, input$maint, bolus = b),
      short = aip_pred(0, "short", min(gstop, 56), bolus = b),
      none  = NULL)
    az <- NULL
    if (input$aza) {
      len <- (if (b) bolus_days else end) - input$aza_d
      if (len > 0) az <- aip_aza(input$aza_d, input$aza_mgkg, input$wt, len, bolus = b)
    }
    bd <- if (!b || input$bcd_d <= bolus_days) switch(input$bcd,
      none = NULL,
      rtx  = aip_rtx(input$bcd_d),
      rtxm = .cmb(list(aip_rtx(input$bcd_d, 650, 4, 7), aip_rtx_maint(input$bcd_d + 21))),
      ineb = aip_ineb(input$bcd_d)) else NULL
    .cmb(list(gc, az, bd))
  }

  sims <- reactive({
    u <- aip_run(par_r(), init = x0_r(), end = input$days, delta = 1); u$arm <- "Untreated"
    t <- aip_run(par_r(), events = ev_fun(), init = x0_r(), end = input$days, delta = 1); t$arm <- "Treated"
    rbind(u, t)
  })
  trt <- reactive({ s <- sims(); s[s$arm == "Treated", ] })

  output$profile <- renderTable({
    u <- sims(); u <- u[u$arm == "Untreated", ][1, ]
    data.frame(Item = c("Serum IgG4 (mg/dL)", "Plasmablasts (cells/mL)", "Pancreatic inflammation (rel.)",
                        "Bile-duct inflammation (rel.)", "Bilirubin (mg/dL)", "Faecal elastase-1 (ug/g)",
                        "HbA1c (%)", "Fibrosis (fraction)", "Acinar mass (%)", "Beta-cell function (%)"),
               Value = c(sprintf("%.0f (%.1f x ULN)", u$IG4, u$IG4_X), sprintf("%.0f", u$PB), sprintf("%.2f", u$INF),
                         sprintf("%.2f", u$BD), sprintf("%.1f", u$BILI), sprintf("%.0f", u$FE1), sprintf("%.1f", u$HBA),
                         sprintf("%.2f", u$FIB), sprintf("%.0f", 100 * u$ACI), sprintf("%.0f", 100 * u$BET)))
  })
  output$p_overview <- renderPlot({
    d <- long(sims(), c("IG4", "INF", "BILI", "FE1"), c("Serum IgG4 (mg/dL)", "Pancreatic inflammation",
                                                     "Bilirubin (mg/dL)", "Faecal elastase-1 (ug/g)"))
    ggplot(d, aes(time, value, colour = arm)) + geom_line(linewidth = 0.9) + facet_wrap(~var, scales = "free_y") +
      scale_colour_manual(values = pal) + labs(x = "Day", y = NULL, colour = NULL) + theme_aip
  })

  pk_r <- reactive({
    e <- ev_fun(bolus_days = 14)
    if (is.null(e)) return(NULL)
    aip_run(par_r(), events = e, init = x0_r(), end = 28, delta = 1 / 24)
  })
  output$p_pk <- renderPlot({
    s <- pk_r(); validate(need(!is.null(s), "No drug selected."))
    s$arm <- "Treated"
    d <- long(s, c("C_PRED", "GCE", "TGN", "C_RTX", "C_INEB", "BN"),
              c("Prednisolone (mg/L)", "GC effect compartment (mg/L)", "RBC 6-TGN (pmol/8e8)",
                "Rituximab (mg/L)", "Inebilizumab (mg/L)", "CD20+ B cells (% normal)"))
    ggplot(d, aes(time, value)) + geom_line(colour = pal["Treated"]) + facet_wrap(~var, scales = "free_y", ncol = 3) +
      labs(x = "Day", y = NULL) + theme_aip
  })
  output$pk_tab <- renderTable({
    s <- trt()
    data.frame(Quantity = c("GC effect compartment (mg/L)", "RBC 6-TGN (pmol/8e8)", "Rituximab (mg/L)", "Inebilizumab (mg/L)"),
               Max = signif(c(max(s$GCE), max(s$TGN), max(s$C_RTX), max(s$C_INEB)), 3),
               `Value at end` = signif(c(tail(s$GCE, 1), tail(s$TGN, 1), tail(s$C_RTX, 1), tail(s$C_INEB, 1)), 3),
               check.names = FALSE)
  })

  output$p_imm <- renderPlot({
    d <- long(sims(), c("AT", "TM", "BN", "PB", "LL", "IG4"),
              c("Autoreactive CD4 T cells", "Memory reservoir", "CD20+ B cells (% normal)",
                "Plasmablasts (cells/mL)", "Long-lived plasma cells", "Serum IgG4 (mg/dL)"))
    ggplot(d, aes(time, value, colour = arm)) + geom_line() + facet_wrap(~var, scales = "free_y", ncol = 3) +
      scale_colour_manual(values = pal) + labs(x = "Day", y = NULL, colour = NULL) + theme_aip
  })
  output$p_drug <- renderPlot({
    s <- trt()
    d <- rbind(data.frame(time = s$time, var = "Glucocorticoid: immunosuppression", value = s$E_GC),
               data.frame(time = s$time, var = "Glucocorticoid: anti-inflammatory", value = s$E_INFL),
               data.frame(time = s$time, var = "6-TGN", value = s$E_AZA),
               data.frame(time = s$time, var = "Combined inhibition of T-cell expansion", value = s$SUPPR))
    ggplot(d, aes(time, value, colour = var)) + geom_line() + labs(x = "Day", y = "Effect (0-1)", colour = NULL) + theme_aip
  })

  output$p_panc <- renderPlot({
    d <- long(sims(), c("INF", "BD", "BILI", "PSC", "FIB", "ACI"),
              c("Pancreatic inflammation", "Bile-duct inflammation", "Bilirubin (mg/dL)",
                "Activated stellate cells", "Fibrosis (fraction)", "Acinar mass (fraction)"))
    ggplot(d, aes(time, value, colour = arm)) + geom_line() + facet_wrap(~var, scales = "free_y", ncol = 3) +
      scale_colour_manual(values = pal) + labs(x = "Day", y = NULL, colour = NULL) + theme_aip
  })
  output$p_endo <- renderPlot({
    d <- long(sims(), c("FE1", "BET", "HBA"), c("Faecal elastase-1 (ug/g)", "Beta-cell function", "HbA1c (%)"))
    ggplot(d, aes(time, value, colour = arm)) + geom_line() + facet_wrap(~var, scales = "free_y") +
      scale_colour_manual(values = pal) + labs(x = "Day", y = NULL, colour = NULL) + theme_aip
  })

  output$clin_tab <- renderTable({
    s <- trt(); at <- function(t) which.min(abs(s$time - t))
    tt <- c(14, 28, 84, 182, 365, 730, 1095, 1825); tt <- tt[tt <= input$days]
    i <- sapply(tt, at)
    data.frame(Day = tt, `Pancreatic inflammation` = round(s$INF[i], 2), `Bile duct` = round(s$BD[i], 2),
               `Bilirubin` = round(s$BILI[i], 1), `IgG4` = round(s$IG4[i]),
               Remission = ifelse(s$REM[i] == 1, "yes", "no"), `FE-1` = round(s$FE1[i]),
               HbA1c = round(s$HBA[i], 1), Diabetes = ifelse(s$DM[i] == 1, "yes", "no"), check.names = FALSE)
  })
  output$p_resp <- renderPlot({
    s <- trt()
    ggplot(s, aes(time, REM)) + geom_step(colour = pal["Treated"]) +
      scale_y_continuous(breaks = 0:1, labels = c("no", "yes")) +
      labs(x = "Day", y = "Remission") + theme_aip
  })

  sc <- eventReactive(input$run_sc, aip_scenarios(end = 1095, delta = 3))
  output$p_sc <- renderPlot({
    s <- sc()
    ggplot(s, aes(time, INF, colour = factor(sid))) + geom_line() + geom_hline(yintercept = 0.5, linetype = "dashed") +
      labs(x = "Day", y = "Pancreatic inflammation (relapse threshold dashed)", colour = "Scenario") + theme_aip
  })
  output$sc_tab <- renderTable(aip_scenario_summary(sc())[, c("sid", "scenario", "IgG4_0", "IgG4_m3", "IgG4_m12", "PB_m3",
                                                              "Bili_w4", "first_remission_day", "relapse_day", "INF_m36",
                                                              "FE1_m6", "HbA1c_m12", "Fib_m36", "Bcell_m6")])

  output$p_bio <- renderPlot({
    d <- long(sims(), c("IG4", "PB", "BN", "BILI", "FE1", "HBA"),
              c("Serum IgG4 (mg/dL)", "Plasmablasts (cells/mL)", "CD20+ B cells (% normal)", "Bilirubin (mg/dL)",
                "Faecal elastase-1 (ug/g)", "HbA1c (%)"))
    ggplot(d, aes(time, value, colour = arm)) + geom_line() + facet_wrap(~var, scales = "free_y", ncol = 3) +
      scale_colour_manual(values = pal) + labs(x = "Day", y = NULL, colour = NULL) + theme_aip
  })
  output$bio_tab <- renderTable({
    s <- trt(); at <- function(t) which.min(abs(s$time - t)); tt <- c(0, 28, 91, 182, 365); tt <- tt[tt <= input$days]
    i <- sapply(tt, at)
    data.frame(Day = tt, `IgG4 x ULN` = round(s$IG4_X[i], 2), `Plasmablasts` = round(s$PB[i]),
               `B cells (%)` = round(s$BN[i]), `6-TGN` = round(s$TGN[i]), `GC effect` = round(s$GCSE[i], 2),
               `Memory reservoir` = round(s$TM[i], 2), check.names = FALSE)
  })

  cal <- eventReactive(input$run_cal, aip_validate(write = FALSE))
  output$cal_sum <- renderTable({
    ck <- cal()$checks
    ty <- c("structural", "fitted", "held-out", "falsifier")
    data.frame(Type = c(ty, "all"),
               Pass = c(sapply(ty, function(t) sum(ck$pass[ck$type == t])), sum(ck$pass)),
               Total = c(sapply(ty, function(t) sum(ck$type == t)), nrow(ck)))
  })
  output$p_cal <- renderPlot({
    ck <- cal()$checks; ck <- ck[grepl("Cohort", ck$area), ]
    ck$lab <- substr(ck$target, 1, 70)
    ggplot(ck, aes(y = lab)) + geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.3, colour = "grey50") +
      geom_point(aes(x = model, colour = pass), size = 2) + facet_wrap(~area, scales = "free", ncol = 3) +
      scale_colour_manual(values = c(`TRUE` = "#1F6FB2", `FALSE` = "#B0413E")) +
      labs(x = "Model vs accepted range", y = NULL, colour = "Pass") + theme_aip + theme(axis.text.y = element_text(size = 7))
  })
  output$cal_tab <- renderTable(cal()$checks)
}

shinyApp(ui, server)
