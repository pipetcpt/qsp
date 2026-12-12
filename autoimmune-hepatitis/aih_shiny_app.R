## =============================================================================
## Autoimmune hepatitis (AIH) — Shiny dashboard, v2
## 자가면역 간염 인터랙티브 QSP 대시보드
##
## Sources aih_mrgsolve_model.R (single source of truth). v1 embedded its own
## simplified deSolve copy of the model (different equations from the mrgsolve
## file) and needed shinydashboard, plotly, DT and deSolve. This app uses base
## shiny + ggplot2.
##
## Run:  shiny::runApp("aih_shiny_app.R")
##       Rscript -e 'shiny::runApp("aih_shiny_app.R", port = 8080)'
##
## Tabs: Patient · PK · Immunology · Liver & fibrosis · Clinical endpoints ·
##       Scenario comparison · Biomarkers · Cohort & calibration · About
## =============================================================================

library(shiny)
library(ggplot2)

.aih_app_dir <- local({
  f <- tryCatch(normalizePath(sys.frame(1)$ofile), error = function(e) NULL)
  if (!is.null(f)) dirname(f) else getwd()
})
if (!exists("aih_run")) {
  mf <- file.path(.aih_app_dir, "aih_mrgsolve_model.R")
  if (!file.exists(mf)) mf <- "aih_mrgsolve_model.R"
  source(mf, local = FALSE)
}

theme_aih <- theme_bw(base_size = 12) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 12))
pal <- c("Untreated" = "#B0413E", "Treated" = "#1F6FB2")

long <- function(d, vars, labels = vars) {
  do.call(rbind, lapply(seq_along(vars), function(i)
    data.frame(time = d$time, arm = d$arm, var = labels[i], value = d[[vars[i]]])))
}

ui <- fluidPage(
  titlePanel("Autoimmune hepatitis — QSP model v2 (자가면역 간염)"),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Patient"),
      sliderInput("wt", "Body weight (kg)", 40, 120, 70, 1),
      sliderInput("drv", "Autoreactive drive (DRV)", 0.75, 1.6, 1, 0.01),
      sliderInput("fib", "Fibrosis stage at diagnosis (0-4)", 0, 4.4, 2, 0.1),
      sliderInput("gs", "Steroid insensitivity (EC50 x)", 0.3, 6, 1, 0.1),
      sliderInput("as", "6-TGN insensitivity (EC50 x)", 0.3, 4, 1, 0.1),
      selectInput("tpmt", "TPMT genotype", c("Wild type" = 1, "Heterozygous" = 0.5, "Deficient" = 0.05)),
      sliderInput("th", "Activation threshold TH (x1000; low = relapse-prone)", 0.3, 10, 1.5, 0.1),
      h4("Treatment"),
      selectInput("gc", "Glucocorticoid", c("Prednisolone, EASL taper -> 5 mg" = "easl",
                                             "Prednisone 40 -> 10 mg (Manns 2010)" = "manns",
                                             "Prednisolone 60 -> 20 mg (Soloway 1972)" = "mono",
                                             "Budesonide 9 mg -> 6 mg (non-cirrhotic only)" = "bud",
                                             "None" = "none")),
      sliderInput("gc_stop", "Stop glucocorticoid at (day; 0 = never)", 0, 1095, 0, 7),
      selectInput("im", "Steroid-sparing agent", c("Azathioprine" = "aza", "Mycophenolate mofetil" = "mmf", "None" = "none")),
      sliderInput("aza_mgkg", "Azathioprine (mg/kg/day)", 0.5, 2.5, 1.5, 0.25),
      sliderInput("mmf_g", "MMF (g/day)", 1, 3, 2, 0.5),
      sliderInput("im_stop", "Stop steroid-sparing agent at (day; 0 = never)", 0, 1095, 0, 7),
      checkboxInput("rtx", "Rituximab 1 g x2 (2 weeks apart)", FALSE),
      sliderInput("rtx_d", "Rituximab start (day)", 0, 730, 182, 1),
      checkboxInput("cirr_pk", "Portosystemic shunting (budesonide systemic F x2.5)", FALSE),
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
        tabPanel("Immunology",
          plotOutput("p_imm", height = 460), plotOutput("p_drug", height = 300)),
        tabPanel("Liver & fibrosis",
          plotOutput("p_liver", height = 420), plotOutput("p_fib", height = 300)),
        tabPanel("Clinical endpoints",
          p("Complete biochemical response (CBR, IAIHG 2022): ALT and AST <= 40 U/L and IgG <= 16 g/L."),
          tableOutput("clin_tab"), plotOutput("p_resp", height = 260)),
        tabPanel("Scenario comparison",
          actionButton("run_sc", "Run the 10 reference scenarios (3 years)"),
          plotOutput("p_sc", height = 430), tableOutput("sc_tab")),
        tabPanel("Biomarkers",
          plotOutput("p_bio", height = 460), tableOutput("bio_tab")),
        tabPanel("Cohort & calibration",
          p("Runs the full calibration suite (virtual populations of 400 patients, ~40 s)."),
          actionButton("run_cal", "Run calibration"),
          tableOutput("cal_sum"), plotOutput("p_cal", height = 620), tableOutput("cal_tab")),
        tabPanel("About",
          h4("Model"),
          p("26 ODE states in days: prednisolone, budesonide (portal + systemic), hepatic and systemic glucocorticoid ",
            "effect compartments, azathioprine -> 6-MP -> RBC 6-TGN with TPMT-dependent partitioning, MMF -> MPA, ",
            "rituximab 2-compartment; autoreactive effector and tissue-resident memory T cells (bistable expansion), ",
            "Tregs, CD20+ B cells, plasma cells, autoantibody titre, IgG, necro-inflammation, hepatocyte mass, ALT, AST, ",
            "activated stellate cells and fibrosis."),
          p("See README.md, aih_validation_report.md and aih_calibration.csv for sources, checks and limitations. ",
            "Research and teaching use only; not for clinical decisions.")))
    )
  )
)

server <- function(input, output, session) {

  par_r <- reactive({
    p <- aih_ref_par()
    p$WT <- input$wt; p$DRV <- input$drv; p$GS <- input$gs; p$AS <- input$as
    p$TPMT <- as.numeric(input$tpmt); p$TH <- input$th / 1000
    if (input$cirr_pk) p$FB <- 0.30
    p
  })
  x0_r <- reactive(aih_steady(par_r(), fib = input$fib))

  ev_fun <- function(bolus_days = 0) {
    end <- input$days
    gstop <- if (input$gc_stop > 0) input$gc_stop else end
    istop <- if (input$im_stop > 0) input$im_stop else end
    b <- bolus_days > 0
    if (b) { gstop <- min(gstop, bolus_days); istop <- min(istop, bolus_days) }
    gc <- switch(input$gc,
      easl  = aih_pred(0, "easl", gstop, 5, bolus = b),
      manns = aih_pred(0, "manns", gstop, 10, bolus = b),
      mono  = aih_pred(0, "mono", gstop, 20, bolus = b),
      bud   = aih_bud(0, gstop, bolus = b),
      none  = NULL)
    im <- switch(input$im,
      aza  = if (istop > 14) aih_aza(14, input$aza_mgkg, input$wt, istop - 14, bolus = b),
      mmf  = aih_mmf(0, input$mmf_g, istop, bolus = b),
      none = NULL)
    .cmb(list(gc, im, if (input$rtx && (!b || input$rtx_d <= bolus_days)) aih_rtx(input$rtx_d)))
  }

  sims <- reactive({
    u <- aih_run(par_r(), init = x0_r(), end = input$days, delta = 1); u$arm <- "Untreated"
    e <- ev_fun()
    t <- aih_run(par_r(), events = e, init = x0_r(), end = input$days, delta = 1); t$arm <- "Treated"
    rbind(u, t)
  })
  trt <- reactive({ s <- sims(); s[s$arm == "Treated", ] })

  output$profile <- renderTable({
    u <- sims(); u <- u[u$arm == "Untreated", ][1, ]
    data.frame(Item = c("ALT (U/L)", "AST (U/L)", "IgG (g/L)", "Autoantibody titre (rel.)", "Hepatocyte mass (%)",
                        "Fibrosis stage", "Liver stiffness (kPa)", "Bilirubin (mg/dL)", "Albumin (g/dL)", "Treg (rel.)"),
               Value = c(sprintf("%.0f (%.1f x ULN)", u$ALT, u$ALT_X), sprintf("%.0f", u$AST), sprintf("%.1f", u$IGG),
                         sprintf("%.2f", u$AAB), sprintf("%.0f", 100 * u$HEP), sprintf("%.1f", u$FIB), sprintf("%.1f", u$LSM),
                         sprintf("%.2f", u$BILI), sprintf("%.2f", u$ALB), sprintf("%.2f", u$TR)))
  })
  output$p_overview <- renderPlot({
    d <- long(sims(), c("ALT", "AST", "IGG", "FIB"), c("ALT (U/L)", "AST (U/L)", "IgG (g/L)", "Fibrosis stage"))
    ggplot(d, aes(time, value, colour = arm)) + geom_line(linewidth = 0.9) + facet_wrap(~var, scales = "free_y") +
      scale_colour_manual(values = pal) + labs(x = "Day", y = NULL, colour = NULL) + theme_aih
  })

  pk_r <- reactive({
    e <- ev_fun(bolus_days = 14)
    if (is.null(e)) return(NULL)
    aih_run(par_r(), events = e, init = x0_r(), end = 28, delta = 1 / 24)
  })
  output$p_pk <- renderPlot({
    s <- pk_r(); validate(need(!is.null(s), "No drug selected."))
    s$arm <- "Treated"
    d <- long(s, c("C_PRED", "C_BUD", "C_LIVGC", "TGN", "C_MPA", "C_RTX"),
              c("Prednisolone (mg/L)", "Budesonide systemic (ug/L)", "Hepatic GC exposure (pred-eq mg/L)",
                "RBC 6-TGN (pmol/8e8)", "MPA (mg/L)", "Rituximab (mg/L)"))
    ggplot(d, aes(time, value)) + geom_line(colour = pal["Treated"]) + facet_wrap(~var, scales = "free_y", ncol = 3) +
      labs(x = "Day", y = NULL) + theme_aih
  })
  output$pk_tab <- renderTable({
    s <- trt()
    data.frame(Quantity = c("Hepatic GC effect (pred-eq mg/L)", "Systemic GC effect (pred-eq mg/L)", "RBC 6-TGN (pmol/8e8)",
                            "MPA, daily average (mg/L)", "Rituximab (mg/L)"),
               Max = signif(c(max(s$GCE), max(s$GCS), max(s$TGN), max(s$C_MPA), max(s$C_RTX)), 3),
               `Value at end` = signif(c(tail(s$GCE, 1), tail(s$GCS, 1), tail(s$TGN, 1), tail(s$C_MPA, 1), tail(s$C_RTX, 1)), 3),
               check.names = FALSE)
  })

  output$p_imm <- renderPlot({
    d <- long(sims(), c("AT", "TM", "TR", "BN", "PCL", "AAB"),
              c("Autoreactive effector T cells", "Tissue-resident memory T cells", "Tregs", "CD20+ B cells (% normal)",
                "Plasma-cell activity", "Autoantibody titre"))
    ggplot(d, aes(time, value, colour = arm)) + geom_line() + facet_wrap(~var, scales = "free_y", ncol = 3) +
      scale_colour_manual(values = pal) + labs(x = "Day", y = NULL, colour = NULL) + theme_aih
  })
  output$p_drug <- renderPlot({
    s <- trt()
    d <- rbind(data.frame(time = s$time, var = "Glucocorticoid (hepatic)", value = s$E_GC),
               data.frame(time = s$time, var = "6-TGN", value = s$E_AZA),
               data.frame(time = s$time, var = "MPA", value = s$E_MPA),
               data.frame(time = s$time, var = "Combined inhibition of T-cell expansion", value = s$SUPPR))
    ggplot(d, aes(time, value, colour = var)) + geom_line() + labs(x = "Day", y = "Effect (0-1)", colour = NULL) + theme_aih
  })

  output$p_liver <- renderPlot({
    d <- long(sims(), c("INF", "HEP", "ALT", "AST"), c("Necro-inflammatory activity", "Hepatocyte mass (fraction)",
                                                     "ALT (U/L)", "AST (U/L)"))
    ggplot(d, aes(time, value, colour = arm)) + geom_line() + facet_wrap(~var, scales = "free_y") +
      scale_colour_manual(values = pal) + labs(x = "Day", y = NULL, colour = NULL) + theme_aih
  })
  output$p_fib <- renderPlot({
    d <- long(sims(), c("HSC", "FIB", "LSM"), c("Activated stellate cells", "Fibrosis stage (0-4)", "Liver stiffness (kPa)"))
    ggplot(d, aes(time, value, colour = arm)) + geom_line() + facet_wrap(~var, scales = "free_y") +
      scale_colour_manual(values = pal) + labs(x = "Day", y = NULL, colour = NULL) + theme_aih
  })

  output$clin_tab <- renderTable({
    s <- trt(); at <- function(t) which.min(abs(s$time - t))
    tt <- c(28, 56, 91, 182, 365, 730, 1095, 1825); tt <- tt[tt <= input$days]
    data.frame(Day = tt, ALT = round(s$ALT[sapply(tt, at)]), AST = round(s$AST[sapply(tt, at)]),
               IgG = round(s$IGG[sapply(tt, at)], 1),
               `AST fall from baseline (%)` = round(100 * (1 - s$AST[sapply(tt, at)] / s$AST[1])),
               CBR = ifelse(s$CBR[sapply(tt, at)] == 1, "yes", "no"),
               `Fibrosis stage` = round(s$FIB[sapply(tt, at)], 2), check.names = FALSE)
  })
  output$p_resp <- renderPlot({
    s <- trt()
    ggplot(s, aes(time, CBR)) + geom_step(colour = pal["Treated"]) +
      scale_y_continuous(breaks = 0:1, labels = c("no", "yes")) +
      labs(x = "Day", y = "Complete biochemical response") + theme_aih
  })

  sc <- eventReactive(input$run_sc, aih_scenarios(end = 1095, delta = 3))
  output$p_sc <- renderPlot({
    s <- sc()
    ggplot(s, aes(time, ALT, colour = factor(sid))) + geom_line() + geom_hline(yintercept = 40, linetype = "dashed") +
      scale_y_log10() + labs(x = "Day", y = "ALT (U/L, log scale)", colour = "Scenario") + theme_aih
  })
  output$sc_tab <- renderTable(aih_scenario_summary(sc())[, c("sid", "scenario", "ALT_0", "ALT_w4", "ALT_m6", "ALT_m12",
                                                              "ALT_m36", "IgG_m6", "first_CBR_day", "Fib_m36", "LSM_m36",
                                                              "GC_systemic_m3")])

  output$p_bio <- renderPlot({
    d <- long(sims(), c("ALT", "AST", "IGG", "LSM", "BILI", "ALB"),
              c("ALT (U/L)", "AST (U/L)", "IgG (g/L)", "Liver stiffness (kPa)", "Bilirubin (mg/dL)", "Albumin (g/dL)"))
    ggplot(d, aes(time, value, colour = arm)) + geom_line() + facet_wrap(~var, scales = "free_y", ncol = 3) +
      scale_colour_manual(values = pal) + labs(x = "Day", y = NULL, colour = NULL) + theme_aih
  })
  output$bio_tab <- renderTable({
    s <- trt(); at <- function(t) which.min(abs(s$time - t)); tt <- c(0, 28, 91, 182, 365); tt <- tt[tt <= input$days]
    data.frame(Day = tt, `ALT x ULN` = round(s$ALT_X[sapply(tt, at)], 2), `AST x ULN` = round(s$AST_X[sapply(tt, at)], 2),
               `IgG x ULN` = round(s$IGG_X[sapply(tt, at)], 2), `Liver stiffness` = round(s$LSM[sapply(tt, at)], 1),
               `6-TGN` = round(s$TGN[sapply(tt, at)]), `Systemic GC index` = round(s$GCSE[sapply(tt, at)], 2),
               check.names = FALSE)
  })

  cal <- eventReactive(input$run_cal, aih_validate(write = FALSE))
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
      labs(x = "Model vs accepted range", y = NULL, colour = "Pass") + theme_aih + theme(axis.text.y = element_text(size = 7))
  })
  output$cal_tab <- renderTable(cal()$checks)
}

shinyApp(ui, server)
