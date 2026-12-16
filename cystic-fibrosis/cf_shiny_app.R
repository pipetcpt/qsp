## ============================================================================
## Cystic Fibrosis QSP — interactive dashboard (v2, 2026-12-16)
## ============================================================================
## Run with:  Rscript -e 'shiny::runApp("cf_shiny_app.R", port = 8080)'
##
## The app sources cf_mrgsolve_model.R rather than carrying its own copy of
## the model code.  v1 embedded a second, separately edited copy of the ODEs,
## so the dashboard and the model file could (and did) disagree.
##
## Tabs
##   1 Patient profile     mutation class, severity, adherence, benchmarks
##   2 Modulator PK        plasma concentration-time profiles vs label values
##   3 CFTR & biomarkers   CFTR function, corrector/potentiator split, sweat Cl
##   4 Lung function       ppFEV1 trajectory, structural vs reversible loss
##   5 Clinical endpoints  exacerbations, BMI, CFQ-R
##   6 Airway milieu       ASL, mucociliary clearance, Pa, inflammation
##   7 Scenario comparison every regimen side by side + endpoint table
##   8 Validation          the calibration targets and the model's values
## ============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(shinydashboard)
  library(ggplot2)
  library(dplyr)
  library(DT)
  library(plotly)
  library(mrgsolve)
})

source("cf_mrgsolve_model.R", local = FALSE)

MUTATIONS <- c(
  "Class I - no protein (W1282X, G542X)"            = 1,
  "Class II - F508del/F508del (processing)"         = 2,
  "Class III - G551D (gating)"                      = 3,
  "Class IV - R117H (residual conductance)"         = 4,
  "Wild type (non-CF reference)"                    = 0
)

REGIMENS <- c(
  "No modulator"                               = "NONE",
  "Ivacaftor (Kalydeco)"                       = "IVA",
  "Lumacaftor/ivacaftor (Orkambi)"             = "LUM_IVA",
  "Tezacaftor/ivacaftor (Symdeko)"             = "TEZ_IVA",
  "Elexacaftor/tezacaftor/ivacaftor (Trikafta)"= "ETI",
  "Inhaled tobramycin alone"                   = "TOB",
  "ETI + inhaled tobramycin"                   = "ETI_TOB",
  "ETI + dornase alfa + 7% hypertonic saline"  = "ETI_ADJ"
)

TRIALS <- data.frame(
  Trial = c("STRIVE (Ramsey 2011)", "TRAFFIC/TRANSPORT (Wainwright 2015)",
            "EVOLVE (Taylor-Cousar 2017)", "VX-445-102 (Middleton 2019)",
            "VX-445-103 (Heijerman 2019)", "TOBI (Ramsey 1999)"),
  Regimen = c("Ivacaftor", "Lumacaftor/ivacaftor", "Tezacaftor/ivacaftor",
              "ELX/TEZ/IVA", "ELX/TEZ/IVA vs TEZ/IVA", "Inhaled tobramycin"),
  Genotype = c("G551D", "F508del/F508del", "F508del/F508del",
               "F508del/MF", "F508del/F508del", "chronic P. aeruginosa"),
  `ppFEV1 (pp)` = c("+10.6", "+2.6 to +3.0", "+4.0", "+14.3", "+10.0", "+10% relative"),
  `Sweat Cl (mmol/L)` = c("-48.1", "~ -8", "-10.1", "-41.8", "-45.1", "n/a"),
  `Exacerbations` = c("HR 0.46", "RR 0.61-0.70", "RR 0.65", "RR 0.37", "not assessed",
                      "fewer hospital days"),
  check.names = FALSE, stringsAsFactors = FALSE
)

PK_LABEL <- data.frame(
  Drug = c("Elexacaftor", "Tezacaftor", "Ivacaftor", "Lumacaftor"),
  Dose = c("200 mg qd", "100 mg qd", "150 mg q12h", "400 mg q12h"),
  `Cmax (ug/mL)` = c(9.2, 7.7, 1.2, 25.0),
  `AUCss (ug*h/mL)` = c(162, 89.3, 11.7, 198),
  `tmax (h)` = c(6, 3, 4, 4),
  `t1/2 eff (h)` = c(27.4, 25.1, 15.0, 25.2),
  Source = c("TRIKAFTA USPI Tbl 7", "TRIKAFTA USPI Tbl 7",
             "TRIKAFTA USPI Tbl 7", "ORKAMBI USPI Tbl 4"),
  check.names = FALSE, stringsAsFactors = FALSE
)

theme_cf <- function()
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        legend.position = "bottom", legend.title = element_blank())

## ggplotly keeps the discrete scale's variable name ("k") as a legend title and
## drops it on top of the x-axis label.  Strip it and float the legend below.
gp <- function(p)
  plotly::layout(plotly::ggplotly(p + labs(colour = NULL, fill = NULL)),
                 legend = list(orientation = "h", x = 0, y = -0.22,
                               title = list(text = "")),
                 margin = list(b = 90))

## ============================================================================
ui <- dashboardPage(
  skin = "blue",
  dashboardHeader(title = "CF QSP model v2", titleWidth = 300),
  dashboardSidebar(
    width = 300,
    sidebarMenu(
      id = "tabs",
      menuItem("Patient profile",     tabName = "patient",  icon = icon("user")),
      menuItem("Modulator PK",        tabName = "pk",       icon = icon("pills")),
      menuItem("CFTR & biomarkers",   tabName = "cftr",     icon = icon("dna")),
      menuItem("Lung function",       tabName = "lung",     icon = icon("lungs")),
      menuItem("Clinical endpoints",  tabName = "endpoint", icon = icon("notes-medical")),
      menuItem("Airway milieu",       tabName = "airway",   icon = icon("bacteria")),
      menuItem("Scenario comparison", tabName = "compare",  icon = icon("chart-bar")),
      menuItem("Validation",          tabName = "valid",    icon = icon("clipboard-check"))
    ),
    hr(),
    selectInput("mut", "CFTR genotype", choices = MUTATIONS, selected = 2),
    selectInput("reg", "Regimen", choices = REGIMENS, selected = "ETI"),
    sliderInput("weeks", "Simulated duration (weeks)", min = 4, max = 260,
                value = 52, step = 4),
    sliderInput("adh", "Adherence (% of doses taken)", min = 40, max = 100,
                value = 100, step = 5),
    checkboxInput("pert", "Pancreatic enzyme replacement", TRUE),
    actionButton("go", "Run simulation", icon = icon("play"),
                 class = "btn-primary", width = "90%")
  ),
  dashboardBody(
    tags$head(tags$style(HTML(
      ".content-wrapper{background:#f7f9fb} .box{border-top-color:#1f6fb2}"))),
    tabItems(

      tabItem("patient",
        fluidRow(
          valueBoxOutput("vb_cftr", 3), valueBoxOutput("vb_sweat", 3),
          valueBoxOutput("vb_fev", 3),  valueBoxOutput("vb_exac", 3)),
        fluidRow(
          box(width = 7, title = "What this profile means", status = "primary",
              solidHeader = TRUE, htmlOutput("profile_text")),
          box(width = 5, title = "Steady state before treatment", status = "primary",
              solidHeader = TRUE, DTOutput("baseline_tbl"))),
        fluidRow(
          box(width = 12, title = "Calibration trials", status = "primary",
              solidHeader = TRUE, DTOutput("trial_tbl")))),

      tabItem("pk",
        fluidRow(
          box(width = 12, title = "Plasma concentration at steady state (day 21-23)",
              status = "primary", solidHeader = TRUE, plotlyOutput("pk_plot", height = 420))),
        fluidRow(
          box(width = 6, title = "Model vs FDA label", status = "primary",
              solidHeader = TRUE, DTOutput("pk_tbl")),
          box(width = 6, title = "Full concentration-time course", status = "primary",
              solidHeader = TRUE, plotlyOutput("pk_long", height = 340)))),

      tabItem("cftr",
        fluidRow(
          box(width = 6, title = "CFTR function (% of wild type)", status = "primary",
              solidHeader = TRUE, plotlyOutput("cftr_plot", height = 330)),
          box(width = 6, title = "Sweat chloride", status = "primary",
              solidHeader = TRUE, plotlyOutput("sweat_plot", height = 330))),
        fluidRow(
          box(width = 6, title = "Corrector and potentiator effect", status = "primary",
              solidHeader = TRUE, plotlyOutput("cp_plot", height = 320)),
          box(width = 6, title = "CFTR protein pools", status = "primary",
              solidHeader = TRUE, plotlyOutput("pool_plot", height = 320)))),

      tabItem("lung",
        fluidRow(
          box(width = 12, title = "ppFEV1 trajectory", status = "primary",
              solidHeader = TRUE, plotlyOutput("fev_plot", height = 400))),
        fluidRow(
          box(width = 12, title = "Where the lung function sits: structural ceiling vs reversible mucus obstruction",
              status = "primary", solidHeader = TRUE,
              plotlyOutput("fev_split", height = 340)))),

      tabItem("endpoint",
        fluidRow(
          box(width = 6, title = "Annualised exacerbation rate", status = "primary",
              solidHeader = TRUE, plotlyOutput("exac_plot", height = 320)),
          box(width = 6, title = "Cumulative exacerbations", status = "primary",
              solidHeader = TRUE, plotlyOutput("exac_cum", height = 320))),
        fluidRow(
          box(width = 6, title = "Body mass index", status = "primary",
              solidHeader = TRUE, plotlyOutput("bmi_plot", height = 300)),
          box(width = 6, title = "CFQ-R respiratory domain", status = "primary",
              solidHeader = TRUE, plotlyOutput("cfq_plot", height = 300)))),

      tabItem("airway",
        fluidRow(
          box(width = 6, title = "Airway surface liquid height", status = "primary",
              solidHeader = TRUE, plotlyOutput("asl_plot", height = 310)),
          box(width = 6, title = "Mucus load and clearance", status = "primary",
              solidHeader = TRUE, plotlyOutput("muc_plot", height = 310))),
        fluidRow(
          box(width = 6, title = "Sputum P. aeruginosa", status = "primary",
              solidHeader = TRUE, plotlyOutput("pa_plot", height = 310)),
          box(width = 6, title = "IL-8, neutrophils and free elastase", status = "primary",
              solidHeader = TRUE, plotlyOutput("inf_plot", height = 310)))),

      tabItem("compare",
        fluidRow(
          box(width = 12, title = "Every regimen, F508del/F508del unless the regimen implies otherwise",
              status = "primary", solidHeader = TRUE,
              radioButtons("cmp_var", NULL, inline = TRUE,
                           choices = c("ppFEV1" = "FEV1", "Sweat chloride" = "SWCL",
                                       "CFTR function" = "CFTRFN",
                                       "Exacerbations/yr" = "EXYR",
                                       "log10 Pa" = "LOGPA", "BMI" = "BMIC"),
                           selected = "FEV1"),
              plotlyOutput("cmp_plot", height = 400))),
        fluidRow(
          box(width = 12, title = "24-week endpoints", status = "primary",
              solidHeader = TRUE, DTOutput("cmp_tbl")))),

      tabItem("valid",
        fluidRow(
          box(width = 12, title = "Calibration and validation targets", status = "primary",
              solidHeader = TRUE,
              htmlOutput("valid_text"), br(), DTOutput("valid_tbl"))))
    )
  )
)

## ============================================================================
server <- function(input, output, session) {

  sim <- eventReactive(input$go, ignoreNULL = FALSE, {
    mut   <- as.numeric(input$mut)
    weeks <- as.numeric(input$weeks)
    days  <- weeks * 7
    extra <- list(PERT_ON = as.numeric(isTRUE(input$pert)))
    # adherence scales apparent exposure: fewer doses taken, lower AUC
    adh <- as.numeric(input$adh) / 100
    withProgress(message = "Running the QSP model", value = 0.3, {
      d <- cf_simulate(input$reg, mut = mut, days = days, delta = 12, extra = extra)
      if (adh < 1) {
        for (cc in c("c_IVA", "c_TEZ", "c_ELX", "c_LUM")) d[[cc]] <- d[[cc]] * adh
      }
      incProgress(0.6)
      d
    })
  })

  base_sim <- eventReactive(input$go, ignoreNULL = FALSE, {
    cf_simulate("NONE", mut = as.numeric(input$mut),
                days = as.numeric(input$weeks) * 7, delta = 12,
                extra = list(PERT_ON = as.numeric(isTRUE(input$pert))))
  })

  last <- function(d, col) d[[col]][nrow(d)]

  ## ---- tab 1 --------------------------------------------------------------
  output$vb_cftr <- renderValueBox({
    v <- last(sim(), "CFTRFN")
    valueBox(sprintf("%.1f%%", v), "CFTR function (% of wild type)",
             icon = icon("dna"),
             color = if (v > 30) "green" else if (v > 5) "yellow" else "red")
  })
  output$vb_sweat <- renderValueBox({
    v <- last(sim(), "SWCL")
    valueBox(sprintf("%.0f mmol/L", v), "Sweat chloride",
             icon = icon("droplet"),
             color = if (v < 30) "green" else if (v < 60) "yellow" else "red")
  })
  output$vb_fev <- renderValueBox({
    d <- sim()
    valueBox(sprintf("%.1f%%", last(d, "FEV1")),
             sprintf("ppFEV1 (%+.1f pp from baseline)", last(d, "FEV1") - d$FEV1[1]),
             icon = icon("lungs"),
             color = if (last(d, "FEV1") > 70) "green"
                     else if (last(d, "FEV1") > 40) "yellow" else "red")
  })
  output$vb_exac <- renderValueBox({
    v <- last(sim(), "EXYR")
    valueBox(sprintf("%.2f /yr", v), "Pulmonary exacerbation rate",
             icon = icon("triangle-exclamation"),
             color = if (v < 0.6) "green" else if (v < 1.4) "yellow" else "red")
  })

  output$profile_text <- renderUI({
    d <- sim(); b <- base_sim()
    mutname <- names(MUTATIONS)[match(as.numeric(input$mut), MUTATIONS)]
    regname <- names(REGIMENS)[match(input$reg, REGIMENS)]
    HTML(sprintf(
      "<p><b>%s</b> on <b>%s</b> for %d weeks.</p>
       <p>CFTR function moves from %.2f%% to %.1f%% of wild type, sweat chloride
       from %.0f to %.0f mmol/L (&Delta; %+.1f), and ppFEV1 from %.1f to %.1f
       (&Delta; %+.1f pp).</p>
       <p>Airway surface liquid height goes from %.2f to %.2f &mu;m, which is what
       drives mucociliary clearance; sputum <i>P. aeruginosa</i> moves from
       10^%.1f to 10^%.1f CFU/mL.</p>
       <p style='color:#777'>CFTR function and sweat chloride are calibrated
       quantities. ppFEV1 is anchored on one trial (ETI); every other endpoint
       shown here is a model prediction, not a fitted value.</p>",
      mutname, regname, as.numeric(input$weeks),
      d$CFTRFN[1], last(d, "CFTRFN"), d$SWCL[1], last(d, "SWCL"),
      last(d, "SWCL") - d$SWCL[1],
      d$FEV1[1], last(d, "FEV1"), last(d, "FEV1") - d$FEV1[1],
      d$ASL[1], last(d, "ASL"), d$LOGPA[1], last(d, "LOGPA")))
  })

  output$baseline_tbl <- renderDT({
    b <- base_sim()
    datatable(data.frame(
      Quantity = c("CFTR function (%)", "Sweat chloride (mmol/L)", "ppFEV1 (%)",
                   "ASL height (um)", "log10 sputum Pa", "Airway neutrophils",
                   "Exacerbations/yr", "BMI (kg/m2)", "CFQ-R respiratory"),
      Value = round(c(b$CFTRFN[1], b$SWCL[1], b$FEV1[1], b$ASL[1], b$LOGPA[1],
                      b$NEU[1], b$EXYR[1], b$BMIC[1], b$CFQR[1]), 2)),
      options = list(dom = "t", pageLength = 10), rownames = FALSE)
  })

  output$trial_tbl <- renderDT(
    datatable(TRIALS, options = list(dom = "t"), rownames = FALSE))

  ## ---- tab 2 --------------------------------------------------------------
  pk_sim <- eventReactive(input$go, ignoreNULL = FALSE, {
    cf_simulate(input$reg, mut = as.numeric(input$mut), days = 24, delta = 0.1)
  })

  output$pk_plot <- renderPlotly({
    d <- subset(pk_sim(), time >= 21 * 24 & time <= 23 * 24)
    if (!nrow(d)) return(NULL)
    long <- rbind(
      data.frame(t = d$time / 24, c = d$c_ELX, drug = "Elexacaftor"),
      data.frame(t = d$time / 24, c = d$c_TEZ, drug = "Tezacaftor"),
      data.frame(t = d$time / 24, c = d$c_IVA, drug = "Ivacaftor"),
      data.frame(t = d$time / 24, c = d$c_LUM, drug = "Lumacaftor"))
    long <- long[ave(long$c, long$drug, FUN = max) > 1e-6, ]
    if (!nrow(long)) return(gp(
      ggplot() + annotate("text", 0, 0, label = "No modulator in this regimen") +
        theme_void()))
    gp(ggplot(long, aes(t, c, colour = drug)) + geom_line(linewidth = 0.9) +
      labs(x = "Day", y = "Plasma concentration (ug/mL)") + theme_cf())
  })

  output$pk_long <- renderPlotly({
    d <- pk_sim()
    long <- rbind(
      data.frame(t = d$time / 24, c = d$c_ELX, drug = "Elexacaftor"),
      data.frame(t = d$time / 24, c = d$c_TEZ, drug = "Tezacaftor"),
      data.frame(t = d$time / 24, c = d$c_IVA, drug = "Ivacaftor"),
      data.frame(t = d$time / 24, c = d$c_LUM, drug = "Lumacaftor"),
      data.frame(t = d$time / 24, c = d$c_TOB, drug = "Tobramycin (sputum)"))
    long <- long[ave(long$c, long$drug, FUN = max) > 1e-6, ]
    if (!nrow(long)) return(NULL)
    long$c <- pmax(long$c, 1e-4)      # keep the log axis finite between doses
    gp(ggplot(long, aes(t, c, colour = drug)) + geom_line(linewidth = 0.8) +
      scale_y_log10() + labs(x = "Day", y = "Concentration (ug/mL, log)") + theme_cf())
  })

  output$pk_tbl <- renderDT({
    d <- subset(pk_sim(), time >= 21 * 24 & time <= 22 * 24)
    aucf <- function(t, c) sum(diff(t) * (head(c, -1) + tail(c, -1)) / 2)
    d12 <- subset(pk_sim(), time >= 21 * 24 & time <= 21 * 24 + 12)
    tab <- PK_LABEL
    tab$`Model Cmax` <- round(c(max(d$c_ELX), max(d$c_TEZ), max(d12$c_IVA),
                                max(d12$c_LUM)), 2)
    tab$`Model AUCss` <- round(c(aucf(d$time, d$c_ELX), aucf(d$time, d$c_TEZ),
                                 aucf(d12$time, d12$c_IVA), aucf(d12$time, d12$c_LUM)), 1)
    datatable(tab, options = list(dom = "t", scrollX = TRUE), rownames = FALSE)
  })

  ## ---- tab 3 --------------------------------------------------------------
  line1 <- function(d, y, ylab, hl = NULL, hllab = NULL) {
    p <- ggplot(d, aes(day, .data[[y]])) +
      geom_line(colour = "#1f6fb2", linewidth = 1) +
      labs(x = "Day", y = ylab) + theme_cf()
    if (!is.null(hl)) p <- p + geom_hline(yintercept = hl, linetype = "dashed",
                                          colour = "grey40")
    gp(p)
  }
  output$cftr_plot  <- renderPlotly(line1(sim(), "CFTRFN", "CFTR function (% of WT)", 10))
  output$sweat_plot <- renderPlotly(line1(sim(), "SWCL", "Sweat chloride (mmol/L)",
                                          c(30, 60)))
  output$cp_plot <- renderPlotly({
    d <- sim()
    long <- rbind(data.frame(day = d$day, v = d$corr_t * 100, k = "Corrector"),
                  data.frame(day = d$day, v = d$pot_t * 100, k = "Potentiator"))
    gp(ggplot(long, aes(day, v, colour = k)) + geom_line(linewidth = 0.9) +
      labs(x = "Day", y = "Effect (% of maximum)") + theme_cf())
  })
  output$pool_plot <- renderPlotly({
    d <- sim()
    # class I makes no protein, so guard the log scale against exact zeros
    long <- rbind(data.frame(day = d$day, v = pmax(d$CFB, 1e-6), k = "Band B (immature)"),
                  data.frame(day = d$day, v = pmax(d$CFC, 1e-6), k = "Band C (apical membrane)"))
    gp(ggplot(long, aes(day, v, colour = k)) + geom_line(linewidth = 0.9) +
      scale_y_log10() + labs(x = "Day", y = "CFTR pool (arbitrary, log)") + theme_cf())
  })

  ## ---- tab 4 --------------------------------------------------------------
  output$fev_plot <- renderPlotly({
    d <- sim(); b <- base_sim()
    long <- rbind(data.frame(day = d$day, v = d$FEV1, k = "Selected regimen"),
                  data.frame(day = b$day, v = b$FEV1, k = "No modulator"))
    gp(ggplot(long, aes(day, v, colour = k)) + geom_line(linewidth = 1) +
      geom_hline(yintercept = c(40, 70), linetype = "dashed", colour = "grey50") +
      labs(x = "Day", y = "ppFEV1 (% predicted)") + theme_cf())
  })
  output$fev_split <- renderPlotly({
    d <- sim()
    long <- rbind(
      data.frame(day = d$day, v = d$FEV1S, k = "Structural ceiling"),
      data.frame(day = d$day, v = d$FEV1,  k = "ppFEV1"),
      data.frame(day = d$day, v = d$OBSTR, k = "Reversible loss (mucus)"))
    gp(ggplot(long, aes(day, v, colour = k)) + geom_line(linewidth = 0.9) +
      labs(x = "Day", y = "% predicted / pp") + theme_cf())
  })

  ## ---- tab 5 --------------------------------------------------------------
  output$exac_plot <- renderPlotly({
    d <- sim(); b <- base_sim()
    long <- rbind(data.frame(day = d$day, v = d$EXYR, k = "Selected regimen"),
                  data.frame(day = b$day, v = b$EXYR, k = "No modulator"))
    gp(ggplot(long, aes(day, v, colour = k)) + geom_line(linewidth = 0.9) +
      labs(x = "Day", y = "Exacerbations per year") + theme_cf())
  })
  output$exac_cum <- renderPlotly(line1(sim(), "EXAC", "Cumulative exacerbations"))
  output$bmi_plot <- renderPlotly(line1(sim(), "BMIC", "BMI (kg/m2)"))
  output$cfq_plot <- renderPlotly(line1(sim(), "CFQR", "CFQ-R respiratory (points)"))

  ## ---- tab 6 --------------------------------------------------------------
  output$asl_plot <- renderPlotly(line1(sim(), "ASL", "ASL height (um)", c(3.6, 7)))
  output$muc_plot <- renderPlotly({
    d <- sim()
    long <- rbind(data.frame(day = d$day, v = d$MUC, k = "Mucus load"),
                  data.frame(day = d$day, v = d$MCCR * 1000, k = "MCC rate (x1000 /h)"))
    gp(ggplot(long, aes(day, v, colour = k)) + geom_line(linewidth = 0.9) +
      labs(x = "Day", y = "Arbitrary units") + theme_cf())
  })
  output$pa_plot <- renderPlotly({
    d <- sim()
    long <- rbind(data.frame(day = d$day, v = d$LOGPAP, k = "Planktonic"),
                  data.frame(day = d$day, v = d$LOGPAB, k = "Biofilm"),
                  data.frame(day = d$day, v = d$LOGPA,  k = "Total"))
    gp(ggplot(long, aes(day, v, colour = k)) + geom_line(linewidth = 0.9) +
      labs(x = "Day", y = "log10 CFU/mL") + theme_cf())
  })
  output$inf_plot <- renderPlotly({
    d <- sim()
    long <- rbind(data.frame(day = d$day, v = d$IL8 / 100, k = "IL-8 (x100 pg/mL)"),
                  data.frame(day = d$day, v = d$NEU, k = "Neutrophils"),
                  data.frame(day = d$day, v = d$NE, k = "Free elastase"))
    gp(ggplot(long, aes(day, v, colour = k)) + geom_line(linewidth = 0.9) +
      labs(x = "Day", y = "Arbitrary units") + theme_cf())
  })

  ## ---- tab 7 --------------------------------------------------------------
  cmp <- eventReactive(input$go, ignoreNULL = FALSE, {
    withProgress(message = "Running every regimen", value = 0.2, {
      cf_run_all(days = 168, delta = 24)
    })
  })
  output$cmp_plot <- renderPlotly({
    d <- cmp()
    gp(ggplot(d, aes(day, .data[[input$cmp_var]], colour = label)) +
      geom_line(linewidth = 0.9) + labs(x = "Day", y = input$cmp_var) + theme_cf())
  })
  output$cmp_tbl <- renderDT({
    d <- cmp()
    tab <- do.call(rbind, lapply(split(d, d$label), function(x) {
      x <- x[order(x$day), ]
      data.frame(Regimen = x$label[1],
                 `CFTR %` = round(tail(x$CFTRFN, 1), 1),
                 `Sweat Cl` = round(tail(x$SWCL, 1), 1),
                 `d Sweat Cl` = round(tail(x$SWCL, 1) - x$SWCL[1], 1),
                 `ppFEV1` = round(tail(x$FEV1, 1), 1),
                 `d ppFEV1` = round(tail(x$FEV1, 1) - x$FEV1[1], 1),
                 `Exac/yr` = round(tail(x$EXYR, 1), 2),
                 `log10 Pa` = round(tail(x$LOGPA, 1), 2),
                 `d BMI` = round(tail(x$BMIC, 1) - x$BMIC[1], 2),
                 check.names = FALSE)
    }))
    datatable(tab, options = list(dom = "t", scrollX = TRUE), rownames = FALSE)
  })

  ## ---- tab 8 --------------------------------------------------------------
  output$valid_text <- renderUI(HTML(
    "<p>The model is fitted to two things only: the steady-state PK of the four
     modulators as published in their FDA labels, and the sweat chloride change
     produced by four regimens. One further ppFEV1 number (ETI, Middleton 2019)
     sets the gain of the mucus-to-obstruction mapping.</p>
     <p>Everything in the lower half of this table is a <b>prediction</b>: it was
     not in any objective function. Rows that miss are listed as misses in
     <code>cf_validation_report.md</code> rather than tuned away.</p>"))

  output$valid_tbl <- renderDT({
    f <- "cf_validation_results.csv"
    if (!file.exists(f))
      return(datatable(data.frame(
        Note = "Run `Rscript cf_validation_check.R` to generate cf_validation_results.csv"),
        options = list(dom = "t"), rownames = FALSE))
    v <- read.csv(f, stringsAsFactors = FALSE)
    datatable(v, options = list(pageLength = 25, scrollX = TRUE), rownames = FALSE) |>
      formatStyle("result",
                  backgroundColor = styleEqual(c("PASS", "FAIL", "MISS"),
                                               c("#d6f5d6", "#f8d7da", "#fff3cd")))
  })
}

shinyApp(ui, server)
