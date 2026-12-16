## =============================================================================
## Congenital Adrenal Hyperplasia (21-hydroxylase deficiency) - QSP dashboard
## Seoncheonseong Busin Jeungsikjeung (CAH) QSP Shiny app, version 2
## =============================================================================
## The app sources cah_mrgsolve_model.R (model only) so that the dashboard and
## the published model can never drift apart; version 1 of this app carried a
## second, independent copy of the model code.
##
## Labels are deliberately ASCII only: the container that runs the validation
## suite has a C locale, in which non-ASCII labels render as mojibake.
##
## Run with:  shiny::runApp("cah_shiny_app.R")
## =============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(shinydashboard)
  library(plotly)
  library(DT)
  library(dplyr)
})

assign("CAH_MODEL_ONLY", TRUE, envir = globalenv())
.app_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) ".")
.model_file <- file.path(.app_dir, "cah_mrgsolve_model.R")
if (!file.exists(.model_file)) .model_file <- "cah_mrgsolve_model.R"
if (!file.exists(.model_file))
  stop("cah_mrgsolve_model.R not found next to the app")
source(.model_file, local = FALSE)

PHENO <- c("Classic salt-wasting (f21 = 0.2%)"      = 0.002,
           "Classic simple-virilizing (f21 = 1.5%)" = 0.015,
           "Non-classical (f21 = 25%)"              = 0.250,
           "CAHtalyst adult reference (f21 = 0.8%)" = 0.008)

REF <- data.frame(
  Analyte = c("ACTH (pg/mL)", "Cortisol 08:00 (nmol/L)", "17-OHP (ng/dL)",
              "Androstenedione (ng/dL)", "Testosterone (nmol/L, female)",
              "11-ketotestosterone (nmol/L)", "Aldosterone (pmol/L)",
              "Plasma renin activity (ng/mL/h)"),
  Reference = c("10 - 50", "250 - 550", "< 200", "30 - 160", "0.5 - 2.4",
                "0.3 - 1.5", "100 - 450", "0.3 - 3.0"),
  Treatment_goal = c("not a target on its own", "avoid Cushingoid exposure",
                     "400 - 1200 (partial suppression)", "within the reference range",
                     "within the reference range", "within the reference range",
                     "not a target on its own", "upper half of the reference range"),
  stringsAsFactors = FALSE)

build_events <- function(input, days) {
  e <- NULL
  addev <- function(x) if (is.null(e)) x else e + x
  if (input$hc_dose > 0) {
    times <- switch(input$hc_freq, "QD" = 8, "BID" = c(8, 20), "TID" = c(7, 13, 19))
    frac  <- switch(input$hc_freq, "QD" = 1, "BID" = c(0.6, 0.4), "TID" = c(0.5, 0.25, 0.25))
    for (i in seq_along(times))
      e <- addev(ev(amt = input$hc_dose * input$bsa * frac[i], cmt = "HCGUT",
                    time = times[i], ii = 24, addl = days - 1))
  }
  if (input$pred_dose > 0)
    for (t in c(8, 20))
      e <- addev(ev(amt = input$pred_dose / 2, cmt = "PREDG", time = t, ii = 24, addl = days - 1))
  if (input$dex_dose > 0)
    e <- addev(ev(amt = input$dex_dose, cmt = "DEXG", time = 22, ii = 24, addl = days - 1))
  if (input$fc_dose > 0)
    e <- addev(ev(amt = input$fc_dose / 1000, cmt = "FCG", time = 8, ii = 24, addl = days - 1))
  if (input$cri_dose > 0)
    for (t in c(8, 20))
      e <- addev(ev(amt = input$cri_dose / 2, cmt = "CRIG", time = t, ii = 24, addl = days - 1))
  if (input$til_dose > 0)
    e <- addev(ev(amt = input$til_dose, cmt = "TILG", time = 8, ii = 24, addl = days - 1))
  e
}

simulate_patient <- function(input) {
  days <- input$sim_days
  pars <- list(f21 = as.numeric(input$pheno), WT = input$wt, BSA = input$bsa,
               J_STAR_MAX = 53400 * input$adrenal, STRESS = input$stress,
               T_GONAD = if (input$sex == "Male") 700 else 25)
  out <- run_cah(pars, build_events(input, days), days = days, delta = 0.5)
  out$day <- out$time / 24
  out
}

tsplot <- function(d, yvar, ylab, ref_lo = NA, ref_hi = NA, logy = FALSE, colour = "#2171B5") {
  p <- plot_ly(d, x = ~day, y = as.formula(paste0("~", yvar)), type = "scatter",
               mode = "lines", line = list(color = colour, width = 1.6),
               name = ylab, hovertemplate = "day %{x:.2f}<br>%{y:.3g}<extra></extra>")
  shapes <- list()
  for (v in c(ref_lo, ref_hi)) if (!is.na(v))
    shapes[[length(shapes) + 1]] <- list(type = "line", x0 = min(d$day), x1 = max(d$day),
                                         y0 = v, y1 = v, line = list(dash = "dash",
                                                                     color = "#999999", width = 1))
  p %>% layout(xaxis = list(title = "Time (days)"),
               yaxis = list(title = ylab, type = if (logy) "log" else "linear"),
               shapes = shapes, showlegend = FALSE, margin = list(t = 30))
}

last_day <- function(d) d[d$day > max(d$day) - 1, ]
predose_last <- function(d) {
  w <- last_day(d)
  w[which.min(abs(w$time %% 24 - 7)), ]
}

ui <- dashboardPage(
  skin = "purple",
  dashboardHeader(title = "CAH QSP dashboard", titleWidth = 320),
  dashboardSidebar(width = 320,
    sidebarMenu(id = "tabs",
      menuItem("Patient profile",        tabName = "patient",  icon = icon("user")),
      menuItem("Drug pharmacokinetics",  tabName = "pk",       icon = icon("pills")),
      menuItem("Steroid biomarkers",     tabName = "steroid",  icon = icon("vial")),
      menuItem("Clinical endpoints",     tabName = "endpoint", icon = icon("chart-line")),
      menuItem("Mineralocorticoid axis", tabName = "mineral",  icon = icon("tint")),
      menuItem("CRF1 antagonists",       tabName = "crf",      icon = icon("capsules")),
      menuItem("Scenario comparison",    tabName = "compare",  icon = icon("layer-group")),
      menuItem("Model and calibration",  tabName = "about",    icon = icon("info-circle"))),
    hr(),
    selectInput("pheno", "Phenotype (residual CYP21A2 activity)",
                choices = PHENO, selected = 0.002),
    selectInput("sex", "Sex", choices = c("Female", "Male")),
    numericInput("wt", "Body weight (kg)", 70, min = 10, max = 140, step = 1),
    numericInput("bsa", "Body surface area (m2)", 1.75, min = 0.5, max = 2.4, step = 0.05),
    sliderInput("adrenal", "Adrenal steroidogenic capacity multiplier",
                min = 0.5, max = 2.5, value = 1.6, step = 0.1),
    sliderInput("stress", "Intercurrent illness / stress drive", 0, 3, 0, step = 0.5),
    numericInput("sim_days", "Simulation length (days)", 120, min = 14, max = 400, step = 7),
    hr(),
    numericInput("hc_dose", "Hydrocortisone (mg/m2/day)", 17.6, min = 0, max = 40, step = 0.5),
    selectInput("hc_freq", "Hydrocortisone schedule", c("TID", "BID", "QD"), "TID"),
    numericInput("pred_dose", "Prednisolone (mg/day, BID)", 0, min = 0, max = 20, step = 0.5),
    numericInput("dex_dose", "Dexamethasone (mg at 22:00)", 0, min = 0, max = 1.5, step = 0.05),
    numericInput("fc_dose", "Fludrocortisone (microgram/day)", 100, min = 0, max = 400, step = 25),
    numericInput("cri_dose", "Crinecerfont (mg/day, BID)", 0, min = 0, max = 400, step = 25),
    numericInput("til_dose", "Tildacerfont (mg/day, QD)", 0, min = 0, max = 600, step = 50),
    actionButton("run", "Run simulation", class = "btn-primary btn-block", icon = icon("play"))),

  dashboardBody(
    tags$head(tags$style(HTML(".content-wrapper{background-color:#F7F7FA;} .box{border-radius:8px;}"))),
    tabItems(
      tabItem("patient",
        fluidRow(
          valueBoxOutput("vb_ohp", 3), valueBoxOutput("vb_a4", 3),
          valueBoxOutput("vb_acth", 3), valueBoxOutput("vb_cort", 3)),
        fluidRow(
          box(width = 6, title = "Pre-morning-dose biochemistry on the last simulated day",
              status = "primary", solidHeader = TRUE, tableOutput("tbl_profile")),
          box(width = 6, title = "Reference intervals and treatment goals",
              status = "primary", solidHeader = TRUE, tableOutput("tbl_ref"))),
        fluidRow(
          box(width = 12, title = "What the phenotype means", status = "info",
              solidHeader = TRUE, uiOutput("txt_pheno")))),
      tabItem("pk",
        fluidRow(
          box(width = 6, title = "Total and free cortisol", plotlyOutput("p_cort", height = 300)),
          box(width = 6, title = "Glucocorticoid activity (free-cortisol equivalents)",
              plotlyOutput("p_gceq", height = 300))),
        fluidRow(
          box(width = 6, title = "Prednisolone and dexamethasone", plotlyOutput("p_syn", height = 300)),
          box(width = 6, title = "Crinecerfont and tildacerfont", plotlyOutput("p_crf_pk", height = 300))),
        fluidRow(box(width = 12, title = "Exposure summary over the last day",
                     tableOutput("tbl_pk")))),
      tabItem("steroid",
        fluidRow(
          box(width = 6, title = "17-hydroxyprogesterone", plotlyOutput("p_ohp", height = 280)),
          box(width = 6, title = "Androstenedione", plotlyOutput("p_a4", height = 280))),
        fluidRow(
          box(width = 6, title = "Testosterone and 11-ketotestosterone", plotlyOutput("p_and", height = 280)),
          box(width = 6, title = "Precursors (progesterone, 11-deoxycortisol, DHEA)",
              plotlyOutput("p_prec", height = 280))),
        fluidRow(box(width = 12, title = "Steroid profile over the last 24 hours",
                     DTOutput("dt_steroid")))),
      tabItem("endpoint",
        fluidRow(
          valueBoxOutput("vb_control", 4), valueBoxOutput("vb_dose", 4), valueBoxOutput("vb_ba", 4)),
        fluidRow(
          box(width = 6, title = "ACTH", plotlyOutput("p_acth", height = 280)),
          box(width = 6, title = "Adrenal steroidogenic capacity", plotlyOutput("p_adr", height = 280))),
        fluidRow(
          box(width = 6, title = "Height SDS and bone-age advance", plotlyOutput("p_growth", height = 280)),
          box(width = 6, title = "Lumbar BMD z-score", plotlyOutput("p_bmd", height = 280)))),
      tabItem("mineral",
        fluidRow(
          box(width = 6, title = "Aldosterone", plotlyOutput("p_aldo", height = 300)),
          box(width = 6, title = "Plasma renin activity", plotlyOutput("p_pra", height = 300))),
        fluidRow(
          box(width = 6, title = "Sodium / volume balance", plotlyOutput("p_navol", height = 300)),
          box(width = 6, title = "Fludrocortisone concentration", plotlyOutput("p_fc", height = 300)))),
      tabItem("crf",
        fluidRow(
          box(width = 6, title = "CRF1 receptor blockade", plotlyOutput("p_block", height = 300)),
          box(width = 6, title = "ACTH response to CRF1 blockade", plotlyOutput("p_crf_acth", height = 300))),
        fluidRow(box(width = 12, title = "Crinecerfont dose-response at the current regimen",
                     status = "warning", solidHeader = TRUE, DTOutput("dt_crf")))),
      tabItem("compare",
        fluidRow(box(width = 12, status = "primary", solidHeader = TRUE,
                     title = "Treatment scenarios at the current patient setting",
                     DTOutput("dt_compare"))),
        fluidRow(box(width = 12, title = "Pre-dose androstenedione by scenario",
                     plotlyOutput("p_compare", height = 340)))),
      tabItem("about",
        fluidRow(box(width = 12, status = "info", solidHeader = TRUE,
                     title = "Model structure", uiOutput("txt_about"))),
        fluidRow(box(width = 12, title = "Model states", tableOutput("tbl_states")))))))

server <- function(input, output, session) {

  # see the note on current_inputs() below
  sim <- eventReactive(input$run, { simulate_patient(current_inputs()) }, ignoreNULL = FALSE)
  pre <- reactive(predose_last(sim()))
  dayl <- reactive(last_day(sim()))

  output$vb_ohp <- renderValueBox({
    v <- pre()$OHP17_ngdL
    valueBox(sprintf("%.0f", v), "17-OHP (ng/dL, pre-dose)", icon = icon("vial"),
             color = if (v < 1200) "green" else if (v < 5000) "yellow" else "red")})
  output$vb_a4 <- renderValueBox({
    v <- pre()$A4_ngdL
    valueBox(sprintf("%.0f", v), "Androstenedione (ng/dL)", icon = icon("vial"),
             color = if (v <= 160) "green" else if (v <= 320) "yellow" else "red")})
  output$vb_acth <- renderValueBox({
    valueBox(sprintf("%.0f", pre()$ACTH_pgmL), "ACTH (pg/mL)", icon = icon("brain"), color = "blue")})
  output$vb_cort <- renderValueBox({
    valueBox(sprintf("%.0f", mean(dayl()$CORT)), "Mean cortisol (nmol/L)",
             icon = icon("tint"), color = "aqua")})

  output$tbl_profile <- renderTable({
    p <- pre(); d <- dayl()
    data.frame(Analyte = c("ACTH (pg/mL)", "Cortisol, 24 h mean (nmol/L)",
                           "Free cortisol, 24 h mean (nmol/L)", "17-OHP (ng/dL)",
                           "Androstenedione (ng/dL)", "Testosterone (nmol/L)",
                           "11-ketotestosterone (nmol/L)", "DHEAS (microgram/dL)",
                           "Aldosterone (pmol/L)", "Plasma renin activity (ng/mL/h)",
                           "Adrenal trophic state (x reference)"),
               Value = sprintf("%.2f", c(p$ACTH_pgmL, mean(d$CORT), mean(d$FCORT_nM),
                                         p$OHP17_ngdL, p$A4_ngdL, p$TESTO, p$KT11,
                                         p$DHEAS_ugdL, p$ALDO, p$PRA, p$ADR)))
  }, striped = TRUE)

  output$tbl_ref <- renderTable(REF, striped = TRUE)

  output$txt_pheno <- renderUI({
    f <- as.numeric(input$pheno)
    msg <- if (f <= 0.005)
      "Classic salt-wasting disease: essentially no 21-hydroxylase activity, so neither cortisol nor aldosterone can be made. Glucocorticoid and mineralocorticoid replacement are both required and omitted doses lead to adrenal crisis."
    else if (f <= 0.05)
      "Classic simple-virilizing disease: enough residual activity to protect aldosterone synthesis, but not cortisol, so androgen excess dominates the phenotype."
    else
      "Non-classical disease: cortisol synthesis is nearly normal and adrenal crisis does not occur; the problem is androgen excess, and many patients need no glucocorticoid at all."
    HTML(paste0("<p>", msg, "</p><p>The model represents the deficiency as the single parameter ",
                "<code>f21</code>, the residual fraction of CYP21A2 activity. Everything else - ",
                "17-OHP accumulation, the shift of flux into the androgen branch, the loss of ",
                "aldosterone, the rise in renin and the ACTH-driven adrenal hyperplasia - follows ",
                "from the flux partition at each enzymatic node.</p>"))})

  output$p_cort <- renderPlotly({
    d <- dayl()
    plot_ly(d, x = ~day, y = ~CORT, type = "scatter", mode = "lines",
            name = "total", line = list(color = "#2171B5")) %>%
      add_trace(y = ~FCORT_nM, name = "free", line = list(color = "#CB181D")) %>%
      layout(xaxis = list(title = "Time (days)"), yaxis = list(title = "nmol/L"))})
  output$p_gceq <- renderPlotly(tsplot(dayl(), "GCEQ_nM", "Free-cortisol equivalents (nmol/L)"))
  output$p_syn <- renderPlotly({
    d <- dayl()
    plot_ly(d, x = ~day, y = ~PREDC, type = "scatter", mode = "lines", name = "prednisolone",
            line = list(color = "#238B45")) %>%
      add_trace(y = ~DEXC, name = "dexamethasone", line = list(color = "#6A51A3")) %>%
      layout(xaxis = list(title = "Time (days)"), yaxis = list(title = "nmol/L"))})
  output$p_crf_pk <- renderPlotly({
    d <- dayl()
    plot_ly(d, x = ~day, y = ~CRIC, type = "scatter", mode = "lines", name = "crinecerfont",
            line = list(color = "#FE9929")) %>%
      add_trace(y = ~TILC, name = "tildacerfont", line = list(color = "#41AB5D")) %>%
      layout(xaxis = list(title = "Time (days)"), yaxis = list(title = "mg/L"))})
  output$tbl_pk <- renderTable({
    d <- dayl()
    data.frame(Compound = c("Cortisol (total)", "Cortisol (free)", "Prednisolone",
                            "Dexamethasone", "Fludrocortisone", "Crinecerfont", "Tildacerfont"),
               Unit = c(rep("nmol/L", 5), "mg/L", "mg/L"),
               Mean = sprintf("%.3g", c(mean(d$CORT), mean(d$FCORT_nM), mean(d$PREDC),
                                        mean(d$DEXC), mean(d$FCC), mean(d$CRIC), mean(d$TILC))),
               Peak = sprintf("%.3g", c(max(d$CORT), max(d$FCORT_nM), max(d$PREDC),
                                        max(d$DEXC), max(d$FCC), max(d$CRIC), max(d$TILC))),
               Trough = sprintf("%.3g", c(min(d$CORT), min(d$FCORT_nM), min(d$PREDC),
                                          min(d$DEXC), min(d$FCC), min(d$CRIC), min(d$TILC))))
  }, striped = TRUE)

  output$p_ohp <- renderPlotly(tsplot(dayl(), "OHP17_ngdL", "17-OHP (ng/dL)", 1200, logy = TRUE,
                                      colour = "#CB181D"))
  output$p_a4  <- renderPlotly(tsplot(dayl(), "A4_ngdL", "Androstenedione (ng/dL)", 30, 160))
  output$p_and <- renderPlotly({
    d <- dayl()
    plot_ly(d, x = ~day, y = ~TESTO, type = "scatter", mode = "lines", name = "testosterone",
            line = list(color = "#6A51A3")) %>%
      add_trace(y = ~KT11, name = "11-ketotestosterone", line = list(color = "#FE9929")) %>%
      layout(xaxis = list(title = "Time (days)"), yaxis = list(title = "nmol/L"))})
  output$p_prec <- renderPlotly({
    d <- dayl()
    plot_ly(d, x = ~day, y = ~PROG, type = "scatter", mode = "lines", name = "progesterone",
            line = list(color = "#2171B5")) %>%
      add_trace(y = ~S11D, name = "11-deoxycortisol", line = list(color = "#238B45")) %>%
      add_trace(y = ~DHEA, name = "DHEA", line = list(color = "#CB181D")) %>%
      layout(xaxis = list(title = "Time (days)"), yaxis = list(title = "nmol/L"))})
  output$dt_steroid <- renderDT({
    d <- dayl()
    k <- d[seq(1, nrow(d), length.out = min(49, nrow(d))), ]
    datatable(data.frame(Hour = round(k$time %% 24, 2),
                         ACTH = round(k$ACTH_pgmL, 1), Cortisol = round(k$CORT),
                         OHP17 = round(k$OHP17_ngdL), A4 = round(k$A4_ngdL),
                         Testosterone = round(k$TESTO, 2), KT11 = round(k$KT11, 2)),
              options = list(pageLength = 8, dom = "tp"), rownames = FALSE)})

  output$vb_control <- renderValueBox({
    v <- pre()$A4_ngdL
    valueBox(if (v <= 160) "Controlled" else if (v <= 320) "Borderline" else "Uncontrolled",
             "Androgen control (androstenedione)", icon = icon("bullseye"),
             color = if (v <= 160) "green" else if (v <= 320) "yellow" else "red")})
  output$vb_dose <- renderValueBox({
    valueBox(sprintf("%.1f", input$hc_dose), "Hydrocortisone (mg/m2/day)",
             icon = icon("prescription-bottle"),
             color = if (input$hc_dose <= 11) "green" else "yellow")})
  output$vb_ba <- renderValueBox({
    valueBox(sprintf("%+.2f", pre()$BAADV), "Bone-age advance (years)",
             icon = icon("bone"), color = "purple")})
  output$p_acth <- renderPlotly(tsplot(dayl(), "ACTH_pgmL", "ACTH (pg/mL)", 10, 50, colour = "#6A51A3"))
  output$p_adr  <- renderPlotly(tsplot(sim(), "ADR", "Adrenal capacity (x reference)", 1))
  output$p_growth <- renderPlotly({
    d <- sim()
    plot_ly(d, x = ~day, y = ~HTSDS, type = "scatter", mode = "lines", name = "height SDS",
            line = list(color = "#2171B5")) %>%
      add_trace(y = ~BAADV, name = "bone-age advance (yr)", line = list(color = "#CB181D")) %>%
      layout(xaxis = list(title = "Time (days)"), yaxis = list(title = "SDS / years"))})
  output$p_bmd <- renderPlotly(tsplot(sim(), "BMDZ", "BMD z-score", 0, colour = "#238B45"))

  output$p_aldo  <- renderPlotly(tsplot(dayl(), "ALDO", "Aldosterone (pmol/L)", 100, 450))
  output$p_pra   <- renderPlotly(tsplot(dayl(), "PRA", "PRA (ng/mL/h)", 0.3, 3, colour = "#CB181D"))
  output$p_navol <- renderPlotly(tsplot(sim(), "NAVOL", "Sodium / volume deficit", 0,
                                        colour = "#FE9929"))
  output$p_fc    <- renderPlotly(tsplot(dayl(), "FCC", "Fludrocortisone (nmol/L)",
                                        colour = "#238B45"))

  output$p_block <- renderPlotly(tsplot(dayl(), "CRF_block_pct", "CRF1 blockade (%)",
                                        colour = "#FE9929"))
  output$p_crf_acth <- renderPlotly({
    d <- dayl()
    plot_ly(d, x = ~CRF_block_pct, y = ~ACTH_pgmL, type = "scatter", mode = "markers",
            marker = list(color = "#6A51A3", size = 5)) %>%
      layout(xaxis = list(title = "CRF1 blockade (%)"), yaxis = list(title = "ACTH (pg/mL)"))})
  # The controls are copied into a plain list rather than read with
  # reactiveValuesToList(): a DT or plotly output writes its own state back as
  # input values, so depending on the whole input object makes these tables
  # invalidate themselves and they never settle in a browser session.
  current_inputs <- reactive({
    list(pheno = input$pheno, sex = input$sex, wt = input$wt, bsa = input$bsa,
         adrenal = input$adrenal, stress = input$stress, sim_days = input$sim_days,
         hc_dose = input$hc_dose, hc_freq = input$hc_freq, pred_dose = input$pred_dose,
         dex_dose = input$dex_dose, fc_dose = input$fc_dose,
         cri_dose = input$cri_dose, til_dose = input$til_dose)
  })

  crf_dr <- reactive({
    doses <- c(0, 50, 100, 200, 400)
    base <- current_inputs(); base$sim_days <- min(90, base$sim_days)
    bind_rows(lapply(doses, function(dd) {
      inp <- base; inp$cri_dose <- dd
      o <- simulate_patient(inp); p <- predose_last(o)
      data.frame(Crinecerfont_mg_day = dd, CRF1_blockade_pct = round(p$CRF_block_pct, 1),
                 ACTH_pgmL = round(p$ACTH_pgmL, 1), OHP17_ngdL = round(p$OHP17_ngdL),
                 A4_ngdL = round(p$A4_ngdL))}))})
  output$dt_crf <- renderDT(datatable(crf_dr(), options = list(dom = "t"), rownames = FALSE))

  scenarios <- reactive({
    base <- current_inputs(); base$sim_days <- min(120, base$sim_days)
    defs <- list(
      "No glucocorticoid"                  = list(hc_dose = 0, pred_dose = 0, dex_dose = 0, cri_dose = 0, til_dose = 0),
      "Hydrocortisone 11 mg/m2/day"        = list(hc_dose = 11, pred_dose = 0, dex_dose = 0, cri_dose = 0, til_dose = 0),
      "Hydrocortisone 17.6 mg/m2/day"      = list(hc_dose = 17.6, pred_dose = 0, dex_dose = 0, cri_dose = 0, til_dose = 0),
      "Hydrocortisone 11 + crinecerfont"   = list(hc_dose = 11, pred_dose = 0, dex_dose = 0, cri_dose = 200, til_dose = 0),
      "Hydrocortisone 11 + tildacerfont"   = list(hc_dose = 11, pred_dose = 0, dex_dose = 0, cri_dose = 0, til_dose = 400),
      "Prednisolone 5 mg/day"              = list(hc_dose = 0, pred_dose = 5, dex_dose = 0, cri_dose = 0, til_dose = 0),
      "Dexamethasone 0.25 mg nocte"        = list(hc_dose = 0, pred_dose = 0, dex_dose = 0.25, cri_dose = 0, til_dose = 0))
    bind_rows(lapply(names(defs), function(nm) {
      inp <- modifyList(base, defs[[nm]])
      o <- simulate_patient(inp); p <- predose_last(o); d <- last_day(o)
      data.frame(Scenario = nm, ACTH_pgmL = round(p$ACTH_pgmL, 1),
                 OHP17_ngdL = round(p$OHP17_ngdL), A4_ngdL = round(p$A4_ngdL),
                 Mean_cortisol_nmolL = round(mean(d$CORT)),
                 PRA = round(p$PRA, 2))}))})
  output$dt_compare <- renderDT(datatable(scenarios(), options = list(dom = "t"), rownames = FALSE))
  output$p_compare <- renderPlotly({
    s <- scenarios()
    plot_ly(s, x = ~Scenario, y = ~A4_ngdL, type = "bar",
            marker = list(color = "#2171B5")) %>%
      layout(yaxis = list(title = "Pre-dose androstenedione (ng/dL)"),
             xaxis = list(title = "", tickangle = -25), margin = list(b = 140))})

  output$txt_about <- renderUI(HTML(
    "<p>39 ordinary differential equations in hours. The adrenal pathway is solved as an
     intracellular flux partition: at each enzymatic node the flux divides between the competing
     enzymes and the secretion of the intermediate into plasma, in proportion to pseudo-first-order
     rates. Loss of CYP21A2 therefore re-routes flux mechanistically rather than through a fitted
     shunt.</p>
     <p>The healthy adrenal is the model's reference steady state, and congenital adrenal
     hyperplasia is the single perturbation <code>f21</code>. Glucocorticoid feedback acts through a
     genomic effect site, so a dose given in the evening still suppresses the following morning.
     Hydrocortisone is dosed into the cortisol compartment, because hydrocortisone is cortisol, and
     cortisol binding to corticosteroid-binding globulin saturates, so the free fraction rises with
     the dose.</p>
     <p>Calibrated against the CAHtalyst adult and paediatric phase 3 trials of crinecerfont
     (PMID 38828955, PMID 38828945), the tildacerfont phase 2 studies (PMID 34146101), hydrocortisone
     pharmacokinetics (PMID 15355454) and the 2018 Endocrine Society guideline (PMID 30272171).
     49 of 51 calibration checks pass; the two recorded misses are listed in
     cah_validation_report.md.</p>
     <p><b>This dashboard is a research tool. It is not a medical device and must not be used to
     choose a dose for a patient.</b></p>"))
  output$tbl_states <- renderTable({
    st <- names(init(cah_mod))
    data.frame(Group = c(rep("HPA axis", 4), rep("Adrenal steroids", 15),
                         rep("Mineralocorticoid axis", 3), rep("Growth and bone", 3),
                         rep("Drug PK", length(st) - 25), rep("Cumulative exposure", 1))[seq_along(st)],
               State = st)
  }, striped = TRUE)
}

shinyApp(ui, server)
