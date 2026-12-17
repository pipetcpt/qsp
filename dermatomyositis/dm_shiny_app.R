# =============================================================================
#  DERMATOMYOSITIS QSP — INTERACTIVE DASHBOARD
#  피부근염 QSP 인터랙티브 대시보드
#  dm_shiny_app.R
# =============================================================================
#
#  This app does NOT contain a model. It sources dm_mrgsolve_model.R and drives
#  that one. The previous version carried its own deSolve re-implementation of
#  the ODEs, and the two had silently drifted apart - different initial
#  conditions, a different baricitinib equation, one compartment missing - so
#  the dashboard and the model file disagreed about the same patient. There is
#  now exactly one set of equations in this directory.
#
#  Run with:  shiny::runApp("dm_shiny_app.R")
#  (or set DM_DIR if the working directory is elsewhere)
# =============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(shinydashboard)
  library(plotly)
  library(DT)
})

# source() evaluates in the global environment, so the guard flag has to be set
# there too or the model file would run its whole demo on startup.
assign("DM_SOURCE_ONLY", TRUE, envir = globalenv())
.dm_dir <- if (nzchar(Sys.getenv("DM_DIR"))) Sys.getenv("DM_DIR") else "."
source(file.path(.dm_dir, "dm_mrgsolve_model.R"))

PAL <- c("#455A64", "#1565C0", "#00838F", "#2E7D32",
         "#AD1457", "#E65100", "#6A1B9A", "#827717")

SCEN_NAMES <- names(dm_scenarios(365))

# -----------------------------------------------------------------------------
#  helpers
# -----------------------------------------------------------------------------
line_plot <- function(df, ycols, labels, ytitle, colors = PAL, xmax = NULL) {
  p <- plot_ly()
  for (i in seq_along(ycols)) {
    p <- add_trace(p, x = df$week, y = df[[ycols[i]]], type = "scatter",
                   mode = "lines", name = labels[i],
                   line = list(color = colors[(i - 1) %% length(colors) + 1], width = 2.2))
  }
  layout(p,
         xaxis = list(title = "Week", range = if (is.null(xmax)) NULL else c(0, xmax)),
         yaxis = list(title = ytitle),
         hovermode = "x unified",
         legend = list(orientation = "h", y = -0.2),
         margin = list(t = 30))
}

scen_plot <- function(dfs, col, ytitle, hline = NULL) {
  p <- plot_ly()
  for (i in seq_along(dfs)) {
    d <- dfs[[i]]
    p <- add_trace(p, x = d$week, y = d[[col]], type = "scatter", mode = "lines",
                   name = names(dfs)[i],
                   line = list(color = PAL[(i - 1) %% length(PAL) + 1], width = 2.2))
  }
  p <- layout(p, xaxis = list(title = "Week"), yaxis = list(title = ytitle),
              hovermode = "x unified",
              legend = list(orientation = "h", y = -0.25), margin = list(t = 30))
  if (!is.null(hline)) {
    p <- add_segments(p, x = 0, xend = max(dfs[[1]]$week), y = hline, yend = hline,
                      line = list(dash = "dash", color = "grey", width = 1),
                      showlegend = FALSE)
  }
  p
}

# =============================================================================
#  UI
# =============================================================================
ui <- dashboardPage(
  skin = "purple",
  dashboardHeader(title = "Dermatomyositis QSP", titleWidth = 300),

  dashboardSidebar(
    width = 300,
    sidebarMenu(
      id = "tabs",
      menuItem("Patient profile",      tabName = "profile",  icon = icon("user")),
      menuItem("Drug PK",              tabName = "pk",       icon = icon("pills")),
      menuItem("Immune pharmacodynamics", tabName = "pd",    icon = icon("dna")),
      menuItem("Clinical endpoints",   tabName = "clin",     icon = icon("heart-pulse")),
      menuItem("Scenario comparison",  tabName = "scen",     icon = icon("chart-line")),
      menuItem("Muscle & vessel",      tabName = "bio",      icon = icon("microscope")),
      menuItem("Virtual trial (TIS)",  tabName = "trial",    icon = icon("flask")),
      menuItem("Model notes",          tabName = "about",    icon = icon("circle-info"))
    ),
    hr(),
    h5("  Patient", style = "margin-left:15px;color:#fff"),
    sliderInput("wt",   "Body weight (kg)",            40, 120, 70, 1),
    sliderInput("sev",  "Autoimmune drive (1 = typical)", 0.5, 1.8, 1.0, 0.05),
    sliderInput("cap0", "Capillary density at presentation", 0.40, 0.95, 0.70, 0.01),
    sliderInput("mus0", "Myofibre mass at presentation",     0.60, 0.98, 0.92, 0.01),
    checkboxInput("mda5",  "Anti-MDA5 positive", FALSE),
    checkboxInput("tif1g", "Anti-TIF1-gamma positive", FALSE),
    hr(),
    h5("  Therapy", style = "margin-left:15px;color:#fff"),
    sliderInput("pred", "Prednisone (mg/kg/day)", 0, 1.5, 1.0, 0.1),
    checkboxInput("taper", "Taper over 10 months", TRUE),
    sliderInput("mtx",  "Methotrexate (mg/week)", 0, 25, 0, 2.5),
    sliderInput("ivig", "IVIG (g/kg every 4 weeks)", 0, 2, 0, 0.5),
    checkboxInput("rtx",  "Rituximab 1 g x2 (repeat at 6 months)", FALSE),
    sliderInput("bari", "Baricitinib (mg/day)", 0, 8, 0, 1),
    hr(),
    sliderInput("weeks", "Simulate (weeks)", 12, 104, 52, 4)
  ),

  dashboardBody(
    tags$head(tags$style(HTML("
      .content-wrapper { background-color: #f6f6f9; }
      .small-note { color:#666; font-size:12px; }
    "))),
    tabItems(

      # ---------------------------------------------------------------- profile
      tabItem("profile",
        fluidRow(
          valueBoxOutput("vb_mmt",   width = 3),
          valueBoxOutput("vb_ck",    width = 3),
          valueBoxOutput("vb_cdasi", width = 3),
          valueBoxOutput("vb_tis",   width = 3)
        ),
        fluidRow(
          box(title = "Patient at presentation", width = 6, status = "primary",
              solidHeader = TRUE, tableOutput("tbl_base"),
              p(class = "small-note",
                "Baseline values are the model state at diagnosis. The typical
                 patient is set to the ProDERM trial baseline means.")),
          box(title = "Serology and phenotype", width = 6, status = "primary",
              solidHeader = TRUE, tableOutput("tbl_sero"))
        ),
        fluidRow(
          box(title = "Core set measures over time", width = 12, status = "info",
              solidHeader = TRUE, plotlyOutput("p_csm", height = 330))
        )
      ),

      # --------------------------------------------------------------------- pk
      tabItem("pk",
        fluidRow(
          box(title = "Prednisolone (mg/L)", width = 6, status = "primary",
              solidHeader = TRUE, plotlyOutput("p_pk_pred", height = 290)),
          box(title = "Exogenous IgG above endogenous (g/L)", width = 6,
              status = "primary", solidHeader = TRUE,
              plotlyOutput("p_pk_ivig", height = 290))
        ),
        fluidRow(
          box(title = "Methotrexate and polyglutamates", width = 6,
              status = "primary", solidHeader = TRUE,
              plotlyOutput("p_pk_mtx", height = 290)),
          box(title = "Rituximab and baricitinib (mg/L)", width = 6,
              status = "primary", solidHeader = TRUE,
              plotlyOutput("p_pk_bio", height = 290))
        ),
        fluidRow(
          box(title = "Pharmacokinetic parameters in use", width = 12,
              status = "info", solidHeader = TRUE, DTOutput("tbl_pk"))
        )
      ),

      # --------------------------------------------------------------------- pd
      tabItem("pd",
        fluidRow(
          box(title = "Interferon: ligand vs transduced signal", width = 6,
              status = "primary", solidHeader = TRUE,
              plotlyOutput("p_ifn", height = 290),
              p(class = "small-note",
                "A JAK inhibitor separates these two curves: it blocks
                 transduction, so the ISG score falls while interferon output
                 does not. A glucocorticoid lowers both.")),
          box(title = "B cells, plasma cells, autoantibody", width = 6,
              status = "primary", solidHeader = TRUE,
              plotlyOutput("p_bcell", height = 290),
              p(class = "small-note",
                "Rituximab empties the CD20+ pool within days; autoantibody
                 falls on the plasma-cell half-life, and only part of the way,
                 because the long-lived pool is CD20-negative."))
        ),
        fluidRow(
          box(title = "Complement and the capillary bed", width = 6,
              status = "primary", solidHeader = TRUE,
              plotlyOutput("p_comp", height = 290)),
          box(title = "T-cell compartments", width = 6, status = "primary",
              solidHeader = TRUE, plotlyOutput("p_tcell", height = 290))
        )
      ),

      # ------------------------------------------------------------------- clin
      tabItem("clin",
        fluidRow(
          box(title = "MMT-8 (0-150)", width = 6, status = "primary",
              solidHeader = TRUE, plotlyOutput("p_mmt", height = 290)),
          box(title = "Creatine kinase (U/L)", width = 6, status = "primary",
              solidHeader = TRUE, plotlyOutput("p_ck", height = 290))
        ),
        fluidRow(
          box(title = "CDASI activity (0-100)", width = 6, status = "primary",
              solidHeader = TRUE, plotlyOutput("p_cdasi", height = 290)),
          box(title = "FVC (% predicted)", width = 6, status = "primary",
              solidHeader = TRUE, plotlyOutput("p_fvc", height = 290))
        ),
        fluidRow(
          box(title = "Total Improvement Score, 2016 ACR/EULAR", width = 12,
              status = "info", solidHeader = TRUE,
              plotlyOutput("p_tis", height = 300),
              p(class = "small-note",
                "Dashed lines: minimal (20), moderate (40) and major (60)
                 improvement for adult DM/PM."))
        )
      ),

      # ------------------------------------------------------------------- scen
      tabItem("scen",
        fluidRow(
          box(title = "Scenarios to compare", width = 12, status = "primary",
              solidHeader = TRUE,
              checkboxGroupInput("scen_pick", NULL, choices = SCEN_NAMES,
                                 selected = SCEN_NAMES[c(1, 2, 4, 6)], inline = FALSE))
        ),
        fluidRow(
          box(title = "MMT-8", width = 6, status = "info", solidHeader = TRUE,
              plotlyOutput("s_mmt", height = 290)),
          box(title = "Total Improvement Score", width = 6, status = "info",
              solidHeader = TRUE, plotlyOutput("s_tis", height = 290))
        ),
        fluidRow(
          box(title = "CDASI activity", width = 6, status = "info",
              solidHeader = TRUE, plotlyOutput("s_cdasi", height = 290)),
          box(title = "FVC (% predicted)", width = 6, status = "info",
              solidHeader = TRUE, plotlyOutput("s_fvc", height = 290))
        ),
        fluidRow(
          box(title = "Week 24 and week 52 summary", width = 12,
              status = "primary", solidHeader = TRUE, DTOutput("s_tbl"))
        )
      ),

      # -------------------------------------------------------------------- bio
      tabItem("bio",
        fluidRow(
          box(title = "Capillary density and myofibre mass", width = 6,
              status = "primary", solidHeader = TRUE,
              plotlyOutput("b_struct", height = 300),
              p(class = "small-note",
                "Ischaemic necrosis has a threshold in capillary loss, which is
                 what makes the lesion perifascicular rather than uniform.")),
          box(title = "Where the necrosis is coming from", width = 6,
              status = "primary", solidHeader = TRUE,
              plotlyOutput("b_nec", height = 300))
        ),
        fluidRow(
          box(title = "Lung: alveolitis vs fibrosis", width = 6,
              status = "primary", solidHeader = TRUE,
              plotlyOutput("b_lung", height = 290),
              p(class = "small-note",
                "Alveolitis resolves with treatment; fibrosis essentially does
                 not. Anti-MDA5 moves this axis, not the muscle axis.")),
          box(title = "Biomarker reference ranges", width = 6, status = "info",
              solidHeader = TRUE, DTOutput("b_ref"))
        )
      ),

      # ------------------------------------------------------------------ trial
      tabItem("trial",
        fluidRow(
          box(width = 12, status = "warning", solidHeader = TRUE,
              title = "Virtual trial",
              fluidRow(
                column(4, selectInput("tr_scen", "Arm", SCEN_NAMES,
                                      selected = SCEN_NAMES[4])),
                column(3, numericInput("tr_n", "Patients", 200, 50, 600, 50)),
                column(3, numericInput("tr_wk", "Assessment (weeks)", 16, 4, 104, 4)),
                column(2, br(), actionButton("tr_go", "Run", class = "btn-primary"))
              ),
              p(class = "small-note",
                "Patients are drawn from the model between-patient distribution
                 and each one is scored against that same patient own week-0
                 values. Trial means are means over responders and
                 non-responders together, which is why a single typical patient
                 cannot reproduce them."))
        ),
        fluidRow(
          box(title = "TIS distribution", width = 7, status = "primary",
              solidHeader = TRUE, plotlyOutput("t_hist", height = 320)),
          box(title = "Response rates", width = 5, status = "primary",
              solidHeader = TRUE, tableOutput("t_rates"))
        ),
        fluidRow(
          box(title = "Arm summary over time", width = 12, status = "info",
              solidHeader = TRUE, DTOutput("t_tbl"))
        )
      ),

      # ------------------------------------------------------------------ about
      tabItem("about",
        fluidRow(
          box(title = "What this model is", width = 12, status = "primary",
              solidHeader = TRUE, htmlOutput("about_html"))
        )
      )
    )
  )
)

# =============================================================================
#  SERVER
# =============================================================================
server <- function(input, output, session) {

  # ---- the custom regimen the sidebar describes ---------------------------
  custom <- reactive({
    days <- input$weeks * 7
    wt <- input$wt
    evs <- list()
    if (input$pred > 0)
      evs[[length(evs) + 1]] <- ev(cmt = "PRED_GUT", amt = input$pred * wt,
                                   ii = 24, addl = days - 1)
    if (input$mtx > 0)
      evs[[length(evs) + 1]] <- ev(cmt = "MTX_GUT", amt = input$mtx,
                                   ii = 168, addl = ceiling(days / 7) - 1)
    if (input$ivig > 0)
      evs[[length(evs) + 1]] <- ev(cmt = "IVIG_C", amt = input$ivig * wt,
                                   ii = 672, addl = ceiling(days / 28) - 1)
    if (isTRUE(input$rtx)) {
      evs[[length(evs) + 1]] <- ev(cmt = "RTX_C", amt = 1000, ii = 336, addl = 1)
      if (days > 190)
        evs[[length(evs) + 1]] <- ev(cmt = "RTX_C", amt = 1000, ii = 336,
                                     addl = 1, time = 4344)
    }
    if (input$bari > 0)
      evs[[length(evs) + 1]] <- ev(cmt = "BARI_GUT", amt = input$bari,
                                   ii = 24, addl = days - 1)

    list(
      par = list(WT = wt, SEV = input$sev, CAP0P = input$cap0, MUS0P = input$mus0,
                 MDA5 = as.numeric(input$mda5), TIF1G = as.numeric(input$tif1g),
                 TAPER = as.numeric(isTRUE(input$taper) && input$pred > 0)),
      ev = if (length(evs)) Reduce(c, evs) else NULL
    )
  })

  sim <- reactive({
    d <- dm_run_tis(custom(), end = input$weeks * 7 * 24, delta = 12)
    d$week <- d$time / 168
    d
  })

  base_row <- reactive(sim()[1, ])
  last_row <- reactive(sim()[nrow(sim()), ])

  # ---- value boxes --------------------------------------------------------
  output$vb_mmt <- renderValueBox({
    r <- last_row(); b <- base_row()
    valueBox(sprintf("%.0f", r$MMT8),
             sprintf("MMT-8 (from %.0f)", b$MMT8), icon = icon("dumbbell"),
             color = if (r$MMT8 > b$MMT8) "green" else "red")
  })
  output$vb_ck <- renderValueBox({
    r <- last_row(); b <- base_row()
    valueBox(sprintf("%.0f", r$CK), sprintf("CK U/L (from %.0f)", b$CK),
             icon = icon("vial"), color = if (r$CK < b$CK) "green" else "red")
  })
  output$vb_cdasi <- renderValueBox({
    r <- last_row(); b <- base_row()
    valueBox(sprintf("%.1f", r$CDASI), sprintf("CDASI (from %.1f)", b$CDASI),
             icon = icon("hand-dots"), color = if (r$CDASI < b$CDASI) "green" else "red")
  })
  output$vb_tis <- renderValueBox({
    r <- last_row()
    valueBox(sprintf("%.0f", r$TIS), paste0("TIS - ", r$TIS_CAT),
             icon = icon("chart-simple"),
             color = switch(r$TIS_CAT, none = "red", minimal = "yellow",
                            moderate = "blue", major = "green", "black"))
  })

  # ---- profile tab --------------------------------------------------------
  output$tbl_base <- renderTable({
    b <- base_row()
    data.frame(
      Measure = c("MMT-8 (0-150)", "Creatine kinase (U/L)", "CDASI activity",
                  "IFN-stimulated gene score", "FVC (% predicted)",
                  "Capillary density (% of normal)", "Myofibre mass (% of normal)"),
      Value = c(sprintf("%.0f", b$MMT8), sprintf("%.0f", b$CK),
                sprintf("%.1f", b$CDASI), sprintf("%.2f", b$ISG),
                sprintf("%.0f", b$FVC), sprintf("%.0f", 100 * b$CAP),
                sprintf("%.0f", 100 * b$MUS))
    )
  }, striped = TRUE)

  output$tbl_sero <- renderTable({
    data.frame(
      Feature = c("Anti-MDA5", "Anti-TIF1-gamma", "Autoimmune drive (SEV)",
                  "Body weight", "Phenotype"),
      Value = c(if (input$mda5) "positive" else "negative",
                if (input$tif1g) "positive" else "negative",
                sprintf("%.2f", input$sev),
                sprintf("%.0f kg", input$wt),
                if (input$mda5) "amyopathic, rapidly progressive ILD"
                else if (input$tif1g) "paraneoplastic pattern, severe skin"
                else "classic dermatomyositis")
    )
  }, striped = TRUE)

  output$p_csm <- renderPlotly({
    d <- sim()
    p <- plot_ly()
    for (i in seq_along(c("PHYSGA", "PTGA", "HAQ", "EXTRA"))) {
      cl <- c("PHYSGA", "PTGA", "HAQ", "EXTRA")[i]
      p <- add_trace(p, x = d$week, y = d[[cl]], type = "scatter", mode = "lines",
                     name = cl, line = list(color = PAL[i], width = 2.2),
                     yaxis = if (cl == "HAQ") "y2" else "y")
    }
    layout(p, xaxis = list(title = "Week"),
           yaxis = list(title = "0-10 scales"),
           yaxis2 = list(title = "HAQ (0-3)", overlaying = "y", side = "right"),
           hovermode = "x unified", legend = list(orientation = "h", y = -0.2))
  })

  # ---- PK tab -------------------------------------------------------------
  output$p_pk_pred <- renderPlotly(
    line_plot(sim(), "CONC_PRED", "Prednisolone", "mg/L"))
  output$p_pk_ivig <- renderPlotly(
    line_plot(sim(), "CONC_IVIG", "IgG above endogenous", "g/L", PAL[3]))
  output$p_pk_mtx <- renderPlotly(
    line_plot(sim(), c("CONC_MTX", "MTX_PG"),
              c("Methotrexate (mg/L)", "Polyglutamates (mg)"), "concentration / amount",
              PAL[c(4, 5)]))
  output$p_pk_bio <- renderPlotly(
    line_plot(sim(), c("CONC_RTX", "CONC_BARI"),
              c("Rituximab", "Baricitinib"), "mg/L", PAL[c(6, 2)]))

  output$tbl_pk <- renderDT({
    p <- as.list(param(mod_dm))
    data.frame(
      Drug = c("Prednisolone", "Prednisolone", "Prednisolone",
               "IgG (IVIG)", "IgG (IVIG)",
               "Methotrexate", "Methotrexate", "Methotrexate",
               "Rituximab", "Rituximab", "Rituximab",
               "Baricitinib", "Baricitinib", "Baricitinib"),
      Parameter = c("CL (L/h)", "Vc (L)", "F",
                    "V1 (L)", "FcRn: k0 (1/h) x max fold",
                    "CL (L/h)", "Vc (L)", "ka (1/h)",
                    "CL (L/h)", "V1 (L)", "V2 (L)",
                    "CL (L/h)", "V (L)", "F"),
      Value = c(as.character(c(p$PCL, p$PV1, p$PF1, p$IVV1)),
                sprintf("%.2e x (1 + %.2f)", p$IVK0, p$IVFMAX),
                as.character(c(p$MCL, p$MV1, p$MKA,
                               p$RCL, p$RV1, p$RV2,
                               p$BCL, p$BV1, p$BF1))),
      stringsAsFactors = FALSE
    )
  }, options = list(pageLength = 14, dom = "t"), rownames = FALSE)

  # ---- PD tab -------------------------------------------------------------
  output$p_ifn <- renderPlotly(
    line_plot(sim(), c("IFN", "ISG"),
              c("Interferon ligand", "ISG score (measured)"),
              "fold over healthy", PAL[c(6, 2)]))
  output$p_bcell <- renderPlotly(
    line_plot(sim(), c("BCELL", "PLASMA", "AAB"),
              c("CD20+ B cells", "Plasma cells", "Autoantibody"),
              "fraction / titre", PAL[c(2, 4, 5)]))
  output$p_comp <- renderPlotly(
    line_plot(sim(), c("COMP", "CAP"),
              c("Activated complement", "Capillary density"),
              "value", PAL[c(5, 3)]))
  output$p_tcell <- renderPlotly(
    line_plot(sim(), c("CD8", "TREG", "TH17"),
              c("CD8 activity", "Treg", "Th17"), "fold over healthy",
              PAL[c(5, 4, 6)]))

  # ---- clinical tab -------------------------------------------------------
  output$p_mmt   <- renderPlotly(line_plot(sim(), "MMT8", "MMT-8", "0-150", PAL[2]))
  output$p_ck    <- renderPlotly(line_plot(sim(), "CK", "CK", "U/L", PAL[5]))
  output$p_cdasi <- renderPlotly(line_plot(sim(), "CDASI", "CDASI activity", "0-100", PAL[6]))
  output$p_fvc   <- renderPlotly(line_plot(sim(), "FVC", "FVC", "% predicted", PAL[3]))

  output$p_tis <- renderPlotly({
    d <- sim()
    p <- plot_ly(x = d$week, y = d$TIS, type = "scatter", mode = "lines",
                 name = "TIS", line = list(color = PAL[2], width = 2.5))
    for (h in c(20, 40, 60))
      p <- add_segments(p, x = 0, xend = max(d$week), y = h, yend = h,
                        line = list(dash = "dash", color = "grey", width = 1),
                        showlegend = FALSE)
    layout(p, xaxis = list(title = "Week"),
           yaxis = list(title = "Total Improvement Score", range = c(0, 100)),
           hovermode = "x unified")
  })

  # ---- scenario tab -------------------------------------------------------
  scen_runs <- reactive({
    picks <- input$scen_pick
    validate(need(length(picks) > 0, "Select at least one scenario."))
    all <- dm_scenarios(input$weeks * 7, input$wt)
    out <- lapply(picks, function(nm) {
      d <- dm_run_tis(all[[nm]], extra = list(SEV = input$sev),
                      end = input$weeks * 7 * 24, delta = 24)
      d$week <- d$time / 168
      d
    })
    names(out) <- picks
    out
  })

  output$s_mmt   <- renderPlotly(scen_plot(scen_runs(), "MMT8",  "MMT-8 (0-150)"))
  output$s_tis   <- renderPlotly(scen_plot(scen_runs(), "TIS",   "TIS", hline = 40))
  output$s_cdasi <- renderPlotly(scen_plot(scen_runs(), "CDASI", "CDASI activity"))
  output$s_fvc   <- renderPlotly(scen_plot(scen_runs(), "FVC",   "FVC (% predicted)"))

  output$s_tbl <- renderDT({
    runs <- scen_runs()
    do.call(rbind, lapply(names(runs), function(nm) {
      d <- runs[[nm]]
      g <- function(w, col) {
        if (max(d$week) < w) return(NA_real_)
        round(d[[col]][which.min(abs(d$week - w))], 1)
      }
      data.frame(Scenario = nm,
                 MMT8_w24 = g(24, "MMT8"), CK_w24 = g(24, "CK"),
                 CDASI_w24 = g(24, "CDASI"), TIS_w24 = g(24, "TIS"),
                 MMT8_w52 = g(52, "MMT8"), CDASI_w52 = g(52, "CDASI"),
                 FVC_w52 = g(52, "FVC"), TIS_w52 = g(52, "TIS"))
    }))
  }, options = list(dom = "t", scrollX = TRUE), rownames = FALSE)

  # ---- biology tab --------------------------------------------------------
  output$b_struct <- renderPlotly(
    line_plot(sim(), c("CAP", "MUS"),
              c("Capillary density", "Myofibre mass"), "fraction of normal",
              PAL[c(3, 2)]))

  output$b_nec <- renderPlotly({
    d <- sim(); p <- as.list(param(mod_dm))
    isch <- pmax(0, 1 - d$CAP)
    f_isch <- p$MNISCH * isch^p$MISCHH / (p$MISCH50^p$MISCHH + isch^p$MISCHH)
    f_cd8  <- p$MNCD8 * pmax(0, d$CD8 - 1)
    tot <- f_isch + f_cd8
    dd <- data.frame(week = d$week,
                     Ischaemia = 100 * f_isch / pmax(tot, 1e-12),
                     CD8 = 100 * f_cd8 / pmax(tot, 1e-12))
    line_plot(dd, c("Ischaemia", "CD8"),
              c("Ischaemic (capillary loss)", "CD8 cytotoxic"),
              "% of the modelled necrosis rate", PAL[c(3, 5)])
  })

  output$b_lung <- renderPlotly(
    line_plot(sim(), c("ALV", "FIB"), c("Alveolitis", "Fibrosis"),
              "burden (arbitrary)", PAL[c(6, 4)]))

  output$b_ref <- renderDT({
    data.frame(
      Biomarker = c("MMT-8 (0-150)", "Creatine kinase", "CDASI activity",
                    "IFN score (fold over healthy)", "FVC", "TIS"),
      `Healthy / normal` = c("150", "< 200 U/L", "0", "1.0", "> 80%", "-"),
      `Active DM (published)` = c("mean 121-133", "DM median 415 U/L (IQR 71-3000)",
                                  "mean 23.4 (SD 12.9)", "about 2.9",
                                  "66.8% median if MDA5+ ILD",
                                  "minimal 20 / moderate 40 / major 60"),
      check.names = FALSE
    )
  }, options = list(dom = "t"), rownames = FALSE)

  # ---- virtual trial tab --------------------------------------------------
  trial_res <- eventReactive(input$tr_go, {
    sc <- dm_scenarios(input$tr_wk * 7, input$wt)[[input$tr_scen]]
    wks <- sort(unique(c(4, 12, 16, 24, input$tr_wk)))
    wks <- wks[wks <= input$tr_wk]
    tr <- dm_trial(sc, n = input$tr_n, weeks = wks,
                   extra = list(SEV = input$sev, MDA5 = as.numeric(input$mda5)))
    # A patient drawn at the mild end of the severity range can fail the entry
    # criteria, and with the sliders at their gentlest NO virtual patient
    # qualifies. That is a legitimate answer, not an error, so say so instead
    # of handing an empty frame to the plots.
    validate(need(nrow(tr) > 0,
                  "No virtual patient met the entry criteria at this severity."))
    tr
  }, ignoreNULL = FALSE)

  output$t_hist <- renderPlotly({
    tr <- trial_res()
    d <- tr[tr$week == max(tr$week), ]
    p <- plot_ly(x = d$TIS, type = "histogram", nbinsx = 20,
                 marker = list(color = PAL[2]))
    for (h in c(20, 40, 60))
      p <- add_segments(p, x = h, xend = h, y = 0, yend = max(table(cut(d$TIS, 20))),
                        line = list(dash = "dash", color = "grey"), showlegend = FALSE)
    layout(p, xaxis = list(title = sprintf("TIS at week %g", max(tr$week))),
           yaxis = list(title = "patients"), bargap = 0.05)
  })

  output$t_rates <- renderTable({
    tr <- trial_res()
    d <- tr[tr$week == max(tr$week), ]
    data.frame(
      Outcome = c("TIS >= 20 (minimal)", "TIS >= 40 (moderate)",
                  "TIS >= 60 (major)", "mean TIS", "median TIS"),
      Value = c(sprintf("%.0f%%", 100 * mean(d$TIS >= 20)),
                sprintf("%.0f%%", 100 * mean(d$TIS >= 40)),
                sprintf("%.0f%%", 100 * mean(d$TIS >= 60)),
                sprintf("%.1f", mean(d$TIS)),
                sprintf("%.1f", median(d$TIS)))
    )
  }, striped = TRUE)

  output$t_tbl <- renderDT(
    dm_trial_summary(trial_res()),
    options = list(dom = "t", scrollX = TRUE), rownames = FALSE)

  # ---- about --------------------------------------------------------------
  output$about_html <- renderUI(HTML('
    <p>Adult dermatomyositis is driven by a type I interferon signature acting
    on two largely separate target tissues, and this model is built around that
    split.</p>
    <ul>
      <li><b>Muscle</b> is injured mainly through the vessel: autoantibody and
      complement deposit C5b-9 on endomysial capillaries, capillaries drop out,
      and the fibres furthest from the remaining supply become ischaemic. The
      ischaemic term has a threshold in capillary loss, which is what makes the
      lesion perifascicular rather than uniform.</li>
      <li><b>Skin</b> is injured by interferon directly. CDASI tracks the ISG
      score, not the enzymes - which is why the rash is steroid-refractory
      while the muscle responds, and why JAK inhibition clears it.</li>
      <li><b>Lung</b> is a third axis: alveolitis that can resolve, and
      fibrosis that essentially cannot. The anti-MDA5 switch moves this axis
      and lowers the enzyme leak, so an MDA5-positive patient here is
      clinically amyopathic and still loses lung function.</li>
    </ul>
    <p>Interferon <i>ligand</i> and interferon <i>signal</i> are separate
    states. A glucocorticoid acts largely on ligand production and on the
    cellular infiltrate; baricitinib acts only on JAK1/TYK2 transduction. The
    different endpoint profiles of the two drugs are an output of that
    structure, not an input.</p>
    <p><b>This model is for education and research. It must not be used for
    clinical decisions.</b> See <code>dm_validation_report.md</code> for what
    was checked and what it misses.</p>'))
}

shinyApp(ui, server)
