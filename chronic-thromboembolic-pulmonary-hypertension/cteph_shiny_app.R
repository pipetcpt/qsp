## ============================================================
## CTEPH QSP Model - Shiny dashboard (v2)
## Chronic Thromboembolic Pulmonary Hypertension
## ------------------------------------------------------------
## The app sources cteph_model_code.R; it does NOT carry its own
## copy of the equations.  (The v1 app embedded a second, slightly
## different model, so the dashboard and the analysis script could
## disagree without anyone noticing.)
##
## Run:  shiny::runApp("cteph_shiny_app.R")
## ============================================================

## mrgsolve must be attached BEFORE shiny: mrgsolve exports req(),
## which would otherwise mask shiny::req() and break every output
## that guards on it.  Every req() below is written shiny::req() as
## well, so the order cannot silently matter.
suppressMessages(library(mrgsolve))
source("cteph_model_code.R")
if (file.exists("cteph_calibrated_params.R")) {
  source("cteph_calibrated_params.R")
  cteph_mod <- param(cteph_mod, cteph_fitted)
}

suppressMessages({
  library(shiny); library(shinydashboard); library(dplyr); library(tidyr)
  library(ggplot2); library(plotly); library(DT)
})

PAL <- c("#2F6DB5", "#C0392B", "#1E8A6E", "#B8860B", "#7D3C98",
         "#1A5276", "#D35400", "#566573")

gg <- function(d, x, y, colour = NULL, ylab = "", title = "", hline = NULL) {
  p <- ggplot(d, aes(.data[[x]], .data[[y]],
                     colour = if (is.null(colour)) NULL else .data[[colour]])) +
    geom_line(linewidth = 0.9)
  if (!is.null(hline)) p <- p + geom_hline(yintercept = hline, linetype = "dashed",
                                           colour = "grey45", linewidth = 0.4)
  p + scale_colour_manual(values = PAL, name = NULL) +
    labs(x = "Week", y = ylab, title = title) +
    theme_bw(base_size = 12) +
    theme(plot.title = element_text(face = "bold", size = 12),
          legend.position = "bottom")
}
plt <- function(p) ggplotly(p) %>% layout(legend = list(orientation = "h", y = -0.2))

## ---- the eight library scenarios ----------------------------
SCEN <- list(
  "Anticoagulation only"            = list(),
  "No anticoagulation"              = list(ac = 0),
  "Riociguat 2.5 mg TID"            = list(rio_mg = 2.5),
  "Macitentan 10 mg QD"             = list(mac_mg = 10),
  "Riociguat + macitentan"          = list(rio_mg = 2.5, mac_mg = 10),
  "SC treprostinil 30 ng/kg/min"    = list(tre_ng = 30),
  "BPA x6 + riociguat"              = list(rio_mg = 2.5, bpa_n = 6, bpa_frac = 0.18),
  "PEA + riociguat"                 = list(rio_mg = 2.5, pea_frac = 0.85)
)

## ============================================================
## UI
## ============================================================
ui <- dashboardPage(
  dashboardHeader(title = "CTEPH QSP model v2", titleWidth = 280),
  dashboardSidebar(
    width = 280,
    sidebarMenu(
      id = "tabs",
      menuItem("Patient profile",      tabName = "profile",  icon = icon("user")),
      menuItem("Pharmacokinetics",     tabName = "pk",       icon = icon("pills")),
      menuItem("Pulmonary vasculature",tabName = "vessel",   icon = icon("lungs")),
      menuItem("Haemodynamics",        tabName = "haemo",    icon = icon("heart-pulse")),
      menuItem("Right ventricle",      tabName = "rv",       icon = icon("heart")),
      menuItem("Clinical endpoints",   tabName = "endpoint", icon = icon("person-walking")),
      menuItem("Risk & biomarkers",    tabName = "risk",     icon = icon("flask")),
      menuItem("Scenario comparison",  tabName = "compare",  icon = icon("layer-group")),
      menuItem("Model & calibration",  tabName = "about",    icon = icon("book"))
    ),
    hr(),
    sliderInput("weeks", "Simulate (weeks)", 4, 260, 104, step = 4),
    h4("Treatment", style = "padding-left:15px"),
    checkboxInput("ac",  "Anticoagulation", TRUE),
    sliderInput("rio", "Riociguat (mg TID)",        0, 2.5, 0,  step = 0.5),
    sliderInput("mac", "Macitentan (mg QD)",        0, 10,  0,  step = 1),
    sliderInput("tre", "SC treprostinil (ng/kg/min)", 0, 60, 0, step = 5),
    h4("Procedures", style = "padding-left:15px"),
    sliderInput("pea", "PEA: obstruction cleared", 0, 0.95, 0, step = 0.05),
    sliderInput("bpan", "BPA sessions",            0, 10,   0, step = 1),
    sliderInput("bpaf", "BPA: opened per session", 0.05, 0.30, 0.18, step = 0.01),
    h4("Patient", style = "padding-left:15px"),
    sliderInput("obs",  "Obstructed fraction",     0.20, 0.85, 0.62, step = 0.01),
    sliderInput("rem",  "Small-vessel narrowing",  0.02, 0.40, 0.1615, step = 0.005),
    sliderInput("fib",  "RV fibrosis",             0.02, 0.45, 0.15, step = 0.01),
    sliderInput("rvh",  "RV mass index (g/m2)",    25,   75,   45,  step = 1)
  ),
  dashboardBody(tabItems(
    tabItem("profile",
      fluidRow(valueBoxOutput("vb_pvr"), valueBoxOutput("vb_mpap"), valueBoxOutput("vb_ci")),
      fluidRow(valueBoxOutput("vb_6mwd"), valueBoxOutput("vb_bnp"), valueBoxOutput("vb_risk")),
      fluidRow(box(width = 7, title = "Where the resistance comes from", status = "primary",
                   solidHeader = TRUE, plotlyOutput("p_compose", height = 330)),
               box(width = 5, title = "Baseline haemodynamics", status = "primary",
                   solidHeader = TRUE, tableOutput("t_profile")))),
    tabItem("pk",
      fluidRow(box(width = 6, title = "Riociguat and M-1", status = "primary", solidHeader = TRUE,
                   plotlyOutput("p_pk_rio", height = 300)),
               box(width = 6, title = "Macitentan and ACT-132577", status = "primary",
                   solidHeader = TRUE, plotlyOutput("p_pk_mac", height = 300))),
      fluidRow(box(width = 6, title = "Treprostinil", status = "primary", solidHeader = TRUE,
                   plotlyOutput("p_pk_tre", height = 300)),
               box(width = 6, title = "Receptor-level effect", status = "primary",
                   solidHeader = TRUE, plotlyOutput("p_effect", height = 300))),
      fluidRow(box(width = 12, title = "Steady-state exposure (last dosing interval)",
                   status = "primary", solidHeader = TRUE, tableOutput("t_pk")))),
    tabItem("vessel",
      fluidRow(box(width = 6, title = "Obstruction of the pulmonary bed", status = "primary",
                   solidHeader = TRUE, plotlyOutput("p_obs", height = 300)),
               box(width = 6, title = "Narrowing of the remaining small vessels",
                   status = "primary", solidHeader = TRUE, plotlyOutput("p_narrow", height = 300))),
      fluidRow(box(width = 6, title = "Plasma endothelin-1", status = "primary", solidHeader = TRUE,
                   plotlyOutput("p_et1", height = 300)),
               box(width = 6, title = "Second messengers", status = "primary", solidHeader = TRUE,
                   plotlyOutput("p_cyc", height = 300)))),
    tabItem("haemo",
      fluidRow(box(width = 6, title = "Pulmonary vascular resistance", status = "primary",
                   solidHeader = TRUE, plotlyOutput("p_pvr", height = 300)),
               box(width = 6, title = "Mean pulmonary artery pressure", status = "primary",
                   solidHeader = TRUE, plotlyOutput("p_mpap", height = 300))),
      fluidRow(box(width = 6, title = "Cardiac index", status = "primary", solidHeader = TRUE,
                   plotlyOutput("p_ci", height = 300)),
               box(width = 6, title = "Right atrial pressure and saturation", status = "primary",
                   solidHeader = TRUE, plotlyOutput("p_rap", height = 300))),
      fluidRow(box(width = 12, title = "Haemodynamics over time", status = "primary",
                   solidHeader = TRUE, DTOutput("t_haemo")))),
    tabItem("rv",
      fluidRow(box(width = 6, title = "RV wall stress", status = "primary", solidHeader = TRUE,
                   plotlyOutput("p_stress", height = 300)),
               box(width = 6, title = "RV mass index", status = "primary", solidHeader = TRUE,
                   plotlyOutput("p_rvh", height = 300))),
      fluidRow(box(width = 6, title = "RV interstitial fibrosis", status = "primary",
                   solidHeader = TRUE, plotlyOutput("p_fib", height = 300)),
               box(width = 6, title = "RV contractile function and stroke volume",
                   status = "primary", solidHeader = TRUE, plotlyOutput("p_rvf", height = 300)))),
    tabItem("endpoint",
      fluidRow(box(width = 6, title = "6-minute walk distance", status = "primary",
                   solidHeader = TRUE, plotlyOutput("p_6mwd", height = 300)),
               box(width = 6, title = "NT-proBNP", status = "primary", solidHeader = TRUE,
                   plotlyOutput("p_bnp", height = 300))),
      fluidRow(box(width = 6, title = "WHO functional class", status = "primary",
                   solidHeader = TRUE, plotlyOutput("p_who", height = 300)),
               box(width = 6, title = "Arterial oxygen saturation", status = "primary",
                   solidHeader = TRUE, plotlyOutput("p_sao2", height = 300))),
      fluidRow(box(width = 12, title = "Change from baseline", status = "primary",
                   solidHeader = TRUE, tableOutput("t_delta")))),
    tabItem("risk",
      fluidRow(box(width = 7, title = "ESC/ERS 2022 risk score", status = "primary",
                   solidHeader = TRUE, plotlyOutput("p_risk", height = 330)),
               box(width = 5, title = "Current risk profile", status = "primary",
                   solidHeader = TRUE, tableOutput("t_risk"))),
      fluidRow(box(width = 12, title = "Biomarker trajectories", status = "primary",
                   solidHeader = TRUE, plotlyOutput("p_bio", height = 320)))),
    tabItem("compare",
      fluidRow(box(width = 12, title = "The eight library scenarios", status = "primary",
                   solidHeader = TRUE,
                   selectInput("cmp_y", "Endpoint",
                     c("PVR (dyn.s/cm5)" = "PVRo", "mPAP (mmHg)" = "mPAPo",
                       "Cardiac index (L/min/m2)" = "CIo", "6MWD (m)" = "SMWD",
                       "NT-proBNP (pg/mL)" = "NTBNP", "SaO2 (%)" = "SAO2",
                       "ESC/ERS risk score" = "RISK"), "PVRo"),
                   plotlyOutput("p_cmp", height = 380))),
      fluidRow(box(width = 12, title = "Week 16 / 52 / 104", status = "primary",
                   solidHeader = TRUE, DTOutput("t_cmp")))),
    tabItem("about",
      fluidRow(box(width = 12, title = "Fitted parameters and their anchors", status = "primary",
                   solidHeader = TRUE, tableOutput("t_fit"))),
      fluidRow(box(width = 12, title = "How the model is put together", status = "primary",
                   solidHeader = TRUE, htmlOutput("about_text"))))
  ))
)

## ============================================================
## Server
## ============================================================
server <- function(input, output, session) {

  pars <- reactive(list(OBS_BL = input$obs, REM_BL = input$rem,
                        FIB_BL = input$fib, RVH_BL = input$rvh))

  d <- reactive({
    cteph_simulate(cteph_mod, weeks = input$weeks,
                   rio_mg = input$rio, mac_mg = input$mac, tre_ng = input$tre,
                   ac = as.numeric(input$ac), pea_frac = input$pea,
                   bpa_n = input$bpan, bpa_frac = input$bpaf,
                   params = pars())
  })
  b <- reactive(d()[1, ])

  dpk <- reactive({
    cteph_simulate(cteph_mod, weeks = min(input$weeks, 4),
                   rio_mg = input$rio, mac_mg = input$mac, tre_ng = input$tre,
                   ac = as.numeric(input$ac), params = pars(), delta = 0.25)
  })

  all_scen <- reactive({
    bind_rows(lapply(names(SCEN), function(nm) {
      x <- do.call(cteph_simulate,
                   c(list(cteph_mod, weeks = input$weeks, params = pars()), SCEN[[nm]]))
      x$scenario <- nm; x
    }))
  })

  vb <- function(val, sub, icon_, col) renderValueBox(valueBox(val, sub, icon = icon(icon_), color = col))
  output$vb_pvr  <- vb(sprintf("%.0f", b()$PVRo),  "PVR (dyn.s/cm5)", "gauge",  "red")
  output$vb_mpap <- vb(sprintf("%.1f", b()$mPAPo), "mPAP (mmHg)",     "wave-square", "orange")
  output$vb_ci   <- vb(sprintf("%.2f", b()$CIo),   "Cardiac index",   "heart-pulse", "blue")
  output$vb_6mwd <- vb(sprintf("%.0f", b()$SMWD),  "6MWD (m)",        "person-walking", "green")
  output$vb_bnp  <- vb(sprintf("%.0f", b()$NTBNP), "NT-proBNP (pg/mL)", "flask", "purple")
  output$vb_risk <- vb(sprintf("%.2f", b()$RISK),  "ESC/ERS risk score", "triangle-exclamation", "yellow")

  output$p_compose <- renderPlotly({
    x <- b()
    free <- 80 / 1
    df <- data.frame(
      component = factor(c("fully patent, fully dilated bed",
                           "added by obstruction",
                           "added by small-vessel narrowing"),
                         levels = c("fully patent, fully dilated bed",
                                    "added by obstruction",
                                    "added by small-vessel narrowing")),
      value = c(80,
                80 / x$patentO - 80,
                x$PVRo - 80 / x$patentO))
    plt(ggplot(df, aes(component, value, fill = component)) +
          geom_col(width = 0.6) + scale_fill_manual(values = PAL, guide = "none") +
          labs(x = NULL, y = "dyn.s/cm5",
               title = sprintf("PVR %.0f = 80 / (patent %.2f x radius^4 %.3f)",
                               x$PVRo, x$patentO, (1 - x$narrowO)^4)) +
          theme_bw(base_size = 11) +
          theme(axis.text.x = element_text(angle = 12, hjust = 1)))
  })

  output$t_profile <- renderTable({
    x <- b()
    data.frame(Quantity = c("Obstructed fraction of the bed", "Small-vessel narrowing",
                            "PVR (dyn.s/cm5)", "PVR (Wood units)", "mPAP (mmHg)",
                            "sPAP (mmHg)", "PCWP (mmHg)", "mRAP (mmHg)",
                            "Transpulmonary gradient (mmHg)", "Cardiac output (L/min)",
                            "Cardiac index (L/min/m2)", "Stroke volume index (mL/m2)",
                            "RV contractile function", "SaO2 (%)", "Plasma ET-1 (pg/mL)"),
               Value = c(sprintf("%.3f", x$occlO), sprintf("%.3f", x$narrowO),
                         sprintf("%.0f", x$PVRo), sprintf("%.2f", x$PVRwu),
                         sprintf("%.1f", x$mPAPo), sprintf("%.0f", x$sPAPo),
                         sprintf("%.1f", param(cteph_mod)$PCWP), sprintf("%.1f", x$mRAPo),
                         sprintf("%.1f", x$TPGo), sprintf("%.2f", x$COo),
                         sprintf("%.2f", x$CIo), sprintf("%.1f", x$SVIo),
                         sprintf("%.3f", x$RVF), sprintf("%.1f", x$SAO2),
                         sprintf("%.2f", x$ET1)))
  })

  pk_long <- function(cols, labs) {
    x <- dpk(); x$hour <- x$time
    out <- do.call(rbind, lapply(seq_along(cols), function(i)
      data.frame(hour = x$hour, conc = x[[cols[i]]], compound = labs[i])))
    out
  }
  output$p_pk_rio <- renderPlotly({
    shiny::req(input$rio >= 0)
    df <- pk_long(c("CpRIO", "CmRIO"), c("riociguat", "M-1"))
    plt(ggplot(df, aes(hour, conc, colour = compound)) + geom_line(linewidth = 0.8) +
          scale_colour_manual(values = PAL, name = NULL) +
          labs(x = "Hour", y = "ng/mL") + theme_bw(base_size = 11))
  })
  output$p_pk_mac <- renderPlotly({
    df <- pk_long(c("CpMAC", "CmACT"), c("macitentan", "ACT-132577"))
    plt(ggplot(df, aes(hour, conc, colour = compound)) + geom_line(linewidth = 0.8) +
          scale_colour_manual(values = PAL, name = NULL) +
          labs(x = "Hour", y = "ng/mL") + theme_bw(base_size = 11))
  })
  output$p_pk_tre <- renderPlotly({
    df <- pk_long("CpTRE", "treprostinil")
    plt(ggplot(df, aes(hour, conc, colour = compound)) + geom_line(linewidth = 0.8) +
          scale_colour_manual(values = PAL, name = NULL) +
          labs(x = "Hour", y = "ng/mL") + theme_bw(base_size = 11))
  })
  output$p_effect <- renderPlotly({
    x <- d()
    df <- rbind(data.frame(week = x$week, v = x$E_RIOo, e = "riociguat: cGMP stimulation"),
                data.frame(week = x$week, v = x$E_ERAo, e = "macitentan: ET-receptor occupancy"),
                data.frame(week = x$week, v = x$E_TREo, e = "treprostinil: cAMP stimulation"))
    plt(gg(df, "week", "v", "e", "fractional effect", ""))
  })
  output$t_pk <- renderTable({
    x <- dpk()
    f <- function(col, ii) {
      w <- x[x$time >= max(x$time) - ii, ]
      c(sprintf("%.1f", max(w[[col]])), sprintf("%.1f", min(w[[col]])),
        sprintf("%.1f", mean(w[[col]])), sprintf("%.0f", mean(w[[col]]) * ii))
    }
    data.frame(Compound = c("Riociguat", "M-1", "Macitentan", "ACT-132577", "Treprostinil"),
               Cmax = c(f("CpRIO", 8)[1], f("CmRIO", 8)[1], f("CpMAC", 24)[1],
                        f("CmACT", 24)[1], f("CpTRE", 1)[1]),
               Cmin = c(f("CpRIO", 8)[2], f("CmRIO", 8)[2], f("CpMAC", 24)[2],
                        f("CmACT", 24)[2], f("CpTRE", 1)[2]),
               Cavg = c(f("CpRIO", 8)[3], f("CmRIO", 8)[3], f("CpMAC", 24)[3],
                        f("CmACT", 24)[3], f("CpTRE", 1)[3]),
               `AUC tau` = c(f("CpRIO", 8)[4], f("CmRIO", 8)[4], f("CpMAC", 24)[4],
                             f("CmACT", 24)[4], f("CpTRE", 1)[4]),
               check.names = FALSE)
  })

  output$p_obs <- renderPlotly({
    x <- d()
    df <- rbind(data.frame(week = x$week, v = x$CLOT, s = "fresh thrombus"),
                data.frame(week = x$week, v = x$OBS,  s = "organised obstruction"),
                data.frame(week = x$week, v = x$occlO, s = "total obstructed fraction"))
    plt(gg(df, "week", "v", "s", "fraction of the bed", ""))
  })
  output$p_narrow <- renderPlotly({
    x <- d()
    df <- rbind(data.frame(week = x$week, v = x$REM,  s = "structural remodelling"),
                data.frame(week = x$week, v = x$TONE, s = "vasoconstrictor tone"),
                data.frame(week = x$week, v = x$narrowO, s = "total narrowing"))
    plt(gg(df, "week", "v", "s", "fraction of the radius", ""))
  })
  output$p_et1 <- renderPlotly({
    plt(gg(d(), "week", "ET1", NULL, "pg/mL", "",
           hline = param(cteph_mod)$ET1_NORM))
  })
  output$p_cyc <- renderPlotly({
    x <- d()
    df <- rbind(data.frame(week = x$week, v = x$CGMP, s = "cGMP"),
                data.frame(week = x$week, v = x$CAMP, s = "cAMP"))
    plt(gg(df, "week", "v", "s", "fold of normal", "", hline = 1))
  })

  output$p_pvr   <- renderPlotly(plt(gg(d(), "week", "PVRo",  NULL, "dyn.s/cm5", "", hline = 240)))
  output$p_mpap  <- renderPlotly(plt(gg(d(), "week", "mPAPo", NULL, "mmHg", "", hline = 20)))
  output$p_ci    <- renderPlotly(plt(gg(d(), "week", "CIo",   NULL, "L/min/m2", "", hline = 2.5)))
  output$p_rap   <- renderPlotly({
    x <- d()
    df <- rbind(data.frame(week = x$week, v = x$mRAPo, s = "mRAP (mmHg)"),
                data.frame(week = x$week, v = x$SAO2,  s = "SaO2 (%)"))
    plt(gg(df, "week", "v", "s", "", ""))
  })
  output$t_haemo <- renderDT({
    x <- d()
    k <- x[seq(1, nrow(x), length.out = min(nrow(x), 40)), ]
    datatable(data.frame(Week = round(k$week, 1), PVR = round(k$PVRo),
                         `PVR (WU)` = round(k$PVRwu, 2), mPAP = round(k$mPAPo, 1),
                         mRAP = round(k$mRAPo, 1), CO = round(k$COo, 2),
                         CI = round(k$CIo, 2), SVI = round(k$SVIo, 1),
                         SaO2 = round(k$SAO2, 1), check.names = FALSE),
              options = list(pageLength = 10, dom = "tp"), rownames = FALSE)
  })

  output$p_stress <- renderPlotly(plt(gg(d(), "week", "STRESSo", NULL,
                                         "x normal", "", hline = 1)))
  output$p_rvh    <- renderPlotly(plt(gg(d(), "week", "RVH", NULL, "g/m2", "",
                                         hline = param(cteph_mod)$RVH0)))
  output$p_fib    <- renderPlotly(plt(gg(d(), "week", "RVFIB", NULL, "fraction", "")))
  output$p_rvf    <- renderPlotly({
    x <- d()
    df <- rbind(data.frame(week = x$week, v = x$RVF, s = "contractile function (fraction)"),
                data.frame(week = x$week, v = x$SV / 100, s = "stroke volume (hL)"))
    plt(gg(df, "week", "v", "s", "", ""))
  })

  output$p_6mwd <- renderPlotly(plt(gg(d(), "week", "SMWD",  NULL, "m", "", hline = 440)))
  output$p_bnp  <- renderPlotly(plt(gg(d(), "week", "NTBNP", NULL, "pg/mL", "", hline = 300)))
  output$p_who  <- renderPlotly(plt(gg(d(), "week", "WHOFC", NULL, "WHO FC", "")))
  output$p_sao2 <- renderPlotly(plt(gg(d(), "week", "SAO2",  NULL, "%", "", hline = 95)))
  output$t_delta <- renderTable({
    x <- d(); b0 <- x[1, ]; e <- x[nrow(x), ]
    data.frame(Endpoint = c("PVR (dyn.s/cm5)", "mPAP (mmHg)", "Cardiac index (L/min/m2)",
                            "6MWD (m)", "NT-proBNP (pg/mL)", "SaO2 (%)", "ESC/ERS risk"),
               Baseline = sprintf("%.1f", c(b0$PVRo, b0$mPAPo, b0$CIo, b0$SMWD,
                                            b0$NTBNP, b0$SAO2, b0$RISK)),
               Final    = sprintf("%.1f", c(e$PVRo, e$mPAPo, e$CIo, e$SMWD,
                                            e$NTBNP, e$SAO2, e$RISK)),
               Change   = sprintf("%+.1f", c(e$PVRo - b0$PVRo, e$mPAPo - b0$mPAPo,
                                             e$CIo - b0$CIo, e$SMWD - b0$SMWD,
                                             e$NTBNP - b0$NTBNP, e$SAO2 - b0$SAO2,
                                             e$RISK - b0$RISK)))
  })

  output$p_risk <- renderPlotly(plt(gg(d(), "week", "RISK", NULL,
                                       "1 low / 2 intermediate / 3 high", "", hline = c(1.5, 2.5))))
  output$t_risk <- renderTable({
    x <- d()[nrow(d()), ]
    band <- function(v, lo, hi, rev = FALSE) {
      if (rev) { if (v > hi) "low" else if (v >= lo) "intermediate" else "high" }
      else     { if (v < lo) "low" else if (v <= hi) "intermediate" else "high" }
    }
    data.frame(Variable = c("6MWD (m)", "NT-proBNP (pg/mL)", "mRAP (mmHg)",
                            "Cardiac index (L/min/m2)", "WHO FC"),
               Value = sprintf("%.1f", c(x$SMWD, x$NTBNP, x$mRAPo, x$CIo, x$WHOFC)),
               Stratum = c(band(x$SMWD, 165, 440, TRUE), band(x$NTBNP, 300, 1100),
                           band(x$mRAPo, 8, 14), band(x$CIo, 2.0, 2.5, TRUE),
                           band(x$WHOFC, 2, 3)))
  })
  output$p_bio <- renderPlotly({
    x <- d()
    df <- rbind(data.frame(week = x$week, v = x$NTBNP / x$NTBNP[1], s = "NT-proBNP"),
                data.frame(week = x$week, v = x$ET1   / x$ET1[1],   s = "endothelin-1"),
                data.frame(week = x$week, v = x$PVRo  / x$PVRo[1],  s = "PVR"),
                data.frame(week = x$week, v = x$SMWD  / x$SMWD[1],  s = "6MWD"))
    plt(gg(df, "week", "v", "s", "fold of baseline", "", hline = 1))
  })

  output$p_cmp <- renderPlotly({
    a <- all_scen()
    plt(gg(a, "week", input$cmp_y, "scenario",
           names(which(c("PVRo","mPAPo","CIo","SMWD","NTBNP","SAO2","RISK") == input$cmp_y)),
           ""))
  })
  output$t_cmp <- renderDT({
    a <- all_scen()
    rows <- do.call(rbind, lapply(split(a, a$scenario), function(x) {
      b0 <- x[1, ]
      do.call(rbind, lapply(c(16, 52, 104), function(w) {
        if (w > max(x$week)) return(NULL)
        y <- x[which.min(abs(x$week - w)), ]
        data.frame(Scenario = x$scenario[1], Week = w, PVR = round(y$PVRo),
                   `dPVR` = round(y$PVRo - b0$PVRo), mPAP = round(y$mPAPo, 1),
                   CI = round(y$CIo, 2), `6MWD` = round(y$SMWD),
                   `NT-proBNP` = round(y$NTBNP), Risk = round(y$RISK, 2),
                   check.names = FALSE)
      }))
    }))
    datatable(rows, options = list(pageLength = 12, dom = "tp"), rownames = FALSE)
  })

  output$t_fit <- renderTable({
    if (!exists("cteph_fitted")) return(data.frame(Note = "cteph_calibrated_params.R not found"))
    data.frame(Parameter = names(cteph_fitted),
               Value = sprintf("%.4g", unlist(cteph_fitted)),
               `Anchor it was fitted to` = c(
                 "CHEST-1 week-16 change in PVR (-226 dyn.s/cm5)",
                 "MERIT-1 week-16 PVR ratio to baseline (0.73)",
                 "CTREPH week-24 change in PVR (-206 dyn.s/cm5)",
                 "CHEST-1 baseline 6MWD (342 m) and its week-16 change (+39 m)",
                 "CHEST-1 baseline 6MWD (342 m) and its week-16 change (+39 m)",
                 "CHEST-1 baseline NT-proBNP (1508) and its change (-291)",
                 "CHEST-1 baseline NT-proBNP (1508) and its change (-291)"),
               check.names = FALSE)
  })
  output$about_text <- renderUI(HTML(paste0(
    "<p>Resistance follows a parallel-bed Poiseuille law, ",
    "<b>PVR = 80 / (patent &times; radius<sup>4</sup>)</b>, where <i>patent</i> is the ",
    "fraction of the pulmonary bed not obstructed by thrombus and <i>radius</i> is ",
    "1 minus the narrowing of the vessels that remain open. The fourth power is why a ",
    "modest vasodilation of the remaining bed produces a large fall in PVR, and why ",
    "endarterectomy (which restores patency) and drugs (which restore radius) are not ",
    "interchangeable.</p>",
    "<p>Organised obstruction does not resolve on its own, which is what makes CTEPH ",
    "chronic: it only changes when a procedure removes it or when new thrombus organises ",
    "into it. Anticoagulation suppresses the latter, so switching it off in the sidebar ",
    "makes the disease progress.</p>",
    "<p>Stroke volume comes from an afterload-sensitive RV function curve. RV wall stress ",
    "(Laplace, relieved by hypertrophy) drives interstitial fibrosis and contractile loss, ",
    "both of which are slow and only partly reversible &mdash; which is why the ",
    "haemodynamic benefit of a procedure appears within days but the walk distance keeps ",
    "improving for a year.</p>",
    "<p>The untreated, anticoagulated baseline is an <b>exact fixed point</b>: every ",
    "zero-order production term is back-solved from the baseline state in <code>$MAIN</code>, ",
    "and a ten-year simulation moves PVR by 0.00 dyn.s/cm5.</p>",
    "<p>24 ODE compartments (10 drug PK, 14 disease and physiology). Seven parameters are ",
    "fitted, listed above; the rest are literature-fixed. See ",
    "<code>cteph_validation_report.md</code> for the held-out comparisons and the ",
    "recorded misses.</p>")))
}

shinyApp(ui, server)
