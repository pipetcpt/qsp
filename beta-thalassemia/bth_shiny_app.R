## =============================================================================
## Beta-thalassaemia QSP v2 - Shiny dashboard
## Run from this directory:  shiny::runApp("bth_shiny_app.R")
## Sources bth_mrgsolve_model.R (no second copy of the model). Base shiny + ggplot2.
## Tabs: Patient | PK | Erythropoiesis | Haemoglobin & transfusion |
##       Iron & chelation | Biomarkers | Scenario comparison | Validation
## =============================================================================
library(shiny)
library(ggplot2)
suppressPackageStartupMessages({
  app_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) getwd())
  if (!file.exists(file.path(app_dir, "bth_mrgsolve_model.R"))) app_dir <- getwd()
  source(file.path(app_dir, "bth_mrgsolve_model.R"), chdir = TRUE)
})
calib_file <- file.path(app_dir, "bth_calibration.csv")
theme_set(theme_bw(base_size = 13))

line_plot <- function(d, y, ylab, title, hline = NULL, hlab = NULL) {
  p <- ggplot(d, aes(x = time / 30.44, y = .data[[y]])) +
    geom_line(linewidth = 0.9, colour = "#1f6fb4") +
    labs(x = "Months", y = ylab, title = title)
  if (!is.null(hline)) p <- p + geom_hline(yintercept = hline, linetype = "dashed", colour = "grey40")
  if (!is.null(hlab)) p <- p + annotate("text", x = max(d$time) / 30.44 * 0.75, y = hline,
                                        label = hlab, vjust = -0.5, size = 3.4, colour = "grey30")
  p
}

ui <- fluidPage(
  titlePanel("Beta-thalassaemia - QSP model v2"),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Patient"),
      sliderInput("sev", "Disease severity (0 = normal, 1 = severe beta0/beta0)",
                  0, 1, 0.86, step = 0.01),
      sliderInput("wt", "Body weight (kg)", 20, 100, 65, step = 1),
      sliderInput("hbf", "Baseline HbF fraction", 0, 0.6, 0.02, step = 0.01),
      checkboxInput("splx", "Splenectomised", FALSE),
      h4("Transfusion"),
      checkboxInput("tx", "Chronic transfusion programme", TRUE),
      sliderInput("hbtgt", "Pre-transfusion Hb target (g/dL)", 8, 11, 9.8, step = 0.1),
      h4("Baseline iron burden"),
      sliderInput("lic0", "LIC at start (mg Fe/g dw)", 0.8, 30, 8, step = 0.5),
      sliderInput("t20", "Cardiac T2* at start (ms)", 5, 45, 25, step = 1),
      h4("Treatment"),
      checkboxGroupInput("drugs", NULL,
        c("Luspatercept (SC q3w)" = "lus", "Deferasirox (PO daily)" = "dfx",
          "Deferiprone (PO tid)" = "dfp", "Deferoxamine (SC 8 h)" = "dfo",
          "Hydroxyurea (PO daily)" = "hu"), selected = c("dfx")),
      numericInput("d_lus", "Luspatercept (mg/kg q21d)", 1.25, 0.2, 1.25, 0.05),
      numericInput("d_dfx", "Deferasirox (mg/kg/day)", 30, 5, 40, 5),
      numericInput("d_dfp", "Deferiprone (mg/kg/day)", 75, 25, 100, 5),
      numericInput("d_dfo", "Deferoxamine (mg/kg/night)", 40, 20, 60, 5),
      numericInput("n_dfo", "Deferoxamine nights per week", 5, 1, 7, 1),
      numericInput("d_hu", "Hydroxyurea (mg/kg/day)", 20, 5, 35, 5),
      checkboxInput("resph", "Hydroxyurea responder", TRUE),
      sliderInput("years", "Duration (years)", 0.25, 5, 2, step = 0.25)
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("Patient",
          h4("Baseline profile (untransfused steady state)"), tableOutput("profile"),
          p("Severity is the effective alpha/beta chain imbalance. It sets how many late",
            "erythroblasts are lost to ineffective erythropoiesis, how much haemoglobin each",
            "surviving cell carries, and how long that cell lives. Everything else - the EPO rise,",
            "marrow expansion, erythroferrone, hepcidin suppression and iron loading - follows",
            "from the equations."),
          plotOutput("p_sev", height = 330)),
        tabPanel("PK", plotOutput("p_pk", height = 420), plotOutput("p_pk2", height = 300)),
        tabPanel("Erythropoiesis", plotOutput("p_ery", height = 420), plotOutput("p_ie", height = 300)),
        tabPanel("Haemoglobin & transfusion",
          plotOutput("p_hb", height = 360), plotOutput("p_units", height = 320),
          tableOutput("tx_tab")),
        tabPanel("Iron & chelation",
          plotOutput("p_lic", height = 360), plotOutput("p_t2", height = 300),
          plotOutput("p_balance", height = 300)),
        tabPanel("Biomarkers", plotOutput("p_bio", height = 460), plotOutput("p_hep", height = 300)),
        tabPanel("Scenario comparison",
          p("The eleven predefined scenarios, each started from its own untreated steady state."),
          plotOutput("p_sc", height = 420), tableOutput("sc_tab")),
        tabPanel("Validation",
          p("Checks from bth_validation.R (S structural, P pharmacokinetic, F fitted,",
            "H held out, X falsifier)."),
          tableOutput("calib"))
      )
    )
  )
)

server <- function(input, output, session) {

  pars <- reactive({
    list(SEV = input$sev, HBF0 = input$hbf, SPLX = as.numeric(input$splx),
         TXMODE = as.numeric(input$tx), HBTGT = input$hbtgt,
         RESP_H = as.numeric(input$resph))
  })

  regimen <- reactive({
    r <- list()
    if ("lus" %in% input$drugs) r$lus <- input$d_lus
    if ("dfx" %in% input$drugs) r$dfx <- input$d_dfx
    if ("dfp" %in% input$drugs) r$dfp <- input$d_dfp
    if ("dfo" %in% input$drugs) { r$dfo <- input$d_dfo; r$dfo_days <- input$n_dfo }
    if ("hu"  %in% input$drugs) r$hu  <- input$d_hu
    r
  })

  base_state <- reactive({
    p <- pars(); p$TXMODE <- 0
    s <- bth_baseline(p, wt = input$wt)
    bth_set_iron(s, input$lic0, input$t20, input$wt)
  })

  sim <- reactive({
    days <- round(365 * input$years)
    bth_run(regimen(), days = days, delta = max(1, days / 400), pars = pars(),
            wt = input$wt, init_state = base_state())
  })

  simpk <- reactive({
    days <- min(126, round(365 * input$years))
    bth_run(regimen(), days = days, delta = 0.02, pars = pars(),
            wt = input$wt, init_state = base_state())
  })

  output$profile <- renderTable({
    s <- base_state()
    d <- bth_run(list(), days = 1, delta = 1, pars = c(pars(), list(TXMODE = 0)),
                 wt = input$wt, init_state = s)
    data.frame(
      Quantity = c("Haemoglobin (g/dL)", "MCH (pg)", "Reticulocytes (%)",
                   "Ineffective erythropoiesis (fraction)", "Erythroid marrow (x normal)",
                   "Serum EPO (IU/L)", "Erythroferrone (x normal)", "Hepcidin (nM)",
                   "Transferrin saturation (%)", "LIC (mg Fe/g dw)", "Ferritin (ug/L)",
                   "Cardiac T2* (ms)"),
      Value = round(c(d$HB[1], d$MCH[1], d$RETPCT[1], d$IEFRAC[1], d$MARROW[1], d$EPO[1],
                      d$ERFEX[1], d$HEP[1], d$TSATP[1], d$LIC[1], d$SFERR[1], d$T2STAR[1]), 2))
  }, digits = 2)

  output$p_sev <- renderPlot({
    sv <- seq(0, 1, by = 0.05)
    hb <- sapply(sv, function(s) {
      p <- pars(); p$SEV <- s; p$TXMODE <- 0
      bth_run(list(), days = 1, delta = 1, pars = p, wt = input$wt,
              init_state = bth_baseline(p, wt = input$wt))$HB[1]
    })
    ggplot(data.frame(sv, hb), aes(sv, hb)) +
      geom_line(linewidth = 1, colour = "#1f6fb4") +
      geom_vline(xintercept = input$sev, linetype = "dashed", colour = "#b43b1f") +
      labs(x = "Disease severity", y = "Untransfused haemoglobin (g/dL)",
           title = "Severity to steady-state haemoglobin (this patient's weight)")
  })

  output$p_pk <- renderPlot({
    d <- simpk()
    cols <- c(lus = "CLUSP", dfx = "CDFXC", dfp = "CDFPC", dfo = "CDFOC", hu = "CHUC")
    sel <- cols[intersect(names(cols), input$drugs)]
    if (!length(sel)) return(ggplot() + annotate("text", 0, 0, label = "Select a drug") + theme_void())
    dd <- do.call(rbind, lapply(names(sel), function(k)
      data.frame(time = d$time, conc = d[[sel[[k]]]],
                 drug = c(lus = "Luspatercept", dfx = "Deferasirox", dfp = "Deferiprone",
                          dfo = "Deferoxamine", hu = "Hydroxyurea")[[k]])))
    ggplot(dd, aes(time, conc)) + geom_line(linewidth = 0.6, colour = "#1f6fb4") +
      facet_wrap(~drug, scales = "free_y") +
      labs(x = "Days", y = "Plasma concentration (mg/L)", title = "Drug concentrations")
  })

  output$p_pk2 <- renderPlot({
    d <- sim()
    ggplot(d, aes(time / 30.44, HBFPCT)) + geom_line(linewidth = 0.9, colour = "#1f6fb4") +
      labs(x = "Months", y = "HbF (% of total Hb)", title = "Fetal haemoglobin")
  })

  output$p_ery <- renderPlot({
    d <- sim()
    dd <- rbind(
      data.frame(time = d$time, v = d$PROG, pool = "Progenitors"),
      data.frame(time = d$time, v = d$EB,   pool = "Late erythroblasts"),
      data.frame(time = d$time, v = d$RET,  pool = "Reticulocytes"),
      data.frame(time = d$time, v = d$RBCE, pool = "Endogenous red cells"),
      data.frame(time = d$time, v = d$RBCT, pool = "Transfused red cells"))
    ggplot(dd, aes(time / 30.44, v)) + geom_line(linewidth = 0.8, colour = "#1f6fb4") +
      facet_wrap(~pool, scales = "free_y") +
      labs(x = "Months", y = "1e12 cells", title = "Erythron")
  })

  output$p_ie <- renderPlot({
    d <- sim()
    dd <- rbind(data.frame(time = d$time, v = 100 * d$IEFRAC, w = "Ineffective erythropoiesis (%)"),
                data.frame(time = d$time, v = d$MARROW, w = "Erythroid marrow (x normal)"),
                data.frame(time = d$time, v = d$RETPCT, w = "Reticulocytes (%)"))
    ggplot(dd, aes(time / 30.44, v)) + geom_line(linewidth = 0.8, colour = "#1f6fb4") +
      facet_wrap(~w, scales = "free_y") + labs(x = "Months", y = "", title = "Erythropoiesis")
  })

  output$p_hb <- renderPlot({
    line_plot(sim(), "HB", "Haemoglobin (g/dL)", "Haemoglobin",
              hline = input$hbtgt, hlab = "pre-transfusion target")
  })

  output$p_units <- renderPlot({
    d <- sim()
    ggplot(d, aes(time / 30.44, UNITS)) + geom_line(linewidth = 0.9, colour = "#1f6fb4") +
      labs(x = "Months", y = "Cumulative red-cell units",
           title = "Transfusion burden (0 when the programme is off)")
  })

  output$tx_tab <- renderTable({
    d <- sim(); y <- max(d$time) / 365
    data.frame(Quantity = c("Mean haemoglobin (g/dL)", "Units per year",
                            "LIC at end (mg Fe/g dw)", "Ferritin at end (ug/L)",
                            "Cardiac T2* at end (ms)"),
               Value = round(c(mean(d$HB), d$UNITS[nrow(d)] / y, d$LIC[nrow(d)],
                               d$SFERR[nrow(d)], d$T2STAR[nrow(d)]), 2))
  }, digits = 2)

  output$p_lic <- renderPlot({
    line_plot(sim(), "LIC", "LIC (mg Fe/g dw)", "Liver iron concentration",
              hline = 7, hlab = "chelation threshold")
  })
  output$p_t2 <- renderPlot({
    line_plot(sim(), "T2STAR", "Cardiac T2* (ms)", "Myocardial iron",
              hline = 20, hlab = "iron overload below 20 ms")
  })
  output$p_balance <- renderPlot({
    d <- sim()
    dd <- rbind(data.frame(time = d$time, v = d$ABSFE,  f = "Dietary absorption (mg/d)"),
                data.frame(time = d$time, v = d$CHELFE + d$CHELCAR, f = "Chelated iron (mg/d)"),
                data.frame(time = d$time, v = d$BODYFE / 1000, f = "Total body iron (g)"))
    ggplot(dd, aes(time / 30.44, v)) + geom_line(linewidth = 0.8, colour = "#1f6fb4") +
      facet_wrap(~f, scales = "free_y") + labs(x = "Months", y = "", title = "Iron balance")
  })

  output$p_bio <- renderPlot({
    d <- sim()
    dd <- rbind(data.frame(time = d$time, v = d$EPO,    b = "EPO (IU/L)"),
                data.frame(time = d$time, v = d$ERFEX,  b = "Erythroferrone (x normal)"),
                data.frame(time = d$time, v = d$HEP,    b = "Hepcidin (nM)"),
                data.frame(time = d$time, v = d$SFERR,  b = "Ferritin (ug/L)"),
                data.frame(time = d$time, v = d$TSATP,  b = "Transferrin saturation (%)"),
                data.frame(time = d$time, v = d$MCH,    b = "MCH (pg)"))
    ggplot(dd, aes(time / 30.44, v)) + geom_line(linewidth = 0.8, colour = "#1f6fb4") +
      facet_wrap(~b, scales = "free_y") + labs(x = "Months", y = "", title = "Biomarkers")
  })

  output$p_hep <- renderPlot({
    d <- sim()
    ggplot(d, aes(ERFEX, HEP)) + geom_path(linewidth = 0.9, colour = "#1f6fb4") +
      labs(x = "Erythroferrone (x normal)", y = "Hepcidin (nM)",
           title = "Erythroferrone suppresses hepcidin (trajectory of this simulation)")
  })

  scenarios <- reactive({
    do.call(rbind, lapply(names(bth_scenarios), function(nm)
      bth_scenario(nm, days = 730, delta = 30)))
  })

  output$p_sc <- renderPlot({
    d <- scenarios()
    dd <- rbind(data.frame(time = d$time, sc = d$scenario, v = d$HB,  w = "Haemoglobin (g/dL)"),
                data.frame(time = d$time, sc = d$scenario, v = d$LIC, w = "LIC (mg Fe/g dw)"),
                data.frame(time = d$time, sc = d$scenario, v = d$T2STAR, w = "Cardiac T2* (ms)"),
                data.frame(time = d$time, sc = d$scenario, v = d$UNITS, w = "Cumulative units"))
    ggplot(dd, aes(time / 30.44, v, colour = sc)) + geom_line(linewidth = 0.7) +
      facet_wrap(~w, scales = "free_y") +
      labs(x = "Months", y = "", colour = NULL, title = "Scenarios over 2 years") +
      theme(legend.position = "bottom", legend.text = element_text(size = 8)) +
      guides(colour = guide_legend(ncol = 3))
  })

  output$sc_tab <- renderTable({
    d <- scenarios()
    do.call(rbind, lapply(split(d, d$scenario), function(x) {
      x <- x[nrow(x), ]
      data.frame(Scenario = x$scenario, Hb = x$HB, Units_per_year = x$UNITS / 2,
                 LIC = x$LIC, Ferritin = x$SFERR, T2star = x$T2STAR)
    }))
  }, digits = 2)

  output$calib <- renderTable({
    if (!file.exists(calib_file))
      return(data.frame(Note = "Run Rscript bth_validation.R to produce bth_calibration.csv"))
    d <- read.csv(calib_file, stringsAsFactors = FALSE)
    d$pass <- ifelse(d$pass, "PASS", "MISS")
    d[, c("id", "type", "check", "source", "target", "model", "accept", "pass")]
  })
}

shinyApp(ui, server)
