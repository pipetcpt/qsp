## =============================================================================
## BPH QSP v2 - Shiny dashboard
## Run from this directory:  shiny::runApp("bph_shiny_app.R")
## Sources bph_mrgsolve_model.R (no second copy of the model). Base shiny + ggplot2.
## Tabs: Patient | PK | Androgens & AR | Clinical endpoints | Scenario comparison |
##       Biomarkers | AUR & surgery | Validation
## =============================================================================
library(shiny)
library(ggplot2)
suppressPackageStartupMessages({
  app_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) getwd())
  if (!file.exists(file.path(app_dir, "bph_mrgsolve_model.R"))) app_dir <- getwd()
  source(file.path(app_dir, "bph_mrgsolve_model.R"), chdir = TRUE)
})
calib_file <- file.path(app_dir, "bph_calibration.csv")

drug_choices <- c("Tamsulosin" = "tam", "Doxazosin" = "dox", "Finasteride" = "fin",
                  "Dutasteride" = "dut", "Tadalafil" = "tad")
dose_default <- c(tam = 0.4, dox = 8, fin = 5, dut = 0.5, tad = 5)
theme_set(theme_bw(base_size = 13))

ui <- fluidPage(
  titlePanel("Benign prostatic hyperplasia - QSP model v2"),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Patient"),
      sliderInput("v0", "Prostate volume (mL)", 20, 120, 55, step = 1),
      sliderInput("ipss0", "Baseline IPSS", 8, 35, 17, step = 1),
      sliderInput("qmax0", "Baseline Qmax (mL/s)", 4, 15, 10.5, step = 0.5),
      sliderInput("psa0", "Baseline PSA (ng/mL)", 0.5, 10, 2.8, step = 0.1),
      checkboxInput("plac", "Include placebo / regression response (trial setting)", TRUE),
      h4("Treatment"),
      checkboxGroupInput("drugs", NULL, drug_choices, selected = c("tam", "dut")),
      numericInput("d_tam", "Tamsulosin (mg/day)", 0.4, 0.2, 0.8, 0.2),
      numericInput("d_dox", "Doxazosin (mg/day)", 8, 1, 8, 1),
      numericInput("d_fin", "Finasteride (mg/day)", 5, 1, 5, 1),
      numericInput("d_dut", "Dutasteride (mg/day)", 0.5, 0.05, 5, 0.05),
      numericInput("d_tad", "Tadalafil (mg/day)", 5, 2.5, 20, 2.5),
      sliderInput("years", "Duration (years)", 0.25, 6, 4, step = 0.25)
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("Patient",
          h4("Baseline profile"), tableOutput("profile"),
          p("Outlet resistance is split into a non-prostatic part, a prostatic bulk part that grows with",
            "volume^3, and an alpha1 smooth-muscle part. Small glands therefore respond little to 5-alpha",
            "reductase inhibitors (VA Cooperative trial), large glands respond more (Gormley 1992, PLESS)."),
          plotOutput("p_resist", height = 300)),
        tabPanel("PK", plotOutput("p_pk", height = 420), plotOutput("p_pkss", height = 320)),
        tabPanel("Androgens & AR", plotOutput("p_andro", height = 420), plotOutput("p_enz", height = 300)),
        tabPanel("Clinical endpoints", plotOutput("p_clin", height = 560), tableOutput("t_clin")),
        tabPanel("Scenario comparison",
          p("All nine regimens for the patient in the sidebar (typical patient, deterministic)."),
          plotOutput("p_scen", height = 520), tableOutput("t_scen")),
        tabPanel("Biomarkers", plotOutput("p_bio", height = 420), plotOutput("p_tissue", height = 320)),
        tabPanel("AUR & surgery",
          p("Cumulative incidence from the hazard model (volume^1.2 x AR-signal x outlet resistance for AUR;",
            "volume^1.2 x AR-signal for surgery), fitted to PLESS placebo and finasteride arms."),
          plotOutput("p_events", height = 400), tableOutput("t_events")),
        tabPanel("Validation",
          p("Calibration and held-out checks from bph_validation.R (F = fitted, H = held-out, X = falsifier)."),
          tableOutput("t_valid"))
      )
    )
  )
)

server <- function(input, output, session) {
  regimen <- reactive({
    r <- list()
    for (d in input$drugs) {
      v <- input[[paste0("d_", d)]]
      r[[d]] <- if (is.null(v) || is.na(v) || v <= 0) dose_default[[d]] else v
    }
    r
  })
  pars <- reactive(list(V0 = input$v0, IPSS0 = input$ipss0, QMAX0 = input$qmax0, PSA0 = input$psa0,
                        PLAC = as.numeric(input$plac)))
  days <- reactive(max(30, round(365 * input$years)))
  sim <- reactive(bph_sim(regimen(), days = days(), delta = 7, param = pars()))
  base <- reactive(bph_sim(list(), days = days(), delta = 7, param = pars()))
  pk <- reactive({
    validate(need(length(regimen()) > 0, "Select at least one drug in the sidebar to see PK."))
    bph_sim(regimen(), days = 28, delta = 0.05, param = pars())
  })

  output$profile <- renderTable({
    b <- base(); s <- sim()
    data.frame(Item = c("Prostate volume (mL)", "IPSS", "Qmax (mL/s)", "PSA (ng/mL)", "Serum T (nmol/L)",
                        "Serum DHT (nmol/L)", "Intraprostatic DHT (nmol/kg)", "Untreated growth (%/y)"),
               Value = c(input$v0, input$ipss0, input$qmax0, input$psa0, 15, 1.5, 10.3, 1.6))
  }, digits = 1)
  output$p_resist <- renderPlot({
    v <- seq(20, 120, 1); p <- param(bph_mod)
    o <- 1 - p$DYN - p$BULK
    df <- rbind(data.frame(V = v, part = "non-prostatic", R = o),
                data.frame(V = v, part = "prostatic bulk", R = p$BULK * (v / 40)^p$BETA),
                data.frame(V = v, part = "alpha1 smooth muscle", R = p$DYN * v / 40))
    ggplot(df, aes(V, R, fill = part)) + geom_area() + geom_vline(xintercept = input$v0, linetype = 2) +
      labs(x = "Prostate volume (mL)", y = "Outlet resistance (rel. to 40 mL gland)", fill = NULL)
  })

  output$p_pk <- renderPlot({
    d <- pk(); cols <- c(tam = "CTAM", dox = "CDOX", fin = "CFIN", dut = "CDUT", tad = "CTAD")
    df <- do.call(rbind, lapply(names(regimen()), function(k)
      data.frame(time = d$time, conc = d[[cols[[k]]]], drug = names(drug_choices)[drug_choices == k])))
    ggplot(df, aes(time, conc, colour = drug)) + geom_line(linewidth = 0.8) +
      facet_wrap(~drug, scales = "free_y") + labs(x = "Day", y = "Plasma concentration (ng/mL)", colour = NULL) +
      theme(legend.position = "none")
  })
  output$p_pkss <- renderPlot({
    validate(need("dut" %in% names(regimen()), "Dutasteride accumulation: select dutasteride."))
    s <- sim(); ggplot(s, aes(time / 30.44, CDUT)) + geom_line(colour = "purple", linewidth = 1) +
      labs(x = "Month", y = "Dutasteride (ng/mL)", title = "Dutasteride accumulation (t1/2 up to 5 weeks)")
  })

  output$p_andro <- renderPlot({
    s <- sim()
    df <- rbind(data.frame(time = s$time, v = 100 * s$DHTS / 1.5, what = "Serum DHT (% baseline)"),
                data.frame(time = s$time, v = 100 * s$DHTP / 10.3, what = "Intraprostatic DHT (% baseline)"),
                data.frame(time = s$time, v = 100 * s$TS / 15, what = "Serum testosterone (% baseline)"),
                data.frame(time = s$time, v = 100 * s$TPR / 0.7, what = "Intraprostatic T (% baseline)"),
                data.frame(time = s$time, v = 100 * s$ARS, what = "AR signal (% baseline)"))
    ggplot(df, aes(time / 30.44, v)) + geom_line(colour = "steelblue", linewidth = 1) +
      facet_wrap(~what, scales = "free_y") + labs(x = "Month", y = NULL)
  })
  output$p_enz <- renderPlot({
    d <- pk()
    df <- rbind(data.frame(time = d$time, v = d$E1, e = "SRD5A1"), data.frame(time = d$time, v = d$E2, e = "SRD5A2"))
    ggplot(df, aes(time, v, colour = e)) + geom_line(linewidth = 1) + ylim(0, 1) +
      labs(x = "Day", y = "Active enzyme fraction", colour = NULL, title = "5alpha-reductase (first 4 weeks)")
  })

  clin_df <- reactive({
    s <- sim(); b <- base()
    rbind(data.frame(time = s$time, arm = "Treatment", IPSS = s$IPSS, Qmax = s$QMAX, Volume = s$VOL),
          data.frame(time = b$time, arm = "No drug", IPSS = b$IPSS, Qmax = b$QMAX, Volume = b$VOL))
  })
  output$p_clin <- renderPlot({
    d <- clin_df()
    long <- rbind(data.frame(time = d$time, arm = d$arm, v = d$IPSS, what = "IPSS"),
                  data.frame(time = d$time, arm = d$arm, v = d$Qmax, what = "Qmax (mL/s)"),
                  data.frame(time = d$time, arm = d$arm, v = d$Volume, what = "Prostate volume (mL)"))
    ggplot(long, aes(time / 365, v, colour = arm)) + geom_line(linewidth = 1) +
      facet_wrap(~what, ncol = 1, scales = "free_y") + labs(x = "Year", y = NULL, colour = NULL) +
      scale_colour_manual(values = c("Treatment" = "firebrick", "No drug" = "grey40"))
  })
  output$t_clin <- renderTable({
    s <- sim(); b <- base(); tt <- c(84, 365, 730, 1460); tt <- tt[tt <= days()]
    a <- function(d, t, c) d[[c]][which.min(abs(d$time - t))]
    data.frame(Time = c("12 wk", "1 y", "2 y", "4 y")[seq_along(tt)],
               `IPSS change` = sapply(tt, function(t) a(s, t, "IPSS") - s$IPSS[1]),
               `vs no drug` = sapply(tt, function(t) a(s, t, "IPSS") - a(b, t, "IPSS")),
               `Qmax change` = sapply(tt, function(t) a(s, t, "QMAX") - s$QMAX[1]),
               `Volume change %` = sapply(tt, function(t) 100 * (a(s, t, "VOL") / s$VOL[1] - 1)),
               check.names = FALSE)
  }, digits = 2)

  scen <- reactive({
    do.call(rbind, lapply(names(bph_scenarios), function(nm) {
      d <- bph_sim(bph_scenarios[[nm]], days = days(), delta = 14, param = pars())
      data.frame(time = d$time, scenario = nm, IPSS = d$IPSS, Qmax = d$QMAX, Volume = d$VOL,
                 PSA = d$PSA, AURorS = 100 * (1 - exp(-(d$CHA + d$CHS))))
    }))
  })
  output$p_scen <- renderPlot({
    d <- scen()
    long <- rbind(data.frame(time = d$time, sc = d$scenario, v = d$IPSS, what = "IPSS"),
                  data.frame(time = d$time, sc = d$scenario, v = d$Qmax, what = "Qmax (mL/s)"),
                  data.frame(time = d$time, sc = d$scenario, v = d$Volume, what = "Volume (mL)"),
                  data.frame(time = d$time, sc = d$scenario, v = d$AURorS, what = "AUR or surgery (%)"))
    ggplot(long, aes(time / 365, v, colour = sc)) + geom_line(linewidth = 0.9) +
      facet_wrap(~what, scales = "free_y") + labs(x = "Year", y = NULL, colour = NULL) +
      theme(legend.position = "bottom") + guides(colour = guide_legend(ncol = 3))
  })
  output$t_scen <- renderTable({
    d <- scen(); te <- max(d$time)
    do.call(rbind, lapply(split(d, d$scenario), function(x) data.frame(
      Scenario = x$scenario[1], `IPSS change` = x$IPSS[x$time == te] - x$IPSS[1],
      `Qmax change` = x$Qmax[x$time == te] - x$Qmax[1],
      `Volume %` = 100 * (x$Volume[x$time == te] / x$Volume[1] - 1),
      `PSA %` = 100 * (x$PSA[x$time == te] / x$PSA[1] - 1),
      `AUR or surgery %` = x$AURorS[x$time == te], check.names = FALSE)))
  }, digits = 2)

  output$p_bio <- renderPlot({
    s <- sim(); b <- base()
    df <- rbind(data.frame(time = s$time, arm = "Treatment", v = s$PSA),
                data.frame(time = b$time, arm = "No drug", v = b$PSA))
    ggplot(df, aes(time / 30.44, v, colour = arm)) + geom_line(linewidth = 1) +
      labs(x = "Month", y = "Serum PSA (ng/mL)", colour = NULL,
           title = "PSA: 5ARIs halve it; double the measured value when screening for cancer") +
      scale_colour_manual(values = c("Treatment" = "firebrick", "No drug" = "grey40"))
  })
  output$p_tissue <- renderPlot({
    s <- sim()
    df <- rbind(data.frame(time = s$time, v = s$EPI, part = "Epithelium"),
                data.frame(time = s$time, v = s$STR, part = "Stroma"))
    ggplot(df, aes(time / 30.44, v, fill = part)) + geom_area(alpha = 0.8) +
      labs(x = "Month", y = "Volume (mL)", fill = NULL, title = "Tissue compartments")
  })

  output$p_events <- renderPlot({
    s <- sim(); b <- base()
    df <- rbind(data.frame(time = s$time, arm = "Treatment", v = 100 * s$AUR, e = "Acute urinary retention"),
                data.frame(time = b$time, arm = "No drug", v = 100 * b$AUR, e = "Acute urinary retention"),
                data.frame(time = s$time, arm = "Treatment", v = 100 * s$SURG, e = "BPH surgery"),
                data.frame(time = b$time, arm = "No drug", v = 100 * b$SURG, e = "BPH surgery"))
    ggplot(df, aes(time / 365, v, colour = arm)) + geom_line(linewidth = 1) + facet_wrap(~e) +
      labs(x = "Year", y = "Cumulative incidence (%)", colour = NULL) +
      scale_colour_manual(values = c("Treatment" = "firebrick", "No drug" = "grey40"))
  })
  output$t_events <- renderTable({
    s <- sim(); b <- base(); n <- nrow(s)
    data.frame(Event = c("AUR", "Surgery"),
               `No drug %` = 100 * c(tail(b$AUR, 1), tail(b$SURG, 1)),
               `Treatment %` = 100 * c(tail(s$AUR, 1), tail(s$SURG, 1)),
               `Risk reduction %` = 100 * (1 - c(tail(s$AUR, 1) / tail(b$AUR, 1), tail(s$SURG, 1) / tail(b$SURG, 1))),
               check.names = FALSE)
  }, digits = 2)

  output$t_valid <- renderTable({
    if (!file.exists(calib_file)) return(data.frame(Note = "Run bph_validation.R to create bph_calibration.csv"))
    read.csv(calib_file)[, c("id", "type", "check", "source", "target", "model", "accept", "pass")]
  })
}

shinyApp(ui, server)
