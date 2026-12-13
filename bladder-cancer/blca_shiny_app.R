## =============================================================================
##  Bladder cancer QSP v2.0 — Shiny dashboard (방광암 QSP 대시보드)
##  Front-end for blca_mrgsolve_model.R (sourced, not copied).
##  Needs: shiny, ggplot2, mrgsolve.   Run: shiny::runApp("blca_shiny_app.R")
##  or  Rscript -e 'shiny::runApp("blca_shiny_app.R", port = 7790)'
## =============================================================================
library(shiny)
library(ggplot2)
.here <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) NULL)
if (!exists("blca")) {
  f <- "blca_mrgsolve_model.R"
  if (!file.exists(f) && !is.null(.here)) f <- file.path(.here, f)
  source(f)
}
cal_file <- "blca_calibration.csv"
cal_tab <- if (file.exists(cal_file)) read.csv(cal_file, stringsAsFactors = FALSE) else NULL

mets <- blca_regimens[blca_regimens$type == 1, ]
nmibc <- blca_regimens[blca_regimens$type == 2, ]
th <- theme_bw(base_size = 13)

ui <- fluidPage(
  titlePanel("Bladder cancer (urothelial carcinoma) QSP v2.0 · 방광암 QSP"),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Patient · 환자"),
      selectInput("reg", "Regimen (metastatic UC)", setNames(mets$key, mets$label), "pembro"),
      selectInput("line", "Line of therapy", c("1L" = 1, "2L post-platinum" = 2, "3L post-ICI" = 3), 2),
      checkboxInput("fgfr", "FGFR2/3-altered tumour", FALSE),
      sliderInput("sld0", "Baseline SLD (mm)", 15, 250, 75),
      sliderInput("kg", "Untreated growth KG (1/day)", 0.001, 0.03, blca_pop$KG_med, step = 0.0005),
      sliderInput("fr", "Drug-resistant fraction FR", 0.001, 0.8, blca_pop$FR_med, step = 0.005),
      sliderInput("immg", "Immune potential IMMG (TMB / T-cell inflamed)", 0.01, 5,
                  round(blca_pop$IMMG_med, 3), step = 0.01),
      sliderInput("days", "Simulation length (days)", 90, 1095, 365, step = 15),
      hr(),
      h4("Virtual trial · 가상 임상시험"),
      sliderInput("n", "Patients per arm", 50, 400, 150, step = 50),
      actionButton("go", "Run virtual trial", class = "btn-primary")
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("1 Patient profile",
          h4("Selected patient and regimen"), tableOutput("profile"),
          p("IMMG is the ratio of baseline immune killing to net tumour growth; PD-1/PD-L1 blockade",
            "multiplies immune killing, so patients with high IMMG respond to checkpoint inhibitors.",
            "FR is the fraction of tumour cells resistant to cytotoxic and targeted drugs.")),
        tabPanel("2 PK", plotOutput("pk", height = 520), tableOutput("pktab")),
        tabPanel("3 Immune PD", plotOutput("imm", height = 520)),
        tabPanel("4 Tumour response", plotOutput("sld", height = 420), tableOutput("resp")),
        tabPanel("5 Clinical endpoints",
          p("Press 'Run virtual trial'. ORR = confirmed RECIST PR/CR; PFS/OS medians from the simulated cohort."),
          tableOutput("trialtab"), plotOutput("waterfall", height = 330), plotOutput("km", height = 330)),
        tabPanel("6 Scenario comparison", plotOutput("cmp", height = 520), tableOutput("cmptab")),
        tabPanel("7 Biomarkers & toxicity", plotOutput("bio", height = 560)),
        tabPanel("8 NMIBC / BCG",
          selectInput("nreg", "NMIBC regimen", setNames(nmibc$key, nmibc$label), "bcg_maint"),
          sliderInput("bcgs", "BCG responsiveness (individual)", 0.05, 5, 1, step = 0.05),
          plotOutput("nmibc", height = 420), tableOutput("nmibctab")),
        tabPanel("9 Calibration", tableOutput("cal"))
      )
    )
  )
)

server <- function(input, output, session) {
  par_r <- reactive(list(SLD0 = input$sld0, KG = input$kg, FR = input$fr, IMMG = input$immg,
                         FGFR = as.numeric(input$fgfr || input$reg == "erda"),
                         H0 = unname(blca_pop$H0[as.character(input$line)])))
  sim <- reactive(blca_run(input$reg, days = input$days, delta = 0.25, param = par_r()))
  base <- reactive(blca_run("none", days = input$days, delta = 1, param = par_r()))

  output$profile <- renderTable({
    p <- par_r()
    data.frame(Item = c("Regimen", "Line", "FGFR-altered", "Baseline SLD (mm)", "KG (1/d)",
                        "Volume doubling (d)", "Resistant fraction", "IMMG", "Baseline hazard H0 (1/d)"),
               Value = c(mets$label[mets$key == input$reg], input$line, p$FGFR == 1, p$SLD0, p$KG,
                         round(log(2) / p$KG), p$FR, p$IMMG, signif(p$H0, 3)))
  })
  output$pk <- renderPlot({
    s <- sim(); L <- list(
      data.frame(time = s$time, value = s$CPEM, what = "Pembrolizumab (ug/mL)"),
      data.frame(time = s$time, value = s$CATZ, what = "Atezolizumab (ug/mL)"),
      data.frame(time = s$time, value = s$CERD, what = "Erdafitinib (ng/mL)"),
      data.frame(time = s$time, value = s$CADC, what = "EV ADC (ug/mL)"),
      data.frame(time = s$time, value = s$CMMAE, what = "Free MMAE (ng/mL)"),
      data.frame(time = s$time, value = s$CGEM + s$CCIS, what = "Gemcitabine + cisplatin (ug/mL)"))
    d <- do.call(rbind, L)
    ggplot(d, aes(time, value)) + geom_line(colour = "#1f5fa8") +
      facet_wrap(~what, scales = "free_y", ncol = 2) + labs(x = "Day", y = NULL) + th
  })
  output$pktab <- renderTable({
    s <- sim()
    data.frame(Analyte = c("Pembrolizumab", "Atezolizumab", "Erdafitinib", "EV ADC", "MMAE"),
               Cmax = c(max(s$CPEM), max(s$CATZ), max(s$CERD), max(s$CADC), max(s$CMMAE)),
               Units = c("ug/mL", "ug/mL", "ng/mL", "ug/mL", "ng/mL"),
               `Max target occupancy %` = c(100 * max(s$ROPD1), 100 * max(s$ROPDL1), NA, NA, NA),
               check.names = FALSE)
  }, digits = 2)
  output$imm <- renderPlot({
    s <- sim()
    d <- rbind(data.frame(time = s$time, value = s$CTL, what = "CD8 effector (x baseline)"),
               data.frame(time = s$time, value = s$IFN, what = "IFN-gamma (x baseline)"),
               data.frame(time = s$time, value = s$PDL1, what = "PD-L1 (x baseline)"),
               data.frame(time = s$time, value = s$TSUP, what = "Suppressive TME (x baseline)"),
               data.frame(time = s$time, value = 100 * pmax(s$ROPD1, s$ROPDL1), what = "PD-1/PD-L1 occupancy (%)"))
    ggplot(d, aes(time, value)) + geom_line(colour = "#7b2d8b") +
      facet_wrap(~what, scales = "free_y", ncol = 2) + labs(x = "Day", y = NULL) + th
  })
  output$sld <- renderPlot({
    s <- sim(); b <- base()
    d <- rbind(data.frame(time = s$time, SLD = s$SLDCHG, arm = "Treated"),
               data.frame(time = b$time, SLD = b$SLDCHG, arm = "Untreated"))
    ggplot(d, aes(time, SLD, colour = arm)) + geom_line(linewidth = 1) +
      geom_hline(yintercept = c(-30, 20), linetype = 2, colour = "grey50") +
      labs(x = "Day", y = "SLD change from baseline (%)", colour = NULL) + th
  })
  output$resp <- renderTable({
    s <- sim(); a <- s[s$time %in% blca_assess_times(input$days), ]
    data.frame(`Best SLD change (%)` = min(a$SLDCHG), `Day of nadir` = a$time[which.min(a$SLDCHG)],
               `Progressed (latch)` = max(s$PRG) > 0.5,
               `Survival probability at end` = round(tail(s$SURV, 1), 3), check.names = FALSE)
  }, digits = 1)

  trial <- eventReactive(input$go, {
    withProgress(message = "Simulating virtual trial", {
      tr <- blca_trial(input$reg, n = input$n, line = as.numeric(input$line),
                       fgfr = as.numeric(input$fgfr || input$reg == "erda"), days = 1095, seed = 7)
      nt <- blca_trial("none", n = input$n, line = as.numeric(input$line), days = 1095, seed = 7)
      list(tr = tr, nt = nt)
    })
  })
  output$trialtab <- renderTable({
    t <- trial()
    s <- rbind(attr(t$tr, "summary"), attr(t$nt, "summary"))
    data.frame(Arm = c(input$reg, "untreated"), round(s, 1), check.names = FALSE)
  })
  output$waterfall <- renderPlot({
    r <- trial()$tr; r <- r[order(-r$best), ]; r$i <- seq_len(nrow(r))
    ggplot(r, aes(i, pmin(best, 100), fill = resp)) + geom_col() +
      geom_hline(yintercept = c(-30, 20), linetype = 2) +
      scale_fill_manual(values = c(`FALSE` = "grey60", `TRUE` = "#1f5fa8")) +
      labs(x = "Patient", y = "Best SLD change (%)", fill = "Confirmed response") + th
  })
  output$km <- renderPlot({
    t <- trial(); tt <- seq(0, 1095, 7)
    km <- function(x, arm, what) data.frame(time = tt / 30.44, S = sapply(tt, function(u) mean(x > u)), arm = arm, what = what)
    d <- rbind(km(t$tr$os, input$reg, "OS"), km(t$nt$os, "untreated", "OS"),
               km(t$tr$pfs, input$reg, "PFS"), km(t$nt$pfs, "untreated", "PFS"))
    ggplot(d, aes(time, S, colour = arm)) + geom_step(linewidth = 1) + facet_wrap(~what) +
      labs(x = "Months", y = "Proportion", colour = NULL) + th
  })

  cmp <- reactive({
    do.call(rbind, lapply(mets$key, function(k) {
      s <- blca_run(k, days = input$days, delta = 2,
                    param = modifyList(par_r(), list(FGFR = as.numeric(input$fgfr || k == "erda"))))
      data.frame(time = s$time, SLDCHG = s$SLDCHG, SURV = s$SURV, regimen = k)
    }))
  })
  output$cmp <- renderPlot({
    ggplot(cmp(), aes(time, SLDCHG, colour = regimen)) + geom_line(linewidth = 0.9) +
      geom_hline(yintercept = c(-30, 20), linetype = 2, colour = "grey50") +
      labs(x = "Day", y = "SLD change (%)", colour = NULL) + th
  })
  output$cmptab <- renderTable({
    d <- cmp()
    do.call(rbind, lapply(split(d, d$regimen), function(x)
      data.frame(regimen = x$regimen[1], `Best SLD change %` = min(x$SLDCHG),
                 `SLD change at end %` = tail(x$SLDCHG, 1), `Survival prob. at end` = tail(x$SURV, 1),
                 check.names = FALSE)))
  }, digits = 2)
  output$bio <- renderPlot({
    s <- sim()
    d <- rbind(data.frame(time = s$time, value = s$ANC, what = "Neutrophils (10^9/L)"),
               data.frame(time = s$time, value = s$PO4, what = "Serum phosphate (mg/dL)"),
               data.frame(time = s$time, value = s$SLD, what = "SLD (mm)"),
               data.frame(time = s$time, value = 1 - s$SURV, what = "Cumulative death probability"))
    ref <- data.frame(what = c("Neutrophils (10^9/L)", "Serum phosphate (mg/dL)"), y = c(1, 5.5))
    ggplot(d, aes(time, value)) + geom_line(colour = "#b5473a") +
      geom_hline(data = ref, aes(yintercept = y), linetype = 2) +
      facet_wrap(~what, scales = "free_y", ncol = 2) + labs(x = "Day", y = NULL) + th
  })
  nm <- reactive(blca_run(input$nreg, days = 1825, delta = 1, param = list(BCGS = input$bcgs)))
  output$nmibc <- renderPlot({
    s <- nm()
    d <- rbind(data.frame(time = s$time, value = s$TB, what = "Residual tumour (1 = detectable)"),
               data.frame(time = s$time, value = s$INN, what = "BCG innate/Th1 activity"),
               data.frame(time = s$time, value = s$MEM, what = "BCG immune memory"),
               data.frame(time = s$time, value = s$NMP22, what = "Urine NMP22 (U/mL)"))
    ggplot(d, aes(time / 30.44, value)) + geom_line(colour = "#2e7d32") +
      facet_wrap(~what, scales = "free_y", ncol = 2) + labs(x = "Months after TURBT", y = NULL) + th
  })
  output$nmibctab <- renderTable({
    s <- nm(); k <- which(s$TB >= 1)
    data.frame(`Recurrence` = length(k) > 0,
               `Months to recurrence` = if (length(k)) s$time[k[1]] / 30.44 else NA,
               `BCG instillations` = sum(blca_events(input$nreg, 1825)$amt %||% 0), check.names = FALSE)
  }, digits = 1)
  output$cal <- renderTable({
    if (is.null(cal_tab)) return(data.frame(note = "Run blca_validation.R to create blca_calibration.csv"))
    cal_tab[, c("id", "type", "check", "model", "lo", "hi", "pass", "source")]
  })
}

shinyApp(ui, server)
