# =============================================================================
#  Bronchial asthma QSP v2.0 — Shiny app (sources ba_mrgsolve_model.R)
#  Run from bronchial-asthma/:  shiny::runApp("ba_shiny_app.R")
#  Needs: shiny, ggplot2, mrgsolve.
# =============================================================================
library(shiny)
library(ggplot2)
local({
  here <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) ".")
  f <- if (file.exists("ba_mrgsolve_model.R")) "ba_mrgsolve_model.R" else file.path(here, "ba_mrgsolve_model.R")
  source(f, local = globalenv())
})

regs <- setNames(ba_regimens$key, ba_regimens$label)
trials <- c("QUEST (unselected eos)" = "QUEST", "NAVIGATOR (unselected eos)" = "NAVIGATOR",
            "MENSA (eos >= 150)" = "MENSA", "SIROCCO (eos >= 300)" = "SIROCCO",
            "INNOVATE (allergic, IgE 30-700)" = "INNOVATE")
th <- theme_bw(base_size = 13)
cal_file <- if (file.exists("ba_calibration.csv")) "ba_calibration.csv" else NULL

ui <- fluidPage(
  titlePanel("Bronchial asthma QSP model v2.0 · 기관지 천식 QSP 모델"),
  sidebarLayout(
    sidebarPanel(width = 3,
      selectInput("reg", "Regimen (added to ICS/LABA)", regs, selected = "DUPI300"),
      sliderInput("weeks", "Simulation length (weeks)", 4, 104, 52, step = 4),
      tags$hr(), tags$b("Patient"),
      sliderInput("eos", "Blood eosinophils (cells/uL)", 20, 1500, 350, step = 10),
      sliderInput("feno", "FeNO (ppb)", 5, 150, 35),
      sliderInput("ige", "Total IgE (IU/mL)", 10, 1500, 200, step = 10),
      sliderInput("wt", "Body weight (kg)", 40, 140, 75),
      sliderInput("fev1pp", "Pre-BD FEV1 (% predicted)", 30, 90, 60),
      sliderInput("ics", "Background ICS (ug/d fluticasone eq.)", 0, 2000, 1000, step = 50),
      sliderInput("lam0", "Exacerbations per year on background therapy", 0.5, 6, 2, step = 0.1),
      tags$hr(), tags$b("Virtual trial"),
      selectInput("trial", "Population", trials),
      numericInput("ntr", "Patients per arm", 150, 20, 600, 10),
      numericInput("seed", "Seed", 2026),
      actionButton("go", "Run virtual trial")
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("1 Patient profile", br(), tableOutput("ptab"), plotOutput("p_ft2", height = 300)),
        tabPanel("2 Pharmacokinetics", br(), plotOutput("p_pk", height = 420), tableOutput("pk_tab")),
        tabPanel("3 Type-2 network", br(), plotOutput("p_pd", height = 520)),
        tabPanel("4 Clinical endpoints", br(), plotOutput("p_clin", height = 420), tableOutput("clin_tab")),
        tabPanel("5 Virtual trial", br(), p("Selected regimen vs placebo in the chosen population (press Run virtual trial). Exacerbation counts are drawn from a negative-binomial process (shape 1) around each patient's expected count."),
                 plotOutput("p_trial", height = 360), tableOutput("trial_tab")),
        tabPanel("6 Scenario comparison", br(), plotOutput("p_cmp", height = 420), tableOutput("cmp_tab")),
        tabPanel("7 Biomarkers", br(), plotOutput("p_bio", height = 520)),
        tabPanel("8 Calibration", br(), p("Validation checks from ba_validation.R (ba_calibration.csv)."), tableOutput("cal_tab"))
      )
    )
  )
)

server <- function(input, output, session) {
  patient <- reactive({
    p <- ba_typical()
    p$EOS0 <- input$eos; p$FENO0 <- input$feno; p$IGE0 <- input$ige; p$WT <- input$wt
    p$FEV10 <- p$FEV1P * input$fev1pp / 100; p$ICS0 <- input$ics; p$DICS <- input$ics; p$LAM0 <- input$lam0
    p
  })
  days <- reactive(7 * input$weeks)
  sim <- reactive({ shiny::req(input$reg); ba_run(input$reg, patient(), days(), 1) })
  sim0 <- reactive(ba_run("PBO", patient(), days(), 7))

  output$ptab <- renderTable({
    p <- patient(); ft2 <- p$EOS0^2 / (p$EOS0^2 + 150^2)
    d <- if (input$reg == "OMAL") ba_omal_dose(p$IGE0, p$WT) else NULL
    data.frame(Item = c("Blood eosinophils", "FeNO", "Total IgE", "FEV1 (pre-BD)", "Background ICS",
                        "Type-2 share of exacerbation risk (fT2)", "Omalizumab dose (label table)"),
               Value = c(sprintf("%.0f cells/uL", p$EOS0), sprintf("%.0f ppb", p$FENO0), sprintf("%.0f IU/mL", p$IGE0),
                         sprintf("%.2f L (%.0f %% pred)", p$FEV10, input$fev1pp), sprintf("%.0f ug/d FP", p$ICS0),
                         sprintf("%.2f", ft2),
                         if (is.null(d)) "-" else sprintf("%.0f mg every %.0f days", d[["amt"]], d[["ii"]])))
  })
  output$p_ft2 <- renderPlot({
    e <- seq(10, 1500, 10)
    ggplot(data.frame(e = e, f = e^2 / (e^2 + 150^2)), aes(e, f)) + geom_line(linewidth = 1) +
      geom_vline(xintercept = input$eos, linetype = 2, colour = "firebrick") +
      labs(x = "Blood eosinophils (cells/uL)", y = "fT2", title = "Type-2 share of exacerbation risk") + th
  })
  output$p_pk <- renderPlot({
    o <- sim()
    d <- rbind(data.frame(t = o$time / 7, c = o$CMEP, drug = "mepolizumab"), data.frame(t = o$time / 7, c = o$CBEN, drug = "benralizumab"),
               data.frame(t = o$time / 7, c = o$CDUP, drug = "dupilumab"), data.frame(t = o$time / 7, c = o$CTEZ, drug = "tezepelumab"),
               data.frame(t = o$time / 7, c = o$COMA, drug = "omalizumab (free)"))
    d <- d[d$drug %in% unique(d$drug[d$c > 1e-6]), , drop = FALSE]
    if (!nrow(d)) d <- data.frame(t = o$time / 7, c = 0, drug = "none")
    ggplot(d, aes(t, c, colour = drug)) + geom_line(linewidth = 1) +
      labs(x = "Week", y = "Serum concentration (mg/L)", title = "Biologic PK") + th
  })
  output$pk_tab <- renderTable({
    o <- sim(); w <- o$time >= max(o$time) - 56
    data.frame(Drug = c("mepolizumab", "benralizumab", "dupilumab", "tezepelumab", "omalizumab (free)"),
               Cmax = sapply(list(o$CMEP, o$CBEN, o$CDUP, o$CTEZ, o$COMA), max),
               `Trough (last 8 w)` = sapply(list(o$CMEP, o$CBEN, o$CDUP, o$CTEZ, o$COMA), function(x) min(x[w])), check.names = FALSE)
  }, digits = 2)
  output$p_pd <- renderPlot({
    o <- sim(); v <- c(TSLPF = "Free TSLP", TH2 = "Th2/ILC2 activity", IL5S = "IL-5 signal", IL13S = "IL-4/IL-13 signal",
                       EOP = "Marrow eosinophil output", EOT = "Airway eosinophils", FCE = "Mast-cell FcERI", MUC = "Mucus plugging")
    d <- do.call(rbind, lapply(names(v), function(k) data.frame(t = o$time / 7, y = o[[k]], s = v[[k]])))
    ggplot(d, aes(t, y)) + geom_line(linewidth = 1, colour = "steelblue") + facet_wrap(~s, ncol = 4) +
      geom_hline(yintercept = 1, linetype = 3) + labs(x = "Week", y = "Relative to baseline") + th
  })
  output$p_clin <- renderPlot({
    o <- sim(); b <- sim0()
    d <- rbind(data.frame(t = o$time / 7, y = 1000 * o$FEV1D, arm = "regimen", m = "FEV1 change (mL)"),
               data.frame(t = b$time / 7, y = 1000 * b$FEV1D, arm = "placebo", m = "FEV1 change (mL)"),
               data.frame(t = o$time / 7, y = o$CUMH, arm = "regimen", m = "Expected exacerbations (cumulative)"),
               data.frame(t = b$time / 7, y = b$CUMH, arm = "placebo", m = "Expected exacerbations (cumulative)"),
               data.frame(t = o$time / 7, y = o$HRX, arm = "regimen", m = "Exacerbation hazard ratio"))
    ggplot(d, aes(t, y, colour = arm)) + geom_line(linewidth = 1) + facet_wrap(~m, scales = "free_y") +
      labs(x = "Week", y = NULL) + th + theme(legend.position = "bottom")
  })
  output$clin_tab <- renderTable({
    o <- sim(); b <- sim0(); z <- o[nrow(o), ]; zb <- b[nrow(b), ]
    data.frame(Endpoint = c("Expected exacerbations, regimen", "Expected exacerbations, placebo", "Rate ratio",
                            "FEV1 change (mL)", "Hazard ratio at end"),
               Value = c(z$CUMH, zb$CUMH, z$CUMH / zb$CUMH, 1000 * z$FEV1D, z$HRX))
  }, digits = 3)

  trial <- eventReactive(input$go, {
    pop <- ba_pop(input$ntr, input$trial, input$seed); pop$LAM0 <- rgamma(nrow(pop), 2, 2 / input$lam0)
    t <- ba_trial(input$reg, pop, days(), fev1_day = days())
    set.seed(input$seed + 1)
    cnt <- function(x) rpois(length(x), x * rgamma(length(x), 1, 1))
    ea <- t$a[t$a$time == max(t$a$time), ]; eb <- t$b[t$b$time == max(t$b$time), ]
    list(t = t, pop = pop, na = cnt(ea$CUMH), nb = cnt(eb$CUMH), T = max(t$a$time) / 365)
  })
  output$p_trial <- renderPlot({
    x <- trial(); pop <- x$pop
    d <- data.frame(eos = pop$EOS0, rr = x$t$a$CUMH[x$t$a$time == max(x$t$a$time)] / x$t$b$CUMH[x$t$b$time == max(x$t$b$time)])
    ggplot(d, aes(eos, rr)) + geom_point(alpha = 0.5) + scale_x_log10() +
      labs(x = "Baseline blood eosinophils (cells/uL, log)", y = "Individual expected rate ratio", title = "Who benefits") + th
  })
  output$trial_tab <- renderTable({
    x <- trial()
    data.frame(Metric = c("Patients", "Annualised exacerbation rate, regimen (sampled)", "Annualised rate, placebo (sampled)",
                          "Rate ratio (sampled counts)", "Rate ratio (expected, paired)", "FEV1 vs placebo (mL)",
                          "Blood eosinophil ratio (geometric mean)"),
               Value = c(length(x$na), sum(x$na) / length(x$na) / x$T, sum(x$nb) / length(x$nb) / x$T,
                         sum(x$na) / max(1, sum(x$nb)), x$t$RR, x$t$dFEV1_mL, x$t$eos_ratio))
  }, digits = 3)
  cmp <- reactive({
    ks <- c("PBO", "MEPO100", "BENRA_Q8", "DUPI300", "TEZE210", "OMAL")
    do.call(rbind, lapply(ks, function(k) { o <- ba_run(k, patient(), days(), 7); cbind(o, key = k) }))
  })
  output$p_cmp <- renderPlot({
    d <- cmp(); d$label <- ba_regimens$label[match(d$key, ba_regimens$key)]
    ggplot(d, aes(time / 7, CUMH, colour = label)) + geom_line(linewidth = 1) +
      labs(x = "Week", y = "Expected exacerbations (cumulative)", colour = NULL) + th + theme(legend.position = "bottom") +
      guides(colour = guide_legend(ncol = 2))
  })
  output$cmp_tab <- renderTable({
    d <- cmp(); z <- d[d$time == max(d$time), ]; base <- z$CUMH[z$key == "PBO"]
    data.frame(Regimen = ba_regimens$label[match(z$key, ba_regimens$key)], `Rate ratio` = z$CUMH / base,
               `FEV1 change (mL)` = 1000 * z$FEV1D, `Blood eos` = z$EOS, FeNO = z$FENO, `Free IgE (IU/mL)` = z$IGE_FREE,
               check.names = FALSE)
  }, digits = 2)
  output$p_bio <- renderPlot({
    o <- sim()
    d <- rbind(data.frame(t = o$time / 7, y = o$EOS, m = "Blood eosinophils (cells/uL)"),
               data.frame(t = o$time / 7, y = o$FENO, m = "FeNO (ppb)"),
               data.frame(t = o$time / 7, y = o$IGE_TOT, m = "Total IgE (IU/mL)"),
               data.frame(t = o$time / 7, y = o$IGE_FREE, m = "Free IgE (IU/mL)"))
    ggplot(d, aes(t, y)) + geom_line(linewidth = 1, colour = "darkgreen") + facet_wrap(~m, scales = "free_y") +
      labs(x = "Week", y = NULL) + th
  })
  output$cal_tab <- renderTable({
    if (is.null(cal_file)) return(data.frame(note = "ba_calibration.csv not found; run ba_validation.R"))
    read.csv(cal_file)[, c("id", "type", "check", "model", "lo", "hi", "pass", "source")]
  })
}

shinyApp(ui, server)
