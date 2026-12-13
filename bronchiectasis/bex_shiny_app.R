# =============================================================================
#  Bronchiectasis QSP v2.0 — Shiny app (sources bex_mrgsolve_model.R)
#  Run from bronchiectasis/:  shiny::runApp("bex_shiny_app.R")
#  Needs: shiny, ggplot2, mrgsolve.
# =============================================================================
library(shiny)
library(ggplot2)
local({
  here <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) ".")
  f <- if (file.exists("bex_mrgsolve_model.R")) "bex_mrgsolve_model.R" else file.path(here, "bex_mrgsolve_model.R")
  source(f, local = globalenv())
})

regs <- setNames(bex_regimens$key, bex_regimens$label)
trials <- c("ASPEN (brensocatib, 35 % P. aeruginosa)" = "ASPEN", "EMBRACE (azithromycin, frequent exacerbators)" = "EMBRACE",
            "BAT (azithromycin, >= 3 infections/yr)" = "BAT", "PROMIS-I (P. aeruginosa, >= 2 exacerbations)" = "PROMIS",
            "RESPIRE 1 (inhaled ciprofloxacin)" = "RESPIRE1", "Mannitol trial (Bilton 2014)" = "MANNITOL",
            "rhDNase trial (idiopathic, O'Donnell 1998)" = "RHDNASE")
th <- theme_bw(base_size = 13)
cal_file <- if (file.exists("bex_calibration.csv")) "bex_calibration.csv" else NULL

ui <- fluidPage(
  titlePanel("Bronchiectasis QSP model v2.0 · 기관지 확장증 QSP 모델"),
  sidebarLayout(
    sidebarPanel(width = 3,
      selectInput("reg", "Regimen", regs, selected = "AZ250QD"),
      sliderInput("weeks", "Simulation length (weeks)", 4, 104, 52, step = 4),
      tags$hr(), tags$b("Patient"),
      checkboxInput("pa", "Chronic P. aeruginosa infection", TRUE),
      sliderInput("b0l", "Sputum bacterial density (log10 CFU/mL)", 4, 9, 7.2, step = 0.1),
      sliderInput("ne0", "Sputum active elastase (ug/mL)", 0.5, 100, 10),
      sliderInput("lam0", "Exacerbations per year without treatment", 0.3, 6, 2, step = 0.1),
      sliderInput("fev10", "FEV1 (L)", 0.6, 3.5, 1.8, step = 0.05),
      sliderInput("decl", "Untreated FEV1 decline (mL/yr)", 26, 120, 55),
      sliderInput("fdna", "DNA share of sputum viscosity (non-CF ~0.2, CF ~1)", 0, 1, 0.2, step = 0.05),
      tags$hr(), tags$b("Virtual trial"),
      selectInput("trial", "Population", trials),
      numericInput("ntr", "Patients per arm", 100, 20, 400, 10),
      numericInput("seed", "Seed", 2026),
      actionButton("go", "Run virtual trial")
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("1 Patient profile", br(), tableOutput("ptab"), plotOutput("p_cycle", height = 320)),
        tabPanel("2 Pharmacokinetics", br(), plotOutput("p_pk", height = 440), tableOutput("pk_tab")),
        tabPanel("3 Vicious cycle (PD)", br(), plotOutput("p_pd", height = 540)),
        tabPanel("4 Clinical endpoints", br(), plotOutput("p_clin", height = 420), tableOutput("clin_tab")),
        tabPanel("5 Virtual trial", br(), p("Selected regimen vs placebo in the chosen population (press Run virtual trial). Exacerbation counts are drawn from a Poisson process around each patient's expected count."),
                 plotOutput("p_trial", height = 360), tableOutput("trial_tab")),
        tabPanel("6 Scenario comparison", br(), plotOutput("p_cmp", height = 420), tableOutput("cmp_tab")),
        tabPanel("7 Biomarkers", br(), plotOutput("p_bio", height = 520)),
        tabPanel("8 Acute exacerbation", br(), p("An exacerbation trigger at day 0 (raised bacterial carrying capacity and IL-8 drive, decaying with t1/2 ~4.6 d), with or without oral ciprofloxacin 750 mg bid for 14 days from day 2."),
                 plotOutput("p_exac", height = 460)),
        tabPanel("9 Calibration", br(), p("Validation checks from bex_validation.R (bex_calibration.csv)."), tableOutput("cal_tab"))
      )
    )
  )
)

server <- function(input, output, session) {
  patient <- reactive({
    p <- bex_typical()
    p$PA <- as.numeric(input$pa); p$B0L <- input$b0l; p$NE0 <- input$ne0; p$LAM0 <- input$lam0
    p$FEV10 <- input$fev10; p$DECL <- input$decl; p$FDNA <- input$fdna
    p
  })
  days <- reactive(7 * input$weeks)
  sim  <- reactive({ shiny::req(input$reg); bex_run(input$reg, patient(), days(), 1) })
  sim0 <- reactive(bex_run("PBO", patient(), days(), 7))

  output$ptab <- renderTable({
    p <- patient()
    data.frame(Item = c("Chronic P. aeruginosa", "Sputum bacterial density", "Sputum active elastase",
                        "Sputum IL-8 (assumed)", "Exacerbations / yr (untreated)", "FEV1", "Untreated FEV1 decline",
                        "DNA share of sputum viscosity"),
               Value = c(ifelse(p$PA == 1, "yes", "no"), sprintf("%.1f log10 CFU/mL", p$B0L), sprintf("%.1f ug/mL", p$NE0),
                         sprintf("%.0f ng/mL", p$IL80), sprintf("%.1f", p$LAM0), sprintf("%.2f L", p$FEV10),
                         sprintf("%.0f mL/yr", p$DECL), sprintf("%.2f", p$FDNA)))
  })
  output$p_cycle <- renderPlot({
    o <- sim()
    d <- rbind(data.frame(t = o$time / 7, y = 10^(o$LOGCFU - input$b0l), s = "Bacterial load"),
               data.frame(t = o$time / 7, y = o$NEU, s = "Airway neutrophils"),
               data.frame(t = o$time / 7, y = o$NE, s = "Active elastase"),
               data.frame(t = o$time / 7, y = o$MUC, s = "Mucus burden"),
               data.frame(t = o$time / 7, y = o$MCC, s = "Mucociliary clearance"))
    ggplot(d, aes(t, y, colour = s)) + geom_line(linewidth = 1) + geom_hline(yintercept = 1, linetype = 3) +
      labs(x = "Week", y = "Relative to untreated baseline", colour = NULL, title = "Cole's vicious cycle under the selected regimen") +
      th + theme(legend.position = "bottom")
  })
  output$p_pk <- renderPlot({
    o <- bex_run(input$reg, patient(), min(days(), 56), 1 / 24)
    d <- rbind(data.frame(t = o$time, c = o$CAZP, drug = "azithromycin plasma (mg/L)"),
               data.frame(t = o$time, c = o$CBR / 1000, drug = "brensocatib plasma (mg/L)"),
               data.frame(t = o$time, c = o$CSPU / 100, drug = "inhaled antibiotic sputum (mg/L / 100)"),
               data.frame(t = o$time, c = o$CTOB, drug = "tobramycin serum (mg/L)"),
               data.frame(t = o$time, c = o$CCIP, drug = "ciprofloxacin plasma (mg/L)"))
    d <- d[d$drug %in% unique(d$drug[d$c > 1e-6]), , drop = FALSE]
    if (!nrow(d)) d <- data.frame(t = o$time, c = 0, drug = "none")
    ggplot(d, aes(t, c, colour = drug)) + geom_line(linewidth = 0.8) +
      labs(x = "Day", y = "Concentration", colour = NULL, title = "Drug PK (first 8 weeks, hourly)") + th + theme(legend.position = "bottom")
  })
  output$pk_tab <- renderTable({
    o <- bex_run(input$reg, patient(), min(days(), 56), 1 / 24); w <- o$time >= max(o$time) - 7
    data.frame(Quantity = c("azithromycin plasma (mg/L)", "brensocatib plasma (ng/mL)", "inhaled antibiotic sputum (mg/L)",
                            "tobramycin serum (mg/L)", "ciprofloxacin plasma (mg/L)", "DPP-1 inhibition (brensocatib)"),
               Cmax = sapply(list(o$CAZP, o$CBR, o$CSPU, o$CTOB, o$CCIP, o$IBRX), max),
               `Last-week minimum` = sapply(list(o$CAZP, o$CBR, o$CSPU, o$CTOB, o$CCIP, o$IBRX), function(x) min(x[w])),
               check.names = FALSE)
  }, digits = 3)
  output$p_pd <- renderPlot({
    o <- sim()
    v <- c(BP = "Planktonic bacteria", BB = "Biofilm bacteria", IL8 = "IL-8", NEU = "Airway neutrophils",
           T3 = "NSP content of new neutrophils", NE = "Active elastase", CIL = "Ciliary function", MUC = "Mucus burden")
    d <- do.call(rbind, lapply(names(v), function(k) data.frame(t = o$time / 7, y = o[[k]], s = v[[k]])))
    ggplot(d, aes(t, y)) + geom_line(linewidth = 1, colour = "steelblue") + facet_wrap(~s, ncol = 4, scales = "free_y") +
      labs(x = "Week", y = "State (untreated baseline = 1; bacteria as share of baseline load)") + th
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
                            "Probability exacerbation-free, regimen", "FEV1 change, regimen (mL)", "FEV1 change, placebo (mL)",
                            "Hazard ratio at end"),
               Value = c(z$CUMH, zb$CUMH, z$CUMH / zb$CUMH, exp(-z$CUMH), 1000 * z$FEV1D, 1000 * zb$FEV1D, z$HRX))
  }, digits = 3)

  trial <- eventReactive(input$go, {
    pop <- bex_pop(input$ntr, input$trial, input$seed)
    t <- bex_trial(input$reg, pop, days())
    set.seed(input$seed + 1)
    ea <- t$a[t$a$time == days(), ]; eb <- t$b[t$b$time == days(), ]
    list(t = t, pop = pop, na = rpois(nrow(ea), ea$CUMH), nb = rpois(nrow(eb), eb$CUMH), T = days() / 365, ea = ea, eb = eb)
  })
  output$p_trial <- renderPlot({
    x <- trial()
    d <- data.frame(pa = factor(ifelse(x$pop$PA == 1, "P. aeruginosa", "other / none")), rr = x$ea$CUMH / x$eb$CUMH)
    ggplot(d, aes(pa, rr)) + geom_boxplot() + geom_jitter(width = 0.15, alpha = 0.4) +
      labs(x = NULL, y = "Individual expected rate ratio", title = "Who benefits") + th
  })
  output$trial_tab <- renderTable({
    x <- trial()
    data.frame(Metric = c("Patients", "Annualised exacerbation rate, regimen (sampled)", "Annualised rate, placebo (sampled)",
                          "Rate ratio (sampled counts)", "Rate ratio (expected, paired)", "Exacerbation-free, regimen",
                          "Exacerbation-free, placebo", "FEV1 vs placebo (mL)", "Bacterial density vs placebo (log10)"),
               Value = c(length(x$na), sum(x$na) / length(x$na) / x$T, sum(x$nb) / length(x$nb) / x$T,
                         sum(x$na) / max(1, sum(x$nb)), x$t$RR, x$t$free_a, x$t$free_b, x$t$dFEV1_mL, x$t$dlog))
  }, digits = 3)
  cmp <- reactive({
    ks <- c("PBO", "AZ250QD", "BRN25", "TIS28", "CMS", "MANN", "DNASE", "AZ_BRN25")
    do.call(rbind, lapply(ks, function(k) { o <- bex_run(k, patient(), days(), 7); cbind(o, key = k) }))
  })
  output$p_cmp <- renderPlot({
    d <- cmp(); d$label <- bex_regimens$label[match(d$key, bex_regimens$key)]
    ggplot(d, aes(time / 7, CUMH, colour = label)) + geom_line(linewidth = 1) +
      labs(x = "Week", y = "Expected exacerbations (cumulative)", colour = NULL) + th + theme(legend.position = "bottom") +
      guides(colour = guide_legend(ncol = 2))
  })
  output$cmp_tab <- renderTable({
    d <- cmp(); z <- d[d$time == max(d$time), ]; base <- z$CUMH[z$key == "PBO"]
    data.frame(Regimen = bex_regimens$label[match(z$key, bex_regimens$key)], `Rate ratio` = z$CUMH / base,
               `FEV1 change (mL)` = 1000 * z$FEV1D, `log10 CFU/mL` = z$LOGCFU, `NE (ug/mL)` = z$NEA, `Mucus` = z$MUC,
               check.names = FALSE)
  }, digits = 2)
  output$p_bio <- renderPlot({
    o <- sim()
    d <- rbind(data.frame(t = o$time / 7, y = o$LOGCFU, m = "Sputum bacterial density (log10 CFU/mL)"),
               data.frame(t = o$time / 7, y = o$NEA, m = "Sputum active elastase (ug/mL)"),
               data.frame(t = o$time / 7, y = o$IL8C, m = "Sputum IL-8 (ng/mL)"),
               data.frame(t = o$time / 7, y = 100 * (1 - o$T3), m = "NSP reduction in new neutrophils (%)"))
    ggplot(d, aes(t, y)) + geom_line(linewidth = 1, colour = "darkgreen") + facet_wrap(~m, scales = "free_y") +
      labs(x = "Week", y = NULL) + th
  })
  output$p_exac <- renderPlot({
    a <- bex_run("EXAC", patient(), 42, 0.5); b <- bex_run("EXAC_CIP", patient(), 42, 0.5)
    f <- function(o, arm) rbind(data.frame(t = o$time, y = o$LOGCFU, arm = arm, m = "log10 CFU/mL"),
                                data.frame(t = o$time, y = o$NEA, arm = arm, m = "Active elastase (ug/mL)"),
                                data.frame(t = o$time, y = o$IL8C, arm = arm, m = "IL-8 (ng/mL)"),
                                data.frame(t = o$time, y = o$HRX, arm = arm, m = "Hazard ratio"))
    ggplot(rbind(f(a, "no antibiotic"), f(b, "ciprofloxacin 750 mg bid x 14 d")), aes(t, y, colour = arm)) +
      geom_line(linewidth = 1) + facet_wrap(~m, scales = "free_y") + labs(x = "Day", y = NULL, colour = NULL) +
      th + theme(legend.position = "bottom")
  })
  output$cal_tab <- renderTable({
    if (is.null(cal_file)) return(data.frame(note = "bex_calibration.csv not found; run bex_validation.R"))
    read.csv(cal_file)[, c("id", "type", "check", "model", "lo", "hi", "pass", "source")]
  })
}

shinyApp(ui, server)
