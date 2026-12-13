# =============================================================================
#  Carcinoid Syndrome QSP v2.0 — Shiny app (sources carcsyn_mrgsolve_model.R)
#  카르시노이드 증후군 QSP v2.0 — Shiny 앱
#  Run from carcinoid-syndrome/:  shiny::runApp("carcsyn_shiny_app.R")
#  Needs: shiny, ggplot2, mrgsolve, dplyr.
# =============================================================================
library(shiny)
library(ggplot2)
local({
  here <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) ".")
  f <- if (file.exists("carcsyn_mrgsolve_model.R")) "carcsyn_mrgsolve_model.R" else file.path(here, "carcsyn_mrgsolve_model.R")
  source(f, local = globalenv())
})

regs <- setNames(cs_regimens$key, cs_regimens$label)
th <- theme_bw(base_size = 13)
fit_tab <- if (file.exists("carcsyn_fit.csv")) read.csv("carcsyn_fit.csv") else NULL
cal_tab <- if (file.exists("carcsyn_calibration.csv")) read.csv("carcsyn_calibration.csv") else NULL
kg_pop <- function(name, default) {
  if (!is.null(fit_tab) && name %in% fit_tab$parameter) fit_tab$value[fit_tab$parameter == name] else default
}
trials <- c("PROMID (untreated vs octreotide LAR 30)" = "PROMID",
            "CLARINET (stable disease, lanreotide 120)" = "CLARINET",
            "NETTER-1 (octreotide 60 vs 177Lu-DOTATATE)" = "NETTER1",
            "RADIANT-2 (octreotide 30 +/- everolimus)" = "RADIANT2",
            "Pasireotide phase III (octreotide 40 vs pasireotide 60)" = "PASIR")
trial_def <- list(
  PROMID   = list(kg = "KG_PROMID",   arms = c("NONE", "OCT30")),
  CLARINET = list(kg = "KG_CLARINET", arms = c("NONE", "LAN120")),
  NETTER1  = list(kg = "KG_NETTER1",  arms = c("OCT60", "OCT30_PRRT")),
  RADIANT2 = list(kg = "KG_RADIANT2", arms = c("OCT30", "OCT30_EVE10")),
  PASIR    = list(kg = "KG_PASIR3",   arms = c("OCT40", "PAS60")))

ui <- fluidPage(
  titlePanel("Carcinoid syndrome QSP model v2.0 · 카르시노이드 증후군 QSP 모델"),
  sidebarLayout(
    sidebarPanel(width = 3,
      selectInput("reg", "Regimen", regs, selected = "OCT30_TEL250"),
      sliderInput("months", "Simulation length (months)", 1, 36, 12),
      tags$hr(), tags$b("Patient"),
      sliderInput("tum0", "Viable hepatic tumour burden (g)", 20, 1500, 300, step = 10),
      sliderInput("hiaa0", "Untreated 24-h urinary 5-HIAA (mg/24 h)", 10, 600, 100, step = 5),
      sliderInput("dt", "Untreated tumour volume doubling time (months)", 3, 120, 9),
      selectInput("kren", "SSTR imaging uptake (Krenning)", c("4 (> liver/spleen)" = 1, "3 (> liver)" = 0.7, "2 (= liver)" = 0.4)),
      sliderInput("bmsens", "Gut sensitivity to 5-HT (x typical)", 0.3, 3, 1, step = 0.05),
      tags$hr(), tags$b("Virtual trial"),
      selectInput("trial", "Trial population", trials),
      numericInput("ntr", "Patients per arm", 100, 20, 400, 10),
      numericInput("seed", "Seed", 2026),
      actionButton("go", "Run virtual trial")
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("1 Patient profile", br(), tableOutput("ptab"), plotOutput("p_base", height = 320)),
        tabPanel("2 PK & receptors", plotOutput("p_pk", height = 420), plotOutput("p_occ", height = 300), tableOutput("pk_tab")),
        tabPanel("3 Serotonin & PD", plotOutput("p_pd", height = 520)),
        tabPanel("4 Clinical endpoints", plotOutput("p_clin", height = 420), tableOutput("clin_tab")),
        tabPanel("5 Tumour & PFS", plotOutput("p_tum", height = 320), plotOutput("p_km", height = 360), tableOutput("trial_tab")),
        tabPanel("6 Carcinoid heart disease", plotOutput("p_chd", height = 420), tableOutput("chd_tab")),
        tabPanel("7 Scenario comparison", plotOutput("p_cmp", height = 480), tableOutput("cmp_tab")),
        tabPanel("8 Biomarkers", plotOutput("p_bio", height = 480), tableOutput("bio_tab")),
        tabPanel("9 Crisis", plotOutput("p_crisis", height = 400), tableOutput("crisis_tab")),
        tabPanel("10 Calibration", br(), h4("Fitted parameters (carcsyn_fit.R)"), tableOutput("fit_tab"),
                 h4("Calibration and held-out checks (carcsyn_validation.R)"), tableOutput("cal_tab"))
      )
    )
  )
)

server <- function(input, output, session) {
  pars <- reactive({
    list(TUM0 = input$tum0, HIAA0 = input$hiaa0, KG = log(2) / (input$dt * 30.4375),
         SSTRX = as.numeric(input$kren), BMSENS = input$bmsens)
  })
  days <- reactive(ceiling(input$months * 30.4375))
  sim <- reactive(cs_sim(input$reg, days(), pars()))
  sim_none <- reactive(cs_sim("NONE", days(), pars()))
  lab <- reactive(names(regs)[regs == input$reg])

  output$ptab <- renderTable({
    o <- sim()[1, ]
    data.frame(Quantity = c("Viable tumour (g)", "Untreated u5-HIAA (mg/24 h)", "u5-HIAA (umol/24 h)",
                            "Free plasma 5-HT (ng/mL)", "Whole-blood 5-HT (ng/mL)", "Bowel movements/day",
                            "Flushing episodes/day", "Chromogranin A (ng/mL)", "Tumour doubling time (months)",
                            "Krenning factor"),
               Value = c(o$TUM, o$HIAA, o$HIAA_UMOL, o$FP_NG, o$WB, o$BM, o$FLUSH, o$CGA, input$dt, input$kren))
  }, digits = 2)
  output$p_base <- renderPlot({
    o <- sim()[1, ]
    d <- data.frame(m = c("u5-HIAA / ULN (10 mg)", "Whole-blood 5-HT / 200", "CgA / 100", "BM / 1.5"),
                    v = c(o$HIAA / 10, o$WB / 200, o$CGA / 100, o$BM / 1.5))
    ggplot(d, aes(m, v)) + geom_col(fill = "#4C78A8") + geom_hline(yintercept = 1, linetype = 2) +
      labs(x = NULL, y = "Fold over upper normal limit") + th
  })

  output$p_pk <- renderPlot({
    o <- sim(); d <- rbind(
      data.frame(t = o$time, c = o$C_OCT, drug = "Octreotide (ng/mL)"), data.frame(t = o$time, c = o$C_LAN, drug = "Lanreotide (ng/mL)"),
      data.frame(t = o$time, c = o$C_PAS, drug = "Pasireotide (ng/mL)"), data.frame(t = o$time, c = o$C_TEL, drug = "LP-778902 (ng/mL)"),
      data.frame(t = o$time, c = o$C_EVE, drug = "Everolimus (ng/mL)"), data.frame(t = o$time, c = o$C_CAB, drug = "Cabozantinib (ng/mL)"),
      data.frame(t = o$time, c = o$DOSERATE, drug = "177Lu tumour dose rate (Gy/d)"), data.frame(t = o$time, c = o$C_IFN, drug = "IFN-alpha (IU/mL)"))
    ggplot(d, aes(t, c)) + geom_line(colour = "#E45756") + facet_wrap(~drug, scales = "free_y", ncol = 4) +
      labs(x = "Day", y = NULL, title = lab()) + th
  })
  output$p_occ <- renderPlot({
    o <- sim(); d <- rbind(data.frame(t = o$time, v = o$OCC2, k = "sst2 occupancy"), data.frame(t = o$time, v = o$OCC5, k = "sst5 occupancy"),
                           data.frame(t = o$time, v = o$I_SEC, k = "Inhibition of exocytosis"), data.frame(t = o$time, v = o$INH_TEL, k = "TPH1 inhibition"))
    ggplot(d, aes(t, v, colour = k)) + geom_line(linewidth = 1) + ylim(0, 1) + labs(x = "Day", y = "Fraction", colour = NULL) + th
  })
  output$pk_tab <- renderTable({
    o <- sim(); w <- o$time > max(o$time) - 28
    data.frame(Drug = c("Octreotide", "Lanreotide", "Pasireotide", "LP-778902", "Everolimus", "Cabozantinib"),
               `Mean last 28 d (ng/mL)` = sapply(c("C_OCT", "C_LAN", "C_PAS", "C_TEL", "C_EVE", "C_CAB"), function(v) mean(o[w, v])),
               `Min last 28 d (ng/mL)` = sapply(c("C_OCT", "C_LAN", "C_PAS", "C_TEL", "C_EVE", "C_CAB"), function(v) min(o[w, v])), check.names = FALSE)
  }, digits = 2)

  output$p_pd <- renderPlot({
    o <- sim(); d <- rbind(
      data.frame(t = o$time, v = o$PROD, k = "Tumour 5-HT synthesis (mg/d)"), data.frame(t = o$time, v = o$REL, k = "Tumour 5-HT release (mg/d)"),
      data.frame(t = o$time, v = o$ST, k = "Tumour 5-HT store (mg)"), data.frame(t = o$time, v = o$FP_NG, k = "Free plasma 5-HT (ng/mL)"),
      data.frame(t = o$time, v = o$WB, k = "Whole-blood 5-HT (ng/mL)"), data.frame(t = o$time, v = o$HIAA, k = "u5-HIAA (mg/24 h)"),
      data.frame(t = o$time, v = o$TK, k = "Tachykinin secretion (x normal)"), data.frame(t = o$time, v = o$VIC, k = "Valve 5-HT2B activation"))
    ggplot(d, aes(t, v)) + geom_line(colour = "#4C78A8") + facet_wrap(~k, scales = "free_y", ncol = 4) + labs(x = "Day", y = NULL) + th
  })

  output$p_clin <- renderPlot({
    o <- sim(); n <- sim_none()
    d <- rbind(data.frame(t = o$time, v = o$BM, k = "Bowel movements/day", arm = "Selected"),
               data.frame(t = n$time, v = n$BM, k = "Bowel movements/day", arm = "Untreated"),
               data.frame(t = o$time, v = o$FLUSH, k = "Flushing episodes/day", arm = "Selected"),
               data.frame(t = n$time, v = n$FLUSH, k = "Flushing episodes/day", arm = "Untreated"),
               data.frame(t = o$time, v = o$HIAA, k = "u5-HIAA (mg/24 h)", arm = "Selected"),
               data.frame(t = n$time, v = n$HIAA, k = "u5-HIAA (mg/24 h)", arm = "Untreated"))
    ggplot(d, aes(t, v, colour = arm)) + geom_line(linewidth = 1) + facet_wrap(~k, scales = "free_y") +
      labs(x = "Day", y = NULL, colour = NULL) + th
  })
  output$clin_tab <- renderTable({
    o <- sim(); w12 <- which.min(abs(o$time - 84)); e <- nrow(o)
    data.frame(Endpoint = c("BM/day", "Flushing/day", "u5-HIAA (mg/24 h)"),
               Baseline = c(o$BM[1], o$FLUSH[1], o$HIAA[1]),
               `Week 12` = c(o$BM[w12], o$FLUSH[w12], o$HIAA[w12]),
               End = c(o$BM[e], o$FLUSH[e], o$HIAA[e]),
               `Change at end (%)` = 100 * (c(o$BM[e], o$FLUSH[e], o$HIAA[e]) / c(o$BM[1], o$FLUSH[1], o$HIAA[1]) - 1), check.names = FALSE)
  }, digits = 2)

  output$p_tum <- renderPlot({
    o <- sim(); n <- sim_none()
    d <- rbind(data.frame(t = o$time, v = o$VRAD, arm = "Selected: imaged"), data.frame(t = o$time, v = o$TUM, arm = "Selected: viable"),
               data.frame(t = n$time, v = n$VRAD, arm = "Untreated"))
    ggplot(d, aes(t / 30.4375, v, colour = arm)) + geom_line(linewidth = 1) +
      labs(x = "Month", y = "Hepatic tumour (g)", colour = NULL) + th
  })
  trial_res <- eventReactive(input$go, {
    td <- trial_def[[input$trial]]
    pop <- cs_population(input$ntr, kg_pop(td$kg, 0.003), seed = input$seed)
    lapply(td$arms, function(a) { r <- cs_trial(a, pop, months = 30, scan = 84); r$arm <- a; r })
  }, ignoreNULL = FALSE)
  output$p_km <- renderPlot({
    rs <- trial_res()
    km <- do.call(rbind, lapply(rs, function(r) {
      tt <- sort(unique(c(0, r$t_mo))); data.frame(arm = r$arm[1], t = tt, s = sapply(tt, function(x) cs_km_at(r, x)))
    }))
    ggplot(km, aes(t, s, colour = arm)) + geom_step(linewidth = 1) + ylim(0, 1) +
      labs(x = "Month", y = "Progression-free", colour = NULL, title = paste("Virtual trial:", input$trial)) + th
  })
  output$trial_tab <- renderTable({
    do.call(rbind, lapply(trial_res(), function(r) data.frame(Arm = r$arm[1], N = nrow(r),
      `Median PFS (mo)` = cs_km_median(r), `PFS at 20 mo` = cs_km_at(r, 20), `PFS at 24 mo` = cs_km_at(r, 24),
      `ORR (%)` = 100 * mean(r$orr), check.names = FALSE)))
  }, digits = 2)

  output$p_chd <- renderPlot({
    o <- cs_sim(input$reg, max(days(), 5 * 365), pars(), delta = 7)
    n <- cs_sim("NONE", max(days(), 5 * 365), pars(), delta = 7)
    d <- rbind(data.frame(t = o$time / 365.25, v = o$FIB, k = "Valve fibrosis index", arm = "Selected"),
               data.frame(t = n$time / 365.25, v = n$FIB, k = "Valve fibrosis index", arm = "Untreated"),
               data.frame(t = o$time / 365.25, v = o$NTBNP, k = "NT-proBNP (pg/mL)", arm = "Selected"),
               data.frame(t = n$time / 365.25, v = n$NTBNP, k = "NT-proBNP (pg/mL)", arm = "Untreated"))
    hl <- data.frame(k = c("Valve fibrosis index", "NT-proBNP (pg/mL)"), y = c(0.30, 260))
    ggplot(d, aes(t, v, colour = arm)) + geom_line(linewidth = 1) + facet_wrap(~k, scales = "free_y") +
      geom_hline(data = hl, aes(yintercept = y), linetype = 2) + labs(x = "Year", y = NULL, colour = NULL,
      title = "5-year horizon; dashed = CHD threshold / NT-proBNP 260 pg/mL") + th
  })
  output$chd_tab <- renderTable({
    o <- cs_sim(input$reg, 5 * 365, pars(), delta = 7)
    yr <- o$time[which(o$FIB > 0.30)[1]] / 365.25
    data.frame(Quantity = c("Fibrosis index at 5 y", "NT-proBNP at 5 y (pg/mL)", "Years to CHD threshold"),
               Value = c(tail(o$FIB, 1), tail(o$NTBNP, 1), ifelse(is.na(yr), NA, yr)))
  }, digits = 2)

  cmp <- reactive({
    keys <- c("NONE", "OCT30", "LAN120", "PAS60", "OCT30_TEL250", "OCT30_EVE10", "CAB60", "OCT30_PRRT", "OCT30_IFN", "HAE_OCT")
    do.call(rbind, lapply(keys, function(k) { o <- cs_sim(k, days(), pars(), delta = 7); o$key <- k; o }))
  })
  output$p_cmp <- renderPlot({
    o <- cmp(); d <- rbind(data.frame(t = o$time, v = o$VRAD, k = "Imaged tumour (g)", key = o$key),
                           data.frame(t = o$time, v = o$HIAA, k = "u5-HIAA (mg/24 h)", key = o$key),
                           data.frame(t = o$time, v = o$BM, k = "BM/day", key = o$key),
                           data.frame(t = o$time, v = o$FLUSH, k = "Flushing/day", key = o$key))
    ggplot(d, aes(t / 30.4375, v, colour = key)) + geom_line() + facet_wrap(~k, scales = "free_y") +
      labs(x = "Month", y = NULL, colour = NULL) + th
  })
  output$cmp_tab <- renderTable({
    o <- cmp()
    do.call(rbind, lapply(split(o, o$key), function(d) data.frame(Regimen = d$key[1],
      `Tumour change (%)` = 100 * (tail(d$VRAD, 1) / d$VRAD[1] - 1), `u5-HIAA end` = tail(d$HIAA, 1),
      `BM/day end` = tail(d$BM, 1), `Flushing/day end` = tail(d$FLUSH, 1), check.names = FALSE)))
  }, digits = 2)

  output$p_bio <- renderPlot({
    o <- sim(); d <- rbind(data.frame(t = o$time, v = o$HIAA_UMOL, k = "u5-HIAA (umol/24 h)"),
                           data.frame(t = o$time, v = o$WB, k = "Whole-blood 5-HT (ng/mL)"),
                           data.frame(t = o$time, v = o$CGA, k = "Chromogranin A (ng/mL)"),
                           data.frame(t = o$time, v = o$NTBNP, k = "NT-proBNP (pg/mL)"))
    ggplot(d, aes(t, v)) + geom_line(colour = "#54A24B", linewidth = 1) + facet_wrap(~k, scales = "free_y") + labs(x = "Day", y = NULL) + th
  })
  output$bio_tab <- renderTable({
    o <- sim(); e <- nrow(o)
    data.frame(Marker = c("u5-HIAA (mg/24 h)", "u5-HIAA (umol/24 h)", "Whole-blood 5-HT (ng/mL)", "Chromogranin A (ng/mL)", "NT-proBNP (pg/mL)"),
               Baseline = c(o$HIAA[1], o$HIAA_UMOL[1], o$WB[1], o$CGA[1], o$NTBNP[1]),
               End = c(o$HIAA[e], o$HIAA_UMOL[e], o$WB[e], o$CGA[e], o$NTBNP[e]),
               `Reference` = c("< 10", "< 50", "50-200", "< 100", "< 260 (CHD screen)"), check.names = FALSE)
  }, digits = 1)

  crisis <- reactive({
    p <- pars()
    a <- cs_sim("CRISIS_NOCOVER", 32, p, delta = 0.01); a$arm <- "No octreotide cover"
    b <- cs_sim("CRISIS_OCTIV", 32, p, delta = 0.01); b$arm <- "Octreotide LAR + 500 ug i.v."
    rbind(a, b)
  })
  output$p_crisis <- renderPlot({
    o <- crisis(); o <- o[o$time >= 29.5, ]
    d <- rbind(data.frame(t = (o$time - 30) * 24, v = o$REL, k = "Tumour 5-HT release (mg/d)", arm = o$arm),
               data.frame(t = (o$time - 30) * 24, v = o$TK, k = "Tachykinin secretion (x normal)", arm = o$arm))
    ggplot(d, aes(t, v, colour = arm)) + geom_line(linewidth = 1) + facet_wrap(~k, scales = "free_y") +
      labs(x = "Hours from induction", y = NULL, colour = NULL,
           title = "Mechanistic illustration only: the clinical benefit of prophylactic octreotide is unproven") + th
  })
  output$crisis_tab <- renderTable({
    o <- crisis(); do.call(rbind, lapply(split(o, o$arm), function(d) data.frame(Arm = d$arm[1],
      `Peak release (mg/d)` = max(d$REL[d$time >= 30]), `Pre-procedure release (mg/d)` = d$REL[which.min(abs(d$time - 29.9))],
      `Peak tachykinin (x normal)` = max(d$TK[d$time >= 30]), check.names = FALSE)))
  }, digits = 1)

  output$fit_tab <- renderTable(if (is.null(fit_tab)) data.frame(note = "carcsyn_fit.csv not found") else fit_tab, digits = 5)
  output$cal_tab <- renderTable(if (is.null(cal_tab)) data.frame(note = "carcsyn_calibration.csv not found") else cal_tab, digits = 2)
}

shinyApp(ui, server)
