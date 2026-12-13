## =============================================================================
## Carcinoid Syndrome QSP v2 — Shiny dashboard
## 카르시노이드 증후군 QSP v2 — Shiny 대시보드
##
## Run from carcinoid-syndrome/:  Rscript -e 'shiny::runApp("carcsyn_shiny_app.R")'
## Sources carcsyn_mrgsolve_model.R (the same model the validation uses).
##
## Tabs: 1 Patient profile · 2 PK & SSTR occupancy · 3 Serotonin pathway ·
##       4 Symptoms · 5 Tumour & RECIST · 6 Carcinoid heart disease ·
##       7 Scenario comparison · 8 Biomarkers · 9 Carcinoid crisis ·
##       10 Calibration (virtual trials)
## =============================================================================
suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})
source("carcsyn_mrgsolve_model.R")

regimens <- c(
  "Untreated", "Octreotide s.c. 150 ug tid", "Octreotide LAR 30 mg q4w", "Octreotide LAR 60 mg q4w",
  "Lanreotide autogel 120 mg q4w", "Pasireotide LAR 60 mg q4w",
  "Octreotide LAR + telotristat 250 mg tid", "Octreotide LAR + telotristat 500 mg tid",
  "Octreotide LAR + everolimus 10 mg", "Octreotide LAR + cabozantinib 60 mg",
  "Octreotide LAR + 177Lu-DOTATATE 7.4 GBq x4", "Hepatic embolisation (day 14) + octreotide LAR",
  "Lanreotide + telotristat + 177Lu-DOTATATE")

regimen_ev <- function(r, days) {
  switch(r,
    "Untreated" = ev_none(),
    "Octreotide s.c. 150 ug tid" = oct_sc_ev(days),
    "Octreotide LAR 30 mg q4w" = oct_lar_ev(days),
    "Octreotide LAR 60 mg q4w" = oct_lar_ev(days, mg = 60),
    "Lanreotide autogel 120 mg q4w" = lan_ev(days),
    "Pasireotide LAR 60 mg q4w" = pas_ev(days),
    "Octreotide LAR + telotristat 250 mg tid" = oct_lar_ev(days) + tel_ev(days),
    "Octreotide LAR + telotristat 500 mg tid" = oct_lar_ev(days) + tel_ev(days, mg = 500),
    "Octreotide LAR + everolimus 10 mg" = oct_lar_ev(days) + eve_ev(days),
    "Octreotide LAR + cabozantinib 60 mg" = oct_lar_ev(days) + cab_ev(days),
    "Octreotide LAR + 177Lu-DOTATATE 7.4 GBq x4" = oct_lar_ev(days) + prrt_ev(),
    "Hepatic embolisation (day 14) + octreotide LAR" = oct_lar_ev(days) + hae_ev(24*14),
    "Lanreotide + telotristat + 177Lu-DOTATATE" = lan_ev(days) + tel_ev(days) + prrt_ev())
}

calib_file <- "carcsyn_calibration.csv"

ui <- fluidPage(
  titlePanel("Carcinoid syndrome QSP model v2 · 카르시노이드 증후군"),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Patient"),
      sliderInput("tum0", "Viable tumour mass (g)", 10, 2000, 300, step = 10),
      sliderInput("ks", "Secretory activity (x typical)", 0.1, 5, 1, step = 0.1),
      sliderInput("tvdt", "Tumour volume doubling time (months)", 3, 120, 24),
      sliderInput("fhep", "Share of secretion bypassing the liver", 0.05, 1, 0.9, step = 0.05),
      sliderInput("valve0", "Valve fibrosis score at start (0-1)", 0, 0.8, 0, step = 0.05),
      sliderInput("rf", "Renal function (x normal)", 0.2, 1.5, 1, step = 0.05),
      h4("Treatment"),
      selectInput("reg", "Regimen", regimens, selected = "Octreotide LAR + telotristat 250 mg tid"),
      sliderInput("months", "Horizon (months)", 3, 48, 12),
      checkboxInput("plac", "Enrolled in a blinded trial (placebo response)", FALSE)
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("1 Patient", br(), verbatimTextOutput("profile"), plotOutput("p_base", height = 300)),
        tabPanel("2 PK & SSTR", plotOutput("p_pk", height = 420), tableOutput("t_pk")),
        tabPanel("3 Serotonin pathway", plotOutput("p_ser", height = 520)),
        tabPanel("4 Symptoms", plotOutput("p_sym", height = 420), tableOutput("t_sym")),
        tabPanel("5 Tumour", plotOutput("p_tum", height = 420), tableOutput("t_tum")),
        tabPanel("6 Heart", plotOutput("p_chd", height = 420), tableOutput("t_chd")),
        tabPanel("7 Scenario comparison",
                 checkboxGroupInput("cmp", NULL, regimens, inline = TRUE,
                                    selected = regimens[c(1, 3, 7, 11)]),
                 plotOutput("p_cmp", height = 520), tableOutput("t_cmp")),
        tabPanel("8 Biomarkers", plotOutput("p_bio", height = 520), tableOutput("t_bio")),
        tabPanel("9 Crisis",
                 p("Surgical/anaesthetic trigger at 48 h raises tumour exocytosis 20-fold for ~1 h.",
                   "Compare no prophylaxis with octreotide 500 ug i.v. 1 h before."),
                 plotOutput("p_cri", height = 380), tableOutput("t_cri")),
        tabPanel("10 Calibration", br(),
                 p("Virtual-trial results from carcsyn_validation.R (fitted targets and held-out checks)."),
                 tableOutput("t_calib"))
      )
    )
  )
)

server <- function(input, output, session) {
  pars <- reactive({
    list(TUM0 = input$tum0, KS = 0.0727*input$ks, G = log(2)/(input$tvdt*730.5),
         FHEP = input$fhep, VALVE0 = input$valve0, RF = input$rf, PLAC = as.numeric(input$plac))
  })
  days <- reactive(input$months*30.5)
  sim <- reactive({
    run_scenario(regimen_ev(input$reg, days()), days(), delta = 6, params = pars())
  })
  base <- reactive(run_scenario(ev_none(), 1, delta = 1, params = pars())[1, ])

  output$profile <- renderPrint({
    b <- base()
    cat(sprintf("Viable tumour %.0f g, doubling time %d months\n", input$tum0, input$tvdt))
    cat(sprintf("Urinary 5-HIAA      %7.1f mg/24 h  (normal 2-9)\n", b$U5HIAA))
    cat(sprintf("Plasma free 5-HT    %7.1f nmol/L\n", b$P5HT))
    cat(sprintf("Whole-blood 5-HT    %7.0f ng/mL    (normal ~100-280)\n", b$WB5HT))
    cat(sprintf("Plasma 5-HIAA       %7.0f nmol/L   (ULN ~120)\n", b$P5HIAA))
    cat(sprintf("Chromogranin A      %7.0f ng/mL\n", b$CGA))
    cat(sprintf("Neurokinin A        %7.0f pg/mL    (>50 abnormal)\n", b$NKA))
    cat(sprintf("Tryptophan          %7.1f umol/L   (normal ~55)\n", b$TRP))
    cat(sprintf("Bowel movements     %7.1f /day;  flushes %4.1f /day\n", b$BM, b$FLUSH))
    cat(sprintf("NT-proBNP           %7.0f pg/mL    (CHD cut-off 260)\n", b$NTPRO))
    cat("Regimen:", input$reg, "\n")
  })
  output$p_base <- renderPlot({
    b <- base()
    d <- data.frame(marker = c("u5-HIAA / ULN 9", "WB 5-HT / 280", "CgA / 100", "NKA / 50", "NT-proBNP / 260"),
                    x = c(b$U5HIAA/9, b$WB5HT/280, b$CGA/100, b$NKA/50, b$NTPRO/260))
    ggplot(d, aes(marker, x)) + geom_col(fill = "#4C78A8") + geom_hline(yintercept = 1, lty = 2) +
      coord_flip() + labs(x = NULL, y = "multiple of upper reference limit") + theme_minimal(13)
  })

  output$p_pk <- renderPlot({
    s <- sim() %>% select(time, C_OCT, C_LAN, C_PAS, C_TEL, C_EVE, C_CAB, SSTR, TPHI) %>%
      pivot_longer(-time) %>% group_by(name) %>% filter(max(value) > 0)
    if (nrow(s) == 0) return(ggplot() + annotate("text", x = 0, y = 0, label = "No drug in this regimen", size = 6) + theme_void())
    ggplot(s, aes(time/24, value)) + geom_line(colour = "#4C78A8") +
      facet_wrap(~name, scales = "free_y") + labs(x = "day", y = "ng/mL (C_*) or fraction") + theme_minimal(13)
  })
  output$t_pk <- renderTable({
    s <- sim(); w <- s[s$time >= max(s$time) - 672, ]
    v <- c("C_OCT", "C_LAN", "C_PAS", "C_TEL", "C_EVE", "C_CAB")
    d <- data.frame(drug = v, Cmax = sapply(v, function(x) max(w[[x]])), Cmin = sapply(v, function(x) min(w[[x]])))
    d <- d[d$Cmax > 0, ]
    rbind(d, data.frame(drug = "mean SSTR signal (last 4 wk)", Cmax = mean(w$SSTR), Cmin = min(w$SSTR)))
  }, digits = 3)

  output$p_ser <- renderPlot({
    s <- sim() %>% select(time, `tumour 5-HT store (umol)` = SER_T, `plasma free 5-HT (nmol/L)` = P5HT,
                          `whole-blood 5-HT (ng/mL)` = WB5HT, `urinary 5-HIAA (mg/24 h)` = U5HIAA,
                          `plasma 5-HIAA (nmol/L)` = P5HIAA, `tryptophan (umol/L)` = TRP) %>% pivot_longer(-time)
    ggplot(s, aes(time/24, value)) + geom_line(colour = "#E45756") + facet_wrap(~name, scales = "free_y", ncol = 2) +
      labs(x = "day", y = NULL) + theme_minimal(13)
  })

  output$p_sym <- renderPlot({
    s <- sim() %>% select(time, `bowel movements/day (reported)` = BMOBS, `flushes/day` = FLUSH,
                          `neurokinin A (pg/mL)` = NKA, `plasma free 5-HT (nmol/L)` = P5HT) %>% pivot_longer(-time)
    ggplot(s, aes(time/24, value)) + geom_line(colour = "#54A24B") + facet_wrap(~name, scales = "free_y") +
      labs(x = "day", y = NULL) + theme_minimal(13)
  })
  output$t_sym <- renderTable({
    s <- sim(); i12 <- which.min(abs(s$time - 12*168))
    data.frame(time = c("baseline", "week 12", "end"), BM = s$BMOBS[c(1, i12, nrow(s))],
               flushes = s$FLUSH[c(1, i12, nrow(s))], u5HIAA = s$U5HIAA[c(1, i12, nrow(s))])
  }, digits = 2)

  output$p_tum <- renderPlot({
    s <- sim() %>% select(time, `viable (g)` = TUM_V, `damaged (g)` = TUM_D, `relative sum of diameters` = SLDREL,
                          `chromogranin A (ng/mL)` = CGA) %>% pivot_longer(-time)
    ggplot(s, aes(time/24, value)) + geom_line(colour = "#72B7B2") + facet_wrap(~name, scales = "free_y") +
      geom_hline(data = data.frame(name = "relative sum of diameters", y = c(0.7, 1.2)), aes(yintercept = y), lty = 2) +
      labs(x = "day", y = NULL) + theme_minimal(13)
  })
  output$t_tum <- renderTable({
    s <- sim()
    data.frame(nadir_SLD = min(s$SLDREL), end_SLD = tail(s$SLDREL, 1),
               RECIST = ifelse(min(s$SLDREL) <= 0.7, "partial response at nadir",
                        ifelse(tail(s$SLDREL, 1) >= 1.2*min(s$SLDREL), "progression", "stable")))
  }, digits = 3)

  output$p_chd <- renderPlot({
    s <- sim() %>% select(time, `5-HT2B valve cell activation` = VIC, `valve fibrosis score` = VALVE,
                          `NT-proBNP (pg/mL)` = NTPRO, `TR grade (0-3)` = TRGRADE) %>% pivot_longer(-time)
    ggplot(s, aes(time/24, value)) + geom_line(colour = "#B279A2") + facet_wrap(~name, scales = "free_y") +
      labs(x = "day", y = NULL) + theme_minimal(13)
  })
  output$t_chd <- renderTable({
    s <- sim()
    data.frame(valve_start = s$VALVE[1], valve_end = tail(s$VALVE, 1), NTproBNP_end = tail(s$NTPRO, 1),
               above_260 = tail(s$NTPRO, 1) >= 260)
  }, digits = 3)

  cmp <- reactive({
    validate(need(length(input$cmp) > 0, "Pick at least one regimen"))
    bind_rows(lapply(input$cmp, function(r) run_scenario(regimen_ev(r, days()), days(), 24, pars()) %>% mutate(regimen = r)))
  })
  output$p_cmp <- renderPlot({
    s <- cmp() %>% select(time, regimen, `u5-HIAA (mg/24 h)` = U5HIAA, `BM/day` = BMOBS, `flushes/day` = FLUSH,
                          `relative SLD` = SLDREL) %>% pivot_longer(-c(time, regimen))
    ggplot(s, aes(time/24, value, colour = regimen)) + geom_line() + facet_wrap(~name, scales = "free_y") +
      labs(x = "day", y = NULL, colour = NULL) + theme_minimal(12) + theme(legend.position = "bottom", legend.direction = "vertical")
  })
  output$t_cmp <- renderTable({
    cmp() %>% group_by(regimen) %>% summarise(u5HIAA_end = last(U5HIAA), BM_end = last(BMOBS),
      flush_end = last(FLUSH), SLD_end = last(SLDREL), valve_end = last(VALVE), .groups = "drop")
  }, digits = 2)

  output$p_bio <- renderPlot({
    s <- sim() %>% select(time, `u5-HIAA (mg/24 h)` = U5HIAA, `plasma 5-HIAA (nmol/L)` = P5HIAA,
                          `whole-blood 5-HT (ng/mL)` = WB5HT, `CgA (ng/mL)` = CGA, `NKA (pg/mL)` = NKA,
                          `NT-proBNP (pg/mL)` = NTPRO) %>% pivot_longer(-time)
    ggplot(s, aes(time/24, value)) + geom_line(colour = "#F58518") + facet_wrap(~name, scales = "free_y", ncol = 3) +
      labs(x = "day", y = NULL) + theme_minimal(13)
  })
  output$t_bio <- renderTable({
    s <- sim(); v <- c("U5HIAA", "P5HIAA", "WB5HT", "P5HT", "CGA", "NKA", "TRP", "NTPRO")
    data.frame(marker = v, baseline = unlist(s[1, v]), end = unlist(s[nrow(s), v]),
               change_pct = 100*(unlist(s[nrow(s), v])/unlist(s[1, v]) - 1))
  }, digits = 1)

  cri <- reactive({
    p <- pars()
    a <- run_scenario(trigger_ev(48), 4, delta = 0.1, params = p) %>% mutate(arm = "no prophylaxis")
    b <- run_scenario(trigger_ev(48) + oct_iv_ev(47), 4, delta = 0.1, params = p) %>% mutate(arm = "octreotide 500 ug i.v.")
    bind_rows(a, b)
  })
  output$p_cri <- renderPlot({
    ggplot(cri(), aes(time, P5HT, colour = arm)) + geom_line() + labs(x = "hour", y = "plasma free 5-HT (nmol/L)", colour = NULL) +
      theme_minimal(13) + theme(legend.position = "bottom")
  })
  output$t_cri <- renderTable({
    cri() %>% group_by(arm) %>% summarise(baseline = first(P5HT), peak = max(P5HT), peak_NKA = max(NKA),
                                          fold = max(P5HT)/first(P5HT), .groups = "drop")
  }, digits = 1)

  output$t_calib <- renderTable({
    if (file.exists(calib_file)) read.csv(calib_file, check.names = FALSE)
    else data.frame(note = "Run carcsyn_validation.R to create carcsyn_calibration.csv")
  })
}

shinyApp(ui, server)
