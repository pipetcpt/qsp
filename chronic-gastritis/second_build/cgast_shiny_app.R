## Chronic gastritis (H. pylori) QSP -- Shiny dashboard (v2)
## 만성 위염 QSP 대시보드: sources cgast_mrgsolve_model.R (single source of truth)
## shiny::runApp("cgast_shiny_app.R")  or  Rscript -e 'shiny::runApp("cgast_shiny_app.R")'
suppressPackageStartupMessages({ library(shiny); library(ggplot2) })
app_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) getwd())
if (!file.exists(file.path(app_dir, "cgast_mrgsolve_model.R"))) app_dir <- getwd()
source(file.path(app_dir, "cgast_mrgsolve_model.R"), local = TRUE)
mod <- cgast_model()
anchors <- tryCatch(read.csv(file.path(app_dir, "cgast_validation_anchors.csv")), error = function(e) NULL)

regimens <- c(
  "None (natural history)" = "none",
  "PPI monotherapy (omeprazole 20 mg bid)" = "ppi",
  "Standard triple: PPI + amoxicillin 1 g + clarithromycin 500 mg bid" = "triple",
  "Bismuth quadruple: PPI + bismuth + metronidazole + tetracycline qid" = "bquad",
  "Concomitant: PPI + amoxicillin + clarithromycin + metronidazole bid" = "conc",
  "Vonoprazan triple: VPZ 20 mg + amoxicillin + clarithromycin bid" = "vtriple",
  "Vonoprazan dual: VPZ 20 mg bid + amoxicillin 1 g tid" = "vdual",
  "High-dose PPI dual: PPI qid + amoxicillin 750 mg qid" = "hddual")

make_reg <- function(code, ppi, days) {
  dose <- c(omeprazole = 20, lansoprazole = 30, esomeprazole = 20)[[ppi]]
  switch(code,
    none = NULL,
    ppi = regimen(ppi = ppi, ppi_dose = dose, days = days),
    triple = regimen(ppi = ppi, ppi_dose = dose, amx = c(1000, 2), clr = c(500, 2), days = days),
    bquad = regimen(ppi = ppi, ppi_dose = dose, bis = c(420, 4), mtz = c(375, 4), tet = c(375, 4), days = days),
    conc = regimen(ppi = ppi, ppi_dose = dose, amx = c(1000, 2), clr = c(500, 2), mtz = c(500, 2), days = days),
    vtriple = regimen(vpz = c(20, 2), amx = c(1000, 2), clr = c(500, 2), days = days),
    vdual = regimen(vpz = c(20, 2), amx = c(1000, 3), days = days),
    hddual = regimen(ppi = ppi, ppi_dose = dose, ppi_freq = 4, amx = c(750, 4), days = days))
}

ui <- fluidPage(
  titlePanel("Chronic gastritis (H. pylori) QSP model v2 · 만성 위염 QSP"),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Patient · 환자"),
      sliderInput("age", "Age (y)", 20, 80, 50),
      checkboxInput("inf", "H. pylori infected", TRUE),
      selectInput("geno", "CYP2C19 genotype", c("EM (rapid)" = "EM", "IM" = "IM", "PM (poor)" = "PM")),
      checkboxInput("caga", "cagA-positive strain", TRUE),
      checkboxInput("il1", "IL-1B high producer (IL1B-511T)", FALSE),
      checkboxInput("clrr", "Clarithromycin-resistant strain", FALSE),
      checkboxInput("mtzr", "Metronidazole-resistant strain", FALSE),
      sliderInput("atr0", "Atrophy at start (fraction; OLGA = 3x)", 0, 0.8, 0.1, 0.05),
      sliderInput("im0", "Intestinal metaplasia at start (fraction)", 0, 0.5, 0, 0.05),
      sliderInput("sus", "Antibiotic susceptibility / adherence (x)", 0.2, 3, 1, 0.1),
      h4("Treatment · 치료"),
      selectInput("reg", "Regimen", regimens, selected = "triple"),
      selectInput("ppi", "PPI", c("omeprazole", "lansoprazole", "esomeprazole")),
      sliderInput("days", "Duration (days)", 7, 14, 14, 1),
      sliderInput("years", "Follow-up (years)", 1, 20, 10, 1)),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("Patient profile", br(), verbatimTextOutput("summary_txt"), plotOutput("p_profile", height = 330)),
        tabPanel("PK", br(), plotOutput("p_pk", height = 420), plotOutput("p_pump", height = 280)),
        tabPanel("PD: bacteria, pH, mucosa", br(), plotOutput("p_hp", height = 300), plotOutput("p_ph", height = 280),
                 plotOutput("p_infl", height = 300)),
        tabPanel("Clinical endpoints", br(), verbatimTextOutput("endpoint_txt"), plotOutput("p_correa", height = 330),
                 plotOutput("p_cancer", height = 280)),
        tabPanel("Scenario comparison", br(),
                 p("Virtual trial: 300 patients per regimen (West: CYP2C19 EM/IM/PM 70/27/3 %; East Asia 35/47/18 %)."),
                 fluidRow(column(4, selectInput("region", "Population", c("West" = "west", "East Asia" = "japan"))),
                          column(4, sliderInput("pclr", "CLR resistance prevalence", 0, 0.6, 0.18, 0.01)),
                          column(4, sliderInput("pmtz", "MTZ resistance prevalence", 0, 0.8, 0.35, 0.01))),
                 actionButton("run_scen", "Run virtual trials"), br(), br(),
                 plotOutput("p_scen", height = 360), tableOutput("t_scen")),
        tabPanel("Biomarkers", br(), plotOutput("p_pg", height = 300), plotOutput("p_gas", height = 280),
                 verbatimTextOutput("bio_txt")),
        tabPanel("Validation", br(), p("Held-out anchors from cgast_validate.R (fitted anchors marked 'fitted')."),
                 tableOutput("t_valid"))))))

server <- function(input, output, session) {
  pat <- reactive({
    data.frame(ID = 1, INF = as.numeric(input$inf), CYPM = cyp_mult(input$ppi, input$geno),
               CLRR = as.numeric(input$clrr), MTZR = as.numeric(input$mtzr), CAGA = as.numeric(input$caga),
               IL1G = if (input$il1) 2 else 1, SUS = input$sus, AGE0 = input$age,
               ATR0 = input$atr0, IM0 = min(input$im0, input$atr0))
  })
  reg <- reactive(make_reg(input$reg, input$ppi, input$days))
  sim_short <- reactive({                      # treatment window + 8 weeks, fine grid
    end <- (input$days + 56) * 24
    r <- reg()
    if (is.null(r)) mrgsim_i(mod, pat(), end = end, delta = 1, output = "df")
    else mrgsim_ei(mod, r, pat(), end = end, delta = 0.5, output = "df")
  })
  sim_long <- reactive({                       # long-term follow-up
    end <- input$years * 8766
    tg <- sort(unique(c(seq(0, 90 * 24, 24), seq(0, end, 8766 / 12))))
    r <- reg()
    if (is.null(r)) mrgsim_i(mod, pat(), tgrid = tg, end = -1, output = "df")
    else mrgsim_ei(mod, r, pat(), tgrid = tg, end = -1, output = "df")
  })
  ctrl_long <- reactive({                      # same patient, untreated
    end <- input$years * 8766
    mrgsim_i(mod, pat(), end = end, delta = 8766 / 12, output = "df")
  })
  erad <- reactive({ s <- sim_short(); tail(s$ERAD, 1) })

  output$summary_txt <- renderText({
    b <- sim_short()[1, ]
    paste0("Baseline (t = 0)\n",
           sprintf("  H. pylori: %s; log10 load %.1f per stomach\n", if (input$inf) "infected" else "negative", max(b$HPL, 0)),
           sprintf("  IL-8 %.1f-fold, neutrophil activity %.2f, mononuclear index %.2f\n", b$IL8, b$ACT, b$MNC),
           sprintf("  gastrin %.0f pg/mL, acid output %.1f mmol/h, mean intragastric pH %.2f\n", b$GAS, b$ACID, b$PHM),
           sprintf("  PG I %.0f, PG II %.1f ng/mL, PG I/II %.2f; OLGA-like score %.2f\n", b$PGI, b$PGII, b$PGR, b$OLGA))
  })
  output$p_profile <- renderPlot({
    b <- sim_short()[1, ]
    d <- data.frame(marker = c("IL-8 (fold)", "IL-1b (fold)", "Gastrin / 60", "Acid / 5.5", "PG II / 8", "Activity x 10"),
                    value = c(b$IL8, b$IL1B, b$GAS / 60, b$ACID / 5.5, b$PGII / 8, 10 * b$ACT))
    ggplot(d, aes(marker, value)) + geom_col(fill = "#3a6ea5") + geom_hline(yintercept = 1, linetype = 2) +
      labs(x = NULL, y = "Relative to H. pylori-negative reference", title = "Baseline phenotype") + theme_bw(13)
  })
  output$p_pk <- renderPlot({
    s <- sim_short(); s <- s[s$time <= min(72, input$days * 24), ]
    validate(need(!is.null(reg()), "No drug selected."))
    cols <- c(CPPI = "PPI (mg/L, omeprazole-eq)", CVPZ = "Vonoprazan (ng/mL)", CAMX = "Amoxicillin (mg/L)",
              CCLR = "Clarithromycin (mg/L)", CMTZ = "Metronidazole (mg/L)", CTET = "Tetracycline (mg/L)")
    keep <- names(cols)[sapply(names(cols), function(k) max(s[[k]]) > 1e-6)]
    d <- do.call(rbind, lapply(keep, function(k) data.frame(t = s$time, c = s[[k]], drug = cols[[k]])))
    ggplot(d, aes(t, c)) + geom_line(colour = "#b03a2e") + facet_wrap(~drug, scales = "free_y") +
      labs(x = "Time (h)", y = "Plasma concentration", title = "Pharmacokinetics, first 72 h") + theme_bw(13)
  })
  output$p_pump <- renderPlot({
    s <- sim_short()
    ggplot(s, aes(time / 24, PUMP)) + geom_line(colour = "#1e8449") + ylim(0, 1) +
      labs(x = "Day", y = "Active H+/K+-ATPase fraction", title = "Proton pump pool (irreversible PPI inhibition, 36 h turnover)") + theme_bw(13)
  })
  output$p_hp <- renderPlot({
    s <- sim_short()
    ggplot(s, aes(time / 24, pmax(HPL, -2))) + geom_line(linewidth = 1, colour = "#7d3c98") +
      geom_hline(yintercept = 0, linetype = 2, colour = "red") +
      annotate("text", x = 2, y = 0.4, label = "extinction (eradication)", colour = "red", hjust = 0) +
      labs(x = "Day", y = "log10 H. pylori per stomach",
           title = sprintf("Bacterial load -- %s", if (erad() == 1) "ERADICATED" else "not eradicated")) + theme_bw(13)
  })
  output$p_ph <- renderPlot({
    s <- sim_short(); s <- s[s$time <= (input$days + 7) * 24, ]
    ggplot(s, aes(time / 24, PHM)) + geom_line(colour = "#2471a3") + geom_hline(yintercept = c(4, 5.27), linetype = 2) +
      labs(x = "Day", y = "Mean intragastric pH", title = "Intragastric pH (dashed: pH 4 and half-maximal replication pH)") + theme_bw(13)
  })
  output$p_infl <- renderPlot({
    s <- sim_short()
    d <- rbind(data.frame(t = s$time / 24, v = s$IL8 / max(s$IL8[1], 1), m = "IL-8 (rel. to t0)"),
               data.frame(t = s$time / 24, v = s$ACT / max(s$ACT[1], 1e-9), m = "Neutrophil activity (rel.)"),
               data.frame(t = s$time / 24, v = s$MNC / s$MNC[1], m = "Mononuclear index (rel.)"),
               data.frame(t = s$time / 24, v = s$TH1 / max(s$TH1[1], 1e-9), m = "Th1 (rel.)"))
    ggplot(d, aes(t, v, colour = m)) + geom_line(linewidth = 1) +
      labs(x = "Day", y = "Relative to baseline", colour = NULL, title = "Mucosal inflammation") + theme_bw(13)
  })
  output$endpoint_txt <- renderText({
    l <- sim_long(); cl <- ctrl_long(); n <- nrow(l)
    paste0(sprintf("Eradication: %s\n", if (!input$inf) "n/a (uninfected)" else if (erad() == 1) "YES" else "no"),
           sprintf("At %d y: atrophy %.2f -> %.2f (OLGA %.1f), IM %.2f -> %.2f\n", input$years, max(0, l$ATR[1]), max(0, l$ATR[n]), max(0, l$OLGA[n]), max(0, l$IM[1]), max(0, l$IM[n])),
           sprintf("Cumulative gastric cancer risk at %d y: %.2f %% (untreated %.2f %%, RR %s)\n", input$years,
                   100 * l$PGC[n], 100 * tail(cl$PGC, 1),
                   if (tail(cl$PGC, 1) < 1e-9) "n/a" else sprintf("%.2f", l$PGC[n] / tail(cl$PGC, 1))))
  })
  output$p_correa <- renderPlot({
    l <- sim_long(); cl <- ctrl_long()
    d <- rbind(data.frame(y = l$time / 8766, v = l$ATR, m = "Atrophy", arm = "Selected regimen"),
               data.frame(y = l$time / 8766, v = l$IM, m = "Intestinal metaplasia", arm = "Selected regimen"),
               data.frame(y = cl$time / 8766, v = cl$ATR, m = "Atrophy", arm = "Untreated"),
               data.frame(y = cl$time / 8766, v = cl$IM, m = "Intestinal metaplasia", arm = "Untreated"))
    ggplot(d, aes(y, v, colour = m, linetype = arm)) + geom_line(linewidth = 1) +
      labs(x = "Years", y = "Fraction of mucosa", colour = NULL, linetype = NULL, title = "Correa cascade") + theme_bw(13)
  })
  output$p_cancer <- renderPlot({
    l <- sim_long(); cl <- ctrl_long()
    d <- rbind(data.frame(y = l$time / 8766, v = 100 * l$PGC, arm = "Selected regimen"),
               data.frame(y = cl$time / 8766, v = 100 * cl$PGC, arm = "Untreated"))
    ggplot(d, aes(y, v, colour = arm)) + geom_line(linewidth = 1) +
      labs(x = "Years", y = "Cumulative gastric cancer risk (%)", colour = NULL) + theme_bw(13)
  })
  scen <- eventReactive(input$run_scen, {
    pop <- cgast_vpop(300, input$region, p_clr = input$pclr, p_mtz = input$pmtz, ppi = input$ppi, seed = 5)
    res <- lapply(setdiff(regimens, "none"), function(code) {
      r <- make_reg(code, input$ppi, input$days)
      d <- cgast_erad(mod, pop, r, days = input$days, ploss = 0, detail = TRUE)
      data.frame(regimen = names(regimens)[regimens == code], overall = 100 * mean(d$ERAD),
                 CLR_S = 100 * mean(d$ERAD[d$CLRR == 0]),
                 CLR_R = if (any(d$CLRR == 1)) 100 * mean(d$ERAD[d$CLRR == 1]) else NA)
    })
    do.call(rbind, res)
  })
  output$p_scen <- renderPlot({
    s <- scen()
    s$regimen <- factor(s$regimen, levels = rev(s$regimen))
    ggplot(s, aes(regimen, overall)) + geom_col(fill = "#3a6ea5") + coord_flip() + ylim(0, 100) +
      geom_hline(yintercept = 90, linetype = 2) + labs(x = NULL, y = "Eradication, per protocol (%)",
      title = sprintf("Virtual trials, %d-day regimens", input$days)) + theme_bw(12)
  })
  output$t_scen <- renderTable(scen(), digits = 1)
  output$p_pg <- renderPlot({
    l <- sim_long(); l <- l[l$time <= min(2, input$years) * 8766, ]
    d <- rbind(data.frame(m = l$time / 24, v = l$PGI, k = "PG I (ng/mL)"), data.frame(m = l$time / 24, v = l$PGII, k = "PG II (ng/mL)"),
               data.frame(m = l$time / 24, v = l$PGR, k = "PG I/II ratio"))
    ggplot(d, aes(m, v)) + geom_line(colour = "#ca6f1e", linewidth = 1) + facet_wrap(~k, scales = "free_y") +
      labs(x = "Day", y = NULL, title = "Serum pepsinogens") + theme_bw(13)
  })
  output$p_gas <- renderPlot({
    l <- sim_long(); l <- l[l$time <= min(2, input$years) * 8766, ]
    ggplot(l, aes(time / 24, GAS)) + geom_line(colour = "#117a65", linewidth = 1) + geom_hline(yintercept = 60, linetype = 2) +
      labs(x = "Day", y = "Gastrin (pg/mL)", title = "Serum gastrin (dashed: H. pylori-negative set-point)") + theme_bw(13)
  })
  output$bio_txt <- renderText({
    s <- sim_short(); l <- sim_long()
    i30 <- which.min(abs(s$time - (input$days + 30) * 24))
    sprintf("PG I/II at baseline %.2f, 1 month after therapy %.2f (change %+.0f %%; Furuta 1997 success cut-off +25 %% for a baseline ratio of 3-5).",
            s$PGR[1], s$PGR[i30], 100 * (s$PGR[i30] / s$PGR[1] - 1))
  })
  output$t_valid <- renderTable({
    validate(need(!is.null(anchors), "Run cgast_validate.R to create cgast_validation_anchors.csv."))
    anchors
  }, digits = 2)
}

shinyApp(ui, server)
