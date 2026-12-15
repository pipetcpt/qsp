# =============================================================================
# Cold Agglutinin Disease QSP v2 — Shiny dashboard
#   Run:  Rscript -e 'shiny::runApp("cad_shiny_app.R")'   (from this directory)
# Tabs: 1 Patient profile · 2 PK · 3 Complement & clone PD · 4 Clinical endpoints ·
#       5 Scenario comparison · 6 Biomarkers · 7 Exacerbations · 8 Virtual trial ·
#       9 References
# Requires: shiny, mrgsolve, dplyr, ggplot2 (markdown optional for the reference tab)
# =============================================================================
suppressPackageStartupMessages({
  library(shiny); library(mrgsolve); library(dplyr); library(ggplot2)
})
if (!exists("cad_mod")) source("cad_mrgsolve_model.R")
theme_set(theme_minimal(base_size = 13))

REGIMENS <- c("None (natural history)" = "none",
              "Rituximab 375 mg/m2 weekly x4" = "rtx",
              "Bendamustine-rituximab x4 cycles" = "br",
              "Sutimlimab 6.5/7.5 g d0, d7, q2w" = "sut",
              "Pegcetacoplan SC daily" = "peg",
              "Sutimlimab bridge 6 mo + BR" = "sutbr")

build_ev <- function(reg, bw, horizon, sut_stop, peg_mg, cold_day, cold_size, fever_day, fever_size, tx_day, tx_units) {
  bsa <- bsa_of(bw)
  e <- switch(reg,
    none  = NULL,
    rtx   = rtx_weekly4(bsa),
    br    = br_4cycles(bsa),
    sut   = sutimlimab(bw, 0, min(sut_stop, horizon)),
    peg   = pegcetacoplan(peg_mg, 0, horizon),
    sutbr = c(sutimlimab(bw, 0, min(182, horizon)), br_4cycles(bsa)))
  add <- function(a, b) if (is.null(a)) b else c(a, b)
  if (cold_day > 0 && cold_day < horizon)  e <- add(e, cold_pulse(cold_day, cold_size))
  if (fever_day > 0 && fever_day < horizon) e <- add(e, febrile(fever_day, fever_size))
  if (tx_day > 0 && tx_day < horizon)       e <- add(e, transfuse(tx_day, tx_units))
  e
}

ui <- navbarPage(
  "Cold agglutinin disease QSP v2", id = "nav",

  tabPanel("1. Patient profile",
    sidebarLayout(
      sidebarPanel(width = 4,
        sliderInput("hb0", "Presenting Hb at steady state (g/dL)", 5.5, 12.5, 9.3, 0.1),
        sliderInput("igm0", "Monoclonal IgM (g/L)", 0.5, 20, 4, 0.5),
        sliderInput("kig", "IgM for half-maximal RBC binding (thermal amplitude, g/L)", 0.5, 8, 2.4, 0.1),
        numericInput("bw", "Body weight (kg)", 70, 40, 140),
        sliderInput("f_ag", "Complement-independent agglutination share of hemolysis", 0.05, 0.6, 0.30, 0.05),
        sliderInput("smax", "Marrow reserve (max fold erythropoiesis)", 1, 5, 3, 0.1),
        checkboxInput("avoid", "Cold-avoidance counselling", FALSE),
        sliderInput("seas", "Seasonal cold amplitude (winter at day 0)", 0, 0.5, 0, 0.05),
        selectInput("reg", "Treatment", REGIMENS, "sut"),
        sliderInput("horizon", "Horizon (days)", 90, 1825, 365, 5)
      ),
      mainPanel(
        h4("Diagnosis steady state"), tableOutput("tbl_profile"),
        h4("Hemolysis partition at diagnosis"), plotOutput("p_partition", height = 260),
        verbatimTextOutput("txt_note")
      ))),

  tabPanel("2. Drug PK",
    sidebarLayout(
      sidebarPanel(width = 3,
        sliderInput("sut_stop", "Stop sutimlimab after (days)", 28, 1825, 1825, 7),
        radioButtons("peg_mg", "Pegcetacoplan dose (mg/day)", c(270, 360), 360, inline = TRUE)),
      mainPanel(plotOutput("p_pk", height = 420), tableOutput("tbl_pk")))),

  tabPanel("3. Complement & clone PD",
    fluidRow(column(6, plotOutput("p_comp", height = 330)), column(6, plotOutput("p_cp", height = 330))),
    fluidRow(column(6, plotOutput("p_clone", height = 330)), column(6, plotOutput("p_igm", height = 330)))),

  tabPanel("4. Clinical endpoints",
    fluidRow(column(8, plotOutput("p_hb", height = 380)), column(4, tableOutput("tbl_end"))),
    fluidRow(column(8, plotOutput("p_facit", height = 280)), column(4, verbatimTextOutput("txt_resp"))))
  ,

  tabPanel("5. Scenario comparison",
    plotOutput("p_scen", height = 460), tableOutput("tbl_scen")),

  tabPanel("6. Biomarkers",
    fluidRow(column(6, plotOutput("p_bili", height = 300)), column(6, plotOutput("p_ldh", height = 300))),
    fluidRow(column(6, plotOutput("p_hp", height = 300)), column(6, plotOutput("p_retic", height = 300)))),

  tabPanel("7. Exacerbations",
    sidebarLayout(
      sidebarPanel(width = 3,
        numericInput("cold_day", "Cold pulse on day (0 = none)", 60, 0, 1825),
        sliderInput("cold_size", "Cold pulse size (x habitual exposure)", 0.5, 4, 1.5, 0.1),
        numericInput("fever_day", "Febrile illness on day (0 = none)", 0, 0, 1825),
        sliderInput("fever_size", "Acute-phase stimulus (fold C3/C4 synthesis - 1)", 0.5, 3, 1.5, 0.1),
        numericInput("tx_day", "Transfusion on day (0 = none)", 0, 0, 1825),
        sliderInput("tx_units", "RBC units", 1, 4, 2, 1)),
      mainPanel(plotOutput("p_exac", height = 460), verbatimTextOutput("txt_exac")))),

  tabPanel("8. Virtual trial",
    sidebarLayout(
      sidebarPanel(width = 3,
        selectInput("vt_reg", "Regimen", c("Rituximab" = "RTX", "Bendamustine-rituximab" = "BR",
                                           "Sutimlimab" = "SUT", "Pegcetacoplan" = "PEG")),
        sliderInput("vt_n", "Virtual patients", 50, 400, 100, 50),
        actionButton("vt_go", "Run virtual trial")),
      mainPanel(plotOutput("p_vt", height = 380), tableOutput("tbl_vt")))),

  tabPanel("9. References", uiOutput("refs"))
)

server <- function(input, output, session) {
  pars <- reactive(list(HB0 = input$hb0, IGM0 = input$igm0, KIG = input$kig, BW = input$bw,
                        F_AG = input$f_ag, SMAX = input$smax, AVOID = as.numeric(isTRUE(input$avoid)),
                        SEAS = input$seas))
  run <- function(reg, extra_ev = TRUE) {
    e <- build_ev(reg, input$bw, input$horizon, input$sut_stop, as.numeric(input$peg_mg),
                  if (extra_ev) input$cold_day else 0, input$cold_size,
                  if (extra_ev) input$fever_day else 0, input$fever_size,
                  if (extra_ev) input$tx_day else 0, input$tx_units)
    m <- param(cad_mod, pars())
    o <- if (is.null(e)) mrgsim(m, end = input$horizon, delta = 1) else mrgsim(m, events = e, end = input$horizon, delta = 1, obsonly = TRUE)
    as.data.frame(o)
  }
  sim  <- reactive(run(input$reg, extra_ev = FALSE))
  simx <- reactive(run(input$reg, extra_ev = TRUE))
  base <- reactive(sim()[1, ])

  output$tbl_profile <- renderTable({
    b <- base()
    data.frame(Marker = c("Hb (g/dL)", "Reticulocytes (10^9/L)", "Total bilirubin (umol/L)", "LDH (U/L)",
                          "Haptoglobin (g/L)", "C4 (g/L)", "CP activity (%)", "FACIT-Fatigue", "Hemolysis rate (1/d)"),
               Value = round(c(b$Hb_gdL, b$Retic_abs, b$Bili_umolL, b$LDH_UL, b$Hapto_gL, b$C4_gL,
                               b$CP_activity_pct, b$FACIT, b$KH0_d), 3))
  })
  output$p_partition <- renderPlot({
    kh <- base()$KH0_d; fag <- input$f_ag; fiv <- cad_mod@param$F_IV
    d <- data.frame(route = c("C3b -> Kupffer (extravascular)", "MAC (intravascular)", "Agglutination (complement-independent)"),
                    rate = kh * c((1 - fag) * (1 - fiv), (1 - fag) * fiv, fag))
    ggplot(d, aes(reorder(route, rate), rate, fill = route)) + geom_col(show.legend = FALSE) + coord_flip() +
      labs(x = NULL, y = "Fractional RBC destruction above senescence (1/day)")
  })
  output$txt_note <- renderText(paste0(
    "RBC survival ~", round(1 / (base()$KH0_d + 1 / 120)), " days (normal 120). The presenting Hb is an input:\n",
    "the model solves for the hemolysis rate that makes it a steady state."))

  output$p_pk <- renderPlot({
    d <- sim() %>% select(time, Conc_RTX, Conc_SUT, Conc_PEG) %>%
      tidyr::pivot_longer(-time) %>% filter(value > 1e-3)
    if (!nrow(d)) d <- data.frame(time = 0, name = "no drug", value = 1)
    ggplot(d, aes(time, value, colour = name)) + geom_line() + scale_y_log10() +
      geom_hline(yintercept = 100, linetype = 2, colour = "grey50") +
      labs(x = "Day", y = "Serum concentration (ug/mL)", colour = NULL,
           title = "Dashed: 100 ug/mL sutimlimab (> 90 % CP inhibition, label)")
  })
  output$tbl_pk <- renderTable({
    o <- sim()
    data.frame(Drug = c("Rituximab", "Sutimlimab", "Pegcetacoplan"),
               Cmax = round(c(max(o$Conc_RTX), max(o$Conc_SUT), max(o$Conc_PEG)), 1),
               `Conc at end` = round(c(tail(o$Conc_RTX, 1), tail(o$Conc_SUT, 1), tail(o$Conc_PEG, 1)), 1), check.names = FALSE)
  })

  output$p_comp <- renderPlot(ggplot(sim(), aes(time)) + geom_line(aes(y = C4_gL / 0.2, colour = "C4 / normal")) +
      geom_line(aes(y = C3_gL / 1.2, colour = "C3 / normal")) + labs(x = "Day", y = "Fraction of normal", colour = NULL,
      title = "Complement substrates (C4 consumed by the classical pathway)"))
  output$p_cp <- renderPlot(ggplot(sim(), aes(time, CP_activity_pct)) + geom_line(colour = "#7570b3") +
      geom_line(aes(y = C3_block_pct), colour = "#e7298a", linetype = 2) +
      labs(x = "Day", y = "%", title = "CP activity (solid) and C3 blockade by pegcetacoplan (dashed)"))
  output$p_clone <- renderPlot(ggplot(sim(), aes(time)) + geom_line(aes(y = pmax(Clone_pct, 1e-4), colour = "Clonal B cells")) +
      geom_line(aes(y = pmax(LPC_pct, 1e-4), colour = "IgM-secreting LPC")) + scale_y_log10() +
      labs(x = "Day", y = "% of diagnosis burden", colour = NULL, title = "Marrow clone"))
  output$p_igm <- renderPlot(ggplot(sim(), aes(time, IgM_gL)) + geom_line(colour = "#1b9e77") +
      geom_hline(yintercept = input$kig, linetype = 2) + labs(x = "Day", y = "Monoclonal IgM (g/L)",
      title = "Dashed: IgM giving half-maximal RBC binding"))

  output$p_hb <- renderPlot(ggplot(sim(), aes(time, Hb_gdL)) + geom_line(linewidth = 1, colour = "#d95f02") +
      geom_hline(yintercept = c(input$hb0 + 2, 12), linetype = c(2, 3)) +
      labs(x = "Day", y = "Hb (g/dL)", title = "Hemoglobin (dashed: +2 g/dL response; dotted: 12 g/dL)"))
  output$tbl_end <- renderTable({
    o <- sim(); ts <- intersect(c(0, 7, 21, 91, 182, 364, input$horizon), o$time)
    o %>% filter(time %in% ts) %>% transmute(Day = time, Hb = round(Hb_gdL, 1), Bili = round(Bili_umolL),
      LDH = round(LDH_UL), IgM = round(IgM_gL, 2), FACIT = round(FACIT, 1))
  })
  output$p_facit <- renderPlot(ggplot(sim(), aes(time, FACIT)) + geom_line(colour = "#66a61e") +
      labs(x = "Day", y = "FACIT-Fatigue (0-52)"))
  output$txt_resp <- renderText({
    o <- sim(); hb0 <- o$Hb_gdL[1]
    ok <- (o$Hb_gdL - hb0 >= 2 | o$Hb_gdL >= 12)
    cr <- o$Hb_gdL >= 12 & o$Bili_umolL <= 20.5 & o$IgM_gL < 0.025 * o$IgM_gL[1] & o$Clone_pct < 1
    paste0("Hb response (+2 g/dL or >= 12): ", ifelse(any(ok), paste("from day", o$time[which(ok)[1]], "to day", o$time[max(which(ok))]), "not reached"),
           "\nComplete response criteria met: ", any(cr),
           "\nNadir Hb: ", round(min(o$Hb_gdL), 1), " g/dL")
  })

  scen <- reactive({
    bind_rows(lapply(names(REGIMENS), function(l) run(REGIMENS[[l]], extra_ev = FALSE) %>% mutate(regimen = l)))
  })
  output$p_scen <- renderPlot(ggplot(scen(), aes(time, Hb_gdL, colour = regimen)) + geom_line() +
      labs(x = "Day", y = "Hb (g/dL)", colour = NULL) + theme(legend.position = "bottom") +
      guides(colour = guide_legend(ncol = 2)))
  output$tbl_scen <- renderTable(scen() %>% group_by(regimen) %>% summarise(
      `Hb d91` = round(Hb_gdL[time == min(91, input$horizon)][1], 1), `Hb end` = round(last(Hb_gdL), 1),
      `Bili end (umol/L)` = round(last(Bili_umolL)), `IgM end (g/L)` = round(last(IgM_gL), 2),
      `FACIT end` = round(last(FACIT), 1), .groups = "drop"))

  output$p_bili <- renderPlot(ggplot(sim(), aes(time, Bili_umolL)) + geom_line(colour = "#e6ab02") +
      geom_hline(yintercept = 20.5, linetype = 2) + labs(x = "Day", y = "Total bilirubin (umol/L)"))
  output$p_ldh <- renderPlot(ggplot(sim(), aes(time, LDH_UL)) + geom_line(colour = "#a6761d") +
      labs(x = "Day", y = "LDH (U/L)", title = "Agglutination-driven LDH persists on complement blockade"))
  output$p_hp <- renderPlot(ggplot(sim(), aes(time, Hapto_gL)) + geom_line(colour = "#666666") +
      labs(x = "Day", y = "Haptoglobin (g/L)"))
  output$p_retic <- renderPlot(ggplot(sim(), aes(time, Retic_abs)) + geom_line(colour = "#e7298a") +
      labs(x = "Day", y = "Reticulocytes (10^9/L)"))

  output$p_exac <- renderPlot({
    d <- bind_rows(sim() %>% mutate(run = "without event"), simx() %>% mutate(run = "with events"))
    ggplot(d, aes(time, Hb_gdL, colour = run)) + geom_line() + labs(x = "Day", y = "Hb (g/dL)", colour = NULL)
  })
  output$txt_exac <- renderText({
    a <- sim(); b <- simx()
    paste0("Largest Hb difference caused by the events: ", round(max(a$Hb_gdL - b$Hb_gdL), 2), " g/dL",
           "\nPeak LDH with events: ", round(max(b$LDH_UL)), " U/L (without: ", round(max(a$LDH_UL)), ")",
           "\nTransfused units: ", round(max(b$TXU)))
  })

  vt <- eventReactive(input$vt_go, {
    vp <- make_vpop(input$vt_n)
    days <- if (input$vt_reg %in% c("BR")) 730 else 364
    s <- simulate_vpop(vp, input$vt_reg, days, delta = 7)
    s %>% group_by(ID) %>% summarise(hb0 = Hb_gdL[1], best = max(Hb_gdL[time >= 56]),
      resp = any(time >= 56 & (Hb_gdL - hb0 >= 2 | Hb_gdL >= 12)), .groups = "drop")
  }, ignoreNULL = FALSE)
  output$p_vt <- renderPlot(ggplot(vt(), aes(hb0, best - hb0, colour = resp)) + geom_point() +
      geom_hline(yintercept = 2, linetype = 2) + labs(x = "Baseline Hb (g/dL)", y = "Best Hb gain (g/dL)", colour = "Hb response"))
  output$tbl_vt <- renderTable(data.frame(N = nrow(vt()), `Hb response (%)` = round(100 * mean(vt()$resp)),
      `Median best gain (g/dL)` = round(median(vt()$best - vt()$hb0), 2), check.names = FALSE))

  output$refs <- renderUI({
    f <- "cad_references.md"
    if (requireNamespace("markdown", quietly = TRUE)) HTML(markdown::markdownToHTML(f, fragment.only = TRUE))
    else pre(paste(readLines(f), collapse = "\n"))
  })
}

shinyApp(ui, server)
