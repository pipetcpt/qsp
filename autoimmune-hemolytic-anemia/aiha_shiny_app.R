## =============================================================================
## Autoimmune haemolytic anaemia (AIHA) — Shiny dashboard, v2
## 자가면역 용혈성 빈혈 인터랙티브 QSP 대시보드 (온형 AIHA · 한랭응집소병)
##
## Sources aiha_mrgsolve_model.R (single source of truth). v1 embedded its own
## copy of the model, needed shinydashboard/plotly/DT and could not run because
## the model it compiled did not compile. This app uses base shiny + ggplot2.
##
## Run:  shiny::runApp("aiha_shiny_app.R")
##       Rscript -e 'shiny::runApp("aiha_shiny_app.R", port = 8080)'
##
## Tabs: Patient · PK · Haematology · Immunology & complement · Clinical endpoints ·
##       Scenario comparison · Biomarkers · Cohort & calibration · About
## =============================================================================

library(shiny)
library(ggplot2)

.aiha_app_dir <- local({
  f <- tryCatch(normalizePath(sys.frame(1)$ofile), error = function(e) NULL)
  if (!is.null(f)) dirname(f) else getwd()
})
if (!exists("aiha_run")) {
  mf <- file.path(.aiha_app_dir, "aiha_mrgsolve_model.R")
  if (!file.exists(mf)) mf <- "aiha_mrgsolve_model.R"
  source(mf, local = FALSE)
}

theme_aiha <- theme_bw(base_size = 12) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 12))
pal <- c("Untreated" = "#B0413E", "Treated" = "#1F6FB2")

long <- function(d, vars, labels = vars) {
  do.call(rbind, lapply(seq_along(vars), function(i)
    data.frame(time = d$time, arm = d$arm, var = labels[i], value = d[[vars[i]]])))
}

ui <- fluidPage(
  titlePanel("Autoimmune haemolytic anaemia — QSP model v2 (자가면역 용혈성 빈혈)"),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Patient"),
      selectInput("type", "Subtype", c("Warm-antibody AIHA (IgG)" = "warm",
                                       "Cold agglutinin disease (IgM + complement)" = "cad")),
      sliderInput("wt", "Body weight (kg)", 40, 120, 70, 1),
      sliderInput("hbn", "Patient's normal Hb (g/dL)", 11, 16, 13.6, 0.1),
      sliderInput("sev", "Haemolytic activity (x typical)", 0.5, 2, 1, 0.05),
      sliderInput("mc", "Marrow compensation (MC; <1 inadequate)", 0.2, 1, 1, 0.05),
      sliderInput("epr", "EPO response (EPR)", 0.3, 1.5, 1, 0.05),
      conditionalPanel("input.type == 'warm'",
        sliderInput("drv", "Autoreactive drive (DRV)", 0.8, 3, 1.5, 0.05),
        sliderInput("wll", "Share of antibody from long-lived plasma cells", 0.05, 0.9, 0.25, 0.05),
        sliderInput("gs", "Steroid insensitivity (EC50 x)", 0.3, 4, 1, 0.1)),
      h4("Treatment"),
      checkboxInput("pred", "Prednisone 1 mg/kg x3 wk, taper to stop at 6 mo", TRUE),
      selectInput("rtx", "Rituximab", c("None" = "none", "375 mg/m2 weekly x4" = "375x4",
                                         "1 g x2 (2 weeks apart)" = "1gx2", "Low dose 100 mg x4" = "100x4")),
      sliderInput("rtx_d", "Rituximab start (day)", 0, 365, 0, 1),
      checkboxInput("sut", "Sutimlimab 6.5/7.5 g d0, d7, then q2w", FALSE),
      sliderInput("sut_w", "Sutimlimab duration (weeks)", 4, 104, 26, 1),
      checkboxInput("fosta", "Fostamatinib 150 mg BID (6 months)", FALSE),
      checkboxInput("ivig", "IVIG 2 g/kg over 2 days", FALSE),
      checkboxInput("br", "Bendamustine + rituximab x4 cycles", FALSE),
      checkboxInput("epo", "Epoetin alfa 40,000 IU/wk x8", FALSE),
      sliderInput("splx", "Splenectomy on day (0 = none)", 0, 365, 0, 1),
      sliderInput("tx", "Red-cell units transfused on day 0", 0, 4, 0, 1),
      sliderInput("days", "Simulation length (days)", 90, 1095, 365, 5)
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("Patient",
          br(), tableOutput("profile"), plotOutput("p_overview", height = 380),
          helpText("Day 0 = start of treatment from the patient's untreated (steady) haemolytic state. Untreated = same patient without therapy.")),
        tabPanel("PK",
          plotOutput("p_pk", height = 520), tableOutput("pk_tab")),
        tabPanel("Haematology",
          plotOutput("p_hb", height = 330), plotOutput("p_ery", height = 330)),
        tabPanel("Immunology & complement",
          plotOutput("p_imm", height = 330), plotOutput("p_cmp", height = 330)),
        tabPanel("Clinical endpoints",
          br(), tableOutput("clin_tab"), plotOutput("p_resp", height = 300),
          helpText("wAIHA: CR = Hb >= 12 g/dL with bilirubin < 1.2 mg/dL and LDH < 250 U/L; PR = Hb >= 10 with a rise >= 2 g/dL (Jäger 2020). CAD: response = Hb rise >= 2 g/dL (Berentsen 2004).")),
        tabPanel("Scenario comparison",
          br(), actionButton("run_sc", "Run the 15 reference scenarios"),
          plotOutput("p_sc", height = 460), tableOutput("sc_tab")),
        tabPanel("Biomarkers",
          plotOutput("p_bio", height = 480), tableOutput("bio_tab")),
        tabPanel("Cohort & calibration",
          br(), helpText("The full validation runs two virtual cohorts (wAIHA n = 400, CAD n = 500) and takes about 2 minutes."),
          actionButton("run_cal", "Run validation"),
          tableOutput("cal_sum"), plotOutput("p_cal", height = 340), tableOutput("cal_tab")),
        tabPanel("About",
          br(),
          p("Warm AIHA: autoreactive B cells (self-sustaining, bistable) give plasmablasts and long-lived plasma cells that make anti-RBC IgG (FcRn-protected). IgG-opsonised red cells are removed by splenic macrophages through FcγR (Syk-dependent). Steroids lower macrophage FcγR clearance within days and autoreactive B-cell expansion over weeks; rituximab removes CD20+ B cells, so antibody falls only as plasmablasts, long-lived plasma cells and IgG turn over; fostamatinib inhibits Syk; IVIG blocks FcγR and speeds IgG catabolism; splenectomy removes most FcγR clearance."),
          p("Cold agglutinin disease: a clonal CD20+ lymphoplasmacytic population and CD20-dim secreting cells make IgM cold agglutinin (t½ 5 d), which fixes C1 and drives C3b-mediated hepatic clearance (plus a small intravascular share). Sutimlimab blocks C1s (Hill 2.4, IC90 15.5 µg/mL); rituximab and bendamustine act on the clone; steroids and splenectomy do not help."),
          p("Erythropoiesis: Hb feedback on EPO, EPO-driven marrow output (up to 8× normal, scaled by marrow capacity), a 5-day marrow transit, 1-day circulating reticulocytes and a gamma-distributed ~115-day red-cell lifespan. Bilirubin, LDH, haptoglobin and C4 follow haemolysis."),
          p("See README.md, aiha_validation_report.md and aiha_calibration.csv for sources, checks and known misses. Research and teaching use only; not for clinical decisions.")))
    )
  )
)

server <- function(input, output, session) {

  par_r <- reactive({
    if (input$type == "warm")
      list(DRV = input$drv, HBN = input$hbn, KMAXW = 0.13 * input$sev, MC = input$mc, EPR = input$epr,
           WLL = input$wll, GS = input$gs, WT = input$wt, BSA = sqrt(input$wt * 168 / 3600))
    else
      list(DRVC = 1, HBN = input$hbn, KMAXC = 0.03 * input$sev, MC = input$mc, EPR = input$epr,
           WT = input$wt, BSA = sqrt(input$wt * 168 / 3600))
  })
  x0_r <- reactive(aiha_steady(par_r(), input$type))

  ev_r <- reactive({
    bsa <- sqrt(input$wt * 168 / 3600)
    .cmb(list(
      if (input$pred) aiha_pred(0, input$wt),
      if (input$rtx != "none") aiha_rtx(input$rtx_d, input$rtx, bsa),
      if (input$sut) aiha_sut(0, input$sut_w, input$wt),
      if (input$fosta) aiha_fosta(0, 182),
      if (input$ivig) aiha_ivig(0, input$wt, 2, 2),
      if (input$br) aiha_br(0, bsa),
      if (input$epo) aiha_epo(0, 8),
      if (input$tx > 0) aiha_tx(0, input$tx)))
  })

  sims <- reactive({
    p <- par_r(); if (input$splx > 0) p$TSPLX <- input$splx
    u <- aiha_run(par_r(), init = x0_r(), end = input$days, delta = 1); u$arm <- "Untreated"
    t <- aiha_run(p, events = ev_r(), init = x0_r(), end = input$days, delta = 1); t$arm <- "Treated"
    rbind(u, t)
  })
  trt <- reactive({ s <- sims(); s[s$arm == "Treated", ] })

  output$profile <- renderTable({
    s <- sims(); u <- s[s$arm == "Untreated", ][1, ]
    data.frame(Item = c("Subtype", "Hb (g/dL)", "Reticulocytes (10^9/L, %)", "Bilirubin (mg/dL)", "LDH (U/L)",
                        "Haptoglobin (g/L)", "EPO (mIU/mL)", "Red-cell haemolysis rate (1/d)", "C4 (g/L)"),
               Untreated = c(if (input$type == "warm") "Warm AIHA" else "CAD", sprintf("%.1f", u$HB),
                             sprintf("%.0f (%.1f %%)", u$RETA, u$RETP), sprintf("%.2f", u$BIL), sprintf("%.0f", u$LDH),
                             sprintf("%.2f", u$HP), sprintf("%.0f", u$EPO), sprintf("%.3f", u$KHT), sprintf("%.2f", u$C4)))
  })
  output$p_overview <- renderPlot({
    d <- long(sims(), c("HB", "BIL", "LDH", "RETA"), c("Hb (g/dL)", "Bilirubin (mg/dL)", "LDH (U/L)", "Reticulocytes (10^9/L)"))
    ggplot(d, aes(time, value, colour = arm)) + geom_line(linewidth = 0.9) + facet_wrap(~var, scales = "free_y") +
      scale_colour_manual(values = pal) + labs(x = "Day", y = NULL, colour = NULL) + theme_aiha
  })

  output$p_pk <- renderPlot({
    d <- long(trt(), c("C_PRED", "GCE", "C_RTX", "C_SUT", "C_R406", "C_IGG"),
              c("Prednisolone (mg/L)", "Glucocorticoid effect cmt (mg/L)", "Rituximab (mg/L)",
                "Sutimlimab (mg/L)", "R406 (mg/L)", "Total IgG (g/L)"))
    ggplot(d, aes(time, value)) + geom_line(colour = pal["Treated"]) + facet_wrap(~var, scales = "free_y", ncol = 3) +
      labs(x = "Day", y = NULL) + theme_aiha
  })
  output$pk_tab <- renderTable({
    s <- trt()
    data.frame(Drug = c("Prednisolone", "Rituximab", "Sutimlimab", "R406 (fostamatinib)", "Total IgG"),
               Cmax = signif(c(max(s$C_PRED), max(s$C_RTX), max(s$C_SUT), max(s$C_R406), max(s$C_IGG)), 3),
               `Value at end` = signif(c(tail(s$C_PRED, 1), tail(s$C_RTX, 1), tail(s$C_SUT, 1), tail(s$C_R406, 1),
                                         tail(s$C_IGG, 1)), 3), check.names = FALSE)
  })

  output$p_hb <- renderPlot({
    ggplot(sims(), aes(time, HB, colour = arm)) + geom_line(linewidth = 1) +
      geom_hline(yintercept = c(10, 12), linetype = c("dashed", "dotted"), colour = "grey40") +
      scale_colour_manual(values = pal) + labs(title = "Haemoglobin", x = "Day", y = "g/dL", colour = NULL) + theme_aiha
  })
  output$p_ery <- renderPlot({
    d <- long(sims(), c("EPO", "RETP", "KHT", "SURV"),
              c("EPO (mIU/mL)", "Reticulocytes (%)", "Haemolysis rate constant (1/d)", "Mean red-cell survival (d)"))
    ggplot(d, aes(time, value, colour = arm)) + geom_line() + facet_wrap(~var, scales = "free_y") +
      scale_colour_manual(values = pal) + labs(x = "Day", y = NULL, colour = NULL) + theme_aiha
  })

  output$p_imm <- renderPlot({
    v <- if (input$type == "warm") c("CD19", "BM", "PB", "LL", "AB", "FCG") else c("CD19", "CL", "CQ", "CA", "FCG")
    l <- if (input$type == "warm") c("CD20+ B cells (% normal)", "Autoreactive B cells", "Plasmablasts",
                                     "Long-lived plasma cells", "Anti-RBC IgG", "Macrophage FcgR clearance (%)")
         else c("CD20+ B cells (% normal)", "Clonal CD20+ cells", "Clonal IgM-secreting cells",
                "Cold agglutinin IgM", "Macrophage FcgR clearance (%)")
    ggplot(long(sims(), v, l), aes(time, value, colour = arm)) + geom_line() + facet_wrap(~var, scales = "free_y", ncol = 3) +
      scale_colour_manual(values = pal) + labs(x = "Day", y = NULL, colour = NULL) + theme_aiha
  })
  output$p_cmp <- renderPlot({
    d <- long(sims(), c("CPACT", "C4", "C_IGG"), c("Classical-pathway activity (%)", "C4 (g/L)", "Total IgG (g/L)"))
    ggplot(d, aes(time, value, colour = arm)) + geom_line() + facet_wrap(~var, scales = "free_y") +
      scale_colour_manual(values = pal) + labs(x = "Day", y = NULL, colour = NULL) + theme_aiha
  })

  resp_r <- reactive({
    s <- trt(); hb0 <- s$HB[1]
    if (input$type == "warm") data.frame(time = s$time, resp = .resp_w(s$HB, hb0, s$BIL, s$LDH), cr = .cr_w(s$HB, s$BIL, s$LDH))
    else data.frame(time = s$time, resp = s$HB - hb0 >= 2, cr = s$HB >= 12 & s$BIL < 1.2 & s$CA < 0.1)
  })
  output$clin_tab <- renderTable({
    s <- trt(); r <- resp_r(); hb0 <- s$HB[1]
    at <- function(t) which.min(abs(s$time - t))
    tt <- c(14, 28, 91, 182, 365, 730); tt <- tt[tt <= input$days]
    data.frame(Day = tt, Hb = round(s$HB[sapply(tt, at)], 1), dHb = round(s$HB[sapply(tt, at)] - hb0, 1),
               Response = ifelse(r$resp[sapply(tt, at)], "yes", "no"), CR = ifelse(r$cr[sapply(tt, at)], "yes", "no"),
               `Days below Hb 7` = sapply(tt, function(t) sum(s$HB[s$time <= t] < 7)), check.names = FALSE)
  })
  output$p_resp <- renderPlot({
    r <- resp_r()
    d <- rbind(data.frame(time = r$time, state = "Response", v = as.numeric(r$resp)),
               data.frame(time = r$time, state = "Complete response", v = as.numeric(r$cr)))
    ggplot(d, aes(time, v, colour = state)) + geom_step() + facet_wrap(~state, ncol = 1) +
      scale_y_continuous(breaks = 0:1, labels = c("no", "yes")) + labs(x = "Day", y = NULL, colour = NULL) +
      theme_aiha + theme(legend.position = "none")
  })

  sc <- eventReactive(input$run_sc, aiha_scenarios(end = 730, delta = 2))
  output$p_sc <- renderPlot({
    s <- sc(); s$sub <- ifelse(s$sid <= 10, "Warm AIHA", "Cold agglutinin disease")
    ggplot(s, aes(time, HB, colour = factor(sid))) + geom_line() + facet_wrap(~sub) +
      labs(x = "Day", y = "Hb (g/dL)", colour = "Scenario") + theme_aiha
  })
  output$sc_tab <- renderTable(aiha_scenario_summary(sc()))

  output$p_bio <- renderPlot({
    d <- long(sims(), c("BIL", "LDH", "HP", "RETA", "DAT", "C4"),
              c("Unconjugated bilirubin (mg/dL)", "LDH (U/L)", "Haptoglobin (g/L)", "Reticulocytes (10^9/L)",
                "DAT IgG strength (rel.)", "C4 (g/L)"))
    ggplot(d, aes(time, value, colour = arm)) + geom_line() + facet_wrap(~var, scales = "free_y", ncol = 3) +
      scale_colour_manual(values = pal) + labs(x = "Day", y = NULL, colour = NULL) + theme_aiha
  })
  output$bio_tab <- renderTable({
    s <- trt(); at <- function(t) which.min(abs(s$time - t)); tt <- c(0, 7, 28, 91, 182); tt <- tt[tt <= input$days]
    data.frame(Day = tt, Bilirubin = round(s$BIL[sapply(tt, at)], 2), LDH = round(s$LDH[sapply(tt, at)]),
               Haptoglobin = round(s$HP[sapply(tt, at)], 2), Retic = round(s$RETA[sapply(tt, at)]),
               C4 = round(s$C4[sapply(tt, at)], 3), `CP activity %` = round(s$CPACT[sapply(tt, at)], 1), check.names = FALSE)
  })

  cal <- eventReactive(input$run_cal, aiha_validate(write = FALSE))
  output$cal_sum <- renderTable({
    ck <- cal()$checks
    data.frame(Type = c("structural", "fitted", "held-out", "falsifier", "all"),
               Pass = c(sapply(c("structural", "fitted", "held-out", "falsifier"), function(t) sum(ck$pass[ck$type == t])), sum(ck$pass)),
               Total = c(sapply(c("structural", "fitted", "held-out", "falsifier"), function(t) sum(ck$type == t)), nrow(ck)))
  })
  output$p_cal <- renderPlot({
    ck <- cal()$checks; ck <- ck[grepl("Cohort", ck$area), ]
    ck$mid <- (ck$lower + ck$upper) / 2; ck$lab <- substr(ck$target, 1, 60)
    ggplot(ck, aes(y = lab)) + geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.3, colour = "grey50") +
      geom_point(aes(x = model, colour = pass), size = 2) + facet_wrap(~area, scales = "free") +
      scale_colour_manual(values = c(`TRUE` = "#1F6FB2", `FALSE` = "#B0413E")) +
      labs(x = "Model vs published range", y = NULL, colour = "Pass") + theme_aiha + theme(axis.text.y = element_text(size = 7))
  })
  output$cal_tab <- renderTable(cal()$checks)
}

shinyApp(ui, server)
