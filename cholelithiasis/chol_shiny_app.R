## chol_shiny_app.R — Cholelithiasis QSP dashboard (v2)
## shiny::runApp("chol_shiny_app.R") from the cholelithiasis/ directory.
## Uses the v2 model in chol_mrgsolve_model.R (no embedded copy).
suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
})
app_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) getwd())
if (!file.exists(file.path(app_dir, "chol_mrgsolve_model.R"))) app_dir <- getwd()
source(file.path(app_dir, "chol_mrgsolve_model.R"))
mod <- chol_model()

pal <- c("#1F77B4", "#D62728", "#2CA02C", "#9467BD", "#FF7F0E", "#17BECF", "#8C564B", "#E377C2")
th <- theme_minimal(base_size = 13)

ui <- fluidPage(
  titlePanel("Cholelithiasis QSP model v2 - UDCA, statin, ezetimibe"),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Patient"),
      sliderInput("lith", "Lithogenic factor (biliary cholesterol secretion)", 0.6, 1.8, 1.0, 0.05),
      sliderInput("efmax", "Max gallbladder ejection fraction", 0.4, 0.95, 0.75, 0.05),
      sliderInput("d0", "Stone diameter (mm; 0 = stone-free)", 0, 25, 8, 0.5),
      sliderInput("cal0", "Calcified surface fraction", 0, 0.9, 0.02, 0.01),
      numericInput("bw", "Body weight (kg)", 70, 40, 200),
      checkboxInput("func", "Functioning gallbladder (patent cystic duct)", TRUE),
      h4("Treatment"),
      sliderInput("udca", "UDCA (mg/kg/d)", 0, 20, 10, 0.5),
      selectInput("stat", "Simvastatin (mg/d)", c(0, 10, 20, 40, 80), 0),
      selectInput("ezet", "Ezetimibe (mg/d)", c(0, 10), 0),
      checkboxInput("vlcd", "Very-low-calorie diet (16 wk from day 0)", FALSE),
      sliderInput("days", "Simulation (days)", 90, 1825, 730, 5),
      numericInput("stop", "Stop treatment at day (0 = never)", 0, 0, 1825)
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("Patient profile", br(), verbatimTextOutput("summary_txt"), plotOutput("p_profile", height = 330)),
        tabPanel("PK", plotOutput("p_pk", height = 420), plotOutput("p_enr", height = 300)),
        tabPanel("Bile and gallbladder", plotOutput("p_csi", height = 330), plotOutput("p_gb", height = 330)),
        tabPanel("Clinical endpoints", plotOutput("p_stone", height = 330), plotOutput("p_pain", height = 300),
                 verbatimTextOutput("endpoint_txt")),
        tabPanel("Scenario comparison",
                 p("Virtual population of radiolucent stones in functioning gallbladders (n per arm below)."),
                 numericInput("n_pop", "Patients per arm", 120, 40, 400),
                 actionButton("run_scen", "Run scenarios"), br(), br(),
                 plotOutput("p_scen", height = 380), tableOutput("t_scen")),
        tabPanel("Prevention and recurrence",
                 p("Stone-free population: 16-week VLCD (Shiffman 1995 design) by UDCA dose, and recurrence after dissolution."),
                 actionButton("run_prev", "Run prevention"), br(), br(),
                 plotOutput("p_prev", height = 330), tableOutput("t_prev")),
        tabPanel("Biomarkers", plotOutput("p_lipid", height = 330), plotOutput("p_inflam", height = 300)),
        tabPanel("Validation", br(), tableOutput("t_valid"),
                 p("Anchors from chol_validate.R (HIT = within 1.5x or inside the published 95 % CI). Full output: chol_validation_output.txt; report: chol_validation_report.md."))
      )
    )
  )
)

server <- function(input, output, session) {
  sim <- reactive({
    pop <- data.frame(ID = 1, LITH = input$lith, UABS = 1, MUCS = 1, EFMAX = input$efmax,
                      D0 = input$d0, CAL0 = input$cal0, BW = input$bw)
    td <- if (isTRUE(input$stop > 0)) min(input$stop, input$days) else input$days
    prm <- list(FUNC = as.numeric(input$func), VL = as.numeric(input$vlcd), VL_DUR = 112)
    chol_sim(pop, udca_mgkg = input$udca, stat = as.numeric(input$stat), ezet = as.numeric(input$ezet),
             days = input$days, treat_days = td, times = seq(0, input$days, by = 1), param = prm)
  })
  base <- reactive({
    pop <- data.frame(ID = 1, LITH = input$lith, UABS = 1, MUCS = 1, EFMAX = input$efmax,
                      D0 = input$d0, CAL0 = input$cal0, BW = input$bw)
    chol_sim(pop, days = input$days, times = seq(0, input$days, by = 1),
             param = list(FUNC = as.numeric(input$func), VL = as.numeric(input$vlcd), VL_DUR = 112))
  })

  output$summary_txt <- renderText({
    o <- sim(); b <- o[1, ]; e <- o[nrow(o), ]
    sprintf(paste0("Baseline: CSI %.2f | EF %.0f %% | stone %.1f mm | LDL-C %.0f mg/dL | biliary Ch %.0f mg/d\n",
                   "End (day %d): CSI %.2f | EF %.0f %% | stone %.1f mm | biliary UDCA %.0f %% | LDL-C %.0f mg/dL\n",
                   "Bile is %s at baseline (CSI > 1 = supersaturated)."),
            b$CSIG, b$EF_PCT, b$D_MM, b$LDL_MGDL, b$BCH_MG, as.integer(e$time), e$CSIG, e$EF_PCT, e$D_MM,
            e$UDCA_PCT, e$LDL_MGDL, ifelse(b$CSIG > 1, "supersaturated", "unsaturated"))
  })
  output$p_profile <- renderPlot({
    o <- sim()[1, ]
    d <- data.frame(flux = c("Synthesis", "Absorbed", "Biliary Ch", "Bile-acid synthesis"),
                    mg = c(o$HS_MG, o$FA_PCT / 100 * (300 + o$BCH_MG), o$BCH_MG, o$BAS_MG))
    ggplot(d, aes(flux, mg)) + geom_col(fill = pal[1]) + th +
      labs(title = "Baseline hepatic cholesterol fluxes", x = NULL, y = "mg/d")
  })
  output$p_pk <- renderPlot({
    td <- 3
    e <- chol_events(input$udca, as.numeric(input$stat), as.numeric(input$ezet), bw = input$bw,
                     days = td, udca_mode = "tid")
    validate(need(!is.null(e), "No drug selected"))
    o <- as.data.frame(mrgsim(mod, events = as.ev(e), end = td, delta = 0.01))
    d <- rbind(data.frame(t = o$time * 24, y = o$U_PLASMA, drug = "UDCA plasma (umol/L)"),
               data.frame(t = o$time * 24, y = o$STAT_NGML, drug = "Simvastatin acid (ng/mL)"),
               data.frame(t = o$time * 24, y = o$EZE_NGML, drug = "Total ezetimibe (ng/mL)"))
    ggplot(d, aes(t, y)) + geom_line(colour = pal[1], linewidth = 1) + facet_wrap(~drug, scales = "free_y", ncol = 1) +
      th + labs(title = "First 72 h (UDCA as TID doses)", x = "Hours", y = NULL)
  })
  output$p_enr <- renderPlot({
    o <- sim()
    ggplot(o, aes(time, UDCA_PCT)) + geom_line(colour = pal[3], linewidth = 1.1) +
      annotate("rect", xmin = -Inf, xmax = Inf, ymin = 30, ymax = 60, alpha = 0.1, fill = pal[3]) +
      th + labs(title = "Biliary UDCA (% of bile acids); band = 30-60 % at 8-10 mg/kg", x = "Day", y = "%")
  })
  output$p_csi <- renderPlot({
    o <- sim(); b <- base()
    d <- rbind(data.frame(time = o$time, CSI = o$CSIG, arm = "Treated"), data.frame(time = b$time, CSI = b$CSIG, arm = "Untreated"))
    ggplot(d, aes(time, CSI, colour = arm)) + geom_line(linewidth = 1.1) + geom_hline(yintercept = 1, linetype = 2) +
      scale_colour_manual(values = pal[c(1, 2)]) + th + labs(title = "Gallbladder bile cholesterol saturation index", x = "Day")
  })
  output$p_gb <- renderPlot({
    o <- sim()
    d <- rbind(data.frame(time = o$time, y = o$EF_PCT, v = "Ejection fraction (%)"),
               data.frame(time = o$time, y = o$CRY, v = "Cholesterol crystals (mg)"),
               data.frame(time = o$time, y = o$MUC, v = "Mucin gel (x normal)"))
    ggplot(d, aes(time, y)) + geom_line(colour = pal[4], linewidth = 1) + facet_wrap(~v, scales = "free_y", nrow = 1) +
      th + labs(x = "Day", y = NULL)
  })
  output$p_stone <- renderPlot({
    o <- sim(); b <- base()
    d <- rbind(data.frame(time = o$time, D = o$D_MM, arm = "Treated"), data.frame(time = b$time, D = b$D_MM, arm = "Untreated"))
    ggplot(d, aes(time, D, colour = arm)) + geom_line(linewidth = 1.1) + geom_hline(yintercept = 2, linetype = 3) +
      scale_colour_manual(values = pal[c(1, 2)]) + th +
      labs(title = "Stone diameter (dotted = 2 mm ultrasound limit)", x = "Day", y = "mm")
  })
  output$p_pain <- renderPlot({
    o <- sim(); b <- base()
    d <- rbind(data.frame(time = o$time, y = 100 * (1 - o$PFREE), arm = "Treated pain"),
               data.frame(time = b$time, y = 100 * (1 - b$PFREE), arm = "Untreated pain"),
               data.frame(time = o$time, y = 100 * o$PNEW, arm = "Treated new-stone risk"),
               data.frame(time = b$time, y = 100 * b$PNEW, arm = "Untreated new-stone risk"))
    ggplot(d, aes(time, y, colour = arm)) + geom_line(linewidth = 1) + scale_colour_manual(values = pal[c(1, 5, 2, 6)]) +
      th + labs(title = "Cumulative probability: biliary pain and de-novo stone (%)", x = "Day", y = "%")
  })
  output$endpoint_txt <- renderText({
    o <- sim(); e <- o[nrow(o), ]
    tail_txt <- sprintf("P(biliary pain) %.1f %%. P(new stone) %.1f %%.", 100 * (1 - e$PFREE), 100 * e$PNEW)
    if (o$D_MM[1] < 2) return(paste("Stone-free at baseline.", tail_txt))
    dd <- o$time[which(o$D_MM < 2 & o$time > 0)[1]]
    sprintf("Stone: %.1f -> %.1f mm (%s). Volume change %+.0f %%. %s",
            o$D_MM[1], e$D_MM, if (!is.na(dd)) paste("undetectable from day", dd) else "not dissolved",
            100 * ((e$D_MM / o$D_MM[1])^3 - 1), tail_txt)
  })

  scen <- eventReactive(input$run_scen, {
    withProgress(message = "Simulating scenarios", value = 0.3, chol_run_scenarios(n = input$n_pop))
  })
  output$p_scen <- renderPlot({
    s <- scen()
    d <- rbind(data.frame(label = s$label, t = "6 mo", y = 100 * s$complete_6m),
               data.frame(label = s$label, t = "12 mo", y = 100 * s$complete_12m),
               data.frame(label = s$label, t = "24 mo", y = 100 * s$complete_24m))
    d$t <- factor(d$t, c("24 mo", "12 mo", "6 mo"))
    ggplot(d, aes(reorder(label, y), y, fill = t)) + geom_col(position = "dodge") + coord_flip() +
      scale_fill_manual(values = pal[c(4, 1, 6)], breaks = c("6 mo", "12 mo", "24 mo")) + th + labs(title = "Complete dissolution (%)", x = NULL, y = "%", fill = NULL)
  })
  output$t_scen <- renderTable(digits = 2, {
    s <- scen()
    data.frame(Scenario = s$label, `Complete 12 mo %` = round(100 * s$complete_12m), `Complete 24 mo %` = round(100 * s$complete_24m),
               `CSI 12 mo` = round(s$CSI_12m, 2), `EF 12 mo %` = round(s$EF_12m), `LDL-C mg/dL` = round(s$LDL_12m),
               `Biliary UDCA %` = round(s$UDCA_pct), check.names = FALSE)
  })

  prev <- eventReactive(input$run_prev, {
    withProgress(message = "Simulating prevention", value = 0.3, {
      doses <- c(0, 300, 600, 1200)
      v <- sapply(doses, function(d) chol_run_vlcd(d, n = 200))
      pop <- chol_vpop(200, seed = 105, type = "stonefree")
      rr <- chol_sim(pop, days = 1095, times = c(0, 365, 730, 1095))
      list(vl = data.frame(dose = doses, model = 100 * v, observed = c(28, 8, 3, 2)),
           rec = aggregate(PNEW ~ time, rr, mean))
    })
  })
  output$p_prev <- renderPlot({
    p <- prev()$vl
    d <- rbind(data.frame(dose = factor(p$dose), y = p$model, src = "Model"),
               data.frame(dose = factor(p$dose), y = p$observed, src = "Shiffman 1995"))
    ggplot(d, aes(dose, y, fill = src)) + geom_col(position = "dodge") + scale_fill_manual(values = pal[c(1, 7)]) +
      th + labs(title = "New gallstones after 16-wk VLCD by UDCA dose", x = "UDCA mg/d", y = "%", fill = NULL)
  })
  output$t_prev <- renderTable(digits = 1, {
    r <- prev()$rec
    data.frame(`Years after dissolution` = r$time / 365, `Recurrence % (model)` = round(100 * r$PNEW, 1),
               check.names = FALSE)
  })

  output$p_lipid <- renderPlot({
    o <- sim()
    d <- rbind(data.frame(time = o$time, y = o$LDL_MGDL, v = "LDL-C (mg/dL)"),
               data.frame(time = o$time, y = o$FA_PCT, v = "Cholesterol absorption (%)"),
               data.frame(time = o$time, y = o$HS_MG, v = "Hepatic synthesis (mg/d)"),
               data.frame(time = o$time, y = o$BCH_MG, v = "Biliary cholesterol (mg/d)"))
    ggplot(d, aes(time, y)) + geom_line(colour = pal[1], linewidth = 1) + facet_wrap(~v, scales = "free_y", nrow = 1) +
      th + labs(x = "Day", y = NULL)
  })
  output$p_inflam <- renderPlot({
    o <- sim()
    d <- rbind(data.frame(time = o$time, y = o$IL6, v = "IL-6 (pg/mL)"), data.frame(time = o$time, y = o$CRP, v = "CRP (mg/L)"),
               data.frame(time = o$time, y = o$INF, v = "Gallbladder wall inflammation (x)"))
    ggplot(d, aes(time, y)) + geom_line(colour = pal[2], linewidth = 1) + facet_wrap(~v, scales = "free_y", nrow = 1) +
      th + labs(x = "Day", y = NULL)
  })
  output$t_valid <- renderTable({
    f <- file.path(app_dir, "chol_validation_anchors.csv")
    validate(need(file.exists(f), "chol_validation_anchors.csv not found (run chol_validate.R)"))
    read.csv(f, check.names = FALSE)
  })
}

shinyApp(ui, server)
