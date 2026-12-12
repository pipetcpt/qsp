## =============================================================================
## Atrial Fibrillation (AF) — Shiny dashboard, v2
## 심방세동 인터랙티브 QSP 대시보드
##
## Sources af_mrgsolve_model.R (single source of truth; v1 embedded a second,
## different copy of the model and needed shinydashboard/plotly/DT).
## Run:  shiny::runApp("af_shiny_app.R")  or  Rscript -e 'shiny::runApp("af_shiny_app.R", port = 8080)'
## Tabs: Patient profile · PK · Rhythm PD · Rate control · Anticoagulation &
##       clinical endpoints · Scenario comparison · Biomarkers · Calibration · About
## =============================================================================

library(shiny)
library(ggplot2)
library(dplyr)

.af_dir <- local({
  f <- tryCatch(normalizePath(sys.frame(1)$ofile), error = function(e) NULL)
  if (!is.null(f)) dirname(f) else getwd()
})
if (!exists("af_run")) {
  mf <- file.path(.af_dir, "af_mrgsolve_model.R")
  if (!file.exists(mf)) mf <- "af_mrgsolve_model.R"
  source(mf, local = FALSE)
}

theme_af <- theme_bw(base_size = 12) + theme(legend.position = "bottom")
pal <- c("No therapy" = "#B0413E", "Selected regimen" = "#1F6FB2")

ui <- navbarPage(
  title = "Atrial fibrillation QSP (v2)",
  id = "tabs",
  header = tags$div(style = "padding:0 15px;", tags$small(
    "Model v2 (validated 2026-12-12). Every output is simulated by af_mrgsolve_model.R for one typical patient; ",
    "rhythm states are probabilities (PAF = chance of being in AF at that time). Trial checks are in the Calibration tab.")),

  tabPanel("1 Patient profile",
    sidebarLayout(
      sidebarPanel(width = 3,
        h4("Patient"),
        selectInput("start", "Rhythm at day 0", c("Persistent AF" = "eq_high", "Paroxysmal AF (in sinus rhythm)" = "eq_low")),
        sliderInput("chads", "CHA2DS2-VASc score", 0, 9, 4, 1),
        numericInput("hb", "Major-bleeding rate without antithrombotics (%/y)", 1.0, 0.2, 6, 0.1),
        numericInput("crcl", "Creatinine clearance (mL/min)", 70, 15, 150, 5),
        numericInput("lad", "Left-atrial diameter in sinus rhythm (mm)", 44, 32, 65, 1),
        sliderInput("fib", "LGE-MRI fibrosis (%)", 2, 45, 20, 1),
        numericInput("lam", "AF triggers per day (population median shown)", round(AF_LAMBDA_POP, 3), 0.001, 5, 0.01),
        numericInput("vr0", "Ventricular rate in AF without drugs (bpm)", 95, 60, 160, 1),
        h4("Rhythm control"),
        selectInput("aad", "Antiarrhythmic drug", c("None" = "none", "Amiodarone (load, then 200 mg/d)" = "amio",
                    "Sotalol 80 then 120 mg BID" = "sotalol", "Dronedarone 400 mg BID" = "dronedarone")),
        numericInput("cv", "Electrical cardioversion on day (blank = none)", NA, 0, 365, 1),
        checkboxInput("abl", "Pulmonary-vein isolation on day 0", FALSE),
        h4("Rate control"),
        selectInput("met", "Metoprolol succinate (mg/day)", c(0, 25, 50, 100, 200), 0),
        selectInput("dil", "Diltiazem CD (mg/day)", c(0, 120, 180, 240, 360), 0),
        selectInput("dig", "Digoxin (mg/day)", c(0, 0.0625, 0.125, 0.25), 0),
        h4("Stroke prevention"),
        selectInput("atr", "Antithrombotic", c("None" = "none", "Apixaban 5 mg BID" = "apx5", "Apixaban 2.5 mg BID" = "apx25",
                    "Warfarin" = "war", "Aspirin 81 mg" = "asa")),
        numericInput("wdose", "Warfarin dose (mg/day)", 5, 0.5, 15, 0.5),
        numericInput("years", "Horizon (years)", 3, 1, 10, 1),
        actionButton("run", "Simulate", class = "btn-primary")
      ),
      mainPanel(width = 9,
        h4("Expected outcomes: no therapy vs selected regimen"),
        tableOutput("profile_tbl"),
        plotOutput("profile_paf", height = 320),
        helpText("Untreated H0 comes from the CHA2DS2-VASc table (Lip 2010) at AF burden 1; it scales with burden^0.33.")
      ))),

  tabPanel("2 PK",
    fluidRow(column(6, plotOutput("pk_aad", height = 360)),
             column(6, plotOutput("pk_rate", height = 360))),
    fluidRow(column(6, plotOutput("pk_atr", height = 340)),
             column(6, tableOutput("pk_tbl")))),

  tabPanel("3 Rhythm PD",
    fluidRow(column(6, plotOutput("rh_paf", height = 340)),
             column(6, plotOutput("rh_srf", height = 340))),
    fluidRow(column(6, plotOutput("rh_erp", height = 320)),
             column(6, plotOutput("rh_si", height = 320)))),

  tabPanel("4 Rate control",
    fluidRow(column(6, plotOutput("rc_hr", height = 360)),
             column(6, plotOutput("rc_dose", height = 360))),
    tableOutput("rc_tbl")),

  tabPanel("5 Anticoagulation & endpoints",
    fluidRow(column(6, plotOutput("ce_inr", height = 320)),
             column(6, plotOutput("ce_tg", height = 320))),
    fluidRow(column(4, plotOutput("ce_te", height = 300)),
             column(4, plotOutput("ce_ich", height = 300)),
             column(4, plotOutput("ce_mb", height = 300))),
    tableOutput("ce_tbl")),

  tabPanel("6 Scenario comparison",
    helpText("Ten predefined regimens for the default patient (persistent AF, CHA2DS2-VASc 4, LA 44 mm, LGE 20 %), 3-year horizon."),
    actionButton("run_sc", "Run scenarios (~20 s)"),
    plotOutput("sc_paf", height = 360),
    fluidRow(column(6, plotOutput("sc_stk", height = 320)),
             column(6, plotOutput("sc_mb", height = 320))),
    tableOutput("sc_tbl")),

  tabPanel("7 Biomarkers",
    fluidRow(column(6, plotOutput("bm_bnp", height = 320)),
             column(6, plotOutput("bm_qtc", height = 320))),
    fluidRow(column(6, plotOutput("bm_la", height = 320)),
             column(6, plotOutput("bm_txb", height = 320))),
    tableOutput("bm_tbl")),

  tabPanel("8 Calibration",
    helpText("Checks from af_validate(): 'fitted' targets set parameters, 'held-out' did not. Misses are kept and explained in af_validation_report.md."),
    tableOutput("cal_tbl")),

  tabPanel("9 About",
    tags$div(style = "max-width:900px",
      h4("What this model says"),
      tags$ul(
        tags$li("AF persists when the atrial substrate (LA size and fibrosis relative to the re-entry wavelength = ERP x conduction velocity) is large. AF itself shortens ERP within a day (electrical remodelling), which is why most recurrences after cardioversion are early, and promotes fibrosis and LA dilation over years."),
        tags$li("Class III drugs lengthen ERP; fitted to SAFE-T, amiodarone delays recurrence far more than sotalol, and dronedarone less still (EURIDIS/ADONIS). Pulmonary-vein isolation removes most triggers (EARLY-AF); its benefit falls with fibrosis (DECAAF, held out)."),
        tags$li("Rate-control drugs act independently at the AV node; the Farshi 1999 combinations are predicted from the single-drug fits."),
        tags$li("Stroke risk scales with AF burden^0.33; anticoagulants suppress thrombin generation. Warfarin also depletes factor VII, which is how the model gives the higher intracranial-bleeding rate on warfarin than on apixaban (ARISTOTLE).")),
      h4("Limits"),
      tags$p("Outputs are expected values for one typical patient. Recurrence definitions differ between trials (transtelephonic vs implanted monitors). QTc and NT-proBNP are illustrative and not calibrated. Mortality and heart failure are not modelled. See af_validation_report.md.")))
)

server <- function(input, output, session) {

  pars <- reactive({
    input$run
    isolate(list(H0 = af_h0_score(input$chads), HB = input$hb, CRCL = input$crcl, LAD0 = input$lad,
                 FIB0 = input$fib / 100, LAMBDA = input$lam, VR0 = input$vr0,
                 ABL_T = if (isTRUE(input$abl)) 0 else 1e9))
  })
  reg <- reactive({
    input$run
    isolate({
      D <- 5000; r <- list()
      if (input$aad != "none") r <- c(r, af_reg[[input$aad]])
      if (as.numeric(input$met) > 0) r[[length(r) + 1]] <- list("metoprolol", as.numeric(input$met), 0, D)
      if (as.numeric(input$dil) > 0) r[[length(r) + 1]] <- list("diltiazem", as.numeric(input$dil), 0, D)
      if (as.numeric(input$dig) > 0) r[[length(r) + 1]] <- list("digoxin", as.numeric(input$dig), 0, D)
      if (input$atr == "apx5") r[[length(r) + 1]] <- list("apixaban", 5, 0, D)
      if (input$atr == "apx25") r[[length(r) + 1]] <- list("apixaban", 2.5, 0, D)
      if (input$atr == "war") r[[length(r) + 1]] <- list("warfarin", input$wdose, 0, D)
      if (input$atr == "asa") r[[length(r) + 1]] <- list("aspirin", 81, 0, D)
      r
    })
  })
  opts <- reactive({ input$run; isolate(list(years = input$years, start = input$start,
                                             cv = if (is.na(input$cv)) NULL else input$cv)) })

  sims <- reactive({
    p <- pars(); o <- opts(); D <- 365 * o$years
    tr <- af_run(p, reg(), days = D, delta = 24, start = o$start, cv_day = o$cv); tr$arm <- "Selected regimen"
    un <- af_run(modifyList(p, list(ABL_T = 1e9)), NULL, days = D, delta = 24, start = o$start); un$arm <- "No therapy"
    out <- rbind(tr, un); out$YEAR <- out$DAY / 365; out
  })
  pk <- reactive({
    o <- opts()
    af_run(pars(), reg(), days = 14, delta = 0.25, start = o$start, cv_day = if (!is.null(o$cv) && o$cv <= 14) o$cv else NULL)
  })
  empty <- function(msg) ggplot() + annotate("text", 0, 0, label = msg) + theme_void()

  ## ---- tab 1 ----
  output$profile_tbl <- renderTable({
    s <- sims()
    s %>% group_by(arm) %>% summarise(
      `AF burden over horizon (%)` = 100 * last(CAF) / last(time),
      `In AF at end (%)` = 100 * last(PAF),
      `Mean HR (bpm)` = mean(HR[DAY > 30]),
      `Stroke/SE (%)` = 100 * (1 - exp(-last(CTE) - last(CICH))),
      `ICH (%)` = last(ICH_cum), `Major bleeding (%)` = last(MB_cum), .groups = "drop")
  }, digits = 2)
  output$profile_paf <- renderPlot({
    ggplot(sims(), aes(YEAR, 100 * PAF, colour = arm)) + geom_line(linewidth = 1) + scale_colour_manual(values = pal) +
      labs(x = "Years", y = "Probability of being in AF (%)", colour = NULL, title = "Rhythm") + theme_af
  })

  ## ---- tab 2 ----
  pkplot <- function(d, cols, labs_, unit, title) {
    long <- do.call(rbind, lapply(seq_along(cols), function(i) data.frame(h = d$time / 24, conc = d[[cols[i]]], drug = labs_[i])))
    long <- long[ave(long$conc, long$drug, FUN = max) > 0, ]
    if (!nrow(long)) return(empty("No drug of this class selected"))
    ggplot(long, aes(h, conc, colour = drug)) + geom_line(linewidth = 0.9) +
      labs(x = "Days", y = unit, colour = NULL, title = title) + theme_af
  }
  output$pk_aad <- renderPlot({
    d <- pk(); d$DRO_mgL <- d$DRO_ngmL / 1000
    pkplot(d, c("AMI_mgL", "SOT_mgL", "DRO_mgL"), c("Amiodarone", "Sotalol", "Dronedarone"), "mg/L", "Antiarrhythmic drugs, first 14 days")
  })
  output$pk_rate <- renderPlot(pkplot(pk(), c("MET_ngmL", "DIL_ngmL", "DIG_ngmL"), c("Metoprolol", "Diltiazem", "Digoxin"), "ng/mL", "Rate-control drugs"))
  output$pk_atr <- renderPlot({
    d <- pk(); d$SW_ngmL <- d$SW_mgL * 1000; d$ASA_ngmL <- d$ASA_mgL * 1000
    pkplot(d, c("APX_ngmL", "SW_ngmL", "ASA_ngmL"), c("Apixaban", "S-warfarin", "Aspirin"), "ng/mL", "Antithrombotics")
  })
  output$pk_tbl <- renderTable({
    d <- pk(); d <- d[d$DAY >= 13, ]
    an <- c(AMI_mgL = "Amiodarone (mg/L)", SOT_mgL = "Sotalol (mg/L)", DRO_ngmL = "Dronedarone (ng/mL)", MET_ngmL = "Metoprolol (ng/mL)",
            DIL_ngmL = "Diltiazem (ng/mL)", DIG_ngmL = "Digoxin (ng/mL)", APX_ngmL = "Apixaban (ng/mL)", SW_mgL = "S-warfarin (mg/L)")
    data.frame(Analyte = unname(an), `Cmax day 13-14` = sapply(names(an), function(k) max(d[[k]])),
               `Ctrough day 13-14` = sapply(names(an), function(k) min(d[[k]])), check.names = FALSE)
  }, digits = 3)

  ## ---- tab 3 ----
  output$rh_paf <- renderPlot({
    d <- sims(); d <- d[d$DAY <= 365, ]
    ggplot(d, aes(DAY, 100 * PAF, colour = arm)) + geom_line(linewidth = 1) + scale_colour_manual(values = pal) +
      labs(x = "Days", y = "%", colour = NULL, title = "Probability of being in AF, first year") + theme_af
  })
  output$rh_srf <- renderPlot({
    d <- sims(); d <- d[d$arm == "Selected regimen", ]
    if (is.null(opts()$cv) && !isTRUE(input$abl)) return(empty("Recurrence-free curve needs a cardioversion day"))
    ggplot(d, aes(DAY, 100 * SRF)) + geom_line(linewidth = 1, colour = pal[2]) +
      labs(x = "Days", y = "%", title = "Free of AF recurrence since cardioversion") + theme_af
  })
  output$rh_erp <- renderPlot({
    ggplot(sims(), aes(YEAR, ERP_ms, colour = arm)) + geom_line(linewidth = 1) + scale_colour_manual(values = pal) +
      labs(x = "Years", y = "ms", colour = NULL, title = "Atrial effective refractory period") + theme_af
  })
  output$rh_si <- renderPlot({
    ggplot(sims(), aes(YEAR, SI_, colour = arm)) + geom_line(linewidth = 1) + scale_colour_manual(values = pal) +
      geom_hline(yintercept = af_par()$SI50, linetype = "dashed") +
      labs(x = "Years", y = "Substrate index", colour = NULL, title = "Substrate index (dashed: 50 % chance a trigger sustains)") + theme_af
  })

  ## ---- tab 4 ----
  output$rc_hr <- renderPlot({
    d <- sims(); d <- d[d$DAY <= 120, ]
    ggplot(d, aes(DAY, HR, colour = arm)) + geom_line(linewidth = 1) + scale_colour_manual(values = pal) +
      geom_hline(yintercept = c(80, 110), linetype = c("dotted", "dashed")) +
      labs(x = "Days", y = "bpm", colour = NULL, title = "Mean heart rate (dashed 110 lenient, dotted 80 strict target)") + theme_af
  })
  output$rc_dose <- renderPlot({
    p <- pars()
    vr <- function(reg) { o <- af_run(p, reg, days = 14, delta = 1, start = "af"); mean(tail(o$VR, 24)) }
    dd <- rbind(data.frame(drug = "Metoprolol", mg = c(25, 50, 100, 200), vr = sapply(c(25, 50, 100, 200), function(m) vr(list(list("metoprolol", m, 0, 20))))),
                data.frame(drug = "Diltiazem", mg = c(120, 180, 240, 360), vr = sapply(c(120, 180, 240, 360), function(m) vr(list(list("diltiazem", m, 0, 20))))),
                data.frame(drug = "Digoxin", mg = c(0.0625, 0.125, 0.25, 0.375), vr = sapply(c(0.0625, 0.125, 0.25, 0.375), function(m) vr(list(list("digoxin", m, 0, 20))))))
    ggplot(dd, aes(mg, vr, colour = drug)) + geom_point() + geom_line() + facet_wrap(~drug, scales = "free_x") +
      labs(x = "Daily dose (mg)", y = "Ventricular rate in AF (bpm)", title = "Dose-response at the AV node (this patient)") + theme_af + theme(legend.position = "none")
  })
  output$rc_tbl <- renderTable({
    s <- sims()
    s %>% filter(DAY > 30) %>% group_by(arm) %>% summarise(`Mean HR` = mean(HR), `Ventricular rate if in AF` = mean(VR),
      `Days with HR < 110 (%)` = 100 * mean(HR < 110), `Days with HR < 80 (%)` = 100 * mean(HR < 80), .groups = "drop")
  }, digits = 1)

  ## ---- tab 5 ----
  output$ce_inr <- renderPlot({
    d <- pk()
    ggplot(d, aes(time / 24)) + geom_line(aes(y = INR, colour = "INR"), linewidth = 0.9) +
      geom_line(aes(y = AXA, colour = "Anti-Xa (IU/mL)"), linewidth = 0.9) + geom_hline(yintercept = c(2, 3), linetype = "dashed") +
      labs(x = "Days", y = NULL, colour = NULL, title = "INR and anti-Xa activity, first 14 days") + theme_af
  })
  output$ce_tg <- renderPlot({
    d <- pk()
    ggplot(d, aes(time / 24, 100 * TG)) + geom_line(linewidth = 0.9, colour = pal[2]) + ylim(0, 100) +
      labs(x = "Days", y = "% of normal", title = "Relative thrombin generation") + theme_af
  })
  cum <- function(var, title) renderPlot({
    d <- sims(); d$v <- if (var == "STK") 100 * (1 - exp(-d$CTE - d$CICH)) else d[[var]]
    ggplot(d, aes(YEAR, v, colour = arm)) + geom_line(linewidth = 1) + scale_colour_manual(values = pal) +
      labs(x = "Years", y = "Cumulative %", colour = NULL, title = title) + theme_af
  })
  output$ce_te <- cum("STK", "Stroke or systemic embolism")
  output$ce_ich <- cum("ICH_cum", "Intracranial haemorrhage")
  output$ce_mb <- cum("MB_cum", "Major bleeding")
  output$ce_tbl <- renderTable({
    s <- sims(); e <- s %>% group_by(arm) %>% summarise(st = 100 * (1 - exp(-last(CTE) - last(CICH))), ic = last(ICH_cum), mb = last(MB_cum), .groups = "drop")
    u <- e[e$arm == "No therapy", ]; t <- e[e$arm == "Selected regimen", ]
    data.frame(Endpoint = c("Stroke/SE (%)", "ICH (%)", "Major bleeding (%)"), `No therapy` = c(u$st, u$ic, u$mb),
               `Selected regimen` = c(t$st, t$ic, t$mb), Difference = c(t$st - u$st, t$ic - u$ic, t$mb - u$mb),
               `NNT / NNH` = c(ifelse(u$st > t$st, 100 / (u$st - t$st), NA), NA, ifelse(t$mb > u$mb, 100 / (t$mb - u$mb), NA)), check.names = FALSE)
  }, digits = 2)

  ## ---- tab 6 ----
  sc <- eventReactive(input$run_sc, af_scenarios(years = 3, delta = 72), ignoreNULL = FALSE)
  output$sc_paf <- renderPlot({
    ggplot(sc(), aes(YEAR, 100 * PAF, colour = scenario)) + geom_line(linewidth = 0.8) +
      labs(x = "Years", y = "%", colour = NULL, title = "Probability of being in AF") + theme_af + guides(colour = guide_legend(ncol = 2))
  })
  output$sc_stk <- renderPlot({
    d <- sc(); d$v <- 100 * (1 - exp(-d$CTE - d$CICH))
    ggplot(d, aes(YEAR, v, colour = scenario)) + geom_line(linewidth = 0.8) +
      labs(x = "Years", y = "%", title = "Cumulative stroke/SE") + theme_af + theme(legend.position = "none")
  })
  output$sc_mb <- renderPlot({
    ggplot(sc(), aes(YEAR, MB_cum, colour = scenario)) + geom_line(linewidth = 0.8) +
      labs(x = "Years", y = "%", title = "Cumulative major bleeding") + theme_af + theme(legend.position = "none")
  })
  output$sc_tbl <- renderTable(af_scenario_summary(sc()), digits = 2)

  ## ---- tab 7 ----
  output$bm_bnp <- renderPlot({
    ggplot(sims(), aes(YEAR, NTPROBNP, colour = arm)) + geom_line(linewidth = 1) + scale_colour_manual(values = pal) +
      labs(x = "Years", y = "pg/mL", colour = NULL, title = "NT-proBNP (illustrative)") + theme_af
  })
  output$bm_qtc <- renderPlot({
    d <- pk()
    ggplot(d, aes(time / 24, QTC)) + geom_line(linewidth = 0.9, colour = pal[2]) + geom_hline(yintercept = 500, linetype = "dashed") +
      labs(x = "Days", y = "ms", title = "QTc, first 14 days (illustrative; dashed 500 ms)") + theme_af
  })
  output$bm_la <- renderPlot({
    d <- sims()
    ggplot(d, aes(YEAR)) + geom_line(aes(y = LAD, colour = arm), linewidth = 1) + scale_colour_manual(values = pal) +
      labs(x = "Years", y = "mm", colour = NULL, title = "Left-atrial diameter") + theme_af
  })
  output$bm_txb <- renderPlot({
    d <- pk()
    ggplot(d, aes(time / 24, TXB2)) + geom_line(linewidth = 0.9, colour = pal[2]) + ylim(0, 100) +
      labs(x = "Days", y = "% of baseline", title = "Platelet COX-1 activity (serum TXB2)") + theme_af
  })
  output$bm_tbl <- renderTable({
    s <- sims()
    s %>% group_by(arm) %>% summarise(`ERP end (ms)` = last(ERP_ms), `LA end (mm)` = last(LAD), `LGE fibrosis end (%)` = 100 * last(FIB),
      `NT-proBNP end` = last(NTPROBNP), `INR mean` = mean(INR[DAY > 30]), `Anti-Xa mean (IU/mL)` = mean(AXA[DAY > 30]), .groups = "drop")
  }, digits = 2)

  ## ---- tab 8 ----
  output$cal_tbl <- renderTable({
    f <- file.path(.af_dir, "af_calibration.csv")
    if (!file.exists(f)) f <- "af_calibration.csv"
    if (!file.exists(f)) return(data.frame(note = "Run Rscript af_mrgsolve_model.R to create af_calibration.csv"))
    read.csv(f)
  }, digits = 3)
}

shinyApp(ui, server)
