# =============================================================================
# Acute Myocardial Infarction (STEMI) QSP — Shiny dashboard, version 2.0
# =============================================================================
# The app sources ami_mrgsolve_model.R, so the dashboard and the validation
# script run exactly the same ODE model (91 states, hours from occlusion).
#   Run with:  Rscript -e 'shiny::runApp("acute-myocardial-infarction/ami_shiny_app.R")'
# Packages: shiny, mrgsolve, dplyr, tidyr, ggplot2 (nothing else).
# =============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(mrgsolve)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

.ami_dir <- if (file.exists("ami_mrgsolve_model.R")) "." else "acute-myocardial-infarction"
source(file.path(.ami_dir, "ami_mrgsolve_model.R"), local = FALSE)
MOD <- ami_load()
CAL_FILE <- file.path(.ami_dir, "ami_calibration.csv")

theme_set(theme_bw(base_size = 13))
day_axis <- function(p, tend_h) {
  if (tend_h > 24 * 7) {
    step <- if (tend_h > 24 * 120) 30 else if (tend_h > 24 * 40) 14 else 7
    p + scale_x_continuous("Days from symptom onset", breaks = seq(0, tend_h, 24 * step), labels = function(x) x / 24)
  }
  else p + labs(x = "Hours from symptom onset")
}

# ---- build a run from UI inputs ---------------------------------------------
ui_regimen <- function(inp) {
  t_rep <- inp$t_rep
  par <- list(AAR = inp$aar, COLL = inp$coll, PRECOND = as.numeric(inp$precond),
              REMS = inp$rems, CLOTR = inp$clotr, THRG = inp$thrg)
  reg <- list()
  t_first <- if (inp$strategy == "lysis") t_rep - 0.1 else t_rep - 0.5
  t_first <- max(0.25, t_first)
  if ("asa" %in% inp$antithr) par$T_ASA <- t_first
  if ("hep" %in% inp$antithr) par$T_HEP <- t_first
  if ("tic" %in% inp$antithr) reg$tic <- t_first
  if (inp$strategy == "pci") par$T_PCI <- t_rep
  if (inp$strategy == "lysis") {
    reg$lyt <- t_rep
    if (isTRUE(inp$rescue)) par$T_PCI <- t_rep + 24
  }
  if ("met_iv" %in% inp$protect) reg$met_iv <- max(0.2, t_rep - 0.6)
  if ("csa" %in% inp$protect) reg$csa <- max(0.2, t_rep - 0.1)
  if ("colc" %in% inp$protect) reg$colc <- t_rep + 0.5
  if ("ank" %in% inp$protect) reg$ank <- t_rep + 1
  g0 <- inp$gdmt_start
  if ("bb" %in% inp$gdmt) reg$met_po <- g0
  if ("acei" %in% inp$gdmt) reg$ram <- g0
  if ("mra" %in% inp$gdmt) reg$epl <- g0 + 48
  if ("sglt2" %in% inp$gdmt) reg$emp <- g0
  list(par = par, reg = reg)
}

run_ui <- function(inp, tend_h) {
  r <- ui_regimen(inp)
  ami_run(MOD, r$par, r$reg, tend = tend_h, tnk_mg = inp$tnk, delta = 24)
}

ui <- fluidPage(
  tags$head(tags$style(HTML("
    .well { padding: 10px; } h4 { margin-top: 6px; }
    .kpi { display:inline-block; min-width:150px; margin:4px; padding:8px 10px; border:1px solid #ccd;
           border-radius:6px; background:#f7f8fb; }
    .kpi b { font-size: 20px; display:block; }"))),
  titlePanel("Acute myocardial infarction (STEMI) — QSP model v2"),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Patient and lesion"),
      sliderInput("aar", "Area at risk (fraction of LV)", 0.08, 0.55, 0.35, 0.01),
      sliderInput("coll", "Collateral flow (fraction of normal)", 0, 0.25, 0.10, 0.01),
      checkboxInput("precond", "Pre-infarction angina (preconditioned)", FALSE),
      sliderInput("rems", "Remodelling susceptibility (x typical)", 0.3, 3, 1, 0.1),
      h4("Reperfusion"),
      radioButtons("strategy", NULL, c("Primary PCI" = "pci", "Fibrinolysis (tenecteplase)" = "lysis",
                                       "No reperfusion" = "none"), selected = "pci"),
      sliderInput("t_rep", "Symptom onset to reperfusion / lytic (h)", 0.5, 12, 3, 0.25),
      conditionalPanel("input.strategy == 'lysis'",
        sliderInput("tnk", "Tenecteplase dose (mg)", 20, 50, 40, 5),
        sliderInput("clotr", "Clot lysability (x typical)", 0.1, 4, 1, 0.1),
        checkboxInput("rescue", "Routine PCI at 24 h after lysis", TRUE)),
      conditionalPanel("input.strategy != 'lysis'", sliderInput("thrg", "Plaque thrombogenicity (x typical)", 0.2, 3, 1, 0.1)),
      checkboxGroupInput("antithr", "Antithrombotics", c("Aspirin" = "asa", "Heparin (48 h)" = "hep", "Ticagrelor" = "tic"),
                         selected = c("asa", "hep", "tic")),
      checkboxGroupInput("protect", "Adjunctive / cardioprotection",
                         c("IV metoprolol 15 mg before reperfusion" = "met_iv", "Cyclosporine 2.5 mg/kg at reperfusion" = "csa",
                           "Colchicine 0.5 mg daily" = "colc", "Anakinra 100 mg daily x 14 d" = "ank")),
      checkboxGroupInput("gdmt", "Secondary prevention (GDMT)",
                         c("Metoprolol 50 mg bid" = "bb", "Ramipril (titrated to 5 mg bid)" = "acei",
                           "Eplerenone" = "mra", "Empagliflozin 10 mg" = "sglt2"),
                         selected = c("bb", "acei", "mra", "sglt2")),
      sliderInput("gdmt_start", "GDMT start (h)", 12, 240, 24, 12),
      sliderInput("horizon", "Follow-up (days)", 7, 365, 180, 1)
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("Patient profile", br(), uiOutput("kpis"), plotOutput("p_overview", height = 420),
                 helpText("Thrombus regrowth, lysis and reperfusion are simulated; numbers are model outputs, not data.")),
        tabPanel("PK", br(), plotOutput("p_pk", height = 420), plotOutput("p_pd", height = 300)),
        tabPanel("Wavefront", br(), plotOutput("p_wave", height = 360), plotOutput("p_isplit", height = 300)),
        tabPanel("Coronary & MVO", br(), plotOutput("p_cor", height = 420)),
        tabPanel("Inflammation & healing", br(), plotOutput("p_infl", height = 460)),
        tabPanel("Remodelling (PD key)", br(), plotOutput("p_remod", height = 460), plotOutput("p_nh", height = 300)),
        tabPanel("Clinical endpoints", br(), tableOutput("t_end"),
                 helpText("Ranges are the calibration targets used in ami_validate(); see ami_validation_report.md.")),
        tabPanel("Scenario comparison", br(),
                 actionButton("run_sc", "Run the eight reference scenarios"), br(), br(),
                 tableOutput("t_sc"), plotOutput("p_sc", height = 380)),
        tabPanel("Biomarkers", br(), plotOutput("p_bio", height = 460)),
        tabPanel("Salvage curve", br(),
                 helpText("Same patient, reperfusion time swept from 0.5 to 12 h (primary PCI)."),
                 actionButton("run_sw", "Run sweep"), plotOutput("p_sw", height = 420)),
        tabPanel("Calibration", br(), tableOutput("t_cal"))
      )
    )
  )
)

server <- function(input, output, session) {
  tend <- reactive(24 * input$horizon)
  sim <- reactive({
    validate(need(input$t_rep < 24 * input$horizon, "Follow-up must exceed reperfusion time"))
    run_ui(reactiveValuesToList(input), tend())
  })
  met <- reactive(ami_metrics(sim()))

  output$kpis <- renderUI({
    m <- met(); o <- sim()
    k <- function(lbl, v) div(class = "kpi", span(lbl), tags$b(v))
    tagList(
      k("Infarct size", sprintf("%.1f %% LV", m$IS)), k("Salvage index", sprintf("%.0f %%", m$MSI)),
      k("MVO day 3", sprintf("%.2f %% LV", m$MVO_d3)), k("Peak cTnI", sprintf("%.0f ng/mL", m$TnI_peak)),
      k("EF day 3 / end", sprintf("%.0f / %.0f %%", m$EF_d3, m$EF_end)),
      k("EDV change", sprintf("%+.0f %%", 100 * (m$EDV_end / m$EDV_d3 - 1))),
      k("NT-proBNP end", sprintf("%.0f pg/mL", m$BNP_end)))
  })
  output$p_overview <- renderPlot({
    o <- sim() %>% select(time, `Infarct size (% LV)` = IS, `Patency (%)` = PATENCY, `EF (%)` = EF,
                          `EDV (mL)` = EDV) %>% pivot_longer(-time)
    day_axis(ggplot(o, aes(time, value)) + geom_line(linewidth = 1, colour = "#2b5d9c") +
               facet_wrap(~name, scales = "free_y") + labs(y = NULL), tend())
  })
  output$p_pk <- renderPlot({
    o <- sim() %>% filter(time <= 72) %>%
      select(time, `Tenecteplase (ng/mL)` = C_TNK, `Ticagrelor (ng/mL)` = C_TIC, `Metoprolol (ng/mL)` = C_MET,
             `Ramiprilat (ng/mL)` = C_RAM, `Eplerenone (ng/mL)` = C_EPL, `Empagliflozin (nmol/L)` = C_EMP,
             `Colchicine (ng/mL)` = C_COL, `Anakinra (ng/mL)` = C_ANK, `Cyclosporine (ng/mL)` = C_CSA) %>%
      pivot_longer(-time) %>% group_by(name) %>% filter(max(value) > 0) %>% ungroup()
    validate(need(nrow(o) > 0, "No drug with PK selected"))
    ggplot(o, aes(time, value)) + geom_line(colour = "#7a3b8f") + facet_wrap(~name, scales = "free_y") +
      labs(x = "Hours (first 3 days)", y = NULL)
  })
  output$p_pd <- renderPlot({
    o <- sim() %>% filter(time <= 72) %>%
      select(time, `Platelet inhibition` = PLTINH, `Beta-1 blockade` = BB, `ACE inhibition` = ACEI,
             `MR blockade` = MRA, `SGLT2 effect` = SGLT, `IL-1 blockade` = IL1BLK, `mPTP inhibition` = MPTPBLK) %>%
      pivot_longer(-time)
    ggplot(o, aes(time, value, colour = name)) + geom_line() + labs(x = "Hours", y = "Effect (%)", colour = NULL)
  })
  output$p_wave <- renderPlot({
    o <- sim() %>% filter(time <= 72) %>% select(time, `Subendocardium (L1)` = NECRO1, `Mid-wall (L3)` = NECRO3,
                                                 `Subepicardium (L5)` = NECRO5) %>% pivot_longer(-time)
    ggplot(o, aes(time, value, colour = name)) + geom_line(linewidth = 1) +
      geom_vline(xintercept = input$t_rep, linetype = 2) +
      labs(x = "Hours", y = "Necrosis (% of layer)", colour = NULL, title = "Transmural wavefront")
  })
  output$p_isplit <- renderPlot({
    o <- sim() %>% filter(time <= 72) %>% select(time, Ischaemic = IS_ISCH, Reperfusion = IS_REP) %>% pivot_longer(-time)
    ggplot(o, aes(time, value, fill = name)) + geom_area(alpha = 0.7) +
      labs(x = "Hours", y = "Infarct size (% LV)", fill = "Necrosis")
  })
  output$p_cor <- renderPlot({
    o <- sim() %>% filter(time <= min(tend(), 24 * 7)) %>%
      select(time, `Antegrade patency (%)` = PATENCY, `Fibrinogen (% normal)` = FIBX, `MVO (% LV)` = MVO_LV,
             `Stunning (%)` = STUNPCT) %>% pivot_longer(-time)
    ggplot(o, aes(time, value)) + geom_line(colour = "#b03a2e", linewidth = 1) + facet_wrap(~name, scales = "free_y") +
      labs(x = "Hours (first week)", y = NULL)
  })
  output$p_infl <- renderPlot({
    o <- sim() %>% filter(time <= min(tend(), 24 * 42)) %>%
      select(time, `IL-6 (pg/mL)` = IL6X, `CRP (mg/L)` = CRPX, `Scar strength (0-1)` = SCAR,
             `Contractile capacity` = CONTR) %>% pivot_longer(-time)
    ggplot(o, aes(time / 24, value)) + geom_line(colour = "#1e8449", linewidth = 1) + facet_wrap(~name, scales = "free_y") +
      labs(x = "Days", y = NULL)
  })
  output$p_remod <- renderPlot({
    o <- sim() %>% select(time, `EDV (mL)` = EDV, `ESV (mL)` = ESV, `EF (%)` = EF, `Filling pressure (mmHg)` = PED,
                          `Wall stress (x normal)` = WS, `Systolic BP (mmHg)` = SBP) %>% pivot_longer(-time)
    day_axis(ggplot(o, aes(time, value)) + geom_line(colour = "#2b5d9c", linewidth = 1) +
               facet_wrap(~name, scales = "free_y", ncol = 3) + labs(y = NULL), tend())
  })
  output$p_nh <- renderPlot({
    o <- sim() %>% select(time, Sympathetic = NEX, `Angiotensin II` = ANGX, Aldosterone = ALDX, `Plasma volume` = VOLX) %>%
      pivot_longer(-time)
    day_axis(ggplot(o, aes(time, value, colour = name)) + geom_line(linewidth = 1) +
               geom_hline(yintercept = 1, linetype = 3) + labs(y = "x normal", colour = NULL), tend())
  })
  output$t_end <- renderTable({
    m <- met()
    data.frame(
      Endpoint = c("Infarct size, day 4 (% LV)", "Myocardial salvage index (%)", "MVO, day 3 (% LV)",
                   "Reperfusion share of infarct (%)", "Peak cTnI (ng/mL) / time (h)", "Peak CK-MB (ng/mL) / time (h)",
                   "CRP AUC 0-14 d (mg*day/L)", "EF day 3 (%)", "EF end (%)", "EDV day 3 (mL)", "EDV end (mL)",
                   "NT-proBNP day 2 (pg/mL)", "NT-proBNP end (pg/mL)"),
      Model = c(sprintf("%.1f", m$IS), sprintf("%.0f", m$MSI), sprintf("%.2f", m$MVO_d3), sprintf("%.0f", m$RPFRAC),
                sprintf("%.0f / %.0f", m$TnI_peak, m$TnI_tpeak), sprintf("%.0f / %.0f", m$CK_peak, m$CK_tpeak),
                sprintf("%.0f", m$CRP_AUC14), sprintf("%.1f", m$EF_d3), sprintf("%.1f", m$EF_end),
                sprintf("%.0f", m$EDV_d3), sprintf("%.0f", m$EDV_end), sprintf("%.0f", m$BNP_d2), sprintf("%.0f", m$BNP_end)),
      `Reference (typical STEMI)` = c("12-26 (anterior, PCI 3 h)", "30-75 (<=90 min) ... 0-30 (>6 h)", "0.4-5",
                                      "-", "peak 8-24 h if reperfused", "peak 7-20 h if reperfused", "131-394 (VCU-ART3)",
                                      "43-56", "+1 to +8 vs day 3", "-", "-6 to +10 % vs day 3 on GDMT", "400-3000", "-"),
      check.names = FALSE)
  })
  sc <- eventReactive(input$run_sc, {
    withProgress(message = "Simulating scenarios", value = 0, {
      res <- lapply(names(ami_scenarios), function(k) {
        incProgress(1 / length(ami_scenarios))
        o <- ami_scenario(MOD, k, tend = 24 * 180, delta = 24)
        list(m = cbind(Scenario = k, Description = ami_scenarios[[k]]$label, ami_metrics(o)),
             o = transform(o[, c("time", "EF", "EDV", "IS")], Scenario = k))
      })
      list(m = do.call(rbind, lapply(res, `[[`, "m")), o = do.call(rbind, lapply(res, `[[`, "o")))
    })
  })
  output$t_sc <- renderTable({
    s <- sc()$m
    data.frame(s[, c("Scenario", "Description")], IS = round(s$IS, 1), MVO = round(s$MVO_d3, 2),
               `TnI peak` = round(s$TnI_peak), `EF d3` = round(s$EF_d3, 1), `EF 6 mo` = round(s$EF_end, 1),
               `EDV d3` = round(s$EDV_d3), `EDV 6 mo` = round(s$EDV_end), `NT-proBNP 6 mo` = round(s$BNP_end),
               check.names = FALSE)
  })
  output$p_sc <- renderPlot({
    o <- sc()$o %>% pivot_longer(c(EF, EDV))
    ggplot(o, aes(time / 24, value, colour = Scenario)) + geom_line() + facet_wrap(~name, scales = "free_y") +
      labs(x = "Days", y = NULL)
  })
  output$p_bio <- renderPlot({
    o <- sim() %>% filter(time <= min(tend(), 24 * 14)) %>%
      select(time, `cTnI (ng/mL)` = CTNI, `CK-MB (ng/mL)` = CKMBP, `NT-proBNP (pg/mL)` = NTPROBNP, `CRP (mg/L)` = CRPX) %>%
      pivot_longer(-time)
    ggplot(o, aes(time / 24, value)) + geom_line(colour = "#ca6f1e", linewidth = 1) + facet_wrap(~name, scales = "free_y") +
      labs(x = "Days", y = NULL)
  })
  sw <- eventReactive(input$run_sw, {
    tp <- c(0.5, 0.75, 1, 1.5, 2, 3, 4, 6, 8, 12)
    withProgress(message = "Sweeping reperfusion time", value = 0, {
      do.call(rbind, lapply(tp, function(t) {
        incProgress(1 / length(tp))
        o <- ami_run(MOD, list(AAR = input$aar, COLL = input$coll, T_PCI = t, T_ASA = max(0.25, t - 0.5),
                               T_HEP = max(0.25, t - 0.5)), list(tic = max(0.25, t - 0.5)), tend = 96,
                     tgrid = seq(0, 96, 0.25))
        data.frame(t = t, IS = o$IS[o$time == 96], MSI = o$MSI[o$time == 96], MVO = o$MVO_LV[o$time == 72])
      }))
    })
  })
  output$p_sw <- renderPlot({
    d <- sw() %>% pivot_longer(-t)
    ggplot(d, aes(t, value)) + geom_line() + geom_point() + facet_wrap(~name, scales = "free_y") +
      labs(x = "Symptom onset to reperfusion (h)", y = NULL)
  })
  output$t_cal <- renderTable({
    validate(need(file.exists(CAL_FILE), "Run Rscript ami_mrgsolve_model.R to create ami_calibration.csv"))
    d <- read.csv(CAL_FILE)
    d$pass <- ifelse(d$pass, "yes", "MISS")
    d
  })
}

shinyApp(ui, server)
