# =============================================================================
# Acute Pancreatitis QSP — Shiny dashboard, version 2.0
# =============================================================================
# The app sources ap_mrgsolve_model.R, so the dashboard and the validation
# script run exactly the same ODE model (42 states, hours from the insult).
#   Run with:  Rscript -e 'shiny::runApp("acute-pancreatitis/ap_shiny_app.R")'
# Packages: shiny, mrgsolve, dplyr, tidyr, ggplot2 (nothing else).
# =============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(mrgsolve)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

.ap_dir <- if (file.exists("ap_mrgsolve_model.R")) "." else "acute-pancreatitis"
source(file.path(.ap_dir, "ap_mrgsolve_model.R"), local = FALSE)
MOD <- ap_load()
CAL_FILE <- file.path(.ap_dir, "ap_calibration.csv")

theme_set(theme_bw(base_size = 13))
time_axis <- function(p, tend_h) {
  if (tend_h > 24 * 4) p + scale_x_continuous("Days from insult", breaks = seq(0, tend_h, 24 * ifelse(tend_h > 24 * 21, 7, 2)),
                                              labels = function(x) x / 24)
  else p + labs(x = "Hours from insult")
}

# ---- etiology presets ------------------------------------------------------
ETIO <- list(
  gallstone = list(KINS = 0.058, TGI = 150, TGB = 150, T_INS = 0),
  alcohol   = list(KINS = 0.035, TGI = 250, TGB = 200, T_INS = 0),
  htg       = list(KINS = 0.058, TGI = 3000, TGB = 400, T_INS = 0),
  ercp      = list(KINS = 0.35, TGI = 150, TGB = 150, T_INS = 1)
)

ui_par <- function(inp) {
  fl <- switch(inp$fluid, moderate = AP_FLUIDS$moderate, aggressive = AP_FLUIDS$aggressive,
               minimal = AP_FLUIDS$minimal,
               custom = list(BOLUS = inp$bolus, FLR = inp$flr, FLDUR = 48, FLR2 = inp$flr, T_ORAL = 72))
  p <- modifyList(ETIO[[inp$etio]], fl)
  p <- modifyList(p, list(
    INS0 = if (inp$etio == "htg") inp$ins * 0.2 else inp$ins,
    SNEC = inp$snec, SMAC = inp$smac, AGE = inp$age, WT = inp$wt, HCT0 = inp$hct0 / 100,
    FTYPE = as.numeric(inp$ftype == "ns"), T_ADM = if (inp$etio == "ercp") 1 else inp$tadm,
    T_EN = switch(inp$nutr, oral72 = 72, early24 = 24, tpn = 1e6),
    SCMODE = as.numeric(inp$sc), INSULIN = as.numeric(inp$insulin),
    T_PLEX = if (isTRUE(inp$plex)) inp$tadm + 2 else 1e6,
    T_ERCP = if (isTRUE(inp$ercp_urgent)) inp$tadm + 18 else 1e6,
    PRSS1 = as.numeric(inp$prss1), SPINK1 = as.numeric(inp$spink1),
    KSEED0 = 0.0015 * inp$seedx
  ))
  if (inp$etio == "ercp") p$T_ORAL <- 24
  p
}
ui_reg <- function(inp) {
  t0 <- if (inp$etio == "ercp") 0.5 else inp$tadm
  reg <- list()
  for (d in inp$drugs) reg[[d]] <- switch(d, ind = t0, naf = max(0, t0 - 0.5), uli = t0, gab = t0, mer = 72, t0)
  reg
}

ui <- fluidPage(
  titlePanel("Acute Pancreatitis QSP model v2 — trypsin, acinar necrosis, SIRS, organ failure, infected necrosis"),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Patient"),
      selectInput("etio", "Aetiology", c("Gallstone" = "gallstone", "Alcohol" = "alcohol",
                                          "Hypertriglyceridaemia (TG 3000 mg/dL)" = "htg", "Post-ERCP" = "ercp")),
      sliderInput("ins", "Insult intensity (a.u.)", 0.05, 2, 0.6, 0.05),
      sliderInput("snec", "Necrosis susceptibility (x)", 0.3, 3, 1, 0.1),
      sliderInput("smac", "Inflammatory responsiveness (x)", 0.5, 2, 1, 0.05),
      sliderInput("age", "Age (years)", 18, 95, 55), sliderInput("wt", "Weight (kg)", 40, 140, 70),
      sliderInput("hct0", "Pre-illness haematocrit (%)", 32, 52, 42),
      checkboxInput("prss1", "PRSS1 gain-of-function", FALSE), checkboxInput("spink1", "SPINK1 N34S", FALSE),
      h4("Supportive care"),
      sliderInput("tadm", "Admission (h after onset)", 2, 48, 6),
      selectInput("fluid", "Fluid regimen", c("Moderate 1.5 mL/kg/h (WATERFALL)" = "moderate",
                                               "Aggressive 20 mL/kg + 3 mL/kg/h" = "aggressive",
                                               "Minimal 1 mL/kg/h" = "minimal", "Custom" = "custom")),
      conditionalPanel("input.fluid == 'custom'", sliderInput("flr", "Infusion (mL/kg/h)", 0.5, 6, 2, 0.5),
                       sliderInput("bolus", "Bolus (mL/kg)", 0, 30, 0, 5)),
      radioButtons("ftype", "Fluid type", c("Lactated Ringer" = "lr", "0.9% saline" = "ns"), inline = TRUE),
      selectInput("nutr", "Nutrition", c("Oral diet at 72 h" = "oral72", "Early tube feeding 24 h" = "early24",
                                          "Parenteral only" = "tpn")),
      selectInput("sc", "Infected necrosis management", c("Antibiotics + step-up drainage" = 1,
                                                          "Primary open necrosectomy" = 2, "None" = 0)),
      sliderInput("seedx", "Necrosis seeding risk (x)", 0, 5, 1, 0.5),
      checkboxInput("ercp_urgent", "Urgent ERCP 18 h after admission", FALSE),
      checkboxInput("insulin", "Insulin infusion (HTG)", FALSE), checkboxInput("plex", "Plasma exchange (HTG)", FALSE),
      h4("Drugs"),
      checkboxGroupInput("drugs", NULL, c("Indomethacin 100 mg PR" = "ind", "Octreotide 100 ug SC q8h x7 d" = "oct",
                                          "Gabexate 1 g / 13 h" = "gab", "Nafamostat 20 mg / 24 h" = "naf",
                                          "Ulinastatin 150,000 U" = "uli", "Meropenem 1 g q8h from day 3" = "mer",
                                          "Anakinra 100 mg SC x7 d (exploratory)" = "akr", "Fentanyl 25 ug/h" = "fen"),
                         selected = "fen"),
      sliderInput("days", "Horizon (days)", 2, 60, 30),
      actionButton("go", "Simulate", class = "btn-primary")
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("Patient profile", br(), uiOutput("kpis"), plotOutput("p_overview", height = 420)),
        tabPanel("PK", br(), plotOutput("p_pk", height = 460)),
        tabPanel("Acinar injury (PD key)", br(), plotOutput("p_acinar", height = 300), plotOutput("p_cyto", height = 320)),
        tabPanel("Circulation & organs", br(), plotOutput("p_circ", height = 460), plotOutput("p_marshall", height = 240)),
        tabPanel("Clinical endpoints", br(), tableOutput("t_end"), plotOutput("p_inf", height = 300)),
        tabPanel("Scenario comparison", br(),
                 checkboxGroupInput("scen", NULL, setNames(names(ap_scenarios), sapply(ap_scenarios, `[[`, "label")),
                                    selected = c("S2", "S3", "S5", "S7", "S8")),
                 actionButton("go_scen", "Run scenarios"), br(), br(),
                 tableOutput("t_scen"), plotOutput("p_scen", height = 380)),
        tabPanel("Biomarkers", br(), plotOutput("p_bio", height = 520)),
        tabPanel("Virtual population", br(),
                 fluidRow(column(4, sliderInput("vp_n", "Patients", 50, 400, 150, 50)),
                          column(4, sliderInput("vp_med", "Median insult", 0.1, 0.8, 0.22, 0.02)),
                          column(4, br(), actionButton("go_vp", "Run population"))),
                 tableOutput("t_vp"), plotOutput("p_vp", height = 320)),
        tabPanel("Calibration", br(), p("Targets, model values and sources written by ap_validate() (Rscript ap_mrgsolve_model.R)."),
                 tableOutput("t_cal"))
      )
    )
  )
)

server <- function(input, output, session) {
  sim <- eventReactive(input$go, {
    tend <- input$days * 24
    o <- ap_run(MOD, ui_par(input), ui_reg(input), tend = tend, delta = if (tend > 24 * 10) 1 else 0.25)
    list(o = o, tend = tend, m = ap_metrics(o))
  }, ignoreNULL = FALSE)

  output$kpis <- renderUI({
    s <- sim(); m <- s$m
    box <- function(t, v) column(2, div(style = "background:#f4f6f8;border-radius:6px;padding:8px;margin-bottom:8px;",
                                        div(style = "font-size:12px;color:#555;", t), div(style = "font-size:20px;font-weight:600;", v)))
    fluidRow(box("Revised Atlanta", m$SEVERITY), box("Peak necrosis", sprintf("%.0f %%", 100 * m$NEC_MAX)),
             box("CRP at 48 h", sprintf("%.0f mg/L", m$CRP_48)), box("Peak lipase", sprintf("%.0f U/L", m$LIP_MAX)),
             box("Infected necrosis", if (m$INFNEC) sprintf("day %.0f", m$T_INFNEC_d) else "no"),
             box("Mortality risk", sprintf("%.1f %%", 100 * m$MORT)))
  })
  output$p_overview <- renderPlot({
    s <- sim()
    d <- s$o %>% transmute(time, `Necrosis (%)` = 100 * NEC, `Injured acini (%)` = 100 * INJ, `IL-6 (pg/mL)` = IL6,
                           `CRP (mg/L)` = CRP, `MAP (mmHg)` = MAPo, `Survival (%)` = 100 * SURV) %>%
      pivot_longer(-time)
    time_axis(ggplot(d, aes(time, value)) + geom_line(colour = "#1f5a99", linewidth = 0.9) +
                facet_wrap(~name, scales = "free_y", ncol = 3) + labs(y = NULL), s$tend)
  })
  output$p_pk <- renderPlot({
    s <- sim()
    d <- s$o %>% transmute(time, `Indomethacin (mg/L)` = Cind, `Octreotide (ng/mL)` = Coct, `Gabexate (mg/L)` = Cgab,
                           `Nafamostat (mg/L)` = Cnaf, `Ulinastatin (U/L)` = Culi, `Meropenem (mg/L)` = Cmer,
                           `Anakinra (mg/L)` = Cakr, `Fentanyl (ng/mL)` = Cfen) %>%
      pivot_longer(-time) %>% group_by(name) %>% filter(max(value) > 0) %>% ungroup()
    validate(need(nrow(d) > 0, "No drug selected."))
    time_axis(ggplot(d, aes(time, value)) + geom_line(colour = "#7a3e9d") + facet_wrap(~name, scales = "free_y") +
                labs(y = "Plasma concentration"), s$tend)
  })
  output$p_acinar <- renderPlot({
    s <- sim()
    d <- s$o %>% transmute(time, `Insult` = INS, `Intra-acinar trypsin` = TRYP, `Injured acini (fraction)` = INJ,
                           `Necrosis (fraction)` = NEC, `Neutrophil infiltrate` = NEUT, `DAMP` = DAMP) %>% pivot_longer(-time)
    time_axis(ggplot(d, aes(time, value)) + geom_line(colour = "#b5452b") + facet_wrap(~name, scales = "free_y", ncol = 3) +
                labs(y = NULL), s$tend)
  })
  output$p_cyto <- renderPlot({
    s <- sim()
    d <- s$o %>% transmute(time, `TNF-a` = TNF, `IL-1b` = IL1, `IL-6` = IL6, `IL-10` = IL10) %>% pivot_longer(-time)
    time_axis(ggplot(d, aes(time, value, colour = name)) + geom_line(linewidth = 0.9) + scale_y_log10() +
                labs(y = "pg/mL (log)", colour = NULL), s$tend)
  })
  output$p_circ <- renderPlot({
    s <- sim()
    d <- s$o %>% transmute(time, `Plasma volume (L)` = VP, `Interstitial excess (L)` = ExcessISF, `Haematocrit (%)` = Hct,
                           `MAP (mmHg)` = MAPo, `PaO2/FiO2` = PFo, `Creatinine (mg/dL)` = CREA, `BUN (mg/dL)` = BUN,
                           `Cumulative IV fluid (L)` = CUMFL, `Gut-barrier failure` = GUT) %>% pivot_longer(-time)
    time_axis(ggplot(d, aes(time, value)) + geom_line(colour = "#1f7a5a") + facet_wrap(~name, scales = "free_y", ncol = 3) +
                labs(y = NULL), s$tend)
  })
  output$p_marshall <- renderPlot({
    s <- sim()
    d <- s$o %>% select(time, Respiratory = M_RESP, Renal = M_REN, Cardiovascular = M_CV) %>% pivot_longer(-time)
    time_axis(ggplot(d, aes(time, value, colour = name)) + geom_step(linewidth = 0.9) +
                geom_hline(yintercept = 2, linetype = 2) + labs(y = "Modified Marshall score", colour = NULL), s$tend)
  })
  output$t_end <- renderTable({
    m <- sim()$m
    data.frame(Endpoint = c("Revised Atlanta severity", "Organ failure (any)", "Persistent organ failure >48 h", "Multiple organ failure",
                            "Necrotising (>= 5 % necrosis)", "Peak necrosis (%)", "Infected necrosis", "Day infected necrosis diagnosed",
                            "Peak interstitial excess (L, first 96 h)", "Pain score at 24 h (0-10)", "Cumulative mortality risk (%)"),
               Value = c(m$SEVERITY, m$OF, m$POF, m$MOF, m$NECROTISING, sprintf("%.1f", 100 * m$NEC_MAX), m$INFNEC,
                         ifelse(is.na(m$T_INFNEC_d), "-", sprintf("%.1f", m$T_INFNEC_d)), sprintf("%.2f", m$FLUID_OVERLOAD),
                         sprintf("%.1f", m$PAIN_24), sprintf("%.1f", 100 * m$MORT)))
  })
  output$p_inf <- renderPlot({
    s <- sim()
    d <- s$o %>% transmute(time, `Bacterial load of necrosis` = BAC, `Necrosis maturation` = MAT,
                           `Monocyte HLA-DR loss` = HLA, `Gut-barrier failure` = GUT) %>% pivot_longer(-time)
    time_axis(ggplot(d, aes(time, value, colour = name)) + geom_line(linewidth = 0.9) +
                geom_hline(yintercept = 0.3, linetype = 3) + labs(y = "0-1", colour = NULL), s$tend)
  })
  scen <- eventReactive(input$go_scen, {
    validate(need(length(input$scen) > 0, "Select at least one scenario."))
    bind_rows(lapply(input$scen, function(k) { o <- ap_scenario(MOD, k, tend = 24 * 45); o$scenario <- k; o }))
  })
  output$t_scen <- renderTable({
    d <- scen()
    bind_rows(lapply(split(d, d$scenario), function(o) { m <- ap_metrics(o)
      data.frame(Scenario = o$scenario[1], Description = ap_scenarios[[o$scenario[1]]]$label, Severity = m$SEVERITY,
                 `Necrosis %` = round(100 * m$NEC_MAX, 1), `CRP 48 h` = round(m$CRP_48), `Infected necrosis` = m$INFNEC,
                 `Mortality %` = round(100 * m$MORT, 1), check.names = FALSE) }))
  })
  output$p_scen <- renderPlot({
    d <- scen() %>% transmute(time, scenario, `Necrosis (%)` = 100 * NEC, `IL-6 (pg/mL)` = IL6, `MAP (mmHg)` = MAPo,
                              `Survival (%)` = 100 * SURV) %>% pivot_longer(-c(time, scenario))
    time_axis(ggplot(d, aes(time, value, colour = scenario)) + geom_line() + facet_wrap(~name, scales = "free_y") +
                labs(y = NULL), 24 * 45)
  })
  output$p_bio <- renderPlot({
    s <- sim()
    d <- s$o %>% transmute(time, `Lipase (U/L; ULN 60)` = LIP, `Amylase (U/L; ULN 100)` = AMY, `CRP (mg/L)` = CRP,
                           `IL-6 (pg/mL)` = IL6, `BUN (mg/dL)` = BUN, `Haematocrit (%)` = Hct,
                           `Triglyceride (mg/dL)` = TG, `Pain score (0-10)` = PAIN) %>% pivot_longer(-time)
    ref <- data.frame(name = c("Lipase (U/L; ULN 60)", "Amylase (U/L; ULN 100)", "CRP (mg/L)", "Haematocrit (%)"),
                      y = c(180, 300, 150, 44))
    time_axis(ggplot(d, aes(time, value)) + geom_line(colour = "#1f5a99") +
                geom_hline(data = ref, aes(yintercept = y), linetype = 2, colour = "grey50") +
                facet_wrap(~name, scales = "free_y", ncol = 3) + labs(y = NULL, caption = "Dashed: 3x ULN, CRP 150 mg/L, Hct 44 %"), s$tend)
  })
  vp <- eventReactive(input$go_vp, {
    id <- ap_vpop(input$vp_n, seed = 7, ins_med = input$vp_med)
    s <- ap_run_pop(MOD, id, par = ui_par(input)[setdiff(names(ui_par(input)), c("INS0", "SNEC", "SMAC", "AGE", "HCT0"))],
                    reg = ui_reg(input), tend = 24 * 45)
    s[s$LIP_MAX >= 180, ]
  })
  output$t_vp <- renderTable({
    s <- vp(); x <- ap_pop_summary(s)
    data.frame(Measure = c("Diagnosed AP (n)", "Mild", "Moderately severe", "Severe", "Necrotising", "Infected necrosis", "Mortality"),
               Value = c(x$n, sprintf("%.1f %%", 100 * c(x$mild, x$msap, x$sap, x$necrotising, x$infnec, x$mortality))))
  })
  output$p_vp <- renderPlot({
    s <- vp()
    ggplot(s, aes(CRP_48, fill = SEVERITY)) + geom_histogram(bins = 30, colour = "white") +
      geom_vline(xintercept = 150, linetype = 2) + labs(x = "CRP at 48 h (mg/L)", y = "Patients", fill = NULL)
  })
  output$t_cal <- renderTable({
    validate(need(file.exists(CAL_FILE), "ap_calibration.csv not found: run Rscript ap_mrgsolve_model.R"))
    x <- read.csv(CAL_FILE)
    x$pass <- ifelse(x$pass, "yes", "NO")
    x
  }, digits = 3)
}

shinyApp(ui, server)
