# =============================================================================
# Cardiogenic Shock (AMI-CS) — Shiny app for the QSP model v2
# Run from cardiogenic-shock/:  shiny::runApp("cs_shiny_app.R")
# Needs: shiny, mrgsolve, dplyr, tibble, ggplot2 (all on CRAN)
# =============================================================================
suppressPackageStartupMessages({
  library(shiny); library(ggplot2); library(dplyr); library(tibble); library(mrgsolve)
})
app_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) getwd())
if (!file.exists(file.path(app_dir, "cs_mrgsolve_model.R"))) app_dir <- getwd()
old <- setwd(app_dir); source("cs_mrgsolve_model.R"); setwd(old)
CS_MOD <- cs_apply_fit(build_cs(), file.path(app_dir, "cs_fit.csv"))
CAL <- tryCatch(read.csv(file.path(app_dir, "cs_calibration.csv")), error = function(e) NULL)

theme_set(theme_bw(base_size = 12))
pal <- c("#1b6ca8", "#d1495b", "#2e8b57", "#edae49", "#66468c", "#00798c", "#8c564b",
         "#e377c2", "#7f7f7f", "#bcbd22", "#17becf", "#003d5b")

ui <- fluidPage(
  titlePanel("Cardiogenic shock after acute MI — QSP model v2"),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Patient"),
      sliderInput("AAR", "Ischaemic area at risk (fraction of LV)", 0.1, 0.7, 0.45, 0.01),
      sliderInput("NEC0", "Prior / completed necrosis (fraction)", 0, 0.3, 0.10, 0.01),
      checkboxInput("MVD", "Multivessel coronary disease", TRUE),
      checkboxInput("ARREST", "Resuscitated cardiac arrest before admission", FALSE),
      sliderInput("INFL", "Inflammatory gain (x)", 0.3, 3, 1, 0.1),
      sliderInput("RSF", "Vascular tone (x)", 0.7, 1.4, 1, 0.05),
      sliderInput("BW", "Body weight (kg)", 50, 120, 80, 1),
      h4("Timing"),
      sliderInput("TADM", "Start of care (h after occlusion)", 1, 12, 4, 0.5),
      sliderInput("REVT", "Revascularisation (h after occlusion)", 2, 48, 6, 0.5),
      checkboxInput("REVOK", "Reperfusion achieved (TIMI 3)", TRUE),
      h4("Vasopressor (titrated to MAP target)"),
      selectInput("PTYPE", "Agent", c("Norepinephrine" = 1, "Epinephrine" = 2, "Dopamine" = 3)),
      sliderInput("MAPT", "MAP target (mmHg)", 55, 80, 68, 1),
      sliderInput("AVP", "Vasopressin (U/min)", 0, 0.06, 0, 0.01),
      h4("Inotrope"),
      selectInput("INO", "Agent", c("None", "Dobutamine", "Milrinone", "Levosimendan")),
      sliderInput("INODOSE", "Dose (ug/kg/min)", 0, 10, 5, 0.025),
      h4("Mechanical support"),
      selectInput("DEV", "Device", c("None", "IABP", "Impella CP", "VA-ECMO")),
      sliderInput("TDEV", "Device start (h)", 2, 24, 5, 0.5),
      sliderInput("DEVDUR", "Device duration (h)", 12, 168, 72, 12),
      sliderInput("END", "Horizon (days)", 2, 30, 14, 1)
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("Patient profile", br(), tableOutput("ptab"), plotOutput("p_myo", height = 300)),
        tabPanel("PK", br(), plotOutput("p_pk", height = 460), tableOutput("pk_tab")),
        tabPanel("Haemodynamics", br(), plotOutput("p_hemo", height = 560)),
        tabPanel("Clinical endpoints", br(), plotOutput("p_clin", height = 460), tableOutput("clin_tab")),
        tabPanel("Scenario comparison", br(), plotOutput("p_cmp", height = 520), tableOutput("cmp_tab")),
        tabPanel("Biomarkers", br(), plotOutput("p_bio", height = 520)),
        tabPanel("Virtual trial", br(),
          fluidRow(column(4, selectInput("trial", "Trial", c("IABP-SHOCK II", "DanGer Shock", "ECLS-SHOCK", "DOREMI", "SHOCK"))),
                   column(4, numericInput("ntr", "Patients per arm", 60, 20, 400, 20)),
                   column(4, br(), actionButton("go", "Run trial"))),
          plotOutput("p_trial", height = 320), tableOutput("trial_tab")),
        tabPanel("Calibration", br(), tableOutput("cal_tab"))
      )
    )
  )
)

server <- function(input, output, session) {
  pars <- reactive({
    p <- list(AAR = input$AAR, NEC0 = input$NEC0, MVD = as.numeric(input$MVD), ARREST = as.numeric(input$ARREST),
              INFL = input$INFL, RSF = input$RSF, BW = input$BW, TADM = input$TADM, TINO = input$TADM,
              REVT = input$REVT, REVOK = as.numeric(input$REVOK), PTYPE = as.numeric(input$PTYPE),
              MAPT = input$MAPT, AVP_INF = input$AVP, TDEV = input$TDEV, DEVDUR = input$DEVDUR,
              DOBU_INF = 0, MIL_INF = 0, LEVO_INF = 0, IABP = 0, IMP = 0, ECMO = 0)
    d <- input$INODOSE
    if (input$INO == "Dobutamine")   p$DOBU_INF <- min(d, 20)
    if (input$INO == "Milrinone")    p$MIL_INF  <- min(d, 0.75)
    if (input$INO == "Levosimendan") p$LEVO_INF <- min(d, 0.2)
    if (input$DEV == "IABP") p$IABP <- 1
    if (input$DEV == "Impella CP") p$IMP <- 1
    if (input$DEV == "VA-ECMO") p$ECMO <- 1
    p
  })
  sim <- reactive({
    CS_MOD %>% param(pars()) %>% mrgsim(end = 24*input$END, delta = 0.25, maxsteps = 2e6) %>%
      as_tibble() %>% mutate(day = time/24)
  })
  long <- function(d, vars, labs) {
    bind_rows(lapply(seq_along(vars), function(i) tibble(day = d$day, value = d[[vars[i]]], var = labs[i]))) %>%
      mutate(var = factor(var, levels = labs))
  }

  output$ptab <- renderTable({
    d <- sim(); i <- which.min(abs(d$time - input$TADM))
    tibble(Quantity = c("MAP (mmHg)", "Cardiac index (L/min/m2)", "PCWP (mmHg)", "RAP (mmHg)", "Heart rate (bpm)",
                        "LVEF", "Lactate (mmol/L)", "Cardiac power output (W)", "SCAI stage (model)"),
           `Healthy set point` = c(90, round(5/1.95, 2), 10, 5, 72, round(d$EF[1], 2), 1.0, round(90*5/451, 2), 1),
           `At start of care` = c(round(d$MAP[i]), round(d$CI[i], 2), round(d$PCWP[i]), round(d$RAP[i], 1),
                                  round(d$HR[i]), round(d$EF[i], 2), round(d$LAC[i], 1), round(d$CPO[i], 2),
                                  c("A", "B", "C", "D", "E")[d$SCAI[i]]))
  })
  output$p_myo <- renderPlot({
    ggplot(long(sim(), c("ISC", "NECR", "STUN"), c("Ischaemic (viable)", "Necrotic", "Stunned")),
           aes(day, value, colour = var)) + geom_line(linewidth = 1) + scale_colour_manual(values = pal) +
      labs(x = "Day", y = "Fraction of LV myocardium", colour = NULL, title = "Myocardium")
  })
  output$p_pk <- renderPlot({
    d <- sim()
    v <- c("cNEo", "cEPIo", "cDAo", "cDOBo", "cMILo", "cLEVo", "cORo", "NEEQ")
    lb <- c("Norepinephrine (ng/mL)", "Epinephrine (ng/mL)", "Dopamine (ng/mL)", "Dobutamine (ng/mL)",
            "Milrinone (ng/mL)", "Levosimendan (ng/mL)", "OR-1896 (ng/mL)", "Pressor dose (ug/kg/min NE-eq)")
    keep <- sapply(v, function(x) max(d[[x]]) > 1e-6)
    if (!any(keep)) keep[8] <- TRUE
    ggplot(long(d, v[keep], lb[keep]), aes(day, value)) + geom_line(colour = pal[1], linewidth = 1) +
      facet_wrap(~var, scales = "free_y", ncol = 2) + labs(x = "Day", y = NULL)
  })
  output$pk_tab <- renderTable({
    d <- sim(); v <- c(NE = "cNEo", EPI = "cEPIo", DA = "cDAo", DOBU = "cDOBo", MIL = "cMILo", LEVO = "cLEVo", `OR-1896` = "cORo")
    tibble(Drug = names(v), `Cmax (ng/mL)` = sapply(v, function(x) signif(max(d[[x]]), 3)),
           `Tmax (h)` = sapply(v, function(x) d$time[which.max(d[[x]])])) %>% filter(`Cmax (ng/mL)` > 0)
  })
  output$p_hemo <- renderPlot({
    ggplot(long(sim(), c("MAP", "CI", "PCWP", "RAP", "HR", "EF", "SVR", "CPO", "COL"),
                c("MAP (mmHg)", "Cardiac index (L/min/m2)", "PCWP (mmHg)", "RAP (mmHg)", "Heart rate (bpm)",
                  "LVEF", "SVR (dyn s cm-5)", "Cardiac power (W)", "Native LV output (L/min)")),
           aes(day, value)) + geom_line(colour = pal[1], linewidth = 1) +
      facet_wrap(~var, scales = "free_y", ncol = 3) + labs(x = "Day", y = NULL)
  })
  output$p_clin <- renderPlot({
    ggplot(long(sim(), c("SURV", "LAC", "SCAI", "PARRH"),
                c("Survival probability", "Lactate (mmol/L)", "SCAI stage (1 = A ... 5 = E)", "P(arrhythmia)")),
           aes(day, value)) + geom_line(colour = pal[2], linewidth = 1) +
      facet_wrap(~var, scales = "free_y", ncol = 2) + labs(x = "Day", y = NULL)
  })
  output$clin_tab <- renderTable({
    d <- sim(); n <- nrow(d)
    tibble(Endpoint = c("Survival at horizon", "Lactate at start of care + 8 h", "Peak creatinine (mg/dL)",
                        "Peak pressor dose (ug/kg/min NE-eq)", "Arrhythmia probability", "LVEF at horizon"),
           Value = c(round(d$SURV[n], 3), round(d$LAC[which.min(abs(d$time - input$TADM - 8))], 2), round(max(d$Creat), 2),
                     round(max(d$NEEQ), 3), round(d$PARRH[n], 3), round(d$EF[n], 3)))
  })
  cmp <- reactive({
    base <- pars()[c("AAR", "NEC0", "MVD", "ARREST", "INFL", "RSF", "BW", "TADM", "TINO")]
    m <- param(CS_MOD, base)
    bind_rows(lapply(names(cs_scenarios), function(nm)
      m %>% param(cs_scenarios[[nm]]) %>% mrgsim(end = 24*input$END, delta = 1, maxsteps = 2e6) %>%
        as_tibble() %>% mutate(Scenario = nm, day = time/24)))
  })
  output$p_cmp <- renderPlot({
    d <- cmp() %>% select(day, Scenario, MAP, CI, LAC, SURV) %>%
      tidyr_long(c("MAP", "CI", "LAC", "SURV"), c("MAP (mmHg)", "Cardiac index", "Lactate (mmol/L)", "Survival"))
    ggplot(d, aes(day, value, colour = Scenario)) + geom_line(linewidth = 0.8) + scale_colour_manual(values = pal) +
      facet_wrap(~var, scales = "free_y") + labs(x = "Day", y = NULL) + theme(legend.position = "bottom") +
      guides(colour = guide_legend(ncol = 2))
  })
  output$cmp_tab <- renderTable({
    cmp() %>% group_by(Scenario) %>% summarise(`Survival` = round(last(SURV), 3), `Lactate day 1` = round(LAC[which.min(abs(time - 24))], 2),
      `CI day 1` = round(CI[which.min(abs(time - 24))], 2), `Peak NE-eq` = round(max(NEEQ), 3), .groups = "drop") %>%
      arrange(as.numeric(sub(" .*", "", Scenario)))
  })
  output$p_bio <- renderPlot({
    ggplot(long(sim(), c("LAC", "IL6", "NO", "Creat", "UO", "ALT", "SVO2", "DO2", "GFR"),
                c("Lactate (mmol/L)", "IL-6 (pg/mL)", "NO index", "Creatinine (mg/dL)", "Urine output (mL/h)",
                  "ALT (U/L)", "SvO2", "DO2 (mL/min)", "GFR (mL/min)")),
           aes(day, value)) + geom_line(colour = pal[3], linewidth = 1) +
      facet_wrap(~var, scales = "free_y", ncol = 3) + labs(x = "Day", y = NULL)
  })
  trial <- eventReactive(input$go, {
    n <- input$ntr
    cfg <- switch(input$trial,
      "IABP-SHOCK II" = list(ap = 0.45, sev = 0, crit = quote(LAC > 2 & (MAP < 70 | CI < 2.2)),
                             a = list(REVT = 6), b = list(REVT = 6, IABP = 1), lab = c("Control", "IABP"), day = 30),
      "DanGer Shock"  = list(ap = 0, sev = 0, crit = quote(LAC >= 2.5 & (MAP < 70 | CI < 2.2)),
                             a = list(REVT = 6), b = list(REVT = 6, IMP = 1, TDEV = 5), lab = c("Control", "Impella CP"), day = 180),
      "ECLS-SHOCK"    = list(ap = 0.78, sev = 0.10, crit = quote(LAC >= 3 & (MAP < 70 | CI < 2.2)),
                             a = list(REVT = 6), b = list(REVT = 6, ECMO = 1, TDEV = 5), lab = c("Control", "VA-ECMO"), day = 30),
      "DOREMI"        = list(ap = 0.1, sev = -0.03, crit = quote(LAC > 2 | MAP < 65),
                             a = list(REVT = 6, DOBU_INF = 5, INODUR = 96), b = list(REVT = 6, MIL_INF = 0.375, INODUR = 96),
                             lab = c("Dobutamine", "Milrinone"), day = 30),
      "SHOCK"         = list(ap = 0.30, sev = 0, crit = quote(MAP < 70 & CI < 2.2), tadm = 6,
                             a = list(TADM = 6, REVT = 8, IABP = 1, TDEV = 6), b = list(TADM = 6, REVT = 9, IABP = 1, TDEV = 6),
                             lab = c("Medical stabilisation", "Early revascularisation"), day = 180, rp = c(0.32, 0.77)))
    tadm <- if (is.null(cfg$tadm)) 4 else cfg$tadm
    rp <- if (is.null(cfg$rp)) c(0.88, 0.88) else cfg$rp
    pop <- cs_screen(CS_MOD, cs_vpop(8*n, seed = 7, arrest_p = cfg$ap, sev = cfg$sev), tadm = tadm, crit = cfg$crit) %>% head(n)
    ra <- cs_trial_arm(CS_MOD, pop, cfg$a, rev_p = rp[1]) %>% mutate(Arm = cfg$lab[1])
    rb <- cs_trial_arm(CS_MOD, pop, cfg$b, rev_p = rp[2]) %>% mutate(Arm = cfg$lab[2])
    list(r = bind_rows(ra, rb), day = cfg$day, n = nrow(pop))
  })
  output$p_trial <- renderPlot({
    tr <- trial(); col <- if (tr$day == 180) "M180" else "M30"
    d <- tr$r %>% group_by(Arm) %>% summarise(Mortality = mean(.data[[col]]), .groups = "drop")
    ggplot(d, aes(Arm, 100*Mortality, fill = Arm)) + geom_col(width = 0.5) + scale_fill_manual(values = pal) +
      labs(x = NULL, y = paste0("Expected mortality at day ", tr$day, " (%)"), title = paste(input$trial, "— n =", tr$n, "per arm")) +
      theme(legend.position = "none")
  })
  output$trial_tab <- renderTable({
    tr <- trial()
    tr$r %>% group_by(Arm) %>% summarise(n = n(), `30-d mortality` = round(mean(M30), 3), `180-d mortality` = round(mean(M180), 3),
      `Lactate 24 h` = round(mean(LAC24), 2), `Arrhythmia` = round(mean(PARR), 3), `Refractory shock` = round(mean(REFR), 3), .groups = "drop")
  })
  output$cal_tab <- renderTable({
    if (is.null(CAL)) return(tibble(Note = "Run cs_validation.R to create cs_calibration.csv"))
    CAL %>% mutate(pass = ifelse(pass, "PASS", "MISS"))
  })
}

tidyr_long <- function(d, vars, labs) {
  bind_rows(lapply(seq_along(vars), function(i) tibble(day = d$day, Scenario = d$Scenario, value = d[[vars[i]]], var = labs[i]))) %>%
    mutate(var = factor(var, levels = labs))
}

shinyApp(ui, server)
