# =============================================================================
# Cardiogenic Shock QSP v2 — Shiny dashboard
#   shiny::runApp("cs_shiny_app.R")      (run from cardiogenic-shock/)
# Sources the validated model (cs_mrgsolve_model.R) and trial layer (cs_trials.R).
# Packages: shiny, mrgsolve, dplyr, ggplot2, tidyr.
# =============================================================================
suppressPackageStartupMessages({
  library(shiny); library(mrgsolve); library(dplyr); library(ggplot2); library(tidyr)
})
source("cs_mrgsolve_model.R")
source("cs_trials.R")

FIT <- if (file.exists("cs_fit.csv")) read.csv("cs_fit.csv") else NULL
MOD <- build_cs() %>% update(maxsteps = 50000)
if (!is.null(FIT)) MOD <- param(MOD, hS = FIT$value[FIT$parameter == "hS"], hL = FIT$value[FIT$parameter == "hL"])
CAL <- if (file.exists("cs_calibration.csv")) read.csv("cs_calibration.csv") else NULL

theme_set(theme_bw(base_size = 13))
pal <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e", "#e6ab02",
         "#a6761d", "#666666", "#1f78b4", "#b2df8a", "#fb9a99", "#cab2d6")

# Build the parameter list for the custom regimen from the inputs.
regimen <- function(input) {
  p <- list(T_PCI = if (input$pci) input$tpci else 1e6,
            TITR = as.numeric(input$press), MAPtgt = input$maptgt, FCTRL = as.numeric(input$fctrl),
            DOB_inf = 0, MIL_inf = 0, LEV_inf = 0, DA_inf = 0, AVP_inf = 0, T_INO = input$tino,
            IABP = 0, IMP = 0, ECMO = 0, T_DEV = input$tdev)
  if (input$ino == "dob") p$DOB_inf <- input$dob
  if (input$ino == "mil") p$MIL_inf <- input$mil
  if (input$ino == "lev") { p$LEV_inf <- input$lev; p$T_LEV <- 24 }
  if (input$avp) p$AVP_inf <- 0.03
  if (input$dev != "none") p[[input$dev]] <- 1
  p
}

ui <- fluidPage(
  titlePanel("Cardiogenic shock after AMI — QSP model v2"),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Patient at randomisation"),
      sliderInput("inf", "Necrotic LV fraction", 0.20, 0.55, 0.36, 0.01),
      sliderInput("iscc", "Jeopardised (salvageable) culprit myocardium", 0, 0.25, 0.12, 0.01),
      sliderInput("dv", "Extra stressed volume (L)", 0, 2, 0.8, 0.1),
      sliderInput("cfr", "Remote coronary flow reserve", 1.2, 3.5, 2.0, 0.1),
      sliderInput("rvinf", "RV infarct fraction", 0, 0.5, 0, 0.05),
      sliderInput("hb", "Haemoglobin (g/dL)", 8, 16, 12, 0.5),
      checkboxInput("ca", "Comatose after cardiac arrest", FALSE),
      hr(), h4("Treatment"),
      checkboxInput("pci", "Culprit PCI", TRUE),
      sliderInput("tpci", "PCI time after randomisation (h)", 0, 24, 1, 0.5),
      selectInput("press", "Vasopressor titrated to MAP target",
                  c("None" = 0, "Norepinephrine" = 1, "Epinephrine" = 2, "Dopamine" = 3), 1),
      sliderInput("maptgt", "MAP target (mmHg)", 55, 80, 65, 1),
      selectInput("ino", "Inotrope", c("None" = "none", "Dobutamine" = "dob", "Milrinone" = "mil",
                                       "Levosimendan (24 h)" = "lev"), "dob"),
      sliderInput("dob", "Dobutamine (µg/kg/min)", 0, 20, 5, 0.5),
      sliderInput("mil", "Milrinone (µg/kg/min)", 0, 0.75, 0.375, 0.025),
      sliderInput("lev", "Levosimendan (µg/kg/min)", 0, 0.2, 0.1, 0.01),
      sliderInput("tino", "Inotrope duration (h)", 6, 168, 72, 6),
      checkboxInput("avp", "Add vasopressin 0.03 U/min", FALSE),
      selectInput("dev", "Mechanical support", c("None" = "none", "IABP" = "IABP", "Impella CP" = "IMP",
                                                 "VA-ECMO" = "ECMO"), "none"),
      sliderInput("tdev", "Device duration (h)", 12, 168, 72, 6),
      checkboxInput("fctrl", "ICU fluid management (PCWP 18)", TRUE),
      sliderInput("days", "Simulation length (days)", 1, 30, 7, 1)
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("Patient profile",
                 h4("State at randomisation (after 6 h of reflex adaptation)"),
                 tableOutput("ptab"), plotOutput("p_scai", height = 300)),
        tabPanel("PK",
                 plotOutput("p_pk", height = 450), tableOutput("pk_tab")),
        tabPanel("Haemodynamics",
                 plotOutput("p_hemo", height = 560)),
        tabPanel("PV relations",
                 helpText("LV end-systolic and end-diastolic pressure–volume relations at randomisation and at the end of the run; points are the operating end-diastolic and end-systolic states."),
                 plotOutput("p_pv", height = 450)),
        tabPanel("Clinical endpoints",
                 plotOutput("p_clin", height = 500), tableOutput("clin_tab")),
        tabPanel("Myocardium",
                 plotOutput("p_myo", height = 420)),
        tabPanel("Scenario comparison",
                 plotOutput("p_cmp", height = 560), tableOutput("cmp_tab")),
        tabPanel("Biomarkers",
                 plotOutput("p_bio", height = 500), tableOutput("bio_tab")),
        tabPanel("Virtual trial",
                 fluidRow(
                   column(4, selectInput("trial", "Trial", c("IABP-SHOCK II" = "iabp", "DanGer Shock" = "imp",
                                                             "ECLS-SHOCK" = "ecmo", "DOREMI" = "doremi"))),
                   column(4, numericInput("ntr", "Patients per arm", 60, 20, 400, 10)),
                   column(4, actionButton("go", "Run trial"))),
                 plotOutput("p_trial", height = 380), tableOutput("trial_tab")),
        tabPanel("Validation",
                 helpText("Checks from cs_validation.R (independent population, seed 2026)."),
                 tableOutput("fit_tab"), tableOutput("cal_tab"))
      )
    )
  )
)

server <- function(input, output, session) {
  pt <- reactive(cs_patient(INF0 = input$inf, ISCC0 = input$iscc, dV = input$dv, CFR = input$cfr,
                            Hb = input$hb, CA = as.numeric(input$ca), RVINF = input$rvinf))
  sim <- reactive({
    p <- regimen(input)
    cs_scenarios$custom <<- c(list(label = "custom"), p)
    run_cs(MOD, "custom", pt(), end = 24 * input$days, delta = 0.5)
  })
  base <- reactive(sim() %>% filter(time == 0))

  output$ptab <- renderTable({
    b <- base()
    data.frame(Variable = c("MAP (mmHg)", "Cardiac index (L/min/m2)", "PCWP (mmHg)", "CVP (mmHg)", "HR (bpm)",
                            "LVEF", "Cardiac power output (W)", "SVR (dyn·s/cm5)", "Lactate (mmol/L)", "SvO2",
                            "Creatinine (mg/dL)", "SCAI stage (proxy)"),
               Value = c(sprintf("%.0f", b$MAP), sprintf("%.2f", b$CI), sprintf("%.0f", b$PCWP), sprintf("%.0f", b$CVP),
                         sprintf("%.0f", b$HR), sprintf("%.2f", b$EF), sprintf("%.2f", b$CPO), sprintf("%.0f", b$SVRdyn),
                         sprintf("%.1f", b$LAC), sprintf("%.2f", b$SvO2), sprintf("%.2f", b$CR), LETTERS[b$SCAI]))
  })
  output$p_scai <- renderPlot({
    ggplot(sim(), aes(time / 24, SCAI)) + geom_step(colour = "#d95f02", linewidth = 1) +
      scale_y_continuous(breaks = 1:5, labels = LETTERS[1:5], limits = c(1, 5)) +
      labs(x = "Day", y = "SCAI stage (proxy)")
  })

  output$p_pk <- renderPlot({
    d <- sim() %>% select(time, `NE (ng/mL)` = C_NE, `EPI (ng/mL)` = C_EPI, `Dobutamine (ng/mL)` = C_DOB,
                          `Dopamine (ng/mL)` = C_DA, `Milrinone (ng/mL)` = C_MIL, `Levosimendan (ng/mL)` = C_LEV,
                          `OR-1896 (ng/mL)` = C_OR, `Vasopressin (pg/mL)` = C_AVP) %>%
      pivot_longer(-time) %>% group_by(name) %>% filter(max(value) > 1e-6)
    if (nrow(d) == 0) return(ggplot() + annotate("text", 0, 0, label = "No drug selected") + theme_void())
    ggplot(d, aes(time, value)) + geom_line(colour = "#1b9e77", linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y") + labs(x = "Hours after randomisation", y = NULL)
  })
  output$pk_tab <- renderTable({
    s <- sim()
    data.frame(Drug = c("Titrated vasopressor dose at 24 h (µg/kg/min)", "Milrinone at 24 h (ng/mL)",
                        "OR-1896 peak (ng/mL)", "OR-1896 peak time (h)"),
               Value = c(sprintf("%.3f", s$VREG[which.min(abs(s$time - 24))] * ifelse(input$press == "3", 20, 1)),
                         sprintf("%.0f", s$C_MIL[which.min(abs(s$time - 24))]),
                         sprintf("%.2f", max(s$C_OR)), sprintf("%.0f", s$time[which.max(s$C_OR)])))
  })

  output$p_hemo <- renderPlot({
    sim() %>% select(time, `MAP (mmHg)` = MAP, `Cardiac index` = CI, `PCWP (mmHg)` = PCWP, `CVP (mmHg)` = CVP,
                     `HR (bpm)` = HR, `SVR (dyn·s/cm5)` = SVRdyn, `LVEF` = EF, `Cardiac power (W)` = CPO,
                     `Native LV SV (mL)` = SVL) %>%
      pivot_longer(-time) %>%
      ggplot(aes(time, value)) + geom_line(colour = "#7570b3", linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y", ncol = 3) + labs(x = "Hours after randomisation", y = NULL)
  })

  output$p_pv <- renderPlot({
    s <- sim(); p <- param(MOD)
    SVn <- p$COn * 1000 / p$HRn
    AL <- p$PCWPn / (exp(p$BL * (p$EDVLn - p$V0L)) - 1)
    pts <- s[c(1, nrow(s)), ]; pts$when <- c("randomisation", "end of run")
    v <- seq(p$V0L, 320, by = 2)
    curves <- bind_rows(lapply(1:2, function(i) tibble(V = v, ESP = pts$EesL[i] * (v - p$V0L),
                                                       EDP = AL * (exp(p$BL * (v - p$V0L)) - 1), when = pts$when[i])))
    ops <- tibble(V = c(pts$EDVL, pts$ESVL), P = c(pts$PCWP, p$kPES * pts$MAP), when = rep(pts$when, 2),
                  pt = rep(c("end-diastole", "end-systole"), each = 2))
    ggplot(curves, aes(V, colour = when)) + geom_line(aes(y = ESP), linewidth = 1) +
      geom_line(aes(y = EDP), linetype = 2, linewidth = 1) +
      geom_point(data = ops, aes(V, P, shape = pt), size = 3) +
      coord_cartesian(ylim = c(0, 160)) + labs(x = "LV volume (mL)", y = "LV pressure (mmHg)",
                                               colour = NULL, shape = NULL)
  })

  output$p_clin <- renderPlot({
    sim() %>% select(time, `Lactate (mmol/L)` = LAC, `SvO2` = SvO2, `Urine output (mL/kg/h)` = UOkg,
                     `Creatinine (mg/dL)` = CR, `ALT (U/L)` = ALT, `Survival probability` = SURV) %>%
      pivot_longer(-time) %>%
      ggplot(aes(time / 24, value)) + geom_line(colour = "#e7298a", linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y") + labs(x = "Day", y = NULL)
  })
  output$clin_tab <- renderTable({
    s <- sim(); e <- tail(s, 1)
    data.frame(Endpoint = c("Survival at end of run", "Peak lactate (mmol/L)", "Lactate at 8 h (mmol/L)",
                            "Peak creatinine (mg/dL)", "Peak ALT (U/L)", "Net fluid balance (L)"),
               Value = c(sprintf("%.1f %%", 100 * e$SURV), sprintf("%.1f", max(s$LAC)),
                         sprintf("%.1f", s$LAC[which.min(abs(s$time - 8))]),
                         sprintf("%.2f", max(s$CR)), sprintf("%.0f", max(s$ALT)), sprintf("%+.2f", e$CUMNET)))
  })

  output$p_myo <- renderPlot({
    sim() %>% select(time, Necrosis = INF, `Jeopardised (culprit)` = ISCC, `Remote ischaemia` = ISCR,
                     Stunned = STN, Functional = FUNC) %>%
      pivot_longer(-time) %>%
      ggplot(aes(time / 24, value, colour = name)) + geom_line(linewidth = 1) +
      scale_colour_manual(values = pal) + labs(x = "Day", y = "Fraction of LV myocardium", colour = NULL)
  })

  cmp <- reactive({
    sc <- c("untreated", "pci_only", "std_care", "no_pci_ne", "milrinone", "levosimendan",
            "epinephrine", "dopamine", "vasopressin", "iabp", "impella", "ecmo")
    bind_rows(lapply(sc, function(s) run_cs(MOD, s, pt(), end = 24 * input$days, delta = 1)))
  })
  output$p_cmp <- renderPlot({
    cmp() %>% select(time, scenario, MAP, CI, Lactate = LAC, Survival = SURV) %>%
      pivot_longer(c(MAP, CI, Lactate, Survival)) %>%
      ggplot(aes(time / 24, value, colour = scenario)) + geom_line(linewidth = 0.8) +
      facet_wrap(~name, scales = "free_y") + scale_colour_manual(values = pal) +
      labs(x = "Day", y = NULL, colour = NULL)
  })
  output$cmp_tab <- renderTable({
    cmp() %>% group_by(scenario) %>%
      summarise(`MAP 24 h` = MAP[which.min(abs(time - 24))], `CI 24 h` = CI[which.min(abs(time - 24))],
                `Lactate 24 h` = LAC[which.min(abs(time - 24))], `HR 24 h` = HR[which.min(abs(time - 24))],
                `Survival end` = 100 * last(SURV)) %>%
      mutate(label = sapply(scenario, function(s) cs_scenarios[[s]]$label)) %>% arrange(desc(`Survival end`))
  }, digits = 2)

  output$p_bio <- renderPlot({
    sim() %>% select(time, `IL-6 (pg/mL)` = IL6, `iNOS activity` = NOS, `Sympathetic tone (x normal)` = SNS,
                     `RAAS (x normal)` = RAAS, `beta1 desensitisation` = DES, `Lactate (mmol/L)` = LAC) %>%
      pivot_longer(-time) %>%
      ggplot(aes(time / 24, value)) + geom_line(colour = "#66a61e", linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y") + labs(x = "Day", y = NULL)
  })
  output$bio_tab <- renderTable({
    s <- sim()
    data.frame(Biomarker = c("Peak IL-6 (pg/mL)", "IL-6 >= 200 pg/mL (Geppert 2006 risk cut-off)",
                             "Lactate at 8 h >= 3.1 (Fuernau 2020 risk cut-off)"),
               Value = c(sprintf("%.0f", max(s$IL6)), ifelse(max(s$IL6) >= 200, "yes", "no"),
                         ifelse(s$LAC[which.min(abs(s$time - 8))] >= 3.1, "yes", "no")))
  })

  trial <- eventReactive(input$go, {
    fv <- if (!is.null(FIT)) setNames(FIT$value, FIT$parameter) else c(m_INF_ref = 0.375, m_INF_ecls = 0.42)
    n <- input$ntr
    if (input$trial == "ecmo") pop <- make_pop(n, 5, fv[["m_INF_ecls"]], pCA = 0.78)
    else pop <- make_pop(n, 5, fv[["m_INF_ref"]], pCA = ifelse(input$trial == "imp", 0, 0.45))
    a1 <- ARM_STD
    a2 <- switch(input$trial, iabp = c(ARM_STD, IABP = 1), imp = c(ARM_STD, IMP = 1),
                 ecmo = c(ARM_STD, ECMO = 1, T_DEV = 65),
                 doremi = list(T_PCI = 1, TITR = 1, FCTRL = 1, MIL_inf = 0.375, T_INO = 72))
    if (input$trial == "doremi") a1 <- list(T_PCI = 1, TITR = 1, FCTRL = 1, DOB_inf = 7.5, T_INO = 72)
    bind_rows(trial_arm(MOD, pop, a1) %>% mutate(arm = "control"),
              trial_arm(MOD, pop, a2) %>% mutate(arm = "intervention"))
  })
  output$p_trial <- renderPlot({
    d <- trial()
    d %>% group_by(arm) %>% summarise(`30 d` = 1 - mean(S30), `180 d` = 1 - mean(S180), `1 y` = 1 - mean(S365)) %>%
      pivot_longer(-arm) %>% mutate(name = factor(name, c("30 d", "180 d", "1 y"))) %>%
      ggplot(aes(name, 100 * value, fill = arm)) + geom_col(position = "dodge") +
      scale_fill_manual(values = pal[1:2]) + labs(x = NULL, y = "Mortality (%)", fill = NULL)
  })
  output$trial_tab <- renderTable({
    trial() %>% group_by(arm) %>%
      summarise(n = n(), `median lactate 0 h` = median(LAC0), `median CI 0 h` = median(CI0),
                `30-d mortality %` = 100 * (1 - mean(S30)), `180-d mortality %` = 100 * (1 - mean(S180)),
                `1-y mortality %` = 100 * (1 - mean(S365)))
  }, digits = 2)

  output$fit_tab <- renderTable(if (is.null(FIT)) data.frame(note = "cs_fit.csv not found") else FIT, digits = 5)
  output$cal_tab <- renderTable(if (is.null(CAL)) data.frame(note = "run cs_validation.R") else CAL)
}

shinyApp(ui, server)
