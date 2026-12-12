################################################################################
# aps_shiny_app.R — interactive dashboard for the APS QSP model (v2)
#
#   cd antiphospholipid-syndrome && Rscript -e 'shiny::runApp("aps_shiny_app.R")'
#
# The app sources aps_sim.R and therefore runs THE SAME compiled mrgsolve model
# as the README and the validation suite.  v1 carried a second, divergent copy
# of the ODEs written for deSolve inside the app, so the dashboard and the model
# could never agree; that copy is gone.
#
# Tabs
#   1 Patient          aPL profile, the resulting untreated steady state
#   2 Pharmacokinetics every drug's exposure, on the real dosing schedule
#   3 Coagulation      INR, factor II/VII/X, anti-Xa, thrombin generation
#   4 Events           venous / arterial / bleeding hazards over time
#   5 Scenarios        all 13 treatment arms side by side
#   6 TRAPS vs RAPS    peak versus time-averaged thrombin generation
#   7 Obstetric APS    placental function and live-birth rate
#   8 Catastrophic APS the trigger threshold, hysteresis and therapy delay
#   9 Nephropathy      mTOR, lesion burden, GFR, sirolimus
################################################################################

suppressPackageStartupMessages({
  library(shiny); library(ggplot2); library(dplyr); library(tidyr); library(DT)
})

app_dir <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) ".")
if (is.null(app_dir) || is.na(app_dir) || !nzchar(app_dir)) app_dir <- "."
if (file.exists(file.path(app_dir, "aps_sim.R"))) setwd(app_dir)
source("aps_sim.R")

theme_aps <- function() {
  theme_bw(base_size = 12) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold"),
          panel.grid.minor = element_blank())
}
PAL <- c("#1f77b4","#d62728","#2ca02c","#9467bd","#ff7f0e","#17becf","#8c564b",
         "#e377c2","#7f7f7f","#bcbd22","#393b79","#637939","#8c6d31")

ui <- navbarPage(
  title = "APS QSP model (v2)",
  header = tags$head(tags$style(HTML(
    ".shiny-output-error-validation{color:#b00;font-weight:600}
     body{font-size:14px} .well{background:#fafafa}"))),

  tabPanel("1 Patient",
    sidebarLayout(
      sidebarPanel(width = 3,
        sliderInput("drive", "aPL pathogenicity (1 = triple positive)",
                    0, 1.2, 1, 0.05),
        sliderInput("titre", "aPL IgG titre (GPL-U)", 20, 160, 80, 5),
        sliderInput("la", "Lupus anticoagulant strength (INR interference)",
                    0, 1.5, 1, 0.1),
        sliderInput("years", "Follow-up (years)", 1, 10, 2, 1),
        helpText("The untreated patient is an exact steady state of the model: ",
                 "nothing drifts, and clinical events accrue as hazards.")),
      mainPanel(width = 9,
        fluidRow(column(6, plotOutput("p_patient", height = "330px")),
                 column(6, plotOutput("p_patient_haz", height = "330px"))),
        h4("Untreated steady state"), tableOutput("t_patient")))),

  tabPanel("2 Pharmacokinetics",
    sidebarLayout(
      sidebarPanel(width = 3,
        selectInput("pk_drug", "Drug",
          c("Warfarin 5 mg/day" = "warfarin",
            "Enoxaparin 40 mg/day" = "lmwh_prophylactic",
            "Enoxaparin 1 mg/kg q12h" = "lmwh_therapeutic",
            "Rivaroxaban 20 mg/day" = "rivaroxaban",
            "Rivaroxaban 10 mg twice daily" = "rivaroxaban_bid",
            "Hydroxychloroquine 400 mg/day" = "hcq_asa",
            "Aspirin 100 mg/day" = "aspirin",
            "Rituximab 1 g x2" = "rituximab_warf",
            "Sirolimus 2 mg/day" = "sirolimus_warf")),
        sliderInput("pk_days", "Days to simulate", 7, 400, 30, 1),
        helpText("Doses are real events into real compartments.")),
      mainPanel(width = 9,
        plotOutput("p_pk", height = "400px"),
        h4("Model exposure versus published values"), tableOutput("t_pk")))),

  tabPanel("3 Coagulation",
    sidebarLayout(
      sidebarPanel(width = 3,
        selectInput("cg_arms", "Arms", choices = names(APS_SCENARIO_LABEL),
                    selected = c("untreated","warfarin","rivaroxaban"), multiple = TRUE),
        sliderInput("cg_days", "Days", 7, 120, 30, 1),
        helpText("Factor VII falls within a day, prothrombin takes a week: an ",
                 "INR of 2 on day 4 does not mean the patient is protected.")),
      mainPanel(width = 9,
        fluidRow(column(6, plotOutput("p_inr", height = "300px")),
                 column(6, plotOutput("p_factors", height = "300px"))),
        fluidRow(column(6, plotOutput("p_etp", height = "300px")),
                 column(6, plotOutput("p_xa", height = "300px"))),
        h4("Bridging window"), tableOutput("t_bridge")))),

  tabPanel("4 Events",
    sidebarLayout(
      sidebarPanel(width = 3,
        selectInput("ev_arms", "Arms", choices = names(APS_SCENARIO_LABEL),
                    selected = c("untreated","warfarin","rivaroxaban","aspirin"),
                    multiple = TRUE),
        sliderInput("ev_years", "Years", 1, 10, 2, 1)),
      mainPanel(width = 9,
        fluidRow(column(6, plotOutput("p_thr", height = "320px")),
                 column(6, plotOutput("p_bleed", height = "320px"))),
        h4("Rates per 100 patient-years"), DTOutput("t_events")))),

  tabPanel("5 Scenarios",
    sidebarLayout(
      sidebarPanel(width = 3,
        sliderInput("sc_years", "Years", 1, 10, 2, 1),
        helpText("Thirteen arms, all on the same virtual patient.")),
      mainPanel(width = 9,
        plotOutput("p_scen", height = "460px"), DTOutput("t_scen")))),

  tabPanel("6 TRAPS vs RAPS",
    sidebarLayout(
      sidebarPanel(width = 3,
        sliderInput("tr_days", "Days shown", 2, 30, 7, 1),
        helpText("RAPS measured thrombin generation at the rivaroxaban peak ",
                 "and found it ~2x the warfarin value; TRAPS counted events.")),
      mainPanel(width = 9,
        plotOutput("p_traps", height = "340px"), tableOutput("t_traps"),
        h4("Warfarin intensity"), plotOutput("p_intens", height = "300px")))),

  tabPanel("7 Obstetric APS",
    sidebarLayout(
      sidebarPanel(width = 3,
        helpText("A 280-day gestation. Heparin acts on the placenta by ",
                 "inhibiting complement, not by anticoagulating it.")),
      mainPanel(width = 9,
        fluidRow(column(6, plotOutput("p_plac", height = "330px")),
                 column(6, plotOutput("p_live", height = "330px"))),
        tableOutput("t_ob")))),

  tabPanel("8 Catastrophic APS",
    sidebarLayout(
      sidebarPanel(width = 3,
        sliderInput("caps_trig", "Infectious trigger", 0, 1.5, 0.6, 0.05),
        selectInput("caps_tx", "Therapy",
          c("none","anticoag","ac_steroid","triple","triple_ecu")),
        sliderInput("caps_start", "Therapy started on day", 1, 14, 2, 1),
        helpText("Below a threshold trigger nothing happens; above it the ",
                 "C5a-neutrophil-microthrombosis loop latches and does not ",
                 "release when the infection is treated.")),
      mainPanel(width = 9,
        fluidRow(column(6, plotOutput("p_caps", height = "320px")),
                 column(6, plotOutput("p_caps_org", height = "320px"))),
        h4("Therapy delay"), tableOutput("t_caps_delay")))),

  tabPanel("9 Nephropathy",
    sidebarLayout(
      sidebarPanel(width = 3,
        sliderInput("ne_years", "Years", 1, 10, 5, 1)),
      mainPanel(width = 9,
        fluidRow(column(6, plotOutput("p_mtor", height = "320px")),
                 column(6, plotOutput("p_gfr", height = "320px"))),
        tableOutput("t_neph"))))
)

server <- function(input, output, session) {

  mod <- aps_model()

  pars <- reactive(list(APLDRV = input$drive, aPL_base = input$titre,
                        LA_titre = input$la))

  # ---------------- 1 Patient -----------------------------------------------
  patient <- reactive({
    aps_sim("untreated", days = input$years * 365, delta = 5, params = pars())
  })

  output$p_patient <- renderPlot({
    d <- patient()
    long <- d %>% select(time, C5A, NETS, ECTF, PLTACT, MICROTHR) %>%
      pivot_longer(-time)
    ggplot(long, aes(time/365, value, colour = name)) + geom_line(linewidth = 1) +
      scale_colour_manual(values = PAL, name = NULL) +
      labs(title = "Vessel-wall and complement state (healthy = 1)",
           x = "Years", y = "Relative to healthy") + theme_aps()
  })

  output$p_patient_haz <- renderPlot({
    d <- patient()
    long <- d %>% transmute(time, Venous = 100*P_ven, Arterial = 100*P_art,
                            Bleeding = 100*P_bleed) %>% pivot_longer(-time)
    ggplot(long, aes(time/365, value, colour = name)) + geom_line(linewidth = 1) +
      scale_colour_manual(values = PAL, name = NULL) +
      labs(title = "Cumulative event probability, untreated",
           x = "Years", y = "%") + theme_aps()
  })

  output$t_patient <- renderTable({
    d <- patient()[1, ]
    data.frame(
      Quantity = c("aPL titre (GPL-U)", "C5a (fold healthy)", "NETs (fold healthy)",
                   "Tissue factor (fold healthy)", "Platelet activation (fold healthy)",
                   "Platelet count (10^9/L)", "Relative thrombin generation",
                   "Measured INR", "Thrombosis per 100 patient-years"),
      Value = c(d$APL, d$C5A, d$NETS, d$ECTF, d$PLTACT, d$PLTCT, d$ETPrel,
                d$INR_meas,
                100*(patient()$HVEN[nrow(patient())] + patient()$HART[nrow(patient())]) /
                  input$years))
  }, digits = 3)

  # ---------------- 2 Pharmacokinetics --------------------------------------
  pk <- reactive(aps_sim(input$pk_drug, days = input$pk_days,
                         delta = max(0.01, input$pk_days/3000)))

  output$p_pk <- renderPlot({
    d <- pk()
    cols <- c(Warfarin = "Cwarf_o", `Anti-Xa (IU/mL)` = "Clmwh_o",
              Rivaroxaban = "Criva_o", Hydroxychloroquine = "Chcq_o",
              Aspirin = "Casa_o", Rituximab = "Crtx_o", Sirolimus = "Csiro_o")
    keep <- cols[sapply(cols, function(cc) max(d[[cc]]) > 1e-6)]
    validate(need(length(keep) > 0, "No drug exposure in this arm."))
    long <- d %>% select(time, all_of(unname(keep))) %>% pivot_longer(-time)
    long$name <- names(keep)[match(long$name, unname(keep))]
    ggplot(long, aes(time, value, colour = name)) + geom_line(linewidth = 0.8) +
      facet_wrap(~name, scales = "free_y") +
      scale_colour_manual(values = PAL, guide = "none") +
      labs(title = "Drug exposure on the real dosing schedule",
           x = "Days", y = "Concentration") + theme_aps()
  })

  output$t_pk <- renderTable(aps_pk_table(mod))

  # ---------------- 3 Coagulation -------------------------------------------
  cg <- reactive({
    validate(need(length(input$cg_arms) > 0, "Pick at least one arm."))
    bind_rows(lapply(input$cg_arms, function(a)
      aps_sim(a, days = input$cg_days, delta = 0.05) %>% mutate(arm = a)))
  })

  gg_line <- function(d, yy, title, ylab, hline = NULL) {
    p <- ggplot(d, aes(time, .data[[yy]], colour = arm)) + geom_line(linewidth = 0.8) +
      scale_colour_manual(values = PAL, name = NULL) +
      labs(title = title, x = "Days", y = ylab) + theme_aps()
    if (!is.null(hline)) p <- p + geom_hline(yintercept = hline, linetype = 2,
                                             colour = "grey40")
    p
  }

  output$p_inr <- renderPlot(gg_line(cg(), "INR_meas", "Measured INR", "INR", c(2,3)))
  output$p_factors <- renderPlot({
    d <- cg() %>% select(time, arm, FII, FVII, FX) %>% pivot_longer(c(FII,FVII,FX))
    ggplot(d, aes(time, 100*value, colour = name, linetype = arm)) +
      geom_line(linewidth = 0.8) + scale_colour_manual(values = PAL, name = NULL) +
      labs(title = "Vitamin-K-dependent factor activity", x = "Days",
           y = "% of normal") + theme_aps()
  })
  output$p_etp <- renderPlot(gg_line(cg(), "ETPrel",
    "Relative thrombin generation (healthy = 1)", "ETP", 1))
  output$p_xa <- renderPlot(gg_line(cg(), "anti_Xa",
    "Factor Xa inhibition (heparin + rivaroxaban)", "Fraction inhibited"))
  output$t_bridge <- renderTable(aps_bridging(mod), digits = 2)

  # ---------------- 4 Events -------------------------------------------------
  evd <- reactive({
    validate(need(length(input$ev_arms) > 0, "Pick at least one arm."))
    bind_rows(lapply(input$ev_arms, function(a)
      aps_sim(a, days = input$ev_years*365, delta = 2) %>% mutate(arm = a)))
  })
  output$p_thr <- renderPlot(gg_line(evd() %>% mutate(pct = 100*P_thr), "pct",
    "Cumulative thrombosis", "%"))
  output$p_bleed <- renderPlot(gg_line(evd() %>% mutate(pct = 100*P_bleed), "pct",
    "Cumulative major bleeding", "%"))
  output$t_events <- renderDT({
    bind_rows(lapply(input$ev_arms, aps_rates, years = input$ev_years)) %>%
      transmute(Arm = label, Venous = round(venous,2), Arterial = round(arterial,2),
                Thrombosis = round(thrombosis,2), Bleeding = round(bleeding,2),
                INR = round(INR,2), ETP = round(ETP_mean,3)) %>%
      datatable(rownames = FALSE, options = list(dom = "t", pageLength = 20))
  })

  # ---------------- 5 Scenarios ----------------------------------------------
  scen <- reactive(aps_scenarios(years = input$sc_years))
  output$p_scen <- renderPlot({
    d <- scen() %>% select(label, Thrombosis = thrombosis, Bleeding = bleeding) %>%
      pivot_longer(-label)
    ggplot(d, aes(reorder(label, value), value, fill = name)) +
      geom_col(position = "dodge") + coord_flip() +
      scale_fill_manual(values = c(Thrombosis = PAL[2], Bleeding = PAL[1]), name = NULL) +
      labs(title = "Events per 100 patient-years", x = NULL, y = "per 100 py") +
      theme_aps()
  })
  output$t_scen <- renderDT({
    scen() %>% transmute(Arm = label, Venous = round(venous,2),
                         Arterial = round(arterial,2), Thrombosis = round(thrombosis,2),
                         Bleeding = round(bleeding,2), `Net harm` = round(net_harm,2),
                         INR = round(INR,2), `aPL` = round(aPL,1),
                         Platelets = round(platelets)) %>%
      datatable(rownames = FALSE, options = list(dom = "t", pageLength = 20))
  })

  # ---------------- 6 TRAPS vs RAPS ------------------------------------------
  output$p_traps <- renderPlot({
    arms <- c("warfarin","rivaroxaban","rivaroxaban_bid")
    d <- bind_rows(lapply(arms, function(a)
      aps_sim(a, days = 60, delta = 0.01) %>% mutate(arm = a))) %>%
      filter(time > 60 - input$tr_days)
    ggplot(d, aes(time, ETPrel, colour = arm)) + geom_line(linewidth = 0.8) +
      scale_colour_manual(values = PAL, name = NULL) +
      labs(title = "Thrombin generation through the dosing interval",
           subtitle = "Rivaroxaban swings; warfarin is flat and much lower",
           x = "Days", y = "Relative ETP") + theme_aps()
  })
  output$t_traps <- renderTable(aps_traps_raps(mod), digits = 3)
  output$p_intens <- renderPlot({
    d <- aps_intensity() %>% select(INR, Thrombosis = thrombosis,
                                    Bleeding = bleeding, `Net harm` = net_harm) %>%
      pivot_longer(-INR)
    ggplot(d, aes(INR, value, colour = name)) + geom_line(linewidth = 1) +
      geom_point() + scale_colour_manual(values = PAL, name = NULL) +
      labs(title = "Warfarin intensity: the net-harm curve is flat, then rises",
           x = "Measured INR", y = "Events per 100 patient-years") + theme_aps()
  })

  # ---------------- 7 Obstetric ----------------------------------------------
  ob <- reactive(aps_obstetric(mod = mod))
  output$p_plac <- renderPlot({
    d <- bind_rows(lapply(names(APS_OB_LABEL), function(nm)
      aps_sim(nm, days = 280, delta = 2, params = list(preg = 1),
              events = aps_obstetric_regimen(nm)) %>% mutate(arm = APS_OB_LABEL[nm])))
    ggplot(d, aes(time, PLAC, colour = arm)) + geom_line(linewidth = 0.9) +
      scale_colour_manual(values = PAL, name = NULL) +
      labs(title = "Placental function through gestation", x = "Gestational day",
           y = "Function (1 = normal)") + theme_aps()
  })
  output$p_live <- renderPlot({
    ggplot(ob(), aes(reorder(label, live_birth), live_birth)) +
      geom_col(fill = PAL[3]) + coord_flip() +
      geom_hline(yintercept = c(42, 71), linetype = 2, colour = "grey30") +
      labs(title = "Live-birth rate (dashed: Rai 1997, 42% and 71%)",
           x = NULL, y = "%") + theme_aps()
  })
  output$t_ob <- renderTable(ob(), digits = 3)

  # ---------------- 8 CAPS ---------------------------------------------------
  caps <- reactive(aps_caps(input$caps_trig, input$caps_tx, days = 45,
                            therapy_start = input$caps_start, mod = mod))
  output$p_caps <- renderPlot({
    d <- caps() %>% select(time, C5a = C5A, NETs = NETS, Microthrombosis = MICROTHR,
                           Cytokines = INFLAM) %>% pivot_longer(-time)
    ggplot(d, aes(time, value, colour = name)) + geom_line(linewidth = 0.9) +
      scale_colour_manual(values = PAL, name = NULL) +
      labs(title = "The catastrophic loop", x = "Days", y = "Relative") + theme_aps()
  })
  output$p_caps_org <- renderPlot({
    d <- caps() %>% transmute(time, `Platelets (10^9/L)` = PLTCT,
                              `eGFR (mL/min)` = eGFR,
                              `Death probability (%)` = 100*P_caps_death) %>%
      pivot_longer(-time)
    ggplot(d, aes(time, value, colour = name)) + geom_line(linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y", ncol = 1) +
      scale_colour_manual(values = PAL, guide = "none") +
      labs(title = "Organ consequences", x = "Days", y = NULL) + theme_aps()
  })
  output$t_caps_delay <- renderTable({
    withProgress(message = "Simulating therapy delays", value = 0.3,
                 aps_caps_delay(input$caps_trig, delays = c(1, 3, 6, 12), mod = mod))
  }, digits = 2)

  # ---------------- 9 Nephropathy --------------------------------------------
  neph <- reactive({
    bind_rows(lapply(c("warfarin","sirolimus_warf","untreated"), function(a)
      aps_sim(a, days = input$ne_years*365, delta = 10) %>% mutate(arm = a)))
  })
  output$p_mtor <- renderPlot(gg_line(neph(), "MTOR",
    "Endothelial mTORC1 signal", "Fold healthy", 1))
  output$p_gfr <- renderPlot(gg_line(neph(), "eGFR",
    "Estimated GFR", "mL/min/1.73 m2"))
  output$t_neph <- renderTable(aps_nephropathy(mod), digits = 3)
}

shinyApp(ui, server)
