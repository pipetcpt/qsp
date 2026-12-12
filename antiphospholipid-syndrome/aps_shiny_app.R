## =============================================================================
## aps_shiny_app.R — interactive dashboard for the APS QSP model (v2)
## 항인지질항체 증후군 QSP 대시보드
##
##   shiny::runApp("aps_shiny_app.R")        # from this directory
##
## The app SOURCES aps_sim.R and therefore runs the same compiled mrgsolve
## model as the validation suite.  v1 carried its own deSolve re-implementation
## of a different (and broken) model; nothing is re-implemented here.
##
## Dependencies: shiny, ggplot2, dplyr, tidyr, DT, mrgsolve, MASS.
## =============================================================================

suppressPackageStartupMessages({
  library(shiny); library(ggplot2); library(dplyr); library(tidyr); library(DT)
})

APP_DIR <- local({
  if (file.exists("aps_sim.R")) normalizePath(".") else {
    a <- commandArgs(trailingOnly = FALSE)
    f <- sub("^--file=", "", a[grep("^--file=", a)])
    d <- if (length(f)) dirname(f[1]) else "."
    normalizePath(d)
  }
})
source(file.path(APP_DIR, "aps_sim.R"), chdir = TRUE)

MOD <- aps_model()                       # typical patient (ETAs zeroed)
THEME <- theme_bw(base_size = 12) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))

ARMS <- c("Untreated"                        = "UNTREATED",
          "Aspirin 81 mg"                    = "ASPIRIN",
          "Warfarin (INR 2-3)"               = "WARFARIN",
          "Warfarin (INR 3-4)"               = "WARF_HIGH",
          "Warfarin + aspirin"               = "WARF_ASA",
          "Rivaroxaban 20 mg"                = "RIVAROXABAN",
          "Warfarin + hydroxychloroquine"    = "HCQ_WARF",
          "Hydroxychloroquine + aspirin"     = "HCQ_ALONE",
          "Enoxaparin 40 mg"                 = "LMWH",
          "Enoxaparin + aspirin"             = "LMWH_ASA",
          "Rituximab + warfarin"             = "RITUXIMAB",
          "Eculizumab + enoxaparin"          = "ECULIZUMAB",
          "Eculizumab rescue (day 10)"       = "ECU_RESCUE",
          "Sirolimus + warfarin"             = "SIROLIMUS")

patient_par <- function(input) list(
  TRIPLE   = as.numeric(input$triple),
  LA       = as.numeric(input$la),
  PRIORTHR = as.numeric(input$prior),
  PRIORART = as.numeric(input$priorart),
  SLE      = as.numeric(input$sle),
  MALE     = as.numeric(input$male),
  VTERF    = as.numeric(input$vterf),
  APL0     = input$apl0,
  WARFSENS = input$warfsens
)

ui <- fluidPage(
  titlePanel("Antiphospholipid Syndrome — QSP model (v2, validated 2026-12-12)"),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      h4("Patient"),
      checkboxInput("triple", "Triple-positive aPL profile", TRUE),
      checkboxInput("la",     "Lupus anticoagulant present", TRUE),
      checkboxInput("prior",  "Prior thrombosis (secondary prevention)", TRUE),
      checkboxInput("priorart", "Prior event was arterial", FALSE),
      checkboxInput("sle",    "Associated SLE", FALSE),
      checkboxInput("male",   "Male", FALSE),
      checkboxInput("vterf",  "Additional VTE risk factor", FALSE),
      sliderInput("apl0", "Baseline aPL titre (units)", 20, 160, 80, 5),
      sliderInput("warfsens", "Warfarin sensitivity (CYP2C9/VKORC1)",
                  0.4, 2.0, 1.0, 0.05),
      hr(),
      h4("Treatment"),
      selectInput("arm",  "Arm shown in the single-arm tabs",
                  choices = ARMS, selected = "WARFARIN"),
      selectInput("arms", "Arms compared", choices = ARMS, multiple = TRUE,
                  selected = c("UNTREATED", "WARFARIN", "RIVAROXABAN", "ASPIRIN")),
      sliderInput("warfdose", "Warfarin dose (mg/day)", 1, 12, 5, 0.5),
      sliderInput("years", "Follow-up (years)", 1, 10, 3, 1),
      hr(),
      h4("Virtual population"),
      sliderInput("npop", "Number of patients", 50, 600, 200, 50),
      actionButton("runpop", "Run population", class = "btn-primary"),
      hr(),
      helpText("Every curve on every tab is produced by the compiled mrgsolve",
               "model in aps_mrgsolve_model.R, run through aps_sim.R.")
    ),
    mainPanel(
      width = 9,
      tabsetPanel(
        id = "tabs",
        tabPanel("1 · Patient profile",
                 br(), DTOutput("profile"), br(),
                 plotOutput("baselineplot", height = "340px"),
                 htmlOutput("profiletext")),
        tabPanel("2 · Drug PK",
                 br(), plotOutput("pkplot", height = "560px"),
                 DTOutput("pktab")),
        tabPanel("3 · Coagulation (INR, anti-Xa, thrombin)",
                 br(), plotOutput("coagplot", height = "520px"),
                 DTOutput("rapstab")),
        tabPanel("4 · Immune biomarkers",
                 br(), plotOutput("biomarkerplot", height = "560px")),
        tabPanel("5 · Thrombotic endpoints",
                 br(), plotOutput("endpointplot", height = "480px"),
                 DTOutput("endpointtab")),
        tabPanel("6 · Scenario comparison",
                 br(), plotOutput("compareplot", height = "480px"),
                 DTOutput("comparetab")),
        tabPanel("7 · Obstetric APS",
                 br(), plotOutput("obplot", height = "440px"),
                 DTOutput("obtab")),
        tabPanel("8 · CAPS and nephropathy",
                 br(), plotOutput("capsplot", height = "380px"),
                 plotOutput("nefplot", height = "340px")),
        tabPanel("9 · Virtual population",
                 br(), plotOutput("popplot", height = "420px"),
                 DTOutput("poptab")),
        tabPanel("10 · Calibration",
                 br(), p("Targets from the validation suite (aps_validation.R)."),
                 DTOutput("caltab"))
      )
    )
  )
)

server <- function(input, output, session) {

  modp <- reactive(param(MOD, patient_par(input)))
  tend <- reactive(input$years * 365)

  ## single-arm run, with the user's warfarin dose substituted
  run_arm <- function(arm, days, fine = FALSE) {
    sc <- SCENARIOS[[arm]]
    e  <- sc$ev(days)
    if (!is.null(e) && arm %in% c("WARFARIN", "WARF_ASA", "HCQ_WARF",
                                  "RITUXIMAB", "SIROLIMUS")) {
      d <- as.data.frame(e)
      d$amt[d$cmt == CMT["WG"]] <- input$warfdose
      e <- as.ev(d[order(d$time), , drop = FALSE])
    }
    tg <- if (fine) grid_fine(days) else tgrid(0, days, 1)
    args <- list(x = modp(), tgrid = tg, recsort = 3)
    if (!is.null(e)) args$events <- e
    out <- as.data.frame(do.call(mrgsim, args))
    out$arm <- names(ARMS)[match(arm, ARMS)]
    out
  }

  cur  <- reactive(run_arm(input$arm, tend()))
  curf <- reactive(run_arm(input$arm, min(tend(), 30), fine = TRUE))

  ## NOTE: mrgsolve also exports req(), and aps_sim.R loads it after shiny, so
  ## shiny::req() must be called by its full name here.
  multi <- reactive({
    arms <- input$arms
    if (!length(arms)) arms <- input$arm
    shiny::validate(shiny::need(length(arms) > 0, "Choose at least one arm."))
    bind_rows(lapply(arms, run_arm, days = tend()))
  })

  ## ---------------------------------------------------------------- tab 1 ---
  output$profile <- renderDT({
    d <- cur()
    datatable(data.frame(
      Variable = c("aPL titre (units)", "Annexin-A5 shield", "Complement C5a",
                   "Endothelial TF", "Monocyte TF", "Platelet activation",
                   "NETs", "Platelet count (10^9/L)", "Baseline INR",
                   "Baseline ETP (nM*min)"),
      Baseline = round(c(d$APL[1], d$ANX[1], d$C5A[1], d$ECA[1], d$MTF[1],
                         d$PLTA[1], d$NET[1], d$PLTC[1], d$INR[1], d$ETPOUT[1]), 3)
    ), rownames = FALSE, options = list(dom = "t", pageLength = 12))
  })

  output$baselineplot <- renderPlot({
    d <- cur()
    bl <- data.frame(
      state = factor(c("C5a", "Endothelial TF", "Monocyte TF", "Platelet activation",
                       "NETs", "Annexin-A5 shield"),
                     levels = c("C5a", "Endothelial TF", "Monocyte TF",
                                "Platelet activation", "NETs", "Annexin-A5 shield")),
      value = c(d$C5A[1], d$ECA[1], d$MTF[1], d$PLTA[1], d$NET[1], d$ANX[1])
    )
    ggplot(bl, aes(state, value, fill = state)) +
      geom_col(show.legend = FALSE) +
      labs(title = "Effector set points at this patient's aPL titre",
           x = NULL, y = "relative to a healthy subject") + THEME +
      theme(axis.text.x = element_text(angle = 20, hjust = 1))
  })

  output$profiletext <- renderUI({
    d <- cur()
    HTML(sprintf(
      "<p><b>Reading:</b> the annexin-A5 shield sits at %.2f of normal (Rand 2010),
       which is what makes the platelet surface available; the lupus anticoagulant
       raises the measured INR to %.2f before any drug is given. Predicted
       %d-year thrombosis incidence on <i>%s</i>: <b>%.1f %%</b>
       (venous %.1f %%, arterial %.1f %%).</p>",
      d$ANX[1], d$INR[1], input$years, names(ARMS)[match(input$arm, ARMS)],
      tail(d$INC_TE, 1), tail(d$INC_V, 1), tail(d$INC_A, 1)))
  })

  ## ---------------------------------------------------------------- tab 2 ---
  output$pkplot <- renderPlot({
    pk <- list(
      "Warfarin (mg/L)"            = run_arm("WARFARIN",    30, TRUE)  %>% transmute(time, value = CW),
      "Rivaroxaban (ng/mL)"        = run_arm("RIVAROXABAN", 14, TRUE)  %>% transmute(time, value = CRIVA),
      "Enoxaparin anti-Xa (IU/mL)" = run_arm("LMWH",         5, TRUE)  %>% transmute(time, value = AXA),
      "Hydroxychloroquine (ng/mL)" = run_arm("HCQ_ALONE",  365, FALSE) %>% transmute(time, value = CHCQ),
      "Rituximab (ug/mL)"          = run_arm("RITUXIMAB",  365, FALSE) %>% transmute(time, value = CRTX),
      "Platelet COX-1 left (%)"    = run_arm("ASPIRIN",     30, TRUE)  %>% transmute(time, value = TXB2)
    )
    d <- bind_rows(lapply(names(pk), function(n) mutate(pk[[n]], drug = n)))
    ggplot(d, aes(time, value)) + geom_line(linewidth = 0.9, colour = "#1565C0") +
      facet_wrap(~drug, scales = "free", ncol = 2) +
      labs(title = "Drug exposure in the typical patient", x = "days", y = NULL) + THEME
  })

  output$pktab <- renderDT({
    w <- run_arm("WARFARIN", 30, TRUE); r <- run_arm("RIVAROXABAN", 14, TRUE)
    e <- run_arm("LMWH", 5, TRUE);      h <- run_arm("HCQ_ALONE", 365)
    rd <- r[r$time >= 13, ]; ed <- e[e$time <= 1, ]
    datatable(data.frame(
      Drug  = c("Warfarin", "Rivaroxaban", "Enoxaparin 40 mg", "Hydroxychloroquine"),
      Metric = c("steady-state concentration / INR", "Cmax / trough",
                 "peak anti-Xa / time of peak", "whole-blood Css"),
      Value = c(sprintf("%.2f mg/L / INR %.2f", tail(w$CW, 1), tail(w$INR, 1)),
                sprintf("%.0f / %.0f ng/mL", max(rd$CRIVA), min(rd$CRIVA)),
                sprintf("%.2f IU/mL at %.1f h", max(ed$AXA),
                        ed$time[which.max(ed$AXA)] * 24),
                sprintf("%.0f ng/mL", tail(h$CHCQ, 1))),
      Source = c("Hamberg 2007", "Mueck 2014", "Frydman 1988", "Tett 1989")
    ), rownames = FALSE, options = list(dom = "t"))
  })

  ## ---------------------------------------------------------------- tab 3 ---
  output$coagplot <- renderPlot({
    d <- multi() %>% filter(time <= min(tend(), 180)) %>%
      select(time, arm, INR, AXA, ETPOUT, PEAKTH) %>%
      pivot_longer(c(INR, AXA, ETPOUT, PEAKTH))
    lab <- c(INR = "INR", AXA = "anti-Xa (IU/mL)", ETPOUT = "ETP (nM*min)",
             PEAKTH = "peak thrombin (nM)")
    d$name <- factor(lab[d$name], levels = lab)
    ggplot(d, aes(time, value, colour = arm)) + geom_line(linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y") +
      labs(title = "Coagulation read-outs", x = "days", y = NULL, colour = NULL) + THEME
  })

  output$rapstab <- renderDT({
    raps <- analysis_raps(modp())
    datatable(data.frame(
      Arm = raps$arm,
      `ETP (model)` = round(raps$ETP), `ETP (RAPS)` = c(548, 1086),
      `peak thrombin (model)` = round(raps$peak, 1), `peak (RAPS)` = c(86, 56),
      check.names = FALSE
    ), rownames = FALSE, caption = "RAPS day 42 (Cohen 2016)",
    options = list(dom = "t"))
  })

  ## ---------------------------------------------------------------- tab 4 ---
  output$biomarkerplot <- renderPlot({
    d <- multi() %>% select(time, arm, APL_PCT, BCELL_PCT, C5A, ANX, PLTA, NET) %>%
      pivot_longer(-c(time, arm))
    lab <- c(APL_PCT = "aPL titre (% of baseline)", BCELL_PCT = "CD20+ B cells (%)",
             C5A = "complement C5a", ANX = "annexin-A5 shield",
             PLTA = "platelet activation", NET = "NETs")
    d$name <- factor(lab[d$name], levels = lab)
    ggplot(d, aes(time / 365, value, colour = arm)) + geom_line(linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y") +
      labs(title = "Immune and endothelial biomarkers", x = "years", y = NULL,
           colour = NULL) + THEME
  })

  ## ---------------------------------------------------------------- tab 5 ---
  output$endpointplot <- renderPlot({
    d <- multi() %>% select(time, arm, INC_V, INC_A, INC_TE) %>%
      pivot_longer(-c(time, arm))
    lab <- c(INC_V = "venous", INC_A = "arterial", INC_TE = "any thromboembolism")
    d$name <- factor(lab[d$name], levels = lab)
    ggplot(d, aes(time / 365, value, colour = arm)) + geom_line(linewidth = 1) +
      facet_wrap(~name) +
      labs(title = "Cumulative thrombosis incidence",
           subtitle = "the two arms respond to different treatments: this is the TRAPS result",
           x = "years", y = "%", colour = NULL) + THEME
  })

  output$endpointtab <- renderDT({
    d <- multi() %>% group_by(arm) %>% filter(time == max(time)) %>%
      transmute(arm, venous = round(INC_V, 2), arterial = round(INC_A, 2),
                total = round(INC_TE, 2), INR = round(INR, 2),
                ETP = round(ETPOUT)) %>% ungroup()
    datatable(d, rownames = FALSE,
              caption = sprintf("At %d years", input$years), options = list(dom = "t"))
  })

  ## ---------------------------------------------------------------- tab 6 ---
  output$compareplot <- renderPlot({
    d <- multi() %>% group_by(arm) %>% filter(time == max(time)) %>% ungroup() %>%
      select(arm, venous = INC_V, arterial = INC_A) %>%
      pivot_longer(-arm)
    ggplot(d, aes(reorder(arm, value), value, fill = name)) +
      geom_col() + coord_flip() +
      scale_fill_manual(values = c(venous = "#1565C0", arterial = "#C62828")) +
      labs(title = sprintf("Thrombosis at %d years by arm", input$years),
           x = NULL, y = "%", fill = NULL) + THEME
  })

  output$comparetab <- renderDT({
    d <- multi() %>% group_by(arm) %>% filter(time == max(time)) %>%
      transmute(arm, `venous %` = round(INC_V, 2), `arterial %` = round(INC_A, 2),
                `total %` = round(INC_TE, 2),
                `aPL % of baseline` = round(APL_PCT, 1),
                `platelet count` = round(PLTC)) %>% ungroup()
    datatable(d, rownames = FALSE, options = list(dom = "t"))
  })

  ## ---------------------------------------------------------------- tab 7 ---
  obruns <- reactive({
    arms <- c("UNTREATED", "ASPIRIN", "LMWH", "LMWH_ASA", "HCQ_ALONE")
    bind_rows(lapply(arms, function(a) {
      sc <- SCENARIOS[[a]]; e <- sc$ev(266)
      args <- list(x = param(modp(), PREG = 1), tgrid = tgrid(0, 266, 1), recsort = 3)
      if (!is.null(e)) args$events <- e
      o <- as.data.frame(do.call(mrgsim, args))
      o$arm <- names(ARMS)[match(a, ARMS)]
      o
    }))
  })

  output$obplot <- renderPlot({
    d <- obruns() %>% select(time, arm, LIVEBIRTH, PLACENTA) %>%
      pivot_longer(-c(time, arm))
    lab <- c(LIVEBIRTH = "live-birth probability (%)",
             PLACENTA = "trophoblast function (% of normal)")
    d$name <- factor(lab[d$name], levels = lab)
    ggplot(d, aes(time, value, colour = arm)) + geom_line(linewidth = 1) +
      facet_wrap(~name, scales = "free_y") +
      labs(title = "Obstetric APS over one gestation",
           subtitle = "heparin acts here through complement, not anticoagulation (Girardi 2004)",
           x = "days of gestation", y = NULL, colour = NULL) + THEME
  })

  output$obtab <- renderDT({
    d <- obruns() %>% group_by(arm) %>% filter(time == max(time)) %>%
      transmute(arm, `live birth %` = round(LIVEBIRTH, 1),
                `trophoblast %` = round(PLACENTA, 1)) %>% ungroup()
    d$`published` <- c("", "42 % (Rai 1997)", "", "71 % (Rai) / 80 % (Kutteh)",
                       "")[seq_len(nrow(d))]
    datatable(d, rownames = FALSE, options = list(dom = "t"))
  })

  ## ---------------------------------------------------------------- tab 8 ---
  output$capsplot <- renderPlot({
    arms <- c("LMWH", "ECULIZUMAB", "ECU_RESCUE")
    d <- bind_rows(lapply(arms, function(a) {
      sc <- SCENARIOS[[a]]
      o <- as.data.frame(mrgsim(param(modp(), CAPSTRIG = 1, TCAPS = 7),
                                events = sc$ev(60), tgrid = tgrid(0, 60, 0.5),
                                recsort = 3))
      o$arm <- names(ARMS)[match(a, ARMS)]; o
    }))
    ggplot(d, aes(time, CAPSIDX, colour = arm)) + geom_line(linewidth = 1) +
      geom_hline(yintercept = param(MOD)$CAPSFATAL, linetype = "dashed",
                 colour = "#C62828") +
      annotate("text", x = 45, y = param(MOD)$CAPSFATAL + 0.03,
               label = "fatal-episode threshold", colour = "#C62828", size = 3.5) +
      labs(title = "Catastrophic APS after a trigger on day 7",
           x = "days", y = "CAPS activity index", colour = NULL) + THEME
  })

  output$nefplot <- renderPlot({
    d <- bind_rows(run_arm("WARFARIN", 4380), run_arm("SIROLIMUS", 4380)) %>%
      select(time, arm, APSN, GRAFT) %>% pivot_longer(-c(time, arm))
    lab <- c(APSN = "vascular lesion burden (%)", GRAFT = "kidney survival (%)")
    d$name <- factor(lab[d$name], levels = lab)
    ggplot(d, aes(time / 30.4, value, colour = arm)) + geom_line(linewidth = 1) +
      facet_wrap(~name, scales = "free_y") +
      labs(title = "APS nephropathy and the mTORC pathway (Canaud 2014)",
           x = "months", y = NULL, colour = NULL) + THEME
  })

  ## ---------------------------------------------------------------- tab 9 ---
  pop <- eventReactive(input$runpop, {
    p <- vpop(input$npop, prior = as.numeric(input$prior))
    p$TRIPLE <- as.numeric(input$triple); p$LA <- as.numeric(input$la)
    arms <- intersect(input$arms, names(SCENARIOS))
    if (!length(arms)) arms <- c("UNTREATED", "WARFARIN")
    bind_rows(lapply(arms, function(a) {
      o <- sim_pop(a, p, tend(), times = seq(365, tend(), by = 365))
      o$arm <- names(ARMS)[match(a, ARMS)]; o
    }))
  })

  output$popplot <- renderPlot({
    d <- pop() %>% filter(time > 0) %>% group_by(arm, time) %>%
      summarise(incidence = 100 * mean(1 - exp(-(CUMV + CUMA))), .groups = "drop")
    ggplot(d, aes(time / 365, incidence, colour = arm)) +
      geom_line(linewidth = 1) + geom_point(size = 2) +
      labs(title = sprintf("Virtual population (n = %d per arm)", input$npop),
           x = "years", y = "cumulative thrombosis (%)", colour = NULL) + THEME
  })

  output$poptab <- renderDT({
    d <- pop() %>% group_by(arm) %>% filter(time == max(time)) %>%
      summarise(`thrombosis %` = round(100 * mean(1 - exp(-(CUMV + CUMA))), 2),
                `venous %` = round(100 * mean(1 - exp(-CUMV)), 2),
                `arterial %` = round(100 * mean(1 - exp(-CUMA)), 2),
                `median INR` = round(median(INR), 2), .groups = "drop")
    datatable(d, rownames = FALSE, options = list(dom = "t"))
  })

  ## --------------------------------------------------------------- tab 10 ---
  output$caltab <- renderDT({
    f <- file.path(APP_DIR, "aps_calibration.csv")
    if (!file.exists(f))
      return(datatable(data.frame(
        note = "Run `Rscript aps_validation.R` to generate aps_calibration.csv"),
        rownames = FALSE, options = list(dom = "t")))
    datatable(read.csv(f), rownames = FALSE,
              options = list(pageLength = 25, scrollX = TRUE))
  })
}

shinyApp(ui, server)
