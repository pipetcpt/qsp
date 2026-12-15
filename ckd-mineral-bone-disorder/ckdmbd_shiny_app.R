## =============================================================================
##  ckdmbd_shiny_app.R — CKD-MBD QSP dashboard (v2)
##  만성신장병-미네랄골질환 QSP 대시보드
##
##  8 tabs
##    1  Patient & regimen     — who is being dialysed, on what diet, on what drugs
##    2  Dialysis week         — the sawtooth nobody sees between monthly labs
##    3  Pharmacokinetics      — the four drug concentrations that drive everything
##    4  Mineral axis          — Pi, Ca, PTH, calcitriol, FGF23, Klotho
##    5  Parathyroid           — the Ca-PTH set-point curve and gland mass
##    6  Bone                  — turnover markers, BMD, mineralisation, the U curve
##    7  Vessels & outcomes    — calcification, KDIGO targets, relative hazards
##    8  Scenario comparison   — the ten-scenario library side by side
##
##  Run with:  shiny::runApp("ckdmbd_shiny_app.R")
##  Requires:  shiny, mrgsolve, ggplot2, dplyr, tidyr
##  The model is NOT duplicated here: it is sourced from the model file, so the
##  app and the scenario library can never drift apart (they did in v1).
## =============================================================================

library(shiny)
library(mrgsolve)
library(ggplot2)
library(dplyr)
library(tidyr)

source("ckdmbd_mrgsolve_model.R", local = FALSE)

THEME <- theme_bw(base_size = 12) +
  theme(legend.position = "bottom", strip.background = element_rect(fill = "grey92"))

PAL <- c("#1b6ca8", "#c0392b", "#148f77", "#8e44ad", "#d68910", "#2c3e50")

## ---- baseline phenotypes, built once at start-up ---------------------------
message("building baseline phenotypes (about 20 s) ...")
ST <- list(
  healthy = NORMAL_INIT,
  g4      = ckdmbd_runin(covs = CKD4_COVS,  years = 6, vc0 = 40),
  g5d     = ckdmbd_runin(covs = CKD5D_COVS, years = 6, vc0 = 120)
)
HL_COVS <- list(GFR = 90, HD = 0, PI_IN = 1000, D25_SUN = 1, DOSE_SEV = 0)
BASE_COVS <- list(healthy = HL_COVS, g4 = CKD4_COVS, g5d = CKD5D_COVS)

lab <- function(x, d = 2) formatC(x, format = "f", digits = d)

ui <- fluidPage(
  titlePanel("CKD-MBD QSP model — 만성신장병 미네랄골질환 (v2)"),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      selectInput("phen", "Patient / 환자",
                  c("CKD G5D on haemodialysis" = "g5d",
                    "CKD G4, not on dialysis"  = "g4",
                    "Healthy control"          = "healthy")),
      sliderInput("days", "Simulation length (days)", 28, 730, 365, step = 7),
      hr(),
      h5("Diet & dialysis"),
      sliderInput("pi_in",  "Dietary phosphorus (mg/day)", 600, 2000, 1000, 50),
      sliderInput("ca_in",  "Dietary calcium (mg/day)", 300, 2000, 800, 50),
      sliderInput("ca_dial","Dialysate calcium (mmol/L)", 1.0, 1.75, 1.25, 0.125),
      sliderInput("hd_dur", "Session length (h)", 2, 8, 4, 0.5),
      hr(),
      h5("Phosphate binders"),
      sliderInput("sev", "Sevelamer (mg/day)", 0, 9600, 2400, 400),
      sliderInput("cab", "Calcium carbonate (mg elemental Ca/day)", 0, 2400, 0, 100),
      hr(),
      h5("PTH-lowering therapy"),
      sliderInput("cin",  "Cinacalcet (mg/day, oral)", 0, 180, 0, 30),
      sliderInput("etel", "Etelcalcetide (mg IV, 3x/week)", 0, 15, 0, 2.5),
      sliderInput("par",  "Paricalcitol (mcg IV, 3x/week)", 0, 12, 0, 1),
      hr(),
      h5("Bone & vitamin D"),
      sliderInput("chol", "Cholecalciferol (IU/day)", 0, 6000, 0, 500),
      sliderInput("den",  "Denosumab (mg SC, every 6 months)", 0, 120, 0, 60),
      hr(),
      helpText("Labs are reported pre-dialysis, after the long interdialytic",
               "interval, which is where the clinic draws them.")
    ),
    mainPanel(
      width = 9,
      tabsetPanel(
        id = "tabs",
        tabPanel("1 Patient & regimen",
                 br(), verbatimTextOutput("profile"),
                 h4("Pre-dialysis laboratory panel"),
                 tableOutput("labs")),
        tabPanel("2 Dialysis week",
                 br(), plotOutput("wkplot", height = "520px"),
                 helpText("Two weeks at steady state. Shaded bars are dialysis",
                          "sessions. The monthly blood test only ever sees the",
                          "right-hand end of the long interval.")),
        tabPanel("3 Pharmacokinetics", br(), plotOutput("pk", height = "520px")),
        tabPanel("4 Mineral axis",     br(), plotOutput("mineral", height = "560px")),
        tabPanel("5 Parathyroid",
                 br(), fluidRow(column(6, plotOutput("setpoint", height = "380px")),
                                column(6, plotOutput("gland", height = "380px"))),
                 helpText("Left: the secretion curve the model actually uses, with",
                          "the patient's operating point. A calcimimetic moves the",
                          "curve left; hypocalcaemia moves the point left along it.")),
        tabPanel("6 Bone",
                 br(), plotOutput("bone", height = "420px"),
                 h4("Turnover vs PTH — the U-shaped risk"),
                 plotOutput("ucurve", height = "300px")),
        tabPanel("7 Vessels & outcomes",
                 br(), plotOutput("vasc", height = "400px"),
                 h4("KDIGO 2017 targets and relative hazards"),
                 tableOutput("targets")),
        tabPanel("8 Scenario comparison",
                 br(), checkboxGroupInput(
                   "scn", "Scenarios", choices = names(CKDMBD_SCENARIOS),
                   selected = names(CKDMBD_SCENARIOS)[c(2, 3, 4, 6, 9)], inline = FALSE),
                 selectInput("scnvar", "Variable",
                             c("iPTH" = "iPTH", "Phosphate" = "sPi",
                               "Corrected calcium" = "sCaCor",
                               "Ca x Pi" = "CaxP", "FGF23" = "sFGF23",
                               "1,25(OH)2D" = "s125D", "25(OH)D" = "s25D",
                               "Measured BMD" = "BMDobs",
                               "Calcification" = "VCsc",
                               "CTX" = "CTX", "BSAP" = "BSAP"),
                             selected = "iPTH"),
                 plotOutput("scnplot", height = "480px"))
      )
    )
  )
)

server <- function(input, output, session) {

  covs <- reactive({
    base <- BASE_COVS[[input$phen]]
    modifyList(base, list(
      PI_IN = input$pi_in, CA_IN = input$ca_in, CA_DIAL = input$ca_dial,
      HD_DUR = input$hd_dur, DOSE_SEV = input$sev, DOSE_CAB = input$cab))
  })

  sim <- reactive({
    withProgress(message = "simulating", value = 0.5, {
      ckdmbd_run(ST[[input$phen]], days = input$days, delta = 2,
                 covs = covs(), cin = input$cin, etel = input$etel,
                 par = input$par, den = input$den, chol = input$chol)
    })
  })

  base_labs <- reactive(ckdmbd_labs(ST[[input$phen]], BASE_COVS[[input$phen]]))
  pre <- reactive(ckdmbd_predialysis(sim()))

  output$profile <- renderPrint({
    cv <- covs(); b <- base_labs()
    cat("Phenotype      :", switch(input$phen, healthy = "healthy control",
                                   g4 = "CKD G4 (GFR 20), not on dialysis",
                                   g5d = "CKD G5D, thrice-weekly haemodialysis"), "\n")
    cat("Residual GFR   :", cv$GFR, "mL/min/1.73m2\n")
    cat("Dialysis       :", if (cv$HD > 0) paste0("3 x ", cv$HD_DUR,
        " h/week, dialysate Ca ", cv$CA_DIAL, " mmol/L") else "none", "\n")
    cat("Diet           :", input$pi_in, "mg P/day,", input$ca_in, "mg Ca/day\n")
    cat("Binders        : sevelamer", input$sev, "mg/d; calcium carbonate",
        input$cab, "mg Ca/d\n")
    cat("PTH therapy    : cinacalcet", input$cin, "mg/d; etelcalcetide",
        input$etel, "mg 3x/wk; paricalcitol", input$par, "mcg 3x/wk\n")
    cat("Bone/vitamin D : cholecalciferol", input$chol, "IU/d; denosumab",
        input$den, "mg q6mo\n\n")
    cat("Untreated baseline iPTH", lab(b$iPTH, 0), "pg/mL, phosphate",
        lab(b$sPi), "mg/dL, corrected calcium", lab(b$sCaCor), "mg/dL\n")
  })

  output$labs <- renderTable({
    b <- base_labs(); p <- pre(); e <- p[nrow(p), ]
    data.frame(
      Analyte = c("iPTH (pg/mL)", "Phosphate (mg/dL)", "Corrected Ca (mg/dL)",
                  "Ionised Ca (mmol/L)", "Ca x Pi (mg2/dL2)",
                  "1,25(OH)2D (pg/mL)", "25(OH)D (ng/mL)", "FGF23 (pg/mL)",
                  "Soluble Klotho (x normal)", "Parathyroid mass (x normal)",
                  "BSAP (U/L)", "CTX (ng/mL)", "Measured BMD (x normal)",
                  "Calcification score (AU)"),
      Baseline = c(b$iPTH, b$sPi, b$sCaCor, b$sCaion, b$CaxP, b$s125D, b$s25D,
                   b$sFGF23, b$sKL, b$PTGm, b$BSAP, b$CTX, b$BMDobs, b$VCsc),
      `On this regimen` = c(e$iPTH, e$sPi, e$sCaCor, e$sCaion, e$CaxP, e$s125D,
                            e$s25D, e$sFGF23, e$sKL, e$PTGm, e$BSAP, e$CTX,
                            e$BMDobs, e$VCsc),
      check.names = FALSE)
  }, digits = 3)

  output$wkplot <- renderPlot({
    o <- sim()
    tmax <- max(o$time); w <- o[o$time >= tmax - 14*24, ]
    w$day <- (w$time - (tmax - 14*24))/24
    d <- w %>% select(day, `Phosphate (mg/dL)` = sPi,
                      `Corrected calcium (mg/dL)` = sCaCor,
                      `iPTH (pg/mL)` = iPTH, `Ca x Pi` = CaxP) %>%
      pivot_longer(-day)
    hdur <- covs()$HD_DUR
    hd <- if (covs()$HD > 0 && length(hdur) == 1 && is.finite(hdur)) {
      st <- c(0, 2, 4, 7, 9, 11)
      data.frame(x1 = st, x2 = st + hdur/24)
    } else NULL
    p <- ggplot(d, aes(day, value))
    if (!is.null(hd)) p <- p + geom_rect(data = hd, inherit.aes = FALSE,
      aes(xmin = x1, xmax = x2, ymin = -Inf, ymax = Inf), fill = "grey85")
    p + geom_line(colour = PAL[1], linewidth = 0.8) +
      facet_wrap(~name, scales = "free_y") +
      labs(x = "day of the dialysis fortnight", y = NULL,
           title = "Two weeks at the end of the simulation") + THEME
  })

  output$pk <- renderPlot({
    o <- sim(); o$day <- o$time/24
    d <- o %>% select(day, `Cinacalcet (ng/mL)` = C_CIN,
                      `Etelcalcetide (ng/mL)` = C_ETEL,
                      `Paricalcitol (ng/mL)` = C_PAR,
                      `Denosumab (mg/L)` = C_DEN) %>% pivot_longer(-day)
    ggplot(d, aes(day, value)) + geom_line(colour = PAL[2], linewidth = 0.7) +
      facet_wrap(~name, scales = "free_y") +
      labs(x = "day", y = NULL, title = "Drug concentrations") + THEME
  })

  output$mineral <- renderPlot({
    p <- pre(); p$day <- p$time/24
    d <- p %>% select(day, `Phosphate (mg/dL)` = sPi,
                      `Corrected calcium (mg/dL)` = sCaCor,
                      `iPTH (pg/mL)` = iPTH, `1,25(OH)2D (pg/mL)` = s125D,
                      `25(OH)D (ng/mL)` = s25D, `FGF23 (pg/mL)` = sFGF23,
                      `Soluble Klotho (x normal)` = sKL,
                      `Ca x Pi (mg2/dL2)` = CaxP) %>% pivot_longer(-day)
    ggplot(d, aes(day, value)) + geom_line(colour = PAL[3], linewidth = 0.8) +
      facet_wrap(~name, scales = "free_y", ncol = 4) +
      labs(x = "day (pre-dialysis samples)", y = NULL) + THEME
  })

  output$setpoint <- renderPlot({
    p <- pre(); e <- p[nrow(p), ]
    pp <- as.list(param(mod))
    calmim <- min(0.45,
      pp$EMAX_CIN*e$C_CIN/(pp$EC50_CIN + e$C_CIN) +
      pp$EMAX_ETE*e$C_ETEL/(pp$EC50_ETE + e$C_ETEL))
    ci <- seq(0.6, 1.8, 0.005)
    f <- function(set) pp$PTHMIN + (1 - pp$PTHMIN)/(1 + (ci/set)^pp$NH_PTH)
    d <- rbind(
      data.frame(ci = ci, y = f(pp$SET0), curve = "native set point"),
      data.frame(ci = ci, y = f(pp$SET0*(1 - calmim)),
                 curve = sprintf("with calcimimetic (shift %.0f %%)", 100*calmim)))
    ggplot(d, aes(ci, y, colour = curve)) + geom_line(linewidth = 0.9) +
      geom_vline(xintercept = e$sCaion, linetype = 2) +
      scale_colour_manual(values = PAL[c(1, 2)]) +
      labs(x = "ionised calcium (mmol/L)",
           y = "fraction of maximal PTH secretion",
           title = "Calcium-PTH secretion curve") + THEME
  })

  output$gland <- renderPlot({
    p <- pre(); p$day <- p$time/24
    d <- p %>% select(day, `Gland mass (x normal)` = PTGm,
                      `iPTH (pg/mL)` = iPTH) %>% pivot_longer(-day)
    ggplot(d, aes(day, value)) + geom_line(colour = PAL[4], linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y", ncol = 1) +
      labs(x = "day", y = NULL, title = "Parathyroid gland") + THEME
  })

  output$bone <- renderPlot({
    p <- pre(); p$day <- p$time/24
    d <- p %>% select(day, `BSAP (U/L)` = BSAP, `CTX (ng/mL)` = CTX,
                      `Measured BMD (x normal)` = BMDobs,
                      `T-score` = Tscore) %>% pivot_longer(-day)
    ggplot(d, aes(day, value)) + geom_line(colour = PAL[5], linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y") +
      labs(x = "day", y = NULL, title = "Bone turnover and density") + THEME
  })

  output$ucurve <- renderPlot({
    p <- pre(); e <- p[nrow(p), ]
    pth <- seq(5, 1500, 5)
    pp <- as.list(param(mod))
    r <- ifelse(pth/pp$PTH_N < 1, (pth/pp$PTH_N)^pp$HPTH_B,
                1 + pp$RMAX_B*(pth/pp$PTH_N - 1)^pp$HR_B /
                  (pp$KR_B^pp$HR_B + (pth/pp$PTH_N - 1)^pp$HR_B))
    d <- data.frame(pth = pth, turnover = r)
    ggplot(d, aes(pth, turnover)) + geom_line(colour = PAL[6], linewidth = 0.9) +
      annotate("rect", xmin = 130, xmax = 585, ymin = -Inf, ymax = Inf,
               alpha = 0.12, fill = "#148f77") +
      geom_point(data = data.frame(pth = e$iPTH, turnover = e$CTX/0.30),
                 size = 3, colour = PAL[2]) +
      scale_x_log10() +
      labs(x = "iPTH (pg/mL, log scale)",
           y = "osteoclastic turnover (x normal)",
           title = "Green band = KDIGO 2-9x ULN; red point = this patient",
           subtitle = "left of the band is adynamic bone, right is osteitis fibrosa") +
      THEME
  })

  output$vasc <- renderPlot({
    p <- pre(); p$day <- p$time/24
    d <- p %>% select(day, `Calcification score (AU)` = VCsc,
                      `Ca x Pi (mg2/dL2)` = CaxP,
                      `Relative CV hazard` = RH_CV,
                      `Relative fracture hazard` = RH_FX) %>% pivot_longer(-day)
    ggplot(d, aes(day, value)) + geom_line(colour = PAL[2], linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y") +
      labs(x = "day", y = NULL) + THEME
  })

  output$targets <- renderTable({
    p <- pre(); e <- p[nrow(p), ]
    data.frame(
      Target = c("iPTH 2-9 x ULN (130-585 pg/mL)", "Phosphate <= 5.5 mg/dL",
                 "Corrected calcium 8.4-10.2 mg/dL", "25(OH)D >= 20 ng/mL"),
      Value = c(lab(e$iPTH, 0), lab(e$sPi), lab(e$sCaCor), lab(e$s25D, 1)),
      Met = ifelse(c(e$OK_PTH, e$OK_PI, e$OK_CA, e$OK_25D) > 0.5, "yes", "no"),
      `Time in target over the run (%)` =
        c(lab(100*mean(p$OK_PTH), 0), lab(100*mean(p$OK_PI), 0),
          lab(100*mean(p$OK_CA), 0), lab(100*mean(p$OK_25D), 0)),
      check.names = FALSE)
  })

  scn <- reactive({
    shiny::req(length(input$scn) > 0)
    withProgress(message = "running scenarios", value = 0.5, {
      ckdmbd_scenarios(days = min(input$days, 365), verbose = FALSE,
                       which = input$scn)
    })
  })

  output$scnplot <- renderPlot({
    s <- scn()
    d <- s %>% group_by(Scenario) %>%
      group_modify(~ckdmbd_predialysis(as.data.frame(.x))) %>% ungroup()
    d$day <- d$time/24
    d$y <- d[[input$scnvar]]
    ggplot(d, aes(day, y, colour = Scenario)) +
      geom_line(linewidth = 0.9) +
      labs(x = "day (pre-dialysis samples)", y = input$scnvar) +
      guides(colour = guide_legend(ncol = 2)) + THEME
  })
}

shinyApp(ui, server)
