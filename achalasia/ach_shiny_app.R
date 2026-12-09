## ============================================================================
## Achalasia QSP Shiny Application (v2.0, validated 2026-12-09)
## Run from the repository root or from this directory:
##   shiny::runApp("achalasia/ach_shiny_app.R")
## The app sources ach_mrgsolve_model.R so that the dashboard and the script
## always use the identical ODE system.
## Tabs: Patient profile · PK · PD (LES / manometry) · Clinical endpoints ·
##       Scenario comparison · Biomarkers · Trial validation · About
## ============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(mrgsolve)
  library(dplyr)
  library(ggplot2)
  library(tidyr)
})

ACH_SOURCE_ONLY <- TRUE
.model_file <- c("ach_mrgsolve_model.R", file.path("achalasia", "ach_mrgsolve_model.R"))
.model_file <- .model_file[file.exists(.model_file)][1]
if (is.na(.model_file)) stop("ach_mrgsolve_model.R not found next to the app")
source(.model_file, local = TRUE)

theme_set(theme_bw(base_size = 13))
scn_names <- names(ach_scenarios)
drug_choices <- c("Isosorbide dinitrate SL" = "ISDN", "Nifedipine SL" = "NIF",
                  "Sildenafil PO" = "SIL", "Tadalafil PO (exploratory)" = "TAD")
drug_cmt  <- c(ISDN = "IDEP", NIF = "NDEP", SIL = "SDEP", TAD = "TDEP")
drug_conc <- c(ISDN = "CISDN", NIF = "CNIF", SIL = "CSIL", TAD = "CTAD")
drug_dose <- c(ISDN = 5, NIF = 20, SIL = 50, TAD = 20)

ui <- fluidPage(
  titlePanel("Achalasia (식도이완불능증) — QSP model v2"),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Patient"),
      selectInput("subtype", "Chicago v4.0 subtype",
                  c("Type I (classic)" = 1, "Type II (pan-pressurisation)" = 2,
                    "Type III (spastic)" = 3), selected = 2),
      sliderInput("inh0", "Residual inhibitory neurons (fraction of normal)",
                  0.02, 0.6, 0.15, 0.01),
      sliderInput("dur", "Symptom duration (years)", 0, 20, 3, 0.5),
      sliderInput("bw0", "Premorbid weight (kg)", 40, 120, 70, 1),
      h4("Individual response"),
      sliderInput("eff", "Procedural disruption efficacy (x)", 0.4, 2, 1, 0.05),
      sliderInput("thpd", "Half-life of dilation effect (years)", 0.5, 30, 6, 0.5),
      sliderInput("wach", "Cholinergic share of LES tone (BoNT target)", 0.2, 0.8, 0.55, 0.05),
      sliderInput("aetsus", "Reflux susceptibility (x)", 0.3, 3, 1, 0.1),
      selectInput("cyp", "CYP3A activity", c("Poor (0.5x)" = 0.5, "Normal" = 1,
                                             "Induced (2x)" = 2), selected = 1),
      sliderInput("years", "Horizon (years)", 0.5, 5, 2, 0.5)
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        ## ------------------------------------------------------------- 1
        tabPanel("Patient profile",
          h4("Untreated baseline (quasi-steady state at t = 0)"),
          tableOutput("tbl_base"),
          plotOutput("p_untreated", height = 380),
          helpText("Fast states (tone, retention, symptoms) start at their steady ",
                   "values; slow change comes only from continuing neuron loss and ",
                   "fixed dilatation.")),
        ## ------------------------------------------------------------- 2
        tabPanel("PK",
          fluidRow(
            column(4, selectInput("drug", "Drug", drug_choices)),
            column(4, numericInput("dose", "Dose (mg)", 5, min = 1, max = 100)),
            column(4, radioButtons("pkmode", "Regimen",
                                   c("Single dose" = "single",
                                     "3 days, before meals" = "multi"), inline = TRUE))),
          plotOutput("p_pk", height = 320),
          plotOutput("p_pk_les", height = 300),
          tableOutput("tbl_pk")),
        ## ------------------------------------------------------------- 3
        tabPanel("PD (LES / manometry)",
          selectInput("scn_pd", "Scenario", scn_names, selected = "POEM"),
          plotOutput("p_pd", height = 460),
          helpText("Dashed line: IRP 15 mmHg (Chicago v4.0 upper limit).")),
        ## ------------------------------------------------------------- 4
        tabPanel("Clinical endpoints",
          selectInput("scn_clin", "Scenario", scn_names,
                      selected = "Pneumatic dilation 30 + 35 mm"),
          plotOutput("p_eck", height = 360),
          plotOutput("p_wt", height = 260)),
        ## ------------------------------------------------------------- 5
        tabPanel("Scenario comparison",
          checkboxGroupInput("scn_multi", "Scenarios", scn_names, inline = TRUE,
            selected = c("No treatment", "Botulinum toxin 100 U",
                         "Pneumatic dilation 30 + 35 mm",
                         "Laparoscopic Heller myotomy + Dor", "POEM")),
          plotOutput("p_multi", height = 420),
          tableOutput("tbl_multi")),
        ## ------------------------------------------------------------- 6
        tabPanel("Biomarkers",
          selectInput("scn_bio", "Scenario", scn_names, selected = "POEM"),
          plotOutput("p_bio", height = 460),
          helpText("TBE5: barium column height 5 min after 200 mL (cm). AET > 6 % ",
                   "= abnormal acid exposure on pH-metry (Lyon consensus).")),
        ## ------------------------------------------------------------- 7
        tabPanel("Trial validation",
          fluidRow(column(4, sliderInput("nvp", "Virtual patients", 100, 400, 200, 50)),
                   column(4, br(), actionButton("run_vp", "Run trial replays",
                                                class = "btn-primary"))),
          tableOutput("tbl_trial"),
          plotOutput("p_trial", height = 340),
          helpText("Success = Eckardt score <= 3. PD with re-dilation follows the ",
                   "European Achalasia Trial: up to two re-dilation series when ",
                   "Eckardt > 3 at a 3-monthly check.")),
        ## ------------------------------------------------------------- 8
        tabPanel("About",
          h4("Model"),
          p("24 ODEs in hours: 4 oral/SL drugs (2 compartments each), intra-LES ",
            "botulinum toxin (free toxin + SNAP-25-cleaved fraction), myenteric ",
            "inflammation and inhibitory-neuron loss, LES tone, procedural ",
            "disruption (dilation heals, myotomy is durable), myotomy length over ",
            "the spastic body, fundoplication, oesophageal retention, reversible ",
            "and fixed dilatation, symptoms, weight, acid exposure and a ",
            "vasodilator adverse-effect index."),
          h4("Known limitations"),
          tags$ul(
            tags$li("Meal timing is time-averaged, so pre-prandial drug dosing is ",
                    "represented by its average effect on tone. The model predicts ",
                    "partial symptom relief with nitrates/nifedipine, whereas the ",
                    "only placebo-controlled crossover (Triadafilopoulos 1991) ",
                    "found none."),
            tags$li("Botulinum toxin: LES pressure fall is reproduced but the early ",
                    "symptomatic response (~80 % at 1 month) is under-predicted; ",
                    "Vaezi 1999 also observed symptom relief without objective change."),
            tags$li("PD single-series success at 2 y is higher than Ponds 2019 (54 %); ",
                    "the model is calibrated to the larger EAT, which allowed re-dilation."),
            tags$li("Tadalafil has no achalasia trial; its potency is scaled from ",
                    "sildenafil by unbound PDE5 IC50 and is exploratory.")),
          p("See ach_validation_report.md and ach_references.md.")
        )
      )
    )
  )
)

server <- function(input, output, session) {
  pars <- reactive({
    list(INH0 = input$inh0, DUR = input$dur, BW0 = input$bw0, EFF = input$eff,
         THPD = input$thpd, WACH = input$wach, AETSUS = input$aetsus,
         CYP3A = as.numeric(input$cyp))
  })
  sub <- reactive(as.integer(input$subtype))
  days <- reactive(round(input$years * 365))

  observeEvent(input$subtype, {
    updateSliderInput(session, "inh0", value = c(0.06, 0.15, 0.30)[sub()])
    updateSliderInput(session, "dur", value = c(6, 3, 2)[sub()])
  })
  observeEvent(input$drug, updateNumericInput(session, "dose", value = drug_dose[[input$drug]]))

  sim <- function(name, d = days()) {
    scn <- ach_scenarios[[name]]
    if (!is.null(scn$drug)) d <- min(d, 120)
    o <- ach_simulate(scn, days = d, subtype = sub(), par = pars())
    o$scenario <- name
    o
  }

  ## ---- 1. patient profile
  untreated <- reactive(sim("No treatment"))
  output$tbl_base <- renderTable({
    b <- untreated()[1, ]
    data.frame(Quantity = c("LES resting pressure (mmHg)", "IRP (mmHg)",
                            "Retained volume (mL)", "Eckardt score",
                            "TBE 5-min column (cm)", "Oesophageal diameter (cm)",
                            "Body weight (kg)"),
               Value = round(c(b$LESP, b$IRP, b$RET, b$ECK, b$TBE5, b$DIAM, b$BW), 1))
  })
  output$p_untreated <- renderPlot({
    untreated() %>% select(day, IRP, ECK, DIAM, TBE5) %>%
      pivot_longer(-day) %>%
      ggplot(aes(day / 365, value)) + geom_line(linewidth = 1, colour = "#B03A2E") +
      facet_wrap(~name, scales = "free_y") +
      labs(x = "Years", y = NULL, title = "Natural history without treatment")
  })

  ## ---- 2. PK
  pk_sim <- reactive({
    cm <- drug_cmt[[input$drug]]
    e <- if (input$pkmode == "single") ev(cmt = cm, amt = input$dose, time = 0.25)
         else if (input$drug == "TAD") ev(cmt = cm, amt = input$dose, time = 7, ii = 24, addl = 2)
         else Reduce(c, lapply(MEALS - 0.25, function(t)
           ev(cmt = cm, amt = input$dose, time = t, ii = 24, addl = 2)))
    h <- if (input$pkmode == "single") ifelse(input$drug == "TAD", 72, 8) else 72
    m <- param(ach_mod, modifyList(ach_subtype_param(sub()), pars()))
    mrgsim_df(m, events = e, end = h, delta = 1 / 12)
  })
  output$p_pk <- renderPlot({
    o <- pk_sim(); o$C <- o[[drug_conc[[input$drug]]]]
    ggplot(o, aes(time, C)) + geom_line(linewidth = 1, colour = "#1F618D") +
      labs(x = "Hours", y = "Plasma concentration (ng/mL)",
           title = paste(names(drug_choices)[drug_choices == input$drug], input$dose, "mg"))
  })
  output$p_pk_les <- renderPlot({
    o <- pk_sim()
    o %>% select(time, LESP, IRP) %>% pivot_longer(-time) %>%
      ggplot(aes(time, value, colour = name)) + geom_line(linewidth = 1) +
      geom_hline(yintercept = 15, linetype = 2) +
      labs(x = "Hours", y = "mmHg", colour = NULL, title = "LES pressure and IRP")
  })
  output$tbl_pk <- renderTable({
    o <- pk_sim(); C <- o[[drug_conc[[input$drug]]]]
    data.frame(Cmax_ng_mL = round(max(C), 1), Tmax_h = o$time[which.max(C)],
               LESP_nadir_pct = round(100 * (1 - min(o$LESP) / o$LESP[1]), 1),
               Peak_vasodilator_AE_index = round(max(o$VASO), 2))
  })

  ## ---- 3. PD
  output$p_pd <- renderPlot({
    o <- sim(input$scn_pd)
    o %>% transmute(day, `LES pressure (mmHg)` = LESP, `IRP (mmHg)` = IRP,
                    `EGJ conductance (0-1)` = GEGJ, `Sphincter disruption (0-1)` = DISR,
                    `BoNT-blocked terminals (0-1)` = SNAP,
                    `Inhibitory neurons (frac.)` = INH) %>%
      pivot_longer(-day) %>%
      ggplot(aes(day / 30.44, value)) + geom_line(linewidth = 1, colour = "#7D3C98") +
      geom_hline(data = data.frame(name = "IRP (mmHg)", y = 15), aes(yintercept = y),
                 linetype = 2) +
      facet_wrap(~name, scales = "free_y", ncol = 3) + labs(x = "Months", y = NULL)
  })

  ## ---- 4. clinical endpoints
  output$p_eck <- renderPlot({
    o <- sim(input$scn_clin)
    o %>% transmute(day, Dysphagia = DYS, Regurgitation = REG, `Chest pain` = CP,
                    `Weight loss` = WITEM) %>%
      pivot_longer(-day) %>%
      ggplot(aes(day / 30.44, value, fill = name)) + geom_area(alpha = 0.85) +
      geom_line(data = o, aes(day / 30.44, ECK), inherit.aes = FALSE, linewidth = 1) +
      geom_hline(yintercept = 3, linetype = 2) +
      labs(x = "Months", y = "Eckardt score", fill = "Item",
           title = "Eckardt components (unsmoothed items; black = Eckardt)")
  })
  output$p_wt <- renderPlot({
    o <- sim(input$scn_clin)
    ggplot(o, aes(day / 30.44, BW)) + geom_line(linewidth = 1, colour = "#117A65") +
      geom_hline(yintercept = input$bw0, linetype = 3) +
      labs(x = "Months", y = "Body weight (kg)")
  })

  ## ---- 5. comparison
  multi <- reactive({
    shiny::req(length(input$scn_multi) > 0)
    bind_rows(lapply(input$scn_multi, sim))
  })
  output$p_multi <- renderPlot({
    multi() %>% select(scenario, day, ECK, IRP) %>%
      pivot_longer(c(ECK, IRP)) %>%
      ggplot(aes(day / 30.44, value, colour = scenario)) + geom_line(linewidth = 1) +
      facet_wrap(~name, scales = "free_y", ncol = 1,
                 labeller = as_labeller(c(ECK = "Eckardt score", IRP = "IRP (mmHg)"))) +
      labs(x = "Months", y = NULL, colour = NULL) + theme(legend.position = "bottom")
  })
  output$tbl_multi <- renderTable({
    multi() %>% group_by(scenario) %>% slice_tail(n = 1) %>% ungroup() %>%
      transmute(Scenario = scenario, `Day` = round(day), `Eckardt` = round(ECK, 1),
                `IRP` = round(IRP, 1), `TBE5 (cm)` = round(TBE5, 1),
                `AET (%)` = round(AET, 1), `Weight (kg)` = round(BW, 1))
  })

  ## ---- 6. biomarkers
  output$p_bio <- renderPlot({
    o <- sim(input$scn_bio)
    o %>% transmute(day, `TBE 5-min column (cm)` = TBE5,
                    `Oesophageal diameter (cm)` = DIAM,
                    `Retained volume (mL)` = RET, `Acid exposure time (%)` = AET) %>%
      pivot_longer(-day) %>%
      ggplot(aes(day / 30.44, value)) + geom_line(linewidth = 1, colour = "#CA6F1E") +
      geom_hline(data = data.frame(name = "Acid exposure time (%)", y = 6),
                 aes(yintercept = y), linetype = 2) +
      facet_wrap(~name, scales = "free_y") + labs(x = "Months", y = NULL)
  })

  ## ---- 7. trial validation
  trial <- eventReactive(input$run_vp, {
    vp <- ach_vpop(input$nvp)
    withProgress(message = "Simulating virtual trials", value = 0, {
      r <- list()
      for (k in c("PD1", "PDRE", "LHM", "POEM", "BOTOX")) {
        r[[k]] <- switch(k,
          PD1 = ach_trial(vp, "PD", 2), PDRE = ach_trial(vp, "PD", 5, redilate = 2),
          LHM = ach_trial(vp, "LHM", 5), POEM = ach_trial(vp, "POEM", 2),
          BOTOX = ach_trial(vp, "BOTOX", 2))
        incProgress(0.2)
      }
    })
    r
  })
  output$tbl_trial <- renderTable({
    r <- trial()
    s <- function(o, y) round(100 * ach_success(o, y), 1)
    data.frame(
      Endpoint = c("PD single series, 2 y", "PD + re-dilation, 2 y", "PD + re-dilation, 5 y",
                   "LHM + Dor, 2 y", "LHM + Dor, 5 y", "POEM, 2 y", "BoNT 100 U, 1 y"),
      `Model (%)` = c(s(r$PD1, 2), s(r$PDRE, 2), s(r$PDRE, 5), s(r$LHM, 2), s(r$LHM, 5),
                      s(r$POEM, 2), s(r$BOTOX, 1)),
      `Observed (%)` = c("54 (Ponds 2019)", "86 (EAT 2011)", "82 (Moonen 2016)",
                         "90 (EAT) / 81.7 (Werner)", "84 (Moonen 2016)",
                         "92 (Ponds) / 83 (Werner)", "32 (Vaezi 1999)"),
      check.names = FALSE)
  })
  output$p_trial <- renderPlot({
    r <- trial()
    curve <- function(o, lab) o %>% group_by(time) %>%
      summarise(success = mean(ECK <= 3)) %>% mutate(arm = lab)
    bind_rows(curve(r$PDRE, "PD + re-dilation"), curve(r$LHM, "LHM + Dor"),
              curve(r$POEM, "POEM"), curve(r$BOTOX, "BoNT 100 U"),
              curve(r$PD1, "PD single series")) %>%
      filter(time > 0) %>%
      ggplot(aes(time / H_YR, 100 * success, colour = arm)) + geom_line(linewidth = 1) +
      geom_point() + labs(x = "Years", y = "Eckardt <= 3 (%)", colour = NULL) +
      coord_cartesian(ylim = c(0, 100))
  })
}

shinyApp(ui, server)
