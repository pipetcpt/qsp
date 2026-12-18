## ded_shiny_app.R — Dry Eye Disease QSP dashboard (v2.0)
## Run from this directory:  shiny::runApp("ded_shiny_app.R")
## The app sources ded_mrgsolve_model.R, so it always runs the validated model.
suppressPackageStartupMessages({
  library(shiny); library(mrgsolve); library(dplyr); library(tidyr); library(ggplot2)
})
.here <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) getwd())
if (!file.exists(file.path(.here, "ded_mrgsolve_model.R"))) .here <- getwd()
source(file.path(.here, "ded_mrgsolve_model.R"), local = TRUE)
BASE <- ded_load()
SC   <- ded_scenarios()
CAL  <- tryCatch(read.csv(file.path(.here, "ded_calibration_results.csv")), error = function(e) NULL)

REG_CHOICES <- c("Untreated" = "none", "Vehicle BID" = "vehicle_bid", "Hypotonic saline QID" = "saline_qid",
  "Cyclosporine 0.05% BID" = "csa05", "Cyclosporine 0.09% BID (Cequa)" = "csa09",
  "Lifitegrast 5% BID" = "lif", "Loteprednol 0.25% QID x 2 wk" = "le",
  "Perfluorohexyloctane QID" = "pfho", "Varenicline nasal spray BID" = "var",
  "Diquafosol 3% 6x/day" = "dqs", "Hyaluronate 0.1% 6x/day" = "ha",
  "Loteprednol 2 wk + cyclosporine 0.05%" = "le_csa")
reg_par <- function(reg) switch(reg, csa09 = list(FA_CEQ = 1.5), ha = list(K_LUB = 1.5, OSM_VEH = 290), list())

theme_set(theme_minimal(base_size = 13))
pal <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#000000", "#F0E442",
         "#999999", "#882255", "#44AA99", "#332288")

ui <- navbarPage("Dry eye disease QSP v2.0",
  header = fluidRow(column(12,
    wellPanel(style = "padding:8px",
      fluidRow(
        column(2, sliderInput("mgd",  "Meibomian gland dropout", 0, 0.9, 0.40, 0.05)),
        column(2, sliderInput("adde", "Lacrimal deficit", 0, 0.9, 0.28, 0.02)),
        column(2, checkboxInput("auto", "Sjogren (autoimmune)", FALSE), checkboxInput("refr", "Prior LASIK", FALSE)),
        column(2, sliderInput("humid", "Evaporative load", 0.8, 1.5, 1, 0.05)),
        column(2, selectInput("reg", "Regimen", REG_CHOICES, "csa05")),
        column(2, sliderInput("days", "Duration (days)", 14, 365, 84, 7), checkboxInput("trial", "Masked trial (expectation)", TRUE))
      )))),
  tabPanel("1 Patient profile",
    fluidRow(column(5, h4("Untreated steady state"), tableOutput("profile")),
             column(7, h4("Tear-film water balance"), plotOutput("balance", height = 320))),
    p("Each patient is pre-equilibrated with a 20-year drug-free run, so the untreated state does not drift.")),
  tabPanel("2 PK",
    fluidRow(column(6, plotOutput("pk_tissue", height = 330)), column(6, plotOutput("pk_occ", height = 330))),
    sliderInput("pk_days", "PK window (days)", 1, 14, 3, 1), plotOutput("pk_var", height = 260)),
  tabPanel("3 PD (inflammation)", plotOutput("pd_panel", height = 560)),
  tabPanel("4 Clinical endpoints", plotOutput("ce_panel", height = 520), tableOutput("ce_table")),
  tabPanel("5 Scenario comparison",
    checkboxGroupInput("scen", "Scenarios", names(SC), names(SC)[c(1, 2, 3, 5, 8)], inline = TRUE),
    selectInput("scen_var", "Endpoint", c("EDS", "OSDI", "tCFS", "TBUT_s", "Schirmer", "OSM", "MMP9", "GC", "LG"), "EDS"),
    plotOutput("scen_plot", height = 420), tableOutput("scen_table")),
  tabPanel("6 Biomarkers",
    fluidRow(column(6, plotOutput("bm_mmp", height = 330)), column(6, plotOutput("bm_osm", height = 330))),
    plotOutput("bm_iop", height = 250)),
  tabPanel("7 Virtual trials", p("Calibration checks computed by ded_calibration_checks.R (published value, model value, acceptance band)."),
    tableOutput("calib")),
  tabPanel("8 About",
    h4("Model"), p("25 ODE states in hours: topical PK (tear film -> ocular-surface tissue), varenicline nasal/systemic PK,",
      "a tear-film water balance (secretion vs evaporation -> osmolarity) and an innate -> APC -> Th17 -> MMP-9 vicious",
      "circle that damages goblet cells, the corneal barrier, the lacrimal gland, meibomian glands and corneal nerves."),
    p("Research and teaching use only. Not for clinical decisions."))
)

server <- function(input, output, session) {
  pmod <- reactive({
    ded_init(BASE, MGD_SEV = input$mgd, ADDE_SEV = input$adde, AUTO = as.numeric(input$auto),
             REFR = as.numeric(input$refr), HUMID = input$humid)
  })
  sim <- reactive({
    ded_run(pmod(), input$reg, dur_d = input$days, delta = 1, extra = reg_par(input$reg),
            trial = as.numeric(input$trial))
  })
  daily <- reactive(ded_daily(sim()))

  output$profile <- renderTable({
    d <- ded_run(pmod(), "none", 1, delta = 1, trial = 0)[1, ]
    data.frame(Measure = c("Tear osmolarity (mOsm/L)", "Tear flow (uL/min)", "Evaporation (uL/min)", "TBUT (s)",
                           "Schirmer I (mm/5 min)", "Corneal staining tCFS (0-15)", "Tear MMP-9 (ng/mL)",
                           "Eye-dryness VAS (0-100)", "OSDI (0-100)", "Goblet cells (fraction)", "Lacrimal capacity"),
               Value = c(d$OSM, d$Flow, d$Evap, d$TBUT_s, d$Schirmer, d$tCFS, d$MMP9, d$EDS, d$OSDI, d$GC, d$LG),
               Normal = c("302 +/- 8", "1.03", "0.14", ">10", ">10", "0-3", "8 +/- 5", "<20", "0-12", "1", "1"))
  }, digits = 2)
  output$balance <- renderPlot({
    d <- daily()
    d %>% select(day, Flow, Evap) %>% pivot_longer(-day) %>%
      ggplot(aes(day, value, colour = name)) + geom_line(linewidth = 1) +
      scale_colour_manual(values = pal[1:2], labels = c("Evaporation", "Inflow")) +
      labs(x = "Day", y = "uL/min", colour = NULL, title = "Inflow vs evaporation (daily mean)")
  })
  output$pk_tissue <- renderPlot({
    d <- sim() %>% filter(time <= 24*input$pk_days)
    d %>% select(time, Ctis_CSA, Ctis_LIF, Ctis_LE) %>% pivot_longer(-time) %>%
      ggplot(aes(time, value, colour = name)) + geom_line(linewidth = 0.9) + scale_colour_manual(values = pal) +
      labs(x = "Hours", y = "ug/g tissue", colour = NULL, title = "Ocular-surface tissue concentrations")
  })
  output$pk_occ <- renderPlot({
    d <- sim() %>% filter(time <= 24*input$pk_days)
    d %>% select(time, starts_with("Occ_")) %>% pivot_longer(-time) %>%
      ggplot(aes(time, value, colour = name)) + geom_line(linewidth = 0.9) + scale_colour_manual(values = pal) +
      ylim(0, 1) + labs(x = "Hours", y = "Fractional occupancy / effect", colour = NULL, title = "Target engagement")
  })
  output$pk_var <- renderPlot({
    d <- sim() %>% filter(time <= 24*input$pk_days)
    ggplot(d, aes(time, Cp_VAR)) + geom_line(colour = pal[3], linewidth = 0.9) +
      labs(x = "Hours", y = "ng/mL", title = "Varenicline plasma (0.12 mg nasal: Cmax 0.34 ng/mL, Nau 2021)")
  })
  output$pd_panel <- renderPlot({
    daily() %>% select(day, INN, TH17, MMP9, GC, BAR, LG, MG, NERVE, SENS) %>% pivot_longer(-day) %>%
      ggplot(aes(day, value)) + geom_line(colour = pal[1], linewidth = 1) + facet_wrap(~name, scales = "free_y", ncol = 3) +
      labs(x = "Day", y = NULL, title = "Inflammatory and tissue states (healthy = 1; MMP-9 in ng/mL)")
  })
  output$ce_panel <- renderPlot({
    daily() %>% select(day, EDS, OSDI, tCFS, TBUT_s, Schirmer, OSM) %>% pivot_longer(-day) %>%
      ggplot(aes(day, value)) + geom_line(colour = pal[2], linewidth = 1) + facet_wrap(~name, scales = "free_y", ncol = 3) +
      labs(x = "Day", y = NULL, title = "Clinical endpoints (daily mean)")
  })
  output$ce_table <- renderTable({
    d <- daily(); a <- d[1, ]; b <- d[nrow(d), ]
    v <- c("EDS", "OSDI", "tCFS", "TBUT_s", "Schirmer", "OSM", "MMP9")
    data.frame(Endpoint = v, Baseline = unlist(a[v]), End = unlist(b[v]), Change = unlist(b[v]) - unlist(a[v]))
  }, digits = 2)
  scen_res <- reactive({
    shiny::req(length(input$scen) > 0)   # mrgsolve also exports req()
    bind_rows(lapply(input$scen, function(n) {
      s <- SC[[n]]; m <- if (length(s$par)) param(pmod(), s$par) else pmod()
      tr <- if (is.null(s$trial)) 1 else s$trial
      ded_daily(ded_run(m, s$reg, dur_d = input$days, delta = 2, trial = tr)) %>% mutate(scenario = n)
    }))
  })
  output$scen_plot <- renderPlot({
    ggplot(scen_res(), aes(day, .data[[input$scen_var]], colour = scenario)) + geom_line(linewidth = 1) +
      scale_colour_manual(values = pal) + labs(x = "Day", y = input$scen_var, colour = NULL) +
      theme(legend.position = "bottom") + guides(colour = guide_legend(ncol = 2))
  })
  output$scen_table <- renderTable({
    scen_res() %>% group_by(scenario) %>% summarise(across(c(EDS, OSDI, tCFS, TBUT_s, Schirmer, MMP9),
      ~ last(.x) - first(.x)), .groups = "drop") %>% rename_with(~ paste0("d_", .x), -scenario)
  }, digits = 2)
  output$bm_mmp <- renderPlot({
    ggplot(daily(), aes(day, MMP9)) + geom_line(colour = pal[4], linewidth = 1) +
      geom_hline(yintercept = 40, linetype = 2) + annotate("text", x = 0, y = 43, hjust = 0, label = "point-of-care cut-off 40 ng/mL") +
      labs(x = "Day", y = "ng/mL", title = "Tear MMP-9")
  })
  output$bm_osm <- renderPlot({
    ggplot(daily(), aes(day, OSM)) + geom_line(colour = pal[5], linewidth = 1) +
      geom_hline(yintercept = c(308, 315), linetype = 2) + labs(x = "Day", y = "mOsm/L", title = "Tear osmolarity (cut-offs 308 / 315)")
  })
  output$bm_iop <- renderPlot({
    ggplot(daily(), aes(day, IOP)) + geom_line(colour = pal[7], linewidth = 1) +
      labs(x = "Day", y = "mmHg", title = "Intraocular pressure (steroid safety)")
  })
  output$calib <- renderTable({
    if (is.null(CAL)) data.frame(note = "Run ded_calibration_checks.R to create ded_calibration_results.csv") else CAL
  })
}

shinyApp(ui, server)
