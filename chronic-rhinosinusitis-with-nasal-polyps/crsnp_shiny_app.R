## =============================================================================
## CRSwNP QSP Model  -  Shiny dashboard (v2)
##
## This app SOURCES crsnp_mrgsolve_model.R. It does not carry its own copy of
## the ODEs: the v1 app did, and the embedded copy had drifted away from the
## model file. Only shiny / ggplot2 / dplyr / tidyr / DT / mrgsolve are used,
## all of which are in the project stack.
##
## Tabs
##   1  Patient profile        -  phenotype sliders and the resulting baseline
##   2  Pharmacokinetics       -  mAb concentration-time and target engagement
##   3  Type 2 biology         -  alarmins, ILC2/Th2, cytokines
##   4  Eosinophils & IgE      -  blood/tissue eosinophils, free vs total IgE
##   5  Clinical endpoints     -  NPS, NCS, smell, SNOT-22, Lund-Mackay
##   6  Scenario comparison    -  all arms side by side, endpoint table
##   7  Trial calibration      -  model vs the published trial differences
##   8  Surgery & withdrawal   -  ESS, OCS burst, stopping the biologic
##   9  Biomarkers             -  remodelling: VEGF, TGF-beta, oedema, fibrosis
## =============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(mrgsolve)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(DT)
})

app_dir <- tryCatch({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
}, error = function(e) getwd())
model_file <- file.path(app_dir, "crsnp_mrgsolve_model.R")
if (!file.exists(model_file)) model_file <- "crsnp_mrgsolve_model.R"
source(model_file, local = FALSE)

MOD <- crsnp_model()

ARMS <- c("No treatment (INCS only)" = "none",
          "Dupilumab 300 mg q2w"     = "dupilumab",
          "Mepolizumab 100 mg q4w"   = "mepolizumab",
          "Benralizumab 30 mg q4w/q8w" = "benralizumab",
          "Omalizumab 300 mg q4w"    = "omalizumab",
          "Tezepelumab 210 mg q4w"   = "tezepelumab")

## Published placebo-adjusted differences used for calibration
TRIALS <- data.frame(
  arm      = c("dupilumab", "dupilumab", "mepolizumab", "benralizumab",
               "omalizumab", "omalizumab", "tezepelumab"),
  trial    = c("SINUS-24", "SINUS-52", "SYNAPSE", "OSTRO",
               "POLYP 1", "POLYP 2", "WAYPOINT"),
  week     = c(24, 24, 52, 40, 24, 24, 52),
  dNPS     = c(-2.06, -1.80, -0.73, -0.57, -1.14, -0.59, -2.07),
  dNCS     = c(-0.89, -0.87, NA, -0.27, -0.54, -0.50, -1.03),
  pmid     = c(31543428, 31543428, 33872587, 34599979,
               32524991, 32524991, 40106374),
  stringsAsFactors = FALSE
)

theme_crsnp <- function() {
  theme_bw(base_size = 12) +
    theme(legend.position = "bottom",
          plot.title = element_text(face = "bold", size = 13),
          panel.grid.minor = element_blank())
}
PAL <- c(none = "#555555", dupilumab = "#1B7837", mepolizumab = "#762A83",
         benralizumab = "#C51B7D", omalizumab = "#E08214", tezepelumab = "#2166AC")

## -----------------------------------------------------------------------------
## UI
## -----------------------------------------------------------------------------
ui <- fluidPage(
  titlePanel("CRSwNP QSP Model  -  chronic rhinosinusitis with nasal polyps (v2)"),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      h4("Patient phenotype"),
      sliderInput("bl_pol", "Polyp volume per cavity (mL)", 1.0, 5.0, 3.0, 0.1),
      sliderInput("bl_eosb", "Blood eosinophils (cells/uL)", 100, 1200, 430, 10),
      sliderInput("bl_ige", "Total serum IgE (kU/L)", 20, 1500, 300, 10),
      sliderInput("bl_il13", "Mucosal IL-13 (pg/mL)", 10, 150, 60, 5),
      sliderInput("bl_fib", "Subepithelial fibrosis index", 0.05, 0.9, 0.35, 0.05),
      hr(),
      h4("Treatment"),
      selectInput("arm", "Arm", choices = ARMS, selected = "dupilumab"),
      checkboxInput("incs", "Background intranasal corticosteroid", TRUE),
      sliderInput("weeks", "Follow-up (weeks)", 12, 104, 52, 4),
      hr(),
      h4("Events"),
      checkboxInput("do_stop", "Stop the biologic part-way", FALSE),
      conditionalPanel("input.do_stop",
                       sliderInput("stop_week", "Stop at week", 8, 78, 52, 2)),
      checkboxInput("do_ocs", "Oral corticosteroid burst (days 0-14)", FALSE),
      hr(),
      helpText("Calibrated to SINUS-24/52, SYNAPSE, OSTRO, POLYP 1/2 and",
               "WAYPOINT. The untreated arm is an exact steady state, so the",
               "model has no placebo response: model changes should be read",
               "against placebo-adjusted trial differences.")
    ),
    mainPanel(
      width = 9,
      tabsetPanel(
        id = "tabs",
        tabPanel("1 Patient profile",
                 br(), DT::dataTableOutput("tbl_profile"),
                 br(), plotOutput("p_profile", height = "330px")),
        tabPanel("2 Pharmacokinetics",
                 br(), plotOutput("p_pk", height = "300px"),
                 plotOutput("p_engage", height = "300px")),
        tabPanel("3 Type 2 biology",
                 br(), plotOutput("p_biology", height = "600px")),
        tabPanel("4 Eosinophils & IgE",
                 br(), plotOutput("p_eos", height = "300px"),
                 plotOutput("p_ige", height = "300px")),
        tabPanel("5 Clinical endpoints",
                 br(), plotOutput("p_clin", height = "620px")),
        tabPanel("6 Scenario comparison",
                 br(), plotOutput("p_compare", height = "340px"),
                 br(), DT::dataTableOutput("tbl_compare")),
        tabPanel("7 Trial calibration",
                 br(), DT::dataTableOutput("tbl_calib"),
                 br(), plotOutput("p_calib", height = "330px")),
        tabPanel("8 Surgery & withdrawal",
                 br(), plotOutput("p_surg", height = "340px"),
                 br(), htmlOutput("txt_surg")),
        tabPanel("9 Biomarkers",
                 br(), plotOutput("p_bio", height = "600px"))
      )
    )
  )
)

## -----------------------------------------------------------------------------
## Server
## -----------------------------------------------------------------------------
server <- function(input, output, session) {

  phen <- reactive({
    list(BL_POL = input$bl_pol, BL_EOSB = input$bl_eosb, BL_IGE = input$bl_ige,
         BL_IL13 = input$bl_il13, BL_FIB = input$bl_fib)
  })

  sim_arm <- function(arm, weeks = NULL, stop_week = NA, ocs = NA) {
    w <- if (is.null(weeks)) input$weeks else weeks
    do.call(crsnp_sim, c(list(MOD, arm = arm, weeks = w,
                              incs = as.integer(input$incs),
                              stop_week = stop_week, ocs_days = ocs),
                         phen()))
  }

  cur <- reactive({
    sw  <- if (isTRUE(input$do_stop)) input$stop_week else NA
    ocs <- if (isTRUE(input$do_ocs)) 14 else NA
    sim_arm(input$arm, stop_week = sw, ocs = ocs)
  })

  all_arms <- reactive({
    bind_rows(lapply(unname(ARMS), function(a) sim_arm(a)))
  })

  ## ---- 1 patient profile ----
  output$tbl_profile <- DT::renderDataTable({
    d <- cur()[1, ]
    data.frame(
      Quantity = c("Nasal polyp score (0-8)", "Nasal congestion score (0-3)",
                   "Loss of smell (0-3)", "UPSIT (0-40)", "SNOT-22 (0-110)",
                   "Lund-Mackay CT (0-24)", "Blood eosinophils (cells/uL)",
                   "Total serum IgE (kU/L)", "Free serum IgE (kU/L)",
                   "Tissue eosinophils (cells/mm2)", "Barrier integrity (0-1)"),
      Baseline = round(c(d$NPS, d$NCS, d$LOS, d$UPSIT, d$SNOT22, d$LMK,
                         d$EOSB, d$IGE_TOT, d$IGE_FREE, d$EOST, d$EPI), 2)
    )
  }, options = list(dom = "t", pageLength = 20), rownames = FALSE)

  output$p_profile <- renderPlot({
    d <- cur()
    dd <- d %>% select(week, NPS, NCS, LOS) %>%
      pivot_longer(-week, names_to = "score", values_to = "value")
    ggplot(dd, aes(week, value)) + geom_line(linewidth = 1, colour = "#2166AC") +
      facet_wrap(~score, scales = "free_y") +
      labs(title = "Selected arm: core scores", x = "Week", y = NULL) +
      theme_crsnp()
  })

  ## ---- 2 PK ----
  output$p_pk <- renderPlot({
    d <- cur()
    d$Cp <- d$Cp_DUP + d$Cp_MEP + d$Cp_BEN + d$Cp_OMA + d$Cp_TEZ
    if (max(d$Cp) <= 0) {
      return(ggplot() + annotate("text", 1, 1, label = "No biologic in this arm") +
               theme_void())
    }
    ggplot(d, aes(week, Cp)) +
      geom_line(linewidth = 1, colour = unname(PAL[input$arm])) +
      labs(title = paste0(input$arm, "  -  plasma concentration"),
           x = "Week", y = "Concentration (ug/mL)") + theme_crsnp()
  })

  output$p_engage <- renderPlot({
    d <- cur()
    eng <- data.frame(week = d$week,
                      `Free IgE (% of baseline)` = 100 * d$IGE_FREE / d$IGE_FREE[1],
                      `Blood eosinophils (% of baseline)` = 100 * d$EOSB / d$EOSB[1],
                      `Mucosal IL-13 (% of baseline)` = 100 * d$IL13 / d$IL13[1],
                      check.names = FALSE) %>%
      pivot_longer(-week, names_to = "k", values_to = "v")
    ggplot(eng, aes(week, v, colour = k)) + geom_line(linewidth = 1) +
      labs(title = "Downstream target engagement", x = "Week",
           y = "% of baseline", colour = NULL) +
      scale_colour_brewer(palette = "Dark2") + theme_crsnp()
  })

  ## ---- 3 type 2 biology ----
  output$p_biology <- renderPlot({
    d <- cur() %>%
      select(week, EPI, TSLP, IL33, ILC2, TH2, IL4, IL5, IL13, CCL26) %>%
      pivot_longer(-week, names_to = "state", values_to = "value")
    ggplot(d, aes(week, value)) + geom_line(linewidth = 0.9, colour = "#762A83") +
      facet_wrap(~state, scales = "free_y", ncol = 3) +
      labs(title = "Barrier, alarmins, type 2 cells and cytokines",
           x = "Week", y = NULL) + theme_crsnp()
  })

  ## ---- 4 eosinophils and IgE ----
  output$p_eos <- renderPlot({
    d <- cur() %>% select(week, `Blood (cells/uL)` = EOSB,
                          `Tissue (cells/mm2)` = EOST, `Tissue ECP (ug/L)` = ECP) %>%
      pivot_longer(-week, names_to = "k", values_to = "v")
    ggplot(d, aes(week, v)) + geom_line(linewidth = 1, colour = "#C51B7D") +
      facet_wrap(~k, scales = "free_y") +
      labs(title = "Eosinophil compartments", x = "Week", y = NULL) + theme_crsnp()
  })

  output$p_ige <- renderPlot({
    d <- cur() %>% select(week, Total = IGE_TOT, Free = IGE_FREE) %>%
      pivot_longer(-week, names_to = "k", values_to = "v")
    ggplot(d, aes(week, v, colour = k)) + geom_line(linewidth = 1) +
      scale_y_log10() +
      labs(title = "Serum IgE: total rises on omalizumab while free IgE collapses",
           x = "Week", y = "IgE (kU/L, log scale)", colour = NULL) +
      scale_colour_manual(values = c(Total = "#2166AC", Free = "#B2182B")) +
      theme_crsnp()
  })

  ## ---- 5 clinical endpoints ----
  output$p_clin <- renderPlot({
    d <- cur() %>%
      select(week, `NPS (0-8)` = NPS, `Congestion (0-3)` = NCS,
             `Loss of smell (0-3)` = LOS, `UPSIT (0-40)` = UPSIT,
             `SNOT-22 (0-110)` = SNOT22, `Lund-Mackay (0-24)` = LMK) %>%
      pivot_longer(-week, names_to = "k", values_to = "v")
    ggplot(d, aes(week, v)) + geom_line(linewidth = 1, colour = "#1B7837") +
      facet_wrap(~k, scales = "free_y", ncol = 2) +
      labs(title = "Clinical endpoints", x = "Week", y = NULL) + theme_crsnp()
  })

  ## ---- 6 scenario comparison ----
  output$p_compare <- renderPlot({
    d <- all_arms()
    ggplot(d, aes(week, NPS, colour = arm)) + geom_line(linewidth = 1) +
      scale_colour_manual(values = PAL) +
      scale_y_continuous(limits = c(0, 8), breaks = 0:8) +
      labs(title = "Nasal polyp score by arm", x = "Week", y = "NPS (0-8)",
           colour = NULL) + theme_crsnp()
  })

  output$tbl_compare <- DT::renderDataTable({
    d <- all_arms()
    d %>% group_by(arm) %>%
      summarise(
        `NPS baseline` = round(first(NPS), 2),
        `dNPS`   = round(last(NPS) - first(NPS), 2),
        `dNCS`   = round(last(NCS) - first(NCS), 2),
        `dSmell` = round(last(LOS) - first(LOS), 2),
        `dSNOT-22` = round(last(SNOT22) - first(SNOT22), 1),
        `dLund-Mackay` = round(last(LMK) - first(LMK), 2),
        `Blood eos (%)` = round(100 * (last(EOSB) - first(EOSB)) / first(EOSB), 1),
        .groups = "drop") %>%
      arrange(`dNPS`)
  }, options = list(dom = "t", pageLength = 10), rownames = FALSE)

  ## ---- 7 trial calibration ----
  calib <- reactive({
    out <- lapply(seq_len(nrow(TRIALS)), function(i) {
      tr <- TRIALS[i, ]
      d  <- sim_arm(tr$arm, weeks = max(tr$week, 8))
      j  <- which.min(abs(d$week - tr$week))
      data.frame(Trial = tr$trial, Arm = tr$arm, Week = tr$week,
                 `Model dNPS` = round(d$NPS[j] - d$NPS[1], 2),
                 `Trial dNPS` = tr$dNPS,
                 `Model dNCS` = round(d$NCS[j] - d$NCS[1], 2),
                 `Trial dNCS` = tr$dNCS,
                 PMID = tr$pmid, check.names = FALSE)
    })
    bind_rows(out)
  })

  output$tbl_calib <- DT::renderDataTable(
    calib(), options = list(dom = "t", pageLength = 10), rownames = FALSE)

  output$p_calib <- renderPlot({
    d <- calib()
    ggplot(d, aes(`Trial dNPS`, `Model dNPS`, label = Trial)) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
      geom_point(size = 3, colour = "#2166AC") +
      geom_text(nudge_y = 0.18, size = 3.2) +
      labs(title = "Model vs published placebo-adjusted NPS difference",
           x = "Trial (points)", y = "Model (points)") +
      coord_equal() + theme_crsnp()
  })

  ## ---- 8 surgery and withdrawal ----
  output$p_surg <- renderPlot({
    base <- sim_arm(input$arm, weeks = 104)
    stopd <- sim_arm(input$arm, weeks = 104, stop_week = 52)
    d <- bind_rows(mutate(base, scenario = "Continued"),
                   mutate(stopd, scenario = "Stopped at week 52"))
    ggplot(d, aes(week, NPS, colour = scenario)) + geom_line(linewidth = 1) +
      geom_vline(xintercept = 52, linetype = "dotted") +
      scale_colour_manual(values = c(Continued = "#1B7837",
                                     `Stopped at week 52` = "#B2182B")) +
      scale_y_continuous(limits = c(0, 8), breaks = 0:8) +
      labs(title = "Withdrawal: polyps regrow when the type 2 drive returns",
           x = "Week", y = "NPS (0-8)", colour = NULL) + theme_crsnp()
  })

  output$txt_surg <- renderUI({
    stopd <- sim_arm(input$arm, weeks = 104, stop_week = 52)
    i52 <- which.min(abs(stopd$week - 52)); i104 <- nrow(stopd)
    HTML(sprintf(
      "<p>NPS at week 52 (on treatment): <b>%.2f</b>. NPS 52 weeks after stopping:
       <b>%.2f</b> (baseline was %.2f). Surgery removes polyp bulk but leaves the
       alarmin / type 2 drive intact, which is the same reason the model regrows
       polyps here.</p>",
      stopd$NPS[i52], stopd$NPS[i104], stopd$NPS[1]))
  })

  ## ---- 9 biomarkers ----
  output$p_bio <- renderPlot({
    d <- cur() %>%
      select(week, `VEGF (pg/mL)` = VEGF, `TGF-beta (pg/mL)` = TGFB,
             `Oedema / plasma protein (mg/g)` = ALB,
             `Fibrosis index` = FIB, `Mucin index` = GOB,
             `Polyp volume (mL)` = POLYP) %>%
      pivot_longer(-week, names_to = "k", values_to = "v")
    ggplot(d, aes(week, v)) + geom_line(linewidth = 1, colour = "#E08214") +
      facet_wrap(~k, scales = "free_y", ncol = 2) +
      labs(title = "Remodelling biomarkers", x = "Week", y = NULL) + theme_crsnp()
  })
}

if (!isTRUE(getOption("crsnp.no_run"))) {
  shinyApp(ui, server)
}
