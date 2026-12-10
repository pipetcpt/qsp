# =============================================================================
# Acute Lymphoblastic Leukemia (ALL) QSP — Shiny dashboard
# =============================================================================
# Version 2.0 (2026-12-10). The app sources all_mrgsolve_model.R, so there is
# exactly one model in this directory. Packages: shiny, mrgsolve, ggplot2,
# dplyr, tidyr only.
#
#   Run with:  Rscript -e 'shiny::runApp("acute-lymphoblastic-leukemia")'
#
# Tabs: patient profile | drug PK | leukaemic burden & MRD | haematologic
#       toxicity | immunotherapy & CRS | clinical endpoints | virtual
#       population | calibration
# =============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(mrgsolve)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})

.all_dir <- if (file.exists("all_mrgsolve_model.R")) "." else
  file.path("acute-lymphoblastic-leukemia")
source(file.path(.all_dir, "all_mrgsolve_model.R"), local = FALSE)

SCEN <- all_scenario_defs()
SCEN_NAMES <- names(SCEN)

theme_all <- function() {
  theme_bw(base_size = 12) +
    theme(plot.title = element_text(face = "bold", size = 12),
          legend.position = "bottom", legend.title = element_blank())
}

line_plot <- function(d, y, title, ylab, logy = FALSE, hline = NULL) {
  p <- ggplot(d, aes(x = time, y = .data[[y]])) +
    geom_line(linewidth = 0.9, colour = "#1f4e79") +
    labs(title = title, x = "Time (days)", y = ylab) + theme_all()
  if (!is.null(hline)) p <- p + geom_hline(yintercept = hline, linetype = "dashed", colour = "grey40")
  if (logy) p <- p + scale_y_log10()
  p
}

ui <- fluidPage(
  titlePanel("Acute Lymphoblastic Leukaemia — QSP model (v2)"),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      selectInput("scenario", "Treatment scenario", choices = SCEN_NAMES,
                  selected = SCEN_NAMES[2]),
      sliderInput("blast0", "Marrow blasts at the start (%)", 1, 99, 85, step = 1),
      sliderInput("kgrow", "Blast proliferation rate (1/day)", 0.02, 0.20, 0.085, step = 0.005),
      sliderInput("fR", "log10 resistant fraction at the start", -9, -0.3, -4, step = 0.1),
      sliderInput("tfit", "T-cell fitness (BiTE / CAR-T)", 0.1, 1.5, 1.0, step = 0.05),
      selectInput("tpmt", "TPMT / NUDT15 status",
                  c("normal" = "1", "intermediate" = "0.3", "poor metaboliser" = "0.05")),
      checkboxInput("toci", "Tocilizumab for CRS", FALSE),
      sliderInput("horizon", "Simulation horizon (days)", 30, 540, 180, step = 30),
      hr(),
      sliderInput("npop", "Virtual population size", 20, 400, 150, step = 10),
      helpText("The scenario sets the regimen and its trial-matched population;",
               "the sliders override the individual patient shown in the other tabs.")
    ),
    mainPanel(
      width = 9,
      tabsetPanel(
        tabPanel("Patient profile", br(), verbatimTextOutput("profile"),
                 plotOutput("profile_plot", height = 380)),
        tabPanel("Drug PK", br(), plotOutput("pk1", height = 330), plotOutput("pk2", height = 330)),
        tabPanel("Leukaemic burden & MRD", br(), plotOutput("burden", height = 330),
                 plotOutput("mrd", height = 330)),
        tabPanel("Haematologic toxicity", br(), plotOutput("anc", height = 330),
                 plotOutput("plt", height = 330)),
        tabPanel("Immunotherapy & CRS", br(), plotOutput("cart", height = 330),
                 plotOutput("il6", height = 330)),
        tabPanel("Clinical endpoints", br(), tableOutput("endpoint_tbl"),
                 plotOutput("cns", height = 330)),
        tabPanel("Virtual population", br(), tableOutput("pop_tbl"),
                 plotOutput("pop_plot", height = 380)),
        tabPanel("Calibration", br(),
                 helpText("Model output against the published targets",
                          "(all_calibration.csv, rebuilt by all_validate())."),
                 tableOutput("calib"))
      )
    )
  )
)

server <- function(input, output, session) {

  scen <- reactive(SCEN[[input$scenario]])

  overrides <- reactive({
    p <- scen()$par
    p$blast_init <- input$blast0
    p$k_grow     <- input$kgrow
    p$f_R_init   <- 10^input$fR
    p$Tcell_fit  <- (p$Tcell_fit %||% 1) * input$tfit
    p$TPMT_mult  <- as.numeric(input$tpmt)
    p$Toci_on    <- as.integer(input$toci)
    p
  })

  sim <- reactive({
    all_sim(events = scen()$ev, par = overrides(), end = input$horizon, delta = 0.5)
  })

  pop <- reactive({
    s <- scen()
    idata <- all_vpop(input$npop, p_res = s$p_res %||% 0.05,
                      fR_med = s$fR_med %||% 0.01, fR_sd = s$fR_sd %||% 2.5)
    par <- s$par; par$f_R_init <- NULL
    par$blast_init <- input$blast0
    d <- all_sim(events = s$ev, par = par, end = min(input$horizon, s$end),
                 delta = 1, nid = input$npop, idata = idata)
    list(sim = d, ep = endpoints(d, min(s$t_resp, input$horizon)))
  })

  output$profile <- renderPrint({
    d <- sim(); s <- scen()
    e <- endpoints(d, min(s$t_resp, input$horizon))
    cat("Scenario              :", input$scenario, "\n")
    cat("Response assessed on  : day", s$t_resp, "\n")
    cat("Blasts at day 0 / end : ", sprintf("%.1f %% / %.3g %%", d$BLAST[1], tail(d$BLAST, 1)), "\n")
    cat("Blasts on day", s$t_resp, "      :", sprintf("%.4g %%", e$blast_resp),
        if (e$CR == 1) " (morphological CR)" else " (no CR)", "\n")
    cat("MRD negative (<0.01 %):", ifelse(e$MRDneg == 1, "yes", "no"), "\n")
    cat("Relapse in the window :", ifelse(e$relapse == 1, "yes", "no"), "\n")
    cat("ANC nadir             :", sprintf("%.2f x10^9/L", e$ANC_nadir), "\n")
    cat("Platelet nadir        :", sprintf("%.0f x10^9/L", e$PLT_nadir), "\n")
    cat("Peak CRS grade        :", e$CRSmax, " (peak IL-6 ",
        sprintf("%.0f pg/mL)", e$IL6max), "\n")
    cat("Marrow space free for haematopoiesis at the start:",
        sprintf("%.0f %%", 100 * d$niche_out[1]), "\n")
  })

  output$profile_plot <- renderPlot({
    d <- sim() %>%
      select(time, `Blasts (%)` = BLAST, `ANC (10^9/L)` = ANC_out,
             `Platelets (10^9/L)` = PLT_out, `Marrow space free` = niche_out) %>%
      pivot_longer(-time)
    ggplot(d, aes(time, value)) + geom_line(linewidth = 0.9, colour = "#1f4e79") +
      facet_wrap(~name, scales = "free_y") +
      labs(title = "Patient profile", x = "Time (days)", y = NULL) + theme_all()
  })

  output$pk1 <- renderPlot({
    d <- sim() %>%
      select(time, `Vincristine (ng/mL)` = VCR_ngmL, `Dexamethasone (ng/mL)` = DEX_ngmL,
             `Asparaginase (IU/mL)` = ASP_IUmL, `Asparagine (uM)` = ASN_out) %>%
      pivot_longer(-time)
    ggplot(d, aes(time, value)) + geom_line(linewidth = 0.9, colour = "#9c2f2f") +
      facet_wrap(~name, scales = "free_y") +
      labs(title = "Backbone chemotherapy", x = "Time (days)", y = NULL) + theme_all()
  })

  output$pk2 <- renderPlot({
    d <- sim() %>%
      select(time, `Methotrexate plasma (uM)` = MTX_uM, `Methotrexate CSF (uM)` = MTX_CSF_uM,
             `TGN (pmol/8e8 RBC)` = TGN_out, `TKI (ng/mL)` = TKI_ngmL,
             `Inotuzumab (ng/mL)` = INO_ngmL, `Blinatumomab (pg/mL)` = BLIN_pgmL) %>%
      pivot_longer(-time)
    ggplot(d, aes(time, value)) + geom_line(linewidth = 0.9, colour = "#9c2f2f") +
      facet_wrap(~name, scales = "free_y") +
      labs(title = "Methotrexate, thiopurine and targeted agents", x = "Time (days)", y = NULL) +
      theme_all()
  })

  output$burden <- renderPlot({
    d <- sim()
    ggplot(d, aes(time, pmax(BLAST, 1e-10))) +
      geom_line(linewidth = 1, colour = "#1f4e79") +
      geom_hline(yintercept = 5, linetype = "dashed", colour = "grey40") +
      annotate("text", x = max(d$time) * 0.02, y = 6, label = "CR threshold (5 %)",
               hjust = 0, size = 3.2, colour = "grey30") +
      scale_y_log10() +
      labs(title = "Marrow blast burden", x = "Time (days)", y = "Blasts (%, log scale)") +
      theme_all()
  })

  output$mrd <- renderPlot({
    d <- sim() %>% select(time, `log10 blast fraction` = MRD_log10,
                          `Resistant fraction of the burden` = res_frac) %>%
      pivot_longer(-time)
    ggplot(d, aes(time, value)) + geom_line(linewidth = 0.9, colour = "#1f4e79") +
      facet_wrap(~name, scales = "free_y") +
      labs(title = "MRD and clonal composition", x = "Time (days)", y = NULL) + theme_all()
  })

  output$anc <- renderPlot(line_plot(sim(), "ANC_out", "Absolute neutrophil count",
                                     "ANC (10^9/L)", hline = 0.5))
  output$plt <- renderPlot(line_plot(sim(), "PLT_out", "Platelets", "Platelets (10^9/L)",
                                     hline = 25))

  output$cart <- renderPlot({
    d <- sim() %>% select(time, `CAR-T blood (cells/uL)` = CART_b_out,
                          `CAR-T marrow (cells/uL)` = CART_t_out) %>% pivot_longer(-time)
    ggplot(d, aes(time, value, colour = name)) + geom_line(linewidth = 0.9) +
      labs(title = "CD19 CAR-T cellular kinetics", x = "Time (days)", y = "cells/uL") +
      theme_all()
  })

  output$il6 <- renderPlot({
    d <- sim() %>% select(time, `IL-6 (pg/mL)` = IL6_out, `CRS grade` = CRS_grade) %>%
      pivot_longer(-time)
    ggplot(d, aes(time, value)) + geom_line(linewidth = 0.9, colour = "#b35900") +
      facet_wrap(~name, scales = "free_y") +
      labs(title = "Cytokine release syndrome", x = "Time (days)", y = NULL) + theme_all()
  })

  output$endpoint_tbl <- renderTable({
    s <- scen(); e <- endpoints(sim(), min(s$t_resp, input$horizon))
    data.frame(
      Endpoint = c("Blasts on the response day (%)", "Morphological CR", "MRD negative (<0.01 %)",
                   "Relapse within the horizon", "ANC nadir (10^9/L)", "Platelet nadir (10^9/L)",
                   "Any febrile neutropenia", "Peak CRS grade", "Peak IL-6 (pg/mL)",
                   "Peak CAR-T in blood (cells/uL)"),
      Value = c(signif(e$blast_resp, 4), ifelse(e$CR == 1, "yes", "no"),
                ifelse(e$MRDneg == 1, "yes", "no"), ifelse(e$relapse == 1, "yes", "no"),
                round(e$ANC_nadir, 2), round(e$PLT_nadir, 0),
                ifelse(e$FN == 1, "yes", "no"), e$CRSmax, round(e$IL6max, 0),
                round(e$CARTpeak, 1)))
  })

  output$cns <- renderPlot(line_plot(sim(), "CNS_out", "CNS sanctuary burden",
                                     "CNS burden index"))

  output$pop_tbl <- renderTable({
    p <- pop(); e <- p$ep
    data.frame(
      Endpoint = c("Patients simulated", "Morphological CR (%)",
                   "MRD negative among responders (%)", "Relapse within the horizon (%)",
                   "Any-grade CRS (%)", "Grade >=3 CRS (%)",
                   "Febrile neutropenia (%)", "Median ANC nadir (10^9/L)"),
      Value = c(nrow(e), round(100 * mean(e$CR), 1),
                round(100 * ifelse(sum(e$CR) > 0, mean(e$MRDneg[e$CR == 1]), 0), 1),
                round(100 * mean(e$relapse), 1), round(100 * mean(e$CRSmax >= 1), 1),
                round(100 * mean(e$CRSmax >= 3), 1), round(100 * mean(e$FN), 1),
                round(median(e$ANC_nadir), 2)))
  })

  output$pop_plot <- renderPlot({
    d <- pop()$sim
    ggplot(d, aes(time, pmax(BLAST, 1e-10), group = ID)) +
      geom_line(alpha = 0.25, colour = "#1f4e79") +
      geom_hline(yintercept = 5, linetype = "dashed", colour = "grey40") +
      scale_y_log10() +
      labs(title = "Virtual population: marrow blast trajectories",
           x = "Time (days)", y = "Blasts (%, log scale)") + theme_all()
  })

  output$calib <- renderTable({
    f <- file.path(.all_dir, "all_calibration.csv")
    if (file.exists(f)) utils::read.csv(f, check.names = FALSE) else
      data.frame(Note = "Run all_validate() to build all_calibration.csv")
  })
}

shinyApp(ui, server)
