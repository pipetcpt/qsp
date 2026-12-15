## ============================================================
## Chronic Spontaneous Urticaria (CSU) QSP — Shiny dashboard
##
## Version 2.0 (2026-12-15).  The v1 app carried its own second copy
## of the mrgsolve model, which (like the model script) never compiled,
## so the app could not start.  This version reads the model code out
## of csu_mrgsolve_model.R, so there is exactly one model in the
## directory and the dashboard can never drift away from it.
##
## Run:  shiny::runApp("csu_shiny_app.R")
## ============================================================

library(shiny)
library(shinydashboard)
library(mrgsolve)
library(dplyr)
library(tidyr)
library(ggplot2)
library(DT)

## ----------------------------------------------------------
## Model: single source of truth
## ----------------------------------------------------------
.read_csu_code <- function() {
  f <- "csu_mrgsolve_model.R"
  if (!file.exists(f)) {
    f <- file.path(dirname(sys.frame(1)$ofile %||% "."), "csu_mrgsolve_model.R")
  }
  src <- readLines(f, warn = FALSE)
  i <- grep("^csu_code <- '", src)
  j <- grep("^'$", src); j <- j[j > i][1]
  paste(src[(i + 1):(j - 1)], collapse = "\n")
}
`%||%` <- function(a, b) if (is.null(a)) b else a

csu_mod <- mcode("csu_shiny_v2", .read_csu_code(), quiet = TRUE)

WK     <- 168
LEADIN <- 4 * WK   # antihistamine lead-in; t = 0 of the plots is randomisation

ARMS <- c("No treatment",
          "Cetirizine 10 mg QD",
          "Updosed antihistamine 40 mg/day",
          "AH + omalizumab 150 mg q4w",
          "AH + omalizumab 300 mg q4w",
          "AH + dupilumab 300 mg q2w",
          "AH + remibrutinib 25 mg BID",
          "AH + ciclosporin 100 mg BID")

build_events <- function(arm, weeks) {
  n_ah <- ceiling((LEADIN + weeks * WK) / 24)
  ah   <- ev(amt = 10, cmt = "AH_gut", ii = 24, addl = n_ah - 1)
  ah_lead <- ev(amt = 10, cmt = "AH_gut", ii = 24, addl = 4 * 7 - 1)
  n_bid <- ceiling(weeks * WK / 12)
  switch(arm,
    "No treatment"                    = ev(amt = 0, cmt = "AH_gut"),
    "Cetirizine 10 mg QD"             = ah,
    "Updosed antihistamine 40 mg/day" = c(ah_lead,
        ev(time = LEADIN, amt = 10, cmt = "AH_gut", ii = 6,
           addl = ceiling(weeks * WK / 6) - 1)),
    "AH + omalizumab 150 mg q4w"      = c(ah,
        ev(time = LEADIN, amt = 150, cmt = "OMA_sc", ii = 4 * WK,
           addl = max(0, ceiling(weeks / 4) - 1))),
    "AH + omalizumab 300 mg q4w"      = c(ah,
        ev(time = LEADIN, amt = 300, cmt = "OMA_sc", ii = 4 * WK,
           addl = max(0, ceiling(weeks / 4) - 1))),
    "AH + dupilumab 300 mg q2w"       = c(ah,
        ev(time = LEADIN, amt = 600, cmt = "DUP_sc"),
        ev(time = LEADIN + 2 * WK, amt = 300, cmt = "DUP_sc", ii = 2 * WK,
           addl = max(0, ceiling(weeks / 2) - 2))),
    "AH + remibrutinib 25 mg BID"     = c(ah,
        ev(time = LEADIN, amt = 25, cmt = "BTK_gut", ii = 12, addl = n_bid - 1)),
    "AH + ciclosporin 100 mg BID"     = c(ah,
        ev(time = LEADIN, amt = 100, cmt = "CSA_gut", ii = 12, addl = n_bid - 1))
  )
}

simulate_arm <- function(arm, weeks, pars = list(), delta = 6) {
  m <- if (length(pars)) param(csu_mod, pars) else csu_mod
  as.data.frame(mrgsim(m, events = build_events(arm, weeks),
                       end = LEADIN + weeks * WK, delta = delta,
                       obsonly = TRUE)) %>%
    mutate(arm = arm, week = (time - LEADIN) / WK) %>%
    filter(week >= -4)
}

at_week <- function(d, w) d[which.min(abs(d$week - w)), ]

thm <- theme_classic(base_size = 13) +
  theme(legend.position = "bottom", legend.title = element_blank(),
        plot.title = element_text(face = "bold", size = 13))

line_plot <- function(d, y, title, ylab, logy = FALSE, hline = NULL) {
  p <- ggplot(d, aes(week, .data[[y]], colour = arm)) +
    geom_line(linewidth = 0.9) +
    geom_vline(xintercept = 0, linetype = "dotted", colour = "grey50") +
    labs(title = title, x = "Weeks from randomisation", y = ylab) + thm
  if (!is.null(hline))
    p <- p + geom_hline(yintercept = hline, linetype = "dashed", colour = "grey40")
  if (logy) p <- p + scale_y_log10()
  p
}

## ----------------------------------------------------------
## UI
## ----------------------------------------------------------
ui <- dashboardPage(
  dashboardHeader(title = "CSU QSP Dashboard", titleWidth = 300),
  dashboardSidebar(width = 300,
    sidebarMenu(id = "tabs",
      menuItem("Patient profile",      tabName = "patient",  icon = icon("user")),
      menuItem("Drug PK",              tabName = "pk",       icon = icon("flask")),
      menuItem("IgE & mast cells",     tabName = "ige",      icon = icon("allergies")),
      menuItem("Cytokine network",     tabName = "cyto",     icon = icon("project-diagram")),
      menuItem("Clinical endpoints",   tabName = "clin",     icon = icon("chart-line")),
      menuItem("Scenario comparison",  tabName = "compare",  icon = icon("balance-scale")),
      menuItem("Biomarkers",           tabName = "bio",      icon = icon("vial")),
      menuItem("Model & references",   tabName = "about",    icon = icon("book"))
    ),
    hr(),
    selectInput("arm", "Treatment arm", choices = ARMS,
                selected = "AH + omalizumab 300 mg q4w"),
    sliderInput("weeks", "Follow-up (weeks from randomisation)",
                min = 4, max = 52, value = 24, step = 4),
    sliderInput("ige0", "Baseline free IgE (IU/mL)",
                min = 10, max = 500, value = 103, step = 1),
    sliderInput("drive", "Disease drive (1 = reference severity)",
                min = 0.4, max = 1.6, value = 1.0, step = 0.05),
    sliderInput("find", "IgE-independent share of mast-cell activation",
                min = 0.05, max = 0.70, value = 0.30, step = 0.05),
    sliderInput("kremit", "Spontaneous remission rate (1/h)",
                min = 0, max = 5e-4, value = 1.6e-4, step = 2e-5),
    helpText("The IgE-independent share stands for MRGPRX2, complement and",
             "type IIb autoantibody signalling. Raising it makes the patient",
             "less responsive to anti-IgE therapy.")
  ),
  dashboardBody(
    tabItems(
      tabItem("patient",
        fluidRow(
          valueBoxOutput("vb_base", width = 3),
          valueBoxOutput("vb_end",  width = 3),
          valueBoxOutput("vb_resp", width = 3),
          valueBoxOutput("vb_wcu",  width = 3)
        ),
        fluidRow(
          box(title = "UAS7 trajectory for the selected patient", width = 8,
              status = "primary", solidHeader = TRUE,
              plotOutput("p_patient_uas7", height = 340)),
          box(title = "Baseline state", width = 4, status = "info",
              solidHeader = TRUE, tableOutput("t_baseline"))
        ),
        fluidRow(
          box(title = "Itch (ISS7) and hive (HSS7) components", width = 12,
              status = "primary", solidHeader = TRUE,
              plotOutput("p_components", height = 300))
        )
      ),
      tabItem("pk",
        fluidRow(
          box(title = "Monoclonal antibodies (mg/L)", width = 6, status = "primary",
              solidHeader = TRUE, plotOutput("p_pk_mab", height = 320)),
          box(title = "Small molecules (mg/L)", width = 6, status = "primary",
              solidHeader = TRUE, plotOutput("p_pk_sm", height = 320))
        ),
        fluidRow(
          box(title = "Covalent BTK occupancy", width = 6, status = "info",
              solidHeader = TRUE, plotOutput("p_btkocc", height = 300)),
          box(title = "Exposure summary at the end of follow-up", width = 6,
              status = "info", solidHeader = TRUE, tableOutput("t_pk"))
        )
      ),
      tabItem("ige",
        fluidRow(
          box(title = "Free and total serum IgE", width = 6, status = "primary",
              solidHeader = TRUE, plotOutput("p_ige", height = 320)),
          box(title = "Mast-cell FcepsilonRI expression", width = 6,
              status = "primary", solidHeader = TRUE,
              plotOutput("p_fcer", height = 320))
        ),
        fluidRow(
          box(title = "Mast-cell activation index", width = 6, status = "info",
              solidHeader = TRUE, plotOutput("p_mc", height = 300)),
          box(title = "Skin and plasma histamine", width = 6, status = "info",
              solidHeader = TRUE, plotOutput("p_hist", height = 300))
        )
      ),
      tabItem("cyto",
        fluidRow(
          box(title = "Type-2 cytokines (relative to untreated baseline)",
              width = 12, status = "primary", solidHeader = TRUE,
              plotOutput("p_cyto", height = 420))
        ),
        fluidRow(
          box(title = "IL-31: the H1-independent itch axis", width = 12,
              status = "info", solidHeader = TRUE,
              plotOutput("p_il31", height = 300))
        )
      ),
      tabItem("clin",
        fluidRow(
          box(title = "UAS7 (0-42) with the well-controlled threshold",
              width = 12, status = "primary", solidHeader = TRUE,
              plotOutput("p_uas7", height = 380))
        ),
        fluidRow(
          box(title = "ISS7 (itch) and HSS7 (hives)", width = 7,
              status = "info", solidHeader = TRUE,
              plotOutput("p_iss_hss", height = 320)),
          box(title = "Endpoints for the selected arm", width = 5,
              status = "info", solidHeader = TRUE, tableOutput("t_clin"))
        )
      ),
      tabItem("compare",
        fluidRow(
          box(title = "All treatment scenarios", width = 12, status = "primary",
              solidHeader = TRUE, plotOutput("p_compare", height = 420))
        ),
        fluidRow(
          box(title = "Endpoint table (all arms, current patient)", width = 12,
              status = "info", solidHeader = TRUE,
              DT::dataTableOutput("dt_compare"))
        )
      ),
      tabItem("bio",
        fluidRow(
          box(title = "Blood basophils (% of healthy)", width = 6,
              status = "primary", solidHeader = TRUE,
              plotOutput("p_baso", height = 300)),
          box(title = "Lesional skin eosinophils", width = 6,
              status = "primary", solidHeader = TRUE,
              plotOutput("p_eos", height = 300))
        ),
        fluidRow(
          box(title = "Plasma D-dimer (severity biomarker)", width = 6,
              status = "info", solidHeader = TRUE,
              plotOutput("p_ddim", height = 300)),
          box(title = "Biomarker summary", width = 6, status = "info",
              solidHeader = TRUE, tableOutput("t_bio"))
        )
      ),
      tabItem("about",
        box(width = 12, status = "primary", solidHeader = TRUE,
            title = "About this model",
            htmlOutput("about_html"))
      )
    )
  )
)

## ----------------------------------------------------------
## Server
## ----------------------------------------------------------
server <- function(input, output, session) {

  pars <- reactive(list(
    IgE0   = input$ige0 * 0.0126,   # IU/mL -> nM
    f_ind  = input$find,
    kremit = input$kremit
  ))

  # the disease-drive slider scales the initial drive via Drive_inf-relative
  # severity: implemented by scaling the mast-cell activation rate, which is
  # what "more severe disease" means in this model
  pars_all <- reactive(c(pars(), list(kact_MC = 0.300 * input$drive)))

  sim_sel <- reactive({
    simulate_arm(input$arm, input$weeks, pars_all())
  })

  sim_all <- reactive({
    bind_rows(lapply(ARMS, simulate_arm, weeks = input$weeks, pars = pars_all()))
  })

  ## ---------------- Patient profile ----------------
  output$vb_base <- renderValueBox({
    valueBox(sprintf("%.1f", at_week(sim_sel(), 0)$UAS7),
             "UAS7 at randomisation", icon = icon("flag"), color = "red")
  })
  output$vb_end <- renderValueBox({
    valueBox(sprintf("%.1f", at_week(sim_sel(), input$weeks)$UAS7),
             sprintf("UAS7 at week %d", input$weeks),
             icon = icon("flag-checkered"), color = "green")
  })
  output$vb_resp <- renderValueBox({
    d <- sim_sel()
    valueBox(sprintf("%+.1f", at_week(d, input$weeks)$UAS7 - at_week(d, 0)$UAS7),
             "Change in UAS7", icon = icon("arrow-down"), color = "blue")
  })
  output$vb_wcu <- renderValueBox({
    ok <- at_week(sim_sel(), input$weeks)$UAS7 <= 6
    valueBox(if (ok) "Yes" else "No", "Well-controlled (UAS7 <= 6)",
             icon = icon("check"), color = if (ok) "olive" else "orange")
  })
  output$p_patient_uas7 <- renderPlot(
    line_plot(sim_sel(), "UAS7", paste0("UAS7 — ", input$arm),
              "UAS7 (0-42)", hline = 6) + guides(colour = "none")
  )
  output$t_baseline <- renderTable({
    b <- at_week(sim_sel(), 0)
    data.frame(
      Quantity = c("UAS7", "ISS7 (itch)", "HSS7 (hives)", "Free IgE (IU/mL)",
                   "FcepsilonRI (% baseline)", "Basophils (% healthy)",
                   "Skin histamine (nM)"),
      Value = sprintf("%.2f", c(b$UAS7, b$ISS7, b$HSS7, b$IgE_free_IU,
                                b$FcER_pct, b$Baso_pct, b$Hskin))
    )
  })
  output$p_components <- renderPlot({
    d <- sim_sel() %>%
      select(week, ISS7, HSS7) %>%
      pivot_longer(-week, names_to = "component", values_to = "score")
    ggplot(d, aes(week, score, colour = component)) +
      geom_line(linewidth = 0.9) +
      geom_vline(xintercept = 0, linetype = "dotted", colour = "grey50") +
      labs(title = "Weekly itch and hive scores (each 0-21)",
           x = "Weeks from randomisation", y = "Weekly score") + thm
  })

  ## ---------------- PK ----------------
  output$p_pk_mab <- renderPlot({
    d <- sim_sel() %>% select(week, Omalizumab = CONC_OMA, Dupilumab = CONC_DUP) %>%
      pivot_longer(-week, names_to = "drug", values_to = "conc")
    if (max(d$conc) <= 0) d$conc <- d$conc + 1e-6
    ggplot(d, aes(week, conc, colour = drug)) + geom_line(linewidth = 0.9) +
      labs(title = "Antibody plasma concentration",
           x = "Weeks from randomisation", y = "mg/L") + thm
  })
  output$p_pk_sm <- renderPlot({
    d <- sim_sel() %>%
      select(week, Cetirizine = CONC_AH, Remibrutinib = CONC_BTK,
             Ciclosporin = CONC_CSA) %>%
      pivot_longer(-week, names_to = "drug", values_to = "conc")
    ggplot(d, aes(week, conc, colour = drug)) + geom_line(linewidth = 0.7) +
      labs(title = "Oral drug plasma concentration",
           x = "Weeks from randomisation", y = "mg/L") + thm
  })
  output$p_btkocc <- renderPlot(
    line_plot(sim_sel(), "BTKocc", "Fraction of mast-cell BTK inactivated",
              "Occupancy (0-1)") + guides(colour = "none")
  )
  output$t_pk <- renderTable({
    e <- at_week(sim_sel(), input$weeks)
    data.frame(
      Drug = c("Cetirizine", "Omalizumab", "Dupilumab", "Remibrutinib",
               "Ciclosporin"),
      `Concentration (mg/L)` = sprintf("%.4g", c(e$CONC_AH, e$CONC_OMA,
                                                 e$CONC_DUP, e$CONC_BTK,
                                                 e$CONC_CSA)),
      check.names = FALSE)
  })

  ## ---------------- IgE & mast cells ----------------
  output$p_ige <- renderPlot({
    d <- sim_sel() %>% select(week, Free = IgE_free_IU, Total = IgE_total_IU) %>%
      pivot_longer(-week, names_to = "pool", values_to = "IgE")
    ggplot(d, aes(week, IgE, colour = pool)) + geom_line(linewidth = 0.9) +
      geom_vline(xintercept = 0, linetype = "dotted", colour = "grey50") +
      labs(title = "Serum IgE (free and omalizumab-complexed)",
           x = "Weeks from randomisation", y = "IU/mL") + thm
  })
  output$p_fcer <- renderPlot(
    line_plot(sim_sel(), "FcER_pct",
              "FcepsilonRI on skin mast cells", "% of untreated baseline") +
      guides(colour = "none")
  )
  output$p_mc <- renderPlot(
    line_plot(sim_sel(), "MCact", "Mast-cell activation",
              "Activation index (baseline = 1)") + guides(colour = "none")
  )
  output$p_hist <- renderPlot({
    d <- sim_sel() %>% select(week, Skin = Hskin, Plasma = Hplas) %>%
      pivot_longer(-week, names_to = "site", values_to = "H")
    ggplot(d, aes(week, H, colour = site)) + geom_line(linewidth = 0.9) +
      scale_y_log10() +
      labs(title = "Histamine", x = "Weeks from randomisation", y = "nM") + thm
  })

  ## ---------------- Cytokines ----------------
  output$p_cyto <- renderPlot({
    d <- sim_sel() %>%
      select(week, `IL-4` = IL4, `IL-13` = IL13, `IL-31` = IL31, `IL-33` = IL33) %>%
      pivot_longer(-week, names_to = "cytokine", values_to = "level")
    ggplot(d, aes(week, level, colour = cytokine)) + geom_line(linewidth = 0.9) +
      geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +
      geom_vline(xintercept = 0, linetype = "dotted", colour = "grey50") +
      labs(title = "Type-2 cytokine network",
           x = "Weeks from randomisation",
           y = "Relative to untreated baseline") + thm
  })
  output$p_il31 <- renderPlot(
    line_plot(sim_sel(), "IL31", "IL-31 drives itch that H1 blockade cannot reach",
              "IL-31 (relative)") + guides(colour = "none")
  )

  ## ---------------- Clinical ----------------
  output$p_uas7 <- renderPlot(
    line_plot(sim_sel(), "UAS7", paste0("UAS7 — ", input$arm), "UAS7 (0-42)",
              hline = 6) + guides(colour = "none")
  )
  output$p_iss_hss <- renderPlot({
    d <- sim_sel() %>% select(week, ISS7, HSS7) %>%
      pivot_longer(-week, names_to = "score", values_to = "value")
    ggplot(d, aes(week, value, colour = score)) + geom_line(linewidth = 0.9) +
      labs(title = "Weekly component scores",
           x = "Weeks from randomisation", y = "Score (0-21)") + thm
  })
  output$t_clin <- renderTable({
    d <- sim_sel()
    ws <- unique(pmin(c(0, 4, 12, 24), input$weeks))
    data.frame(
      Week = ws,
      UAS7 = sprintf("%.1f", sapply(ws, function(w) at_week(d, w)$UAS7)),
      ISS7 = sprintf("%.1f", sapply(ws, function(w) at_week(d, w)$ISS7)),
      HSS7 = sprintf("%.1f", sapply(ws, function(w) at_week(d, w)$HSS7)),
      `UAS7<=6` = sapply(ws, function(w)
        if (at_week(d, w)$UAS7 <= 6) "yes" else "no"),
      check.names = FALSE)
  })

  ## ---------------- Comparison ----------------
  output$p_compare <- renderPlot(
    line_plot(sim_all(), "UAS7", "UAS7 by treatment scenario",
              "UAS7 (0-42)", hline = 6)
  )
  output$dt_compare <- DT::renderDataTable({
    d <- sim_all()
    tab <- d %>% group_by(arm) %>% group_modify(~ tibble(
      `UAS7 wk0`   = round(at_week(.x, 0)$UAS7, 1),
      `UAS7 wk12`  = round(at_week(.x, min(12, input$weeks))$UAS7, 1),
      `UAS7 end`   = round(at_week(.x, input$weeks)$UAS7, 1),
      `Change`     = round(at_week(.x, input$weeks)$UAS7 - at_week(.x, 0)$UAS7, 1),
      `Free IgE (IU/mL)` = round(at_week(.x, input$weeks)$IgE_free_IU, 1),
      `FcepsilonRI (%)`  = round(at_week(.x, input$weeks)$FcER_pct, 1)
    )) %>% ungroup() %>% arrange(match(arm, ARMS))
    DT::datatable(tab, rownames = FALSE, options = list(dom = "t", pageLength = 10))
  })

  ## ---------------- Biomarkers ----------------
  output$p_baso <- renderPlot(
    line_plot(sim_sel(), "Baso_pct", "Blood basophils", "% of healthy count",
              hline = 100) + guides(colour = "none")
  )
  output$p_eos <- renderPlot(
    line_plot(sim_sel(), "Eos", "Skin eosinophils", "Relative to baseline") +
      guides(colour = "none")
  )
  output$p_ddim <- renderPlot(
    line_plot(sim_sel(), "Ddim", "Plasma D-dimer", "Relative to baseline") +
      guides(colour = "none")
  )
  output$t_bio <- renderTable({
    b <- at_week(sim_sel(), 0); e <- at_week(sim_sel(), input$weeks)
    data.frame(
      Biomarker = c("Free IgE (IU/mL)", "Total IgE (IU/mL)",
                    "FcepsilonRI (% baseline)", "Basophils (% healthy)",
                    "Skin eosinophils (rel)", "D-dimer (rel)",
                    "Plasma histamine (nM)"),
      Baseline = sprintf("%.2f", c(b$IgE_free_IU, b$IgE_total_IU, b$FcER_pct,
                                   b$Baso_pct, b$Eos, b$Ddim, b$Hplas)),
      `End of follow-up` = sprintf("%.2f", c(e$IgE_free_IU, e$IgE_total_IU,
                                             e$FcER_pct, e$Baso_pct, e$Eos,
                                             e$Ddim, e$Hplas)),
      check.names = FALSE)
  })

  ## ---------------- About ----------------
  output$about_html <- renderUI(HTML(paste0(
    "<p>Chronic spontaneous urticaria QSP model, version 2.0 ",
    "(rebuilt 2026-12-15 during routine validation). ",
    "30 ODE compartments; the model code is read from ",
    "<code>csu_mrgsolve_model.R</code>, so this dashboard and the model ",
    "script can never diverge.</p>",
    "<p><b>Calibration.</b> UAS7 at randomisation 31 ",
    "(ASTERIA I/II, GLACIAL, CUPID, REMIX entry criteria); week-12 UAS7 of ",
    "23 on antihistamine alone, 9.3 on omalizumab 300 mg q4w, 10.4 on ",
    "remibrutinib 25 mg BID; week-24 UAS7 of 11.4 on dupilumab 300 mg q2w. ",
    "Omalizumab suppresses free IgE by 94% and FcepsilonRI to 14% of ",
    "baseline, and raises total IgE threefold.</p>",
    "<p><b>Known limitation.</b> This is a mean-patient model with linear ",
    "omalizumab PK, so it does not reproduce the clinical gap between the ",
    "150 mg and 300 mg arms of ASTERIA II: free IgE is already suppressed ",
    "by about 89% at 150 mg. That gap is a responder-fraction effect ",
    "driven by baseline-IgE heterogeneity and needs a population model.</p>",
    "<p><b>Key references.</b> Maurer 2013 NEJM, ASTERIA II (PMID 23432142); ",
    "Saini 2015 J Invest Dermatol, ASTERIA I (25046337); ",
    "Kaplan 2013 JACI, GLACIAL (23810097); ",
    "Maurer 2024 JACI, CUPID A/B (38431226); ",
    "Metz 2025 NEJM, REMIX-1/2 (40043237); ",
    "Lowe 2009 Br J Clin Pharmacol, omalizumab PK/PD (19660004); ",
    "Zuberbier 2022 Allergy, EAACI/GA2LEN guideline (34536239). ",
    "Full list in <code>csu_references.md</code>.</p>",
    "<p><i>Educational and research model only. Not for clinical use.</i></p>"
  )))
}

shinyApp(ui, server)
