## =============================================================================
## CIDP QSP Interactive Dashboard (v2)
## Chronic Inflammatory Demyelinating Polyradiculoneuropathy
##
## 8 tabs: Patient Profile · Drug PK · Immune Pathways · Nerve Pathology &
##         Electrophysiology · Clinical Endpoints · Scenario Comparison ·
##         Biomarkers · Trial Calibration
##
## This app runs the SAME mrgsolve model as cidp_mrgsolve_model.R, with the
## same dosing events.  The v1 app re-implemented the ODEs in deSolve and then
## never administered a single dose, so all six of its "treatment scenarios"
## were numerically identical to the untreated run.  Sourcing the one model
## definition makes that class of divergence impossible.
##
## Run with:  Rscript -e 'shiny::runApp("cidp/cidp_shiny_app.R", port = 8080)'
## =============================================================================

library(shiny)
library(mrgsolve)
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

## ── Load the model definition without running the scenario script ────────────
.here <- function(f) {
  for (p in c(file.path("cidp", f), f, file.path(dirname(sys.frame(1)$ofile %||% "."), f))) {
    if (file.exists(p)) return(p)
  }
  f
}
`%||%` <- function(a, b) if (is.null(a)) b else a

MODEL_FILE <- if (file.exists("cidp/cidp_mrgsolve_model.R")) "cidp/cidp_mrgsolve_model.R" else
              if (file.exists("cidp_mrgsolve_model.R"))      "cidp_mrgsolve_model.R" else
              stop("cidp_mrgsolve_model.R not found; run from the repository root or cidp/")

## Take only the model definition and the dosing helpers (everything above the
## scenario section), so starting the app does not run the whole trial suite.
.src   <- readLines(MODEL_FILE)
.cut   <- grep("^## ELEVEN TREATMENT SCENARIOS", .src)
.cut   <- if (length(.cut)) .cut[1] - 2L else length(.src)
eval(parse(text = paste(.src[seq_len(.cut)], collapse = "\n")), envir = globalenv())

THEME <- theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "#EEF2F7", colour = NA),
        legend.position = "bottom")

PAL <- c("Untreated" = "#B3261E", "Selected regimen" = "#1565C0",
         "IVIG q3w" = "#1565C0", "SCIG weekly" = "#00838F",
         "Prednisolone" = "#EF6C00", "Pulsed dexamethasone" = "#8E24AA",
         "PLEX then IVIG" = "#2E7D32", "Efgartigimod" = "#0097A7",
         "Rituximab" = "#5D4037")

## =============================================================================
## Regimen builders — every regimen returns a real mrgsolve event object
## =============================================================================
build_regimen <- function(name, bw, ivig_dose, ivig_int, scig_dose, pred_mg,
                          efg_mg, rtx_mg, n_plex, end) {
  switch(name,
    "None (untreated)" = NULL,
    "IVIG induction + maintenance" =
      c(ivig_ev(0, 2.0, bw = bw),
        ivig_ev(seq(ivig_int, end, by = ivig_int), ivig_dose, bw = bw)),
    "IVIG, withdrawn at week 24" =
      c(ivig_ev(0, 2.0, bw = bw),
        ivig_ev(seq(ivig_int, 168, by = ivig_int), ivig_dose, bw = bw)),
    "SCIG weekly maintenance" =
      c(ivig_ev(0, 2.0, bw = bw), scig_ev(seq(7, end, by = 7), scig_dose, bw = bw)),
    "Prednisolone daily, tapered" = {
      d <- 0:(end - 1)
      mg <- ifelse(d < 42, pred_mg,
            ifelse(d < 84, pred_mg * 0.67,
            ifelse(d < 126, pred_mg * 0.42,
            ifelse(d < 168, pred_mg * 0.25,
            ifelse(d < 210, pred_mg * 0.125, pred_mg * 0.083)))))
      pred_ev(d, mg)
    },
    "Pulsed dexamethasone 40 mg x4d monthly" = dex_ev(seq(0, min(end - 5, 140), by = 28)),
    "Plasma exchange then IVIG" =
      c(plex_ev(c(0, 2, 4, 7, 9, 11)[seq_len(n_plex)]),
        ivig_ev(seq(21, end, by = ivig_int), ivig_dose, bw = bw)),
    "Efgartigimod PH20 SC weekly" = efg_ev(seq(0, end, by = 7), efg_mg),
    "Rituximab 4 weekly + 6-month cycle" =
      c(rtx_ev(c(0, 7, 14, 21), rtx_mg), rtx_ev(c(182, 189), rtx_mg)),
    "Azathioprine + prednisolone" = {
      d <- 0:(end - 1)
      mg <- ifelse(d < 42, pred_mg, ifelse(d < 126, pred_mg * 0.42, pred_mg * 0.125))
      pred_ev(d, mg)
    },
    NULL)
}

regimen_pars <- function(name) if (name == "Azathioprine + prednisolone") list(AZA_ON = 1) else list()

REGIMENS <- c("None (untreated)", "IVIG induction + maintenance",
              "IVIG, withdrawn at week 24", "SCIG weekly maintenance",
              "Prednisolone daily, tapered", "Pulsed dexamethasone 40 mg x4d monthly",
              "Plasma exchange then IVIG", "Efgartigimod PH20 SC weekly",
              "Rituximab 4 weekly + 6-month cycle", "Azathioprine + prednisolone")

simulate <- function(regimen, pars, bw, ivig_dose, ivig_int, scig_dose, pred_mg,
                     efg_mg, rtx_mg, n_plex, end) {
  evs <- build_regimen(regimen, bw, ivig_dose, ivig_int, scig_dose, pred_mg,
                       efg_mg, rtx_mg, n_plex, end)
  run_sim(evs, c(pars, regimen_pars(regimen)), end = end)
}

## =============================================================================
## UI
## =============================================================================
ui <- fluidPage(
  title = "CIDP QSP Dashboard",
  tags$head(tags$style(HTML("
    body { background:#F7F9FC; }
    .hdr { background:#102A43; color:#fff; padding:14px 18px; border-radius:6px;
           margin-bottom:14px; }
    .hdr h2 { margin:0; font-size:21px; font-weight:600; }
    .hdr p  { margin:4px 0 0; font-size:13px; color:#BCCCDC; }
    .kpi { background:#fff; border:1px solid #D9E2EC; border-radius:6px;
           padding:10px 12px; margin-bottom:8px; }
    .kpi .lab { font-size:11px; color:#627D98; text-transform:uppercase;
                letter-spacing:.4px; }
    .kpi .val { font-size:21px; font-weight:600; color:#102A43; }
    .kpi .sub { font-size:11px; color:#829AB1; }
    .well { background:#fff; border-color:#D9E2EC; }
  "))),

  div(class = "hdr",
      h2("CIDP Quantitative Systems Pharmacology Dashboard"),
      p("Bistable autoreactive clone · dual IgG1/IgG3 and IgG4 humoral axes · ",
        "conduction block separated from axonal loss · 34 ODE states")),

  sidebarLayout(
    sidebarPanel(
      width = 3,
      h5("Patient"),
      sliderInput("bw",  "Body weight (kg)", 40, 130, 70, 5),
      sliderInput("sev", "Disease severity", 1, 3, 2, 0.25),
      sliderInput("dur", "Symptom duration before presentation (years)", 0.5, 10, 2, 0.5),
      selectInput("sub", "Phenotype",
                  c("Classic CIDP (IgG1/IgG3, complement-fixing)" = 0,
                    "Autoimmune nodopathy (anti-NF155/CNTN1, IgG4)" = 1)),
      sliderInput("sens", "Immunotherapy responsiveness", 0.2, 1.8, 1.0, 0.1),
      hr(),
      h5("Regimen"),
      selectInput("reg", "Treatment", REGIMENS, selected = "IVIG induction + maintenance"),
      conditionalPanel("input.reg.indexOf('IVIG') >= 0 || input.reg.indexOf('Plasma') >= 0",
        sliderInput("ivig_dose", "IVIG maintenance (g/kg)", 0.4, 2.0, 1.0, 0.2),
        sliderInput("ivig_int",  "IVIG interval (days)",    14, 42, 21, 7)),
      conditionalPanel("input.reg.indexOf('SCIG') >= 0",
        sliderInput("scig_dose", "SCIG weekly (g/kg)", 0.1, 0.6, 0.4, 0.1)),
      conditionalPanel("input.reg.indexOf('rednisolone') >= 0",
        sliderInput("pred_mg", "Prednisolone starting dose (mg/day)", 10, 100, 60, 5)),
      conditionalPanel("input.reg.indexOf('Efgartigimod') >= 0",
        sliderInput("efg_mg", "Efgartigimod SC (mg/week)", 250, 1500, 1000, 250)),
      conditionalPanel("input.reg.indexOf('Rituximab') >= 0",
        sliderInput("rtx_mg", "Rituximab per infusion (mg)", 300, 1200, 700, 100)),
      conditionalPanel("input.reg.indexOf('Plasma') >= 0",
        sliderInput("n_plex", "Plasma-exchange sessions", 3, 6, 5, 1)),
      hr(),
      sliderInput("end", "Simulation horizon (days)", 90, 730, 365, 30),
      helpText("Every regimen is administered as real mrgsolve dosing events ",
               "against the same model used by cidp_mrgsolve_model.R.")
    ),

    mainPanel(
      width = 9,
      tabsetPanel(
        id = "tabs",
        tabPanel("Patient Profile",
                 br(), fluidRow(uiOutput("kpis")),
                 plotOutput("p_profile", height = 330),
                 h5("Baseline fixed point"), tableOutput("t_baseline")),
        tabPanel("Drug PK", br(), plotOutput("p_pk", height = 430),
                 h5("Exposure summary"), tableOutput("t_pk")),
        tabPanel("Immune Pathways", br(), plotOutput("p_immune", height = 470),
                 helpText("The autoreactive clone (Tauto) is bistable. Therapy that ",
                          "drives it below the separatrix gives drug-free remission; ",
                          "therapy acting only on downstream effectors relapses on ",
                          "withdrawal.")),
        tabPanel("Nerve Pathology & Electrophysiology",
                 br(), plotOutput("p_nerve", height = 470)),
        tabPanel("Clinical Endpoints", br(), plotOutput("p_clin", height = 430),
                 h5("Endpoints at week 24 and at the end of follow-up"),
                 tableOutput("t_clin")),
        tabPanel("Scenario Comparison", br(),
                 checkboxGroupInput("cmp", "Regimens to overlay", REGIMENS,
                   selected = c("None (untreated)", "IVIG induction + maintenance",
                                "Efgartigimod PH20 SC weekly",
                                "Pulsed dexamethasone 40 mg x4d monthly"),
                   inline = TRUE),
                 plotOutput("p_cmp", height = 450), tableOutput("t_cmp")),
        tabPanel("Biomarkers", br(), plotOutput("p_biom", height = 470),
                 helpText("Serum NfL tracks the instantaneous rate of axonal loss, ",
                          "not cumulative damage, so it falls within weeks of an ",
                          "effective response while disability recovers more slowly.")),
        tabPanel("Trial Calibration", br(),
                 h5("Calibration targets used to build this model"),
                 tableOutput("t_trials"),
                 helpText("Validation of the model against these targets is reported ",
                          "in cidp_validation_report.md."))
      )
    )
  )
)

## =============================================================================
## Server
## =============================================================================
server <- function(input, output, session) {

  pars <- reactive(list(SEV = input$sev, NODOPATHY = as.numeric(input$sub),
                        DURATION = input$dur, BW = input$bw, DRUGSENS = input$sens))

  sim <- reactive({
    simulate(input$reg, pars(), input$bw, input$ivig_dose, input$ivig_int,
             input$scig_dose, input$pred_mg, input$efg_mg, input$rtx_mg,
             input$n_plex, input$end)
  })

  untreated <- reactive(run_sim(NULL, pars(), end = input$end))

  both <- reactive({
    bind_rows(mutate(untreated(), Arm = "Untreated"),
              mutate(sim(),       Arm = "Selected regimen"))
  })

  kpi <- function(lab, val, sub = "")
    column(3, div(class = "kpi", div(class = "lab", lab),
                  div(class = "val", val), div(class = "sub", sub)))

  output$kpis <- renderUI({
    d <- sim(); a <- d[1, ]; b <- d[nrow(d), ]
    tagList(
      kpi("INCAT disability", sprintf("%.1f → %.1f", a$INCAT, b$INCAT),
          "0 best, 10 worst"),
      kpi("I-RODS centile", sprintf("%.0f → %.0f", a$IRODS, b$IRODS),
          "higher is better"),
      kpi("Conduction block", sprintf("%.0f%% → %.0f%%", a$CB_pct, b$CB_pct),
          "reversible component"),
      kpi("Axon density", sprintf("%.0f%% → %.0f%%", a$Axon_pct, b$Axon_pct),
          "irreversible floor"))
  })

  output$p_profile <- renderPlot({
    d <- both() %>%
      select(time, Arm, INCAT, IRODS, Grip, MRC) %>%
      pivot_longer(-c(time, Arm))
    lv <- c(INCAT = "Adjusted INCAT (0-10)", IRODS = "I-RODS centile",
            Grip = "Grip strength (kPa)", MRC = "MRC sum score (0-60)")
    d$name <- factor(lv[d$name], levels = lv)
    ggplot(d, aes(time, value, colour = Arm)) +
      geom_line(linewidth = 0.9) + facet_wrap(~name, scales = "free_y") +
      scale_colour_manual(values = PAL) +
      labs(x = "Time (days)", y = NULL, colour = NULL) + THEME
  })

  output$t_baseline <- renderTable({
    a <- sim()[1, ]
    data.frame(
      Quantity = c("Autoreactive clone (Tauto)", "Pathogenic antibody",
                   "Complement activation", "Endoneurial macrophages",
                   "Intact myelin (%)", "Nodal integrity (%)",
                   "Conduction block (%)", "Axon density (%)",
                   "Distal CMAP (mV)", "Motor conduction velocity (m/s)",
                   "Serum NfL (pg/mL)", "Total IgG (g/L)"),
      Value = sprintf("%.2f", c(a$Tauto, a$Ab_path, a$Comp, a$Mac, a$Myelin_pct,
                                a$Nodal_pct, a$CB_pct, a$Axon_pct, a$CMAP,
                                a$MCV, a$NfL, a$IgG_total)))
  }, striped = TRUE, width = "100%")

  output$p_pk <- renderPlot({
    d <- sim() %>%
      transmute(time,
                `Total serum IgG (g/L)` = IgG_total,
                `Prednisolone (mg/L)` = Cpred,
                `Rituximab (mg/L)` = Crtx,
                `Efgartigimod (mg/L)` = Cefg,
                `FcRn catabolism multiplier` = FcRn_sat * FcRn_blk,
                `IVIG immunomodulatory occupancy` = IVIG_occ) %>%
      pivot_longer(-time)
    ggplot(d, aes(time, value)) +
      geom_line(colour = "#1565C0", linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y", ncol = 2) +
      labs(x = "Time (days)", y = NULL) + THEME
  })

  output$t_pk <- renderTable({
    d <- sim()
    data.frame(
      Analyte = c("Total serum IgG", "Prednisolone", "Rituximab", "Efgartigimod"),
      Peak = sprintf("%.2f", c(max(d$IgG_total), max(d$Cpred), max(d$Crtx), max(d$Cefg))),
      Trough_after_day28 = sprintf("%.2f", c(
        min(d$IgG_total[d$time > 28]), min(d$Cpred[d$time > 28]),
        min(d$Crtx[d$time > 28]), min(d$Cefg[d$time > 28]))),
      Units = c("g/L", "mg/L", "mg/L", "mg/L"))
  }, striped = TRUE, width = "100%")

  output$p_immune <- renderPlot({
    d <- both() %>%
      select(time, Arm, Tauto, Treg, Bmem, PCs, PCl, Ab1, Ab4, Comp, Mac) %>%
      pivot_longer(-c(time, Arm))
    lv <- c(Tauto = "Autoreactive T-cell clone", Treg = "Regulatory T cells",
            Bmem = "CD20+ memory B cells", PCs = "Short-lived plasmablasts",
            PCl = "Long-lived plasma cells (CD20-)",
            Ab1 = "Anti-myelin IgG1/IgG3", Ab4 = "Anti-nodal IgG4",
            Comp = "Complement activation", Mac = "Endoneurial macrophages")
    d$name <- factor(lv[d$name], levels = lv)
    ggplot(d, aes(time, value, colour = Arm)) +
      geom_line(linewidth = 0.85) + facet_wrap(~name, scales = "free_y", ncol = 3) +
      scale_colour_manual(values = PAL) +
      labs(x = "Time (days)", y = "Normalised level", colour = NULL) + THEME
  })

  output$p_nerve <- renderPlot({
    d <- both() %>%
      transmute(time, Arm,
                `Intact myelin (%)` = Myelin_pct,
                `Nodal integrity (%)` = Nodal_pct,
                `Conduction block (%)` = CB_pct,
                `Schwann-cell repair capacity` = SCcap,
                `Axon density (%)` = Axon_pct,
                `Blood-nerve barrier permeability` = BNB,
                `Distal CMAP (mV)` = CMAP,
                `Motor conduction velocity (m/s)` = MCV) %>%
      pivot_longer(-c(time, Arm))
    ggplot(d, aes(time, value, colour = Arm)) +
      geom_line(linewidth = 0.85) + facet_wrap(~name, scales = "free_y", ncol = 3) +
      scale_colour_manual(values = PAL) +
      labs(x = "Time (days)", y = NULL, colour = NULL) + THEME
  })

  output$p_clin <- renderPlot({
    d <- both()
    ggplot(d, aes(time, INCAT, colour = Arm)) +
      geom_line(linewidth = 1) +
      geom_hline(yintercept = d$INCAT[1] - 1, linetype = "dashed", colour = "#627D98") +
      annotate("text", x = max(d$time) * 0.72, y = d$INCAT[1] - 1.18,
               label = "1-point improvement (trial responder threshold)",
               size = 3.3, colour = "#486581") +
      scale_colour_manual(values = PAL) +
      labs(x = "Time (days)", y = "Adjusted INCAT disability (0-10)", colour = NULL) +
      THEME
  })

  output$t_clin <- renderTable({
    g <- function(df, d) df[which.min(abs(df$time - d)), ]
    rows <- lapply(c("Untreated", "Selected regimen"), function(arm) {
      df <- both() %>% filter(Arm == arm)
      a <- g(df, 0); b <- g(df, min(168, input$end)); z <- df[nrow(df), ]
      data.frame(Arm = arm,
                 INCAT_baseline = sprintf("%.2f", a$INCAT),
                 INCAT_wk24 = sprintf("%.2f", b$INCAT),
                 INCAT_end = sprintf("%.2f", z$INCAT),
                 IRODS_end = sprintf("%.0f", z$IRODS),
                 Grip_end = sprintf("%.0f", z$Grip),
                 CMAP_end = sprintf("%.2f", z$CMAP),
                 NfL_end = sprintf("%.0f", z$NfL))
    })
    bind_rows(rows)
  }, striped = TRUE, width = "100%")

  output$p_cmp <- renderPlot({
    shiny::req(length(input$cmp) > 0)
    d <- bind_rows(lapply(input$cmp, function(r)
      simulate(r, pars(), input$bw, input$ivig_dose, input$ivig_int,
               input$scig_dose, input$pred_mg, input$efg_mg, input$rtx_mg,
               input$n_plex, input$end) %>% mutate(Regimen = r)))
    d2 <- d %>% select(time, Regimen, INCAT, CB_pct, Axon_pct, NfL) %>%
      pivot_longer(-c(time, Regimen))
    lv <- c(INCAT = "Adjusted INCAT", CB_pct = "Conduction block (%)",
            Axon_pct = "Axon density (%)", NfL = "Serum NfL (pg/mL)")
    d2$name <- factor(lv[d2$name], levels = lv)
    ggplot(d2, aes(time, value, colour = Regimen)) +
      geom_line(linewidth = 0.85) + facet_wrap(~name, scales = "free_y") +
      labs(x = "Time (days)", y = NULL, colour = NULL) + THEME +
      theme(legend.text = element_text(size = 9))
  })

  output$t_cmp <- renderTable({
    shiny::req(length(input$cmp) > 0)
    bind_rows(lapply(input$cmp, function(r) {
      d <- simulate(r, pars(), input$bw, input$ivig_dose, input$ivig_int,
                    input$scig_dose, input$pred_mg, input$efg_mg, input$rtx_mg,
                    input$n_plex, input$end)
      a <- d[1, ]; b <- d[which.min(abs(d$time - min(168, input$end))), ]; z <- d[nrow(d), ]
      data.frame(Regimen = r,
                 dINCAT_wk24 = sprintf("%+.2f", b$INCAT - a$INCAT),
                 dINCAT_end = sprintf("%+.2f", z$INCAT - a$INCAT),
                 Responder_wk24 = ifelse((a$INCAT - b$INCAT) >= 1, "yes", "no"),
                 Clone_end = sprintf("%.3f", z$Tauto),
                 Remission = ifelse(z$Tauto < 0.30, "yes", "no"),
                 Axon_end = sprintf("%.0f%%", z$Axon_pct),
                 NfL_end = sprintf("%.0f", z$NfL))
    }))
  }, striped = TRUE, width = "100%")

  output$p_biom <- renderPlot({
    d <- both() %>%
      transmute(time, Arm,
                `Serum NfL (pg/mL)` = NfL,
                `Total serum IgG (g/L)` = IgG_total,
                `Pathogenic antibody (normalised)` = Ab_path,
                `CD20+ B cells (% of baseline)` = Bcell_pct,
                `Complement activation` = Comp,
                `Neo-epitope load driving the clone` = Ag) %>%
      pivot_longer(-c(time, Arm))
    ggplot(d, aes(time, value, colour = Arm)) +
      geom_line(linewidth = 0.85) + facet_wrap(~name, scales = "free_y", ncol = 3) +
      scale_colour_manual(values = PAL) +
      labs(x = "Time (days)", y = NULL, colour = NULL) + THEME
  })

  output$t_trials <- renderTable({
    data.frame(
      Trial = c("ICE (Hughes 2008)", "ICE extension", "PATH (van Schaik 2018)",
                "ADHERE (Allen 2024)", "PREDICT (van Schaik 2010)",
                "Hahn 1996", "Querol 2015"),
      Design = c("IGIV-C vs placebo, 24 weeks",
                 "Randomised withdrawal at week 24",
                 "IgPro20 0.4 / 0.2 g/kg/wk vs placebo after IVIG run-in",
                 "Efgartigimod PH20 SC randomised withdrawal",
                 "Pulsed dexamethasone vs daily prednisolone",
                 "Plasma exchange, sham-controlled crossover",
                 "Rituximab in anti-NF155 / anti-CNTN1 nodopathy"),
      Reported = c("54% vs 21% responders", "13% vs 45% relapse",
                   "33% / 39% / 63% relapse", "27.9% vs 53.6% relapse",
                   "40% vs 24% remission", "~80% short-term response",
                   "~75% response vs ~30% in classic CIDP"))
  }, striped = TRUE, width = "100%")
}

shinyApp(ui, server)
