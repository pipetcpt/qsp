# =============================================================================
# Crohn's Disease QSP — interactive Shiny dashboard
#
#   shiny::runApp("cd_shiny_app.R")
#
# The app sources cd_mrgsolve_model.R, which sources cd_model_code.R, so the
# dashboard runs the SAME equations as the simulation driver and the
# validation battery.  (In v1 the app carried its own condensed copy of the
# model, which — like the driver's copy — did not compile.)
#
# Eight tabs:
#   1 Patient profile     2 Pharmacokinetics   3 Cytokines & T cells
#   4 Clinical endpoints  5 Scenario comparison 6 Biomarkers
#   7 Virtual population  8 Model & calibration
# =============================================================================

suppressPackageStartupMessages({
  library(shiny); library(bslib); library(mrgsolve)
  library(dplyr); library(tidyr); library(ggplot2); library(plotly); library(DT)
})

source("cd_mrgsolve_model.R")

PAL <- c("No treatment" = "#757575", "Prednisone taper" = "#FB8C00",
         "Infliximab" = "#E53935", "Adalimumab" = "#8E24AA",
         "Ustekinumab" = "#1E88E5", "Vedolizumab" = "#00897B",
         "Upadacitinib" = "#F4511E", "Azathioprine" = "#43A047",
         "Infliximab + AZA" = "#3949AB")
ARMS <- names(PAL)

gg <- function(p) ggplotly(p) |> layout(legend = list(orientation = "h", y = -0.2))

line_plot <- function(d, y, ylab, title, hline = NA, colour = "#E53935"){
  p <- ggplot(d, aes(week, .data[[y]])) +
    geom_line(linewidth = 0.9, colour = colour) +
    labs(x = "Week", y = ylab, title = title) +
    theme_bw(base_size = 11)
  if (!is.na(hline))
    p <- p + geom_hline(yintercept = hline, linetype = "dashed", colour = "grey40")
  p
}

multi_plot <- function(d, y, ylab, title, hline = NA){
  p <- ggplot(d, aes(week, .data[[y]], colour = Scenario)) +
    geom_line(linewidth = 0.8) +
    scale_colour_manual(values = PAL) +
    labs(x = "Week", y = ylab, title = title) +
    theme_bw(base_size = 11) + theme(legend.title = element_blank())
  if (!is.na(hline))
    p <- p + geom_hline(yintercept = hline, linetype = "dashed", colour = "grey40")
  p
}

# ===========================================================================
ui <- page_navbar(
  title = "Crohn's Disease QSP model",
  theme = bs_theme(version = 5, bootswatch = "flatly"),
  sidebar = sidebar(
    width = 320,
    h5("Patient"),
    sliderInput("agl", "Disease activity (antigenic drive)",
                min = 2.6, max = 10, value = 5.0, step = 0.1),
    helpText("One parameter sets the disease. Every baseline below is the ",
             "steady state the network settles into at this drive."),
    sliderInput("pbo", "Placebo / natural-history effect", 0, 0.9, 0.26, 0.02),
    hr(),
    h5("Patient factors"),
    sliderInput("imm", "Immunogenicity risk (anti-drug antibodies)",
                0, 4, 1, 0.25),
    selectInput("tpmt", "TPMT genotype",
                c("Normal metaboliser" = 1.0,
                  "Intermediate metaboliser" = 1.6,
                  "Poor metaboliser" = 4.0)),
    sliderInput("wt", "Body weight (kg)", 40, 120, 70, 5),
    hr(),
    h5("Horizon"),
    sliderInput("weeks", "Weeks simulated", 12, 104, 52, 4),
    selectInput("arm", "Single-arm tabs show",
                ARMS, selected = "Infliximab")
  ),

  nav_panel("1 · Patient profile", icon = icon("user"),
    layout_columns(
      col_widths = c(5, 7),
      card(card_header("Untreated steady state"),
           tableOutput("profile_tbl"),
           uiOutput("profile_class")),
      card(card_header("How severity maps to every readout"),
           plotlyOutput("severity_plot", height = 420))
    ),
    card(card_header("Where this patient sits in the virtual population"),
         plotlyOutput("pop_hist", height = 280))
  ),

  nav_panel("2 · Pharmacokinetics", icon = icon("pills"),
    layout_columns(
      col_widths = c(6, 6),
      card(card_header("Plasma concentration"), plotlyOutput("pk_plot", height = 360)),
      card(card_header("Target engagement"), plotlyOutput("engage_plot", height = 360))
    ),
    layout_columns(
      col_widths = c(6, 6),
      card(card_header("Anti-drug antibody (infliximab)"),
           plotlyOutput("ati_plot", height = 300)),
      card(card_header("Exposure summary"), DTOutput("pk_tbl"))
    )
  ),

  nav_panel("3 · Cytokines & T cells", icon = icon("dna"),
    layout_columns(
      col_widths = c(6, 6),
      card(card_header("Free mucosal TNF-alpha"), plotlyOutput("tnf_plot", height = 300)),
      card(card_header("Free IL-12/23 p40"), plotlyOutput("p40_plot", height = 300))
    ),
    layout_columns(
      col_widths = c(6, 6),
      card(card_header("IL-17A and IL-6"), plotlyOutput("il_plot", height = 300)),
      card(card_header("Lamina propria T cells"), plotlyOutput("tcell_plot", height = 300))
    ),
    card(card_header("Epithelial barrier integrity"),
         plotlyOutput("barrier_plot", height = 280))
  ),

  nav_panel("4 · Clinical endpoints", icon = icon("notes-medical"),
    layout_columns(
      col_widths = c(6, 6),
      card(card_header("CDAI"), plotlyOutput("cdai_plot", height = 320)),
      card(card_header("SES-CD (endoscopic)"), plotlyOutput("ses_plot", height = 320))
    ),
    layout_columns(
      col_widths = c(6, 6),
      card(card_header("Harvey-Bradshaw Index"), plotlyOutput("hbi_plot", height = 300)),
      card(card_header("Mucosal inflammation score"), plotlyOutput("mi_plot", height = 300))
    )
  ),

  nav_panel("5 · Scenario comparison", icon = icon("chart-line"),
    card(card_header("Arms shown"),
         checkboxGroupInput("arms", NULL, choices = ARMS,
                            selected = ARMS, inline = TRUE)),
    layout_columns(
      col_widths = c(6, 6),
      card(card_header("CDAI"), plotlyOutput("scen_cdai", height = 330)),
      card(card_header("SES-CD"), plotlyOutput("scen_ses", height = 330))
    ),
    layout_columns(
      col_widths = c(6, 6),
      card(card_header("CRP"), plotlyOutput("scen_crp", height = 300)),
      card(card_header("Faecal calprotectin"), plotlyOutput("scen_fc", height = 300))
    ),
    card(card_header("End-of-horizon summary"), DTOutput("scen_tbl"))
  ),

  nav_panel("6 · Biomarkers", icon = icon("vial"),
    layout_columns(
      col_widths = c(6, 6),
      card(card_header("CRP"), plotlyOutput("crp_plot", height = 300)),
      card(card_header("Faecal calprotectin"), plotlyOutput("fc_plot", height = 300))
    ),
    layout_columns(
      col_widths = c(6, 6),
      card(card_header("Haemoglobin"), plotlyOutput("hgb_plot", height = 300)),
      card(card_header("Bone mineral density"), plotlyOutput("bmd_plot", height = 300))
    ),
    card(card_header("Biomarker vs endoscopy, across the severity range"),
         plotlyOutput("corr_plot", height = 320))
  ),

  nav_panel("7 · Virtual population", icon = icon("users"),
    card(card_header("Setup"),
         layout_columns(
           col_widths = c(4, 4, 4),
           sliderInput("n", "Subjects", 100, 800, 300, 50),
           selectInput("pop_arm", "Arm", ARMS, selected = "Infliximab"),
           numericInput("pop_seed", "Seed", 20261216))),
    layout_columns(
      col_widths = c(7, 5),
      card(card_header("Remission rate over time"),
           plotlyOutput("pop_rate", height = 340)),
      card(card_header("Endpoint rates"), tableOutput("pop_tbl"))
    ),
    card(card_header("CDAI trajectories, median and 10-90th percentile"),
         plotlyOutput("pop_band", height = 320))
  ),

  nav_panel("8 · Model & calibration", icon = icon("book"),
    card(card_header("What this model is"),
      HTML("<p>A 30-state ODE model of Crohn's disease: 15 drug PK compartments
            (infliximab with anti-drug antibody, adalimumab, ustekinumab,
            vedolizumab, azathioprine/6-TGN, prednisone and upadacitinib) and
            15 disease states running from the luminal antigenic drive through
            the epithelial barrier, innate activation, the IL-12/23-Th1/Th17
            axis and mucosal neutrophils to CDAI, SES-CD, CRP, calprotectin,
            haemoglobin and bone density.</p>
            <p><b>The disease is one parameter.</b> <code>AGL</code> is the only
            thing separating a healthy mucosa from severe Crohn's; every
            baseline shown anywhere in this app is the solved steady state at
            that drive, not a number typed into the initial conditions.</p>
            <p><b>Apparent constants.</b> The four <code>Kd_*</code> values are
            population-level constants fitted to trial remission rates, not
            binding affinities. They absorb mucosal drug penetration, the local
            target pool, and the fraction of disease a mechanism cannot reach.
            Their between-subject spread is what produces primary
            non-responders in tab 7.</p>")),
    card(card_header("Calibration targets"), tableOutput("cal_tbl")),
    card(card_header("Limitations"),
      HTML("<ul>
        <li>Placebo remission in the source trials ranges from 6.8 % (GEMINI 2,
            week 6) to 29.1 % (U-EXCEL, week 12). One virtual placebo arm
            cannot reproduce all of them, so each drug was fitted to its
            trial's <i>effect over placebo</i>, not the absolute rate.</li>
        <li>Fistulising and stricturing disease, surgery and the extraintestinal
            manifestations drawn on the mechanistic map are not modelled.</li>
        <li>The maintenance trials re-randomised induction responders; the
            population here is unenriched, so its maintenance rates are lower
            than the published ones by construction.</li>
        <li>Educational and research use only. Not for clinical decisions.</li>
      </ul>"))
  )
)

# ===========================================================================
server <- function(input, output, session){

  patient <- reactive({
    cd_patient(input$agl, IMM = input$imm, TPMT = as.numeric(input$tpmt))
  })

  bl <- reactive(cd_baseline(input$agl))

  regs <- reactive(cd_regimens(input$weeks))

  # weight-scaled infliximab / ustekinumab induction
  scaled <- reactive({
    r <- regs(); w <- input$wt
    r[["Infliximab"]] <- ev(amt = 5 * w, cmt = "IFX_C",
                            time = c(0, 14, 42, seq(98, input$weeks * 7, by = 56)))
    r[["Infliximab + AZA"]] <- c(r[["Infliximab"]],
      ev(amt = 2.5 * w, cmt = "AZA_D", ii = 1, addl = input$weeks * 7, time = 0))
    r[["Ustekinumab"]] <- c(ev(amt = round(6 * w / 10) * 10, cmt = "UST_C", time = 0),
      ev(amt = 90, cmt = "UST_D", time = seq(56, input$weeks * 7, by = 56)))
    r[["Azathioprine"]] <- ev(amt = 2.5 * w, cmt = "AZA_D", ii = 1,
                              addl = input$weeks * 7, time = 0)
    r
  })

  one <- reactive({
    d <- as.data.frame(mrgsim(patient() |> init(PBO = input$pbo),
                              events = scaled()[[input$arm]],
                              end = input$weeks * 7, delta = 1, obsonly = TRUE))
    d$week <- d$time / 7
    d
  })

  all_arms <- reactive({
    p <- patient() |> init(PBO = input$pbo)
    r <- scaled()
    bind_rows(lapply(ARMS, function(n){
      d <- as.data.frame(mrgsim(p, events = r[[n]], end = input$weeks * 7,
                                delta = 7, obsonly = TRUE))
      d$Scenario <- n; d$week <- d$time / 7; d
    }))
  })

  sel_arms <- reactive({
    a <- all_arms()
    a[a$Scenario %in% (input$arms %||% ARMS), ]
  })
  `%||%` <- function(a, b) if (is.null(a) || !length(a)) b else a

  # ---- tab 1 --------------------------------------------------------------
  output$profile_tbl <- renderTable({
    b <- bl()
    data.frame(
      Readout = c("CDAI", "SES-CD", "Harvey-Bradshaw Index",
                  "Mucosal inflammation (0-100)", "CRP (mg/L)",
                  "Faecal calprotectin (mcg/g)", "Haemoglobin (g/dL)",
                  "Bone mineral density", "Free TNF-alpha (pg/mL)",
                  "Barrier integrity"),
      Value = c(sprintf("%.0f", b$cdai), sprintf("%.1f", b$ses),
                sprintf("%.1f", b$hbi), sprintf("%.1f", b$MI),
                sprintf("%.1f", b$CRP), sprintf("%.0f", b$FC),
                sprintf("%.2f", b$Hgb), sprintf("%.3f", b$BMD),
                sprintf("%.1f", b$tnfFree), sprintf("%.3f", b$Barrier)))
  }, striped = TRUE, width = "100%")

  output$profile_class <- renderUI({
    c0 <- bl()$cdai
    lab <- if (c0 < 150) "Remission" else if (c0 < 220) "Mild"
           else if (c0 <= 450) "Moderate to severe" else "Severe / fulminant"
    col <- if (c0 < 150) "#2E7D32" else if (c0 < 220) "#F9A825"
           else if (c0 <= 450) "#E65100" else "#B71C1C"
    HTML(sprintf("<h4 style='color:%s;margin-top:12px'>%s</h4>
         <p style='color:#555'>Trial enrolment for the pivotal Crohn's studies
         was CDAI 220-450.</p>", col, lab))
  })

  output$severity_plot <- renderPlotly({
    ag <- seq(2.6, 10, by = 0.4)
    b  <- do.call(rbind, lapply(ag, function(a) cd_baseline(a)))
    d  <- data.frame(AGL = ag,
                     CDAI = b$cdai, `SES-CD x 15` = b$ses * 15,
                     `CRP x 8` = b$CRP * 8, `Calprotectin / 4` = b$FC / 4,
                     check.names = FALSE) |>
      pivot_longer(-AGL, names_to = "Readout", values_to = "v")
    gg(ggplot(d, aes(AGL, v, colour = Readout)) + geom_line(linewidth = 0.9) +
         geom_vline(xintercept = input$agl, linetype = "dashed") +
         labs(x = "Antigenic drive (AGL)", y = "Scaled readout",
              title = "Severity is one parameter") +
         theme_bw(base_size = 11) + theme(legend.title = element_blank()))
  })

  output$pop_hist <- renderPlotly({
    p <- cd_population(300, seed = 20261216)
    gg(ggplot(p, aes(CDAI_base)) +
         geom_histogram(bins = 30, fill = "#1E88E5", colour = "white") +
         geom_vline(xintercept = bl()$cdai, colour = "#E53935", linewidth = 1) +
         labs(x = "Baseline CDAI", y = "Subjects",
              title = "Virtual population baseline (red = this patient)") +
         theme_bw(base_size = 11))
  })

  # ---- tab 2 --------------------------------------------------------------
  CONC <- c("Infliximab" = "cIFX", "Infliximab + AZA" = "cIFX",
            "Adalimumab" = "cADA", "Ustekinumab" = "cUST",
            "Vedolizumab" = "cVDZ", "Upadacitinib" = "cUPA",
            "Prednisone taper" = "cPRED", "Azathioprine" = "TGN",
            "No treatment" = "cIFX")
  UNIT <- c(cIFX = "mcg/mL", cADA = "mcg/mL", cUST = "mcg/mL", cVDZ = "mcg/mL",
            cUPA = "mg/L", cPRED = "mg/L", TGN = "pmol/8e8 RBC")

  output$pk_plot <- renderPlotly({
    v <- CONC[[input$arm]]
    gg(line_plot(one(), v, UNIT[[v]], paste(input$arm, "exposure"),
                 colour = unname(PAL[input$arm])))
  })

  output$engage_plot <- renderPlotly({
    d <- one()
    d$free_tnf <- 100 * d$tnfFree / d$tnfFree[1]
    d$free_p40 <- 100 * d$p40Free / d$p40Free[1]
    d$a4b7     <- 100 * d$roVDZ
    e <- d |> select(week, `Free TNF (% of baseline)` = free_tnf,
                     `Free p40 (% of baseline)` = free_p40,
                     `a4b7 occupancy (%)` = a4b7) |>
      pivot_longer(-week, names_to = "Measure", values_to = "v")
    gg(ggplot(e, aes(week, v, colour = Measure)) + geom_line(linewidth = 0.9) +
         labs(x = "Week", y = "%", title = "Target engagement") +
         theme_bw(base_size = 11) + theme(legend.title = element_blank()))
  })

  output$ati_plot <- renderPlotly({
    gg(line_plot(one(), "ATI", "Anti-infliximab antibody (AU)",
                 "Immunogenicity", colour = "#6D4C41"))
  })

  output$pk_tbl <- renderDT({
    d <- one(); v <- CONC[[input$arm]]
    x <- d[[v]]
    datatable(data.frame(
      Metric = c("Peak", "Week-12 level", "Final level", "Mean over horizon"),
      Value  = sprintf("%.3f %s", c(max(x), x[which.min(abs(d$week - 12))],
                                    x[length(x)], mean(x)), UNIT[[v]])),
      options = list(dom = "t"), rownames = FALSE)
  })

  # ---- tab 3 --------------------------------------------------------------
  output$tnf_plot <- renderPlotly(gg(line_plot(one(), "tnfFree", "pg/mL",
      "Free mucosal TNF-alpha", colour = "#E53935")))
  output$p40_plot <- renderPlotly(gg(line_plot(one(), "p40Free", "pg/mL",
      "Free IL-12/23 p40", colour = "#1E88E5")))
  output$il_plot <- renderPlotly({
    d <- one() |> select(week, `IL-17A` = IL17, `IL-6 x 5` = IL6) |>
      mutate(`IL-6 x 5` = `IL-6 x 5` * 5) |>
      pivot_longer(-week, names_to = "Cytokine", values_to = "v")
    gg(ggplot(d, aes(week, v, colour = Cytokine)) + geom_line(linewidth = 0.9) +
         labs(x = "Week", y = "pg/mL", title = "IL-17A and IL-6") +
         theme_bw(base_size = 11) + theme(legend.title = element_blank()))
  })
  output$tcell_plot <- renderPlotly({
    d <- one() |> select(week, Th1, Th17, Treg) |>
      pivot_longer(-week, names_to = "Subset", values_to = "v")
    gg(ggplot(d, aes(week, v, colour = Subset)) + geom_line(linewidth = 0.9) +
         geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +
         labs(x = "Week", y = "Normalised to healthy mucosa",
              title = "Lamina propria T cells") +
         theme_bw(base_size = 11) + theme(legend.title = element_blank()))
  })
  output$barrier_plot <- renderPlotly(gg(line_plot(one(), "Barrier",
      "Integrity (0-1)", "Epithelial barrier", colour = "#00897B")))

  # ---- tab 4 --------------------------------------------------------------
  output$cdai_plot <- renderPlotly(gg(line_plot(one(), "cdai", "CDAI",
      "Crohn's Disease Activity Index", hline = 150,
      colour = unname(PAL[input$arm]))))
  output$ses_plot <- renderPlotly(gg(line_plot(one(), "ses", "SES-CD",
      "Endoscopic severity", hline = 2, colour = unname(PAL[input$arm]))))
  output$hbi_plot <- renderPlotly(gg(line_plot(one(), "hbi", "HBI",
      "Harvey-Bradshaw Index", hline = 5, colour = unname(PAL[input$arm]))))
  output$mi_plot <- renderPlotly(gg(line_plot(one(), "MI", "0-100",
      "Mucosal inflammation", colour = unname(PAL[input$arm]))))

  # ---- tab 5 --------------------------------------------------------------
  output$scen_cdai <- renderPlotly(gg(multi_plot(sel_arms(), "cdai", "CDAI", "CDAI", 150)))
  output$scen_ses  <- renderPlotly(gg(multi_plot(sel_arms(), "ses", "SES-CD", "SES-CD", 2)))
  output$scen_crp  <- renderPlotly(gg(multi_plot(sel_arms(), "CRP", "mg/L", "CRP", 5)))
  output$scen_fc   <- renderPlotly(gg(multi_plot(sel_arms(), "FC", "mcg/g",
                                                 "Faecal calprotectin", 250)))
  output$scen_tbl <- renderDT({
    a <- sel_arms()
    e <- a |> group_by(Scenario) |> slice_max(time, n = 1) |> ungroup() |>
      transmute(Arm = Scenario, CDAI = round(cdai), `SES-CD` = round(ses, 1),
                `CRP (mg/L)` = round(CRP, 1), `Calprotectin` = round(FC),
                `Hgb (g/dL)` = round(Hgb, 2), BMD = round(BMD, 3),
                Remission = ifelse(remis > 0.5, "yes", "no"),
                `Mucosal healing` = ifelse(muchea > 0.5, "yes", "no")) |>
      arrange(CDAI)
    datatable(e, options = list(dom = "t", pageLength = 12), rownames = FALSE)
  })

  # ---- tab 6 --------------------------------------------------------------
  output$crp_plot <- renderPlotly(gg(line_plot(one(), "CRP", "mg/L", "CRP",
      hline = 5, colour = "#E53935")))
  output$fc_plot  <- renderPlotly(gg(line_plot(one(), "FC", "mcg/g",
      "Faecal calprotectin", hline = 250, colour = "#F4511E")))
  output$hgb_plot <- renderPlotly(gg(line_plot(one(), "Hgb", "g/dL",
      "Haemoglobin", hline = 12, colour = "#8E24AA")))
  output$bmd_plot <- renderPlotly(gg(line_plot(one(), "BMD", "Fraction of peak",
      "Bone mineral density", hline = 0.90, colour = "#3949AB")))

  output$corr_plot <- renderPlotly({
    ag <- seq(2.6, 10, by = 0.3)
    b  <- do.call(rbind, lapply(ag, function(a) cd_baseline(a)))
    d  <- data.frame(SES = b$ses, CRP = b$CRP, FC = b$FC)
    gg(ggplot(d, aes(SES, FC, colour = CRP)) + geom_point(size = 2.5) +
         geom_line(linewidth = 0.4, colour = "grey60") +
         scale_colour_viridis_c(option = "plasma") +
         labs(x = "SES-CD", y = "Faecal calprotectin (mcg/g)",
              title = "Calprotectin tracks endoscopy across the severity range",
              colour = "CRP") +
         theme_bw(base_size = 11))
  })

  # ---- tab 7 --------------------------------------------------------------
  pop_sim <- reactive({
    p <- cd_population(input$n, seed = input$pop_seed)
    d <- cd_run_pop(scaled()[[input$pop_arm]], p, input$weeks)
    d$week <- d$time / 7
    d
  })

  output$pop_rate <- renderPlotly({
    d <- pop_sim() |> group_by(week) |>
      summarise(Remission = 100 * mean(remis),
                `CDAI-100 response` = 100 * mean(resp100),
                `Mucosal healing` = 100 * mean(muchea), .groups = "drop") |>
      pivot_longer(-week, names_to = "Endpoint", values_to = "pct")
    gg(ggplot(d, aes(week, pct, colour = Endpoint)) + geom_line(linewidth = 1) +
         labs(x = "Week", y = "% of subjects",
              title = paste(input$pop_arm, "- population endpoints")) +
         theme_bw(base_size = 11) + theme(legend.title = element_blank()))
  })

  output$pop_tbl <- renderTable({
    d <- pop_sim()
    wk <- c(4, 8, 12, 26, 52)
    wk <- wk[wk <= input$weeks]
    data.frame(
      Week = wk,
      Remission = sprintf("%.1f%%", sapply(wk, function(w) 100 * cd_rate(d, w))),
      Response  = sprintf("%.1f%%", sapply(wk, function(w) 100 * cd_rate(d, w, "resp100"))),
      `Mucosal healing` = sprintf("%.1f%%", sapply(wk, function(w) 100 * cd_rate(d, w, "muchea"))),
      check.names = FALSE)
  }, striped = TRUE, width = "100%")

  output$pop_band <- renderPlotly({
    d <- pop_sim() |> group_by(week) |>
      summarise(lo = quantile(cdai, 0.1), mid = median(cdai),
                hi = quantile(cdai, 0.9), .groups = "drop")
    gg(ggplot(d, aes(week)) +
         geom_ribbon(aes(ymin = lo, ymax = hi), fill = "#1E88E5", alpha = 0.25) +
         geom_line(aes(y = mid), colour = "#1565C0", linewidth = 1) +
         geom_hline(yintercept = 150, linetype = "dashed", colour = "grey40") +
         labs(x = "Week", y = "CDAI",
              title = "Median and 10-90th percentile") +
         theme_bw(base_size = 11))
  })

  # ---- tab 8 --------------------------------------------------------------
  output$cal_tbl <- renderTable({
    data.frame(
      Parameter = c("Kd_IFX", "Kd_ADA", "Kd_UST", "Kd_VDZ", "Emax_UPA",
                    "aTGN_apop", "placebo magnitude"),
      `Fitted to` = c("Targan 1997 NEJM, week-4 remission 33 %",
                      "CLASSIC-I, week-4 remission 36 %",
                      "UNITI-2, week-8 remission 40.2 %",
                      "GEMINI 2, week-6 remission 14.5 %",
                      "U-EXCEL, week-12 remission 49.5 %",
                      "SONIC azathioprine arm, week-26 remission 30.0 %",
                      "UNITI-2 placebo, week-8 remission 19.6 %"),
      check.names = FALSE)
  }, striped = TRUE, width = "100%")
}

shinyApp(ui, server)
