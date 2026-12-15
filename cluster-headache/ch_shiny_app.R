# =============================================================================
# Cluster Headache QSP v2 — Shiny dashboard
#   Run:  Rscript -e 'shiny::runApp("ch_shiny_app.R")'   (from this directory)
# Tabs: 1 Patient profile · 2 PK · 3 Pathway PD · 4 Clinical endpoints ·
#       5 Acute attack · 6 Scenario comparison · 7 Biomarkers · 8 Safety · 9 References
# Requires: shiny, mrgsolve, dplyr, ggplot2 (plus markdown for the reference tab)
# =============================================================================
suppressPackageStartupMessages({
  library(shiny); library(mrgsolve); library(dplyr); library(ggplot2)
})
if (!exists("ch_mod")) source("ch_mrgsolve_model.R")

theme_set(theme_minimal(base_size = 13))
sc_all <- scenario_list()
sc_labels <- setNames(names(sc_all), vapply(sc_all, `[[`, "", "lab"))
days_axis <- scale_x_continuous("Day", breaks = seq(0, 84, 14))

ui <- navbarPage(
  "Cluster headache QSP v2", id = "nav",

  tabPanel("1. Patient",
    sidebarLayout(
      sidebarPanel(width = 4,
        radioButtons("chronic", "Subtype", c("Episodic (in bout)" = 0, "Chronic" = 1), inline = TRUE),
        numericInput("wt", "Weight (kg)", 78, 40, 150),
        numericInput("crcl", "Creatinine clearance (mL/min)", 100, 15, 180),
        sliderInput("t_rem", "Episodic: days until bout ends (midpoint)", 7, 70, 24, 1),
        sliderInput("lam", "In-bout attack rate (attacks/day)", 0.5, 8, 2.55, 0.05),
        sliderInput("plac", "Placebo / regression-to-mean fraction (trial context)", 0, 0.5, 0, 0.05),
        helpText("Placebo 0 = natural history; 0.25 reproduces the placebo arms of the galcanezumab trials.")
      ),
      mainPanel(
        h4("Patient summary"), verbatimTextOutput("pt_summary"),
        plotOutput("gate_plot", height = 300)
      )
    )
  ),

  tabPanel("2. PK",
    sidebarLayout(
      sidebarPanel(width = 3,
        numericInput("d_vera", "Verapamil (mg tid)", 120, 0, 320, 40),
        numericInput("d_li", "Lithium carbonate (mg tid)", 300, 0, 600, 100),
        numericInput("d_topi", "Topiramate (mg bid)", 50, 0, 200, 25),
        numericInput("d_gal", "Galcanezumab (mg q30d)", 300, 0, 300, 50),
        numericInput("d_pred", "Prednisone start (mg/d, 5 d then taper)", 100, 0, 100, 10),
        helpText("Doses apply to the scenario tabs as well.")
      ),
      mainPanel(plotOutput("pk_prev", height = 330), plotOutput("pk_mab", height = 280), plotOutput("pk_pred", height = 260))
    )
  ),

  tabPanel("3. Pathway PD",
    plotOutput("pd_gen", height = 300), plotOutput("pd_neuro", height = 300), plotOutput("pd_eff", height = 300)),

  tabPanel("4. Clinical endpoints",
    fluidRow(column(6, plotOutput("ep_weekly", height = 340)), column(6, plotOutput("ep_cum", height = 340))),
    h4("Endpoint table (12 weeks)"), tableOutput("ep_table")),

  tabPanel("5. Acute attack",
    sidebarLayout(
      sidebarPanel(width = 3,
        checkboxGroupInput("acute_sel", "Treatment at attack onset",
          c("Placebo / air" = "placebo", "O2 100% 12 L/min x15 min" = "O2", "Sumatriptan 6 mg SC" = "suma6",
            "Zolmitriptan 5 mg IN" = "zol5", "Zolmitriptan 10 mg IN" = "zol10", "Sumatriptan + O2" = "suma6+O2"),
          selected = c("placebo", "O2", "suma6", "zol5"))),
      mainPanel(plotOutput("acute_plot", height = 380), tableOutput("acute_table"),
        helpText("Relief = pain reduced to none or mild. Trial anchors: O2 78% vs air 20% at 15 min (Cohen 2009); sumatriptan 74% vs 26% at 15 min (1991 study group); zolmitriptan 5/10 mg 40-50%/62-63% at 30 min.")))),

  tabPanel("6. Scenario comparison",
    checkboxGroupInput("sc_sel", "Scenarios", sc_labels, selected = c("S0", "S1", "S2", "S3", "S4"), inline = FALSE),
    plotOutput("sc_weekly", height = 380), tableOutput("sc_table")),

  tabPanel("7. Biomarkers",
    plotOutput("bm_cgrp", height = 320), plotOutput("bm_pacap", height = 300)),

  tabPanel("8. Safety",
    plotOutput("sf_vera", height = 300), plotOutput("sf_li", height = 300), plotOutput("sf_pred", height = 260)),

  tabPanel("9. References", uiOutput("refs"))
)

server <- function(input, output, session) {

  pars <- reactive(list(CHRONIC = as.numeric(input$chronic), WT = input$wt, CrCL = input$crcl,
                        T_REM = input$t_rem, LAM = input$lam, LAM_CCH = input$lam, PLAC = input$plac))

  scen <- reactive({
    sl <- scenario_list()
    sl$S1$ev <- vera_tid(list(c(0, input$d_vera)))
    sl$S2$ev <- c(pred_taper(levels = round(input$d_pred * c(0.8, 0.6, 0.4, 0.2)), first = input$d_pred),
                  vera_tid(list(c(0, input$d_vera / 3), c(7, 2 * input$d_vera / 3), c(14, input$d_vera))))
    sl$S3$ev <- gal_monthly(mg = input$d_gal)
    sl$S4$ev <- c(gon_inj(), vera_tid(list(c(0, input$d_vera))))
    sl$S5$ev <- ev(amt = input$d_li, cmt = "LI_G", ii = 8, addl = 251)
    sl$S6$ev <- gal_monthly(mg = input$d_gal)
    sl$S7$ev <- ev(amt = input$d_topi, cmt = "TOPI_G", ii = 12, addl = 167)
    # drop zero-amount events so a zero dose means "no drug"
    lapply(sl, function(s) { if (!is.null(s$ev) && all(as.data.frame(s$ev)$amt == 0)) s$ev <- NULL; s })
  })

  sims <- reactive({
    p <- pars(); sl <- scen()
    bind_rows(lapply(names(sl), function(k) {
      s <- sl[[k]]
      # scenarios S5/S6/S8 are defined for chronic CH; the others follow the patient tab
      s$p <- if (k %in% c("S5", "S6", "S8")) list(CHRONIC = 1) else list()
      pp <- modifyList(p, s$p)
      out <- run_scenario(s, weeks = 12, delta = 2, extra = pp)
      out$scenario <- k; out$label <- s$lab; out$day <- out$time / 24; out
    }))
  })
  weekly <- reactive({
    s <- sims()
    bind_rows(lapply(split(s, s$scenario), function(d) data.frame(scenario = d$scenario[1], label = d$label[1],
                                                                  week = 1:12, attacks = weekly_attacks(d, 12))))
  })

  output$pt_summary <- renderPrint({
    p <- pars()
    cat("Subtype:", ifelse(p$CHRONIC == 1, "chronic CH (no remission)", "episodic CH, in bout"), "\n")
    cat("Weight", p$WT, "kg | CrCL", p$CrCL, "mL/min\n")
    cat("In-bout attack rate", p$LAM, "/day =", round(7 * p$LAM, 1), "/week at full generator activity\n")
    if (p$CHRONIC == 0) cat("Bout expected to end around day", p$T_REM, "\n")
    cat("Placebo fraction", p$PLAC, "\n")
  })
  output$gate_plot <- renderPlot({
    d <- sims() %>% filter(scenario %in% c("S0", "S8"))
    ggplot(d, aes(day, Gate, colour = label)) + geom_line(linewidth = 1) + days_axis +
      labs(y = "Bout gate G(t)", colour = NULL, title = "Hypothalamic bout gate: episodic remits, chronic does not") +
      theme(legend.position = "bottom")
  })

  output$pk_prev <- renderPlot({
    d <- sims() %>% filter(scenario %in% c("S1", "S5")) %>% filter(day <= 21)
    bind_rows(d %>% filter(scenario == "S1") %>% transmute(day, value = ConcVera, what = "Verapamil (ng/mL)"),
              d %>% filter(scenario == "S5") %>% transmute(day, value = ConcLi, what = "Lithium (mmol/L)")) %>%
      ggplot(aes(day, value)) + geom_line(colour = "#2c7fb8") + facet_wrap(~what, scales = "free_y") +
      labs(x = "Day", y = NULL, title = "Oral preventives (first 3 weeks)")
  })
  output$pk_mab <- renderPlot({
    d <- sims() %>% filter(scenario == "S3")
    ggplot(d, aes(day, ConcGal)) + geom_line(colour = "#1b9e77", linewidth = 1) + days_axis +
      labs(y = "Galcanezumab (ug/mL)", title = "Galcanezumab 300 mg SC every 30 days")
  })
  output$pk_pred <- renderPlot({
    d <- sims() %>% filter(scenario == "S2", day <= 21)
    ggplot(d, aes(day, ConcPred)) + geom_line(colour = "#d95f02") + labs(x = "Day", y = "Prednisolone (ng/mL)", title = "Prednisone 5 d + taper")
  })

  output$pd_gen <- renderPlot({
    d <- sims() %>% filter(scenario %in% c("S0", "S1", "S2", "S3"))
    ggplot(d, aes(day, GEN, colour = label)) + geom_line(linewidth = 1) + days_axis +
      labs(y = "Generator activity", colour = NULL, title = "Hypothalamic generator (galcanezumab acts downstream, so S3 = S0 here)") +
      theme(legend.position = "bottom")
  })
  output$pd_neuro <- renderPlot({
    d <- sims() %>% filter(scenario %in% c("S0", "S3"))
    bind_rows(d %>% transmute(day, label, value = FreeCGRP, what = "Free CGRP"),
              d %>% transmute(day, label, value = PACAP, what = "PACAP release")) %>%
      ggplot(aes(day, value, colour = label)) + geom_line(linewidth = 1) + facet_wrap(~what) + days_axis +
      labs(y = "Relative to in-bout", colour = NULL) + theme(legend.position = "bottom")
  })
  output$pd_eff <- renderPlot({
    d <- sims() %>% filter(scenario %in% c("S1", "S2", "S4", "S5", "S7"))
    bind_rows(d %>% transmute(day, label, value = IHyp, what = "Generator suppression I_hyp"),
              d %>% transmute(day, label, value = EGon, what = "Suboccipital steroid effect")) %>%
      ggplot(aes(day, value, colour = label)) + geom_line() + facet_wrap(~what) + days_axis +
      labs(y = "Fractional effect", colour = NULL) + theme(legend.position = "bottom")
  })

  output$ep_weekly <- renderPlot({
    ggplot(weekly(), aes(week, attacks, colour = label)) + geom_line() + geom_point() +
      labs(x = "Week", y = "Attacks per week", colour = NULL, title = "Weekly attack frequency (primary endpoint)") +
      theme(legend.position = "bottom", legend.text = element_text(size = 9)) + guides(colour = guide_legend(ncol = 2))
  })
  output$ep_cum <- renderPlot({
    ggplot(sims(), aes(day, CUM_ATK, colour = label)) + geom_line() + days_axis +
      labs(y = "Cumulative attacks", colour = NULL) + theme(legend.position = "none")
  })
  output$ep_table <- renderTable({
    w <- weekly(); s <- sims()
    base <- s %>% group_by(scenario) %>% summarise(baseline = 7 * first(AttacksDay), .groups = "drop")
    w %>% group_by(scenario, label) %>%
      summarise(`Wk 1` = attacks[week == 1], `Mean wk 1-3` = mean(attacks[week <= 3]), `Wk 4` = attacks[week == 4],
                `Wk 12` = attacks[week == 12], `Total 12 wk` = sum(attacks), .groups = "drop") %>%
      left_join(base, by = "scenario") %>%
      mutate(`Change wk 1-3` = `Mean wk 1-3` - baseline) %>% select(-scenario, -baseline) %>%
      rename(Scenario = label)
  }, digits = 1)

  acute <- reactive({
    shiny::req(length(input$acute_sel) > 0)
    bind_rows(lapply(input$acute_sel, function(t) acute_attack(t, horizon_min = 60)))
  })
  output$acute_plot <- renderPlot({
    ggplot(acute(), aes(minute, 100 * Relief, colour = treat)) + geom_line(linewidth = 1.1) +
      geom_vline(xintercept = c(15, 30), linetype = 3) +
      labs(x = "Minutes after treatment", y = "Attacks relieved (%)", colour = NULL, title = "Probability the attack has been relieved")
  })
  output$acute_table <- renderTable({
    acute() %>% group_by(Treatment = treat) %>%
      summarise(`10 min` = 100 * Relief[minute == 10], `15 min` = 100 * Relief[minute == 15], `30 min` = 100 * Relief[minute == 30], .groups = "drop")
  }, digits = 0)

  output$sc_weekly <- renderPlot({
    shiny::req(length(input$sc_sel) > 0)
    ggplot(weekly() %>% filter(scenario %in% input$sc_sel), aes(week, attacks, fill = label)) +
      geom_col(position = "dodge") + labs(x = "Week", y = "Attacks per week", fill = NULL) +
      theme(legend.position = "bottom") + guides(fill = guide_legend(ncol = 2))
  })
  output$sc_table <- renderTable({
    shiny::req(length(input$sc_sel) > 0)
    w <- weekly() %>% filter(scenario %in% input$sc_sel)
    ref <- weekly() %>% filter(scenario == "S0") %>% pull(attacks)
    refc <- weekly() %>% filter(scenario == "S8") %>% pull(attacks)
    w %>% group_by(scenario, Scenario = label) %>%
      summarise(`Total 12 wk` = sum(attacks), .groups = "drop") %>%
      mutate(`Reduction vs untreated same subtype (%)` = 100 * (1 - `Total 12 wk` / ifelse(scenario %in% c("S5", "S6", "S8"), sum(refc), sum(ref)))) %>%
      select(-scenario)
  }, digits = 1)

  output$bm_cgrp <- renderPlot({
    d <- sims() %>% filter(scenario %in% c("S0", "S1", "S3", "S6", "S8"))
    ggplot(d, aes(day, FreeCGRP, colour = label)) + geom_line(linewidth = 1) + days_axis +
      labs(y = "Free CGRP (in-bout = 1)", colour = NULL, title = "Free CGRP: remission lowers release; galcanezumab neutralises it") +
      theme(legend.position = "bottom")
  })
  output$bm_pacap <- renderPlot({
    d <- sims() %>% filter(scenario %in% c("S0", "S1", "S2", "S3"))
    ggplot(d, aes(day, PACAP, colour = label)) + geom_line(linewidth = 1) + days_axis +
      labs(y = "PACAP release (in-bout = 1)", colour = NULL) + theme(legend.position = "bottom")
  })

  output$sf_vera <- renderPlot({
    d <- sims() %>% filter(scenario == "S1", day <= 14)
    ggplot(d, aes(day, ConcVera)) + geom_line(colour = "#2c7fb8") +
      geom_hline(yintercept = 250, linetype = 2, colour = "red") +
      labs(x = "Day", y = "Verapamil (ng/mL)", title = "Verapamil: ECG before each dose increase (PR prolongation, AV block; Cohen 2007)")
  })
  output$sf_li <- renderPlot({
    d <- sims() %>% filter(scenario == "S5")
    ggplot(d, aes(day, ConcLi)) +
      annotate("rect", xmin = 0, xmax = 84, ymin = 0.6, ymax = 1.0, alpha = 0.15, fill = "darkgreen") +
      annotate("rect", xmin = 0, xmax = 84, ymin = 1.2, ymax = 2.0, alpha = 0.15, fill = "red") +
      geom_line(colour = "#7b3294") + days_axis +
      labs(y = "Lithium (mmol/L)", title = "Lithium: therapeutic 0.6-1.0, toxic > 1.2 mmol/L (lower CrCL to see accumulation)")
  })
  output$sf_pred <- renderPlot({
    d <- sims() %>% filter(scenario == "S2", day <= 21) %>% mutate(cum = cumsum(ConcPred) * 2 / 1000)
    ggplot(d, aes(day, cum)) + geom_line(colour = "#d95f02") +
      labs(x = "Day", y = "Cumulative prednisolone AUC (mg.h/L)", title = "Steroid burden: limit bridging courses per year")
  })

  output$refs <- renderUI({
    f <- "ch_references.md"
    if (requireNamespace("markdown", quietly = TRUE)) HTML(markdown::markdownToHTML(f, fragment.only = TRUE))
    else pre(paste(readLines(f), collapse = "\n"))
  })
}

shinyApp(ui, server)
