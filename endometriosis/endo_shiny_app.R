## =============================================================================
## Endometriosis QSP v2.0 - Shiny dashboard
## Run:  shiny::runApp("endo_shiny_app.R")   (from this directory)
## The app sources endo_mrgsolve_model.R, so it always runs the validated model.
## Tabs: Patient profile | PK | HPO axis & E2 | Clinical endpoints |
##       Scenario comparison | Biomarkers | Bone safety | Virtual trial | About
## =============================================================================
suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
  library(DT)
})
app_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) getwd())
if (!file.exists(file.path(app_dir, "endo_mrgsolve_model.R"))) app_dir <- getwd()
source(file.path(app_dir, "endo_mrgsolve_model.R"))
MOD <- endo_model()

scen_choices <- setNames(names(endo_scenarios), endo_scenarios)
pal <- c(natural = "#6b7280", placebo = "#9ca3af", ela150 = "#f59e0b", ela200 = "#d97706",
         leup = "#dc2626", leup_ab = "#f87171", dng = "#7c3aed", relcomb = "#2563eb",
         ltz_neta = "#0d9488", ltz = "#5eead4", ocp = "#db2777", npx = "#65a30d")
theme_set(theme_bw(base_size = 13) + theme(legend.position = "bottom", panel.grid.minor = element_blank()))

ui <- fluidPage(
  titlePanel("Endometriosis QSP model v2.0 (validated 2026-12-18)"),
  sidebarLayout(
    sidebarPanel(width = 3,
      selectInput("scen", "Treatment", scen_choices, selected = "ela150"),
      sliderInput("txwk", "Treatment duration (weeks)", 4, 104, 24, step = 4),
      sliderInput("fuwk", "Follow-up off drug (weeks)", 0, 52, 24, step = 4),
      sliderInput("dose", "Dose scale (x labelled dose)", 0.25, 2, 1, step = 0.25),
      tags$hr(), tags$b("Patient profile"),
      sliderInput("e2b", "Baseline cycle-averaged E2 (pg/mL)", 50, 200, 100, step = 5),
      sliderInput("psens", "Lesion progesterone sensitivity (1 = normal)", 0.1, 1, 0.55, step = 0.05),
      sliderInput("wdm", "Dysmenorrhoea share from menstruation (rest = central)", 0, 1, 0.30, step = 0.05),
      sliderInput("wnn", "NMPP share from lesion nociception (rest = central)", 0, 1, 0.25, step = 0.05),
      checkboxInput("plac", "Blinded-trial context (placebo/expectation effect)", TRUE),
      checkboxGroupInput("cmp", "Scenarios to compare",
                         scen_choices, selected = c("placebo", "ela150", "ela200", "leup", "dng", "relcomb"))
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("Patient profile",
          h4("Baseline (untreated) state of this virtual patient"), tableOutput("profile"),
          p("All disease states start at an exact fixed point; changes come only from treatment.")),
        tabPanel("PK",
          plotOutput("pk_plot", height = 420), h4("Exposure in week 2 (steady state)"), tableOutput("pk_tab")),
        tabPanel("HPO axis & E2",
          plotOutput("hpo_plot", height = 520), tableOutput("hpo_tab")),
        tabPanel("Clinical endpoints",
          plotOutput("pain_plot", height = 380), plotOutput("lesion_plot", height = 300), tableOutput("end_tab")),
        tabPanel("Scenario comparison",
          plotOutput("cmp_plot", height = 560), DTOutput("cmp_tab")),
        tabPanel("Biomarkers",
          plotOutput("bio_plot", height = 560)),
        tabPanel("Bone safety",
          plotOutput("bmd_plot", height = 380), tableOutput("bmd_tab"),
          p("Estrogen-threshold hypothesis: bone resorption is half-maximal at ~15 pg/mL E2-equivalents; add-back aims to keep E2 above it while lesions stay suppressed.")),
        tabPanel("Virtual trial",
          fluidRow(column(4, numericInput("nvp", "Virtual patients", 200, 50, 400, 50)),
                   column(4, numericInput("vtwk", "Assessment week", 12, 4, 24, 4)),
                   column(4, br(), actionButton("runvt", "Run virtual trial"))),
          plotOutput("vt_plot", height = 380), tableOutput("vt_tab"),
          p("Responder thresholds are fitted to the EM-I placebo arm (19.6 % / 36.5 %); drug-arm rates are model output.")),
        tabPanel("About",
          h4("Model"), verbatimTextOutput("about"),
          p("Files: endo_mrgsolve_model.R, endo_validation_checks.R, endo_validation_report.md, endo_references.md"))
      )
    )
  )
)

server <- function(input, output, session) {
  pars <- reactive(list(E2BASE = input$e2b, P_SENS = input$psens, W_DM = input$wdm, W_NN = input$wnn))
  sim_main <- reactive({
    p <- pars(); p$PLACEBO <- if (input$plac && input$scen != "natural") 1 else 0
    endo_sim(MOD, input$scen, tx_weeks = input$txwk, end_weeks = input$txwk + input$fuwk, delta = 24,
             dose_scale = input$dose, params = p)
  })
  sim_pk <- reactive({
    endo_sim(MOD, input$scen, tx_weeks = max(input$txwk, 3), end_weeks = 3, delta = 0.25,
             dose_scale = input$dose, params = pars())
  })
  sim_cmp <- reactive({
    shiny::req(length(input$cmp) > 0)
    do.call(rbind, lapply(input$cmp, function(s) {
      p <- pars(); p$PLACEBO <- if (input$plac && s != "natural") 1 else 0
      endo_sim(MOD, s, tx_weeks = input$txwk, end_weeks = input$txwk + input$fuwk, delta = 48,
               dose_scale = input$dose, params = p)
    }))
  })
  txline <- function() geom_vline(xintercept = input$txwk, linetype = "dashed", colour = "grey40")

  output$profile <- renderTable({
    d <- sim_main()[1, ]
    data.frame(Quantity = c("Serum E2 (pg/mL, cycle average)", "LH (IU/L)", "FSH (IU/L)", "P4 (ng/mL, cycle average)",
                            "Ovulatory cycles (fraction)", "Peritoneal IL-6 (pg/mL)", "Dysmenorrhoea (NRS)",
                            "Non-menstrual pelvic pain (NRS)", "Lesion progesterone sensitivity"),
               Value = c(d$E2, d$LH, d$FSH, d$P4c, d$OVUL, d$IL6pf, d$DYSc, d$NMPPc, input$psens))
  }, digits = 2)

  output$pk_plot <- renderPlot({
    d <- sim_pk()
    cols <- c(CELA = "Elagolix (ng/mL)", CLEU = "Leuprolide (ng/mL)", CREL = "Relugolix (ng/mL)",
              CDNG = "Dienogest (ng/mL)", CNET = "Norethindrone (ng/mL)", CEE = "Ethinylestradiol (pg/mL)",
              CLTZ = "Letrozole (ng/mL)", CNPX = "Naproxen (ug/mL)")
    keep <- names(cols)[sapply(names(cols), function(v) max(d[[v]]) > 0)]
    shiny::validate(shiny::need(length(keep) > 0, "No drug in this scenario."))
    long <- do.call(rbind, lapply(keep, function(v) data.frame(day = d$time / 24, conc = d[[v]], drug = cols[[v]])))
    ggplot(long, aes(day, conc)) + geom_line(colour = "#2563eb") + facet_wrap(~drug, scales = "free_y") +
      labs(x = "Day", y = "Plasma concentration")
  })
  output$pk_tab <- renderTable({
    d <- sim_pk(); x <- d[d$time >= 7 * 24 & d$time < 8 * 24, ]
    cols <- c("CELA", "CLEU", "CREL", "CDNG", "CNET", "CEE", "CLTZ", "CNPX")
    cols <- cols[sapply(cols, function(v) max(x[[v]]) > 0)]
    shiny::validate(shiny::need(length(cols) > 0, "No drug in this scenario."))
    data.frame(Analyte = cols, Cmax = sapply(cols, function(v) max(x[[v]])),
               Cmin = sapply(cols, function(v) min(x[[v]])),
               AUC_24h = sapply(cols, function(v) sum(diff(x$time) * head(x[[v]], -1))))
  }, digits = 2)

  output$hpo_plot <- renderPlot({
    d <- sim_main()
    long <- rbind(data.frame(week = d$week, value = d$E2, var = "Serum E2 (pg/mL)"),
                  data.frame(week = d$week, value = d$E2eq, var = "Estrogenic activity, E2-eq (pg/mL)"),
                  data.frame(week = d$week, value = d$LH, var = "LH (IU/L)"),
                  data.frame(week = d$week, value = d$FSH, var = "FSH (IU/L)"),
                  data.frame(week = d$week, value = d$OVUL, var = "Ovulatory fraction"),
                  data.frame(week = d$week, value = d$GNRHR, var = "Pituitary GnRH-R availability"))
    ggplot(long, aes(week, value)) + geom_line(colour = "#dc2626", linewidth = 0.9) + txline() +
      facet_wrap(~var, scales = "free_y", ncol = 2) + labs(x = "Week", y = NULL)
  })
  output$hpo_tab <- renderTable({
    d <- sim_main(); w <- function(a, b) mean(d$E2[d$week >= a & d$week < b])
    data.frame(Window = c("Week 0-1", "Week 4-12", "Last 4 weeks on drug"),
               Mean_E2 = c(w(0, 1), w(4, 12), w(max(0, input$txwk - 4), input$txwk)))
  }, digits = 1)

  output$pain_plot <- renderPlot({
    d <- sim_main()
    long <- rbind(data.frame(week = d$week, v = d$DYSc, ep = "Dysmenorrhoea"),
                  data.frame(week = d$week, v = d$NMPPc, ep = "Non-menstrual pelvic pain"))
    ggplot(long, aes(week, v, colour = ep)) + geom_line(linewidth = 1) + txline() +
      scale_colour_manual(values = c("#db2777", "#7c3aed"), name = NULL) +
      coord_cartesian(ylim = c(0, 10)) + labs(x = "Week", y = "Pain NRS (0-10)")
  })
  output$lesion_plot <- renderPlot({
    d <- sim_main()
    long <- rbind(data.frame(week = d$week, v = d$LES, var = "Lesion burden (x baseline)"),
                  data.frame(week = d$week, v = d$MENSc, var = "Menstrual bleeding (x baseline)"))
    ggplot(long, aes(week, v, colour = var)) + geom_line(linewidth = 1) + txline() +
      scale_colour_manual(values = c("#0d9488", "#f59e0b"), name = NULL) + labs(x = "Week", y = NULL)
  })
  output$end_tab <- renderTable({
    d <- sim_main(); a <- function(wk, v) d[[v]][which.min(abs(d$week - wk))]
    t <- unique(c(12, input$txwk, input$txwk + input$fuwk))
    data.frame(Week = t, Dysmenorrhoea = sapply(t, a, v = "DYSc"), NMPP = sapply(t, a, v = "NMPPc"),
               Lesion = sapply(t, a, v = "LES"), Bleeding = sapply(t, a, v = "MENSc"),
               BMD_pct = sapply(t, a, v = "BMDpct"))
  }, digits = 2)

  output$cmp_plot <- renderPlot({
    d <- sim_cmp()
    long <- rbind(data.frame(week = d$week, v = d$E2, s = d$scenario, var = "Serum E2 (pg/mL)"),
                  data.frame(week = d$week, v = d$DYSc, s = d$scenario, var = "Dysmenorrhoea NRS"),
                  data.frame(week = d$week, v = d$NMPPc, s = d$scenario, var = "NMPP NRS"),
                  data.frame(week = d$week, v = d$BMDpct, s = d$scenario, var = "Lumbar BMD change (%)"))
    ggplot(long, aes(week, v, colour = s)) + geom_line(linewidth = 0.9) + txline() +
      facet_wrap(~var, scales = "free_y") + scale_colour_manual(values = pal, labels = endo_scenarios, name = NULL) +
      labs(x = "Week", y = NULL) + guides(colour = guide_legend(ncol = 2))
  })
  output$cmp_tab <- renderDT({
    d <- sim_cmp(); wk <- input$txwk
    x <- do.call(rbind, lapply(split(d, d$scenario), function(z) {
      i <- which.min(abs(z$week - wk))
      data.frame(Scenario = z$label[1], E2 = round(mean(z$E2[z$week >= wk / 2 & z$week <= wk]), 1),
                 Dysmenorrhoea = round(z$DYSc[i], 2), NMPP = round(z$NMPPc[i], 2),
                 Lesion = round(z$LES[i], 3), BMD_pct = round(z$BMDpct[i], 2))
    }))
    datatable(x, rownames = FALSE, options = list(dom = "t", pageLength = 20))
  })

  output$bio_plot <- renderPlot({
    d <- sim_main()
    v <- c(AROM = "Lesion aromatase", E2L = "Lesion E2", ERn = "Lesion ER activity", PGE2 = "PGE2",
           MAC = "Activated macrophages", IL6pf = "Peritoneal IL-6 (pg/mL)", NKn = "NK cytotoxicity",
           ANG = "Vascularity", NFD = "Nerve-fibre density", CS = "Central sensitisation")
    long <- do.call(rbind, lapply(names(v), function(k) data.frame(week = d$week, val = d[[k]], var = v[[k]])))
    long$var <- factor(long$var, levels = v)
    ggplot(long, aes(week, val)) + geom_line(colour = "#7c3aed", linewidth = 0.9) + txline() +
      facet_wrap(~var, scales = "free_y", ncol = 5) + labs(x = "Week", y = "x baseline (IL-6 in pg/mL)")
  })

  output$bmd_plot <- renderPlot({
    d <- sim_cmp()
    ggplot(d, aes(week, BMDpct, colour = scenario)) + geom_line(linewidth = 1) + txline() +
      geom_hline(yintercept = 0, colour = "grey60") +
      scale_colour_manual(values = pal, labels = endo_scenarios, name = NULL) +
      labs(x = "Week", y = "Lumbar spine BMD change (%)") + guides(colour = guide_legend(ncol = 2))
  })
  output$bmd_tab <- renderTable({
    d <- sim_cmp()
    do.call(rbind, lapply(split(d, d$scenario), function(z) {
      a <- function(wk) z$BMDpct[which.min(abs(z$week - wk))]
      data.frame(Scenario = z$label[1], `Week 24` = a(24), `End of treatment` = a(input$txwk),
                 `End of follow-up` = a(input$txwk + input$fuwk), check.names = FALSE)
    }))
  }, digits = 2)

  vt <- eventReactive(input$runvt, {
    vp <- endo_vpop(input$nvp, mod = MOD)
    arms <- c("placebo", "ela150", "ela200", "relcomb", "dng", "leup")
    r <- lapply(arms, function(s) endo_vtrial(MOD, s, vp, wk = input$vtwk))
    th <- endo_thresholds(r[[1]])
    data.frame(Arm = endo_scenarios[arms],
               Dysmenorrhoea = sapply(r, function(x) 100 * mean(x$dys_obs >= th[["dys"]])),
               NMPP = sapply(r, function(x) 100 * mean(x$nmpp_obs >= th[["nmpp"]])))
  }, ignoreNULL = FALSE)
  output$vt_tab <- renderTable(vt(), digits = 1)
  output$vt_plot <- renderPlot({
    x <- vt()
    long <- rbind(data.frame(Arm = x$Arm, rate = x$Dysmenorrhoea, ep = "Dysmenorrhoea"),
                  data.frame(Arm = x$Arm, rate = x$NMPP, ep = "NMPP"))
    long$Arm <- factor(long$Arm, levels = x$Arm)
    ggplot(long, aes(Arm, rate, fill = ep)) + geom_col(position = "dodge") +
      scale_fill_manual(values = c("#db2777", "#7c3aed"), name = NULL) +
      labs(x = NULL, y = "Responders (%)") + theme(axis.text.x = element_text(angle = 20, hjust = 1))
  })

  output$about <- renderText({
    paste0("Endometriosis QSP v2.0: 37 ODEs (19 PK, 6 HPO, 1 uterus, 8 lesion/peritoneum, 1 pain, 2 bone).\n",
           "Time unit: hours. ", length(endo_scenarios), " scenarios.\n",
           "Validated 2026-12-18 by Claude Code (claude-opus-5-5): 45/52 checks pass; misses are listed in\n",
           "endo_validation_report.md. mrgsolve ", as.character(packageVersion("mrgsolve")), ".")
  })
}

shinyApp(ui, server)
