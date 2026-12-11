################################################################################
##  Alopecia Areata QSP — Shiny dashboard (v2, validated 2026-12-11)
##
##  Run:  shiny::runApp("aa_shiny_app.R")   (from the alopecia-areata/ dir)
##
##  v2 sources aa_mrgsolve_model.R, so the app always runs the validated
##  model.  v1 carried its own deSolve re-implementation of a different model
##  and needed shinydashboard, plotly, DT and deSolve; v2 uses shiny + ggplot2.
##
##  Tabs: 1 Patient profile · 2 PK · 3 PD (JAK-STAT loop) · 4 Clinical
##        endpoints · 5 Scenario comparison · 6 Biomarkers ·
##        7 Virtual trial & validation
################################################################################

suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
})
app_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) ".")
mf <- if (file.exists("aa_mrgsolve_model.R")) "aa_mrgsolve_model.R" else file.path(app_dir, "aa_mrgsolve_model.R")
source(mf, local = TRUE)
cal_file <- sub("aa_mrgsolve_model.R", "aa_calibration.csv", mf, fixed = TRUE)

REG_CHOICES <- setNames(names(AA_REGIMENS), vapply(AA_REGIMENS, `[[`, "", "label"))
theme_aa <- theme_bw(base_size = 13) + theme(legend.position = "bottom")
PAL <- c("#6B6B6B", "#7FB3D5", "#1F618D", "#D2B4DE", "#A569BD", "#6C3483", "#C39BD3", "#512E5F", "#1E8449")
names(PAL) <- vapply(AA_REGIMENS, `[[`, "", "label")

user_param <- function(inp) list(SALT0 = inp$salt0, ETA_P = log(inp$sens_mult), ETA_CL = log(inp$cl_mult),
                                 SD = log(inp$drive_mult))

ui <- navbarPage(
  "Alopecia areata QSP (v2)",
  header = fluidRow(column(12, wellPanel(fluidRow(
    column(3, selectInput("reg", "Regimen", REG_CHOICES, selected = "bari4"),
              sliderInput("weeks", "Weeks on treatment", 4, 104, 36, 4)),
    column(3, sliderInput("off", "Weeks of follow-up off drug", 0, 52, 0, 4),
              sliderInput("salt0", "Baseline SALT score", 50, 100, 85, 1)),
    column(3, sliderInput("sens_mult", "JAK-pathway dependence (IC50 multiplier; <1 = more responsive)", 0.2, 5, 1, 0.1),
              sliderInput("cl_mult", "Drug clearance multiplier", 0.5, 2, 1, 0.05)),
    column(3, sliderInput("drive_mult", "Autoimmune drive change over 6 mo (x)", 0.2, 2, 1, 0.05),
              helpText("All immune states are relative to this patient's untreated level (= 1).")))
  ))),
  tabPanel("1 Patient profile",
    fluidRow(column(5, h4("Simulated patient"), tableOutput("profile")),
             column(7, h4("Untreated course"), plotOutput("nat_plot", height = 320)))),
  tabPanel("2 PK",
    plotOutput("pk_plot", height = 380), tableOutput("pk_table"),
    helpText("Day 14 of dosing shown. Ritlecitinib acts through covalent JAK3 inactivation, so its effect outlasts its 1.2 h half-life.")),
  tabPanel("3 PD (JAK-STAT loop)",
    plotOutput("pd_plot", height = 560)),
  tabPanel("4 Clinical endpoints",
    plotOutput("salt_plot", height = 360), tableOutput("endpoint_table")),
  tabPanel("5 Scenario comparison",
    checkboxGroupInput("cmp", "Regimens", REG_CHOICES, selected = c("placebo", "bari2", "bari4", "ritl50", "tofa5bid"), inline = TRUE),
    plotOutput("cmp_plot", height = 400), tableOutput("cmp_table")),
  tabPanel("6 Biomarkers",
    plotOutput("bio_plot", height = 520)),
  tabPanel("7 Virtual trial & validation",
    fluidRow(column(4, numericInput("vt_n", "Virtual patients per arm", 100, 50, 400, 50)),
             column(4, numericInput("vt_week", "Endpoint week", 36, 12, 52, 4)),
             column(4, actionButton("vt_go", "Run virtual trial"))),
    tableOutput("vt_table"),
    h4("Calibration and held-out checks (aa_validate(), n = 400)"),
    tableOutput("val_table"),
    p("Mechanistic map: aa_qsp_model.svg in this folder (12 clusters incl. legend; blue tee arrows = inhibition)."))
)

server <- function(input, output, session) {
  sim <- reactive({
    p <- user_param(input)
    list(o = aa_run(input$reg, weeks = input$weeks, off_weeks = input$off, param = p, delta = 24),
         ref = aa_run("placebo", weeks = input$weeks, off_weeks = input$off, param = p, delta = 24))
  })

  output$profile <- renderTable({
    o <- sim()$ref
    data.frame(Item = c("Baseline SALT", "Normal anagen follicles (%)", "Arrested/dystrophic follicles (%)",
                        "Regrowing follicles (%)", "Follicle damage rate KD (1/h)",
                        "JAK-pathway dependence (IC50 x)", "Drive change over 6 mo (x)",
                        "SALT at end without treatment"),
               Value = c(input$salt0, round(o$HAIR[1], 1), round(100 * o$FD[1], 1),
                         round(100 * (o$FR1[1] + o$FR2[1]), 1), signif(o$KDi[1], 3),
                         input$sens_mult, input$drive_mult, round(tail(o$SALT, 1), 1)))
  })
  output$nat_plot <- renderPlot({
    o <- sim()$ref
    ggplot(o, aes(week, SALT)) + geom_line(colour = "#6B6B6B", linewidth = 1) +
      geom_hline(yintercept = 20, linetype = 2) +
      coord_cartesian(ylim = c(0, 100)) + labs(x = "Week", y = "SALT (0-100)", title = "No drug (dashed: SALT 20)") + theme_aa
  })

  pk <- reactive({
    p <- user_param(input)
    o <- aa_run(input$reg, weeks = 3, param = p, delta = 0.25)
    o[o$time >= 13 * 24 & o$time <= 15 * 24, ]
  })
  output$pk_plot <- renderPlot({
    o <- pk(); o$h <- o$time - 13 * 24
    long <- rbind(data.frame(h = o$h, v = o$C_bari, what = "Baricitinib (ng/mL)"),
                  data.frame(h = o$h, v = o$C_ritl, what = "Ritlecitinib (ng/mL)"),
                  data.frame(h = o$h, v = o$C_tofa, what = "Tofacitinib (ng/mL)"),
                  data.frame(h = o$h, v = o$JAK3_occ, what = "JAK3 covalently occupied (%)"))
    ggplot(long, aes(h, v)) + geom_line(colour = "#1F618D", linewidth = 1) +
      facet_wrap(~what, scales = "free_y") + labs(x = "Hours from day-14 dose", y = NULL) + theme_aa
  })
  output$pk_table <- renderTable({
    o <- pk(); s <- o$time < 14 * 24
    data.frame(Quantity = c("Baricitinib Cmax / Cmin (ng/mL)", "Ritlecitinib Cmax / Cmin (ng/mL)",
                            "Tofacitinib Cmax / Cmin (ng/mL)", "pSTAT1 (IFN-g arm) inhibition, mean (%)",
                            "pSTAT5 (IL-15 arm) inhibition, mean (%)"),
               Value = c(sprintf("%.1f / %.2f", max(o$C_bari[s]), min(o$C_bari[s])),
                         sprintf("%.1f / %.2f", max(o$C_ritl[s]), min(o$C_ritl[s])),
                         sprintf("%.1f / %.2f", max(o$C_tofa[s]), min(o$C_tofa[s])),
                         sprintf("%.1f", mean(o$pSTAT1_inh[s])), sprintf("%.1f", mean(o$pSTAT5_inh[s]))))
  })

  output$pd_plot <- renderPlot({
    o <- sim()$o
    v <- c(IFNG = "IFN-g (perifollicular)", PS1 = "pSTAT1 (follicle)", IL15 = "IL-15 (follicle)",
           PS5 = "pSTAT5 (CD8)", MHC = "MHC-I / NKG2DL", TEFF = "CD8+NKG2D+ effectors",
           TRM = "Resident-memory CD8", ATTACK = "Follicle attack")
    long <- do.call(rbind, lapply(names(v), function(k) data.frame(week = o$week, value = o[[k]], what = v[[k]])))
    long$what <- factor(long$what, levels = v)
    ggplot(long, aes(week, value)) + geom_line(colour = "#6C3483", linewidth = 0.9) +
      geom_hline(yintercept = 1, linetype = 3) + facet_wrap(~what, ncol = 4) +
      labs(x = "Week", y = "Relative to untreated (= 1)") + theme_aa
  })

  output$salt_plot <- renderPlot({
    o <- sim()$o; r <- sim()$ref
    d <- rbind(data.frame(week = o$week, SALT = o$SALT, arm = AA_REGIMENS[[input$reg]]$label),
               data.frame(week = r$week, SALT = r$SALT, arm = "Placebo"))
    ggplot(d, aes(week, SALT, colour = arm)) + geom_line(linewidth = 1.1) +
      geom_hline(yintercept = 20, linetype = 2) + geom_vline(xintercept = input$weeks, linetype = 3) +
      scale_colour_manual(values = PAL, name = NULL) + coord_cartesian(ylim = c(0, 100)) +
      labs(x = "Week (dotted: end of treatment)", y = "SALT", title = "SALT score; dashed line = primary endpoint SALT 20") + theme_aa
  })
  output$endpoint_table <- renderTable({
    o <- sim()$o
    at <- function(w) o$SALT[which.min(abs(o$week - w))]
    wk <- unique(c(12, 24, 36, input$weeks, input$weeks + input$off))
    wk <- wk[wk <= input$weeks + input$off]
    data.frame(Week = wk, SALT = sapply(wk, at),
               `Change from baseline (%)` = 100 * (sapply(wk, at) - input$salt0) / input$salt0,
               `SALT <= 20` = ifelse(sapply(wk, at) <= 20, "yes", "no"), check.names = FALSE)
  }, digits = 1)

  cmp <- reactive({
    validate(need(length(input$cmp) > 0, "choose at least one regimen"))
    p <- user_param(input)
    do.call(rbind, lapply(input$cmp, function(g) aa_run(g, weeks = input$weeks, off_weeks = input$off, param = p, delta = 168)))
  })
  output$cmp_plot <- renderPlot({
    ggplot(cmp(), aes(week, SALT, colour = regimen)) + geom_line(linewidth = 1.1) +
      geom_hline(yintercept = 20, linetype = 2) + scale_colour_manual(values = PAL, name = NULL) +
      coord_cartesian(ylim = c(0, 100)) + labs(x = "Week", y = "SALT") + theme_aa
  })
  output$cmp_table <- renderTable({
    d <- cmp(); w <- max(d$week[d$week <= input$weeks])
    s <- d[d$week == w, ]
    data.frame(Regimen = s$regimen, Week = w, SALT = s$SALT, `CD8 effectors` = s$TEFF,
               CXCL10 = s$CX10, `Resident memory` = s$TRM, check.names = FALSE)
  }, digits = 2)

  output$bio_plot <- renderPlot({
    o <- sim()$o
    long <- rbind(data.frame(week = o$week, v = o$CX10, what = "Serum/tissue CXCL10 (relative)"),
                  data.frame(week = o$week, v = o$pSTAT1_inh, what = "pSTAT1 inhibition at sample time (%)"),
                  data.frame(week = o$week, v = o$HAIR, what = "Normal anagen follicles (%)"),
                  data.frame(week = o$week, v = 100 * (o$FR1 + o$FR2), what = "Regrowing follicles (%)"))
    ggplot(long, aes(week, v)) + geom_line(colour = "#1E8449", linewidth = 1) +
      facet_wrap(~what, scales = "free_y") + labs(x = "Week", y = NULL) + theme_aa
  })

  vt <- eventReactive(input$vt_go, {
    pop <- aa_pop(input$vt_n, seed = 2026)
    arms <- unique(c("placebo", input$reg))
    do.call(rbind, lapply(arms, function(g) {
      r <- aa_trial(g, input$vt_week, pop)
      data.frame(Regimen = AA_REGIMENS[[g]]$label, Week = input$vt_week, `SALT<=20 (%)` = r[["SALT20"]],
                 `SALT<=10 (%)` = r[["SALT10"]], `>=50% improvement (%)` = r[["SALT50pct"]],
                 `Mean change in SALT` = r[["dSALT"]], check.names = FALSE)
    }))
  })
  output$vt_table <- renderTable(vt(), digits = 1)
  output$val_table <- renderTable({
    if (file.exists(cal_file)) read.csv(cal_file)[, c("check", "model", "low", "high", "role", "source", "pass")]
    else data.frame(note = "Run Rscript aa_mrgsolve_model.R to create aa_calibration.csv")
  })
}

shinyApp(ui, server)
