## =============================================================================
##  bd_shiny_app.R — Bipolar disorder QSP dashboard (v2.0)
##
##  Front-end for bd_mrgsolve_model.R (sourced, not copied). Needs shiny,
##  ggplot2, mrgsolve and dplyr. Run from the bipolar-disorder/ directory:
##    shiny::runApp("bd_shiny_app.R")
##
##  Tabs: 1 Patient profile · 2 Pharmacokinetics · 3 Mechanism (PD mediators)
##        4 Clinical endpoints · 5 Scenario comparison · 6 Maintenance /
##        recurrence · 7 Biomarkers & circadian · 8 Calibration
## =============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
})
if (!exists("bp")) source("bd_mrgsolve_model.R")
cal_tab <- if (file.exists("bd_calibration.csv")) read.csv("bd_calibration.csv", stringsAsFactors = FALSE) else NULL

## Build an event object from the sidebar drug inputs.
build_regimen <- function(li, vpa, qtp, ltg, days) {
  bp_combine(
    if (li  > 0) dose_lithium(li, 2, days = days),
    if (vpa > 0) dose_valproate(vpa, 2, days = days),
    if (qtp > 0) dose_quetiapine(qtp, if (qtp > 300) 2 else 1, days = days,
                                 titration = c(50, 100, 200)[c(50, 100, 200) < qtp]),
    if (ltg > 0) dose_lamotrigine(ltg, days = days,
                                  titration = Filter(function(s) s[1] < ltg, list(c(25, 14), c(50, 14), c(100, 7)))))
}

theme_set(theme_bw(base_size = 13))
long <- function(d, cols, labels = cols) {
  do.call(rbind, lapply(seq_along(cols), function(i)
    data.frame(day = d$time / 24, value = d[[cols[i]]], series = labels[i])))
}

ui <- fluidPage(
  titlePanel("Bipolar Disorder QSP Model v2.0: mood stabilisers, antipsychotics and episode dynamics"),
  sidebarLayout(
    sidebarPanel(width = 3,
      selectInput("phase", "Patient state at day 0",
                  c("Acute mania" = "mania", "Bipolar depression" = "depression",
                    "Euthymic (maintenance)" = "euthymic")),
      sliderInput("sev", "Episode intensity (1 = YMRS 32 / MADRS 30)", 0.2, 1.3, 1, 0.05),
      numericInput("wt", "Body weight (kg)", 75, 40, 150),
      sliderInput("crcl", "Creatinine clearance (mL/min)", 20, 140, 100, 5),
      hr(),
      sliderInput("li",  "Lithium carbonate (mg/day, bid)", 0, 1800, 0, 150),
      sliderInput("vpa", "Divalproex (mg/day, bid)",          0, 2500, 0, 250),
      sliderInput("qtp", "Quetiapine (mg/day)",               0, 800,  0, 50),
      sliderInput("ltg", "Lamotrigine target (mg/day, titrated)", 0, 400, 0, 25),
      sliderInput("days", "Simulation length (days)", 14, 365, 84, 7),
      helpText("Doses are written as the marketed salt. Quetiapine above 300 mg/d is split bid;",
               "lamotrigine is titrated 25 -> 50 -> 100 mg before the target.")
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("1 Patient profile",
          h4("Initial state and regimen"), tableOutput("profile"),
          h4("Day-0 mediator indices (1 = euthymic)"), plotOutput("profile_bar", height = 300)),
        tabPanel("2 Pharmacokinetics",
          plotOutput("pk_plot", height = 520), h4("Last-day summary"), tableOutput("pk_table")),
        tabPanel("3 Mechanism",
          plotOutput("pd_plot", height = 520),
          helpText("Manic drive = DA x (1 - g x D2 occupancy) x PKC, minus 1, normalised.",
                   "Depressive drive = weighted deviations of BDNF, monoamine tone, glutamate, IL-6 and cortisol.")),
        tabPanel("4 Clinical endpoints",
          fluidRow(column(4, h4("YMRS"), textOutput("kpi_y")),
                   column(4, h4("MADRS"), textOutput("kpi_m")),
                   column(4, h4("GAF"), textOutput("kpi_g"))),
          plotOutput("clin_plot", height = 480)),
        tabPanel("5 Scenario comparison",
          selectInput("scen_phase", "Population", c("Acute mania (day 21)" = "mania",
                                                     "Bipolar depression (week 8)" = "depression")),
          plotOutput("scen_plot", height = 420), tableOutput("scen_table")),
        tabPanel("6 Maintenance",
          helpText("Euthymic patients, 1 year. Hazard ratios vs placebo from the cumulative recurrence hazards."),
          plotOutput("maint_plot", height = 380), tableOutput("maint_table")),
        tabPanel("7 Biomarkers & circadian",
          plotOutput("bio_plot", height = 420), plotOutput("circ_plot", height = 280)),
        tabPanel("8 Calibration",
          textOutput("cal_summary"), tableOutput("cal_table"))
      )
    )
  )
)

server <- function(input, output, session) {
  pars <- reactive({
    p <- list(WT = input$wt, CRCL = input$crcl, MAN0 = 0, DEP0 = 0)
    if (input$phase == "mania") p$MAN0 <- input$sev
    if (input$phase == "depression") p$DEP0 <- input$sev
    p
  })
  regimen <- reactive(build_regimen(input$li, input$vpa, input$qtp, input$ltg, input$days))
  sim <- reactive(bp_run(regimen(), pars(), days = input$days, delta = 2))

  output$profile <- renderTable({
    d <- sim()[1, ]
    data.frame(Item = c("State", "Episode intensity", "YMRS (day 0)", "MADRS (day 0)", "GAF (day 0)",
                        "CrCl (mL/min)", "Lithium carbonate", "Divalproex", "Quetiapine", "Lamotrigine"),
               Value = c(input$phase, input$sev, round(d$YMRS, 1), round(d$MADRS, 1), round(d$GAF),
                         input$crcl, paste(input$li, "mg/d"), paste(input$vpa, "mg/d"),
                         paste(input$qtp, "mg/d"), paste(input$ltg, "mg/d")))
  })
  output$profile_bar <- renderPlot({
    d <- sim()[1, ]
    v <- c(DA = d$DA, PKC = d$PKC, GSK3b = d$GSK, BDNF = d$BDNF, Monoamine = d$HT,
           Glutamate = d$GLU, IL6 = d$IL6, Cortisol = d$CORT)
    ggplot(data.frame(m = factor(names(v), names(v)), v = v), aes(m, v)) + geom_col(fill = "steelblue") +
      geom_hline(yintercept = 1, linetype = 2) + labs(x = NULL, y = "index")
  })

  output$pk_plot <- renderPlot({
    d <- sim()
    l <- rbind(long(d, "C_LI", "Lithium (mmol/L)"), long(d, "C_VPA", "Valproate total (ug/mL)"),
               long(d, "C_QTP", "Quetiapine (ng/mL)"), long(d, "C_LTG", "Lamotrigine (ug/mL)"),
               long(d, "OCC_D2", "D2 occupancy (%)"), long(d, "OCC_NET", "NET occupancy, norquetiapine (%)"))
    ggplot(l, aes(day, value)) + geom_line(colour = "firebrick") + facet_wrap(~series, scales = "free_y", ncol = 2) +
      labs(x = "Day", y = NULL)
  })
  output$pk_table <- renderTable({
    d <- sim(); k <- d$time >= max(d$time) - 24
    data.frame(Drug = c("Lithium (mmol/L)", "Valproate total (ug/mL)", "Valproate unbound (ug/mL)",
                        "Quetiapine (ng/mL)", "Norquetiapine (ng/mL)", "Lamotrigine (ug/mL)"),
               Min = sapply(c("C_LI", "C_VPA", "C_VPAU", "C_QTP", "C_NQT", "C_LTG"), function(c) min(d[[c]][k])),
               Max = sapply(c("C_LI", "C_VPA", "C_VPAU", "C_QTP", "C_NQT", "C_LTG"), function(c) max(d[[c]][k])),
               Target = c("0.6-1.2 (toxic > 1.5)", "50-125", "~5-15", "-", "-", "3-14 (epilepsy)"))
  }, digits = 2)

  output$pd_plot <- renderPlot({
    d <- sim()
    l <- long(d, c("DA", "PKC", "GSK", "BDNF", "HT", "GLU", "IL6", "CORT", "MDRIVE", "DDRIVE"),
              c("DA tone", "PKC/MARCKS", "GSK-3b", "BDNF", "Monoamine tone", "Glutamate", "IL-6",
                "Cortisol (daily mean)", "Manic drive", "Depressive drive"))
    ggplot(l, aes(day, value)) + geom_line(colour = "navy") + facet_wrap(~series, scales = "free_y", ncol = 5) +
      labs(x = "Day", y = "index")
  })

  output$kpi_y <- renderText({ d <- sim(); sprintf("%.1f -> %.1f (change %+.1f)", d$YMRS[1], tail(d$YMRS, 1), tail(d$YMRS, 1) - d$YMRS[1]) })
  output$kpi_m <- renderText({ d <- sim(); sprintf("%.1f -> %.1f (change %+.1f)", d$MADRS[1], tail(d$MADRS, 1), tail(d$MADRS, 1) - d$MADRS[1]) })
  output$kpi_g <- renderText({ d <- sim(); sprintf("%.0f -> %.0f", d$GAF[1], tail(d$GAF, 1)) })
  output$clin_plot <- renderPlot({
    d <- sim()
    l <- long(d, c("YMRS", "MADRS", "GAF", "WTG"), c("YMRS", "MADRS", "GAF", "Drug weight change (kg)"))
    ref <- data.frame(series = c("YMRS", "MADRS"), y = c(12, 12))
    ggplot(l, aes(day, value)) + geom_line(colour = "darkgreen", linewidth = 1) +
      geom_hline(data = ref, aes(yintercept = y), linetype = 2, colour = "grey40") +
      facet_wrap(~series, scales = "free_y") + labs(x = "Day", y = NULL)
  })

  scen <- reactive({
    if (input$scen_phase == "mania") {
      keys <- c("none", "li_mania", "vpa_mania", "qtp_mania", "li_qtp_mania"); day <- 21; col <- "YMRS"
    } else {
      keys <- c("none", "qtp_dep300", "qtp_dep600", "li_dep", "li_qtp_dep", "ltg_dep"); day <- 56; col <- "MADRS"
    }
    pt <- modifyList(bp_patient(input$scen_phase), list(CRCL = input$crcl))
    traj <- do.call(rbind, lapply(keys, function(k) {
      r <- bp_run(k, pt, days = day, delta = 24)
      data.frame(day = r$time / 24, value = r[[col]], regimen = bp_regimens$label[bp_regimens$key == k])
    }))
    list(traj = traj, col = col, day = day)
  })
  output$scen_plot <- renderPlot({
    s <- scen()
    ggplot(s$traj, aes(day, value, colour = regimen)) + geom_line(linewidth = 1) +
      geom_hline(yintercept = 12, linetype = 2) + labs(x = "Day", y = s$col, colour = NULL) +
      theme(legend.position = "bottom") + guides(colour = guide_legend(ncol = 2))
  })
  output$scen_table <- renderTable({
    s <- scen(); t <- s$traj
    do.call(rbind, lapply(split(t, t$regimen), function(x)
      data.frame(Regimen = x$regimen[1], Baseline = x$value[1], End = tail(x$value, 1),
                 Change = tail(x$value, 1) - x$value[1])))
  }, digits = 1)

  maint <- reactive({
    keys <- c("li_maint", "vpa_maint", "li_vpa_maint", "ltg_maint", "qtp_maint", "li_qtp_maint")
    pl <- bp_run("none", "euthymic", days = 365, pars = list(CRCL = input$crcl))
    z0 <- pl[nrow(pl), ]
    rows <- lapply(keys, function(k) {
      r <- bp_run(k, "euthymic", days = 365, pars = list(CRCL = input$crcl)); z <- r[nrow(r), ]
      data.frame(Regimen = bp_regimens$label[bp_regimens$key == k],
                 HR_any = (z$HM + z$HD) / (z0$HM + z0$HD), HR_mania = z$HM / z0$HM, HR_depression = z$HD / z0$HD,
                 P_any_1y = z$P_ANY)
    })
    rbind(data.frame(Regimen = "Placebo", HR_any = 1, HR_mania = 1, HR_depression = 1, P_any_1y = z0$P_ANY),
          do.call(rbind, rows))
  })
  output$maint_plot <- renderPlot({
    m <- maint()
    l <- rbind(data.frame(Regimen = m$Regimen, pole = "Mania", HR = m$HR_mania),
               data.frame(Regimen = m$Regimen, pole = "Depression", HR = m$HR_depression))
    ggplot(l, aes(HR, Regimen, fill = pole)) + geom_col(position = "dodge") + geom_vline(xintercept = 1, linetype = 2) +
      labs(x = "Hazard ratio vs placebo (1 year)", y = NULL, fill = NULL)
  })
  output$maint_table <- renderTable(maint(), digits = 2)

  output$bio_plot <- renderPlot({
    d <- sim()
    l <- long(d, c("BDNF", "IL6", "CORT", "GSK"), c("BDNF", "IL-6", "Cortisol (daily mean)", "GSK-3b"))
    ggplot(l, aes(day, value)) + geom_line(colour = "purple", linewidth = 1) + geom_hline(yintercept = 1, linetype = 2) +
      facet_wrap(~series, scales = "free_y", ncol = 4) + labs(x = "Day", y = "index (1 = euthymic)")
  })
  output$circ_plot <- renderPlot({
    d <- bp_run(regimen(), pars(), days = min(input$days, 14), delta = 0.25)
    ggplot(d, aes(time / 24, CORT_CIRC)) + geom_line(colour = "orange3") +
      labs(x = "Day", y = "Cortisol rhythm (index)", title = "Circadian cortisol (amplitude damped by episodes; lithium lengthens period)")
  })

  output$cal_summary <- renderText({
    if (is.null(cal_tab)) return("Run bd_validation.R to create bd_calibration.csv.")
    sprintf("%d / %d checks pass (structural %d, PK %d, fitted %d, held-out %d, falsifier %d).",
            sum(cal_tab$pass), nrow(cal_tab), sum(cal_tab$type == "structural"), sum(cal_tab$type == "pk"),
            sum(cal_tab$type == "fitted"), sum(cal_tab$type == "held-out"), sum(cal_tab$type == "falsifier"))
  })
  output$cal_table <- renderTable({
    if (is.null(cal_tab)) return(NULL)
    cal_tab[, c("id", "type", "check", "model", "lo", "hi", "pass", "source")]
  })
}

shinyApp(ui, server)
