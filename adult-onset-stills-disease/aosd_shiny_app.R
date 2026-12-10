## =============================================================================
## Adult-onset Still's disease — QSP dashboard (v2)
## -----------------------------------------------------------------------------
## Sources aosd_mrgsolve_model.R (v2, 31 ODE states, hours), so the app and the
## validation script run exactly the same model.
##
## Tabs
##   1 Patient profile      archetype / phenotype, regimen, run summary
##   2 PK                   prednisolone, anakinra, canakinumab, tocilizumab, tofacitinib, emapalumab
##   3 PD key indicators    IL-1 / IL-6 / IFN-gamma signalling, occupancies, MAS switch
##   4 Clinical endpoints   fever, joints, systemic (Pouchot) score, rash
##   5 Scenario comparison  the 9 prebuilt regimens side by side
##   6 Biomarkers           CRP, ferritin, IL-18, IL-6, CXCL9, WBC, platelets, fibrinogen, AST, TG
##   7 MAS                  2016 classification criteria over time, MAS trigger simulation
##   8 Virtual trial        drug vs placebo/background in a CONSIDER / Kaneko-like population
##   9 Validation           aosd_calibration.csv written by aosd_validate()
##
## Run:  shiny::runApp("adult-onset-stills-disease/aosd_shiny_app.R")
## Educational / research use only — not for clinical decision-making.
## =============================================================================

library(shiny)
library(mrgsolve)
library(ggplot2)

.aosd_dir <- if (file.exists("aosd_mrgsolve_model.R")) "." else "adult-onset-stills-disease"
source(file.path(.aosd_dir, "aosd_mrgsolve_model.R"), local = FALSE)
mod <- aosd_load()
CAL_FILE <- file.path(.aosd_dir, "aosd_calibration.csv")

THEME <- theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        strip.background = element_rect(fill = "grey92", colour = NA))
PAL <- c("#2c6fbb", "#c0392b", "#27884a", "#8e44ad", "#d98a00", "#16a085", "#7f8c8d",
         "#c2185b", "#5d4037", "#1a237e")

long <- function(d, vars, labels = vars, x = d$week) {
  do.call(rbind, lapply(seq_along(vars), function(i)
    data.frame(x = x, value = d[[vars[i]]], var = labels[i])))
}
lineplot <- function(d, vars, labels, ylab, hl = NULL, title = NULL, log = FALSE, xlab = "Week") {
  dd <- long(d, vars, labels); dd$var <- factor(dd$var, levels = labels)
  p <- ggplot(dd, aes(x, value, colour = var)) + geom_line(linewidth = 0.8) +
    scale_colour_manual(values = PAL, name = NULL) + labs(x = xlab, y = ylab, title = title) + THEME
  for (h in hl) p <- p + geom_hline(yintercept = h, linetype = 2, colour = "grey45", linewidth = 0.4)
  if (log) p <- p + scale_y_log10()
  p
}

build_reg <- function(input) {
  reg <- list()
  if (input$gc == "taper") reg$pred_taper <- list(start = input$gc_mgkg * input$wt, full = input$gc_full,
                                                  step = 0.25, floor = input$gc_floor)
  if (input$gc == "fixed") reg$pred <- input$gc_fixed
  if (input$mp) reg$mp_pulse <- 1000
  if (input$ana > 0) reg$ana <- input$ana
  if (input$ana_iv > 0) reg$ana_iv <- input$ana_iv
  if (input$can > 0) { reg$can <- input$can; reg$can_ii <- input$can_ii }
  if (input$tcz > 0) { reg$tcz <- input$tcz; reg$tcz_ii <- input$tcz_ii }
  if (input$tof > 0) reg$tof <- input$tof
  if (input$ema) reg$ema <- TRUE
  s <- input$start * 24
  reg$start <- list(pred = s, mp = s, ana = s, can = s, tcz = s, tof = s, ema = s)
  reg
}

build_par <- function(input) {
  p <- AOSD_PATIENTS[[input$patient]]
  p <- modifyList(p, list(WT = input$wt, CRP0 = input$crp0, FER0 = input$fer0, TMAX0 = input$tmax0,
                          TJC0 = input$tjc0, SJC0 = input$sjc0, C1 = input$c1, A6 = input$a6,
                          PA = input$pa, PB = (1 - input$pa) * 0.65, EC50GC = input$ec50gc))
  if (input$trigger) p <- modifyList(p, list(TRIGT = input$trig_day * 24, TRIGD = 5 * 24, TRIGM = input$trig_m))
  else p$TRIGT <- -1
  p
}

ui <- fluidPage(
  titlePanel("Adult-onset Still's disease — QSP model v2 (IL-1 / IL-18 / IFN-γ / IL-6, MAS)"),
  sidebarLayout(
    sidebarPanel(width = 3,
      selectInput("patient", "Archetype", c("Systemic (IL-1-driven)" = "systemic",
                                            "Chronic articular" = "articular",
                                            "MAS-prone (high free IL-18, GC-refractory)" = "mas_risk")),
      numericInput("wt", "Weight (kg)", 70, 10, 150),
      sliderInput("weeks", "Simulation (weeks)", 4, 52, 12),
      tags$hr(), tags$b("Treatment"),
      selectInput("gc", "Prednisolone", c("None" = "none", "1 mg/kg-type taper" = "taper", "Fixed dose" = "fixed")),
      conditionalPanel("input.gc == 'taper'",
        sliderInput("gc_mgkg", "Start dose (mg/kg/day)", 0.2, 1.0, 1.0, 0.1),
        sliderInput("gc_full", "Weeks at full dose", 0, 8, 4),
        sliderInput("gc_floor", "Taper floor (mg/day)", 0, 20, 7.5, 2.5)),
      conditionalPanel("input.gc == 'fixed'", sliderInput("gc_fixed", "mg/day", 2.5, 80, 10, 2.5)),
      checkboxInput("mp", "Methylprednisolone pulse 1 g x 3", FALSE),
      sliderInput("ana", "Anakinra SC (mg/day)", 0, 200, 0, 50),
      sliderInput("ana_iv", "Anakinra IV (mg/day, MAS)", 0, 800, 0, 100),
      sliderInput("can", "Canakinumab SC (mg/kg, max 300 mg)", 0, 4, 0, 1),
      sliderInput("can_ii", "Canakinumab interval (weeks)", 2, 8, 4, 1),
      sliderInput("tcz", "Tocilizumab IV (mg/kg)", 0, 12, 0, 1),
      sliderInput("tcz_ii", "Tocilizumab interval (weeks)", 1, 4, 2, 1),
      sliderInput("tof", "Tofacitinib (mg bid)", 0, 10, 0, 5),
      checkboxInput("ema", "Emapalumab (6 then 3 mg/kg, MAS)", FALSE),
      sliderInput("start", "Treatment start (day)", 0, 42, 0),
      tags$hr(), tags$b("MAS trigger (infection)"),
      checkboxInput("trigger", "Trigger on", FALSE),
      sliderInput("trig_day", "Trigger day", 1, 60, 7),
      sliderInput("trig_m", "Drive multiplier", 1.5, 4, 2.5, 0.1),
      tags$hr(), tags$b("Phenotype (advanced)"),
      sliderInput("c1", "IL-1 share of innate activation (C1)", 0.05, 0.8, 0.7, 0.05),
      sliderInput("a6", "IL-1 share of IL-6 production (A6)", 0.2, 0.95, 0.8, 0.05),
      sliderInput("pa", "IL-1 weight in synovitis (PA)", 0.05, 0.7, 0.4, 0.05),
      numericInput("ec50gc", "Prednisolone EC50 (ng/mL; higher = GC-resistant)", 90, 10, 1000),
      numericInput("crp0", "CRP untreated (mg/L)", 120, 5, 400),
      numericInput("fer0", "Ferritin untreated (ng/mL)", 4000, 100, 50000),
      numericInput("tmax0", "Peak temperature untreated (°C)", 39.6, 37, 41),
      numericInput("tjc0", "Tender joints untreated", 10, 0, 28),
      numericInput("sjc0", "Swollen joints untreated", 6, 0, 28)
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("Patient profile",
          br(), tableOutput("profile"), tableOutput("summary"),
          p("The archetype sets the phenotype; the sidebar overrides it. Untreated, the model sits at an exact fixed point.")),
        tabPanel("PK",
          plotOutput("pk_mab", height = 320), plotOutput("pk_small", height = 320)),
        tabPanel("PD key indicators",
          plotOutput("pd_sig", height = 320), plotOutput("pd_occ", height = 320)),
        tabPanel("Clinical endpoints",
          plotOutput("cl_fever", height = 280), plotOutput("cl_joint", height = 280), plotOutput("cl_sys", height = 280)),
        tabPanel("Scenario comparison",
          br(), selectInput("cmp_pat", "Patient for the comparison", c("systemic", "articular", "mas_risk")),
          actionButton("run_cmp", "Run the 9 scenarios"), br(), br(),
          plotOutput("cmp_crp", height = 320), plotOutput("cmp_fer", height = 320), tableOutput("cmp_tab")),
        tabPanel("Biomarkers",
          plotOutput("bm_lab", height = 320), plotOutput("bm_cyt", height = 320), plotOutput("bm_heme", height = 320)),
        tabPanel("MAS",
          plotOutput("mas_h", height = 300), plotOutput("mas_lab", height = 300), tableOutput("mas_tab")),
        tabPanel("Virtual trial",
          br(), fluidRow(
            column(4, selectInput("vt_trial", "Population", c("CONSIDER-like (articular, AOSD)" = "consider",
                                                               "Kaneko-like (GC-refractory AOSD)" = "kaneko"))),
            column(4, selectInput("vt_drug", "Study drug", c("Canakinumab 4 mg/kg q4w" = "can",
                                                              "Tocilizumab 8 mg/kg q2w" = "tcz",
                                                              "Anakinra 100 mg/day" = "ana"))),
            column(4, numericInput("vt_n", "Patients per arm", 80, 20, 300))),
          actionButton("run_vt", "Run virtual trial"), br(), br(),
          tableOutput("vt_tab"), plotOutput("vt_plot", height = 320)),
        tabPanel("Validation",
          br(), p("Calibration and prediction targets from aosd_validate() (aosd_calibration.csv)."),
          tableOutput("val_sum"), tableOutput("val_tab"))
      )
    )
  )
)

server <- function(input, output, session) {
  sim <- reactive({
    out <- aosd_run(mod, build_par(input), build_reg(input), weeks = input$weeks, delta = 4)
    out
  })

  output$profile <- renderTable({
    p <- build_par(input)
    data.frame(Item = c("Archetype", "Weight (kg)", "IL-1 share of innate activation", "IL-1 share of IL-6",
                        "Prednisolone EC50 (ng/mL)", "Untreated CRP / ferritin", "Untreated Tmax / TJC / SJC"),
               Value = c(input$patient, p$WT, p$C1, p$A6, p$EC50GC, paste(p$CRP0, "/", p$FER0),
                         paste(p$TMAX0, "/", p$TJC0, "/", p$SJC0)))
  })
  output$summary <- renderTable({
    o <- sim(); e <- o[nrow(o), ]; w2 <- o[which.min(abs(o$week - 2)), ]
    data.frame(Output = c("Peak temperature week 2 / end (°C)", "CRP week 2 / end (mg/L)", "Ferritin end (ng/mL)",
                          "Swollen joints end", "Systemic score end (0-12)", "Days meeting 2016 MAS criteria"),
               Value = c(sprintf("%.1f / %.1f", w2$TMAX, e$TMAX), sprintf("%.0f / %.1f", w2$CRP, e$CRP),
                         sprintf("%.0f", e$FER), sprintf("%.1f", e$SJC), sprintf("%.1f", e$SYSSCORE),
                         sprintf("%.0f", sum(o$MAS16) * 4 / 24)))
  })

  output$pk_mab <- renderPlot({
    o <- sim()
    lineplot(o, c("CCAN", "CTCZ", "CEMA"), c("Canakinumab", "Tocilizumab", "Emapalumab"), "mg/L",
             title = "Monoclonal antibodies (serum)")
  })
  output$pk_small <- renderPlot({
    o <- sim(); o$CANA_ng <- o$CANA * 1000
    validate(need(max(o$CPRED, o$CANA_ng, o$CTOF) > 0.1, "No prednisolone, anakinra or tofacitinib in this regimen."))
    for (v in c("CPRED", "CANA_ng", "CTOF")) o[[v]][o[[v]] < 0.1] <- NA
    lineplot(o, c("CPRED", "CANA_ng", "CTOF"), c("Prednisolone", "Anakinra", "Tofacitinib"), "ng/mL",
             title = "Small molecules and anakinra (plasma)", log = TRUE) + coord_cartesian(ylim = c(0.1, NA))
  })
  output$pd_sig <- renderPlot({
    o <- sim()
    lineplot(o, c("MAC", "S1", "S6", "SGt", "FREE18"),
             c("Innate activation", "IL-1R signalling", "IL-6R signalling", "IFN-γ signalling", "Free IL-18"),
             "Relative to untreated active disease (= 1)", hl = 1, title = "Signalling network")
  })
  output$pd_occ <- renderPlot({
    o <- sim(); o$FB <- 1 - o$FU_IL1
    lineplot(o, c("E_GC", "OCC_A", "FB", "OCC_T", "E_JAK", "E_EMA"),
             c("GC effect", "IL-1R block (anakinra)", "IL-1β bound (canakinumab)", "IL-6R block (TCZ)",
               "JAK inhibition", "IFN-γ neutralised"), "Fraction", title = "Target engagement")
  })
  output$cl_fever <- renderPlot({
    lineplot(sim(), "TMAX", "Daily peak temperature", "°C", hl = c(38, 37.5), title = "Fever")
  })
  output$cl_joint <- renderPlot({
    lineplot(sim(), c("TJC", "SJC"), c("Tender joints", "Swollen joints"), "Count (28)", title = "Arthritis")
  })
  output$cl_sys <- renderPlot({
    lineplot(sim(), c("SYSSCORE"), c("Pouchot systemic score"), "Score (0-12)", hl = 7,
             title = "Systemic score (≥7 = poor prognosis)")
  })

  cmp <- eventReactive(input$run_cmp, {
    do.call(rbind, lapply(names(AOSD_SCENARIOS), function(k) {
      pat <- if (grepl("^mas", k)) "mas_risk" else input$cmp_pat
      aosd_scenario(mod, k, patient = pat, weeks = 12, delta = 12)
    }))
  })
  output$cmp_crp <- renderPlot({
    d <- cmp(); ggplot(d, aes(week, CRP, colour = label)) + geom_line(linewidth = 0.8) +
      scale_colour_manual(values = PAL, name = NULL) + labs(x = "Week", y = "CRP (mg/L)") + THEME +
      guides(colour = guide_legend(ncol = 2))
  })
  output$cmp_fer <- renderPlot({
    d <- cmp(); ggplot(d, aes(week, FER, colour = label)) + geom_line(linewidth = 0.8) + scale_y_log10() +
      scale_colour_manual(values = PAL, name = NULL) + labs(x = "Week", y = "Ferritin (ng/mL)") + THEME +
      guides(colour = guide_legend(ncol = 2))
  })
  output$cmp_tab <- renderTable({
    d <- cmp()
    do.call(rbind, lapply(split(d, d$scenario), function(o) {
      e <- o[nrow(o), ]
      data.frame(Scenario = e$label, `Tmax end` = round(e$TMAX, 1), `CRP end` = round(e$CRP, 1),
                 `Ferritin end` = round(e$FER), `SJC end` = round(e$SJC, 1), `MAS days` = round(sum(o$MAS16) / 2),
                 check.names = FALSE)
    }))
  })

  output$bm_lab <- renderPlot({
    lineplot(sim(), c("CRP", "FER"), c("CRP (mg/L)", "Ferritin (ng/mL)"), "Concentration", log = TRUE,
             hl = c(10, 684), title = "CRP and ferritin (684 ng/mL = MAS-2016 ferritin threshold)")
  })
  output$bm_cyt <- renderPlot({
    lineplot(sim(), c("IL18_pg", "IL6_pg", "CXCL9_pg"), c("Total IL-18", "Serum IL-6", "CXCL9"), "pg/mL",
             log = TRUE, title = "Cytokines (serum IL-6 rises on tocilizumab)")
  })
  output$bm_heme <- renderPlot({
    o <- sim(); o$FIB10 <- o$FIB * 10
    lineplot(o, c("WBC", "PLT", "FIB10", "AST", "TG"),
             c("WBC (10^9/L)", "Platelets (10^9/L)", "Fibrinogen (x10 g/L)", "AST (U/L)", "Triglycerides (mg/dL)"),
             "Value", log = TRUE, title = "Haematology and chemistry")
  })

  output$mas_h <- renderPlot({
    lineplot(sim(), c("H", "MAS16"), c("Haemophagocytic switch H", "2016 MAS criteria met"), "Fraction / flag",
             title = "MAS state")
  })
  output$mas_lab <- renderPlot({
    o <- sim(); o$FIB100 <- o$FIB * 100
    lineplot(o, c("PLT", "AST", "TG", "FIB100"), c("Platelets", "AST", "Triglycerides", "Fibrinogen (mg/dL)"),
             "Value", hl = c(181, 48, 156, 360), log = TRUE, title = "MAS-2016 laboratory items (dashed: cut-offs)")
  })
  output$mas_tab <- renderTable({
    o <- sim(); i <- which.max(o$H)
    data.frame(Item = c("Peak H", "Week of peak", "Ferritin at peak", "Platelets at peak", "Days with MAS criteria"),
               Value = c(round(o$H[i], 2), round(o$week[i], 1), round(o$FER[i]), round(o$PLT[i]),
                         round(sum(o$MAS16) * 4 / 24)))
  })

  vt <- eventReactive(input$run_vt, {
    trial <- input$vt_trial
    reg <- switch(input$vt_drug, can = list(can = 4), tcz = list(tcz = 8), ana = list(ana = 100))
    bg <- if (trial == "consider") 7.5 else 25
    PRE <- 8
    k <- names(reg)[1]; reg$start <- setNames(list(PRE * HPW), k); reg$pred <- bg
    withProgress(message = "Simulating virtual trial", value = 0.3, {
      vp <- aosd_vpop(input$vt_n * 5, trial, 101)
      obs <- PRE * HPW + c(0, 4, 8, 12) * HPW
      a <- aosd_trial(mod, vp, reg, PRE + 12, obs_h = obs)
      p <- aosd_trial(mod, vp, list(pred = bg), PRE + 12, obs_h = obs)
      ba <- aosd_assess(a[a$time == obs[1], ], vp, 5)
      inc <- if (trial == "consider") ba$TJC >= 4 & ba$SJC >= 4 else (ba$TMAX >= 38 | ba$CRP >= 20) & ba$SYS >= 2
      ids <- ba$ID[inc][seq_len(min(sum(inc), input$vt_n))]
      res <- do.call(rbind, lapply(2:4, function(j) {
        va <- aosd_assess(a[a$time == obs[j], ], vp, 10 + j); vpb <- aosd_assess(p[p$time == obs[j], ], vp, 20 + j)
        sel <- ba$ID %in% ids
        data.frame(week = c(4, 8, 12)[j - 1], arm = c("Study drug", "Placebo + background GC"),
                   ACR30 = 100 * c(mean(acr_resp(ba[sel, ], va[sel, ], 0.3)), mean(acr_resp(ba[sel, ], vpb[sel, ], 0.3))),
                   ACR50 = 100 * c(mean(acr_resp(ba[sel, ], va[sel, ], 0.5)), mean(acr_resp(ba[sel, ], vpb[sel, ], 0.5))),
                   ACR70 = 100 * c(mean(acr_resp(ba[sel, ], va[sel, ], 0.7)), mean(acr_resp(ba[sel, ], vpb[sel, ], 0.7))))
      }))
      attr(res, "n") <- length(ids)
      res
    })
  })
  output$vt_tab <- renderTable({ r <- vt(); r$n_per_arm <- attr(r, "n"); r }, digits = 1)
  output$vt_plot <- renderPlot({
    r <- vt(); d <- rbind(data.frame(week = r$week, arm = r$arm, crit = "ACR30", v = r$ACR30),
                          data.frame(week = r$week, arm = r$arm, crit = "ACR50", v = r$ACR50),
                          data.frame(week = r$week, arm = r$arm, crit = "ACR70", v = r$ACR70))
    ggplot(d, aes(week, v, colour = arm)) + geom_line(linewidth = 0.8) + geom_point() + facet_wrap(~crit) +
      scale_colour_manual(values = PAL[1:2], name = NULL) + labs(x = "Week", y = "Responders (%)") + THEME
  })

  cal <- reactive({ if (file.exists(CAL_FILE)) read.csv(CAL_FILE) else NULL })
  output$val_sum <- renderTable({
    d <- cal(); if (is.null(d)) return(data.frame(Note = "Run aosd_validate() to create aosd_calibration.csv"))
    data.frame(Group = names(table(d$group)), Targets = as.integer(table(d$group)),
               Within = as.integer(tapply(d$within, d$group, sum)))
  })
  output$val_tab <- renderTable({ d <- cal(); if (is.null(d)) return(NULL); d })
}

shinyApp(ui, server)
