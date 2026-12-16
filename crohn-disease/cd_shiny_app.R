## =============================================================================
## Crohn's Disease QSP model — Shiny dashboard (v2, 2026-12-16)
## =============================================================================
## The app does not carry its own copy of the model: it sources
## cd_mrgsolve_model.R, so the dashboard and the published model cannot drift
## apart. (The v1 app embedded a second copy of the v1 model with the same
## duplicated $CMT/$INIT blocks, so it could not compile either.)
##
##   shiny::runApp("cd_shiny_app.R")      # from the crohn-disease/ directory
## =============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(shinydashboard)
  library(mrgsolve)
  library(plotly)
  library(DT)
})

assign("CD_SOURCE_ONLY", TRUE, envir = globalenv())
.cd_dir <- if (nzchar(Sys.getenv("CD_DIR"))) Sys.getenv("CD_DIR") else "."
source(file.path(.cd_dir, "cd_mrgsolve_model.R"))

SNAMES <- names(cd_scenarios(364))
PAL <- setNames(c("#616161", "#8D6E63", "#6D4C41", "#C62828", "#1565C0", "#6A1B9A",
                  "#00838F", "#2E7D32", "#EF6C00", "#F9A825"), SNAMES)

line_plot <- function(df, ys, labels, ytitle, title, hline = NULL, cols = NULL) {
  p <- plot_ly()
  for (i in seq_along(ys))
    p <- add_trace(p, x = df$time / 7, y = df[[ys[i]]], type = "scatter", mode = "lines",
                   name = labels[i], line = list(width = 2, color = if (!is.null(cols)) cols[i]))
  if (!is.null(hline))
    p <- layout(p, shapes = list(list(type = "line", xref = "paper", x0 = 0, x1 = 1,
                                      y0 = hline, y1 = hline, line = list(dash = "dot", color = "#9E9E9E"))))
  layout(p, title = list(text = title, font = list(size = 13)),
         xaxis = list(title = "Week"), yaxis = list(title = ytitle),
         legend = list(orientation = "h", y = -0.2), margin = list(t = 40))
}

multi_plot <- function(df, y, ytitle, title, hline = NULL) {
  p <- plot_ly()
  for (s in unique(df$Scenario)) {
    d <- df[df$Scenario == s, ]
    p <- add_trace(p, x = d$time / 7, y = d[[y]], type = "scatter", mode = "lines",
                   name = s, line = list(color = PAL[[s]], width = 2))
  }
  if (!is.null(hline))
    p <- layout(p, shapes = list(list(type = "line", xref = "paper", x0 = 0, x1 = 1,
                                      y0 = hline, y1 = hline, line = list(dash = "dot", color = "#9E9E9E"))))
  layout(p, title = list(text = title, font = list(size = 13)), xaxis = list(title = "Week"),
         yaxis = list(title = ytitle), legend = list(orientation = "h", y = -0.25, font = list(size = 9)),
         margin = list(t = 40, b = 110))
}

## ---------------------------------------------------------------------------
ui <- dashboardPage(
  skin = "red",
  dashboardHeader(title = "Crohn's disease QSP v2"),
  dashboardSidebar(
    sidebarMenu(id = "tabs",
      menuItem("Patient profile",    tabName = "patient", icon = icon("user")),
      menuItem("Pharmacokinetics",   tabName = "pk",      icon = icon("syringe")),
      menuItem("Immune network (PD)",tabName = "pd",      icon = icon("project-diagram")),
      menuItem("Clinical endpoints", tabName = "clin",    icon = icon("notes-medical")),
      menuItem("Scenario comparison",tabName = "comp",    icon = icon("balance-scale")),
      menuItem("Biomarkers",         tabName = "bio",     icon = icon("vial")),
      menuItem("Virtual trials",     tabName = "trial",   icon = icon("users")),
      menuItem("About",              tabName = "about",   icon = icon("info-circle"))
    ),
    selectInput("scen", "Treatment scenario", SNAMES, selected = "Infliximab 5 mg/kg q8w"),
    checkboxInput("add_aza", "Add azathioprine 2.5 mg/kg", FALSE),
    sliderInput("weeks", "Horizon (weeks)", 12, 104, 52, step = 4),
    sliderInput("ifx_dose", "Infliximab dose (mg/kg)", 5, 10, 5, step = 5),
    sliderInput("ifx_int", "Infliximab interval (weeks)", 4, 8, 8, step = 2)
  ),
  dashboardBody(
    tabItems(
      tabItem("patient",
        fluidRow(
          box(width = 4, title = "Disease phenotype", status = "danger",
              sliderInput("WT", "TNF share of injury (WT)", 0.05, 0.95, 0.40, 0.05),
              sliderInput("W23", "IL-12/23 share (W23)", 0.1, 0.95, 0.80, 0.05),
              sliderInput("FHOME", "a4b7-homing share of effector T cells", 0.1, 0.9, 0.55, 0.05),
              sliderInput("IMM", "Immunogenicity to infliximab (IMM)", 0, 5, 0.25, 0.05)),
          box(width = 4, title = "Baseline observables", status = "danger",
              sliderInput("CDAI0", "Untreated CDAI", 200, 480, 300, 10),
              sliderInput("CDAIF", "Functional CDAI floor", 40, 160, 85, 5),
              sliderInput("SES0", "Untreated SES-CD", 3, 30, 12, 1),
              sliderInput("CRP0", "Untreated CRP (mg/L)", 2, 80, 15, 1),
              sliderInput("FC0", "Untreated calprotectin (ug/g)", 200, 3000, 900, 50)),
          box(width = 4, title = "Summary at end of horizon", status = "danger",
              tableOutput("summary"),
              p("Remission: CDAI < 150. Endoscopic remission proxy: SES-CD <= 2.",
                style = "font-size: 12px; color: #666"))
        )),
      tabItem("pk",
        fluidRow(box(width = 6, plotlyOutput("pk_mab")), box(width = 6, plotlyOutput("pk_small"))),
        fluidRow(box(width = 6, plotlyOutput("pk_target")), box(width = 6, plotlyOutput("pk_ati")))),
      tabItem("pd",
        fluidRow(box(width = 6, plotlyOutput("pd_cyt")), box(width = 6, plotlyOutput("pd_tcell"))),
        fluidRow(box(width = 6, plotlyOutput("pd_innate")), box(width = 6, plotlyOutput("pd_ulc")))),
      tabItem("clin",
        fluidRow(box(width = 6, plotlyOutput("cl_cdai")), box(width = 6, plotlyOutput("cl_ses"))),
        fluidRow(box(width = 12, DTOutput("cl_table")))),
      tabItem("comp",
        fluidRow(box(width = 6, plotlyOutput("cmp_cdai")), box(width = 6, plotlyOutput("cmp_ses"))),
        fluidRow(box(width = 12, DTOutput("cmp_table")))),
      tabItem("bio",
        fluidRow(box(width = 6, plotlyOutput("bio_crp")), box(width = 6, plotlyOutput("bio_fc"))),
        fluidRow(box(width = 6, plotlyOutput("bio_alb")), box(width = 6, plotlyOutput("bio_hgb")))),
      tabItem("trial",
        fluidRow(box(width = 4, status = "danger", title = "Virtual trial",
                     selectInput("tr_pop", "Population", c("Biologic-naive" = "naive",
                                 "Anti-TNF failure" = "tnf_ir", "Mixed" = "mixed")),
                     selectInput("tr_day", "Endpoint week", c(4, 6, 8, 12, 26, 52), selected = 8),
                     sliderInput("tr_n", "Virtual patients", 100, 800, 300, 100),
                     actionButton("tr_go", "Run trial", icon = icon("play")),
                     p("Enrolment: screening CDAI 220-450; CDAI measured with SD 40; ",
                       "placebo expectation effect ~ Beta(0.9, 2.1).", style = "font-size: 12px; color: #666")),
                 box(width = 8, plotlyOutput("tr_plot"), DTOutput("tr_table")))),
      tabItem("about",
        box(width = 12, title = "Model", status = "danger",
            HTML(paste0(
              "<p>28-state ODE model (time in days). Drug PK: infliximab (2-cpt, albumin- and ",
              "ATI-dependent clearance), adalimumab and ustekinumab (SC depot), vedolizumab ",
              "(2-cpt with saturable elimination), upadacitinib and prednisolone (daily-average PK), ",
              "azathioprine to RBC 6-TGN. Disease: antigen translocation, myeloid activation, TNF, ",
              "IL-12/23 p40, IL-6, mucosal Th1/Th17/Treg, neutrophils, ulcer burden (SES-CD), ",
              "symptom state (CDAI), CRP, faecal calprotectin, albumin and haemoglobin.</p>",
              "<p>The untreated network is an exact fixed point for any phenotype. Calibration and ",
              "the recorded misses are in <code>cd_validation_report.md</code>; ",
              "<code>Rscript cd_validation_check.R</code> reproduces every number.</p>",
              "<p>Educational and research use only. Not for clinical decisions.</p>"))))
    )
  )
)

## ---------------------------------------------------------------------------
server <- function(input, output, session) {

  pars <- reactive(list(WT = input$WT, W23 = input$W23, FHOME = input$FHOME, IMM = input$IMM,
                        CDAI0 = input$CDAI0, CDAIF = input$CDAIF, ULC0 = input$SES0 / 40,
                        CRP0 = input$CRP0, FC0 = input$FC0))

  events_for <- function(name, days) {
    ev <- cd_scenarios(days)[[name]]
    if (grepl("^Infliximab", name)) {
      t <- c(0, 14, 42, .sq(42 + 7 * input$ifx_int, days, 7 * input$ifx_int))
      amt <- input$ifx_dose * 70
      ev <- .evdf(t, amt, "IFX1", rate = amt * 12)
      if (grepl("azathioprine", name)) ev <- cd_combine(ev, cd_reg$aza(days))
    }
    if (isTRUE(input$add_aza) && !grepl("zathioprine", name)) ev <- cd_combine(ev, cd_reg$aza(days))
    ev
  }

  sim <- reactive({
    days <- input$weeks * 7
    cd_run(events_for(input$scen, days), pars(), end = days)
  })

  sim_all <- reactive({
    days <- input$weeks * 7
    do.call(rbind, lapply(SNAMES, function(s) {
      d <- cd_run(events_for(s, days), pars(), end = days, delta = 2); d$Scenario <- s; d
    }))
  })

  last <- function(d, v) tail(d[[v]], 1)

  output$summary <- renderTable({
    d <- sim()
    data.frame(Measure = c("CDAI", "SES-CD", "CRP (mg/L)", "Calprotectin (ug/g)",
                           "Albumin (g/dL)", "Haemoglobin (g/dL)", "Clinical remission",
                           "Endoscopic remission (SES-CD <= 2)"),
               Baseline = c(sprintf("%.0f", d$CDAI[1]), sprintf("%.1f", d$SESCD[1]),
                            sprintf("%.1f", d$CRP[1]), sprintf("%.0f", d$FC[1]),
                            sprintf("%.2f", d$ALB[1]), sprintf("%.1f", d$HGB[1]), "no", "no"),
               End = c(sprintf("%.0f", last(d, "CDAI")), sprintf("%.1f", last(d, "SESCD")),
                       sprintf("%.1f", last(d, "CRP")), sprintf("%.0f", last(d, "FC")),
                       sprintf("%.2f", last(d, "ALB")), sprintf("%.1f", last(d, "HGB")),
                       ifelse(last(d, "CDAI") < 150, "yes", "no"),
                       ifelse(last(d, "SESCD") <= 2, "yes", "no")))
  })

  ## PK
  output$pk_mab <- renderPlotly(line_plot(sim(), c("C_IFX", "C_ADA", "C_UST", "C_VDZ"),
    c("Infliximab", "Adalimumab", "Ustekinumab", "Vedolizumab"), "ug/mL", "Monoclonal antibodies (serum)",
    cols = c("#C62828", "#6A1B9A", "#00838F", "#2E7D32")))
  output$pk_small <- renderPlotly(line_plot(sim(), c("C_UPA", "TGN"),
    c("Upadacitinib (ng/mL)", "6-TGN (pmol/8e8 RBC)"), "concentration", "Small molecules",
    cols = c("#EF6C00", "#6D4C41")))
  output$pk_target <- renderPlotly({
    d <- sim(); d$TNFneut <- 1 - d$TNF_FREE / pmax(d$TNF, 1e-9)
    line_plot(d, c("TNFneut", "VDZ_RO"), c("TNF neutralised (fraction)", "a4b7 homing blocked"),
              "fraction", "Target engagement", cols = c("#C62828", "#2E7D32"))
  })
  output$pk_ati <- renderPlotly(line_plot(sim(), c("ATI"), c("ATI titre"), "a.u. (positive > 1)",
    "Antibodies to infliximab", hline = 1, cols = "#424242"))

  ## PD
  output$pd_cyt <- renderPlotly(line_plot(sim(), c("TNF_FREE", "P40", "IL6"),
    c("Free TNF", "IL-12/23 p40 (total)", "IL-6"), "relative to untreated", "Cytokines", hline = 1))
  output$pd_tcell <- renderPlotly(line_plot(sim(), c("TH1", "TH17", "TREG"),
    c("Th1", "Th17", "Treg"), "relative to untreated", "Mucosal T cells", hline = 1))
  output$pd_innate <- renderPlotly(line_plot(sim(), c("BAC", "APC", "NEUT"),
    c("Antigen translocation", "Activated myeloid cells", "Neutrophils"), "relative to untreated",
    "Innate arm", hline = 1))
  output$pd_ulc <- renderPlotly(line_plot(sim(), c("SESCD"), c("SES-CD"), "points",
    "Ulcer burden (SES-CD = 40 x ulcer fraction)", hline = 2, cols = "#BF360C"))

  ## Clinical
  output$cl_cdai <- renderPlotly(line_plot(sim(), c("CDAI"), c("CDAI"), "CDAI",
    "Crohn's Disease Activity Index", hline = 150, cols = "#C62828"))
  output$cl_ses <- renderPlotly(line_plot(sim(), c("HBI"), c("HBI (approx.)"), "HBI",
    "Harvey-Bradshaw Index (approximate, CDAI/30)", hline = 5, cols = "#AD1457"))
  output$cl_table <- renderDT({
    d <- sim(); w <- d[d$time %in% c(0, 14, 42, 56, 84, 182, 364, 728), ]
    datatable(data.frame(Week = w$time / 7, CDAI = round(w$CDAI), SES_CD = round(w$SESCD, 1),
                         Remission = ifelse(w$CDAI < 150, "yes", "no"),
                         CRP = round(w$CRP, 1), Calprotectin = round(w$FC)),
              options = list(dom = "t", pageLength = 10), rownames = FALSE)
  })

  ## Comparison
  output$cmp_cdai <- renderPlotly(multi_plot(sim_all(), "CDAI", "CDAI", "CDAI by scenario", 150))
  output$cmp_ses <- renderPlotly(multi_plot(sim_all(), "SESCD", "SES-CD", "SES-CD by scenario", 2))
  output$cmp_table <- renderDT({
    d <- sim_all(); e <- d[d$time == max(d$time), ]
    datatable(data.frame(Scenario = e$Scenario, CDAI = round(e$CDAI), SES_CD = round(e$SESCD, 1),
                         CRP = round(e$CRP, 1), Calprotectin = round(e$FC),
                         Albumin = round(e$ALB, 2), Hb = round(e$HGB, 1),
                         Remission = ifelse(e$CDAI < 150, "yes", "no")),
              options = list(dom = "t", pageLength = 12), rownames = FALSE)
  })

  ## Biomarkers
  output$bio_crp <- renderPlotly(line_plot(sim(), "CRP", "CRP", "mg/L", "C-reactive protein", 5, "#E65100"))
  output$bio_fc  <- renderPlotly(line_plot(sim(), "FC", "Calprotectin", "ug/g", "Faecal calprotectin", 250, "#4E342E"))
  output$bio_alb <- renderPlotly(line_plot(sim(), "ALB", "Albumin", "g/dL", "Serum albumin (drives mAb clearance)", 3.5, "#1565C0"))
  output$bio_hgb <- renderPlotly(line_plot(sim(), "HGB", "Haemoglobin", "g/dL", "Haemoglobin (IL-6 / hepcidin)", 12, "#B71C1C"))

  ## Virtual trial
  trial <- eventReactive(input$tr_go, {
    day <- as.numeric(input$tr_day) * 7
    e <- cd_enrol(cd_vpop(input$tr_n, input$tr_pop, 101), 102)
    arms <- c("No treatment", "Infliximab 5 mg/kg q8w", "Adalimumab 160/80/40 q2w",
              "Ustekinumab IV -> 90 mg q8w", "Vedolizumab 300 mg q8w", "Upadacitinib 45 -> 30 mg",
              "Infliximab + azathioprine")
    sc <- cd_scenarios(max(day, 1))
    r <- t(sapply(arms, function(a) cd_endpoints(cd_sim_pop(e$pop, sc[[a]], c(0, day)), day, e$base)))
    data.frame(Arm = ifelse(arms == "No treatment", "Placebo", arms),
               Remission = round(100 * r[, "remission"], 1), CR100 = round(100 * r[, "cr100"], 1),
               Endo_response = round(100 * r[, "endo_resp"], 1), row.names = NULL)
  }, ignoreNULL = FALSE)
  output$tr_plot <- renderPlotly({
    d <- trial()
    plot_ly(d, x = ~Arm, y = ~Remission, type = "bar", name = "Remission (CDAI < 150)",
            marker = list(color = "#C62828")) |>
      add_trace(y = ~CR100, name = "CR-100", marker = list(color = "#EF9A9A")) |>
      layout(barmode = "group", yaxis = list(title = "% of patients"), xaxis = list(title = ""),
             title = list(text = "Simulated trial", font = list(size = 13)))
  })
  output$tr_table <- renderDT(datatable(trial(), options = list(dom = "t"), rownames = FALSE))
}

shinyApp(ui, server)
