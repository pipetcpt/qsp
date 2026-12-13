# =============================================================================
#  Breast cancer QSP v2.0 — Shiny app (sources bc_mrgsolve_model.R)
#  Run from breast-cancer/:  shiny::runApp("bc_shiny_app.R")  or  Rscript -e 'shiny::runApp("bc_shiny_app.R")'
#  Needs: shiny, ggplot2, mrgsolve.
# =============================================================================
library(shiny)
library(ggplot2)
local({
  here <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) ".")
  f <- if (file.exists("bc_mrgsolve_model.R")) "bc_mrgsolve_model.R" else file.path(here, "bc_mrgsolve_model.R")
  source(f, local = globalenv())
})

pops <- c("HR+/HER2- (endocrine-sensitive)" = "HR", "HER2+" = "HER2", "TNBC, germline BRCA" = "BRCA",
          "TNBC, PD-L1+ (immunotherapy)" = "TNBC", "Early TNBC (neoadjuvant)" = "EARLY")
scan_of <- c(HR = 84, HER2 = 63, BRCA = 42, TNBC = 63, EARLY = 56)
reg_for <- function(pop) { r <- bc_regimens[bc_regimens$pop == pop | bc_regimens$key == "NONE", ]; setNames(r$key, r$label) }
lab_of <- setNames(bc_regimens$label, bc_regimens$key)
th <- theme_bw(base_size = 13)

ui <- fluidPage(
  titlePanel("Breast cancer QSP model v2.0 · 유방암 QSP 모델"),
  sidebarLayout(
    sidebarPanel(width = 3,
      selectInput("pop", "Subtype / population", pops),
      uiOutput("reg_ui"),
      sliderInput("days", "Simulation length (days)", 84, 1825, 730, step = 7),
      tags$hr(), tags$b("Patient (typical values pre-filled)"),
      sliderInput("tvdt", "Untreated volume doubling time (d)", 20, 400, 150),
      sliderInput("fr", "Initial resistant fraction", 0, 0.5, 0.03, step = 0.005),
      sliderInput("endo", "Endocrine dependence ENDO (HR+)", 0, 1, 0.7, step = 0.05),
      sliderInput("hdep", "HER2 dependence HDEP (HER2+)", 0, 1, 0.5, step = 0.05),
      sliderInput("imm", "Immune potential IMM (TNBC)", 0, 3, 1, step = 0.1),
      sliderInput("sld0", "Baseline SLD (mm)", 10, 200, 60),
      sliderInput("anc0", "Baseline ANC (1e9/L)", 1.5, 9, 4.5, step = 0.1),
      tags$hr(), tags$b("Virtual trial"),
      numericInput("ntr", "Patients per arm", 150, 20, 600, 10),
      numericInput("seed", "Seed", 2026),
      actionButton("go", "Run virtual trial")
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("1 Patient profile", br(), tableOutput("ptab"), plotOutput("p_sld0", height = 320)),
        tabPanel("2 Pharmacokinetics", br(), plotOutput("p_pk", height = 520), tableOutput("pk_tab")),
        tabPanel("3 PD drivers", br(), plotOutput("p_pd", height = 520)),
        tabPanel("4 Tumour response", br(), plotOutput("p_tum", height = 420), tableOutput("tum_tab")),
        tabPanel("5 Clinical endpoints", br(), p("Virtual trial of the selected regimen vs its comparator (Run virtual trial)."),
                 plotOutput("p_km", height = 380), plotOutput("p_wf", height = 300), tableOutput("trial_tab")),
        tabPanel("6 Scenario comparison", br(), plotOutput("p_cmp", height = 420), tableOutput("cmp_tab")),
        tabPanel("7 Biomarkers & toxicity", br(), plotOutput("p_bio", height = 560)),
        tabPanel("8 Calibration", br(), p("Validation checks from bc_validation.R (bc_calibration.csv)."), tableOutput("cal_tab"))
      )
    )
  )
)

server <- function(input, output, session) {
  output$reg_ui <- renderUI({
    r <- reg_for(input$pop); sel <- switch(input$pop, HR = "PAL_LET", HER2 = "P_T_D", BRCA = "OLA", TNBC = "PEM", EARLY = "KN522_PCT")
    selectInput("reg", "Regimen", r, selected = sel)
  })
  observeEvent(input$pop, {
    v <- switch(input$pop, HR = 150, HER2 = 100, 60)
    updateSliderInput(session, "tvdt", value = v)
    updateSliderInput(session, "fr", value = switch(input$pop, HR = round(bc_fit$FRHR, 3), HER2 = round(bc_fit$FRH, 3), EARLY = 0, round(bc_fit$FRT, 3)))
    updateSliderInput(session, "sld0", value = if (input$pop == "EARLY") 30 else 60)
  })
  patient <- reactive({
    pop <- input$pop; p <- bc_typical(pop)
    p$KG <- log(2) / input$tvdt; p$FR <- max(input$fr, 1e-12); p$SLD0 <- input$sld0; p$CIRC0 <- input$anc0
    if (pop == "HR") p$ENDO <- input$endo
    if (pop == "HER2") p$HDEP <- input$hdep
    if (pop %in% c("BRCA", "TNBC", "EARLY")) { p$IMM <- input$imm; if (pop == "EARLY") p$SCH <- bc_fit$SCH_EARLY }
    p
  })
  reg <- reactive({ shiny::req(input$reg); input$reg })
  sim <- reactive({ bc_run(reg(), patient = patient(), days = input$days, delta = 0.25) })
  sim0 <- reactive({ bc_run("NONE", patient = patient(), days = input$days, delta = 1) })

  output$ptab <- renderTable({
    p <- patient()
    data.frame(Item = c("Population", "Regimen", "Volume doubling time (d)", "Resistant fraction", "ENDO", "HDEP", "IMM",
                        "Baseline SLD (mm)", "Baseline Ki-67 (%)", "Baseline ANC (1e9/L)"),
               Value = c(names(pops)[pops == input$pop], lab_of[reg()], round(log(2) / p$KG), signif(p$FR, 3),
                         p$ENDO %||% 0, p$HDEP %||% 0, p$IMM %||% 0, p$SLD0, p$K670, p$CIRC0))
  })
  output$p_sld0 <- renderPlot({
    d <- rbind(data.frame(time = sim0()$time, SLD = sim0()$SLD, arm = "Untreated"),
               data.frame(time = sim()$time, SLD = sim()$SLD, arm = lab_of[reg()]))
    ggplot(d, aes(time / 30.4375, SLD, colour = arm)) + geom_line(linewidth = 1) + th +
      labs(x = "Months", y = "Sum of longest diameters (mm)", colour = NULL) + theme(legend.position = "bottom")
  })
  output$p_pk <- renderPlot({
    s <- sim(); s <- s[s$time <= min(input$days, 126), ]
    cols <- c(CLET = "Letrozole (ng/mL)", CPAL = "Palbociclib (ng/mL)", CRIB = "Ribociclib (ng/mL)",
              CTRA = "Trastuzumab (ug/mL)", CPER = "Pertuzumab (ug/mL)", CDOC = "Docetaxel (mg/L)",
              CPEM = "Pembrolizumab (ug/mL)", COLA = "Olaparib (ug/mL)")
    keep <- names(cols)[sapply(names(cols), function(k) max(s[[k]]) > 0)]
    validate(need(length(keep) > 0, "No drug with PK in this regimen (K-PD chemotherapy or no treatment)."))
    d <- do.call(rbind, lapply(keep, function(k) data.frame(time = s$time, conc = s[[k]], drug = cols[k])))
    ggplot(d, aes(time, conc)) + geom_line(colour = "#1f5aa6") + facet_wrap(~drug, scales = "free_y") + th +
      labs(x = "Day", y = "Concentration")
  })
  output$pk_tab <- renderTable({
    s <- sim(); w <- s$time > 84 & s$time <= 105
    ks <- c("CLET", "CPAL", "CRIB", "CTRA", "CPER", "CPEM", "COLA")
    ks <- ks[sapply(ks, function(k) max(s[[k]]) > 0)]
    if (!length(ks)) return(data.frame(Note = "no PK drug"))
    data.frame(Drug = ks, Cmax_wk13_15 = sapply(ks, function(k) signif(max(s[[k]][w]), 3)),
               Cmin_wk13_15 = sapply(ks, function(k) signif(min(s[[k]][w]), 3)))
  })
  output$p_pd <- renderPlot({
    s <- sim()
    d <- rbind(data.frame(time = s$time, v = s$E2SUP, k = "E2 suppression (%)"),
               data.frame(time = s$time, v = 100 * s$OCC, k = "CDK4/6 occupancy (%)"),
               data.frame(time = s$time, v = 100 * s$HB, k = "HER2 pathway block (%)"),
               data.frame(time = s$time, v = 100 * s$EPARP, k = "PARP effect (% of max)"),
               data.frame(time = s$time, v = 100 * s$OPD1, k = "PD-1 occupancy (%)"),
               data.frame(time = s$time, v = 100 * s$ESUP, k = "Loss of ER activation (%)"))
    ggplot(d, aes(time, v)) + geom_line(colour = "#7a2a8c") + facet_wrap(~k, ncol = 2) + th + ylim(0, 100) +
      labs(x = "Day", y = "%")
  })
  output$p_tum <- renderPlot({
    s <- sim()
    d <- rbind(data.frame(time = s$time, v = s$TS, clone = "Sensitive"), data.frame(time = s$time, v = s$TR, clone = "Resistant"),
               data.frame(time = s$time, v = s$VTOT, clone = "Total"))
    ggplot(d, aes(time / 30.4375, pmax(v, 1e-6), colour = clone)) + geom_line(linewidth = 1) + scale_y_log10() + th +
      labs(x = "Months", y = "Tumour volume relative to baseline (log)", colour = NULL)
  })
  output$tum_tab <- renderTable({
    s <- sim(); b <- s$SLD[1]; ch <- 100 * (s$SLD - b) / b
    data.frame(`Best SLD change (%)` = round(min(ch), 1), `Day of nadir` = s$time[which.min(s$SLD)],
               `SLD at end (mm)` = round(tail(s$SLD, 1), 1), check.names = FALSE)
  })
  trial <- eventReactive(input$go, {
    pop <- input$pop; key <- reg()
    cmp <- switch(pop, HR = "LET", HER2 = "T_D", BRCA = "TPC", TNBC = "NONE", EARLY = "KN522_CT")
    if (key == cmp) cmp <- "NONE"
    p <- bc_pop(input$ntr, pop, input$seed)
    withProgress(message = "Running virtual trial", value = 0.2, {
      if (pop == "EARLY") {
        pc <- function(k) { o <- bc_sim(k, p, horizon = 175, tgrid = c(0, 175)); o <- o[o$time == 175, ]
          100 * mean(o$VTOT * 1e9 * (pi / 6) * (p$SLD0[o$ID] / 10)^3 < 1) }
        list(early = TRUE, tab = data.frame(Arm = lab_of[c(key, cmp)], pCR = round(c(pc(key), pc(cmp)), 1)))
      } else {
        a <- bc_trial(key, p, scan = scan_of[[pop]]); incProgress(0.4)
        b <- bc_trial(cmp, p, scan = scan_of[[pop]])
        list(early = FALSE, a = a, b = b, key = key, cmp = cmp)
      }
    })
  })
  km_df <- function(r, arm) {
    t <- r$rec$PFS; e <- r$rec$EVENT; o <- order(t); t <- t[o]; e <- e[o]; s <- 1; out <- data.frame(t = 0, S = 1)
    for (u in sort(unique(t[e]))) { s <- s * (1 - sum(t == u & e) / sum(t >= u)); out <- rbind(out, data.frame(t = u, S = s)) }
    out$arm <- arm; out
  }
  output$p_km <- renderPlot({
    tr <- trial(); validate(need(!tr$early, "Early TNBC: see pCR table below."))
    d <- rbind(km_df(tr$a, lab_of[tr$key]), km_df(tr$b, lab_of[tr$cmp]))
    ggplot(d, aes(t / 30.4375, S, colour = arm)) + geom_step(linewidth = 1) + th + ylim(0, 1) +
      labs(x = "Months", y = "Progression-free survival", colour = NULL) + theme(legend.position = "bottom")
  })
  output$p_wf <- renderPlot({
    tr <- trial(); validate(need(!tr$early, ""))
    w <- tr$a$rec[order(-tr$a$rec$BEST), ]; w$i <- seq_len(nrow(w))
    ggplot(w, aes(i, 100 * BEST, fill = ORR)) + geom_col() + geom_hline(yintercept = c(-30, 20), linetype = 2) + th +
      labs(x = "Patient", y = "Best SLD change (%)", fill = "Confirmed response", title = lab_of[tr$key])
  })
  output$trial_tab <- renderTable({
    tr <- trial(); if (tr$early) return(tr$tab)
    data.frame(Arm = lab_of[c(tr$key, tr$cmp)], `Median PFS (mo)` = round(c(tr$a$PFS, tr$b$PFS), 1),
               `ORR (%)` = round(c(tr$a$ORR, tr$b$ORR), 1),
               `PFS HR` = c(round(hr_logrank(tr$a$rec$PFS, tr$a$rec$EVENT, tr$b$rec$PFS, tr$b$rec$EVENT), 2), 1),
               check.names = FALSE)
  })
  cmp_runs <- reactive({
    keys <- setdiff(reg_for(input$pop), character(0))
    do.call(rbind, lapply(keys, function(k) { s <- bc_run(k, patient = patient(), days = input$days, delta = 2)
      data.frame(time = s$time, SLD = s$SLD, ANC = s$ANC, arm = lab_of[k]) }))
  })
  output$p_cmp <- renderPlot({
    ggplot(cmp_runs(), aes(time / 30.4375, SLD, colour = arm)) + geom_line(linewidth = 0.9) + th +
      labs(x = "Months", y = "SLD (mm), same patient", colour = NULL) + theme(legend.position = "bottom") +
      guides(colour = guide_legend(ncol = 1))
  })
  output$cmp_tab <- renderTable({
    d <- cmp_runs(); do.call(rbind, lapply(split(d, d$arm), function(x) {
      b <- x$SLD[1]; data.frame(Arm = x$arm[1], `Best change (%)` = round(100 * (min(x$SLD) - b) / b, 1),
        `SLD at end (mm)` = round(tail(x$SLD, 1), 1), `ANC nadir` = round(min(x$ANC), 2), check.names = FALSE) }))
  })
  output$p_bio <- renderPlot({
    s <- sim()
    d <- rbind(data.frame(time = s$time, v = s$KI67, k = "Ki-67 (%)"), data.frame(time = s$time, v = s$CA153, k = "CA 15-3 (U/mL)"),
               data.frame(time = s$time, v = s$ANC, k = "ANC (1e9/L)"), data.frame(time = s$time, v = s$E2, k = "Plasma E2 (pmol/L)"))
    ggplot(d, aes(time, v)) + geom_line(colour = "#b5462f") + facet_wrap(~k, scales = "free_y", ncol = 2) + th +
      geom_hline(data = data.frame(k = "ANC (1e9/L)", y = c(1, 0.5)), aes(yintercept = y), linetype = 2) + labs(x = "Day", y = NULL)
  })
  output$cal_tab <- renderTable({
    f <- "bc_calibration.csv"; validate(need(file.exists(f), "bc_calibration.csv not found (run bc_validation.R)."))
    read.csv(f)
  })
}
`%||%` <- function(a, b) if (is.null(a)) b else a

shinyApp(ui, server)
