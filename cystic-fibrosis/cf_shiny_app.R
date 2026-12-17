## ============================================================
## Cystic Fibrosis (CF) QSP — interactive Shiny dashboard
## ============================================================
## Version: v2 (2026-12-17 validation rebuild)
##
## The app sources cf_mrgsolve_model.R rather than carrying its
## own copy of the model code.  v1 embedded a second copy, so the
## two drifted apart and both inherited the same compile errors.
##
## Tabs
##   1. Patient profile      - genotype, baseline, trial benchmarks
##   2. Modulator PK         - IVA / ELX / TEZ / LUM concentrations
##   3. CFTR function        - processing, gating, sweat chloride
##   4. Airway biology       - ASL, mucus, clearance, bacteria
##   5. Inflammation         - IL-8, neutrophils, elastase, damage
##   6. Lung function        - ppFEV1 trajectory and exacerbations
##   7. Scenario comparison  - all regimens side by side
##   8. Calibration          - model vs published trial results
##
## Run with:  shiny::runApp("cf_shiny_app.R")
## ============================================================

library(shiny)
library(ggplot2)
library(DT)

## Source the model from the directory this file lives in, so the
## app works whatever the working directory is.
## Candidates, in order: the directory of whichever frame is sourcing this
## file (source() from anywhere), the working directory (shiny::runApp sets
## it to the app directory), and this file's own name if it was given on the
## command line.
.cf_find_model <- function() {
  cands <- character()
  for (i in seq_len(sys.nframe())) {
    f <- tryCatch(sys.frame(i)$ofile, error = function(e) NULL)
    if (!is.null(f) && is.character(f) && nzchar(f))
      cands <- c(cands, dirname(normalizePath(f, mustWork = FALSE)))
  }
  cands <- c(cands, getwd(), file.path(getwd(), "cystic-fibrosis"))
  a <- grep("\\.R$", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(a))
    cands <- c(cands, dirname(normalizePath(sub("^--file=", "", a[1]),
                                            mustWork = FALSE)))
  for (d in unique(cands)) {
    p <- file.path(d, "cf_mrgsolve_model.R")
    if (file.exists(p)) return(p)
  }
  stop("cf_mrgsolve_model.R not found; run the app from the model directory ",
       "or pass its path to shiny::runApp()")
}
source(.cf_find_model(), local = FALSE)

## ------------------------------------------------------------
## Reference data shown in the app
## ------------------------------------------------------------
genotypes <- c("Class I - no CFTR protein" = 1,
               "F508del/F508del" = 2,
               "F508del/minimal function" = 3,
               "G551D/F508del (gating)" = 4,
               "Residual function" = 5)

regimens <- c("No modulator" = "none",
              "Ivacaftor 150 mg q12h" = "IVA",
              "Lumacaftor/ivacaftor (Orkambi)" = "LUMIVA",
              "Tezacaftor/ivacaftor (Symdeko)" = "TEZIVA",
              "Elexacaftor/tezacaftor/ivacaftor (Trikafta)" = "ETI")

trial_table <- data.frame(
  Trial = c("STRIVE (Ramsey 2011 NEJM)",
            "TRAFFIC/TRANSPORT (Wainwright 2015 NEJM)",
            "EVOLVE (Taylor-Cousar 2017 NEJM)",
            "VX-445-102 (Middleton 2019 NEJM)",
            "VX-445-103 (Heijerman 2019 Lancet)",
            "Flume 2012 Chest",
            "Ramsey 1999 NEJM",
            "Fuchs 1994 NEJM",
            "Elkins 2006 NEJM"),
  Regimen = c("Ivacaftor", "Lumacaftor/ivacaftor", "Tezacaftor/ivacaftor",
              "ELX/TEZ/IVA", "ELX/TEZ/IVA vs TEZ/IVA", "Ivacaftor",
              "Inhaled tobramycin", "Dornase alfa", "Hypertonic saline"),
  Genotype = c("G551D/F508del", "F508del/F508del", "F508del/F508del",
               "F508del/minimal function", "F508del/F508del",
               "F508del/F508del", "chronic P. aeruginosa", "any", "any"),
  ppFEV1 = c("+10.6", "+2.6 to +4.0", "+4.0", "+14.3", "+10.0 vs TEZ/IVA",
             "-0.3 (null)", "+10% relative", "+5.8% relative",
             "+3.2% relative"),
  Sweat_Cl = c("-48.1", "-8.6", "-10.1", "-41.8", "-45.1", "-2.9",
               "n/a", "n/a", "n/a"),
  stringsAsFactors = FALSE
)

pk_table <- data.frame(
  Drug = c("Ivacaftor", "Elexacaftor", "Tezacaftor", "Lumacaftor"),
  Dose = c("150 mg q12h (250 mg in Orkambi)", "200 mg qd", "100 mg qd",
           "400 mg q12h"),
  `CL/F (L/h)` = c(14.2, 1.25, 1.12, 2.02),
  `V/F (L)` = c(97.1, 45.0, 22.8, 55.0),
  `t1/2 (h)` = c("~12", "~25", "~14", "~20"),
  Mechanism = c("potentiator - raises channel open probability",
                "type III corrector - NBD1, requires tezacaftor",
                "type I corrector - MSD1 trafficking",
                "type I corrector, strong CYP3A4 inducer"),
  check.names = FALSE, stringsAsFactors = FALSE
)

## ------------------------------------------------------------
## Cached untreated steady states (one 30-year run per genotype)
## ------------------------------------------------------------
.ss_cache <- new.env(parent = emptyenv())
get_ss <- function(geno) {
  key <- as.character(geno)
  if (is.null(.ss_cache[[key]])) {
    .ss_cache[[key]] <- cf_steady_state(cf_mod, geno = as.numeric(geno))
  }
  .ss_cache[[key]]
}

theme_cf <- function() {
  theme_bw(base_size = 13) +
    theme(panel.grid.minor = element_blank(),
          legend.position = "bottom",
          plot.title = element_text(face = "bold"))
}

## ============================================================
## UI
## ============================================================
ui <- fluidPage(
  titlePanel("Cystic Fibrosis QSP Dashboard (v2)"),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      selectInput("geno", "CFTR genotype:", choices = genotypes,
                  selected = 3),
      selectInput("regimen", "CFTR modulator:", choices = regimens,
                  selected = "ETI"),
      sliderInput("lstr", "Established structural ppFEV1 loss (points):",
                  min = 0, max = 35, value = 18, step = 1),
      sliderInput("weeks", "Simulation length (weeks):",
                  min = 4, max = 260, value = 52, step = 4),
      checkboxInput("tobra", "Cycled inhaled tobramycin (28 d on/off)",
                    FALSE),
      checkboxInput("dornase", "Dornase alfa daily", FALSE),
      checkboxInput("hts", "7% hypertonic saline twice daily", FALSE),
      hr(),
      helpText("Every curve is produced by the mrgsolve model in",
               "cf_mrgsolve_model.R. The untreated patient starts at a",
               "genuine fixed point, so anything that moves is a",
               "treatment effect or irreversible structural loss."),
      actionButton("recalc", "Re-run", class = "btn-primary")
    ),
    mainPanel(
      width = 9,
      tabsetPanel(
        id = "tabs",
        tabPanel("Patient profile",
                 h4("Baseline of the simulated patient"),
                 tableOutput("profile"),
                 h4("Trial benchmarks reproduced by the model"),
                 DTOutput("trials")),
        tabPanel("Modulator PK",
                 h4("Steady-state plasma concentrations (last 3 days)"),
                 plotOutput("pk_plot", height = "420px"),
                 h4("Exposure summary"),
                 tableOutput("pk_summary"),
                 h4("Population PK parameters used"),
                 tableOutput("pk_params")),
        tabPanel("CFTR function",
                 fluidRow(
                   column(6, plotOutput("cftr_plot", height = "330px")),
                   column(6, plotOutput("sweat_plot", height = "330px"))),
                 h4("CFTR layer at the end of the simulation"),
                 tableOutput("cftr_table")),
        tabPanel("Airway biology",
                 fluidRow(
                   column(6, plotOutput("asl_plot", height = "320px")),
                   column(6, plotOutput("mucus_plot", height = "320px"))),
                 fluidRow(
                   column(6, plotOutput("mcc_plot", height = "320px")),
                   column(6, plotOutput("pa_plot", height = "320px")))),
        tabPanel("Inflammation",
                 fluidRow(
                   column(6, plotOutput("il8_plot", height = "320px")),
                   column(6, plotOutput("ne_plot", height = "320px"))),
                 fluidRow(
                   column(6, plotOutput("neu_plot", height = "320px")),
                   column(6, plotOutput("dam_plot", height = "320px")))),
        tabPanel("Lung function",
                 plotOutput("fev1_plot", height = "380px"),
                 fluidRow(
                   column(6, plotOutput("exac_plot", height = "300px")),
                   column(6, plotOutput("bmi_plot", height = "300px"))),
                 h4("Endpoints versus the matched untreated patient"),
                 tableOutput("endpoints")),
        tabPanel("Scenario comparison",
                 h4("All modulator regimens, same patient"),
                 plotOutput("sc_fev1", height = "380px"),
                 plotOutput("sc_sweat", height = "320px"),
                 h4("52-week endpoints"),
                 DTOutput("sc_table")),
        tabPanel("Calibration",
                 h4("Model output versus published trial results"),
                 helpText("Computed on demand; the full set takes about",
                          "a minute because it runs every trial arm."),
                 actionButton("runcal", "Run calibration",
                              class = "btn-primary"),
                 br(), br(),
                 DTOutput("cal_table"))
      )
    )
  )
)

## ============================================================
## Server
## ============================================================
server <- function(input, output, session) {

  sim_treated <- eventReactive(
    list(input$recalc, input$geno, input$regimen, input$lstr,
         input$weeks, input$tobra, input$dornase, input$hts),
    {
      days <- input$weeks * 7
      cf_simulate(regimen = input$regimen, geno = as.numeric(input$geno),
                  days = days, lstr = input$lstr,
                  tobra = isTRUE(input$tobra),
                  dornase = isTRUE(input$dornase),
                  hts = isTRUE(input$hts),
                  delta = max(1, round(days / 400)),
                  ss = get_ss(input$geno))
    }, ignoreNULL = FALSE)

  sim_control <- eventReactive(
    list(input$recalc, input$geno, input$lstr, input$weeks),
    {
      days <- input$weeks * 7
      cf_simulate(regimen = "none", geno = as.numeric(input$geno),
                  days = days, lstr = input$lstr,
                  delta = max(1, round(days / 400)),
                  ss = get_ss(input$geno))
    }, ignoreNULL = FALSE)

  ## A short, densely sampled run just for the PK tab.
  sim_pk <- eventReactive(
    list(input$recalc, input$geno, input$regimen),
    {
      cf_simulate(regimen = input$regimen, geno = as.numeric(input$geno),
                  days = 21, lstr = 18, delta = 0.01,
                  ss = get_ss(input$geno))
    }, ignoreNULL = FALSE)

  both <- reactive({
    a <- sim_treated(); b <- sim_control()
    a$arm <- "On treatment"; b$arm <- "Untreated control"
    rbind(a, b)
  })

  line_plot <- function(col, title, ylab, hlines = NULL) {
    d <- both()
    d$y <- d[[col]]
    p <- ggplot(d, aes(x = time / 7, y = y, colour = arm)) +
      geom_line(linewidth = 1.1) +
      scale_colour_manual(values = c("On treatment" = "#2E8B57",
                                     "Untreated control" = "#B22222"),
                          name = NULL) +
      labs(title = title, x = "Weeks", y = ylab) +
      theme_cf()
    if (!is.null(hlines)) {
      for (h in hlines)
        p <- p + geom_hline(yintercept = h, linetype = "dashed",
                            colour = "grey40")
    }
    p
  }

  ## ---- Tab 1: patient profile ------------------------------
  output$profile <- renderTable({
    d <- sim_treated()
    data.frame(
      Quantity = c("Genotype code", "Regimen",
                   "Baseline ppFEV1 (% predicted)",
                   "Baseline sweat chloride (mmol/L)",
                   "Baseline CFTR activity (% of wild type)",
                   "Baseline ASL height (um)",
                   "Baseline mucus solids (%)",
                   "Baseline sputum P. aeruginosa (log10 CFU/mL)",
                   "Baseline free elastase (ug/mL)",
                   "Baseline BMI (kg/m2)"),
      Value = c(as.character(input$geno), input$regimen,
                sprintf("%.1f", d$ppFEV1[1]),
                sprintf("%.1f", d$sweat_Cl[1]),
                sprintf("%.2f", d$CFTR_pct[1]),
                sprintf("%.2f", d$ASL_um[1]),
                sprintf("%.2f", d$mucus_pct[1]),
                sprintf("%.2f", d$logPa[1]),
                sprintf("%.2f", d$NE_ug[1]),
                sprintf("%.1f", d$BMI_val[1])),
      stringsAsFactors = FALSE)
  })

  output$trials <- renderDT({
    datatable(trial_table, options = list(pageLength = 10, dom = "t"),
              rownames = FALSE)
  })

  ## ---- Tab 2: PK -------------------------------------------
  output$pk_plot <- renderPlot({
    d <- sim_pk()
    d <- d[d$time >= max(d$time) - 3, ]
    long <- rbind(
      data.frame(time = d$time, conc = d$IVA_conc, drug = "Ivacaftor"),
      data.frame(time = d$time, conc = d$ELX_conc, drug = "Elexacaftor"),
      data.frame(time = d$time, conc = d$TEZ_conc, drug = "Tezacaftor"),
      data.frame(time = d$time, conc = d$LUM_conc, drug = "Lumacaftor"))
    long <- long[long$drug %in%
                   unique(long$drug[long$conc > 1e-6]), , drop = FALSE]
    if (!nrow(long))
      return(ggplot() + annotate("text", 1, 1,
                                 label = "No modulator given") +
               theme_void())
    ggplot(long, aes(x = (time - min(time)) * 24, y = conc,
                     colour = drug)) +
      geom_line(linewidth = 1.1) +
      labs(title = "Steady-state concentration-time profiles",
           x = "Hours within the last 3 days", y = "Concentration (ug/mL)",
           colour = NULL) +
      theme_cf()
  })

  output$pk_summary <- renderTable({
    s <- cf_pk_summary(sim_pk())
    s <- s[s$Cmax > 1e-6, , drop = FALSE]
    if (!nrow(s)) return(data.frame(Note = "No modulator given"))
    s$Cmax <- round(s$Cmax, 3); s$Cmin <- round(s$Cmin, 3)
    s$Cavg <- round(s$Cavg, 3)
    s
  })

  output$pk_params <- renderTable(pk_table)

  ## ---- Tab 3: CFTR function --------------------------------
  output$cftr_plot <- renderPlot(
    line_plot("CFTR_pct", "In-vivo CFTR activity",
              "% of wild type"))
  output$sweat_plot <- renderPlot(
    line_plot("sweat_Cl", "Sweat chloride", "mmol/L", hlines = c(60, 30)))

  output$cftr_table <- renderTable({
    a <- sim_treated(); b <- sim_control()
    la <- a[nrow(a), ]; lb <- b[nrow(b), ]
    data.frame(
      Quantity = c("Processing efficiency (% of wild type)",
                   "Relative open probability",
                   "CFTR activity (% of wild type)",
                   "Sweat chloride (mmol/L)",
                   "Sweat chloride change vs untreated (mmol/L)"),
      Treated = c(sprintf("%.2f", la$phi_proc), sprintf("%.4f", la$Po_rel),
                  sprintf("%.2f", la$CFTR_pct), sprintf("%.1f", la$sweat_Cl),
                  sprintf("%+.1f", (la$sweat_Cl - a$sweat_Cl[1]) -
                            (lb$sweat_Cl - b$sweat_Cl[1]))),
      Untreated = c(sprintf("%.2f", lb$phi_proc), sprintf("%.4f", lb$Po_rel),
                    sprintf("%.2f", lb$CFTR_pct),
                    sprintf("%.1f", lb$sweat_Cl), "-"),
      stringsAsFactors = FALSE)
  })

  ## ---- Tab 4: airway biology -------------------------------
  output$asl_plot <- renderPlot(
    line_plot("ASL_um", "Airway surface liquid height", "um",
              hlines = 7))
  output$mucus_plot <- renderPlot(
    line_plot("mucus_pct", "Mucus solids", "% solids", hlines = 2))
  output$mcc_plot <- renderPlot(
    line_plot("MCC_rate", "Mucociliary clearance of bacteria", "1/day"))
  output$pa_plot <- renderPlot(
    line_plot("logPa", "Sputum P. aeruginosa", "log10 CFU/mL"))

  ## ---- Tab 5: inflammation ---------------------------------
  output$il8_plot <- renderPlot(
    line_plot("IL8_pg", "Airway IL-8", "pg/mL"))
  output$ne_plot <- renderPlot(
    line_plot("NE_ug", "Free neutrophil elastase", "ug/mL"))
  output$neu_plot <- renderPlot(
    line_plot("burden_ix", "Reversible-obstruction burden index",
              "0-1"))
  output$dam_plot <- renderPlot(
    line_plot("damage_ix", "Structural damage index", "0-10"))

  ## ---- Tab 6: lung function --------------------------------
  output$fev1_plot <- renderPlot(
    line_plot("ppFEV1", "Lung function", "ppFEV1 (% predicted)",
              hlines = c(70, 40)))
  output$exac_plot <- renderPlot(
    line_plot("exac_n", "Cumulative pulmonary exacerbations", "events"))
  output$bmi_plot <- renderPlot(
    line_plot("BMI_val", "Body mass index", "kg/m2"))

  output$endpoints <- renderTable({
    a <- sim_treated(); b <- sim_control()
    la <- a[nrow(a), ]; lb <- b[nrow(b), ]
    d <- function(col) (la[[col]] - a[[col]][1]) - (lb[[col]] - b[[col]][1])
    data.frame(
      Endpoint = c("ppFEV1 (points)", "Sweat chloride (mmol/L)",
                   "BMI (kg/m2)", "CFQ-R respiratory (points)",
                   "Exacerbations over the run",
                   "Exacerbation rate ratio"),
      `Treatment effect` = c(sprintf("%+.2f", d("ppFEV1")),
                             sprintf("%+.2f", d("sweat_Cl")),
                             sprintf("%+.2f", d("BMI_val")),
                             sprintf("%+.2f", d("CFQR_val")),
                             sprintf("%.2f vs %.2f", la$exac_n, lb$exac_n),
                             sprintf("%.2f", la$exac_n /
                                       max(lb$exac_n, 1e-9))),
      check.names = FALSE, stringsAsFactors = FALSE)
  })

  ## ---- Tab 7: scenario comparison --------------------------
  all_regimens <- eventReactive(
    list(input$recalc, input$geno, input$lstr), {
      ss <- get_ss(input$geno)
      do.call(rbind, lapply(names(regimens), function(nm) {
        r <- regimens[[nm]]
        d <- cf_simulate(regimen = r, geno = as.numeric(input$geno),
                         days = 364, lstr = input$lstr, delta = 2, ss = ss)
        d$arm <- nm
        d
      }))
    }, ignoreNULL = FALSE)

  output$sc_fev1 <- renderPlot({
    ggplot(all_regimens(), aes(time / 7, ppFEV1, colour = arm)) +
      geom_line(linewidth = 1.1) +
      labs(title = "ppFEV1 over 52 weeks by regimen", x = "Weeks",
           y = "ppFEV1 (% predicted)", colour = NULL) +
      theme_cf()
  })

  output$sc_sweat <- renderPlot({
    ggplot(all_regimens(), aes(time / 7, sweat_Cl, colour = arm)) +
      geom_line(linewidth = 1.1) +
      geom_hline(yintercept = 60, linetype = "dashed", colour = "grey40") +
      labs(title = "Sweat chloride over 52 weeks by regimen",
           x = "Weeks", y = "mmol/L", colour = NULL) +
      theme_cf()
  })

  output$sc_table <- renderDT({
    d <- all_regimens()
    tab <- do.call(rbind, lapply(split(d, d$arm), function(x) {
      l <- x[nrow(x), ]
      data.frame(Regimen = l$arm,
                 ppFEV1 = round(l$ppFEV1, 1),
                 `d ppFEV1` = round(l$ppFEV1 - x$ppFEV1[1], 1),
                 `Sweat Cl` = round(l$sweat_Cl, 1),
                 `CFTR %` = round(l$CFTR_pct, 2),
                 `ASL um` = round(l$ASL_um, 2),
                 `log10 Pa` = round(l$logPa, 2),
                 `Exac/yr` = round(l$exac_n, 2),
                 BMI = round(l$BMI_val, 1),
                 `CFQ-R` = round(l$CFQR_val, 1),
                 check.names = FALSE)
    }))
    datatable(tab, options = list(pageLength = 10, dom = "t"),
              rownames = FALSE)
  })

  ## ---- Tab 8: calibration ----------------------------------
  cal <- eventReactive(input$runcal, {
    cf_calibration(verbose = FALSE)
  }, ignoreNULL = FALSE)

  output$cal_table <- renderDT({
    r <- cal()
    if (is.null(r)) return(NULL)
    r$pass <- ifelse(r$pass, "pass", "MISS")
    datatable(r[, c("target", "model", "published", "pass", "source")],
              options = list(pageLength = 25), rownames = FALSE) |>
      formatStyle("pass",
                  backgroundColor = styleEqual(c("pass", "MISS"),
                                               c("#DFF0D8", "#F2DEDE")))
  })
}

shinyApp(ui, server)
