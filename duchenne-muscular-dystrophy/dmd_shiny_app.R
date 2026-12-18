## ============================================================
## Duchenne Muscular Dystrophy (DMD) QSP Model — Shiny dashboard v2.0
##
## The app does NOT carry its own copy of the model. It sources
## dmd_mrgsolve_model.R, so what you see here is exactly the model that
## dmd_calibration_checks.R validates. (In v1.0 the app embedded a second,
## different model in which gene therapy produced no dystrophin at all.)
##
## Run:  Rscript -e 'shiny::runApp("dmd_shiny_app.R")'
##   or: source("dmd_shiny_app.R")
##
## 8 tabs:
##   1 Patient & regimen      5 Fibro-fatty replacement
##   2 Pharmacokinetics       6 Clinical endpoints
##   3 Dystrophin & membrane  7 Scenario comparison
##   4 Inflammation           8 Model & calibration
## ============================================================

suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(DT)
})

.app_dir <- tryCatch({
  a <- grep("--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(sub("--file=", "", a[1])) else getwd()
}, error = function(e) getwd())
if (!file.exists(file.path(.app_dir, "dmd_mrgsolve_model.R")) &&
    file.exists("dmd_mrgsolve_model.R")) .app_dir <- "."

Sys.setenv(DMD_QUIET = "1")
suppressPackageStartupMessages(
  source(file.path(.app_dir, "dmd_mrgsolve_model.R")))

PAL <- c("#C0392B", "#2471A3", "#1E8449", "#B7950B", "#7D3C98",
         "#117A65", "#D35400", "#5D6D7E", "#A93226", "#1A5276",
         "#196F3D", "#884EA0")

thm <- theme_minimal(base_size = 13) +
  theme(plot.title    = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(colour = "grey35", size = 11),
        legend.position = "bottom",
        panel.grid.minor = element_blank())

## ===================================================================
## UI
## ===================================================================
ui <- fluidPage(
  tags$head(tags$style(HTML("
    body { background:#fafafa; }
    .kpi { background:#fff; border:1px solid #e3e3e3; border-radius:8px;
           padding:10px 14px; margin-bottom:10px; }
    .kpi .v { font-size:24px; font-weight:700; color:#1A5276; }
    .kpi .l { font-size:11px; color:#666; text-transform:uppercase;
              letter-spacing:.5px; }
    .note { font-size:12px; color:#555; }
  "))),
  titlePanel("Duchenne Muscular Dystrophy — QSP model v2.0"),

  sidebarLayout(
    sidebarPanel(
      width = 3,
      h4("Patient"),
      sliderInput("genotype", "Dystrophin from the patient's own DMD allele (% of normal)",
                  min = 0.1, max = 40, value = 0.1, step = 0.1),
      helpText(class = "note",
               "0.1 % = typical out-of-frame DMD. 10-40 % is the Becker range."),
      sliderInput("age_end", "Follow the patient to age (years)",
                  min = 10, max = 30, value = 25, step = 1),
      hr(),
      h4("Glucocorticoid"),
      selectInput("gc_drug", "Drug",
                  c("none", "prednisone", "deflazacort", "vamorolone"),
                  selected = "deflazacort"),
      numericInput("gc_dose", "Dose (mg/kg/day)", value = 0.9, min = 0, max = 12, step = 0.05),
      sliderInput("gc_start", "Start age (years)", min = 2, max = 15, value = 5, step = 0.5),
      radioButtons("gc_reg", "Regimen", c("daily", "intermittent"), inline = TRUE),
      hr(),
      h4("Disease-modifying therapy"),
      selectInput("aso_drug", "Exon-skipping PMO",
                  c("none", names(ASO_LIB)), selected = "none"),
      sliderInput("aso_start", "PMO start age (years)", min = 2, max = 18, value = 6, step = 0.5),
      checkboxInput("aav_on", "AAV micro-dystrophin (delandistrogene moxeparvovec)", FALSE),
      sliderInput("aav_age", "Infusion age (years)", min = 2, max = 15, value = 5, step = 0.5),
      sliderInput("aav_dose", "Vector dose (x1e14 vg/kg)",
                  min = 0.1, max = 3, value = 1.33, step = 0.01),
      checkboxInput("giv_on", "Givinostat 53 mg BID", FALSE),
      checkboxInput("idb_on", "Idebenone 300 mg TID", FALSE),
      hr(),
      actionButton("run", "Run simulation", class = "btn-primary btn-block")
    ),

    mainPanel(
      width = 9,
      tabsetPanel(
        id = "tabs",
        ## ---------------------------------------------------- 1
        tabPanel(
          "1 Patient & regimen",
          br(),
          fluidRow(
            column(3, div(class = "kpi", div(class = "l", "Loss of ambulation"), div(class = "v", textOutput("kpi_loa", inline = TRUE)))),
            column(3, div(class = "kpi", div(class = "l", "6MWD at age 10"),     div(class = "v", textOutput("kpi_swd", inline = TRUE)))),
            column(3, div(class = "kpi", div(class = "l", "FVC %p at age 18"),   div(class = "v", textOutput("kpi_fvc", inline = TRUE)))),
            column(3, div(class = "kpi", div(class = "l", "LVEF at age 18"),     div(class = "v", textOutput("kpi_lvef", inline = TRUE))))
          ),
          fluidRow(
            column(3, div(class = "kpi", div(class = "l", "Dystrophin at age 10"), div(class = "v", textOutput("kpi_dys", inline = TRUE)))),
            column(3, div(class = "kpi", div(class = "l", "Thigh fat at age 12"),  div(class = "v", textOutput("kpi_fat", inline = TRUE)))),
            column(3, div(class = "kpi", div(class = "l", "Serum CK at age 6"),    div(class = "v", textOutput("kpi_ck", inline = TRUE)))),
            column(3, div(class = "kpi", div(class = "l", "GC excess weight at 15"), div(class = "v", textOutput("kpi_bw", inline = TRUE))))
          ),
          h4("Regimen in force"), verbatimTextOutput("regimen_txt"),
          h4("Muscle mass by compartment"), plotOutput("p_muscle", height = 330)
        ),
        ## ---------------------------------------------------- 2
        tabPanel(
          "2 Pharmacokinetics", br(),
          p(class = "note", "Concentrations are plotted on the age axis; the first panel zooms into one week so that the daily oral profile is visible."),
          plotOutput("p_pk_gc", height = 280),
          plotOutput("p_pk_other", height = 300),
          h4("Exposure summary"), DTOutput("t_pk")
        ),
        ## ---------------------------------------------------- 3
        tabPanel(
          "3 Dystrophin & membrane", br(),
          plotOutput("p_dys", height = 290),
          plotOutput("p_memb", height = 310),
          p(class = "note", "Sarcolemmal protection is a Hill function of total dystrophin-equivalent, normalised so that 100 % of normal dystrophin gives a protection of 1. Micro-dystrophin is weighted by MICRO_POT because it lacks most of the central rod domain.")
        ),
        ## ---------------------------------------------------- 4
        tabPanel(
          "4 Inflammation", br(),
          plotOutput("p_infl", height = 420),
          p(class = "note", "All inflammatory states are normalised so that a healthy boy sits at exactly 1.0 and stays there.")
        ),
        ## ---------------------------------------------------- 5
        tabPanel(
          "5 Fibro-fatty replacement", br(),
          plotOutput("p_fibfat", height = 320),
          plotOutput("p_sc", height = 300),
          p(class = "note", "Fibrosis and fat occupy the muscle cross-section, so the regenerative ceiling for muscle is 1 - fibrosis - fat. Respiratory and cardiac muscle are spared until limb replacement passes the FFL_RESP / FFL_CARD thresholds.")
        ),
        ## ---------------------------------------------------- 6
        tabPanel(
          "6 Clinical endpoints", br(),
          plotOutput("p_endp", height = 460),
          h4("Endpoints by age"), DTOutput("t_endp")
        ),
        ## ---------------------------------------------------- 7
        tabPanel(
          "7 Scenario comparison", br(),
          p(class = "note", "The twelve named regimens defined in dmd_mrgsolve_model.R, all for the genotype selected in the sidebar."),
          actionButton("run_all", "Run all 12 scenarios", class = "btn-primary"),
          br(), br(),
          selectInput("cmp_var", "Endpoint",
                      c("6MWD (m)" = "SWD", "NSAA (0-34)" = "NSAA",
                        "FVC % predicted" = "FVCpp", "LVEF (%)" = "LVEF",
                        "Serum CK (U/L)" = "CK", "Thigh fat (%)" = "FATpct",
                        "Limb muscle mass" = "MUSL", "Dystrophin (% normal)" = "DYS_TOT"),
                      selected = "SWD"),
          plotOutput("p_cmp", height = 430),
          h4("Scenario summary"), DTOutput("t_cmp")
        ),
        ## ---------------------------------------------------- 8
        tabPanel(
          "8 Model & calibration", br(),
          h4("Model structure"), verbatimTextOutput("model_txt"),
          h4("Calibration results"),
          p(class = "note", "Produced by dmd_calibration_checks.R. 'indep' rows were not used to fit any parameter."),
          DTOutput("t_cal")
        )
      )
    )
  )
)

## ===================================================================
## SERVER
## ===================================================================
server <- function(input, output, session) {

  spec <- reactive({
    list(
      gc  = if (input$gc_drug == "none" || is.na(input$gc_dose) || input$gc_dose <= 0) NULL else
              list(drug = input$gc_drug, mgkg = input$gc_dose,
                   start = input$gc_start, stop = input$age_end,
                   regimen = input$gc_reg),
      aso = if (input$aso_drug == "none") NULL else
              list(drug = input$aso_drug, start = input$aso_start, stop = input$age_end),
      aav = if (!isTRUE(input$aav_on)) NULL else
              list(vgkg = input$aav_dose * 1e14, at = input$aav_age),
      giv = if (!isTRUE(input$giv_on)) NULL else
              list(mg_bid = 53, start = max(input$gc_start, 6), stop = input$age_end),
      idb = if (!isTRUE(input$idb_on)) NULL else
              list(start = max(input$gc_start, 6), stop = input$age_end)
    )
  })

  sim <- eventReactive(input$run, ignoreNULL = FALSE, {
    s <- spec()
    withProgress(message = "Simulating", value = 0.5, {
      dmd_simulate(label = "patient", gc = s$gc, aso = s$aso, aav = s$aav,
                   giv = s$giv, idb = s$idb,
                   genotype = input$genotype, age_end = input$age_end, delta = 24)
    })
  })

  ref <- eventReactive(input$run, ignoreNULL = FALSE, {
    dmd_simulate(label = "untreated", genotype = input$genotype,
                 age_end = input$age_end, delta = 24)
  })

  ## ---------------- tab 1 ----------------
  fmt <- function(x, d = 0, suffix = "") {
    if (is.null(x) || length(x) == 0 || is.na(x)) return("-")
    paste0(formatC(x, format = "f", digits = d, big.mark = ","), suffix)
  }
  output$kpi_loa  <- renderText({ a <- dmd_loa_age(sim()); if (is.na(a)) "not reached" else fmt(a, 1, " y") })
  output$kpi_swd  <- renderText(fmt(dmd_at_age(sim(), "SWD", 10), 0, " m"))
  output$kpi_fvc  <- renderText(fmt(dmd_at_age(sim(), "FVCpp", min(18, input$age_end)), 0, " %"))
  output$kpi_lvef <- renderText(fmt(dmd_at_age(sim(), "LVEF", min(18, input$age_end)), 0, " %"))
  output$kpi_dys  <- renderText(fmt(dmd_at_age(sim(), "DYS_TOT", 10), 2, " %"))
  output$kpi_fat  <- renderText(fmt(dmd_at_age(sim(), "FATpct", 12), 0, " %"))
  output$kpi_ck   <- renderText(fmt(dmd_at_age(sim(), "CK", 6), 0, " U/L"))
  output$kpi_bw   <- renderText(fmt(dmd_at_age(sim(), "BWt", min(15, input$age_end)) -
                                      min(12 + 3.2 * min(15, input$age_end), 60), 1, " kg"))

  output$regimen_txt <- renderText({
    s <- spec(); L <- character()
    L <- c(L, sprintf("Genotype dystrophin      : %.1f %% of normal", input$genotype))
    L <- c(L, if (is.null(s$gc)) "Glucocorticoid           : none" else
      sprintf("Glucocorticoid           : %s %.2f mg/kg/d, %s, from age %.1f y",
              s$gc$drug, s$gc$mgkg, s$gc$regimen, s$gc$start))
    L <- c(L, if (is.null(s$aso)) "Exon-skipping PMO        : none" else
      sprintf("Exon-skipping PMO        : %s from age %.1f y",
              ASO_LIB[[s$aso$drug]]$label, s$aso$start))
    L <- c(L, if (is.null(s$aav)) "AAV micro-dystrophin     : none" else
      sprintf("AAV micro-dystrophin     : %.2fe14 vg/kg at age %.1f y",
              s$aav$vgkg / 1e14, s$aav$at))
    L <- c(L, sprintf("Givinostat               : %s", if (is.null(s$giv)) "none" else "53 mg BID"))
    L <- c(L, sprintf("Idebenone                : %s", if (is.null(s$idb)) "none" else "300 mg TID"))
    paste(L, collapse = "\n")
  })

  long <- function(df, vars, labs) {
    d <- df[, c("AGEy", vars)]
    names(d) <- c("AGEy", labs)
    pivot_longer(d, -AGEy, names_to = "var", values_to = "val")
  }

  output$p_muscle <- renderPlot({
    d <- long(sim(), c("MUSL", "MUSR", "MUSH"),
              c("Limb (ambulatory)", "Respiratory", "Cardiac"))
    ggplot(d, aes(AGEy, val, colour = var)) +
      geom_line(linewidth = 1.1) +
      scale_colour_manual(values = PAL[1:3], name = NULL) +
      labs(title = "Functional muscle mass", subtitle = "fraction of age-matched normal",
           x = "Age (years)", y = "Mass fraction") +
      coord_cartesian(ylim = c(0, 1)) + thm
  })

  ## ---------------- tab 2 ----------------
  output$p_pk_gc <- renderPlot({
    s <- spec()
    if (is.null(s$gc)) {
      return(ggplot() + annotate("text", 0, 0, label = "No glucocorticoid in this regimen") +
               theme_void())
    }
    a0 <- s$gc$start + 1
    z <- dmd_simulate("z", gc = s$gc, genotype = input$genotype,
                      age_end = a0 + 7 / 365, delta = 0.25)
    z <- z[z$AGEy >= a0 - 7 / 365, ]
    ggplot(z, aes((AGEy - min(AGEy)) * 365, CP_GCt)) +
      geom_line(colour = PAL[2], linewidth = 0.9) +
      labs(title = "Glucocorticoid plasma concentration",
           subtitle = sprintf("%s, one week at age %.1f y (prednisolone-equivalent)",
                              s$gc$drug, a0),
           x = "Days", y = "ng/mL") + thm
  })

  output$p_pk_other <- renderPlot({
    d <- sim()
    vs <- c("CP_ASOt", "CP_GIVt", "CP_IDBt")
    ls <- c("PMO (ug/mL)", "Givinostat (ng/mL)", "Idebenone (ng/mL)")
    keep <- sapply(vs, function(v) max(d[[v]], na.rm = TRUE) > 1e-9)
    if (!any(keep)) {
      return(ggplot() + annotate("text", 0, 0, label = "No PMO, givinostat or idebenone in this regimen") +
               theme_void())
    }
    dd <- long(d, vs[keep], ls[keep])
    ggplot(dd, aes(AGEy, val, colour = var)) +
      geom_line(linewidth = 0.8) +
      facet_wrap(~ var, scales = "free_y", ncol = 1) +
      scale_colour_manual(values = PAL[4:6], guide = "none") +
      labs(title = "Other drug concentrations", x = "Age (years)", y = NULL) + thm
  })

  output$t_pk <- renderDT({
    d <- sim()
    tab <- data.frame(
      Analyte = c("Glucocorticoid (pred-eq)", "Exon-skipping PMO",
                  "Givinostat", "Idebenone", "AAV vector in muscle"),
      Unit    = c("ng/mL", "ug/mL", "ng/mL", "ng/mL", "vg/kg"),
      Peak    = c(max(d$CP_GCt), max(d$CP_ASOt), max(d$CP_GIVt),
                  max(d$CP_IDBt), max(d$AAV_M)),
      `Mean over run` = c(mean(d$CP_GCt), mean(d$CP_ASOt), mean(d$CP_GIVt),
                          mean(d$CP_IDBt), mean(d$AAV_M)),
      check.names = FALSE)
    tab$Peak <- signif(tab$Peak, 4); tab$`Mean over run` <- signif(tab$`Mean over run`, 4)
    datatable(tab, rownames = FALSE, options = list(dom = "t", paging = FALSE))
  })

  ## ---------------- tab 3 ----------------
  output$p_dys <- renderPlot({
    d <- long(sim(), c("DYS_TOT", "DYS_EQt"),
              c("Measured dystrophin (Western blot)", "Functional dystrophin-equivalent"))
    ggplot(d, aes(AGEy, val, colour = var)) +
      geom_line(linewidth = 1.1) +
      scale_colour_manual(values = PAL[c(3, 1)], name = NULL) +
      labs(title = "Dystrophin", x = "Age (years)", y = "% of normal") + thm
  })

  output$p_memb <- renderPlot({
    d <- long(sim(), c("PROTECT", "CAI", "NECROt"),
              c("Sarcolemmal protection (0-1)", "Cytosolic calcium (x normal)",
                "Necrosis flux (normalised)"))
    ggplot(d, aes(AGEy, val, colour = var)) +
      geom_line(linewidth = 1) +
      facet_wrap(~ var, scales = "free_y", ncol = 1) +
      scale_colour_manual(values = PAL[c(2, 1, 7)], guide = "none") +
      labs(title = "Membrane integrity and its consequences",
           x = "Age (years)", y = NULL) + thm
  })

  ## ---------------- tab 4 ----------------
  output$p_infl <- renderPlot({
    d <- long(sim(), c("ROS", "NFKB", "M1", "M2", "TGFB"),
              c("ROS", "NF-kB", "M1 macrophages", "M2 macrophages", "TGF-beta1"))
    r <- long(ref(), c("ROS", "NFKB", "M1", "M2", "TGFB"),
              c("ROS", "NF-kB", "M1 macrophages", "M2 macrophages", "TGF-beta1"))
    ggplot(d, aes(AGEy, val)) +
      geom_line(data = r, aes(AGEy, val), colour = "grey65", linetype = "22", linewidth = 0.8) +
      geom_line(colour = PAL[1], linewidth = 1) +
      geom_hline(yintercept = 1, colour = "grey80") +
      facet_wrap(~ var, scales = "free_y", ncol = 2) +
      labs(title = "Inflammatory network (x healthy)",
           subtitle = "solid = this regimen, dashed grey = same genotype untreated",
           x = "Age (years)", y = NULL) + thm
  })

  ## ---------------- tab 5 ----------------
  output$p_fibfat <- renderPlot({
    d <- long(sim(), c("FIBpct", "FATpct"), c("Fibrosis", "Fat"))
    r <- long(ref(), c("FIBpct", "FATpct"), c("Fibrosis", "Fat"))
    ggplot(d, aes(AGEy, val, colour = var)) +
      geom_line(data = r, aes(AGEy, val, colour = var), linetype = "22", linewidth = 0.8) +
      geom_line(linewidth = 1.2) +
      scale_colour_manual(values = PAL[c(5, 4)], name = NULL) +
      labs(title = "Fibro-fatty replacement of the muscle cross-section",
           subtitle = "solid = this regimen, dashed = same genotype untreated",
           x = "Age (years)", y = "% of cross-section") + thm
  })

  output$p_sc <- renderPlot({
    d <- long(sim(), c("SC", "LOADt"),
              c("Satellite-cell functional pool", "Mechanical overload multiplier"))
    ggplot(d, aes(AGEy, val, colour = var)) +
      geom_line(linewidth = 1.1) +
      facet_wrap(~ var, scales = "free_y", ncol = 2) +
      scale_colour_manual(values = PAL[c(6, 9)], guide = "none") +
      labs(title = "Regenerative reserve and mechanical demand",
           x = "Age (years)", y = NULL) + thm
  })

  ## ---------------- tab 6 ----------------
  output$p_endp <- renderPlot({
    vs <- c("SWD", "NSAA", "FVCpp", "LVEF", "CK", "CLIMB4")
    ls <- c("6MWD (m)", "NSAA (0-34)", "FVC % predicted", "LVEF (%)",
            "Serum CK (U/L)", "4-stair climb (s)")
    d <- long(sim(), vs, ls); r <- long(ref(), vs, ls)
    d$val[d$var == "4-stair climb (s)" & d$val > 60] <- NA
    r$val[r$var == "4-stair climb (s)" & r$val > 60] <- NA
    ggplot(d, aes(AGEy, val)) +
      geom_line(data = r, aes(AGEy, val), colour = "grey65", linetype = "22", linewidth = 0.8) +
      geom_line(colour = PAL[2], linewidth = 1.1) +
      facet_wrap(~ var, scales = "free_y", ncol = 2) +
      labs(title = "Clinical endpoints",
           subtitle = "solid = this regimen, dashed grey = same genotype untreated",
           x = "Age (years)", y = NULL) + thm
  })

  output$t_endp <- renderDT({
    d <- sim()
    ages <- seq(4, input$age_end, by = 2)
    tab <- do.call(rbind, lapply(ages, function(a) data.frame(
      Age = a,
      `6MWD (m)`   = round(dmd_at_age(d, "SWD", a)),
      `NSAA`       = round(dmd_at_age(d, "NSAA", a), 1),
      `FVC %p`     = round(dmd_at_age(d, "FVCpp", a), 1),
      `LVEF (%)`   = round(dmd_at_age(d, "LVEF", a), 1),
      `CK (U/L)`   = round(dmd_at_age(d, "CK", a)),
      `Fat (%)`    = round(dmd_at_age(d, "FATpct", a), 1),
      `Dystrophin (%)` = round(dmd_at_age(d, "DYS_TOT", a), 2),
      check.names = FALSE)))
    datatable(tab, rownames = FALSE, options = list(dom = "tp", pageLength = 12))
  })

  ## ---------------- tab 7 ----------------
  allsim <- eventReactive(input$run_all, {
    withProgress(message = "Running 12 scenarios", value = 0.3, {
      dmd_run_all(age_end = input$age_end, delta = 168, genotype = input$genotype)
    })
  })

  output$p_cmp <- renderPlot({
    a <- allsim()
    if (is.null(a)) return(NULL)
    v <- input$cmp_var; if (is.null(v) || !v %in% names(a)) v <- "SWD"
    a$y <- a[[v]]
    ggplot(a, aes(AGEy, y, colour = scenario)) +
      geom_line(linewidth = 0.9) +
      scale_colour_manual(values = PAL, name = NULL) +
      guides(colour = guide_legend(ncol = 2)) +
      labs(title = paste("Scenario comparison:", v),
           x = "Age (years)", y = NULL) + thm
  })

  output$t_cmp <- renderDT({
    a <- allsim()
    if (is.null(a)) return(NULL)
    datatable(as.data.frame(dmd_summary(a)), rownames = FALSE,
              options = list(dom = "tp", pageLength = 12, scrollX = TRUE))
  })

  ## ---------------- tab 8 ----------------
  output$model_txt <- renderText({
    paste(
      sprintf("ODE compartments : %d", length(init(mod_dmd))),
      sprintf("Parameters       : %d", length(param(mod_dmd))),
      sprintf("Named scenarios  : %d", length(DMD_SCENARIOS)),
      sprintf("Glucocorticoids  : %s", paste(names(GC_LIB), collapse = ", ")),
      sprintf("Exon-skipping PMOs: %s", paste(names(ASO_LIB), collapse = ", ")),
      "",
      "States: GC_D GC_C GC_P GC_B | ASO_C ASO_P ASO_M | AAV_C AAV_M |",
      "        GIV_D GIV_C IDB_D IDB_C | DYS_S DYS_M | CAI ROS NFKB M1 M2 TGFB |",
      "        FIB FAT SC | MUSL MUSR MUSH | GCAUC BWX",
      "",
      "A healthy boy (dystrophin 100 %) is an exact fixed point of the 12",
      "disease states; the maximum relative drift over 20 simulated years is",
      "below 1e-3. Every clinical endpoint is an algebraic read-out of muscle",
      "mass, so no treatment can move an endpoint without moving muscle.",
      sep = "\n")
  })

  output$t_cal <- renderDT({
    f <- file.path(.app_dir, "dmd_calibration_results.csv")
    if (!file.exists(f)) {
      return(datatable(data.frame(
        Note = "Run `Rscript dmd_calibration_checks.R` to generate dmd_calibration_results.csv"),
        rownames = FALSE, options = list(dom = "t")))
    }
    datatable(read.csv(f, stringsAsFactors = FALSE), rownames = FALSE,
              options = list(pageLength = 15, scrollX = TRUE),
              filter = "top")
  })
}

shinyApp(ui = ui, server = server)
