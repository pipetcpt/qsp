# =============================================================================
# Acute Myeloid Leukemia (AML) QSP — Shiny dashboard, version 2.0 (2026-12-10)
# =============================================================================
# The app sources aml_mrgsolve_model.R, so the dashboard and the script run the
# same 35-state ODE model. Packages: shiny, mrgsolve, ggplot2, dplyr, tidyr.
#
#   Run with:  Rscript -e 'shiny::runApp("acute-myeloid-leukemia/aml_shiny_app.R")'
#
# Tabs: patient profile | drug PK | leukaemic burden & MRD | haematologic
#       toxicity | clinical endpoints | scenario comparison | biomarkers |
#       virtual population | calibration
# =============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(mrgsolve)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})

.aml_dir <- if (file.exists("aml_mrgsolve_model.R")) "." else "acute-myeloid-leukemia"
source(file.path(.aml_dir, "aml_mrgsolve_model.R"), local = FALSE)
aml_dir <- .aml_dir
MOD <- aml_load()

# regimen -> default patient preset, genotype flags and population preset
REG <- list(
  none          = list(p = "unfit",      fl = list(),           pop = "unfit"),
  ia_45         = list(p = "fit",        fl = list(),           pop = "fit_older"),
  ia_90         = list(p = "fit",        fl = list(),           pop = "fit_older"),
  ia_e1900_45   = list(p = "fit",        fl = list(),           pop = "fit_young"),
  ia_e1900_90   = list(p = "fit",        fl = list(),           pop = "fit_young"),
  aza           = list(p = "unfit",      fl = list(),           pop = "unfit"),
  ven_aza       = list(p = "unfit",      fl = list(),           pop = "unfit"),
  ldac          = list(p = "unfit",      fl = list(),           pop = "unfit"),
  ven_ldac      = list(p = "unfit",      fl = list(),           pop = "unfit"),
  ven_mono      = list(p = "refractory", fl = list(),           pop = "rr"),
  ven_aza_posa  = list(p = "unfit",      fl = list(),           pop = "unfit"),
  ven_aza_posa_full = list(p = "unfit",  fl = list(),           pop = "unfit"),
  gilt          = list(p = "refractory", fl = list(FLT3 = 1),   pop = "rr"),
  hidac         = list(p = "refractory", fl = list(FLT3 = 1),   pop = "rr"),
  enasidenib    = list(p = "refractory", fl = list(IDH2 = 1),   pop = "rr"),
  atra_ato      = list(p = "apl",        fl = list(APL = 1),    pop = "apl"),
  atra_mono     = list(p = "apl",        fl = list(APL = 1),    pop = "apl")
)
REG_CHOICES <- setNames(names(REG), aml_regimens[names(REG)])

theme_aml <- function() theme_bw(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 12), legend.position = "bottom")

lp <- function(d, y, title, ylab, logy = FALSE, hline = NULL, col = "#1f4e79") {
  p <- ggplot(d, aes(time, .data[[y]])) + geom_line(linewidth = 0.9, colour = col) +
    labs(title = title, x = "Time (days)", y = ylab) + theme_aml()
  if (!is.null(hline)) p <- p + geom_hline(yintercept = hline, linetype = "dashed", colour = "grey40")
  if (logy) p <- p + scale_y_log10()
  p
}

ui <- fluidPage(
  titlePanel("Acute Myeloid Leukaemia — QSP model (v2)"),
  sidebarLayout(
    sidebarPanel(width = 3,
      selectInput("reg", "Regimen", REG_CHOICES, selected = "ven_aza"),
      selectInput("preset", "Patient type", c("from regimen" = "auto", "fit" = "fit", "unfit" = "unfit",
                                              "refractory" = "refractory", "APL" = "apl")),
      sliderInput("blast0", "Marrow blasts at diagnosis (%)", 20, 95, 60),
      sliderInput("lsC", "log chemo sensitivity (sC)", -3, 1, -1.7, step = 0.1),
      sliderInput("lsV", "log BCL-2 dependence (sV)", -2.5, 1.5, -0.2, step = 0.1),
      sliderInput("lsH", "log differentiation capacity (sH)", -2, 1.5, 0.2, step = 0.1),
      sliderInput("lfR", "log10 resistant subclone fraction", -9, -0.3, -1.7, step = 0.1),
      sliderInput("RES", "Marrow reserve (1 = normal)", 0.2, 1.3, 0.55, step = 0.05),
      checkboxGroupInput("geno", "Genotype", c("FLT3 mutation" = "FLT3", "IDH2 mutation" = "IDH2",
                                               "PML-RARA (APL)" = "APL")),
      sliderInput("ncyc", "Cycles (28-day regimens)", 1, 12, 6),
      actionButton("use_preset", "Load preset for this regimen"),
      hr(),
      sliderInput("npop", "Virtual population size", 20, 300, 100, step = 10),
      helpText("Choosing a regimen loads its trial-matched patient preset; the sliders then",
               "override the individual patient. The virtual-population tab uses the trial preset.")
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("Patient profile", br(), verbatimTextOutput("profile"), plotOutput("profile_plot", height = 360)),
        tabPanel("Drug PK", br(), plotOutput("pk1", height = 330), plotOutput("pk2", height = 330)),
        tabPanel("Leukaemic burden & MRD", br(), plotOutput("burden", height = 330), plotOutput("mrd", height = 330)),
        tabPanel("Haematologic toxicity", br(), plotOutput("anc", height = 300), plotOutput("plt", height = 300)),
        tabPanel("Clinical endpoints", br(), tableOutput("endpoints"), plotOutput("resp_plot", height = 300)),
        tabPanel("Scenario comparison", br(), plotOutput("cmp_blast", height = 330), plotOutput("cmp_anc", height = 300)),
        tabPanel("Biomarkers", br(), plotOutput("bio1", height = 300), plotOutput("bio2", height = 300)),
        tabPanel("Virtual population", br(), actionButton("run_pop", "Run virtual trial"), br(), br(),
                 tableOutput("pop_tbl"), plotOutput("pop_plot", height = 340)),
        tabPanel("Calibration", br(), helpText("Targets from aml_validate() (aml_calibration.csv)."),
                 tableOutput("cal_tbl"))
      )
    )
  )
)

server <- function(input, output, session) {
  load_preset <- function() {
    r <- REG[[input$reg]]
    pn <- if (input$preset == "auto") r$p else input$preset
    p <- aml_patient_presets[[pn]]
    updateSliderInput(session, "blast0", value = p$blast0)
    updateSliderInput(session, "lsC", value = round(log(p$sC), 1))
    updateSliderInput(session, "lsV", value = round(log(p$sV), 1))
    updateSliderInput(session, "lsH", value = round(log(p$sH), 1))
    updateSliderInput(session, "lfR", value = round(max(-9, log10(p$fR)), 1))
    updateSliderInput(session, "RES", value = p$RES)
    updateCheckboxGroupInput(session, "geno", selected = names(r$fl))
  }
  observeEvent(input$reg, load_preset(), ignoreInit = FALSE)
  observeEvent(input$preset, load_preset(), ignoreInit = TRUE)
  observeEvent(input$use_preset, load_preset())

  flags <- reactive(list(FLT3 = as.numeric("FLT3" %in% input$geno), IDH2 = as.numeric("IDH2" %in% input$geno),
                         APL = as.numeric("APL" %in% input$geno)))
  pat <- reactive(list(sC = exp(input$lsC), sV = exp(input$lsV), sH = exp(input$lsH),
                       fR = 10^input$lfR, blast0 = input$blast0, RES = input$RES))

  sim <- reactive({
    do.call(aml_scenario, c(list(MOD, input$reg, flags = flags(), ncyc = input$ncyc, delta = 0.25), pat()))
  })

  output$profile <- renderText({
    s <- sim(); d0 <- s[1, ]; p <- pat()
    paste0(
      "Regimen: ", aml_regimens[[input$reg]], "\n",
      sprintf("Diagnosis: marrow blasts %.0f %% | ANC %.2f | platelets %.0f x1e9/L | Hb %.1f g/dL | WBC %.1f\n",
              d0$BLAST, d0$ANC, d0$PLT, d0$HB, d0$WBC),
      sprintf("Sensitivities: chemo %.2f, BCL-2 %.2f, differentiation %.2f | resistant subclone %.1e | reserve %.2f\n",
              p$sC, p$sV, p$sH, p$fR, p$RES),
      sprintf("Genotype: FLT3 %d, IDH2 %d, PML-RARA %d", flags()$FLT3, flags()$IDH2, flags()$APL))
  })
  output$profile_plot <- renderPlot({
    s <- sim() %>% select(time, BLAST, ANC, PLT, HB) %>% pivot_longer(-time)
    ggplot(s, aes(time, value)) + geom_line(colour = "#1f4e79", linewidth = 0.8) +
      facet_wrap(~name, scales = "free_y", nrow = 1) + labs(x = "Time (days)", y = NULL) + theme_aml()
  })

  output$pk1 <- renderPlot({
    s <- sim() %>% select(time, `venetoclax (ug/mL)` = VEN_ugmL, `azacitidine (ng/mL)` = AZA_ngmL,
                          `gilteritinib (ng/mL)` = GIL_ngmL, `enasidenib (ug/mL)` = ENA_ugmL) %>%
      pivot_longer(-time) %>% group_by(name) %>% filter(max(value) > 0)
    if (!nrow(s)) return(ggplot() + labs(title = "No oral/SC targeted drug in this regimen") + theme_aml())
    ggplot(s, aes(time, value)) + geom_line(colour = "#1f4e79") + facet_wrap(~name, scales = "free_y") +
      labs(title = "Plasma concentrations", x = "Time (days)", y = NULL) + theme_aml()
  })
  output$pk2 <- renderPlot({
    s <- sim() %>% select(time, `ara-C plasma (uM)` = ARAC_uM, `ara-CTP intracellular (uM)` = ARACTP,
                          `daunorubicin (ng/mL)` = DNR_ngmL, `ATRA (ng/mL)` = ATRA_ngmL, `arsenic (ng/mL)` = ATO_ngmL) %>%
      pivot_longer(-time) %>% group_by(name) %>% filter(max(value) > 0)
    if (!nrow(s)) return(ggplot() + labs(title = "No cytotoxic or APL drug in this regimen") + theme_aml())
    ggplot(s, aes(time, value)) + geom_line(colour = "#7f2704") + facet_wrap(~name, scales = "free_y") +
      labs(title = "Cytotoxic and APL agents", x = "Time (days)", y = NULL) + theme_aml()
  })

  output$burden <- renderPlot({
    s <- sim() %>% transmute(time, `sensitive stem/progenitor` = L_S, `sensitive blasts` = B_S,
                             `resistant stem/progenitor` = L_R, `resistant blasts` = B_R, `normal marrow` = N) %>%
      pivot_longer(-time) %>% mutate(value = pmax(value, 1e-13))
    ggplot(s, aes(time, value, colour = name)) + geom_line(linewidth = 0.8) + scale_y_log10() +
      geom_hline(yintercept = 1e-12, linetype = "dotted") +
      labs(title = "Marrow compartments (marrow units; dotted = one leukaemic cell)", x = "Time (days)", y = NULL, colour = NULL) +
      theme_aml()
  })
  output$mrd <- renderPlot({
    lp(sim() %>% mutate(MRD = pmax(MRD, 1e-8)), "MRD", "Leukaemic fraction of marrow (MRD; dashed = 0.1 % flow threshold)",
       "fraction", logy = TRUE, hline = 1e-3)
  })

  output$anc <- renderPlot(lp(sim(), "ANC", "Absolute neutrophil count", "1e9/L", hline = c(0.5, 1)))
  output$plt <- renderPlot(lp(sim(), "PLT", "Platelets", "1e9/L", hline = c(50, 100), col = "#7f2704"))

  output$endpoints <- renderTable({
    s <- sim(); R <- aml_regimen(input$reg, input$ncyc)
    a <- s %>% filter(time %in% R$assess)
    first <- function(x) { k <- which(x); if (length(k)) a$time[k[1]] else NA }
    data.frame(
      Endpoint = c("CR (blasts <5 %, ANC >=1, PLT >=100) - first day", "CRh (ANC >=0.5, PLT >=50) - first day",
                   "CR + CRi (marrow blasts <5 %) - first day", "Flow MRD < 0.1 % while in CR/CRi - first day",
                   "ANC nadir (1e9/L)", "Platelet nadir (1e9/L)", "Differentiation-syndrome flag",
                   "Marrow blasts at end of simulation (%)", "Resistant-clone share at end (%)"),
      Value = c(first(a$CR > 0.5), first(a$CRh > 0.5), first(a$CRc > 0.5), first(a$CRc > 0.5 & a$MRD < 1e-3),
                round(min(s$ANC), 2), round(min(s$PLT)), ifelse(any(s$DS > 0.5), "yes", "no"),
                round(tail(s$BLAST, 1), 2), round(100 * tail(s$FRAC_R, 1), 1)))
  })
  output$resp_plot <- renderPlot({
    s <- sim() %>% select(time, CR, CRh, CRc, DS) %>% pivot_longer(-time)
    ggplot(s, aes(time, value)) + geom_step(colour = "#1f4e79") + facet_wrap(~name, nrow = 1) +
      scale_y_continuous(breaks = c(0, 1)) + labs(title = "Response flags", x = "Time (days)", y = NULL) + theme_aml()
  })

  cmp <- reactive({
    regs <- c("aza", "ven_aza", "ldac", "ven_ldac", "ia_90")
    bind_rows(lapply(regs, function(r)
      do.call(aml_scenario, c(list(MOD, r, flags = flags(), ncyc = 6, delta = 1, end = 168), pat()))))
  })
  output$cmp_blast <- renderPlot({
    ggplot(cmp(), aes(time, pmax(BLAST, 1e-3), colour = regimen)) + geom_line(linewidth = 0.8) + scale_y_log10() +
      geom_hline(yintercept = 5, linetype = "dashed") +
      labs(title = "Same patient, five regimens: marrow blasts", x = "Time (days)", y = "%", colour = NULL) + theme_aml()
  })
  output$cmp_anc <- renderPlot({
    ggplot(cmp(), aes(time, ANC, colour = regimen)) + geom_line(linewidth = 0.8) +
      geom_hline(yintercept = c(0.5, 1), linetype = "dashed") +
      labs(title = "Neutrophils", x = "Time (days)", y = "1e9/L", colour = NULL) + theme_aml()
  })

  output$bio1 <- renderPlot({
    s <- sim() %>% select(time, `DNMT1 depletion (%)` = HMA_EFF, `FLT3 inhibition (%)` = FLT3_INH,
                          `plasma 2-HG (ng/mL)` = HG2, `ATRA CYP26 induction` = CYP26) %>% pivot_longer(-time)
    ggplot(s, aes(time, value)) + geom_line(colour = "#1f4e79") + facet_wrap(~name, scales = "free_y") +
      labs(title = "Target-engagement biomarkers", x = "Time (days)", y = NULL) + theme_aml()
  })
  output$bio2 <- renderPlot({
    s <- sim() %>% select(time, `WBC (1e9/L)` = WBC, `leukaemia-derived mature cells (1e9/L)` = DLEUK,
                          `haemoglobin (g/dL)` = HB, `resistant share (%)` = FRAC_R) %>%
      mutate(`resistant share (%)` = 100 * `resistant share (%)`) %>% pivot_longer(-time)
    ggplot(s, aes(time, value)) + geom_line(colour = "#7f2704") + facet_wrap(~name, scales = "free_y") +
      labs(title = "Blood counts, differentiation and clonal selection", x = "Time (days)", y = NULL) + theme_aml()
  })

  pop <- eventReactive(input$run_pop, {
    r <- REG[[input$reg]]
    vp <- aml_vpop_init(MOD, aml_vpop(input$npop, r$pop, 1, r$fl))
    aml_run_pop(MOD, vp, input$reg, ncyc = input$ncyc, keep_profiles = TRUE)
  })
  output$pop_tbl <- renderTable({
    s <- aml_summarise(pop())
    data.frame(Metric = c("patients", "CR %", "CR/CRh %", "CR + CRi %", "MRD-negative CR/CRi %",
                          "differentiation-syndrome flag %", "median day of first CR"),
               Value = c(s["n"], round(100 * s[c("CR", "CRh", "CRc", "MRDneg", "DS")], 1), s["t_CR_med"]))
  })
  output$pop_plot <- renderPlot({
    pr <- attr(pop(), "profiles")
    q <- pr %>% group_by(time) %>% summarise(lo = quantile(BLAST, 0.1), med = median(BLAST), hi = quantile(BLAST, 0.9))
    ggplot(q, aes(time, med)) + geom_ribbon(aes(ymin = lo, ymax = hi), fill = "#9ecae1") + geom_line(colour = "#1f4e79") +
      geom_hline(yintercept = 5, linetype = "dashed") +
      labs(title = "Virtual trial: marrow blasts (median, 10-90th percentile)", x = "Time (days)", y = "%") + theme_aml()
  })

  output$cal_tbl <- renderTable({
    f <- file.path(.aml_dir, "aml_calibration.csv")
    if (!file.exists(f)) return(data.frame(note = "Run Rscript aml_mrgsolve_model.R to create aml_calibration.csv"))
    read.csv(f) %>% select(group, target, observed, model, unit, pass, source)
  })
}

shinyApp(ui, server)
