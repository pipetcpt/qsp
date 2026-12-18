## =============================================================================
## Eosinophilic Esophagitis QSP v2.0 - Shiny dashboard
## Run:  shiny::runApp("eoe_shiny_app.R")   (from this directory)
## The app sources eoe_mrgsolve_model.R, so it always runs the validated model.
## Tabs: Patient profile | PK | Type 2 pathway | Clinical endpoints |
##       Scenario comparison | Biomarkers | Virtual trial | Natural history | About
## =============================================================================
suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
  library(DT)
})
app_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) getwd())
if (!file.exists(file.path(app_dir, "eoe_mrgsolve_model.R"))) app_dir <- getwd()
source(file.path(app_dir, "eoe_mrgsolve_model.R"))
MOD <- eoe_model()

scen_choices <- setNames(names(eoe_scenarios), eoe_scenarios)
pal <- c(natural = "#6b7280", placebo = "#9ca3af", bot1 = "#d97706", bot05 = "#f59e0b", bos2 = "#fbbf24",
         dupqw = "#1d4ed8", dupq2w = "#60a5fa", mepo300 = "#7c3aed", cen360 = "#0f766e", cen180 = "#5eead4",
         ppi = "#be185d", fed1 = "#65a30d", fed6 = "#16a34a", elemental = "#166534", dup_bot = "#111827")
lab <- function(x) unname(eoe_scenarios[x])
theme_set(theme_bw(base_size = 13) + theme(legend.position = "bottom", panel.grid.minor = element_blank()))

ui <- fluidPage(
  titlePanel("Eosinophilic esophagitis QSP model v2.0 (validated 2026-12-18)"),
  sidebarLayout(
    sidebarPanel(width = 3,
      selectInput("scen", "Treatment", scen_choices, selected = "dupqw"),
      sliderInput("txwk", "Treatment duration (weeks)", 4, 104, 24, step = 2),
      sliderInput("fuwk", "Follow-up off treatment (weeks)", 0, 52, 12, step = 2),
      sliderInput("dose", "Dose scale (x labelled dose)", 0.25, 2, 1, step = 0.25),
      tags$hr(), tags$b("Patient profile"),
      sliderInput("eos0", "Baseline peak eosinophils (eos/hpf)", 15, 250, 90, step = 5),
      sliderInput("eosb0", "Baseline blood eosinophils (cells/uL)", 100, 1500, 400, step = 50),
      sliderInput("dsq0", "Baseline DSQ (0-84)", 10, 84, 35, step = 1),
      sliderInput("dur", "Untreated disease duration (years)", 0, 30, 6, step = 1),
      sliderInput("find", "Share of eosinophil recruitment independent of IL-4Ra/STAT6", 0, 0.8, 0.10, step = 0.05),
      sliderInput("grs", "Steroid sensitivity (1 = typical)", 0.2, 1, 1, step = 0.05),
      sliderInput("ppir", "PPI responsiveness (0-1; PPI arm only)", 0, 1, 0.6, step = 0.05),
      sliderInput("milk", "Share of trigger foods due to milk", 0, 1, 0.6, step = 0.05),
      sliderInput("wt", "Body weight (kg)", 40, 130, 75, step = 5),
      checkboxGroupInput("cmp", "Scenarios to compare", scen_choices,
                         selected = c("placebo", "bot1", "dupqw", "dupq2w", "mepo300", "cen360"))
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("Patient profile",
          h4("Untreated baseline of this virtual patient"), tableOutput("profile"),
          p("Inflammatory states start at an exact fixed point; lamina-propria fibrosis is the only state that keeps progressing without treatment.")),
        tabPanel("PK",
          plotOutput("pk_plot", height = 420), tableOutput("pk_tab")),
        tabPanel("Type 2 pathway",
          plotOutput("path_plot", height = 560)),
        tabPanel("Clinical endpoints",
          plotOutput("eos_plot", height = 330), plotOutput("dsq_plot", height = 330), tableOutput("end_tab")),
        tabPanel("Scenario comparison",
          plotOutput("cmp_plot", height = 560), DTOutput("cmp_tab")),
        tabPanel("Biomarkers",
          plotOutput("bio_plot", height = 560)),
        tabPanel("Virtual trial",
          fluidRow(column(4, numericInput("nvp", "Virtual patients", 200, 50, 400, 50)),
                   column(4, numericInput("vtwk", "Assessment week", 24, 4, 52, 2)),
                   column(4, br(), actionButton("runvt", "Run virtual trial", class = "btn-primary"))),
          plotOutput("vt_plot", height = 380), tableOutput("vt_tab"),
          p("Histologic response uses the observed (biopsy-sampled) peak count; DSQ change includes the placebo effect in blinded arms.")),
        tabPanel("Natural history",
          plotOutput("nh_plot", height = 380), tableOutput("nh_tab"),
          p("Fibrosis accrues as dF/dt = kf (drive)(1 - F) - kr F. Between-patient spread in kf was fitted to stricture prevalence after 0-2 and > 20 years of diagnostic delay (Schoepfer 2013).")),
        tabPanel("About",
          h4("Model"), p("25 ODEs: 10 PK (topical budesonide, dupilumab, mepolizumab, cendakimab, PPI effect) and 15 disease states (antigen, TSLP, Th2 pool, IL-13, IL-5, eotaxin-3, DSG1 barrier, marrow and blood eosinophils, tissue eosinophils, mast cells, TGF-beta1, fibrosis, dysphagia, placebo)."),
          p("Validation: 49 of 54 checks pass (eoe_validation_results.txt); recorded misses are listed in eoe_validation_report.md."),
          p("For research and teaching only. Not for clinical decision-making."))
      )
    )
  )
)

server <- function(input, output, session) {
  pars <- reactive(list(EOST0 = input$eos0, EOSB0 = input$eosb0, DSQ0 = input$dsq0, DUR = input$dur,
                        FIND = input$find, GRS = input$grs, PPIR = input$ppir, WT = input$wt))
  end_d <- reactive((input$txwk + input$fuwk) * 7)
  sim1 <- function(s, delta = 1) eoe_sim(MOD, s, tx_days = input$txwk * 7, end_days = end_d(), delta = delta,
                                         dose_scale = input$dose, par = pars(), MILK = input$milk)
  main <- reactive(sim1(input$scen, 0.5))
  cmp <- reactive({
    validate(need(length(input$cmp) > 0, "Select at least one scenario to compare."))
    do.call(rbind, lapply(input$cmp, sim1, delta = 2))
  })

  output$profile <- renderTable({
    d <- main(); b <- d[1, ]
    data.frame(Quantity = c("Peak tissue eosinophils (eos/hpf)", "Blood eosinophils (cells/uL)", "Eotaxin-3 (fold over normal)",
                            "DSG1 barrier integrity (1 = normal)", "Lamina propria fibrosis (0-1)", "DSQ (0-84)",
                            "EREFS (one level, 0-9)", "Distensibility plateau (mm)", "Serum IL-5 (pg/mL)"),
               Value = c(b$EOST, b$EOSB, b$CCL26, b$BAR, b$FIB, b$DSQ, b$EREFS, b$DIST, b$IL5pg))
  }, digits = 2)

  output$pk_plot <- renderPlot({
    d <- main()
    k <- rbind(data.frame(week = d$week, conc = d$CDUP, drug = "Dupilumab (mg/L)"),
               data.frame(week = d$week, conc = d$CMEP, drug = "Mepolizumab (mg/L)"),
               data.frame(week = d$week, conc = d$CCEN, drug = "Cendakimab (mg/L)"),
               data.frame(week = d$week, conc = d$GRact, drug = "Mucosal GR activation (0-1)"))
    k <- k[ave(k$conc, k$drug, FUN = max) > 1e-6, ]
    validate(need(nrow(k) > 0, "This scenario has no drug PK (diet, PPI effect only or no treatment)."))
    ggplot(k, aes(week, conc)) + geom_line(colour = "#1d4ed8", linewidth = 0.8) +
      facet_wrap(~drug, scales = "free_y") + labs(x = "Week", y = NULL)
  })
  output$pk_tab <- renderTable({
    d <- main(); t2 <- input$txwk * 7; x <- d[d$time >= t2 - 14 & d$time <= t2, ]
    data.frame(Drug = c("Dupilumab", "Mepolizumab", "Cendakimab"),
               `Trough at end of treatment (mg/L)` = c(min(x$CDUP), min(x$CMEP), min(x$CCEN)),
               `Peak in last 2 weeks (mg/L)` = c(max(x$CDUP), max(x$CMEP), max(x$CCEN)), check.names = FALSE)
  }, digits = 1)

  output$path_plot <- renderPlot({
    d <- main()
    v <- c(TH2 = "Th2 pool (fold)", IL13 = "IL-13 (fold)", IL5 = "IL-5 (fold)", EOT = "Eotaxin-3 (fold)",
           TSLP = "TSLP (fold)", BAR = "DSG1 barrier (0-1)", EBM = "Marrow eos output (fold)", MAST = "Mast cells (/hpf)")
    k <- do.call(rbind, lapply(names(v), function(n) data.frame(week = d$week, y = d[[n]], var = v[[n]])))
    ggplot(k, aes(week, y)) + geom_line(colour = pal[input$scen], linewidth = 0.9) +
      geom_vline(xintercept = input$txwk, linetype = 3) + facet_wrap(~var, scales = "free_y", ncol = 4) +
      labs(x = "Week (dotted line: end of treatment)", y = NULL)
  })

  output$eos_plot <- renderPlot({
    d <- main()
    ggplot(d, aes(week, EOST)) + geom_line(colour = pal[input$scen], linewidth = 1) +
      geom_hline(yintercept = c(6, 15), linetype = 2, colour = "grey40") +
      annotate("text", x = 0, y = c(6, 15), label = c("<=6 (TREET)", "<15 (remission)"), hjust = 0, vjust = -0.4, size = 3.5) +
      geom_vline(xintercept = input$txwk, linetype = 3) + labs(x = "Week", y = "Peak eos/hpf", title = lab(input$scen))
  })
  output$dsq_plot <- renderPlot({
    d <- main()
    ggplot(d, aes(week, DSQ)) + geom_line(colour = pal[input$scen], linewidth = 1) +
      geom_vline(xintercept = input$txwk, linetype = 3) + ylim(0, NA) + labs(x = "Week", y = "DSQ (0-84)")
  })
  output$end_tab <- renderTable({
    d <- main(); w <- unique(c(0, 6, 12, 24, input$txwk, input$txwk + input$fuwk)); w <- w[w <= max(d$week)]
    x <- d[d$time %in% (w * 7), ]
    data.frame(Week = x$week, `Peak eos/hpf` = x$EOST, `Change (%)` = x$EOSpct, DSQ = x$DSQ, EREFS = x$EREFS,
               `Distensibility (mm)` = x$DIST, Fibrosis = x$FIB, check.names = FALSE)
  }, digits = 1)

  output$cmp_plot <- renderPlot({
    d <- cmp(); d$lab <- lab(d$scenario)
    k <- rbind(data.frame(d[, c("week", "lab", "scenario")], y = d$EOST, v = "Peak eos/hpf"),
               data.frame(d[, c("week", "lab", "scenario")], y = d$DSQ, v = "DSQ"),
               data.frame(d[, c("week", "lab", "scenario")], y = d$EOSB, v = "Blood eosinophils (/uL)"),
               data.frame(d[, c("week", "lab", "scenario")], y = d$DIST, v = "Distensibility (mm)"))
    ggplot(k, aes(week, y, colour = scenario)) + geom_line(linewidth = 0.9) +
      scale_colour_manual(values = pal, labels = lab) + facet_wrap(~v, scales = "free_y") +
      geom_vline(xintercept = input$txwk, linetype = 3) + labs(x = "Week", y = NULL, colour = NULL) +
      guides(colour = guide_legend(nrow = 2))
  })
  output$cmp_tab <- renderDT({
    d <- cmp(); t2 <- input$txwk * 7; x <- d[d$time == t2 | (d$time == max(d$time[d$time <= t2])), ]
    x <- x[!duplicated(x$scenario), ]
    datatable(data.frame(Scenario = lab(x$scenario), `Peak eos/hpf` = round(x$EOST, 1), `Change (%)` = round(x$EOSpct),
                         DSQ = round(x$DSQ, 1), `Blood eos` = round(x$EOSB), EREFS = round(x$EREFS, 1),
                         `Distensibility (mm)` = round(x$DIST, 1), check.names = FALSE),
              rownames = FALSE, options = list(dom = "t", pageLength = 20))
  })

  output$bio_plot <- renderPlot({
    d <- cmp(); d$lab <- lab(d$scenario)
    v <- c(CCL26 = "Eotaxin-3 (fold over normal)", IL5free = "Free serum IL-5 (pg/mL)", TGFB = "TGF-beta1 (fold)",
           POSTN = "Periostin index", MAST = "Mast cells (/hpf)", BAR = "DSG1 barrier (0-1)")
    k <- do.call(rbind, lapply(names(v), function(n) data.frame(week = d$week, scenario = d$scenario, y = d[[n]], var = v[[n]])))
    ggplot(k, aes(week, y, colour = scenario)) + geom_line(linewidth = 0.8) + facet_wrap(~var, scales = "free_y", ncol = 3) +
      scale_colour_manual(values = pal, labels = lab) + labs(x = "Week", y = NULL, colour = NULL) +
      guides(colour = guide_legend(nrow = 2))
  })

  vt <- eventReactive(input$runvt, {
    vp <- eoe_vpop(input$nvp); day <- input$vtwk * 7
    s <- unique(c("placebo", input$cmp))
    withProgress(message = "Simulating virtual patients", value = 0, {
      do.call(rbind, lapply(seq_along(s), function(i) {
        incProgress(1 / length(s))
        v <- eoe_vtrial(MOD, s[i], vp, tx_days = day, end_days = day, times = c(0, day))
        b <- v[v$time == 0, ]; e <- v[v$time == day, ]
        data.frame(scenario = s[i], ID = e$ID, eos = e$EOSTobs, dsqchg = e$DSQ - b$DSQ)
      }))
    })
  })
  output$vt_plot <- renderPlot({
    validate(need(input$runvt > 0, "Press 'Run virtual trial'."))
    r <- vt()
    ggplot(r, aes(lab(scenario), pmax(eos, 0.1), fill = scenario)) + geom_boxplot(outlier.size = 0.6) + scale_y_log10() +
      geom_hline(yintercept = c(6, 15), linetype = 2) + scale_fill_manual(values = pal, guide = "none") +
      labs(x = NULL, y = "Observed peak eos/hpf (log)") + theme(axis.text.x = element_text(angle = 20, hjust = 1))
  })
  output$vt_tab <- renderTable({
    validate(need(input$runvt > 0, ""))
    r <- vt()
    do.call(rbind, lapply(split(r, r$scenario), function(x)
      data.frame(Scenario = lab(x$scenario[1]), `<=6 eos/hpf (%)` = 100 * mean(x$eos <= 6),
                 `<15 eos/hpf (%)` = 100 * mean(x$eos < 15), `Mean DSQ change` = mean(x$dsqchg), check.names = FALSE)))
  }, digits = 1)

  nh <- reactive({
    z <- qnorm((1:4000 - 0.5) / 4000); kf <- 2.87e-4 * exp(2 * z); p <- param(MOD)
    yrs <- seq(0, 30, 0.5)
    f <- function(k, y) k / (k + p$kr_fib) * (1 - exp(-(k + p$kr_fib) * y * 365.25))
    data.frame(years = rep(yrs, 2),
               prev = c(sapply(yrs, function(y) mean(f(kf, y) > 0.5)), sapply(yrs, function(y) mean(f(kf, y) > 0.117))),
               what = rep(c("Stricture (FIB > 0.5)", "Fibrotic features (FIB > 0.117)"), each = length(yrs)))
  })
  output$nh_plot <- renderPlot({
    obs <- data.frame(years = c(1, 25, 1, 25), prev = c(0.172, 0.708, 0.465, 0.875),
                      what = c("Stricture (FIB > 0.5)", "Stricture (FIB > 0.5)", "Fibrotic features (FIB > 0.117)", "Fibrotic features (FIB > 0.117)"))
    ggplot(nh(), aes(years, 100 * prev, colour = what)) + geom_line(linewidth = 1) +
      geom_point(data = obs, size = 3, shape = 21, fill = "white", stroke = 1.3) +
      labs(x = "Years of untreated disease", y = "Prevalence (%)", colour = NULL,
           caption = "Points: Schoepfer 2013 (delay 0-2 y and > 20 y)")
  })
  output$nh_tab <- renderTable({
    x <- nh(); x <- x[x$years %in% c(1, 5, 10, 20, 30), ]
    data.frame(Years = x$years, Outcome = x$what, `Prevalence (%)` = 100 * x$prev, check.names = FALSE)
  }, digits = 1)
}

shinyApp(ui, server)
