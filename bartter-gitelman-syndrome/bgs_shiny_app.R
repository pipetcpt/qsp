## =============================================================================
##  bgs_shiny_app.R  —  Bartter & Gitelman syndrome QSP dashboard (v2.0)
##
##  Rewritten 2026-12-13 for the v2 model.  The v1 app embedded its own copy of
##  the (non-steady-state) model; this one sources bgs_mrgsolve_model.R so the
##  app and the validated model can never drift apart.
##
##  Run with:  shiny::runApp("bgs_shiny_app.R")
## =============================================================================

library(shiny)
library(ggplot2)

## the app never embeds the model: it sources the validated file
if (!exists("bgs_mod")) {
  f <- "bgs_mrgsolve_model.R"
  if (!file.exists(f)) f <- file.path("bartter-gitelman-syndrome", f)
  source(f)
}

THEME <- theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey92", colour = NA),
        legend.position = "bottom")

REF <- data.frame(
  var   = c("CK", "CMG", "CHCO3", "CCL", "UCACR", "EGFR", "QTC"),
  lo    = c(3.5, 0.70, 22, 98, 0.05, 90, 350),
  hi    = c(5.1, 1.00, 28, 107, 0.57, 130, 440),
  label = c("Serum K (mmol/L)", "Serum Mg (mmol/L)", "Serum HCO3 (mmol/L)",
            "Serum Cl (mmol/L)", "Urinary Ca/creatinine", "eGFR (mL/min/1.73m2)",
            "QTc (ms)"), stringsAsFactors = FALSE)

line_plot <- function(d, vars, labels = vars, ncol = 2, xlab = "Days") {
  long <- do.call(rbind, lapply(seq_along(vars), function(i)
    data.frame(time = d$time, value = d[[vars[i]]], var = labels[i])))
  long$var <- factor(long$var, levels = labels)
  ggplot(long, aes(time, value)) +
    geom_line(colour = "#1f5f8b", linewidth = 0.8) +
    facet_wrap(~var, scales = "free_y", ncol = ncol) +
    labs(x = xlab, y = NULL) + THEME
}

ui <- fluidPage(
  titlePanel("Bartter & Gitelman syndrome — QSP model (v2.0)"),
  p(tags$small(paste(
    "31 ODE states, time in days. The healthy reference is an exact steady",
    "state; genotypes differ only in where the NaCl transport lesion sits.",
    "Validated against Blanchard 2015, Reinalter 2001/2002, Colussi 2007,",
    "Nozu 2010, Peters 2002, Walsh 2018 and Bettinelli 1992/2002."))),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      h4("Patient"),
      selectInput("geno", "Genotype",
                  choices = setNames(names(BGS_GENOTYPES),
                                     sapply(BGS_GENOTYPES, `[[`, "label")),
                  selected = "gitelman"),
      numericInput("bw", "Body weight (kg)", 60, min = 3, max = 120),
      numericInput("ht", "Height (cm)", 168, min = 45, max = 200),
      numericInput("gfr0", "Reference GFR (mL/min/1.73m2)", 100, min = 20, max = 160),
      checkboxInput("peds", "Growing child (growth endpoint)", FALSE),
      h4("Diet"),
      sliderInput("nain", "Na intake (mmol/day)", 50, 300, 150, step = 10),
      sliderInput("kin", "K intake (mmol/day)", 30, 120, 70, step = 5),
      h4("Supplements"),
      sliderInput("ksup", "KCl (mmol/day)", 0, 160, 60, step = 10),
      sliderInput("mgsup", "Magnesium (mmol/day)", 0, 40, 15, step = 5),
      sliderInput("nasup", "NaCl (mmol/day)", 0, 200, 0, step = 10),
      h4("Drugs"),
      checkboxGroupInput("drugs", NULL,
        choices = c("Indomethacin" = "GI", "Celecoxib" = "GC", "Amiloride" = "GA",
                    "Eplerenone" = "GE", "Spironolactone" = "GS",
                    "Enalapril" = "GN")),
      numericInput("dind", "Indomethacin (mg/kg/day)", 1.25, min = 0, max = 4, step = 0.25),
      numericInput("dcel", "Celecoxib (mg/kg/day)", 8, min = 0, max = 12, step = 1),
      numericInput("dami", "Amiloride (mg/day)", 20, min = 0, max = 40, step = 5),
      numericInput("depl", "Eplerenone (mg/day)", 150, min = 0, max = 200, step = 25),
      numericInput("dspi", "Spironolactone (mg/day)", 100, min = 0, max = 200, step = 25),
      numericInput("dena", "Enalapril (mg/day)", 5, min = 0, max = 20, step = 2.5),
      sliderInput("days", "Treatment duration (days)", 14, 365, 90, step = 7),
      actionButton("go", "Simulate", class = "btn-primary")
    ),
    mainPanel(
      width = 9,
      tabsetPanel(
        tabPanel("1 · Patient profile",
                 h4("Untreated steady state for this genotype"),
                 tableOutput("profile"),
                 plotOutput("profplot", height = "320px"),
                 htmlOutput("profnote")),
        tabPanel("2 · Drug PK",
                 plotOutput("pk", height = "420px"),
                 tableOutput("pktab")),
        tabPanel("3 · Electrolytes (PD)",
                 plotOutput("pd", height = "480px")),
        tabPanel("4 · Clinical endpoints",
                 plotOutput("clin", height = "420px"),
                 tableOutput("clintab")),
        tabPanel("5 · Scenario comparison",
                 p("The 12 predefined regimens, each run from its own untreated steady state."),
                 actionButton("runsc", "Run all scenarios"),
                 tableOutput("sctab")),
        tabPanel("6 · Biomarkers",
                 plotOutput("bio", height = "460px")),
        tabPanel("7 · Diagnostic tests",
                 p(paste("Thiazide (Colussi 2007) and furosemide (Nozu 2010) challenges:",
                         "the maximal rise in fractional chloride excretion over 3 hours.")),
                 tableOutput("dxtab"),
                 plotOutput("dxplot", height = "300px")),
        tabPanel("8 · Long-term & growth",
                 plotOutput("lt", height = "440px"),
                 tableOutput("lttab")),
        tabPanel("9 · Validation",
                 p("Calibration checks shipped with the model (bgs_calibration.csv)."),
                 tableOutput("valtab"))
      )
    )
  )
)

server <- function(input, output, session) {

  patient <- reactive({
    list(BW = input$bw, HTCM = input$ht, GFR0 = input$gfr0,
         PEDS = as.numeric(isTRUE(input$peds)),
         NAIN = input$nain, KIN = input$kin)
  })

  base <- reactive({
    bgs_baseline(input$geno, patient(), burn = 800)
  })

  events <- reactive({
    d <- input$days
    e <- bgs_supp(kmmol = input$ksup, mgmmol = input$mgsup, namm = input$nasup,
                  days = d + 5)
    add <- function(e, cmt, amt, n) {
      if (is.null(amt) || amt <= 0) return(e)
      x <- bgs_ev(cmt, mgday = amt, n = n, BW = input$bw, days = d + 5)
      if (is.null(e)) x else e + x
    }
    dr <- input$drugs
    if ("GI" %in% dr) e <- add(e, "GI", input$dind * input$bw, 3)
    if ("GC" %in% dr) e <- add(e, "GC", input$dcel * input$bw, 2)
    if ("GA" %in% dr) e <- add(e, "GA", input$dami, 1)
    if ("GE" %in% dr) e <- add(e, "GE", input$depl, 1)
    if ("GS" %in% dr) e <- add(e, "GS", input$dspi, 1)
    if ("GN" %in% dr) e <- add(e, "GN", input$dena, 1)
    e
  })

  sim <- eventReactive(input$go, {
    b <- base()
    e <- events()
    out <- if (is.null(e)) mrgsim(b$mod, end = input$days, delta = 0.25) else
      mrgsim(b$mod, events = e, end = input$days, delta = 0.25)
    as.data.frame(out)
  }, ignoreNULL = FALSE)

  ## ---- tab 1 ---------------------------------------------------------------
  output$profile <- renderTable({
    s <- base()$state
    g <- BGS_GENOTYPES[[input$geno]]
    data.frame(
      Quantity = c("Gene", "Serum K (mmol/L)", "Serum Mg (mmol/L)",
                   "Serum Cl (mmol/L)", "Serum HCO3 (mmol/L)",
                   "Urinary Ca/creatinine", "Urinary PGE2 (x ULN)",
                   "Renin activity (x ULN)", "ECF volume (L)",
                   "Urine volume (L/day)", "eGFR (mL/min/1.73m2)",
                   "FE-Cl (%)", "FE-Mg (%)", "QTc (ms)"),
      Value = c(g$gene, sprintf("%.2f", s$CK), sprintf("%.2f", s$CMG),
                sprintf("%.0f", s$CCL), sprintf("%.1f", s$CHCO3),
                sprintf("%.3f", s$UCACR), sprintf("%.1f", s$PGEU),
                sprintf("%.1f", s$PRA), sprintf("%.1f", s$VECF),
                sprintf("%.1f", s$UVOL), sprintf("%.0f", s$EGFR),
                sprintf("%.2f", s$FECL), sprintf("%.1f", s$FEMG),
                sprintf("%.0f", s$QTC)), stringsAsFactors = FALSE)
  })

  output$profplot <- renderPlot({
    b <- base()
    d <- as.data.frame(mrgsim(param(bgs_mod, c(bgs_geno(input$geno), patient())),
                              end = 800, delta = 4))
    line_plot(d, c("CK", "CMG", "CHCO3", "UCACR"),
              c("Serum K (mmol/L)", "Serum Mg (mmol/L)", "Serum HCO3 (mmol/L)",
                "Urinary Ca/creatinine"))
  })

  output$profnote <- renderUI({
    g <- BGS_GENOTYPES[[input$geno]]
    HTML(sprintf(paste0("<p><b>%s</b> (%s): TAL capacity %.2f, DCT capacity %.2f, ",
                        "CD ROMK %.2f, claudin-16/19 %.2f, CaSR gain-of-function %.2f.",
                        " The transition above starts from the healthy reference state.</p>"),
                 g$label, g$gene, g$FTAL, g$FDCT, g$FROMK, g$FCLDN, g$CASRGF))
  })

  ## ---- tab 2 ---------------------------------------------------------------
  output$pk <- renderPlot({
    d <- sim()
    vars <- c("CIND", "CCEL", "CAMI", "CEPL", "CCAN", "CENA")
    labs <- c("Indomethacin (mg/L)", "Celecoxib (mg/L)", "Amiloride (mg/L)",
              "Eplerenone (mg/L)", "Canrenone (mg/L)", "Enalaprilat (mg/L)")
    keep <- sapply(vars, function(v) max(d[[v]]) > 0)
    if (!any(keep)) {
      return(ggplot() + annotate("text", 1, 1, label = "Select a drug in the sidebar") +
               theme_void())
    }
    line_plot(d, vars[keep], labs[keep], ncol = 2)
  })

  output$pktab <- renderTable({
    d <- sim()
    vars <- c(CIND = "Indomethacin", CCEL = "Celecoxib", CAMI = "Amiloride",
              CEPL = "Eplerenone", CCAN = "Canrenone", CENA = "Enalaprilat")
    keep <- names(vars)[sapply(names(vars), function(v) max(d[[v]]) > 0)]
    if (!length(keep)) return(data.frame(Note = "No drug selected"))
    tail1 <- d[d$time > max(d$time) - 1, ]
    data.frame(Drug = unname(vars[keep]),
               Cmax = sapply(keep, function(v) sprintf("%.3f", max(d[[v]]))),
               `Steady-state mean` = sapply(keep, function(v)
                 sprintf("%.3f", mean(tail1[[v]]))),
               check.names = FALSE, stringsAsFactors = FALSE)
  })

  ## ---- tab 3 ---------------------------------------------------------------
  output$pd <- renderPlot({
    line_plot(sim(), c("CK", "CMG", "CCL", "CHCO3", "VECF", "UVOL"),
              c("Serum K (mmol/L)", "Serum Mg (mmol/L)", "Serum Cl (mmol/L)",
                "Serum HCO3 (mmol/L)", "ECF volume (L)", "Urine volume (L/day)"),
              ncol = 3)
  })

  ## ---- tab 4 ---------------------------------------------------------------
  output$clin <- renderPlot({
    line_plot(sim(), c("EGFR", "QTC", "UCACR", "GIM"),
              c("eGFR (mL/min/1.73m2)", "QTc (ms)", "Urinary Ca/creatinine",
                "GI mucosal injury index"))
  })

  output$clintab <- renderTable({
    d <- sim(); b <- base()$state
    f <- function(v) c(sprintf("%.2f", b[[v]]),
                       sprintf("%.2f", mean(d[[v]][d$time > max(d$time) - 7])))
    rbind(
      data.frame(Endpoint = "Serum K (mmol/L)",    Untreated = f("CK")[1],    `On treatment` = f("CK")[2],    check.names = FALSE),
      data.frame(Endpoint = "Serum Mg (mmol/L)",   Untreated = f("CMG")[1],   `On treatment` = f("CMG")[2],   check.names = FALSE),
      data.frame(Endpoint = "Serum HCO3 (mmol/L)", Untreated = f("CHCO3")[1], `On treatment` = f("CHCO3")[2], check.names = FALSE),
      data.frame(Endpoint = "eGFR (mL/min/1.73m2)",Untreated = f("EGFR")[1],  `On treatment` = f("EGFR")[2],  check.names = FALSE),
      data.frame(Endpoint = "QTc (ms)",            Untreated = f("QTC")[1],   `On treatment` = f("QTC")[2],   check.names = FALSE),
      data.frame(Endpoint = "Urinary PGE2 (x ULN)",Untreated = f("PGEU")[1],  `On treatment` = f("PGEU")[2],  check.names = FALSE)
    )
  })

  ## ---- tab 5 ---------------------------------------------------------------
  sctab <- eventReactive(input$runsc, {
    withProgress(message = "Running 12 scenarios", value = 0, {
      do.call(rbind, lapply(seq_along(BGS_SCENARIOS), function(i) {
        incProgress(1 / length(BGS_SCENARIOS))
        id <- names(BGS_SCENARIOS)[i]
        bw <- if (id %in% c("S8", "S9", "S10")) 12 else 60
        d <- bgs_run_scenario(id, BW = bw, days = 90)
        data.frame(ID = id, Regimen = BGS_SCENARIOS[[id]]$name,
                   `Weight (kg)` = bw,
                   K = round(bgs_tail(d, "CK"), 2),
                   Mg = round(bgs_tail(d, "CMG"), 2),
                   HCO3 = round(bgs_tail(d, "CHCO3"), 1),
                   eGFR = round(bgs_tail(d, "EGFR")),
                   `uPGE2` = round(bgs_tail(d, "PGEU"), 2),
                   `QTc` = round(bgs_tail(d, "QTC")),
                   check.names = FALSE, stringsAsFactors = FALSE)
      }))
    })
  }, ignoreNULL = TRUE)

  output$sctab <- renderTable({
    if (is.null(input$runsc) || input$runsc == 0)
      return(data.frame(Note = "Press 'Run all scenarios' (takes about a minute)"))
    sctab()
  })

  ## ---- tab 6 ---------------------------------------------------------------
  output$bio <- renderPlot({
    line_plot(sim(), c("PGEU", "PRA", "MRACT", "FECL", "FEMG", "SENS"),
              c("Urinary PGE2 (x ULN)", "Renin activity (x ULN)",
                "MR activity (x ULN)", "FE-Cl (%)", "FE-Mg (%)",
                "Macula densa NaCl signal"), ncol = 3)
  })

  ## ---- tab 7 ---------------------------------------------------------------
  dxres <- reactive({
    gs <- c("healthy", input$geno)
    do.call(rbind, lapply(unique(gs), function(g) {
      t1 <- bgs_diuretic_test(g, "thiazide")
      t2 <- bgs_diuretic_test(g, "furosemide")
      data.frame(Genotype = BGS_GENOTYPES[[g]]$label,
                 `Basal FE-Cl (%)` = round(unname(t1["basal"]), 2),
                 `Thiazide delta FE-Cl (%)` = round(unname(t1["delta"]), 2),
                 `Furosemide delta FE-Cl (%)` = round(unname(t2["delta"]), 2),
                 check.names = FALSE, stringsAsFactors = FALSE)
    }))
  })

  output$dxtab <- renderTable(dxres())

  output$dxplot <- renderPlot({
    r <- dxres()
    long <- data.frame(
      Genotype = rep(r$Genotype, 2),
      Test = rep(c("Thiazide", "Furosemide"), each = nrow(r)),
      Delta = c(r$`Thiazide delta FE-Cl (%)`, r$`Furosemide delta FE-Cl (%)`))
    ggplot(long, aes(Genotype, Delta, fill = Test)) +
      geom_col(position = "dodge") +
      geom_hline(yintercept = 2.3, linetype = 2, colour = "grey30") +
      annotate("text", x = 0.6, y = 2.6, hjust = 0, size = 3,
               label = "Colussi 2007 threshold 2.3 %") +
      labs(y = "Maximal rise in FE-Cl (%)", x = NULL) +
      scale_fill_manual(values = c(Thiazide = "#1f5f8b", Furosemide = "#b4582a")) +
      THEME
  })

  ## ---- tab 8 ---------------------------------------------------------------
  ltsim <- reactive({
    b <- bgs_baseline(input$geno, patient(), burn = 400)
    as.data.frame(mrgsim(b$mod, end = 365.25 * 10, delta = 30))
  })

  output$lt <- renderPlot({
    line_plot(ltsim(), c("EGFR", "NC", "NEPH", "HTS"),
              c("eGFR (mL/min/1.73m2)", "Nephrocalcinosis index",
                "Functioning nephron fraction", "Height (cm)"),
              xlab = "Days (10-year projection)")
  })

  output$lttab <- renderTable({
    d <- ltsim()
    data.frame(
      Endpoint = c("eGFR at 10 years (mL/min/1.73m2)",
                   "Nephrocalcinosis index at 10 years",
                   "Functioning nephron fraction at 10 years",
                   "Height gain over 10 years (cm)"),
      Value = c(sprintf("%.0f", d$EGFR[nrow(d)]), sprintf("%.2f", d$NC[nrow(d)]),
                sprintf("%.2f", d$NEPH[nrow(d)]),
                sprintf("%.1f", d$HTS[nrow(d)] - d$HTS[1])),
      stringsAsFactors = FALSE)
  })

  ## ---- tab 9 ---------------------------------------------------------------
  output$valtab <- renderTable({
    f <- "bgs_calibration.csv"
    if (!file.exists(f))
      return(data.frame(Note = "Run bgs_validate(write_csv = 'bgs_calibration.csv')"))
    v <- utils::read.csv(f, stringsAsFactors = FALSE)
    v$pass <- ifelse(v$pass, "PASS", "miss")
    v[, c("id", "type", "check", "model", "lo", "hi", "pass", "source")]
  })
}

shinyApp(ui, server)
