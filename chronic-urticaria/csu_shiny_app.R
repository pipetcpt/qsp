## ============================================================
## Chronic Spontaneous Urticaria (CSU) - QSP dashboard (v2)
## ------------------------------------------------------------
## 9 tabs: Patient profile | Drug PK | IgE & FceRI | Mast cell &
##         mediators | Clinical endpoints | Scenario comparison |
##         Biomarkers | Virtual population | About
##
## The app SOURCES csu_model_code.R; it does not carry its own copy
## of the equations (v1 embedded a second, different and non-compiling
## model, so the dashboard and the scenario script disagreed).
##
## Run:  Rscript -e 'shiny::runApp("csu_shiny_app.R", port = 8100)'
## Needs only shiny + mrgsolve + ggplot2 + dplyr + tidyr, all of which
## the rest of this library already uses.
## ============================================================
suppressMessages({
  library(shiny); library(mrgsolve); library(ggplot2)
  library(dplyr);  library(tidyr)
})

## locate the model next to this file whether the app is launched from
## the directory itself or from the repository root
.csu_here <- function() {
  for (p in c("csu_model_code.R", "chronic-urticaria/csu_model_code.R"))
    if (file.exists(p)) return(p)
  stop("csu_model_code.R not found; run the app from its own directory")
}
source(.csu_here())
.csu_cal <- sub("csu_model_code.R", "csu_calibrated_params.R", .csu_here())
if (file.exists(.csu_cal)) {
  source(.csu_cal)
  csu_mod <- param(csu_mod, csu_fitted)
}

THEME <- theme_bw(base_size = 12) +
  theme(legend.position = "bottom", strip.background = element_rect(fill = "grey92"))

REGIMENS <- c("No treatment"                       = "none",
              "Cetirizine 10 mg QD"                = "ah1",
              "Cetirizine 40 mg/day (4x updosing)" = "ah4",
              "Omalizumab 150 mg q4w + AH"         = "oma150",
              "Omalizumab 300 mg q4w + AH"         = "oma300",
              "Omalizumab 300 mg, stopped at wk 24"= "omastop",
              "Remibrutinib 25 mg BID + AH"        = "rem",
              "Dupilumab 300 mg q2w + AH"          = "dup",
              "Ciclosporin 150 mg BID + AH"        = "csa")

reg_args <- function(key, weeks) {
  switch(key,
    none    = list(weeks = weeks),
    ah1     = list(weeks = weeks, ah_mg = 10),
    ah4     = list(weeks = weeks, ah_mg = 40),
    oma150  = list(weeks = weeks, ah_mg = 10, oma_mg = 150),
    oma300  = list(weeks = weeks, ah_mg = 10, oma_mg = 300),
    omastop = list(weeks = weeks, ah_mg = 10, oma_mg = 300, oma_stop_wk = 24),
    rem     = list(weeks = weeks, ah_mg = 10, rem_mg = 25),
    dup     = list(weeks = weeks, ah_mg = 10, dup_mg = 300),
    csa     = list(weeks = weeks, ah_mg = 10, csa_mg = 150))
}

ui <- fluidPage(
  titlePanel("Chronic Spontaneous Urticaria - QSP model (v2)"),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      h4("Patient"),
      selectInput("endotype", "Endotype",
                  c("Type I autoallergic (IgE)" = "0",
                    "Type IIb autoimmune (IgG anti-FceRI)" = "1")),
      sliderInput("drive", "Autoreactive drive (disease severity)",
                  0.4, 4.0, unname(as.numeric(param(csu_mod)["AutoDrive0"])), step = 0.05),
      sliderInput("ige", "Baseline free IgE (IU/mL)", 5, 1000, 127, step = 5),
      sliderInput("fnonh", "Non-histaminergic share of itch", 0.05, 0.85, 0.38, step = 0.01),
      sliderInput("find", "IgE-independent share of the drive", 0.01, 0.70, 0.15, step = 0.01),
      sliderInput("remit", "Spontaneous remission rate (/h)", 0, 3e-3, 1e-3, step = 1e-4),
      hr(),
      h4("Treatment"),
      selectInput("reg", "Regimen", REGIMENS, selected = "oma300"),
      sliderInput("weeks", "Follow-up (weeks)", 4, 52, 26, step = 2),
      hr(),
      h4("Scenario comparison / population"),
      checkboxGroupInput("cmp", "Arms to compare",
                         REGIMENS, selected = c("ah1", "oma300", "rem", "dup")),
      sliderInput("npop", "Virtual population size", 50, 400, 150, step = 50),
      helpText("All simulations run the equations in csu_model_code.R.")
    ),
    mainPanel(
      width = 9,
      tabsetPanel(
        id = "tabs",
        tabPanel("Patient profile", br(), tableOutput("profile"),
                 plotOutput("p_profile", height = "420px")),
        tabPanel("Drug PK",            br(), plotOutput("p_pk",      height = "520px")),
        tabPanel("IgE & FceRI",        br(), plotOutput("p_ige",     height = "520px")),
        tabPanel("Mast cell & mediators", br(), plotOutput("p_med",  height = "520px")),
        tabPanel("Clinical endpoints", br(), plotOutput("p_uas",     height = "420px"),
                 tableOutput("t_end")),
        tabPanel("Scenario comparison", br(), plotOutput("p_cmp",    height = "460px"),
                 tableOutput("t_cmp")),
        tabPanel("Biomarkers",         br(), plotOutput("p_bio",     height = "520px")),
        tabPanel("Virtual population", br(), plotOutput("p_pop",     height = "420px"),
                 tableOutput("t_pop")),
        tabPanel("About",              br(), uiOutput("about"))
      )
    )
  )
)

server <- function(input, output, session) {

  patient <- reactive({
    list(typeIIb    = as.numeric(input$endotype),
         AutoDrive0 = input$drive,
         IgE0       = input$ige * 2.4 / (190000 * 1e-9 * 1e6),  # IU/mL -> nM
         f_nonH     = input$fnonh,
         f_IgEind   = input$find,
         k_remit    = input$remit)
  })

  sim <- reactive({
    a <- reg_args(input$reg, input$weeks)
    do.call(csu_simulate, c(list(delta = 6, par = patient()), a))
  })

  cmp <- reactive({
    keys <- input$cmp
    validate(need(length(keys) > 0, "Select at least one arm to compare."))
    bind_rows(lapply(keys, function(k) {
      d <- do.call(csu_simulate, c(list(delta = 12, par = patient()),
                                   reg_args(k, input$weeks)))
      d$arm <- names(REGIMENS)[match(k, REGIMENS)]
      d
    }))
  })

  pop <- reactive({
    v  <- csu_vpop(input$npop)
    vs <- csu_screen(v)
    validate(need(nrow(vs) > 5, "Too few patients met the entry criterion."))
    bind_rows(lapply(input$cmp, function(k) {
      d <- do.call(csu_sim_pop, c(list(vpop = vs, delta = 84), reg_args(k, 12)))
      d$arm <- names(REGIMENS)[match(k, REGIMENS)]
      d
    }))
  })

  at <- function(d, w) d[which.min(abs(d$week - w)), ]

  output$profile <- renderTable({
    d <- sim(); b <- at(d, 0); e <- at(d, input$weeks)
    data.frame(
      Quantity = c("Endotype", "Baseline UAS7", "Baseline ISS7 / HSS7",
                   "Baseline free IgE (IU/mL)", "Baseline basophils (/uL)",
                   paste0("UAS7 at week ", input$weeks),
                   "Change in UAS7", "Well controlled (UAS7 <= 6)"),
      Value = c(ifelse(input$endotype == "1", "Type IIb autoimmune", "Type I autoallergic"),
                sprintf("%.0f", b$UAS7),
                sprintf("%.0f / %.0f", b$ISS7, b$HSS7),
                sprintf("%.0f", b$IgE_IU), sprintf("%.1f", b$Baso),
                sprintf("%.0f", e$UAS7), sprintf("%.1f", e$UAS7 - b$UAS7),
                ifelse(e$UAS7 <= 6, "yes", "no")))
  })

  output$p_profile <- renderPlot({
    d <- sim() %>%
      select(week, UAS7, ISS7, HSS7, UCT) %>%
      pivot_longer(-week)
    ggplot(d, aes(week, value)) + geom_line(linewidth = 0.9, colour = "#B5283C") +
      facet_wrap(~name, scales = "free_y") +
      labs(x = "Week", y = NULL, title = "Disease activity for this patient") + THEME
  })

  output$p_pk <- renderPlot({
    d <- sim() %>%
      select(week, CONC_AH, CONC_OMA, CONC_DUP, CONC_REM, CONC_CSA) %>%
      pivot_longer(-week) %>%
      mutate(name = recode(name,
        CONC_AH = "Cetirizine (mg/L)", CONC_OMA = "Omalizumab (mg/L)",
        CONC_DUP = "Dupilumab (mg/L)", CONC_REM = "Remibrutinib (mg/L)",
        CONC_CSA = "Ciclosporin (mg/L)")) %>%
      group_by(name) %>% filter(max(value) > 0) %>% ungroup()
    validate(need(nrow(d) > 0, "No drug is given in this regimen."))
    ggplot(d, aes(week, value)) + geom_line(linewidth = 0.8, colour = "#1F6FB4") +
      facet_wrap(~name, scales = "free_y") +
      labs(x = "Week", y = "Plasma concentration", title = "Drug exposure") + THEME
  })

  output$p_ige <- renderPlot({
    d <- sim() %>%
      transmute(week, `Free IgE (IU/mL)` = IgE_IU,
                `IgE suppression (%)` = IgE_sup,
                `IgE:omalizumab complex (nM)` = IgE_cpx,
                `FceRI density (rel.)` = FceRI) %>%
      pivot_longer(-week)
    ggplot(d, aes(week, value)) + geom_line(linewidth = 0.9, colour = "#2E7D5B") +
      facet_wrap(~name, scales = "free_y") +
      labs(x = "Week", y = NULL,
           title = "Anti-IgE arm: free IgE falls in days, FceRI follows over weeks") + THEME
  })

  output$p_med <- renderPlot({
    d <- sim() %>%
      transmute(week, `Granule content (rel.)` = Gran,
                `Active BTK (fraction)` = BTKa,
                `Skin histamine (nM)` = Hskin,
                `Plasma histamine (nM)` = Hplas,
                `cysLT / PAF (nM)` = LTskin,
                `IL-31 (nM)` = IL31) %>%
      pivot_longer(-week)
    ggplot(d, aes(week, value)) + geom_line(linewidth = 0.9, colour = "#7A4FA3") +
      facet_wrap(~name, scales = "free_y") +
      labs(x = "Week", y = NULL, title = "Mast cell and mediators") + THEME
  })

  output$p_uas <- renderPlot({
    d <- sim()
    ggplot(d, aes(week, UAS7)) +
      geom_hline(yintercept = 6, linetype = "dashed", colour = "#2E7D5B") +
      geom_hline(yintercept = 16, linetype = "dotted", colour = "grey40") +
      geom_line(linewidth = 1, colour = "#B5283C") +
      annotate("text", x = 0, y = 7.4, label = "well controlled (UAS7 <= 6)",
               hjust = 0, size = 3.4, colour = "#2E7D5B") +
      annotate("text", x = 0, y = 17.4, label = "moderate-to-severe threshold",
               hjust = 0, size = 3.4, colour = "grey40") +
      scale_y_continuous(limits = c(0, 42), breaks = seq(0, 42, 7)) +
      labs(x = "Week", y = "UAS7", title = "Urticaria Activity Score") + THEME
  })

  output$t_end <- renderTable({
    d <- sim(); b <- at(d, 0)
    wks <- c(4, 12, 24, input$weeks)
    wks <- sort(unique(wks[wks <= input$weeks]))
    do.call(rbind, lapply(wks, function(w) {
      x <- at(d, w)
      data.frame(Week = w, UAS7 = round(x$UAS7), ISS7 = round(x$ISS7),
                 HSS7 = round(x$HSS7), `Change in UAS7` = round(x$UAS7 - b$UAS7, 1),
                 UCT = round(x$UCT, 1),
                 `Well controlled` = ifelse(x$UAS7 <= 6, "yes", "no"),
                 check.names = FALSE)
    }))
  })

  output$p_cmp <- renderPlot({
    ggplot(cmp(), aes(week, UAS7, colour = arm)) +
      geom_hline(yintercept = 6, linetype = "dashed", colour = "grey40") +
      geom_line(linewidth = 0.9) +
      scale_y_continuous(limits = c(0, 42), breaks = seq(0, 42, 7)) +
      labs(x = "Week", y = "UAS7", colour = NULL,
           title = "Treatment scenarios for this patient") +
      THEME + guides(colour = guide_legend(nrow = 3))
  })

  output$t_cmp <- renderTable({
    cmp() %>% group_by(arm) %>%
      summarise(`Baseline UAS7` = round(first(UAS7)),
                `UAS7 wk12`     = round(UAS7[which.min(abs(week - 12))]),
                `UAS7 final`    = round(last(UAS7)),
                `Change`        = round(last(UAS7) - first(UAS7), 1),
                .groups = "drop")
  })

  output$p_bio <- renderPlot({
    d <- sim() %>%
      transmute(week, `Blood basophils (/uL)` = Baso,
                `Type-2 tone (rel.)` = T2,
                `Autoreactive drive (rel.)` = AutoD,
                `Free IgE (IU/mL)` = IgE_IU) %>%
      pivot_longer(-week)
    ggplot(d, aes(week, value)) + geom_line(linewidth = 0.9, colour = "#C2622B") +
      facet_wrap(~name, scales = "free_y") +
      labs(x = "Week", y = NULL,
           title = "Biomarkers: basopenia resolves as mast-cell activation falls") + THEME
  })

  output$p_pop <- renderPlot({
    d <- pop() %>% filter(abs(week - 12) < 1e-6)
    ggplot(d, aes(UAS7, fill = arm)) +
      geom_histogram(binwidth = 3, position = "identity", alpha = 0.55, colour = NA) +
      geom_vline(xintercept = 6, linetype = "dashed") +
      facet_wrap(~arm) +
      labs(x = "UAS7 at week 12", y = "Patients", fill = NULL,
           title = "Week-12 UAS7 distribution in the virtual population") +
      THEME + theme(legend.position = "none")
  })

  output$t_pop <- renderTable({
    b <- pop() %>% filter(week == 0) %>% select(ID, arm, UAS7_0 = UAS7)
    w <- pop() %>% filter(abs(week - 12) < 1e-6) %>% select(ID, arm, UAS7, WCU, CRS)
    merge(b, w, by = c("ID", "arm")) %>% group_by(arm) %>%
      summarise(N = n(),
                `Baseline UAS7`  = round(mean(UAS7_0), 1),
                `Change at wk12` = round(mean(UAS7 - UAS7_0), 1),
                `UAS7 <= 6 (%)`  = round(100 * mean(WCU), 1),
                `UAS7 = 0 (%)`   = round(100 * mean(CRS), 1),
                .groups = "drop")
  })

  output$about <- renderUI(HTML(
    "<h4>What this model is</h4>
     <p>A 26-compartment QSP model of chronic spontaneous urticaria. Two
     autoimmune endotypes (type I IgE-autoallergy and type IIb IgG
     anti-FceRI) converge on FceRI, BTK and mast-cell degranulation;
     histamine, cysLT/PAF and IL-31 then drive a wheal state and an itch
     state that are mapped onto ISS7, HSS7 and UAS7.</p>
     <h4>Where the drugs act</h4>
     <ul>
     <li><b>H1-antihistamine</b> blocks the histamine-dependent part of the
         symptom signal only - not the mast cell - which is why it cannot
         remove the non-histaminergic component.</li>
     <li><b>Omalizumab</b> binds free IgE (KD 1 nM); FceRI then decays with
         its own ~7-day turnover, so the response has a fast and a slow arm.</li>
     <li><b>Remibrutinib</b> inactivates BTK covalently: short plasma
         half-life, long occupancy, fast symptom response.</li>
     <li><b>Dupilumab</b> lowers type-2 tone, so IgE and IL-31 fall slowly.</li>
     <li><b>Ciclosporin</b> suppresses mediator release directly.</li>
     </ul>
     <h4>Calibration</h4>
     <p>The symptom map and the population spread are fitted in
     <code>csu_calibrate.R</code> to ASTERIA I (PMID 25046337), REMIX-1/2
     (PMID 40043237) and the PEARL baseline severity (PMID 38008109).
     Every reference in <code>csu_references.md</code> has been checked
     against PubMed. See <code>csu_validation_report.md</code> for what the
     model reproduces and what it misses.</p>"))
}

shinyApp(ui, server)
