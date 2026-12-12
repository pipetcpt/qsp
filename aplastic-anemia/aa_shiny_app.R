# =============================================================================
#  aa_shiny_app.R — Acquired aplastic anaemia QSP dashboard (v2)
#  후천성 재생불량성 빈혈 QSP 대시보드
#
#  Tabs
#    1  Patient profile       환자 프로파일 (severity at diagnosis, Camitta class)
#    2  Pharmacokinetics      약동학 (hATG, rATG, ciclosporin, eltrombopag, G-CSF, danazol)
#    3  Immune & stem cells   면역·조혈모세포 (Teff/Treg switch, HSPC, PNH clone, donor)
#    4  Clinical endpoints    임상 종말점 (Hb, ANC, platelets, transfusions, survival)
#    5  Scenario comparison   시나리오 비교 (14-scenario library)
#    6  Biomarkers            바이오마커 (IFN-gamma, EPO, TPO, ARC, cellularity, telomere)
#    7  Virtual trials        가상 임상시험 (Scheinberg 2011, RACE, Townsley, Olnes)
#    8  Model notes           모델 설명 · 가정 · 한계
#
#  Run with:  shiny::runApp("aplastic-anemia/aa_shiny_app.R")
#  The app sources aa_sim.R, so it runs the same compiled model as the
#  validation suite.  Only shiny, mrgsolve, dplyr, tidyr and ggplot2 are needed.
# =============================================================================

library(shiny)
library(mrgsolve)
library(dplyr)
library(tidyr)
library(ggplot2)

AA_DIR <- if (dir.exists("aplastic-anemia")) "aplastic-anemia" else "."
source(file.path(AA_DIR, "aa_sim.R"), local = TRUE)
invisible(aa_model())

THEME <- theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        strip.text = element_text(face = "bold"))
PAL <- c("#2b6cb0", "#c05621", "#2f855a", "#9b2c2c", "#6b46c1", "#b7791f", "#319795", "#4a5568")

sev_class <- function(anc, plt, arc) {
  n <- (anc < 0.5) + (plt < 20) + (arc < 60)
  if (n >= 2 && anc < 0.2) "Very severe (VSAA)" else if (n >= 2) "Severe (SAA)" else "Non-severe"
}

ui <- fluidPage(
  titlePanel("Acquired aplastic anaemia — QSP simulator (v2)"),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Patient"),
      sliderInput("hdx", "HSPC pool at diagnosis (fraction of normal)", 0.01, 0.13, 0.06, 0.005),
      sliderInput("rh", "HSPC regeneration rate (/day)", 0.003, 0.04, 0.010, 0.001),
      sliderInput("hcap", "Residual marrow capacity (fraction of normal)", 0.15, 1, 0.45, 0.05),
      sliderInput("rt", "Autoreactive T-cell expansion rate (/day)", 0.075, 0.25, 0.12, 0.005),
      sliderInput("rdx", "Treg at diagnosis (vs healthy)", 0.2, 0.9, 0.5, 0.05),
      sliderInput("pnh", "PNH clone at diagnosis (%)", 0, 25, 1, 0.5),
      sliderInput("tel", "Telomere length vs age median (kb)", -2, 1.5, 0, 0.1),
      checkboxInput("eas", "East Asian (eltrombopag exposure ~2x)", FALSE),
      h4("Treatment"),
      selectInput("atg", "ATG", c("None" = "none", "Horse ATG 40 mg/kg x 4 d" = "h", "Rabbit ATG 3.5 mg/kg x 5 d" = "r"), "h"),
      numericInput("csa", "Ciclosporin (mg/kg/day, 0 = none)", 5, 0, 12, 0.5),
      sliderInput("csadur", "Ciclosporin full dose (months)", 1, 24, 6, 1),
      sliderInput("csatap", "Then taper over (months)", 0, 24, 0, 1),
      numericInput("epag", "Eltrombopag (mg/day, 0 = none)", 150, 0, 300, 25),
      sliderInput("epagwin", "Eltrombopag from / to (day)", 0, 730, c(14, 183), 1),
      checkboxInput("gcsf", "G-CSF 5 ug/kg/d, day 7-90", FALSE),
      numericInput("dan", "Danazol (mg/day, 0 = none)", 0, 0, 800, 100),
      checkboxInput("hsct", "Matched-sibling HSCT", FALSE),
      sliderInput("hsctday", "HSCT graft day", 14, 365, 30, 1),
      sliderInput("horizon", "Horizon (months)", 6, 60, 36, 6)
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("1 Patient profile", br(), tableOutput("profile"), plotOutput("p_profile", height = 300),
                 helpText("Diagnosis state is the untreated, transfusion-supported fixed point of the model for these parameters.")),
        tabPanel("2 Pharmacokinetics", br(), plotOutput("p_pk", height = 520), tableOutput("pk_tab")),
        tabPanel("3 Immune & stem cells", br(), plotOutput("p_pd", height = 560)),
        tabPanel("4 Clinical endpoints", br(), plotOutput("p_clin", height = 560), tableOutput("clin_tab")),
        tabPanel("5 Scenario comparison", br(),
                 checkboxGroupInput("scen", NULL, setNames(names(AA_SCENARIOS), paste(names(AA_SCENARIOS), sapply(AA_SCENARIOS, `[[`, "label"))),
                                    selected = c("S01", "S04", "S05", "S06", "S10"), inline = FALSE),
                 plotOutput("p_scen", height = 520), tableOutput("scen_tab")),
        tabPanel("6 Biomarkers", br(), plotOutput("p_bio", height = 560)),
        tabPanel("7 Virtual trials", br(),
                 fluidRow(column(4, selectInput("trial", "Trial", c(
                   "Scheinberg 2011: hATG vs rATG (+CsA 10 mg/kg)" = "sch",
                   "RACE: hATG + CsA +/- eltrombopag d14" = "race",
                   "Townsley 2017 cohort 3 vs historical" = "town",
                   "Tichelli 2011: +/- G-CSF" = "gcsf",
                   "CsA stop at 6 mo vs 12-month taper" = "taper"))),
                          column(3, numericInput("nvp", "Virtual patients per arm", 150, 50, 400, 50)),
                          column(3, br(), actionButton("go", "Run trial"))),
                 plotOutput("p_trial", height = 420), tableOutput("trial_tab"),
                 helpText("Each arm uses the same virtual population (seed 2026). 150 patients per arm take ~10-20 s.")),
        tabPanel("8 Model notes", br(), uiOutput("notes"))
      )
    )
  )
)

server <- function(input, output, session) {

  params <- reactive({
    list(H_DX = input$hdx, RH = input$rh, HCAP = max(input$hcap, input$hdx * 1.5), RT = input$rt, R_DX = input$rdx,
         PNH0 = input$pnh / 100, TEL0 = input$tel, EAS = as.numeric(input$eas))
  })
  regimen <- reactive({
    r <- list()
    if (input$atg == "h") r$hatg <- TRUE
    if (input$atg == "r") r$ratg <- TRUE
    if (isTRUE(input$csa > 0)) r$csa <- c(input$csa, 0, input$csadur * M, input$csatap * M)
    if (isTRUE(input$epag > 0)) r$epag <- c(input$epag, input$epagwin[1], max(input$epagwin[2], input$epagwin[1] + 1))
    if (isTRUE(input$gcsf)) r$gcsf <- c(5, 7, 90)
    if (isTRUE(input$dan > 0)) r$dan <- c(input$dan, 0, input$horizon * M)
    if (isTRUE(input$hsct)) r$hsct <- input$hsctday
    r
  })
  sim <- reactive({
    shiny::req(input$hdx, input$horizon)
    aa_run(params = params(), reg = regimen(), end = input$horizon * M, delta = 1)
  })
  base <- reactive({ aa_run(params = params(), reg = list(), end = 1, delta = 1)[1, ] })

  # ---- 1 profile ----
  output$profile <- renderTable({
    b <- base()
    data.frame(Measure = c("Haemoglobin (g/dL, transfused)", "Native haemoglobin (g/dL)", "ANC (10^9/L)", "Platelets, native (10^9/L)",
                           "Reticulocytes (10^9/L)", "Marrow cellularity (%)", "Red-cell units / month", "Severity"),
               Value = c(sprintf("%.1f", b$Hgb), sprintf("%.1f", b$Hgb_nat), sprintf("%.2f", b$ANC), sprintf("%.0f", b$PLT_nat),
                         sprintf("%.0f", b$ARC), sprintf("%.0f", b$CELL),
                         sprintf("%.1f", 30.4 * b$TXRBC), sev_class(b$ANC, b$PLT_nat, b$ARC)))
  })
  output$p_profile <- renderPlot({
    b <- base()
    df <- data.frame(lineage = c("Neutrophils", "Platelets", "Reticulocytes", "HSPC pool"),
                     pct = 100 * c(b$ANC / 3.5, b$PLT_nat / 250, b$ARC / 70, b$HT))
    ggplot(df, aes(lineage, pct)) + geom_col(fill = PAL[1], width = 0.6) + geom_hline(yintercept = 100, linetype = 2) +
      labs(x = NULL, y = "% of normal") + coord_flip() + THEME
  })

  # ---- 2 PK ----
  output$p_pk <- renderPlot({
    d <- sim(); d <- d[d$time <= min(max(d$time), 120), ]
    long <- d %>% transmute(day = time, `Horse ATG (ug/mL)` = CHA, `Rabbit ATG (ug/mL)` = CRA, `Ciclosporin (ng/mL)` = CCSA,
                            `Eltrombopag (ug/mL)` = CEP, `G-CSF (ng/mL)` = CG, `Danazol (ng/mL)` = CDAN) %>%
      pivot_longer(-day) %>% group_by(name) %>% filter(max(value) > 1e-6)
    shiny::validate(shiny::need(nrow(long) > 0, "No drug selected."))
    ggplot(long, aes(day, value)) + geom_line(colour = PAL[1]) + facet_wrap(~name, scales = "free_y", ncol = 2) +
      labs(x = "Day", y = NULL, title = "Concentrations, first 120 days") + THEME
  })
  output$pk_tab <- renderTable({
    data.frame(Drug = c("Horse ATG", "Rabbit ATG", "Ciclosporin (Neoral-type)", "Eltrombopag", "Filgrastim", "Danazol"),
               Model = c("1-cmt, t1/2 5.7 d", "2-cmt, above EC50 ~1 month", "oral 2-cmt, trough ~160 ng/mL at 5 mg/kg/d",
                         "oral 1-cmt, t1/2 ~30 h, AUC 168 ug.h/mL at 75 mg", "SC, t1/2 3.5 h", "oral, t1/2 ~10 h"),
               Source = c("ATGAM label", "Feng 2014", "Neoral label; EBMT/BSH target", "Promacta label; Farrell 2014", "label", "label"))
  })

  # ---- 3 PD ----
  output$p_pd <- renderPlot({
    d <- sim()
    long <- d %>% transmute(month, `Autoreactive Teff (1 = diagnosis)` = TEFF, `Treg (1 = healthy)` = TREG,
                            `HSPC pool, total (fraction)` = HT, `PNH clone (% of HSPC)` = 100 * PNHF,
                            `Donor chimerism (%)` = 100 * CHIM, `IFN-gamma (pg/mL)` = IFNG) %>% pivot_longer(-month)
    ggplot(long, aes(month, value)) + geom_line(colour = PAL[2]) + facet_wrap(~name, scales = "free_y", ncol = 2) +
      labs(x = "Month", y = NULL) + THEME
  })

  # ---- 4 clinical ----
  output$p_clin <- renderPlot({
    d <- sim()
    long <- d %>% transmute(month, `Hb measured (g/dL)` = Hgb, `Hb native (g/dL)` = Hgb_nat, `ANC (10^9/L)` = ANC,
                            `Platelets native (10^9/L)` = PLT_nat, `Red-cell units (cumulative)` = CRBCU, `Survival (%)` = 100 * SURV) %>%
      pivot_longer(-month)
    ref <- data.frame(name = c("Hb native (g/dL)", "ANC (10^9/L)", "ANC (10^9/L)", "Platelets native (10^9/L)", "Platelets native (10^9/L)"),
                      y = c(10, 0.5, 1, 20, 100))
    ggplot(long, aes(month, value)) + geom_line(colour = PAL[3]) +
      geom_hline(data = ref, aes(yintercept = y), linetype = 3, colour = "grey40") +
      facet_wrap(~name, scales = "free_y", ncol = 2) + labs(x = "Month", y = NULL, caption = "Dotted: response / CR thresholds") + THEME
  })
  output$clin_tab <- renderTable({
    d <- sim(); ms <- c(3, 6, 12, 24, 36); ms <- ms[ms <= input$horizon]
    do.call(rbind, lapply(ms, function(m) { r <- d[which.min(abs(d$time - m * M)), ]
      data.frame(Month = m, `Response (NIH)` = ifelse(r$RESP > 0.5, "yes", "no"), `Transfusion-free PR` = ifelse(r$PRTI > 0.5, "yes", "no"),
                 CR = ifelse(r$CR > 0.5, "yes", "no"), Survival = sprintf("%.0f %%", 100 * r$SURV),
                 `Clonal evolution risk` = sprintf("%.1f %%", 100 * r$CEV), check.names = FALSE) }))
  })

  # ---- 5 scenarios ----
  scen_runs <- reactive({
    shiny::req(input$scen)
    bind_rows(lapply(input$scen, function(id) aa_run(id, params = list(), end = 36 * M, delta = 3)))
  })
  output$p_scen <- renderPlot({
    d <- scen_runs()
    long <- d %>% transmute(month, label, `HSPC pool` = HT, `ANC (10^9/L)` = ANC, `Platelets native (10^9/L)` = PLT_nat,
                            `Survival (%)` = 100 * SURV) %>% pivot_longer(-c(month, label))
    ggplot(long, aes(month, value, colour = label)) + geom_line() + facet_wrap(~name, scales = "free_y", ncol = 2) +
      scale_colour_manual(values = rep(PAL, 2)) + labs(x = "Month", y = NULL, colour = NULL) + THEME +
      guides(colour = guide_legend(ncol = 2))
  })
  output$scen_tab <- renderTable({
    d <- scen_runs()
    d %>% group_by(label) %>% summarise(`HSPC 6 mo` = sprintf("%.2f", HT[which.min(abs(time - 6 * M))]),
                                        `Platelets 6 mo` = sprintf("%.0f", PLT_nat[which.min(abs(time - 6 * M))]),
                                        `Red-cell units by 24 mo` = sprintf("%.0f", CRBCU[which.min(abs(time - 24 * M))]),
                                        `Survival 36 mo` = sprintf("%.0f %%", 100 * SURV[which.max(time)]))
  })

  # ---- 6 biomarkers ----
  output$p_bio <- renderPlot({
    d <- sim()
    long <- d %>% transmute(month, `EPO (mU/mL)` = EPO, `TPO (pg/mL)` = TPO, `Reticulocytes (10^9/L)` = ARC,
                            `Marrow cellularity (%)` = CELL, `Telomere vs median (kb)` = TEL, `Clonal evolution, cumulative (%)` = 100 * CEV) %>%
      pivot_longer(-month)
    ggplot(long, aes(month, value)) + geom_line(colour = PAL[5]) + facet_wrap(~name, scales = "free_y", ncol = 2) +
      labs(x = "Month", y = NULL, caption = "EPO, TPO and IFN-gamma are display read-outs derived from model states") + THEME
  })

  # ---- 7 virtual trials ----
  trial <- eventReactive(input$go, {
    vp <- aa_vpop(input$nvp)
    NIH10 <- c(10, 0, 6 * M, 0)
    arms <- switch(input$trial,
      sch   = list(`hATG + CsA` = list(hatg = TRUE, csa = NIH10), `rATG + CsA` = list(ratg = TRUE, csa = NIH10)),
      race  = list(`hATG + CsA` = AA_SCENARIOS$S04$reg, `+ eltrombopag d14-6 mo` = AA_SCENARIOS$S06$reg),
      town  = list(`Historical hATG + CsA` = list(hatg = TRUE, csa = NIH10), `+ eltrombopag d1-6 mo` = list(hatg = TRUE, csa = c(6, 0, 6 * M, 0), epag = c(150, 0, 6 * M))),
      gcsf  = list(`hATG + CsA` = AA_SCENARIOS$S04$reg, `+ G-CSF` = AA_SCENARIOS$S08$reg),
      taper = list(`CsA stop at 6 mo` = AA_SCENARIOS$S04$reg, `12-month taper` = AA_SCENARIOS$S09$reg))
    withProgress(message = "Simulating virtual trial", value = 0, {
      bind_rows(lapply(names(arms), function(a) { incProgress(1 / length(arms))
        d <- suppressWarnings(aa_vp_run(vp, arms[[a]], times = c(0, 3, 6, 12, 24, 36) * M)); d$arm <- a; d }))
    })
  })
  output$p_trial <- renderPlot({
    d <- trial()
    s <- d %>% group_by(arm, month = time / M) %>% summarise(`Response (NIH)` = mean(RESP), `Transfusion-free PR` = mean(PRTI),
                                                              `Complete response` = mean(CR), Survival = mean(SURV), .groups = "drop") %>%
      pivot_longer(-c(arm, month))
    ggplot(s, aes(month, 100 * value, colour = arm)) + geom_line(linewidth = 0.9) + facet_wrap(~name, ncol = 2) +
      scale_colour_manual(values = PAL) + labs(x = "Month", y = "% of patients", colour = NULL) + THEME
  })
  output$trial_tab <- renderTable({
    d <- trial()
    bind_rows(lapply(split(d, d$arm), function(x) data.frame(Arm = x$arm[1],
      `Response 6 mo` = sprintf("%.0f %%", 100 * mean(x$RESP[abs(x$time - 6 * M) < 0.01])),
      `TF-PR 6 mo` = sprintf("%.0f %%", 100 * mean(x$PRTI[abs(x$time - 6 * M) < 0.01])),
      `CR ever by 24 mo` = sprintf("%.0f %%", 100 * aa_ever(x, "CR", 24)),
      `Relapse 6-36 mo` = sprintf("%.0f %%", 100 * aa_relapse(x, 6, 36)),
      `Survival 24 mo` = sprintf("%.0f %%", 100 * mean(x$SURV[abs(x$time - 24 * M) < 0.01])), check.names = FALSE)))
  })

  # ---- 8 notes ----
  output$notes <- renderUI(HTML(paste0(
    "<h4>Structure</h4><p>36 ODE states, time in days. Autoreactive effector T cells (Teff) and regulatory T cells (Treg) form a ",
    "mutual-inhibition switch; Teff kill the haematopoietic stem/progenitor pool (HSPC) and IFN-gamma blunts its self-renewal. ",
    "Blood counts follow from the HSPC pool through erythroid, granulocytic and megakaryocytic transit chains with EPO-, G-CSF- and ",
    "TPO-type feedback. Transfusions are a controller on the measured Hb and platelet count. Survival integrates infection ",
    "(ANC) and bleeding (platelet) hazards plus transplant toxicity.</p>",
    "<h4>Calibrated assumptions (not emergent)</h4><ul>",
    "<li>Rabbit ATG inferiority (Scheinberg 2011) is reproduced by two hypotheses: deeper Treg depletion and an anti-progenitor effect ",
    "of rabbit antibodies. The mechanism is not established.</li>",
    "<li>Eltrombopag acts on the HSPC through an IFN-gamma-insensitive route (Alvarado 2019); per-patient sensitivity is spread so that ",
    "about 40 % of refractory patients respond (Olnes 2012, Desmond 2014).</li>",
    "<li>PNH-negative patients carry a lower regenerative rate in the virtual population, which reproduces the PNH+ advantage (Sugimori 2006).</li>",
    "<li>Clonal evolution is a hazard scaled by telomere length and regenerative stress; it is not a mechanistic model of MDS.</li></ul>",
    "<h4>Known misses</h4><p>Responses at 3 months are slower than in NIH cohorts; ATG without ciclosporin and ciclosporin alone in ",
    "non-severe AA respond too often / too rarely relative to Frickhofen 1991 and Marsh 1999; untreated survival is that of modern ",
    "supportive care, not the 1970s (Camitta 1976). See aa_validation_report.md.</p>",
    "<p><b>Research and teaching use only; not for clinical decisions.</b></p>")))
}

shinyApp(ui, server)
