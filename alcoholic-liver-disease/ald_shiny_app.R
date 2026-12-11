## =====================================================================
## Alcohol-related liver disease (ALD) — interactive QSP dashboard
## =====================================================================
## Version 2.0 (2026-12-11).  The app does NOT contain its own copy of
## the model: it reads ald_mrgsolve_model.R and evaluates only the part
## above the analysis sections, so the ODEs, parameters and dosing
## helpers are exactly the ones that were calibrated.
##
##   Rscript -e "shiny::runApp('alcoholic-liver-disease/ald_shiny_app.R')"
## =====================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(mrgsolve)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

## ---------------------------------------------------------------------
## Load the model definition and the dosing helpers from the model file
## ---------------------------------------------------------------------
model_file <- local({
  here <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) ".")
  if (is.null(here) || !length(here)) here <- "."
  cands <- c("ald_mrgsolve_model.R",
             file.path("alcoholic-liver-disease", "ald_mrgsolve_model.R"),
             file.path(here, "ald_mrgsolve_model.R"))
  cands <- cands[file.exists(cands)]
  if (!length(cands)) stop("ald_mrgsolve_model.R not found")
  cands[1]
})

src   <- readLines(model_file)
stop1 <- grep("^## 1\\. Structural check", src)[1]      # end of the model definition
h0    <- grep("^drink_events <- function", src)[1]      # the two dosing helpers
h1    <- grep("^## 2a\\. Single-dose ethanol PK", src)[1] - 2
## the model itself (parameters, ODEs, mcode) and nothing that runs an analysis
eval(parse(text = paste(src[1:(stop1 - 2)], collapse = "\n")))
eval(parse(text = paste(src[h0:h1], collapse = "\n")))

## event builders used by the app (defined in section 5 of the model file)
pred_ev <- function(days = 28, dose = 40)
  ev(time = (seq_len(days) - 1) * 24, amt = dose, cmt = "PRED_G", evid = 1)
ptx_ev <- function(days = 28, dose = 400)
  ev(time = unlist(lapply(seq_len(days) - 1, function(d) d * 24 + c(8, 16, 24))),
     amt = dose, cmt = "PTX_G", evid = 1)
nac_ev <- function(wt = 70) {
  d <- bind_rows(
    as.data.frame(ev(time = 0,   amt = 150 * wt, cmt = "NAC_C", rate = 150 * wt / 0.5)),
    as.data.frame(ev(time = 0.5, amt =  50 * wt, cmt = "NAC_C", rate =  50 * wt / 4)),
    as.data.frame(ev(time = 4.5, amt = 100 * wt, cmt = "NAC_C", rate = 100 * wt / 16)),
    as.data.frame(ev(time = 24 * (1:4), amt = 100 * wt, cmt = "NAC_C",
                     rate = 100 * wt / 24)))
  as.ev(d[order(d$time), ])
}
gcsf_ev <- function(wt = 70, days = 5)
  ev(time = seq(0, days * 24 - 1, by = 12), amt = 5 * wt, cmt = "GCSF_S", evid = 1)
ank_ev <- function(days = 14)
  ev(time = (seq_len(days) - 1) * 24, amt = 100, cmt = "ANK_S", evid = 1)

combine_ev <- function(...) {
  l <- Filter(Negate(is.null), list(...))
  if (!length(l)) return(ev(time = 0, amt = 0, cmt = "ETOH_G", evid = 1))
  d <- bind_rows(lapply(l, as.data.frame))
  as.ev(d[order(d$time), ])
}

from_state <- function(m, s)
  param(init(m, as.list(s[nrow(s), names(init(mod))])), USEBASE = 0)

lille_score <- function(df, age = 49, creat = 1.0) {
  b0 <- df$BILI[which.min(abs(df$day - 0))] * 17.1
  b7 <- df$BILI[which.min(abs(df$day - 7))] * 17.1
  alb <- df$ALB[which.min(abs(df$day - 0))]
  R <- 3.19 - 0.101 * age + 0.147 * alb + 0.0165 * (b0 - b7) -
       0.206 * as.numeric(creat > 1.3) - 0.0065 * b0 -
       0.0096 * df$INR[which.min(abs(df$day - 0))]
  exp(-R) / (1 + exp(-R))
}

THEME <- theme_bw(base_size = 12) +
  theme(strip.background = element_rect(fill = "#ECEFF1"),
        legend.position = "bottom")

REGIMENS <- c("Abstinence + supportive care" = "support",
              "Prednisolone 40 mg x 28 d"    = "pred",
              "Prednisolone + NAC (5 d)"     = "prednac",
              "Pentoxifylline 400 mg tid"    = "ptx",
              "G-CSF 5 ug/kg q12h x 5 d"     = "gcsf",
              "Anakinra 100 mg/d x 14 d + zinc" = "anakinra",
              "N-acetylcysteine alone"       = "nac",
              "No treatment, drinking continues" = "drinking")

regimen_events <- function(key)
  switch(key,
    support   = NULL,
    pred      = pred_ev(28),
    prednac   = combine_ev(pred_ev(28), nac_ev()),
    ptx       = ptx_ev(28),
    gcsf      = gcsf_ev(),
    anakinra  = ank_ev(14),
    nac       = nac_ev(),
    drinking  = drink_events(180, 180, drinks_per_day = 13, first_hour = 10))

regimen_pars <- function(key)
  switch(key,
    anakinra = list(ABSTIN = 1, ZINC = 1),
    drinking = list(ABSTIN = 0),
    list(ABSTIN = 1))

## =====================================================================
## UI
## =====================================================================
ui <- fluidPage(
  titlePanel("Alcohol-related liver disease — QSP model (v2.0)"),
  tags$p(style = "color:#555;",
         "Research and teaching model. Not a clinical decision tool. ",
         "The presenting patient is simulated from a drinking history; ",
         "every drug is given at its label dose as a dosing event."),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      h4("Drinking history"),
      sliderInput("hist_g", "Habitual intake (g ethanol/day)",
                  40, 260, 140, step = 10),
      sliderInput("hist_y", "Years of drinking", 1, 25, 10, step = 1),
      sliderInput("binge_g", "Recent heavy period (g/day)",
                  100, 450, 260, step = 10),
      sliderInput("binge_d", "Length of that period (days)",
                  0, 180, 90, step = 5),
      sliderInput("dry_d", "Days abstinent before presentation",
                  0, 30, 7, step = 1),
      h4("Patient"),
      sliderInput("age", "Age (years)", 25, 75, 49, step = 1),
      sliderInput("creat", "Serum creatinine (mg/dL)", 0.6, 4.0, 1.0, step = 0.1),
      sliderInput("damp", "Inflammatory flare intensity (KKC_DAMP)",
                  0.26, 0.55, 0.40, step = 0.01),
      sliderInput("kreg", "Regenerative capacity (KREG, 1/h)",
                  0.0015, 0.0075, 0.0040, step = 0.0005),
      sliderInput("aldh2", "ALDH2 activity (1 = wild type)",
                  0.05, 1.0, 1.0, step = 0.05),
      h4("Treatment"),
      selectInput("reg", "Regimen", choices = REGIMENS, selected = "pred"),
      selectInput("reg2", "Comparator", choices = REGIMENS, selected = "support"),
      sliderInput("emaxpr", "Corticosteroid sensitivity (EMAX_PR)",
                  0.2, 0.95, 0.82, step = 0.01),
      sliderInput("days", "Follow-up (days)", 30, 365, 180, step = 10),
      actionButton("go", "Simulate", class = "btn-primary")
    ),
    mainPanel(
      width = 9,
      tabsetPanel(
        id = "tabs",
        tabPanel("Presentation", br(), verbatimTextOutput("present"),
                 plotOutput("histplot", height = "430px")),
        tabPanel("Ethanol PK", br(), plotOutput("etohplot", height = "520px"),
                 verbatimTextOutput("etohtxt")),
        tabPanel("Drug PK", br(), plotOutput("drugplot", height = "520px"),
                 verbatimTextOutput("drugtxt")),
        tabPanel("Liver injury", br(), plotOutput("injplot", height = "560px")),
        tabPanel("Inflammation", br(), plotOutput("inflplot", height = "560px")),
        tabPanel("Clinical endpoints", br(), plotOutput("clinplot", height = "480px"),
                 verbatimTextOutput("clintxt")),
        tabPanel("Survival & infection", br(),
                 plotOutput("survplot", height = "430px"),
                 verbatimTextOutput("survtxt")),
        tabPanel("Scenario comparison", br(),
                 plotOutput("cmpplot", height = "520px"),
                 tableOutput("cmptab")),
        tabPanel("Calibration", br(), tableOutput("caltab"),
                 verbatimTextOutput("modelinfo"))
      )
    )
  )
)

## =====================================================================
## Server
## =====================================================================
server <- function(input, output, session) {

  patient_mod <- reactive({
    param(mod, KKC_DAMP = input$damp, KREG = input$kreg, AGE = input$age,
          CREAT = input$creat, ALDH2 = input$aldh2, EMAX_PR = input$emaxpr)
  })

  ## --- simulate the drinking history and the presenting state --------
  presentation <- eventReactive(input$go, {
    withProgress(message = "Simulating the drinking history", value = 0, {
      m <- patient_mod()
      incProgress(0.1, detail = "chronic phase")
      h <- mrgsim(m,
                  drink_events(input$hist_g, 365 * input$hist_y,
                               drinks_per_day = max(2, round(input$hist_g / 14)),
                               first_hour = 14),
                  end = 24 * 365 * input$hist_y, delta = 24 * 30,
                  maxsteps = 2e6) %>% as.data.frame()
      incProgress(0.6, detail = "recent heavy drinking")
      b <- if (input$binge_d > 0)
        mrgsim(from_state(m, h),
               drink_events(input$binge_g, input$binge_d,
                            drinks_per_day = 16, first_hour = 8),
               end = 24 * input$binge_d, delta = 12, maxsteps = 2e6) %>%
          as.data.frame()
      else h
      incProgress(0.2, detail = "abstinent run-in")
      d <- if (input$dry_d > 0)
        mrgsim(from_state(param(m, ABSTIN = 1), b), end = 24 * input$dry_d,
               delta = 6, maxsteps = 2e6) %>% as.data.frame()
      else b
      st <- as.list(d[nrow(d), names(init(mod))])
      st$SURV <- 1.0; st$INFEC <- 0.0; st$IMM <- 0.0
      h$phase <- "habitual drinking"; b$phase <- "heavy drinking"; d$phase <- "abstinent"
      h$t <- h$time / (24 * 365) * 12
      b$t <- max(h$t) + b$time / (24 * 30)
      d$t <- max(b$t) + d$time / (24 * 30)
      list(state = st, present = d[nrow(d), ],
           hist = bind_rows(h, b, d))
    })
  }, ignoreNULL = FALSE)

  run_regimen <- function(key) {
    p <- presentation()
    pars <- c(regimen_pars(key),
              list(KKC_DAMP = input$damp, KREG = input$kreg, AGE = input$age,
                   CREAT = input$creat, ALDH2 = input$aldh2,
                   EMAX_PR = input$emaxpr, USEBASE = 0))
    m <- init(do.call(param, c(list(mod), pars)), p$state)
    e <- regimen_events(key)
    if (is.null(e)) e <- ev(time = 0, amt = 0, cmt = "ETOH_G", evid = 1)
    s <- mrgsim(m, e, end = 24 * input$days, delta = 6, maxsteps = 2e6) %>%
      as.data.frame()
    s$day <- s$time / 24
    s$regimen <- names(REGIMENS)[match(key, REGIMENS)]
    s
  }

  sim1 <- eventReactive(input$go, run_regimen(input$reg), ignoreNULL = FALSE)
  sim2 <- eventReactive(input$go, run_regimen(input$reg2), ignoreNULL = FALSE)

  ## --- presentation ---------------------------------------------------
  output$present <- renderPrint({
    a <- presentation()$present
    cat("Presenting patient (generated by the model, not entered by hand)\n\n")
    cat(sprintf("  bilirubin   %6.1f mg/dL      INR        %5.2f\n", a$BILI, a$INR))
    cat(sprintf("  AST         %6.0f U/L        ALT        %5.0f U/L (AST/ALT %.1f)\n",
                a$AST, a$ALT, a$ASTALT))
    cat(sprintf("  albumin     %6.0f g/L        neutrophils %4.1f x10^9/L\n", a$ALB, a$ANC))
    cat(sprintf("  MELD        %6.0f            Maddrey DF %5.0f   Glasgow score %2.0f\n",
                a$MELD, a$DF, a$GAHS))
    cat(sprintf("  viable hepatocytes %4.0f %%   hepatic fat %3.0f %%   fibrosis stage %.1f\n",
                a$HEPPCT, a$STEATP, a$FIBSTG))
    cat(sprintf("  TNF-alpha  %6.0f pg/mL      CXCL8 %6.0f pg/mL   endotoxin %.2f EU/mL\n",
                a$TNF, a$CXCL8, a$LPS))
    cat(sprintf("\n  %s\n", if (a$DF >= 32)
      "Maddrey DF >= 32: severe alcohol-associated hepatitis, corticosteroids are considered."
      else "Maddrey DF < 32: not severe by the Maddrey criterion."))
  })

  output$histplot <- renderPlot({
    h <- presentation()$hist
    h %>% select(t, phase, BILI, MELD, AST, STEATP, FIBSTG, HEPPCT) %>%
      pivot_longer(-c(t, phase)) %>%
      mutate(name = recode(name, BILI = "Bilirubin (mg/dL)", MELD = "MELD",
                           AST = "AST (U/L)", STEATP = "Hepatic fat (%)",
                           FIBSTG = "Fibrosis stage", HEPPCT = "Viable hepatocytes (%)")) %>%
      ggplot(aes(t, value, colour = phase, group = 1)) +
      geom_line(linewidth = 0.8) +
      facet_wrap(~name, scales = "free_y") +
      scale_colour_manual(values = c("habitual drinking" = "#1A73E8",
                                     "heavy drinking" = "#B3261E",
                                     "abstinent" = "#2E7D32")) +
      labs(x = "Months of history", y = NULL, colour = NULL) + THEME
  })

  ## --- ethanol PK -----------------------------------------------------
  etoh <- reactive({
    m <- param(patient_mod(), USEBASE = 1)
    mrgsim(m, ev(amt = 42, cmt = "ETOH_G"), end = 16, delta = 0.05) %>%
      as.data.frame()
  })
  output$etohplot <- renderPlot({
    etoh() %>% select(time, BAC, AA, CYP, GSH) %>%
      pivot_longer(-time) %>%
      mutate(name = recode(name, BAC = "Blood alcohol (g/dL)",
                           AA = "Acetaldehyde (uM)", CYP = "CYP2E1 (fold)",
                           GSH = "Glutathione (mM)")) %>%
      ggplot(aes(time, value)) + geom_line(linewidth = 0.9, colour = "#B3261E") +
      facet_wrap(~name, scales = "free_y") +
      labs(x = "Hours after 0.6 g/kg (about 3.5 standard drinks)", y = NULL) + THEME
  })
  output$etohtxt <- renderPrint({
    e <- etoh()
    lin <- e[e$BAC > 0.02 & e$time > e$time[which.max(e$BAC)], ]
    cat(sprintf("Cmax %.3f g/dL at %.1f h; elimination %.4f g/dL/h; peak acetaldehyde %.1f uM\n",
                max(e$BAC), e$time[which.max(e$BAC)],
                -coef(lm(BAC ~ time, data = lin))[["time"]], max(e$AA)))
    cat("Published values: Cmax 0.06-0.095 g/dL (Norberg 2003), beta 0.012-0.020 g/dL/h (Jones 2010).\n")
  })

  ## --- drug PK --------------------------------------------------------
  output$drugplot <- renderPlot({
    s <- sim1() %>% filter(day <= min(35, input$days))
    s %>% select(day, CPRED, CPTX, CNAC, CGCSF, CANK) %>%
      pivot_longer(-day) %>% filter(value > 0) %>%
      mutate(name = recode(name, CPRED = "Prednisolone (ng/mL)",
                           CPTX = "Pentoxifylline (ng/mL)", CNAC = "NAC (mg/L)",
                           CGCSF = "Filgrastim (ng/mL)", CANK = "Anakinra (ng/mL)")) %>%
      ggplot(aes(day, value)) + geom_line(linewidth = 0.8, colour = "#1A73E8") +
      facet_wrap(~name, scales = "free_y") +
      labs(x = "Days from presentation", y = NULL,
           title = paste("Drug exposure —", s$regimen[1])) + THEME
  })
  output$drugtxt <- renderPrint({
    s <- sim1()
    cat("Peak concentrations in this run:\n")
    for (v in c(CPRED = "prednisolone (ng/mL)", CPTX = "pentoxifylline (ng/mL)",
                CNAC = "NAC (mg/L)", CGCSF = "filgrastim (ng/mL)",
                CANK = "anakinra (ng/mL)")) {
      k <- names(which(c(CPRED = "prednisolone (ng/mL)", CPTX = "pentoxifylline (ng/mL)",
                         CNAC = "NAC (mg/L)", CGCSF = "filgrastim (ng/mL)",
                         CANK = "anakinra (ng/mL)") == v))
      if (max(s[[k]]) > 0) cat(sprintf("  %-26s %8.1f\n", v, max(s[[k]])))
    }
    if (max(s$CPRED) == 0 && max(s$CPTX) == 0 && max(s$CNAC) == 0 &&
        max(s$CGCSF) == 0 && max(s$CANK) == 0) cat("  (no drug in this regimen)\n")
  })

  ## --- liver injury ---------------------------------------------------
  output$injplot <- renderPlot({
    bind_rows(sim1(), sim2()) %>%
      select(day, regimen, HEPPCT, STEATP, FIBSTG, ROS, GSH, ALT, AST, ASTALT) %>%
      pivot_longer(-c(day, regimen)) %>%
      mutate(name = recode(name, HEPPCT = "Viable hepatocytes (%)",
                           STEATP = "Hepatic fat (%)", FIBSTG = "Fibrosis stage",
                           ROS = "ROS (fold)", GSH = "Glutathione (mM)",
                           ALT = "ALT (U/L)", AST = "AST (U/L)",
                           ASTALT = "AST/ALT ratio")) %>%
      ggplot(aes(day, value, colour = regimen)) + geom_line(linewidth = 0.8) +
      facet_wrap(~name, scales = "free_y") +
      scale_colour_manual(values = c("#B3261E", "#1A73E8")) +
      labs(x = "Days from presentation", y = NULL, colour = NULL) + THEME
  })

  ## --- inflammation ----------------------------------------------------
  output$inflplot <- renderPlot({
    bind_rows(sim1(), sim2()) %>%
      select(day, regimen, KC, TNF, IL1B, CXCL8, PMN, ANC, LPS, PERM) %>%
      pivot_longer(-c(day, regimen)) %>%
      mutate(name = recode(name, KC = "Kupffer activation (fold)",
                           TNF = "TNF-alpha (pg/mL)", IL1B = "IL-1beta (pg/mL)",
                           CXCL8 = "CXCL8 (pg/mL)", PMN = "Hepatic neutrophils (fold)",
                           ANC = "Blood neutrophils (10^9/L)",
                           LPS = "Portal endotoxin (EU/mL)",
                           PERM = "Gut permeability (fold)")) %>%
      ggplot(aes(day, value, colour = regimen)) + geom_line(linewidth = 0.8) +
      facet_wrap(~name, scales = "free_y") +
      scale_colour_manual(values = c("#B3261E", "#1A73E8")) +
      labs(x = "Days from presentation", y = NULL, colour = NULL) + THEME
  })

  ## --- clinical endpoints -----------------------------------------------
  output$clinplot <- renderPlot({
    bind_rows(sim1(), sim2()) %>%
      select(day, regimen, BILI, INR, MELD, DF, ALB, GAHS) %>%
      pivot_longer(-c(day, regimen)) %>%
      mutate(name = recode(name, BILI = "Bilirubin (mg/dL)", INR = "INR",
                           MELD = "MELD", DF = "Maddrey DF",
                           ALB = "Albumin (g/L)", GAHS = "Glasgow score")) %>%
      ggplot(aes(day, value, colour = regimen)) + geom_line(linewidth = 0.8) +
      facet_wrap(~name, scales = "free_y") +
      scale_colour_manual(values = c("#B3261E", "#1A73E8")) +
      labs(x = "Days from presentation", y = NULL, colour = NULL) + THEME
  })
  output$clintxt <- renderPrint({
    for (s in list(sim1(), sim2())) {
      l <- lille_score(s, age = input$age, creat = input$creat)
      cat(sprintf("%-34s Lille %.2f (%s), bilirubin day 0 %.1f -> day 7 %.1f mg/dL, MELD %.0f -> %.0f\n",
                  s$regimen[1], l,
                  if (l < 0.45) "responder" else "non-responder",
                  s$BILI[1], s$BILI[which.min(abs(s$day - 7))], s$MELD[1],
                  s$MELD[which.min(abs(s$day - 28))]))
    }
    cat("\nLille >= 0.45 at day 7 defines corticosteroid non-response (Louvet 2007).\n")
  })

  ## --- survival ---------------------------------------------------------
  output$survplot <- renderPlot({
    bind_rows(sim1(), sim2()) %>%
      select(day, regimen, MORT, INFPCT, IMMPCT) %>%
      pivot_longer(-c(day, regimen)) %>%
      mutate(name = recode(name, MORT = "Cumulative mortality (%)",
                           INFPCT = "Cumulative serious infection (%)",
                           IMMPCT = "Immune paresis index (%)")) %>%
      ggplot(aes(day, value, colour = regimen)) + geom_line(linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y") +
      scale_colour_manual(values = c("#B3261E", "#1A73E8")) +
      labs(x = "Days from presentation", y = NULL, colour = NULL) + THEME
  })
  output$survtxt <- renderPrint({
    for (s in list(sim1(), sim2())) {
      g <- function(d) s$MORT[which.min(abs(s$day - d))]
      cat(sprintf("%-34s mortality: day 28 %5.1f %%, day 90 %5.1f %%, day %d %5.1f %%; serious infection %4.1f %%\n",
                  s$regimen[1], g(28), g(90), input$days, s$MORT[nrow(s)],
                  s$INFPCT[nrow(s)]))
    }
    cat("\nTwo competing hazards: liver failure (rises with MELD) and infection\n")
    cat("(rises with the immune paresis that corticosteroids produce).\n")
  })

  ## --- scenario comparison ------------------------------------------------
  all_sims <- eventReactive(input$go, {
    withProgress(message = "Running all regimens", value = 0, {
      out <- lapply(seq_along(REGIMENS), function(i) {
        incProgress(1 / length(REGIMENS), detail = names(REGIMENS)[i])
        run_regimen(unname(REGIMENS[i]))
      })
      bind_rows(out)
    })
  }, ignoreNULL = FALSE)

  output$cmpplot <- renderPlot({
    all_sims() %>% select(day, regimen, BILI, MELD, MORT, HEPPCT) %>%
      pivot_longer(-c(day, regimen)) %>%
      mutate(name = recode(name, BILI = "Bilirubin (mg/dL)", MELD = "MELD",
                           MORT = "Cumulative mortality (%)",
                           HEPPCT = "Viable hepatocytes (%)")) %>%
      ggplot(aes(day, value, colour = regimen)) + geom_line(linewidth = 0.8) +
      facet_wrap(~name, scales = "free_y") +
      labs(x = "Days from presentation", y = NULL, colour = NULL) + THEME +
      theme(legend.text = element_text(size = 8))
  })
  output$cmptab <- renderTable({
    all_sims() %>% group_by(regimen) %>%
      summarise(`bilirubin day 7` = BILI[which.min(abs(day - 7))],
                `MELD day 28` = MELD[which.min(abs(day - 28))],
                `mortality day 28 (%)` = MORT[which.min(abs(day - 28))],
                `mortality day 90 (%)` = MORT[which.min(abs(day - 90))],
                `infection day 90 (%)` = INFPCT[which.min(abs(day - 90))],
                .groups = "drop") %>%
      arrange(`mortality day 90 (%)`)
  }, digits = 1)

  ## --- calibration --------------------------------------------------------
  output$caltab <- renderTable({
    f <- file.path(dirname(model_file), "ald_calibration.csv")
    if (!file.exists(f))
      return(data.frame(note = "Run ald_mrgsolve_model.R to generate ald_calibration.csv"))
    read.csv(f) %>% select(domain, target, source, low, high, model, unit, pass)
  }, digits = 3)

  output$modelinfo <- renderPrint({
    cat("Model file :", normalizePath(model_file), "\n")
    cat("ODE states :", length(init(mod)), "\n")
    cat("Parameters :", length(param(mod)), "\n\n")
    cat("The app evaluates only the model-definition part of the R file, so the\n")
    cat("equations and parameters shown here are the calibrated ones.\n")
  })
}

shinyApp(ui, server)
