## =============================================================================
## CRPS QSP Shiny dashboard
## 복합부위통증증후군 QSP 모델 인터랙티브 대시보드
##
##   library(shiny); library(mrgsolve); library(ggplot2); library(dplyr)
##   shiny::runApp("crps_shiny_app.R")
##
## The app loads crps_mrgsolve_model.R from the same directory and exposes the
## model's structure rather than only its output: the left panel separates
## PATIENT covariates (trait, sympathetic tone, insult, cast) from TREATMENT
## choices (arms, start day, intensity), because in this model the interaction
## between those two blocks -- not the potency of any arm -- is what decides
## the outcome.
##
## Tabs (8):
##   1. 환자 프로파일          patient profile, attractor read-out, ring gain
##   2. 약물 PK                all drug concentrations on one time axis
##   3. 말초 노드 (PD)         SP/CGRP, cytokines, NGF, ROS, oedema, alpha1
##   4. 중추 노드 · 글리아 잠금 spinal, glial latch, descending tone, cortex
##   5. 임상 엔드포인트        NRS, CSS, ROM, temperature asymmetry
##   6. 치료 창 (window)       start-day scan -> t*, with the arm decomposition
##   7. 시나리오 비교          9 prebuilt scenarios side by side
##   8. 바이오마커 · 골        CTX-I, BMD, blister-fluid-like cytokine panel
## =============================================================================

library(shiny)
library(mrgsolve)
library(ggplot2)
library(dplyr)
library(tidyr)

## Korean labels below are stored as UTF-8 string literals. R reads a source
## file in the session's native encoding, so in the C/POSIX locale that most
## containers default to they would be stored unflagged and Shiny would escape
## them to <U+C8FC> in the browser. Declaring the encoding here makes the app
## render identically in any locale.
if (!grepl("UTF-8", Sys.getlocale("LC_CTYPE"), fixed = TRUE)) {
  for (lc in c("C.UTF-8", "en_US.UTF-8", "ko_KR.UTF-8")) {
    if (!inherits(try(Sys.setlocale("LC_CTYPE", lc), silent = TRUE),
                  "try-error") &&
        grepl("UTF-8", Sys.getlocale("LC_CTYPE"), fixed = TRUE)) break
  }
}

MODEL_FILE <- "crps_mrgsolve_model.R"
## mread_cache(model, project) -- v1 passed the MODEL FILE where the PROJECT
## DIRECTORY belongs, so mrgsolve looked for "crps.cpp" inside a directory
## named "crps_mrgsolve_model.R" and the app could never load its own model.
mod <- mrgsolve::mread_cache(MODEL_FILE,
                             soloc = file.path(tempdir(), "crps_so"))
E   <- mod@envir            # event builders + analysis functions
DAY <- 24

STATE_LABELS <- c(
  NP = "SP/CGRP \uc2e0\uacbd\ud3a9\ud0c0\uc774\ub4dc", CYT = "\uc0ac\uc774\ud1a0\uce74\uc778 (IL-6/TNF/IL-1b)",
  NGF = "NGF", EDEMA = "\ubd80\uc885", ROS = "\uc0b0\ud654 \uc2a4\ud2b8\ub808\uc2a4 (ROS)",
  AAB = "\uc790\uac00\ud56d\uccb4 \uc5ed\uac00", ALPHA1 = "alpha1-\uc218\uc6a9\uccb4 \uc0c1\ud5a5\uc870\uc808",
  PSENS = "\ub9d0\ucd08 \uac10\uc791", PERF = "\uad00\ub958 \uc9c0\uc218", HYPOX = "\uc870\uc9c1 \uc800\uc0b0\uc18c/\uc0b0\uc99d",
  SSENS = "\ucc99\uc218 \uc911\ucd94 \uac10\uc791", GLIA = "\uad50\uc138\ud3ec \ud65c\uc131 (\uc7a0\uae08 \ubcc0\uc218)",
  DINH = "\ud558\ud589 \uc5b5\uc81c \ud1a4", CORTEX = "\ud53c\uc9c8 \uc9c0\ub3c4 \uc5f4\ud654", DISUSE = "\ubd88\uc6a9/\ud68c\ud53c",
  PAIN = "\ud1b5\uc99d NRS", ROM = "\uad00\uc808 \uc6b4\ub3d9\ubc94\uc704", OC = "\ud30c\uace8\uc138\ud3ec \ud65c\uc131",
  BMD = "\uad6d\uc18c BMD", CTXI = "\ud608\uccad CTX-I")

## Control labels are built with setNames(), NOT as `c("\uXXXX..." = "pred")`.
## A non-ASCII string used as an ARGUMENT TAG inside c() is stored by R as an
## unflagged name even when written with \u escapes, and Shiny then escapes it
## to <U+D504><U+B808>... in the browser -- which is exactly what every one of
## these 11 control labels did before this fix, in every locale.
ARM_CHOICES <- setNames(
  c("pred", "nac", "rehab", "nerid", "ket", "gbp", "amt", "ivig",
    "scs", "sb", "vaso"),
  c("\ud504\ub808\ub4dc\ub2c8\uc194\ub860 (\uacbd\uad6c \ud14c\uc774\ud37c)",
    "NAC / DMSO (\ud56d\uc0b0\ud654)",
    "\uc7ac\ud65c \u00b7 GMI \u00b7 \ub2e8\uacc4\uc801 \ub178\ucd9c",
    "\ub124\ub9ac\ub4dc\ub85c\ub124\uc774\ud2b8 100mg IV x4",
    "\ucf00\ud0c0\ubbfc 100\uc2dc\uac04 \uc8fc\uc785",
    "\uac00\ubc14\ud39c\ud2f4 600mg TID",
    "\uc544\ubbf8\ud2b8\ub9bd\ud2f8\ub9b0 50mg",
    "IVIG 0.5 g/kg x6",
    "\ucc99\uc218\uc790\uadf9 (SCS)",
    "\uad50\uac10\uc2e0\uacbd \ucc28\ub2e8",
    "\ud608\uad00\ud655\uc7a5\uc81c (PDE5i \uc720\uc0ac)"))

ARM_COLS <- setNames(c("#1565c0", "#b71c1c"),
                     c("\uce58\ub8cc", "\ubb34\uce58\ub8cc"))

theme_crps <- function() {
  theme_minimal(base_size = 13) +
    theme(panel.grid.minor = element_blank(),
          strip.text = element_text(face = "bold"),
          legend.position = "bottom")
}

## ---------------------------------------------------------------------------
## UI
## ---------------------------------------------------------------------------
ui <- fluidPage(
  titlePanel("\ubcf5\ud569\ubd80\uc704\ud1b5\uc99d\uc99d\ud6c4\uad70 (CRPS) QSP \uc2dc\ubbac\ub808\uc774\ud130 \u2014 \ub9d0\ucd08 \ub178\ub4dc \u00b7 \ud589\ub3d9-\ud53c\uc9c8 \uace0\ub9ac \u00b7 \uad50\uc138\ud3ec \uc7a0\uae08"),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      h4("\ud658\uc790 (Patient covariates)"),
      sliderInput("kfear", "\uacf5\ud3ec-\ud68c\ud53c \uc774\ub4dd KFEAR (\uae30\uc9c8)",
                  min = 0.2, max = 1.6, value = 1.0, step = 0.05),
      sliderInput("symp", "\uad50\uac10\uc2e0\uacbd \ud1a4 SYMP_TONE",
                  min = 0.5, max = 2.0, value = 1.0, step = 0.1),
      sliderInput("inj", "\uc720\ubc1c\uc0ac\uac74 \uac15\ub3c4 INJ_AMP",
                  min = 0.1, max = 1.6, value = 1.0, step = 0.05),
      sliderInput("immob", "\uc11d\uace0\uace0\uc815 \uae30\uac04 (\uc77c)",
                  min = 0, max = 90, value = 30, step = 5),
      hr(),
      h4("\uce58\ub8cc (Treatment)"),
      sliderInput("start", "\uce58\ub8cc \uc2dc\uc791\uc77c (day)",
                  min = 3, max = 365, value = 7, step = 1),
      checkboxGroupInput("arms", "\uce58\ub8cc arm",
                         choices = ARM_CHOICES,
                         selected = c("pred", "nac", "rehab")),
      sliderInput("rehab_int", "\uc7ac\ud65c \uac15\ub3c4/\uc21c\uc751\ub3c4 (0-1)",
                  min = 0, max = 1, value = 1, step = 0.05),
      sliderInput("ketrate", "\ucf00\ud0c0\ubbfc \ucd5c\ub300 \uc8fc\uc785\uc18d\ub3c4 (mg/h)",
                  min = 5, max = 90, value = 22, step = 1),
      sliderInput("years", "\uc2dc\ubbac\ub808\uc774\uc158 \uae30\uac04 (\ub144)",
                  min = 1, max = 5, value = 3, step = 1),
      hr(),
      helpText("\uce58\ub8cc\ub97c \ucf20 \ub4a4 '\uce58\ub8cc \uc2dc\uc791\uc77c'\ub9cc \uc6c0\uc9c1\uc5ec \ubcf4\uc2ed\uc2dc\uc624. \ub3d9\uc77c\ud55c \ucc98\ubc29\uc774 ",
               "90\uc77c \uc774\uc804\uc5d0\ub294 \uc644\uc804 \uc18c\uc2e4\uc744, 95\uc77c \uc774\ud6c4\uc5d0\ub294 \ubb34\ud6a8\ub97c \ubcf4\uc774\ub294 \uac83\uc774 ",
               "\uc774 \ubaa8\ub378\uc758 \ud575\uc2ec \uacb0\uacfc\uc785\ub2c8\ub2e4.")
    ),
    mainPanel(
      width = 9,
      tabsetPanel(
        id = "tabs",
        tabPanel("1. \ud658\uc790 \ud504\ub85c\ud30c\uc77c",
                 fluidRow(column(4, wellPanel(h4("3\ub144 \ud6c4 \uc0c1\ud0dc"), tableOutput("attractor"))),
                          column(8, plotOutput("profile_pain", height = "300px"))),
                 plotOutput("profile_ring", height = "260px")),
        tabPanel("2. \uc57d\ubb3c PK", plotOutput("pk", height = "620px")),
        tabPanel("3. \ub9d0\ucd08 \ub178\ub4dc (PD)", plotOutput("periph", height = "620px")),
        tabPanel("4. \uc911\ucd94 \ub178\ub4dc \u00b7 \uad50\uc138\ud3ec \uc7a0\uae08",
                 plotOutput("central", height = "420px"),
                 plotOutput("latch", height = "250px")),
        tabPanel("5. \uc784\uc0c1 \uc5d4\ub4dc\ud3ec\uc778\ud2b8", plotOutput("endpoints", height = "620px")),
        tabPanel("6. \uce58\ub8cc \ucc3d (window)",
                 fluidRow(column(6, plotOutput("window", height = "380px")),
                          column(6, plotOutput("armscan", height = "380px"))),
                 tableOutput("window_tab")),
        tabPanel("7. \uc2dc\ub098\ub9ac\uc624 \ube44\uad50",
                 plotOutput("scen_plot", height = "420px"),
                 tableOutput("scen_tab")),
        tabPanel("8. \ubc14\uc774\uc624\ub9c8\ucee4 \u00b7 \uace8", plotOutput("bio", height = "620px"))
      )
    )
  )
)

## ---------------------------------------------------------------------------
## server
## ---------------------------------------------------------------------------
server <- function(input, output, session) {

  build_events <- function(arms, start_day, ketrate) {
    st <- start_day * DAY
    evs <- list()
    if ("pred"  %in% arms) evs <- c(evs, list(E$ev_prednisolone(st)))
    if ("nac"   %in% arms) evs <- c(evs, list(E$ev_nac(st, days = 180)))
    if ("nerid" %in% arms) evs <- c(evs, list(E$ev_neridronate(st)))
    if ("ket"   %in% arms) evs <- c(evs, list(E$ev_ketamine(st, rate_max = ketrate)))
    if ("gbp"   %in% arms) evs <- c(evs, list(E$ev_gabapentin(st, days = 180)))
    if ("amt"   %in% arms) evs <- c(evs, list(E$ev_amitriptyline(st, days = 180)))
    if ("ivig"  %in% arms) evs <- c(evs, list(E$ev_ivig(st)))
    if (!length(evs)) return(NULL)
    do.call(E$comb_ev, evs)
  }

  build_pars <- function(input) {
    st <- input$start * DAY
    p <- list(KFEAR = input$kfear, SYMP_TONE = input$symp,
              INJ_AMP = input$inj, IMMOB_DUR = input$immob * DAY)
    if ("rehab" %in% input$arms)
      p <- c(p, list(REHAB = input$rehab_int, REHAB_T0 = st,
                     REHAB_DUR = 180 * DAY))
    if ("scs"  %in% input$arms) p <- c(p, list(SCS_ON = 1, SCS_T0 = st))
    if ("sb"   %in% input$arms) p <- c(p, list(SYMPBLOCK = 1, SB_T0 = st))
    if ("vaso" %in% input$arms) p <- c(p, list(VASODIL = 1))
    p
  }

  simulate <- reactive({
    end <- input$years * 8760
    E$sim(mod, build_pars(input),
          build_events(input$arms, input$start, input$ketrate),
          end = end, delta = 6)
  })

  untreated <- reactive({
    end <- input$years * 8760
    E$sim(mod, list(KFEAR = input$kfear, SYMP_TONE = input$symp,
                    INJ_AMP = input$inj, IMMOB_DUR = input$immob * DAY),
          NULL, end = end, delta = 6)
  })

  long <- function(d, cols) {
    d %>% select(all_of(c("time", cols))) %>%
      mutate(day = time / 24) %>% select(-time) %>%
      pivot_longer(-day, names_to = "state", values_to = "value") %>%
      mutate(label = ifelse(state %in% names(STATE_LABELS),
                            paste0(state, " \u2014 ", STATE_LABELS[state]), state))
  }

  ## ---- tab 1 -------------------------------------------------------------
  output$attractor <- renderTable({
    f <- E$summarise_run(simulate())
    u <- E$summarise_run(untreated())
    tab <- data.frame(
      metric   = c("NRS", "CSS (0-16)", "ROM", "BMD", "GLIA", "CORTEX",
                   "DISUSE", "TEMP_ASYM (C)", "latched", "remission"),
      treated  = c(f$NRS, f$CSS, f$ROM, f$BMD, f$GLIA, f$CORTEX,
                   f$DISUSE, f$TEMP, f$LATCHED, f$REMISSION),
      untreated = c(u$NRS, u$CSS, u$ROM, u$BMD, u$GLIA, u$CORTEX,
                    u$DISUSE, u$TEMP, u$LATCHED, u$REMISSION))
    names(tab) <- c("\uc9c0\ud45c", "\uce58\ub8cc", "\ubb34\uce58\ub8cc")
    tab
  }, digits = 3)

  output$profile_pain <- renderPlot({
    d <- bind_rows(mutate(simulate(), arm = "\uce58\ub8cc"),
                   mutate(untreated(), arm = "\ubb34\uce58\ub8cc"))
    ggplot(d, aes(time / 24, PAIN, colour = arm)) +
      geom_line(linewidth = 0.9) +
      geom_vline(xintercept = input$start, linetype = 2, colour = "grey40") +
      labs(x = "\uc77c (day)", y = "\ud1b5\uc99d NRS (0-10)", colour = NULL,
           title = "\ud1b5\uc99d \uacbd\uacfc \u2014 \uc810\uc120 = \uce58\ub8cc \uc2dc\uc791") +
      scale_colour_manual(values = ARM_COLS) +
      theme_crps()
  })

  output$profile_ring <- renderPlot({
    d <- simulate()
    ggplot(d, aes(time / 24, RING_GAIN)) +
      geom_hline(yintercept = 1, linetype = 2, colour = "#b71c1c") +
      geom_line(colour = "#6a1b9a", linewidth = 0.9) +
      labs(x = "\uc77c", y = "\uace0\ub9ac \uc774\ub4dd (ring gain)",
           title = "\ud1b5\uc99d\u2192\ubd88\uc6a9\u2192\ud53c\uc9c8\u2192\ud1b5\uc99d \uace0\ub9ac\uc758 \uad6d\uc18c \uc774\ub4dd (>1 \uc774\uba74 \uc790\uae30\uc720\uc9c0 \uac00\ub2a5)") +
      theme_crps()
  })

  ## ---- tab 2 -------------------------------------------------------------
  output$pk <- renderPlot({
    d <- simulate() %>% mutate(day = time / 24) %>%
      select(day, all_of(c("KET_ng", "NORK_ng", "PRED_ng", "GBP_ng", "AMT_ng", "NAC_ng", "IVIG_gL", "NER_mgL")))
    ## Column labels are applied AFTER select(), as escaped UTF-8 strings.
    ## Writing them as backticked Korean identifiers made R store them in the
    ## session's native encoding, so in a C-locale container every facet
    ## title rendered as <U+D1B5><U+C99D> instead of Korean.
    names(d) <- c("day", "\ucf00\ud0c0\ubbfc (ng/mL)", "\ub178\ub974\ucf00\ud0c0\ubbfc (ng/mL)", "\ud504\ub808\ub4dc\ub2c8\uc194\ub860 (ng/mL)", "\uac00\ubc14\ud39c\ud2f4 (ng/mL)", "\uc544\ubbf8\ud2b8\ub9bd\ud2f8\ub9b0 (ng/mL)", "NAC (ng/mL)", "IVIG (g/L)", "\ub124\ub9ac\ub4dc\ub85c\ub124\uc774\ud2b8 \ud608\uc7a5 (mg/L)")
    d <- pivot_longer(d, -day)
    ggplot(d, aes(day, value)) + geom_line(colour = "#1565c0") +
      facet_wrap(~name, scales = "free_y", ncol = 2) +
      labs(x = "\uc77c", y = NULL, title = "\uc57d\ubb3c \ub18d\ub3c4-\uc2dc\uac04 \ud504\ub85c\ud30c\uc77c") + theme_crps()
  })

  ## ---- tab 3 -------------------------------------------------------------
  output$periph <- renderPlot({
    ggplot(long(simulate(), c("NP", "CYT", "NGF", "EDEMA", "ROS", "AAB",
                              "ALPHA1", "PSENS", "HYPOX")),
           aes(day, value)) +
      geom_line(colour = "#c62828") +
      facet_wrap(~label, scales = "free_y", ncol = 3) +
      labs(x = "\uc77c", y = "\ud65c\uc131 \uc9c0\uc218 (0-1)",
           title = "\ube60\ub978 \ub9d0\ucd08 \ub178\ub4dc \u2014 \uc720\ubc1c\uc0ac\uac74\uc5d0 \uc758\ud574 \uad6c\ub3d9\ub418\uace0 \uc2a4\uc2a4\ub85c \uc18c\uba78\ud55c\ub2e4") +
      theme_crps()
  })

  ## ---- tab 4 -------------------------------------------------------------
  output$central <- renderPlot({
    ggplot(long(simulate(), c("SSENS", "GLIA", "DINH", "CORTEX", "DISUSE")),
           aes(day, value)) +
      geom_line(colour = "#4527a0") +
      facet_wrap(~label, scales = "free_y", ncol = 3) +
      labs(x = "\uc77c", y = "\uc9c0\uc218", title = "\ub290\ub9b0 \uc911\ucd94 \uace0\ub9ac (\uc218\uc8fc-\uc218\uac1c\uc6d4 \uc2dc\uc0c1\uc218)") +
      theme_crps()
  })

  output$latch <- renderPlot({
    g50 <- as.numeric(mrgsolve::param(mod)$GLIA50)
    d <- bind_rows(mutate(simulate(), arm = "\uce58\ub8cc"),
                   mutate(untreated(), arm = "\ubb34\uce58\ub8cc"))
    ggplot(d, aes(time / 24, GLIA, colour = arm)) +
      geom_hline(yintercept = g50, linetype = 2, colour = "#b71c1c") +
      geom_line(linewidth = 0.9) +
      annotate("text", x = Inf, y = g50, label = " GLIA50 (\uc7a0\uae08 \ubb38\ud131)",
               hjust = 1.02, vjust = -0.6, size = 3.4, colour = "#b71c1c") +
      scale_colour_manual(values = ARM_COLS) +
      labs(x = "\uc77c", y = "GLIA", colour = NULL,
           title = "\uad50\uc138\ud3ec \uc7a0\uae08 \ubcc0\uc218: \uc774 \uc120\uc744 \ub118\uc73c\uba74 \ucc99\uc218 \uac10\uc791\uc774 \uad6c\uc2ec \uc785\ub825 \uc5c6\uc774 \uc720\uc9c0\ub41c\ub2e4") +
      theme_crps()
  })

  ## ---- tab 5 -------------------------------------------------------------
  output$endpoints <- renderPlot({
    d <- simulate() %>% mutate(day = time / 24) %>%
      select(day, all_of(c("PAIN", "CSS", "ROM", "TEMP_ASYM", "EDEMA", "ACTIVE_CRPS")))
    ## Column labels are applied AFTER select(), as escaped UTF-8 strings.
    ## Writing them as backticked Korean identifiers made R store them in the
    ## session's native encoding, so in a C-locale container every facet
    ## title rendered as <U+D1B5><U+C99D> instead of Korean.
    names(d) <- c("day", "\ud1b5\uc99d NRS", "CRPS \uc911\uc99d\ub3c4 \uc810\uc218 (0-16)", "\uad00\uc808 \uc6b4\ub3d9\ubc94\uc704 (\uc815\uc0c1\ube44)", "\uc628\ub3c4 \ube44\ub300\uce6d (\uc12d\uc528, +\uc628\ub09c/-\ud55c\ub7ad)", "\ubd80\uc885 \uc9c0\uc218", "\ud65c\uc131 CRPS \ud50c\ub798\uadf8")
    d <- pivot_longer(d, -day)
    ggplot(d, aes(day, value)) + geom_line(colour = "#00695c") +
      geom_vline(xintercept = input$start, linetype = 2, colour = "grey50") +
      facet_wrap(~name, scales = "free_y", ncol = 2) +
      labs(x = "\uc77c", y = NULL, title = "\uc784\uc0c1 \uc5d4\ub4dc\ud3ec\uc778\ud2b8") + theme_crps()
  })

  ## ---- tab 6 -------------------------------------------------------------
  window_res <- reactive({
    days <- c(3, 7, 14, 21, 30, 45, 60, 75, 90, 95, 105, 120, 180, 240, 365)
    base <- build_pars(input)
    arms <- intersect(input$arms, c("pred", "nac", "rehab"))
    if (!length(arms)) arms <- c("pred", "nac", "rehab")
    out <- lapply(days, function(dd) {
      st <- dd * DAY
      p <- base
      p$REHAB_T0 <- st
      if ("rehab" %in% arms) p$REHAB <- input$rehab_int else p$REHAB <- 0
      evs <- list()
      if ("pred" %in% arms) evs <- c(evs, list(E$ev_prednisolone(st)))
      if ("nac"  %in% arms) evs <- c(evs, list(E$ev_nac(st, days = 180)))
      ev <- if (length(evs)) do.call(E$comb_ev, evs) else NULL
      d <- E$sim(mod, p, ev, end = 3 * 8760, delta = 24)
      f <- E$final_row(d)
      data.frame(start_day = dd, NRS = f$PAIN, CSS = f$CSS,
                 GLIA = f$GLIA, BMD = f$BMD, ROM = f$ROM)
    })
    bind_rows(out)
  })

  output$window <- renderPlot({
    w <- window_res()
    ggplot(w, aes(start_day, NRS)) +
      geom_line(colour = "#2e7d32", linewidth = 1) +
      geom_point(colour = "#2e7d32") +
      labs(x = "\uce58\ub8cc \uc2dc\uc791\uc77c (day)", y = "3\ub144 \ud6c4 NRS",
           title = "\uce58\ub8cc \ucc3d: \ub3d9\uc77c \ucc98\ubc29, \uc2dc\uc791\uc77c\ub9cc \ub2e4\ub984") +
      theme_crps()
  })

  output$armscan <- renderPlot({
    days <- c(7, 30, 60, 120, 240)
    combos <- list(pred = "pred", nac = "nac", rehab = "rehab",
                   all = c("pred", "nac", "rehab"))
    res <- lapply(names(combos), function(nm) {
      sapply(days, function(dd) {
        p <- E$package(dd, combos[[nm]])
        d <- E$sim(mod, utils::modifyList(build_pars(input), p$pars),
                   p$events, end = 3 * 8760, delta = 24)
        E$final_row(d)$PAIN
      })
    })
    df <- data.frame(day = rep(days, length(combos)),
                     arm = rep(names(combos), each = length(days)),
                     NRS = unlist(res))
    ggplot(df, aes(day, NRS, colour = arm)) +
      geom_line(linewidth = 0.9) + geom_point() +
      labs(x = "\uce58\ub8cc \uc2dc\uc791\uc77c", y = "3\ub144 \ud6c4 NRS", colour = "arm",
           title = "\uc5b4\ub290 arm\uc774 \ucc3d\uc744 \ub9cc\ub4dc\ub294\uac00") + theme_crps()
  })

  output$window_tab <- renderTable(window_res(), digits = 3)

  ## ---- tab 7 -------------------------------------------------------------
  scen <- reactive(E$run_scenarios(mod, end = 3 * 8760))

  output$scen_plot <- renderPlot({
    s <- scen()
    d <- bind_rows(lapply(names(s), function(n)
      data.frame(day = s[[n]]$time / 24, NRS = s[[n]]$PAIN, scenario = n)))
    ggplot(d, aes(day, NRS, colour = scenario)) + geom_line(linewidth = 0.8) +
      labs(x = "\uc77c", y = "NRS", colour = NULL, title = "9\uac1c \uc2dc\ub098\ub9ac\uc624") +
      theme_crps()
  })

  output$scen_tab <- renderTable(attr(scen(), "summary"), digits = 3)

  ## ---- tab 8 -------------------------------------------------------------
  output$bio <- renderPlot({
    d <- simulate() %>% mutate(day = time / 24) %>%
      select(day, all_of(c("CTXI", "BMD", "OC", "CYT", "AAB", "ROS")))
    ## Column labels are applied AFTER select(), as escaped UTF-8 strings.
    ## Writing them as backticked Korean identifiers made R store them in the
    ## session's native encoding, so in a C-locale container every facet
    ## title rendered as <U+D1B5><U+C99D> instead of Korean.
    names(d) <- c("day", "\ud608\uccad CTX-I (ng/mL)", "\uad6d\uc18c BMD (\ub300\uce21\ube44)", "\ud30c\uace8\uc138\ud3ec \ud65c\uc131", "\uc0ac\uc774\ud1a0\uce74\uc778 \uc9c0\uc218 (\uc218\ud3ec\uc561 \ub300\uc751)", "\uc790\uac00\ud56d\uccb4 \uc5ed\uac00", "\uc0b0\ud654 \uc2a4\ud2b8\ub808\uc2a4")
    d <- pivot_longer(d, -day)
    ggplot(d, aes(day, value)) + geom_line(colour = "#6d4c41") +
      facet_wrap(~name, scales = "free_y", ncol = 2) +
      labs(x = "\uc77c", y = NULL, title = "\ubc14\uc774\uc624\ub9c8\ucee4 \ubc0f \uace8 \ucd95") + theme_crps()
  })
}

shinyApp(ui, server)
