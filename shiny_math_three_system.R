# ============================================================
# Three-Strain MRSA Moran Process Explorer — Supplementary S2
# Teufel & Smyth (2026)
#   H = Hyperhemolytic  
#   W = Wild-type       
#   M = agr Mutant      
#
# Abscess niche:  M > W > H  
# Systemic niche: H > W > M  
#
# Install: install.packages(c("shiny","ggplot2"))
# ============================================================

library(shiny)
library(ggplot2)

COL_H    <- "#D55E00"   # Hyperhemolytic — burnt orange
COL_W    <- "#0072B2"   # Wild-type      — blue
COL_M    <- "#009E73"   # agr Mutant     — teal
COL_DEAD <- "#f0a500"   # Dead cell      — amber

# ============================================================
# Pure helper functions
# ============================================================

init_cells_3 <- function(nH = 35L, nW = 40L, nM = 25L) {
  sample(c(rep("H", nH), rep("W", nW), rep("M", nM)))
}

# Replacement probabilities after cell at dead_idx dies.
# Immigration brings W only; W clones can mutate to M at rate u_m.
calc_probs_3 <- function(cells, dead_idx, mu, u_m, fH, fW, fM) {
  rem  <- cells[-dead_idx]
  nH   <- sum(rem == "H"); nW <- sum(rem == "W"); nM <- sum(rem == "M")
  tot  <- fH * nH + fW * nW + fM * nM
  if (tot <= 0) tot <- 1e-12
  
  p_cWr <- (1 - mu) * fW * nW / tot          # W clone (before mutation)
  p_cH  <- (1 - mu) * fH * nH / tot
  p_cM  <- (1 - mu) * fM * nM / tot
  p_mut <- p_cWr * u_m                        # W → M mutation share
  p_cW  <- p_cWr * (1 - u_m)
  
  list(
    p_H = p_cH,  p_W = mu + p_cW,  p_M = p_cM + p_mut,
    p_imm = mu, p_clone_H = p_cH, p_clone_W = p_cW,
    p_clone_M = p_cM, p_mut = p_mut,
    nH = nH, nW = nW, nM = nM, total_fit = tot
  )
}

# Same calculation but without removing a dead cell (for population-average display)
avg_probs_3 <- function(cells, mu, u_m, fH, fW, fM) {
  nH  <- sum(cells == "H"); nW <- sum(cells == "W"); nM <- sum(cells == "M")
  tot <- fH * nH + fW * nW + fM * nM
  if (tot <= 0) tot <- 1e-12
  p_cWr <- (1 - mu) * fW * nW / tot
  p_cH  <- (1 - mu) * fH * nH / tot
  p_cM  <- (1 - mu) * fM * nM / tot
  p_mut <- p_cWr * u_m;  p_cW <- p_cWr * (1 - u_m)
  list(
    p_H = p_cH,  p_W = mu + p_cW,  p_M = p_cM + p_mut,
    p_imm = mu, p_clone_H = p_cH, p_clone_W = p_cW,
    p_clone_M = p_cM, p_mut = p_mut,
    nH = nH, nW = nW, nM = nM, total_fit = tot
  )
}

rand_rep_3 <- function(pr) {
  r <- runif(1)
  if (r < pr$p_H)               "H"
  else if (r < pr$p_H + pr$p_W) "W"
  else                           "M"
}

step_3 <- function(cells, mu, u_m, fH, fW, fM) {
  di  <- sample(100L, 1L)
  dt  <- cells[di]
  pr  <- calc_probs_3(cells, di, mu, u_m, fH, fW, fM)
  nt  <- rand_rep_3(pr)
  cells[di] <- nt
  list(cells = cells, dead_idx = di, dead_type = dt, new_type = nt, probs = pr)
}

draw_grid_3 <- function(cells, dead_idx = NULL) {
  idx <- 1:100
  fc  <- ifelse(cells == "H", COL_H, ifelse(cells == "W", COL_W, COL_M))
  df  <- data.frame(
    x    = ((idx - 1L) %% 10L) + 1L,
    y    = 10L - ((idx - 1L) %/% 10L),
    fill = fc, stringsAsFactors = FALSE
  )
  p <- ggplot(df, aes(x = x, y = y)) +
    geom_tile(aes(fill = fill), colour = "white", linewidth = 0.35,
              width = 0.91, height = 0.91) +
    scale_fill_identity() +
    coord_equal(xlim = c(0.5, 10.5), ylim = c(0.5, 10.5), expand = FALSE) +
    theme_void() +
    theme(plot.background = element_rect(fill = "#1e272e", colour = NA),
          plot.margin     = margin(6, 6, 6, 6))
  if (!is.null(dead_idx)) {
    ddf <- df[dead_idx, , drop = FALSE]
    p   <- p + geom_tile(data = ddf, aes(x = x, y = y),
                         fill = COL_DEAD, colour = "#1a1a1a",
                         linewidth = 1.8, width = 0.91, height = 0.91)
  }
  p
}

# ============================================================
# UI
# ============================================================

ui <- fluidPage(
  title = "Three-Strain MRSA Explorer",
  
  tags$head(tags$style(HTML("
    body { background:#ecf0f1; font-family:'Segoe UI',Arial,sans-serif; font-size:13px; }

    .card {
      background:white; border-radius:10px; padding:14px;
      box-shadow:0 2px 10px rgba(0,0,0,.10); margin-bottom:10px;
    }

    /* strain tags */
    .tag-H { display:inline-block; padding:2px 7px; border-radius:10px;
              background:#D55E00; color:white; font-size:11px; font-weight:bold; }
    .tag-W { display:inline-block; padding:2px 7px; border-radius:10px;
              background:#0072B2; color:white; font-size:11px; font-weight:bold; }
    .tag-M { display:inline-block; padding:2px 7px; border-radius:10px;
              background:#009E73; color:white; font-size:11px; font-weight:bold; }

    .prob-bar {
      height:22px; border-radius:5px; overflow:hidden; display:flex; margin:6px 0;
    }
    .prob-label {
      display:flex; align-items:center; justify-content:center;
      color:white; font-size:10px; font-weight:bold;
    }

    .big-num { font-size:26px; font-weight:bold; text-align:center; display:block; }
    .lbl     { text-align:center; font-size:11px; color:#888; margin-top:1px; }
    h4 { margin-top:0; }
    h5 { font-size:13px; }

    .niche-hdr {
      text-align:center; font-weight:700; font-size:14px;
      padding:6px 10px; border-radius:6px; margin-bottom:8px; letter-spacing:.3px;
    }
    .hdr-abs { background:#ddeef7; color:#1a5276; border-left:4px solid #2980b9; }
    .hdr-sys { background:#fdebd0; color:#784212; border-left:4px solid #D55E00; }
  "))),
  
  # ── Header ──────────────────────────────────────────────────
  fluidRow(column(12,
                  div(class = "card", style = "margin:10px 14px 6px;",
                      h3("\U0001F9A0 Three-Strain MRSA Explorer — H / W / M Competition",
                         style = "margin:0 0 4px;"),
                      p(HTML(paste0(
                        "Three strains compete for 100 colonisation sites. &nbsp;",
                        "<span class='tag-H'>H</span> Hyperhemolytic &nbsp;",
                        "<span class='tag-W'>W</span> Wild-type &nbsp;",
                        "<span class='tag-M'>M</span> agr Mutant. &nbsp;",
                        "Immigration always brings in <b>W</b>. &nbsp;",
                        "W clones can mutate to M at rate u<sub>m</sub>. &nbsp;",
                        "<b>Click any cell</b> in either panel to kill it."
                      )), style = "margin:0; color:#555; font-size:13px;")
                  )
  )),
  
  # ── Main row: params | abscess grid | systemic grid ─────────
  fluidRow(
    
    # ── LEFT: shared parameters ───────────────────────────────
    column(2, style = "padding-right:4px;",
           div(class = "card",
               h4("\u2699\ufe0f Shared Parameters"),
               
               sliderInput("mu",  HTML("\u03bc &nbsp;<small style='color:#888'>immigration</small>"),
                           0, 0.05, 0.01, 0.001, width = "100%", ticks = FALSE),
               sliderInput("u_m", HTML("u<sub>m</sub> &nbsp;<small style='color:#888'>W\u2192M mutation</small>"),
                           0, 0.01, 0.002, 0.0005, width = "100%", ticks = FALSE),
               
               hr(style = "margin:8px 0;"),
               tags$b("Initial counts (must sum to 100):"),
               fluidRow(
                 column(4, numericInput("n0H", HTML("<span class='tag-H'>H</span>"),
                                        35, 0, 100, width = "100%")),
                 column(4, numericInput("n0W", HTML("<span class='tag-W'>W</span>"),
                                        40, 0, 100, width = "100%")),
                 column(4, numericInput("n0M", HTML("<span class='tag-M'>M</span>"),
                                        25, 0, 100, width = "100%"))
               ),
               
               hr(style = "margin:8px 0;"),
               div(style = "background:#ddeef7; border-radius:6px; padding:8px; margin-bottom:8px;",
                   tags$b(style = "color:#1a5276; font-size:12px;",
                          "\U0001F9EA Abscess fitness:"),
                   fluidRow(
                     column(4, sliderInput("fH_abs", HTML("<span class='tag-H'>H</span>"),
                                           0.7, 1.3, 0.88, 0.01, ticks = FALSE, width = "100%")),
                     column(4, sliderInput("fW_abs", HTML("<span class='tag-W'>W</span>"),
                                           0.7, 1.3, 1.00, 0.01, ticks = FALSE, width = "100%")),
                     column(4, sliderInput("fM_abs", HTML("<span class='tag-M'>M</span>"),
                                           0.7, 1.3, 1.12, 0.01, ticks = FALSE, width = "100%"))
                   )
               ),
               div(style = "background:#fdebd0; border-radius:6px; padding:8px;",
                   tags$b(style = "color:#784212; font-size:12px;",
                          "\U0001F9B8 Systemic fitness:"),
                   fluidRow(
                     column(4, sliderInput("fH_sys", HTML("<span class='tag-H'>H</span>"),
                                           0.7, 1.3, 1.12, 0.01, ticks = FALSE, width = "100%")),
                     column(4, sliderInput("fW_sys", HTML("<span class='tag-W'>W</span>"),
                                           0.7, 1.3, 1.00, 0.01, ticks = FALSE, width = "100%")),
                     column(4, sliderInput("fM_sys", HTML("<span class='tag-M'>M</span>"),
                                           0.7, 1.3, 0.85, 0.01, ticks = FALSE, width = "100%"))
                   )
               )
           )
    ),
    
    # ── MIDDLE: abscess panel ─────────────────────────────────
    column(5, style = "padding:0 4px;",
           div(class = "card",
               div(class = "niche-hdr hdr-abs",
                   "\U0001F9EA Abscess niche \u2014 (M > W > H)"),
               plotOutput("abs_grid", click = "abs_click", height = "310px"),
               br(),
               fluidRow(
                 column(3,
                        span(class = "big-num", style = paste0("color:", COL_H, ";"), uiOutput("abs_nH")),
                        div(class = "lbl", HTML("<span class='tag-H'>H</span>"))
                 ),
                 column(3,
                        span(class = "big-num", style = paste0("color:", COL_W, ";"), uiOutput("abs_nW")),
                        div(class = "lbl", HTML("<span class='tag-W'>W</span>"))
                 ),
                 column(3,
                        span(class = "big-num", style = paste0("color:", COL_M, ";"), uiOutput("abs_nM")),
                        div(class = "lbl", HTML("<span class='tag-M'>M</span>"))
                 ),
                 column(3,
                        span(class = "big-num", style = "color:#95a5a6;", uiOutput("abs_steps")),
                        div(class = "lbl", "Steps")
                 )
               ),
               hr(style = "margin:8px 0;"),
               uiOutput("abs_prob_panel")
           )
    ),
    
    # ── RIGHT: systemic panel ─────────────────────────────────
    column(5, style = "padding:0 4px;",
           div(class = "card",
               div(class = "niche-hdr hdr-sys",
                   "\U0001F9B8 Systemic niche \u2014 (H > W > M)"),
               plotOutput("sys_grid", click = "sys_click", height = "310px"),
               br(),
               fluidRow(
                 column(3,
                        span(class = "big-num", style = paste0("color:", COL_H, ";"), uiOutput("sys_nH")),
                        div(class = "lbl", HTML("<span class='tag-H'>H</span>"))
                 ),
                 column(3,
                        span(class = "big-num", style = paste0("color:", COL_W, ";"), uiOutput("sys_nW")),
                        div(class = "lbl", HTML("<span class='tag-W'>W</span>"))
                 ),
                 column(3,
                        span(class = "big-num", style = paste0("color:", COL_M, ";"), uiOutput("sys_nM")),
                        div(class = "lbl", HTML("<span class='tag-M'>M</span>"))
                 ),
                 column(3,
                        span(class = "big-num", style = "color:#95a5a6;", uiOutput("sys_steps")),
                        div(class = "lbl", "Steps")
                 )
               ),
               hr(style = "margin:8px 0;"),
               uiOutput("sys_prob_panel")
           )
    )
  ),
  
  # ── Controls bar ────────────────────────────────────────────
  fluidRow(column(12, style = "padding:0 14px 6px;",
                  div(class = "card", style = "padding:10px 16px;",
                      fluidRow(style = "display:flex; align-items:center;",
                               column(2,
                                      div(style = "display:flex; gap:8px;",
                                          actionButton("auto_toggle", "\u25b6 Auto",
                                                       class = "btn-primary",
                                                       style = "flex:1; height:36px; font-size:13px;"),
                                          actionButton("step_once", "\u23e9 Step",
                                                       class = "btn-default",
                                                       style = "flex:1; height:36px; font-size:13px;")
                                      )
                               ),
                               column(3,
                                      div(style = "padding:0 10px;",
                                          sliderInput("speed", "Steps / second", 1, 60, 10, 1,
                                                      width = "100%", ticks = FALSE)
                                      )
                               ),
                               column(2,
                                      actionButton("reset", "\U0001F504 Reset",
                                                   class = "btn-warning",
                                                   style = "width:100%; height:34px;")
                               ),
                               column(5, uiOutput("ctrl_status"))
                      )
                  )
  )),
  
  # ── History plots ────────────────────────────────────────────
  fluidRow(
    column(6, style = "padding:0 8px 6px 14px;",
           div(class = "card",
               h5(HTML("<span style='color:#1a5276;'>\U0001F9EA Abscess</span> — strain counts over time"),
                  style = "margin:0 0 5px;"),
               plotOutput("abs_history", height = "120px")
           )
    ),
    column(6, style = "padding:0 14px 6px 8px;",
           div(class = "card",
               h5(HTML("<span style='color:#784212;'>\U0001F9B8 Systemic</span> — strain counts over time"),
                  style = "margin:0 0 5px;"),
               plotOutput("sys_history", height = "120px")
           )
    )
  ),
  
  # ── Math panel ───────────────────────────────────────────────
  fluidRow(column(12, style = "padding:0 14px 14px;",
                  div(class = "card",
                      div(style = "display:flex; align-items:center; gap:10px; margin-bottom:10px;",
                          h4(style = "margin:0;", "\U0001F9EE The maths \u2014 live, with real numbers"),
                          div(style = paste0("font-size:12px; color:#888; background:#f8f9fa;",
                                             "border-radius:5px; padding:3px 10px;"),
                              "Orange = current value from each panel \u2014 updates every step")
                      ),
                      fluidRow(
                        column(6,
                               div(style = "border-right:1px solid #eee; padding-right:16px;",
                                   div(class = "niche-hdr hdr-abs", "\U0001F9EA Abscess Niche"),
                                   uiOutput("math_abs")
                               )
                        ),
                        column(6,
                               div(style = "padding-left:16px;",
                                   div(class = "niche-hdr hdr-sys", "\U0001F9B8 Systemic Niche"),
                                   uiOutput("math_sys")
                               )
                        )
                      )
                  )
  ))
)

# ============================================================
# SERVER
# ============================================================

server <- function(input, output, session) {
  
  rv <- reactiveValues(
    # Abscess state
    abs_cells = init_cells_3(),
    abs_state = "idle",   # "idle" | "cell_died"
    abs_dead  = NULL,
    abs_probs = NULL,
    abs_event = NULL,
    abs_histH = 35L, abs_histW = 40L, abs_histM = 25L,
    abs_steps = 0L,
    
    # Systemic state
    sys_cells = init_cells_3(),
    sys_state = "idle",
    sys_dead  = NULL,
    sys_probs = NULL,
    sys_event = NULL,
    sys_histH = 35L, sys_histW = 40L, sys_histM = 25L,
    sys_steps = 0L,
    
    auto_running = FALSE
  )
  
  # ── Decode a grid click to cell index ────────────────────────
  click_to_idx <- function(click) {
    x <- round(click$x); y <- round(click$y)
    if (is.null(x) || is.null(y))      return(NULL)
    if (x < 1 || x > 10 || y < 1 || y > 10) return(NULL)
    row_grid <- 11L - as.integer(y)
    idx <- (row_grid - 1L) * 10L + as.integer(x)
    if (idx < 1L || idx > 100L) NULL else idx
  }
  
  # ── Advance one full Moran step for one panel ────────────────
  advance_panel <- function(which, mu, u_m, fH, fW, fM) {
    cells <- if (which == "abs") rv$abs_cells else rv$sys_cells
    if (is.null(cells)) return()
    res <- step_3(cells, mu, u_m, fH, fW, fM)
    nH  <- sum(res$cells == "H"); nW <- sum(res$cells == "W")
    nM  <- sum(res$cells == "M")
    if (which == "abs") {
      rv$abs_cells <- res$cells;  rv$abs_event <- res
      rv$abs_steps <- rv$abs_steps + 1L
      rv$abs_histH <- c(rv$abs_histH, nH)
      rv$abs_histW <- c(rv$abs_histW, nW)
      rv$abs_histM <- c(rv$abs_histM, nM)
      if (length(rv$abs_histH) > 600L) {
        rv$abs_histH <- tail(rv$abs_histH, 600L)
        rv$abs_histW <- tail(rv$abs_histW, 600L)
        rv$abs_histM <- tail(rv$abs_histM, 600L)
      }
    } else {
      rv$sys_cells <- res$cells;  rv$sys_event <- res
      rv$sys_steps <- rv$sys_steps + 1L
      rv$sys_histH <- c(rv$sys_histH, nH)
      rv$sys_histW <- c(rv$sys_histW, nW)
      rv$sys_histM <- c(rv$sys_histM, nM)
      if (length(rv$sys_histH) > 600L) {
        rv$sys_histH <- tail(rv$sys_histH, 600L)
        rv$sys_histW <- tail(rv$sys_histW, 600L)
        rv$sys_histM <- tail(rv$sys_histM, 600L)
      }
    }
  }
  
  # ── Apply a manual replacement choice ────────────────────────
  do_replace <- function(which, new_type) {
    if (which == "abs") {
      req(!is.null(rv$abs_dead))
      dead_type         <- rv$abs_cells[rv$abs_dead]
      rv$abs_cells[rv$abs_dead] <- new_type
      nH <- sum(rv$abs_cells == "H"); nW <- sum(rv$abs_cells == "W")
      nM <- sum(rv$abs_cells == "M")
      rv$abs_event <- list(dead_type = dead_type, new_type = new_type,
                           dead_idx  = rv$abs_dead, probs = rv$abs_probs)
      rv$abs_steps <- rv$abs_steps + 1L
      rv$abs_histH <- c(rv$abs_histH, nH)
      rv$abs_histW <- c(rv$abs_histW, nW)
      rv$abs_histM <- c(rv$abs_histM, nM)
      rv$abs_state <- "idle"; rv$abs_dead <- NULL; rv$abs_probs <- NULL
    } else {
      req(!is.null(rv$sys_dead))
      dead_type         <- rv$sys_cells[rv$sys_dead]
      rv$sys_cells[rv$sys_dead] <- new_type
      nH <- sum(rv$sys_cells == "H"); nW <- sum(rv$sys_cells == "W")
      nM <- sum(rv$sys_cells == "M")
      rv$sys_event <- list(dead_type = dead_type, new_type = new_type,
                           dead_idx  = rv$sys_dead, probs = rv$sys_probs)
      rv$sys_steps <- rv$sys_steps + 1L
      rv$sys_histH <- c(rv$sys_histH, nH)
      rv$sys_histW <- c(rv$sys_histW, nW)
      rv$sys_histM <- c(rv$sys_histM, nM)
      rv$sys_state <- "idle"; rv$sys_dead <- NULL; rv$sys_probs <- NULL
    }
  }
  
  # ── Grid clicks ──────────────────────────────────────────────
  observeEvent(input$abs_click, {
    if (rv$auto_running) return()
    idx <- click_to_idx(input$abs_click)
    if (is.null(idx)) return()
    rv$abs_dead  <- idx
    rv$abs_state <- "cell_died"
    rv$abs_probs <- calc_probs_3(rv$abs_cells, idx,
                                 input$mu, input$u_m,
                                 input$fH_abs, input$fW_abs, input$fM_abs)
  })
  
  observeEvent(input$sys_click, {
    if (rv$auto_running) return()
    idx <- click_to_idx(input$sys_click)
    if (is.null(idx)) return()
    rv$sys_dead  <- idx
    rv$sys_state <- "cell_died"
    rv$sys_probs <- calc_probs_3(rv$sys_cells, idx,
                                 input$mu, input$u_m,
                                 input$fH_sys, input$fW_sys, input$fM_sys)
  })
  
  # ── Replacement buttons — abscess ────────────────────────────
  observeEvent(input$abs_rep_H,    { do_replace("abs", "H") })
  observeEvent(input$abs_rep_W,    { do_replace("abs", "W") })
  observeEvent(input$abs_rep_M,    { do_replace("abs", "M") })
  observeEvent(input$abs_rep_rand, {
    req(!is.null(rv$abs_probs))
    do_replace("abs", rand_rep_3(rv$abs_probs))
  })
  
  # ── Replacement buttons — systemic ───────────────────────────
  observeEvent(input$sys_rep_H,    { do_replace("sys", "H") })
  observeEvent(input$sys_rep_W,    { do_replace("sys", "W") })
  observeEvent(input$sys_rep_M,    { do_replace("sys", "M") })
  observeEvent(input$sys_rep_rand, {
    req(!is.null(rv$sys_probs))
    do_replace("sys", rand_rep_3(rv$sys_probs))
  })
  
  # ── Auto toggle ──────────────────────────────────────────────
  observeEvent(input$auto_toggle, {
    rv$auto_running <- !rv$auto_running
    rv$abs_state <- "idle"; rv$abs_dead <- NULL; rv$abs_probs <- NULL
    rv$sys_state <- "idle"; rv$sys_dead <- NULL; rv$sys_probs <- NULL
    updateActionButton(session, "auto_toggle",
                       label = if (rv$auto_running) "\u23f9 Stop" else "\u25b6 Auto")
  })
  
  # ── Step once (both panels) ───────────────────────────────────
  observeEvent(input$step_once, {
    if (rv$auto_running) return()
    isolate({
      advance_panel("abs", input$mu, input$u_m,
                    input$fH_abs, input$fW_abs, input$fM_abs)
      advance_panel("sys", input$mu, input$u_m,
                    input$fH_sys, input$fW_sys, input$fM_sys)
    })
  })
  
  # ── Auto loop ─────────────────────────────────────────────────
  observe({
    req(rv$auto_running)
    invalidateLater(ceiling(1000 / input$speed))
    isolate({
      advance_panel("abs", input$mu, input$u_m,
                    input$fH_abs, input$fW_abs, input$fM_abs)
      advance_panel("sys", input$mu, input$u_m,
                    input$fH_sys, input$fW_sys, input$fM_sys)
    })
  })
  
  # ── Reset ─────────────────────────────────────────────────────
  observeEvent(input$reset, {
    nH <- as.integer(input$n0H)
    nW <- as.integer(input$n0W)
    nM <- as.integer(input$n0M)
    if (nH + nW + nM != 100L) {
      showNotification("H + W + M must equal 100. Adjust starting counts.",
                       type = "warning", duration = 4)
      return()
    }
    rv$abs_cells <- init_cells_3(nH, nW, nM)
    rv$abs_state <- "idle"; rv$abs_dead <- NULL
    rv$abs_probs <- NULL;   rv$abs_event <- NULL
    rv$abs_histH <- nH; rv$abs_histW <- nW; rv$abs_histM <- nM
    rv$abs_steps <- 0L
    
    rv$sys_cells <- init_cells_3(nH, nW, nM)
    rv$sys_state <- "idle"; rv$sys_dead <- NULL
    rv$sys_probs <- NULL;   rv$sys_event <- NULL
    rv$sys_histH <- nH; rv$sys_histW <- nW; rv$sys_histM <- nM
    rv$sys_steps <- 0L
    
    rv$auto_running <- FALSE
    updateActionButton(session, "auto_toggle", label = "\u25b6 Auto")
  })
  
  # ── Grid renders ─────────────────────────────────────────────
  output$abs_grid <- renderPlot({
    req(rv$abs_cells);  draw_grid_3(rv$abs_cells, rv$abs_dead)
  }, bg = "transparent")
  
  output$sys_grid <- renderPlot({
    req(rv$sys_cells);  draw_grid_3(rv$sys_cells, rv$sys_dead)
  }, bg = "transparent")
  
  # ── Counters ──────────────────────────────────────────────────
  output$abs_nH    <- renderUI({ HTML(as.character(sum(rv$abs_cells == "H"))) })
  output$abs_nW    <- renderUI({ HTML(as.character(sum(rv$abs_cells == "W"))) })
  output$abs_nM    <- renderUI({ HTML(as.character(sum(rv$abs_cells == "M"))) })
  output$abs_steps <- renderUI({ HTML(as.character(rv$abs_steps)) })
  
  output$sys_nH    <- renderUI({ HTML(as.character(sum(rv$sys_cells == "H"))) })
  output$sys_nW    <- renderUI({ HTML(as.character(sum(rv$sys_cells == "W"))) })
  output$sys_nM    <- renderUI({ HTML(as.character(sum(rv$sys_cells == "M"))) })
  output$sys_steps <- renderUI({ HTML(as.character(rv$sys_steps)) })
  
  # ── Shared prob-panel builder (fixed height = no layout shift) ─
  strain_tag <- function(s) {
    switch(s,
           H = "<span class='tag-H'>H</span>",
           W = "<span class='tag-W'>W</span>",
           M = "<span class='tag-M'>M</span>",
           "<span style='color:#aaa;'>\u2014</span>"
    )
  }
  
  make_prob_panel <- function(pfx, cells, state, dead_idx, probs_rv,
                              event, mu, u_m, fH, fW, fM) {
    # Which probabilities to display?
    if (state == "cell_died" && !is.null(probs_rv)) {
      pr       <- probs_rv
      src_lbl  <- "\U0001F480 This dead cell:"
      dead_tag <- if (!is.null(dead_idx)) strain_tag(cells[dead_idx])
      else "\u2014"
    } else if (!is.null(event) && !is.null(event$probs)) {
      pr       <- event$probs
      src_lbl  <- if (rv$auto_running) "\u267B\uFE0F Last step (auto):"
      else                 "\u267B\uFE0F Last step:"
      dead_tag <- strain_tag(event$dead_type)
    } else {
      pr       <- avg_probs_3(cells, mu, u_m, fH, fW, fM)
      src_lbl  <- "\U0001F4CA Population average:"
      dead_tag <- "<span style='color:#aaa;'>\u2014</span>"
    }
    
    pH <- round(pr$p_H * 100, 1)
    pW <- round(pr$p_W * 100, 1)
    pM <- round(pr$p_M * 100, 1)
    
    # Status badge
    hdr_bg  <- if (state == "cell_died")  "#fef9e7"
    else if (rv$auto_running)  "#eafaf1"
    else                       "#f8f9fa"
    hdr_bc  <- if (state == "cell_died")  "#f0a500"
    else if (rv$auto_running)  "#27ae60"
    else                       "#bdc3c7"
    hdr_txt <- if (state == "cell_died")
      "\U0001F480 <b>Cell dead!</b> Pick a replacement below."
    else if (rv$auto_running)
      paste0("\u2699\uFE0F <b>Auto running\u2026</b> &nbsp;",
             "<span style='color:#888;font-size:11px;'>fH=", fH,
             " fW=", fW, " fM=", fM, "</span>")
    else
      "\U0001F446 <b>Click a cell</b> to kill it, or use Step / Auto."
    
    # Last event line
    ev_html <- if (!is.null(event)) {
      nc_col <- switch(event$new_type, H=COL_H, W=COL_W, COL_M)
      paste0(strain_tag(event$dead_type), " died \u2192 ",
             "<b style='color:", nc_col, ";'>",
             strain_tag(event$new_type), " moved in</b>")
    } else "<span style='color:#aaa;'>No steps yet</span>"
    
    btn_vis <- if (state == "cell_died") "visible" else "hidden"
    
    div(
      # Status (fixed min-height)
      div(style = paste0("background:", hdr_bg, ";border-left:3px solid ", hdr_bc,
                         ";padding:6px 10px;border-radius:0 5px 5px 0;",
                         "font-size:12px;min-height:32px;display:flex;",
                         "align-items:center;margin-bottom:8px;"),
          HTML(hdr_txt)
      ),
      
      # Probability box (always shown)
      div(style = "background:#f8f9fa;border-radius:6px;padding:10px;margin-bottom:8px;",
          div(style = "display:flex;justify-content:space-between;align-items:baseline;margin-bottom:6px;",
              tags$b(style = "font-size:12px;", "Replacement probabilities"),
              div(style = "font-size:10px;color:#aaa;", HTML(src_lbl))
          ),
          HTML(paste0(
            "<div style='font-size:11px;color:#777;margin-bottom:6px;'>",
            "Dead cell: ", dead_tag, "</div>",
            
            "<div style='margin:3px 0;font-size:12px;'>",
            "<span class='tag-H'>H</span> clone: <b>", pH, "%</b>",
            " <span style='color:#aaa;font-size:10px;'>",
            pr$nH, " cells \u00d7 f=", round(fH, 2), "</span></div>",
            
            "<div style='margin:3px 0;font-size:12px;'>",
            "<span class='tag-W'>W</span> total: <b>", pW, "%</b></div>",
            "<div style='margin:1px 0 4px 14px;font-size:10px;color:#777;'>",
            "\u21b3 immigrant (\u03bc=", mu, "): <b>",
            round(pr$p_imm * 100, 1), "%</b><br/>",
            "\u21b3 W clone (post-mutation): <b>",
            round(pr$p_clone_W * 100, 1), "%</b>",
            " (", pr$nW, " cells \u00d7 f=", round(fW, 2), ")</div>",
            
            "<div style='margin:3px 0;font-size:12px;'>",
            "<span class='tag-M'>M</span> total: <b>", pM, "%</b></div>",
            "<div style='margin:1px 0 6px 14px;font-size:10px;color:#777;'>",
            "\u21b3 M clone: <b>", round(pr$p_clone_M * 100, 1), "%</b>",
            " (", pr$nM, " cells \u00d7 f=", round(fM, 2), ")<br/>",
            "\u21b3 W\u2192M mutation: <b>", round(pr$p_mut * 100, 2), "%</b></div>"
          )),
          
          # Three-segment probability bar (same height always)
          div(class = "prob-bar",
              div(class = "prob-label",
                  style = paste0("width:", pH, "%;background:", COL_H, ";"),
                  if (pH >= 8) paste0(pH, "%") else ""),
              div(class = "prob-label",
                  style = paste0("width:", pW, "%;background:", COL_W, ";"),
                  if (pW >= 8) paste0(pW, "%") else ""),
              div(class = "prob-label",
                  style = paste0("width:", pM, "%;background:", COL_M, ";"),
                  if (pM >= 8) paste0(pM, "%") else "")
          )
      ),
      
      # Replacement buttons — always in DOM, invisible when not applicable
      div(style = paste0("visibility:", btn_vis, ";"),
          fluidRow(
            column(3,
                   actionButton(paste0(pfx, "_rep_H"),
                                HTML(paste0(strain_tag("H"), "<br/><small>", pH, "%</small>")),
                                style = paste0("width:100%;height:46px;font-size:11px;",
                                               "background:", COL_H, ";border-color:", COL_H,
                                               ";color:white;border-radius:5px;"))
            ),
            column(3,
                   actionButton(paste0(pfx, "_rep_W"),
                                HTML(paste0(strain_tag("W"), "<br/><small>", pW, "%</small>")),
                                style = paste0("width:100%;height:46px;font-size:11px;",
                                               "background:", COL_W, ";border-color:", COL_W,
                                               ";color:white;border-radius:5px;"))
            ),
            column(3,
                   actionButton(paste0(pfx, "_rep_M"),
                                HTML(paste0(strain_tag("M"), "<br/><small>", pM, "%</small>")),
                                style = paste0("width:100%;height:46px;font-size:11px;",
                                               "background:", COL_M, ";border-color:", COL_M,
                                               ";color:white;border-radius:5px;"))
            ),
            column(3,
                   actionButton(paste0(pfx, "_rep_rand"),
                                HTML("\U0001F3B2<br/><small>Fate</small>"),
                                class = "btn-default",
                                style = "width:100%;height:46px;font-size:11px;border-radius:5px;")
            )
          )
      ),
      
      # Last event (fixed height via min-height)
      div(style = paste0("margin-top:8px;padding-top:6px;border-top:1px solid #eee;",
                         "font-size:12px;min-height:24px;"),
          HTML(paste0("<b>Last:</b> &nbsp;", ev_html))
      )
    )
  }
  
  output$abs_prob_panel <- renderUI({
    make_prob_panel("abs", rv$abs_cells, rv$abs_state, rv$abs_dead, rv$abs_probs,
                    rv$abs_event, input$mu, input$u_m,
                    input$fH_abs, input$fW_abs, input$fM_abs)
  })
  
  output$sys_prob_panel <- renderUI({
    make_prob_panel("sys", rv$sys_cells, rv$sys_state, rv$sys_dead, rv$sys_probs,
                    rv$sys_event, input$mu, input$u_m,
                    input$fH_sys, input$fW_sys, input$fM_sys)
  })
  
  # ── Controls status ───────────────────────────────────────────
  output$ctrl_status <- renderUI({
    aH <- sum(rv$abs_cells == "H"); aM <- sum(rv$abs_cells == "M")
    sH <- sum(rv$sys_cells == "H"); sM <- sum(rv$sys_cells == "M")
    if (rv$auto_running) {
      HTML(paste0(
        "<div style='border-left:3px solid #27ae60;padding:4px 10px;font-size:12px;'>",
        "\u2699\uFE0F <b>Running both niches simultaneously</b><br/>",
        "<span style='color:", COL_H, ";'>\u25a0 H:</span> Abs=", aH, " Sys=", sH,
        " &nbsp; <span style='color:", COL_M, ";'>\u25a0 M:</span> Abs=", aM, " Sys=", sM,
        "</div>"
      ))
    } else {
      HTML(paste0(
        "<div style='border-left:3px solid #bdc3c7;padding:4px 10px;font-size:12px;color:#888;'>",
        "\U0001F446 <b>Manual mode</b> \u2014 click cells or use Step / Auto<br/>",
        "<span style='color:", COL_H, ";'>\u25a0 H</span>: Abs=", aH, " / Sys=", sH,
        " &nbsp; <span style='color:", COL_M, ";'>\u25a0 M</span>: Abs=", aM, " / Sys=", sM,
        "</div>"
      ))
    }
  })
  
  # ── History plots ─────────────────────────────────────────────
  make_hist_plot <- function(hH, hW, hM) {
    if (length(hH) < 2) {
      return(ggplot() + theme_void() +
               annotate("text", x = 0.5, y = 0.5,
                        label = "Run some steps to see history",
                        colour = "grey55", size = 3.5))
    }
    n  <- length(hH)
    df <- data.frame(
      t      = rep(seq_len(n) - 1L, 3),
      count  = c(hH, hW, hM),
      strain = factor(rep(c("H","W","M"), each = n),
                      levels = c("H","W","M"))
    )
    ggplot(df, aes(x = t, y = count, colour = strain)) +
      geom_line(linewidth = 0.8) +
      scale_colour_manual(values = c(H = COL_H, W = COL_W, M = COL_M),
                          labels = c(H = "H (hyper)", W = "W (wild)", M = "M (mutant)")) +
      geom_hline(yintercept = c(0, 100), linetype = "dashed",
                 colour = "grey78", linewidth = 0.3) +
      labs(x = "Step", y = "Count", colour = NULL) +
      scale_y_continuous(limits = c(0, 100), breaks = c(0, 50, 100)) +
      theme_minimal(base_size = 10) +
      theme(panel.grid.minor   = element_blank(),
            legend.position    = "right",
            legend.key.height  = unit(0.55, "lines"),
            legend.text        = element_text(size = 8),
            axis.title         = element_text(size = 9))
  }
  
  output$abs_history <- renderPlot({
    make_hist_plot(rv$abs_histH, rv$abs_histW, rv$abs_histM)
  })
  output$sys_history <- renderPlot({
    make_hist_plot(rv$sys_histH, rv$sys_histW, rv$sys_histM)
  })
  
  # ── Math panel ────────────────────────────────────────────────
  hi <- function(x, d = 3) paste0("<b style='color:#e67e22;'>", signif(x, d), "</b>")
  gr <- function(txt) paste0("<span style='color:#888;'>", txt, "</span>")
  
  drift_arrow <- function(d) {
    if      (d >  0.0005) paste0("<span style='color:#27ae60;'>\u2191 +", round(d, 4), "</span>")
    else if (d < -0.0005) paste0("<span style='color:#e74c3c;'>\u2193 ",  round(d, 4), "</span>")
    else                  "<span style='color:#888;'>\u2194 ~0</span>"
  }
  
  make_math_panel <- function(cells, mu, u_m, fH, fW, fM) {
    nH  <- sum(cells == "H"); nW <- sum(cells == "W"); nM <- sum(cells == "M")
    N   <- 100L
    tot <- fH * nH + fW * nW + fM * nM
    if (tot <= 0) tot <- 1e-12
    
    # Replacement probabilities (population-average, whole cells vector)
    p_cWr <- (1 - mu) * fW * nW / tot
    p_cH  <- (1 - mu) * fH * nH / tot
    p_cM  <- (1 - mu) * fM * nM / tot
    p_mut <- p_cWr * u_m
    p_cW  <- p_cWr * (1 - u_m)
    p_W   <- mu + p_cW
    p_M   <- p_cM + p_mut
    
    # Death rates
    dH <- nH / N;  dW <- nW / N;  dM <- nM / N
    
    # E[Δn_k] per step = birth rate − death rate
    delta_H <- p_cH - dH
    delta_W <- p_W  - dW
    delta_M <- p_M  - dM
    
    # Fitness ranking
    fvals <- c(H = fH, W = fW, M = fM)
    ord   <- names(sort(fvals, decreasing = TRUE))
    rank_html <- paste(
      sapply(ord, function(s) paste0(strain_tag(s), " (f=", fvals[s], ")")),
      collapse = " &gt; "
    )
    
    HTML(paste0(
      # Block 1: Fitness & replacement breakdown
      "<div style='background:#f8f9fa;border-radius:6px;padding:10px;margin-bottom:8px;'>",
      "<b>Step 1 \u2014 Fitness-weighted replacement</b><br/>",
      "Denominator: ", gr("fH\u00b7nH + fW\u00b7nW + fM\u00b7nM"),
      " = ", hi(fH), "\u00d7", hi(nH), " + ", hi(fW), "\u00d7", hi(nW),
      " + ", hi(fM), "\u00d7", hi(nM), " = <b>", round(tot, 2), "</b><br/><br/>",
      
      "<span class='tag-H'>H</span> born = ",
      gr("(1\u2212\u03bc) \u00b7 fH\u00b7nH / tot"),
      " = ", hi(1-mu,3), "\u00d7", hi(fH), "\u00d7", hi(nH), "/", hi(tot, 4),
      " = <b>", round(p_cH * 100, 1), "%</b><br/>",
      
      "<span class='tag-W'>W</span> born = ",
      gr("\u03bc + (1\u2212\u03bc) \u00b7 fW\u00b7nW\u00b7(1\u2212u_m) / tot"),
      " = <b>", round(p_W * 100, 1), "%</b>",
      " <span style='color:#aaa;font-size:10px;'>(",
      round(mu * 100, 1), "% immigrant + ", round(p_cW * 100, 1),
      "% clone after mutation)</span><br/>",
      
      "<span class='tag-M'>M</span> born = ",
      gr("(1\u2212\u03bc) \u00b7 fM\u00b7nM / tot  +  W\u2192M mutation"),
      " = <b>", round(p_M * 100, 1), "%</b>",
      " <span style='color:#aaa;font-size:10px;'>(",
      round(p_cM * 100, 1), "% clone + ",
      round(p_mut * 100, 2), "% mutation)</span>",
      "</div>",
      
      # Block 2: Drift
      "<div style='background:#eaf4fb;border-radius:6px;padding:10px;margin-bottom:8px;'>",
      "<b>Step 2 \u2014 Expected \u0394n per step</b>",
      " = birth rate \u2212 death rate<br/><br/>",
      
      "<span class='tag-H'>H</span>: born ", hi(round(p_cH, 4)),
      " \u2212 dies ", hi(round(dH, 4)), " = ", drift_arrow(delta_H), "<br/>",
      
      "<span class='tag-W'>W</span>: born ", hi(round(p_W, 4)),
      " \u2212 dies ", hi(round(dW, 4)), " = ", drift_arrow(delta_W), "<br/>",
      
      "<span class='tag-M'>M</span>: born ", hi(round(p_M, 4)),
      " \u2212 dies ", hi(round(dM, 4)), " = ", drift_arrow(delta_M),
      "<br/><br/>",
      gr("<em>Note: counts also fluctuate stochastically \u2014 drift is only the average tendency.</em>"),
      "</div>",
      
      # Block 3: Composition & dominance
      "<div style='background:#eafaf1;border-radius:6px;padding:10px;'>",
      "<b>Current composition &amp; fitness ranking</b><br/><br/>",
      
      "<span class='tag-H'>H</span>: ", hi(nH), " / 100 = ", hi(round(nH/N*100, 1)), "%<br/>",
      "<span class='tag-W'>W</span>: ", hi(nW), " / 100 = ", hi(round(nW/N*100, 1)), "%<br/>",
      "<span class='tag-M'>M</span>: ", hi(nM), " / 100 = ", hi(round(nM/N*100, 1)), "%<br/><br/>",
      
      "<b>Fitness ranking:</b> ", rank_html, "<br/>",
      gr(paste0("<em>Immigration rate \u03bc=", mu, " keeps W trickling in regardless of fitness.</em>")),
      "</div>"
    ))
  }
  
  output$math_abs <- renderUI({
    req(rv$abs_cells)
    make_math_panel(rv$abs_cells, input$mu, input$u_m,
                    input$fH_abs, input$fW_abs, input$fM_abs)
  })
  
  output$math_sys <- renderUI({
    req(rv$sys_cells)
    make_math_panel(rv$sys_cells, input$mu, input$u_m,
                    input$fH_sys, input$fW_sys, input$fM_sys)
  })
}

shinyApp(ui = ui, server = server)
