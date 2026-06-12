# ============================================================
# MRSA Moran Process Explorer — Interactive Shiny App
# Teufel & Smyth (2026): Stochastic Modeling of MRSA Persistence
# ============================================================
# Install deps if needed:
#   install.packages(c("shiny", "ggplot2"))
# ============================================================

library(shiny)
library(ggplot2)

# ============================================================
# Pure helper functions (no reactivity, easy to test)
# ============================================================

init_cells <- function(n_mrsa = 10, N = 100) {
  cells <- rep("S", N)
  cells[sample(N, n_mrsa)] <- "M"
  cells
}

# After a cell at dead_idx dies, what are the replacement probabilities?
# Returns: p_M  = prob replacement is MRSA
#          p_S  = prob replacement is non-MRSA  (= p_immigrant + p_clone_S)
#          p_imm, p_clone_M, p_clone_S broken out for display
calc_probs <- function(cells, dead_idx, mu, fM, fS) {
  remaining  <- cells[-dead_idx]
  n_M        <- sum(remaining == "M")
  n_S        <- length(remaining) - n_M
  total_fit  <- fM * n_M + fS * n_S
  if (total_fit <= 0) total_fit <- 1e-12
  
  p_imm     <- mu
  p_clone_M <- (1 - mu) * fM * n_M / total_fit
  p_clone_S <- (1 - mu) * fS * n_S / total_fit
  
  list(
    p_M       = p_clone_M,
    p_S       = p_imm + p_clone_S,
    p_imm     = p_imm,
    p_clone_M = p_clone_M,
    p_clone_S = p_clone_S,
    n_M       = n_M,
    n_S       = n_S
  )
}

# Draw one replacement at random, honouring the probabilities
rand_replacement <- function(probs) {
  r <- runif(1)
  if   (r < probs$p_imm)                         "S"   # immigrant S
  else if (r < probs$p_imm + probs$p_clone_M)    "M"   # MRSA clone
  else                                             "S"   # S clone
}

# Run a complete Moran step (random death + probabilistic replacement)
moran_step_fn <- function(cells, mu, fM, fS) {
  dead_idx  <- sample(length(cells), 1)
  dead_type <- cells[dead_idx]
  probs     <- calc_probs(cells, dead_idx, mu, fM, fS)
  new_type  <- rand_replacement(probs)
  cells[dead_idx] <- new_type
  list(cells     = cells,
       new_type  = new_type,
       dead_type = dead_type,
       dead_idx  = dead_idx,
       probs     = probs)
}

# ggplot2 grid: 10×10 tiles, dead cell highlighted in amber
draw_grid <- function(cells, dead_idx = NULL) {
  idx <- seq_along(cells)
  df  <- data.frame(
    x    = ((idx - 1L) %% 10L) + 1L,
    y    = 10L - ((idx - 1L) %/% 10L),   # row 10 = top
    fill = ifelse(cells == "M", "#e74c3c", "#3498db"),
    stringsAsFactors = FALSE
  )
  
  p <- ggplot(df, aes(x = x, y = y)) +
    geom_tile(aes(fill = fill), colour = "white", linewidth = 0.35,
              width = 0.91, height = 0.91) +
    scale_fill_identity() +
    coord_equal(xlim = c(0.5, 10.5), ylim = c(0.5, 10.5), expand = FALSE) +
    theme_void() +
    theme(
      plot.background = element_rect(fill = "#1e272e", colour = NA),
      plot.margin     = margin(8, 8, 8, 8)
    )
  
  # Overlay dead cell as a separate highlighted tile
  if (!is.null(dead_idx)) {
    dead_df <- df[dead_idx, , drop = FALSE]
    p <- p +
      geom_tile(data = dead_df, aes(x = x, y = y),
                fill = "#f0a500", colour = "#1a1a1a", linewidth = 1.8,
                width = 0.91, height = 0.91)
  }
  p
}

# ============================================================
# UI
# ============================================================

ui <- fluidPage(
  tags$head(tags$style(HTML("
    body { background:#ecf0f1; font-family:'Segoe UI',Arial,sans-serif; font-size:13px; }

    .card {
      background:white; border-radius:10px; padding:15px;
      box-shadow:0 2px 10px rgba(0,0,0,.10); margin-bottom:12px;
    }

    /* coloured tags */
    .tag { display:inline-block; padding:2px 8px; border-radius:11px;
           color:white; font-size:12px; font-weight:bold; }
    .tag-M   { background:#e74c3c; }
    .tag-S   { background:#3498db; }
    .tag-go  { background:#27ae60; }
    .tag-abx { background:#e67e22; }

    /* probability bar */
    .prob-bar {
      height:26px; border-radius:5px; overflow:hidden;
      display:flex; margin:8px 0;
    }
    .prob-label {
      display:flex; align-items:center; justify-content:center;
      color:white; font-size:11px; font-weight:bold;
    }

    /* big counters */
    .big-num { font-size:30px; font-weight:bold; text-align:center; display:block; }
    .lbl     { text-align:center; font-size:12px; color:#888; margin-top:2px; }

    /* section headings */
    h4 { margin-top:0; }
    h5 { font-size:13px; }

    /* math panel */
    .math-box {
      background:#f8f9fa; border-radius:6px; padding:10px;
      font-size:12px; line-height:1.7; margin-bottom:6px;
    }
    .eq-label {
      font-size:10px; color:#aaa; float:right; font-style:italic;
    }
  "))),
  
  # ---- Header ----
  fluidRow(column(12,
                  div(class = "card", style = "margin:12px 15px 6px;",
                      h3("\U0001F9A0 MRSA: Moran Process Explorer",
                         style = "margin:0 0 4px"),
                      p(HTML(
                        "Each <span class='tag tag-M'>MRSA</span> cell is resistant,
         each <span class='tag tag-S'>S</span> cell is susceptible.
         At every step, one cell dies and is replaced — either by an immigrant
         (always S) or by a clone.
         <b>Click a cell to kill it</b> and see the replacement probabilities,
         or let it run on auto."
                      ), style = "margin:0; color:#555; font-size:13px;")
                  )
  )),
  
  fluidRow(
    # ---- LEFT: parameters only ----
    column(3, style = "padding-right:6px;",
           div(class = "card",
               h4("\u2699\ufe0f Parameters"),
               
               # Antibiotics toggle + live fitness display
               div(id = "abx_panel", style = "border-radius:8px; padding:10px;
                                        border:1px solid #eee; margin-bottom:10px;",
                   checkboxInput("antibiotics", HTML("<b>\U0001F48A Antibiotics ON</b>"), FALSE),
                   uiOutput("fitness_summary")
               ),
               
               sliderInput("mu",
                           HTML("Immigration rate \u03bc<br/><small style='color:#888'>
               prob. each replacement is an immigrant S</small>"),
                           0, 0.10, 0.01, 0.005, width = "100%"),
               
               hr(style = "margin:8px 0"),
               
               tags$b("Fitness — off antibiotics:"),
               fluidRow(
                 column(6, sliderInput("fM_off", "MRSA (fM)", 0.7, 1.3, 0.95, 0.01, ticks=FALSE)),
                 column(6, sliderInput("fS_off", "S (fS)",    0.7, 1.3, 1.00, 0.01, ticks=FALSE))
               ),
               tags$b("Fitness — on antibiotics:"),
               fluidRow(
                 column(6, sliderInput("fM_on", "MRSA (fM)", 0.7, 1.3, 1.00, 0.01, ticks=FALSE)),
                 column(6, sliderInput("fS_on", "S (fS)",    0.7, 1.3, 0.85, 0.01, ticks=FALSE))
               )
           )
    ),
    
    # ---- MIDDLE: the colony grid ----
    column(5, style = "padding:0 6px;",
           div(class = "card",
               plotOutput("grid_plot", click = "grid_click", height = "390px"),
               br(),
               fluidRow(
                 column(4,
                        span(class = "big-num", style = "color:#e74c3c", uiOutput("n_mrsa")),
                        div(class = "lbl", HTML("<span class='tag tag-M'>MRSA</span>"))
                 ),
                 column(4,
                        span(class = "big-num", style = "color:#3498db", uiOutput("n_s")),
                        div(class = "lbl", HTML("<span class='tag tag-S'>S</span>"))
                 ),
                 column(4,
                        span(class = "big-num", style = "color:#95a5a6", uiOutput("n_steps")),
                        div(class = "lbl", "Steps")
                 )
               )
           )
    ),
    
    # ---- RIGHT: event panel + history ----
    column(4, style = "padding-left:6px;",
           uiOutput("right_panel"),
           div(class = "card",
               h5("MRSA count over time", style = "margin:0 0 6px"),
               plotOutput("history_plot", height = "175px")
           )
    )
  ),
  
  # ---- CONTROLS BAR: full width, sits snug below the grid row ----
  fluidRow(column(12, style = "padding:0 15px 6px;",
                  div(class = "card", style = "padding:12px 18px;",
                      fluidRow(style = "display:flex; align-items:center;",
                               # Play / Step buttons
                               column(2,
                                      div(style = "display:flex; gap:8px;",
                                          actionButton("auto_toggle", "\u25b6 Auto",
                                                       class = "btn-primary",
                                                       style = "flex:1; height:38px; font-size:14px;"),
                                          actionButton("step_once", "\u23e9 Step",
                                                       class = "btn-default",
                                                       style = "flex:1; height:38px; font-size:14px;")
                                      )
                               ),
                               # Speed slider
                               column(3,
                                      div(style = "padding:0 10px;",
                                          sliderInput("speed", "Steps / second", 1, 60, 10, 1,
                                                      width = "100%", ticks = FALSE)
                                      )
                               ),
                               # Reset + starting count
                               column(2,
                                      div(style = "display:flex; gap:8px; align-items:flex-end;",
                                          div(style = "flex:1;",
                                              tags$label("Start MRSA", style = "font-size:12px; font-weight:bold;"),
                                              numericInput("init_mrsa", label = NULL, value = 10, min = 1, max = 99,
                                                           width = "100%")
                                          ),
                                          actionButton("reset", "\U0001F504 Reset",
                                                       class = "btn-warning",
                                                       style = "flex:1; height:34px; margin-bottom:0px;")
                                      )
                               ),
                               # Status blurb
                               column(5,
                                      uiOutput("controls_status")
                               )
                      )
                  )
  )),
  
  # ---- BOTTOM: live math explainer ----
  fluidRow(column(12, style = "padding:0 15px 15px;",
                  div(class = "card",
                      div(style = "display:flex; align-items:center; gap:10px; margin-bottom:12px;",
                          h4(style = "margin:0;", "\U0001F9EE The maths — live, with real numbers"),
                          div(style = paste0("font-size:12px; color:#888; background:#f8f9fa;",
                                             "border-radius:5px; padding:3px 10px;"),
                              "Updates every step \u2014 orange = number plugged in from the current state")
                      ),
                      fluidRow(
                        
                        # ---- Col 1: Death + replacement equations ----
                        column(4,
                               div(style = "border-right:1px solid #eee; padding-right:18px;",
                                   h5(style = "color:#c0392b; margin:0 0 8px;",
                                      "\u2460 Who dies, and what are the replacement odds?"),
                                   uiOutput("math_step")
                               )
                        ),
                        
                        # ---- Col 2: Expected drift ----
                        column(4,
                               div(style = "border-right:1px solid #eee; padding:0 18px;",
                                   h5(style = "color:#2980b9; margin:0 0 8px;",
                                      "\u2461 Expected drift \u2014 which way is MRSA trending?"),
                                   uiOutput("math_drift")
                               )
                        ),
                        
                        # ---- Col 3: Extinction time ----
                        column(4,
                               div(style = "padding-left:18px;",
                                   h5(style = "color:#27ae60; margin:0 0 8px;",
                                      "\u2462 Rough extinction time estimate"),
                                   uiOutput("math_extinction")
                               )
                        )
                      )   # end inner fluidRow
                  )     # end card
  ))      # end bottom fluidRow
)

# ============================================================
# SERVER
# ============================================================

server <- function(input, output, session) {
  
  rv <- reactiveValues(
    cells        = init_cells(10),
    state        = "idle",   # "idle" | "cell_died"
    dead_idx     = NULL,
    probs        = NULL,
    auto_running = FALSE,
    history      = 10L,
    n_steps      = 0L,
    last_event   = NULL
  )
  
  # ---- Current fitness (reactive, driven by inputs) ----
  cur_fit <- reactive({
    if (input$antibiotics)
      list(fM = input$fM_on,  fS = input$fS_on)
    else
      list(fM = input$fM_off, fS = input$fS_off)
  })
  
  # ---- Helper: apply a replacement and advance history ----
  do_replace <- function(new_type) {
    dead_type              <- rv$cells[rv$dead_idx]
    rv$cells[rv$dead_idx]  <- new_type
    rv$last_event          <- list(new_type  = new_type,
                                   dead_type = dead_type,
                                   dead_idx  = rv$dead_idx,
                                   probs     = rv$probs)
    rv$n_steps             <- rv$n_steps + 1L
    new_n                  <- sum(rv$cells == "M")
    rv$history             <- c(rv$history, new_n)
    if (length(rv$history) > 600L) rv$history <- tail(rv$history, 600L)
    rv$state    <- "idle"
    rv$dead_idx <- NULL
    rv$probs    <- NULL
  }
  
  # ---- Helper: run one full random Moran step ----
  advance_one <- function(mu, fM, fS) {
    if (is.null(rv$cells)) return()
    res          <- moran_step_fn(rv$cells, mu, fM, fS)
    rv$cells     <- res$cells
    rv$last_event <- res
    rv$n_steps   <- rv$n_steps + 1L
    new_n        <- sum(res$cells == "M")
    rv$history   <- c(rv$history, new_n)
    if (length(rv$history) > 600L) rv$history <- tail(rv$history, 600L)
  }
  
  # ---- Reset ----
  observeEvent(input$reset, {
    n0              <- max(1L, min(99L, as.integer(input$init_mrsa)))
    rv$cells        <- init_cells(n0)
    rv$state        <- "idle"
    rv$dead_idx     <- NULL
    rv$probs        <- NULL
    rv$auto_running <- FALSE
    rv$history      <- n0
    rv$n_steps      <- 0L
    rv$last_event   <- NULL
    updateActionButton(session, "auto_toggle", label = "\u25b6 Auto")
  })
  
  # ---- Manual grid click: kill a cell ----
  observeEvent(input$grid_click, {
    if (rv$auto_running) return()
    req(rv$cells)
    
    x <- round(input$grid_click$x)
    y <- round(input$grid_click$y)
    if (is.null(x) || is.null(y)) return()
    if (x < 1 || x > 10 || y < 1 || y > 10) return()
    
    # In draw_grid: y=10 is top row (index 1-10), y=1 is bottom row (91-100)
    row_grid <- 11L - as.integer(y)
    idx      <- (row_grid - 1L) * 10L + as.integer(x)
    if (idx < 1L || idx > 100L) return()
    
    rv$dead_idx <- idx
    rv$state    <- "cell_died"
    fit         <- isolate(cur_fit())
    rv$probs    <- calc_probs(rv$cells, idx,
                              isolate(input$mu), fit$fM, fit$fS)
  })
  
  # ---- Replacement button: user picks MRSA ----
  observeEvent(input$replace_M, {
    req(rv$state == "cell_died", !is.null(rv$dead_idx))
    do_replace("M")
  })
  
  # ---- Replacement button: user picks S ----
  observeEvent(input$replace_S, {
    req(rv$state == "cell_died", !is.null(rv$dead_idx))
    do_replace("S")
  })
  
  # ---- Replacement button: random draw using computed probabilities ----
  observeEvent(input$replace_random, {
    req(rv$state == "cell_died", !is.null(rv$probs))
    do_replace(rand_replacement(rv$probs))
  })
  
  # ---- Step once (auto-picks victim and replacement randomly) ----
  observeEvent(input$step_once, {
    if (rv$auto_running) return()
    req(rv$cells)
    fit <- cur_fit()
    advance_one(input$mu, fit$fM, fit$fS)
    rv$state    <- "idle"
    rv$dead_idx <- NULL
    rv$probs    <- NULL
  })
  
  # ---- Auto toggle ----
  observeEvent(input$auto_toggle, {
    rv$auto_running <- !rv$auto_running
    rv$state    <- "idle"
    rv$dead_idx <- NULL
    rv$probs    <- NULL
    updateActionButton(session, "auto_toggle",
                       label = if (rv$auto_running) "\u23f8 Pause" else "\u25b6 Auto")
  })
  
  # ---- Auto loop: self-rescheduling observer ----
  # Reads input$speed and cur_fit() OUTSIDE isolate so parameter changes
  # take effect immediately; rv writes happen inside isolate to avoid loops.
  observe({
    req(rv$auto_running)
    invalidateLater(ceiling(1000 / input$speed))
    
    mu  <- input$mu
    fit <- cur_fit()   # reads antibiotics + fitness sliders
    
    isolate({
      if (!rv$auto_running || is.null(rv$cells)) return()
      n_M <- sum(rv$cells == "M")
      if (n_M == 0L || n_M == 100L) {
        rv$auto_running <- FALSE
        updateActionButton(session, "auto_toggle", label = "\u25b6 Auto")
        return()
      }
      advance_one(mu, fit$fM, fit$fS)
    })
  })
  
  # ===========================================================
  # OUTPUTS
  # ===========================================================
  
  # ---- Controls bar status blurb ----
  output$controls_status <- renderUI({
    n_M  <- sum(rv$cells == "M")
    fit  <- cur_fit()
    abx  <- input$antibiotics
    
    if (rv$auto_running) {
      col <- if (abx) "#e67e22" else "#27ae60"
      msg <- if (abx)
        paste0("\U0001F48A Antibiotics ON \u2014 MRSA fitness ",
               fit$fM, " vs S fitness ", fit$fS,
               ". MRSA is being <b>rescued</b> each pulse.")
      else
        paste0("Running \u2014 immigration (\u03bc = ", input$mu,
               ") is trickling in S replacements. ",
               if (n_M == 0) "<b>MRSA went extinct!</b>"
               else paste0(n_M, " MRSA remain."))
      div(style = paste0("border-left:3px solid ", col,
                         ";padding:6px 12px;font-size:13px;"),
          HTML(msg))
      
    } else if (rv$state == "cell_died") {
      div(style = "border-left:3px solid #f0a500;padding:6px 12px;font-size:13px;",
          HTML("\U0001F7E0 A cell is dead \u2014 choose a replacement in the panel above,
              or hit <b>Let fate decide</b>."))
      
    } else {
      div(style = "border-left:3px solid #bdc3c7;padding:6px 12px;
                   font-size:13px;color:#888;",
          HTML(paste0(
            "\U0001F446 <b>Manual mode</b> \u2014 click any cell to kill it, ",
            "or press <b>Auto</b> / <b>Step</b> to run automatically. &nbsp;",
            "<span style='color:#e74c3c;'>", n_M, " MRSA</span> / ",
            "<span style='color:#3498db;'>", 100 - n_M, " S</span> right now."
          )))
    }
  })
  
  # ---- Fitness summary badge ----
  output$fitness_summary <- renderUI({
    fit <- cur_fit()
    bg  <- if (input$antibiotics) "#fef9e7" else "#eafaf1"
    bc  <- if (input$antibiotics) "#e67e22" else "#27ae60"
    HTML(paste0(
      "<div style='background:", bg, ";border-left:3px solid ", bc,
      ";padding:6px 10px;border-radius:0 6px 6px 0;margin-top:6px;font-size:13px;'>",
      "MRSA: <b>", fit$fM, "</b> &nbsp;\u2502&nbsp; S: <b>", fit$fS, "</b>",
      "</div>"
    ))
  })
  
  # The colony grid
  output$grid_plot <- renderPlot({
    req(rv$cells)
    draw_grid(rv$cells, rv$dead_idx)
  }, bg = "transparent")
  
  # Counters
  output$n_mrsa  <- renderUI({ HTML(as.character(sum(rv$cells == "M"))) })
  output$n_s     <- renderUI({ HTML(as.character(sum(rv$cells == "S"))) })
  output$n_steps <- renderUI({ HTML(as.character(rv$n_steps)) })
  
  # ---- Right panel: fixed-height card, content swaps but structure stays put ----
  output$right_panel <- renderUI({
    
    fit   <- cur_fit()
    ev    <- rv$last_event
    state <- rv$state
    
    # ----------------------------------------------------------------
    # Decide which probabilities to display:
    #   cell_died  → probs for the specific dead cell
    #   otherwise  → probs from the last event (auto or step)
    #                if no event yet, compute from whole-population avg
    # ----------------------------------------------------------------
    if (state == "cell_died" && !is.null(rv$probs)) {
      p        <- rv$probs
      dead_lbl <- if (!is.null(rv$dead_idx) && rv$cells[rv$dead_idx] == "M")
        "<span class='tag tag-M'>MRSA</span>"
      else
        "<span class='tag tag-S'>S</span>"
      src_lbl  <- "\U0001F480 This dead cell:"
    } else if (!is.null(ev)) {
      p        <- ev$probs
      dead_lbl <- if (ev$dead_type == "M") "<span class='tag tag-M'>MRSA</span>"
      else "<span class='tag tag-S'>S</span>"
      src_lbl  <- if (rv$auto_running) "\u267B\uFE0F Last step (auto):"
      else                 "\u267B\uFE0F Last step:"
    } else {
      # No event yet — compute population-average expected probs
      mu   <- input$mu
      n_M  <- sum(rv$cells == "M")
      n_S  <- 100L - n_M
      tot  <- fit$fM * n_M + fit$fS * n_S
      if (tot <= 0) tot <- 1e-12
      p <- list(
        p_imm     = mu,
        p_clone_M = (1 - mu) * fit$fM * n_M / tot,
        p_clone_S = (1 - mu) * fit$fS * n_S / tot,
        n_M = n_M, n_S = n_S
      )
      p$p_M <- p$p_clone_M
      p$p_S <- p$p_imm + p$p_clone_S
      dead_lbl <- "<span style='color:#aaa'>—</span>"
      src_lbl  <- "\U0001F4CA Population average:"
    }
    
    pM  <- round(p$p_M       * 100, 1)
    pS  <- round(p$p_S       * 100, 1)
    pi  <- round(p$p_imm     * 100, 1)
    pcM <- round(p$p_clone_M * 100, 1)
    pcS <- round(p$p_clone_S * 100, 1)
    
    # ---- Status header badge (same height in every state) ----
    hdr_bg  <- if (state == "cell_died")        "#fef9e7"
    else if (rv$auto_running)         "#eafaf1"
    else                              "#f8f9fa"
    hdr_bc  <- if (state == "cell_died")        "#f0a500"
    else if (rv$auto_running)         "#27ae60"
    else                              "#bdc3c7"
    hdr_txt <- if (state == "cell_died")
      "\U0001F480 <b>Cell died!</b> Pick a replacement below."
    else if (rv$auto_running)
      paste0(
        "\u2699\uFE0F <b>Auto running</b> \u2014 ",
        if (input$antibiotics)
          paste0("\U0001F48A antibiotics ON (fM=", fit$fM,
                 ", fS=", fit$fS, ")")
        else
          paste0("no antibiotics (fM=", fit$fM,
                 ", fS=", fit$fS, ")")
      )
    else
      "\U0001F446 <b>Manual</b> \u2014 click any cell to kill it, or use Step / Auto."
    
    # ---- Last event line (fixed height via min-height) ----
    if (!is.null(ev)) {
      outcome_col <- if (ev$new_type == "M") "#e74c3c" else "#3498db"
      outcome_lbl <- if (ev$new_type == "M") "\U0001F534 MRSA moved in"
      else                     "\U0001F535 S moved in"
      ev_html <- paste0(
        if (ev$dead_type=="M") "<span class='tag tag-M'>MRSA</span>"
        else "<span class='tag tag-S'>S</span>",
        " died \u2192 <b style='color:", outcome_col, ";'>", outcome_lbl, "</b>"
      )
    } else {
      ev_html <- "<span style='color:#aaa;'>No steps yet</span>"
    }
    
    # ---- Buttons: always rendered, invisible when not actionable ----
    btn_vis <- if (state == "cell_died") "visible" else "hidden"
    
    div(class = "card",
        
        # Status badge — always same height
        div(style = paste0("background:", hdr_bg, ";border-left:4px solid ", hdr_bc,
                           ";padding:8px 10px;border-radius:0 6px 6px 0;",
                           "font-size:13px;margin-bottom:10px;min-height:38px;",
                           "display:flex;align-items:center;"),
            HTML(hdr_txt)
        ),
        
        # Probability box — always shown, source label changes
        div(style = paste0("background:#f8f9fa;border-radius:8px;",
                           "padding:12px;margin-bottom:10px;"),
            div(style = "display:flex;justify-content:space-between;align-items:baseline;",
                h5("Replacement probabilities", style = "margin:0 0 8px;"),
                div(style = "font-size:11px;color:#aaa;", HTML(src_lbl))
            ),
            
            HTML(paste0(
              # Dead cell type row
              "<div style='font-size:12px;color:#777;margin-bottom:8px;'>",
              "Dead cell: ", dead_lbl, "</div>",
              
              # MRSA row
              "<div style='margin:5px 0;'>",
              "<span class='tag tag-M'>MRSA</span> clone: <b>", pM, "%</b>",
              "<span style='color:#999;font-size:11px;margin-left:8px;'>",
              p$n_M, " cells \u00d7 fitness ", fit$fM, "</span></div>",
              
              # S breakdown
              "<div style='margin:5px 0;'>",
              "<span class='tag tag-S'>S</span> total: <b>", pS, "%</b></div>",
              "<div style='margin:2px 0 10px 18px;font-size:11px;color:#777;'>",
              "\u21b3 immigrant (\u03bc=", input$mu, "): <b>", pi, "%</b><br/>",
              "\u21b3 S clone: <b>", pcS, "%</b>",
              " &nbsp;(", p$n_S, " cells \u00d7 fitness ", fit$fS, ")</div>"
            )),
            
            # Probability bar — always same height
            div(class = "prob-bar",
                div(class = "prob-label",
                    style = paste0("width:", pM, "%; background:#e74c3c;"),
                    if (pM >= 8) paste0(pM, "%") else ""),
                div(class = "prob-label",
                    style = paste0("width:", pS, "%; background:#3498db;"),
                    if (pS >= 8) paste0(pS, "%") else "")
            )
        ),
        
        # Replacement buttons — always in DOM, just hidden when not applicable
        div(style = paste0("visibility:", btn_vis, ";"),
            fluidRow(
              column(6,
                     actionButton("replace_M",
                                  HTML(paste0("<span class='tag tag-M'>MRSA</span><br/>",
                                              "<small>", pM, "% chance</small>")),
                                  class = "btn btn-danger btn-sm",
                                  style = "width:100%; height:55px;")
              ),
              column(6,
                     actionButton("replace_S",
                                  HTML(paste0("<span class='tag tag-S'>S</span><br/>",
                                              "<small>", pS, "% chance</small>")),
                                  class = "btn btn-primary btn-sm",
                                  style = "width:100%; height:55px;")
              )
            ),
            div(style = "margin-top:6px;",
                actionButton("replace_random",
                             "\U0001F3B2 Let fate decide (random draw using these probabilities)",
                             class = "btn btn-success btn-sm", style = "width:100%")
            )
        ),
        
        # Last event — always same height
        div(style = paste0("margin-top:10px;padding-top:8px;",
                           "border-top:1px solid #eee;font-size:13px;",
                           "min-height:28px;"),
            HTML(paste0("<b>Last event:</b> &nbsp;", ev_html))
        )
    )   # end card
  })
  
  # ============================================================
  # MATH PANEL OUTPUTS
  # ============================================================
  
  # Tiny helper: wrap a number in an orange <b> tag
  hi <- function(x, digits = 3) {
    paste0("<b style='color:#e67e22'>", signif(x, digits), "</b>")
  }
  # Wrap a formula fragment in grey
  gr <- function(txt) paste0("<span style='color:#888'>", txt, "</span>")
  
  # ---- Panel 1: death probability + replacement equations with live numbers ----
  output$math_step <- renderUI({
    req(rv$cells)
    fit  <- cur_fit()
    fM   <- fit$fM;  fS <- fit$fS;  mu <- input$mu
    n_M  <- sum(rv$cells == "M")
    n_S  <- 100L - n_M
    N    <- 100L
    x    <- n_M / N
    
    # total fitness denominator
    tot  <- fM * n_M + fS * n_S
    
    # P_up  = (1-mu)(1-x) * fM*i / total_fit          [Eq. 1 in paper]
    p_up  <- (1 - mu) * (1 - x) * (fM * n_M) / tot
    # P_down = x * [mu + (1-mu)*fS*(N-i)/total_fit]   [Eq. 2]
    p_dn  <- x * (mu + (1 - mu) * fS * n_S / tot)
    
    HTML(paste0(
      # Death step
      "<div style='background:#fdf2f8;border-radius:6px;padding:10px;margin-bottom:8px;'>",
      "<b>Step 1 — Death</b><br/>",
      "One of the 100 cells is picked at random to die.<br/><br/>",
      
      "P(MRSA dies) = ", gr("i / N"), " = ",
      hi(n_M), " / ", hi(N), " = ", hi(x, 2), "<br/>",
      "P(S dies) = ", gr("(N-i) / N"), " = ",
      hi(n_S), " / ", hi(N), " = ", hi(1 - x, 2),
      "</div>",
      
      # Replacement step
      "<div style='background:#eaf4fb;border-radius:6px;padding:10px;margin-bottom:8px;'>",
      "<b>Step 2 — Replacement</b><br/>",
      "The empty slot is filled by…<br/><br/>",
      
      "\u2022 An <b>immigrant S</b> with prob ", gr("\u03bc"), " = ", hi(mu), "<br/>",
      "\u2022 A <b>clone</b> drawn proportional to fitness ", gr("(1\u2212\u03bc)"),
      " = ", hi(1 - mu, 2),
      " of the time<br/><br/>",
      
      "<b>Fitness denominator:</b><br/>",
      gr("fM\u00b7i + fS\u00b7(N\u2212i)"), " = ",
      hi(fM), "\u00d7", hi(n_M), " + ", hi(fS), "\u00d7", hi(n_S),
      " = ", hi(tot),
      "</div>",
      
      # Pup / Pdown
      "<div style='background:#eafaf1;border-radius:6px;padding:10px;'>",
      "<b>Step 3 — Net transition probabilities</b> <em>(Eq. 1 & 2)</em><br/><br/>",
      
      "P<sub>up</sub> = ", gr("(1\u2212\u03bc)(1\u2212x)\u00b7fM\u00b7i / total"),
      "<br/>= ", hi(1-mu,2), "\u00d7", hi(1-x,2), "\u00d7", hi(fM),
      "\u00d7", hi(n_M), " / ", hi(tot),
      " = <b style='color:#e74c3c'>", round(p_up, 4), "</b><br/><br/>",
      
      "P<sub>down</sub> = ",
      gr("x\u00b7[\u03bc + (1\u2212\u03bc)\u00b7fS\u00b7(N\u2212i) / total]"),
      "<br/>= ", hi(x,2), "\u00d7[", hi(mu), " + ", hi(1-mu,2), "\u00d7",
      hi(fS), "\u00d7", hi(n_S), " / ", hi(tot), "]",
      " = <b style='color:#3498db'>", round(p_dn, 4), "</b>",
      "</div>"
    ))
  })
  
  # ---- Panel 2: Expected drift E[Δx] and direction ----
  output$math_drift <- renderUI({
    req(rv$cells)
    fit  <- cur_fit()
    fM   <- fit$fM;  fS <- fit$fS;  mu <- input$mu
    n_M  <- sum(rv$cells == "M")
    n_S  <- 100L - n_M
    N    <- 100L
    x    <- n_M / N
    
    tot  <- fM * x + fS * (1 - x)
    
    # Full drift equation (Eq. 4)
    sel_term   <- (1 - mu) * x * (1 - x) * (fM - fS) / tot
    imm_term   <- mu * x
    delta_x    <- (sel_term - imm_term) / N
    delta_i    <- delta_x * N    # expected change in count per step
    
    # Neutral approximation (Eq. 5): E[Δx] ≈ -(μ/N)·x
    delta_x_neutral <- -(mu / N) * x
    
    arrow  <- if (delta_i > 0.0001)  "\u2191 MRSA rising"  else
      if (delta_i < -0.0001) "\u2193 MRSA falling" else
        "\u2194 approximately neutral"
    acol   <- if (delta_i > 0.0001) "#e74c3c" else
      if (delta_i < -0.0001) "#3498db" else "#888"
    
    HTML(paste0(
      "<div style='background:#eaf4fb;border-radius:6px;padding:10px;margin-bottom:8px;'>",
      "<b>Full drift formula</b> <em>(Eq. 4)</em><br/><br/>",
      
      "E[\u0394x] = ", gr("(1/N) \u00d7 [sel. term \u2212 imm. term]"), "<br/><br/>",
      
      "<b>Selection term</b><br/>",
      gr("(1\u2212\u03bc)\u00b7x(1\u2212x)(fM\u2212fS) / (fM\u00b7x + fS\u00b7(1\u2212x))"),
      "<br/>= ", hi(1-mu,2), "\u00d7", hi(x,3), "\u00d7", hi(1-x,3),
      "\u00d7(", hi(fM), "\u2212", hi(fS), ") / ", hi(tot, 4),
      " = ", hi(sel_term, 4), "<br/><br/>",
      
      "<b>Immigration term</b><br/>",
      gr("\u03bc \u00d7 x"), " = ", hi(mu), "\u00d7", hi(x, 3),
      " = ", hi(imm_term, 4), "<br/><br/>",
      
      "E[\u0394x] = (", hi(sel_term,4), " \u2212 ", hi(imm_term,4),
      ") / ", hi(N),
      " = <b>", signif(delta_x, 4), "</b>",
      "</div>",
      
      "<div style='background:#eafaf1;border-radius:6px;padding:10px;margin-bottom:8px;'>",
      "<b>In plain counts:</b> E[\u0394i] per step<br/>",
      "= E[\u0394x] \u00d7 N = ", signif(delta_x,4), " \u00d7 100",
      " = <b>", signif(delta_i, 3), "</b><br/><br/>",
      
      "<span style='font-size:16px; color:", acol, ";'><b>", arrow, "</b></span>",
      "</div>",
      
      "<div style='background:#fdf2f8;border-radius:6px;padding:10px;'>",
      "<b>Neutral shortcut</b> <em>(Eq. 5, when fM = fS)</em><br/>",
      "E[\u0394x] \u2248 \u2212(\u03bc/N)\u00b7x",
      " = \u2212(", hi(mu), "/", hi(N), ")\u00d7", hi(x, 3),
      " = <b>", signif(delta_x_neutral, 4), "</b><br/>",
      gr("(selection terms cancel; only immigration drives decline)"),"</div>"
    ))
  })
  
  # ---- Panel 3: Extinction time estimates ----
  output$math_extinction <- renderUI({
    req(rv$cells)
    mu  <- input$mu
    fM  <- input$fM_off   # always use off-abx fitness for T_ext
    fS  <- input$fS_off
    n_M <- sum(rv$cells == "M")
    N   <- 100L
    
    s        <- max(0, fS - fM)        # cost of resistance = fS - fM
    lambda_off <- (1 - mu) * s + mu    # Eq. 13
    
    # Neutral case (Eq. 11)
    t_neutral  <- if (mu > 0 && n_M > 0)
      (N / mu) * log(n_M) else Inf
    
    # With cost of resistance (Eq. 15)
    t_cost     <- if (lambda_off > 0 && n_M > 0)
      (N / lambda_off) * log(n_M) else Inf
    
    # Expected count right now from analytic formula (Eq. 8)
    # E[i_t] ≈ i_0 * exp(-mu/N * t)  — just shows the formula, not a running calc
    decay_rate <- mu / N
    
    fmt_t <- function(t) {
      if (!is.finite(t) || t > 1e8) return("<em>very long / undefined</em>")
      if (t < 1)                     return("<1 step")
      paste0("<b>~", format(round(t), big.mark = ","), " steps</b>")
    }
    
    HTML(paste0(
      "<div style='background:#eafaf1;border-radius:6px;padding:10px;margin-bottom:8px;'>",
      "<b>Exponential decay of E[i\u209c]</b> <em>(Eq. 8)</em><br/>",
      "In the neutral case, the average MRSA count decays as:<br/><br/>",
      "E[i\u209c] = i\u2080 \u00d7 (1 \u2212 \u03bc/N)<sup>t</sup><br/>",
      "\u2248 i\u2080 \u00d7 exp(\u2212 \u03bc/N \u00d7 t)<br/><br/>",
      "Decay rate = \u03bc/N = ", hi(mu), "/100 = <b>", signif(decay_rate, 3), "</b> per step<br/>",
      gr(paste0("(Each step, on average ", round(decay_rate * 100, 2),
                "% of the current MRSA count is lost to immigration)")),
      "</div>",
      
      "<div style='background:#eaf4fb;border-radius:6px;padding:10px;margin-bottom:8px;'>",
      "<b>Neutral extinction time</b> <em>(Eq. 11)</em><br/>",
      "T\u209b\u2093\u209c \u2248 (N/\u03bc) \u00d7 log(i\u2080)<br/><br/>",
      "= (", hi(N), "/", hi(mu), ") \u00d7 log(", hi(n_M), ")<br/>",
      "= ", fmt_t(t_neutral), "<br/>",
      gr("<em>\"How long until the average count hits 1, using only immigration?\"</em>"),
      "</div>",
      
      "<div style='background:#fdf2f8;border-radius:6px;padding:10px;'>",
      "<b>With cost of resistance</b> <em>(Eq. 15)</em><br/>",
      "\u03bb<sub>off</sub> = (1\u2212\u03bc)\u00b7s + \u03bc &nbsp;where s = fS\u2212fM<br/><br/>",
      "s = ", hi(fS), " \u2212 ", hi(fM), " = <b>", round(s, 3), "</b><br/>",
      "\u03bb<sub>off</sub> = ", hi(1-mu,3), "\u00d7", hi(s,3),
      " + ", hi(mu), " = <b>", round(lambda_off, 4), "</b><br/><br/>",
      "T<sup>off</sup>\u209b\u2093\u209c \u2248 (N/\u03bb<sub>off</sub>) \u00d7 log(i\u2080)<br/>",
      "= (", hi(N), "/", hi(lambda_off,4), ") \u00d7 log(", hi(n_M), ")<br/>",
      fmt_t(t_cost), "<br/><br/>",
      if (s > 0)
        paste0(gr(paste0(
          "<em>Fitness cost (s=", round(s,3), ") + immigration combine: ",
          "clearance is ", round(lambda_off / mu, 1), "\u00d7 faster than immigration alone.</em>"
        )))
      else
        gr("<em>fM = fS off antibiotics: resistance has no cost, only immigration drives clearance.</em>"),
      "</div>"
    ))
  })
  
  # ---- History plot ----
  output$history_plot <- renderPlot({
    h <- rv$history
    if (length(h) < 2) {
      return(
        ggplot() + theme_void() +
          annotate("text", x = 0.5, y = 0.5,
                   label = "Run some steps to see history",
                   colour = "grey50", size = 4)
      )
    }
    df <- data.frame(t = seq_along(h) - 1L, n = h)
    
    ggplot(df, aes(x = t, y = n)) +
      geom_line(colour = "#e74c3c", linewidth = 0.8) +
      geom_hline(yintercept = c(0, 100), linetype = "dashed",
                 colour = "grey75", linewidth = 0.4) +
      labs(x = "Time step", y = "MRSA count") +
      scale_y_continuous(limits = c(0, 100), breaks = c(0, 25, 50, 75, 100)) +
      theme_minimal(base_size = 11) +
      theme(
        panel.grid.minor = element_blank(),
        axis.title       = element_text(size = 10)
      )
  })
}

shinyApp(ui = ui, server = server)