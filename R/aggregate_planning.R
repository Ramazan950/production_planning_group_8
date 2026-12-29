# =====================================================================
# Topic: Aggregate Planning (Nahmias, Chapter 3)
#
#   Heuristic plans       : chase, level and mixed plans
#   Linear programming    : overtime, idle time and subcontracting options
#   Transportation method : north-west corner and cheapest cell first
#   Disaggregation        : square-root rule for product families
#
# Notation for period t:
#   D demand, n working days, W workers, H hired, F fired,
#   R regular time production, O overtime production, S subcontracted units,
#   U idle time (in units), I inventory at the end of the period
#
#   W_t = W_(t-1) + H_t - F_t
#   R_t + U_t = K n_t W_t          (K = units per worker per day)
#   I_t = I_(t-1) + R_t + O_t + S_t - D_t
#
# Only base R and shiny are used (files are read with fc_read_file from
# forecasting.R).
# =====================================================================


# ---------------------------------------------------------------------
# 1) PLANS AND COSTS
# A setting list "s" holds: name, D, n, K, W0, I0, IT and the unit costs
# cH, cF, cI, cR, cO, cS, cU
# ---------------------------------------------------------------------

# Cumulative net demand: starting inventory is subtracted and the
# required ending inventory is added to the last period.
ap_cum_net <- function(s) {
  x <- cumsum(s$D) - s$I0
  x[length(x)] <- x[length(x)] + s$IT
  x
}

# Completes the plan table from the decisions W, R, O and S.
ap_plan <- function(s, W, R = s$K * s$n * W, O = 0 * W, S = 0 * W) {
  change <- diff(c(s$W0, W))
  p <- data.frame(W = W, H = pmax(change, 0), F = pmax(-change, 0), R = R, O = O, S = S,
                  U = s$K * s$n * W - R, I = s$I0 + cumsum(R + O + S - s$D))
  round(p, 7) + 0                            # removes tiny errors such as -0
}

# Cost of each item.
ap_cost <- function(p, s) {
  c("Hiring" = s$cH * sum(p$H), "Firing" = s$cF * sum(p$F),
    "Holding" = s$cI * sum(p$I), "Regular time" = s$cR * sum(p$R),
    "Overtime" = s$cO * sum(p$O), "Subcontracting" = s$cS * sum(p$S),
    "Idle time" = s$cU * sum(p$U))
}

# Rounds workers up; very small differences are not counted.
ap_round_up <- function(W) ceiling(W - 1e-6)

# --- Heuristic plans: number of workers in each period ----------------

# Chase (zero-inventory) plan: each period makes its own net demand.
ap_chase <- function(s) {
  net <- pmax(ap_cum_net(s), 0)
  net <- diff(c(0, cummax(net)))
  net / (s$K * s$n)
}

# Plan with a constant workforce inside each block of periods.
# "change" holds the first period of every block (period 1 is always one).
# In a block, W is the smallest workforce that never causes a shortage.
#   one block              -> level plan
#   blocks chosen by user  -> mixed plan
ap_blocks <- function(s, change = 1) {
  T <- length(s$D)
  start <- sort(unique(c(1, change)))
  end <- c(start[-1] - 1, T)
  need <- ap_cum_net(s)
  W <- numeric(T)
  made <- 0                                  # production before the block
  for (b in seq_along(start)) {
    t <- start[b]:end[b]
    w <- max(0, (need[t] - made) / (s$K * cumsum(s$n[t])))
    W[t] <- w
    made <- made + w * s$K * sum(s$n[t])
  }
  W
}


# ---------------------------------------------------------------------
# 2) LINEAR PROGRAMMING
# ---------------------------------------------------------------------

# Two-phase simplex method: minimize cost %*% x, A x (dir) b, x >= 0.
# Returns NULL if there is no feasible solution.
ap_simplex <- function(cost, A, dir, b) {
  scale <- max(1, abs(b))
  b <- b / scale
  neg <- b < 0
  A[neg, ] <- -A[neg, ]
  b[neg] <- -b[neg]
  dir[neg] <- c("<=" = ">=", ">=" = "<=", "=" = "=")[dir[neg]]
  m <- nrow(A)
  n <- ncol(A)
  slack <- which(dir != "=")
  E <- matrix(0, m, length(slack))
  E[cbind(slack, seq_along(slack))] <- ifelse(dir[slack] == "<=", 1, -1)
  M <- cbind(A, E, diag(m), b)               # the last m variables are artificial
  real <- n + length(slack)
  basis <- real + 1:m
  easy <- which(dir == "<=")                 # slack variable starts in the basis
  basis[easy] <- n + match(easy, slack)

  pivot_until_optimal <- function(M, basis, cc, allowed) {
    z <- cc - as.numeric(cc[basis] %*% M[, seq_along(cc), drop = FALSE])
    for (iter in 1:20000) {
      j <- which(z[allowed] < -1e-9)
      if (length(j) == 0) break
      # largest improvement first; smallest index later (prevents cycling)
      j <- if (iter < 2000) allowed[which.min(z[allowed])] else allowed[j[1]]
      ratio <- ifelse(M[, j] > 1e-9, M[, ncol(M)] / M[, j], Inf)
      if (all(is.infinite(ratio))) return(NULL)          # unbounded
      ties <- which(ratio <= min(ratio) + 1e-12)
      i <- ties[which.min(basis[ties])]
      M[i, ] <- M[i, ] / M[i, j]
      other <- setdiff(which(abs(M[, j]) > 1e-13), i)
      M[other, ] <- M[other, ] - outer(M[other, j], M[i, ])
      z <- z - z[j] * M[i, seq_along(cc)]
      basis[i] <- j
    }
    list(M = M, basis = basis)
  }

  # Phase 1: remove the artificial variables
  c1 <- c(rep(0, real), rep(1, m))
  r <- pivot_until_optimal(M, basis, c1, 1:real)
  if (sum(r$M[r$basis > real, ncol(M)]) > 1e-7) return(NULL)
  for (i in which(r$basis > real)) {         # artificial variable stuck at zero
    j <- which(abs(r$M[i, 1:real]) > 1e-7)
    if (length(j) == 0) next
    j <- j[1]
    r$M[i, ] <- r$M[i, ] / r$M[i, j]
    for (k in setdiff(1:m, i)) r$M[k, ] <- r$M[k, ] - r$M[k, j] * r$M[i, ]
    r$basis[i] <- j
  }
  # Phase 2: the real objective
  r <- pivot_until_optimal(r$M, r$basis, c(cost, rep(0, length(slack) + m)), 1:real)
  if (is.null(r)) return(NULL)
  x <- numeric(real + m)
  x[r$basis] <- r$M[, ncol(M)]
  pmax(x[1:n], 0) * scale
}

# The aggregate planning model. If W is given, the workforce is fixed
# (used after the workers are rounded up).
#   overtime / subcontract : TRUE if the option is allowed
#   ot_max : largest overtime as a fraction of regular capacity
#   sub_max: largest number of subcontracted units per period
ap_lp <- function(s, overtime, idle, subcontract, ot_max = Inf, sub_max = Inf, W = NULL) {
  T <- length(s$D)
  v <- c("W", "H", "F", "R", "O", "S", "I")
  col <- function(name, t) (match(name, v) - 1) * T + t
  cap <- s$K * s$n                           # units per worker in each period
  cost <- numeric(7 * T)
  A <- NULL
  dir <- character(0)
  b <- numeric(0)
  add <- function(j, a, d, rhs) {
    row <- numeric(7 * T)
    row[j] <- a
    A <<- rbind(A, row)
    dir <<- c(dir, d)
    b <<- c(b, rhs)
  }
  for (t in 1:T) {
    cost[col("W", t)] <- s$cU * cap[t]       # idle cost = cU (K n W - R)
    cost[col("H", t)] <- s$cH
    cost[col("F", t)] <- s$cF
    cost[col("R", t)] <- s$cR - s$cU
    cost[col("O", t)] <- s$cO
    cost[col("S", t)] <- s$cS
    cost[col("I", t)] <- s$cI
    # Workforce balance
    if (t == 1) add(c(col("W", 1), col("H", 1), col("F", 1)), c(1, -1, 1), "=", s$W0)
    else add(c(col("W", t), col("W", t - 1), col("H", t), col("F", t)), c(1, -1, -1, 1), "=", 0)
    # Regular capacity
    add(c(col("R", t), col("W", t)), c(1, -cap[t]), if (idle) "<=" else "=", 0)
    # Overtime and subcontracting limits
    if (!overtime) add(col("O", t), 1, "<=", 0)
    else if (is.finite(ot_max)) add(c(col("O", t), col("W", t)), c(1, -ot_max * cap[t]), "<=", 0)
    if (!subcontract) add(col("S", t), 1, "<=", 0)
    else if (is.finite(sub_max)) add(col("S", t), 1, "<=", sub_max)
    # Inventory balance
    j <- c(col("I", t), col("R", t), col("O", t), col("S", t))
    if (t == 1) add(j, c(1, -1, -1, -1), "=", s$I0 - s$D[1])
    else add(c(j, col("I", t - 1)), c(1, -1, -1, -1, -1), "=", -s$D[t])
    if (!is.null(W)) add(col("W", t), 1, "=", W[t])
  }
  add(col("I", T), 1, ">=", s$IT)
  x <- ap_simplex(cost, A, dir, b)
  if (is.null(x)) return(NULL)
  g <- function(name) round(x[col(name, 1:T)], 8)
  ap_plan(s, if (is.null(W)) g("W") else W, g("R"), g("O"), g("S"))
}


# ---------------------------------------------------------------------
# 3) TRANSPORTATION METHOD
# Rows: starting inventory; regular time, overtime and subcontracting of
#       each period.   Columns: demand of each period, ending inventory,
#       unused capacity.
# Cell cost = production cost + holding cost x periods held.
# Producing for an earlier period (backorder) is not allowed.
# ---------------------------------------------------------------------
ap_transport_table <- function(s, reg, ot, sub) {
  T <- length(s$D)
  period <- c(1, rep(1:T, each = 3))
  unit <- c(0, rep(c(s$cR, s$cO, s$cS), T))
  supply <- c(s$I0, as.numeric(rbind(reg, ot, sub)))
  C <- outer(seq_along(period), 1:(T + 1),
             function(i, j) ifelse(j >= period[i], unit[i] + s$cI * (j - period[i]), NA))
  # Cost of an unused unit: idle time for regular capacity; starting
  # inventory that is never used is held in all periods.
  idle <- c(s$cI * T, rep(c(s$cU, 0, 0), T))
  type <- c("Starting inventory", rep(c("Regular", "Overtime", "Subcontract"), T))
  list(C = cbind(C, idle), supply = supply, demand = c(s$D, s$IT), idle = idle,
       period = period, type = type,
       row = c("Starting inventory", paste(rep(s$name, each = 3), "-", type[-1])),
       col = c(s$name, "Ending inventory", "Unused capacity"))
}

# First period whose cumulative demand is above the cumulative capacity (or NA)
ap_transport_short <- function(tab) {
  T <- length(tab$demand) - 1
  cap <- sapply(1:T, function(t) sum(tab$supply[tab$period <= t]))
  need <- cumsum(tab$demand[1:T])
  need[T] <- need[T] + tab$demand[T + 1]
  which(need > cap + 1e-6)[1]
}

# North-west corner: start at the top left cell, move right or down.
ap_northwest <- function(tab) {
  supply <- tab$supply
  demand <- c(tab$demand, sum(supply) - sum(tab$demand))
  X <- matrix(0, length(supply), length(demand))
  i <- j <- 1
  while (i <= length(supply) && j <= length(demand)) {
    x <- min(supply[i], demand[j])
    X[i, j] <- x
    supply[i] <- supply[i] - x
    demand[j] <- demand[j] - x
    if (supply[i] <= 1e-9) i <- i + 1 else j <- j + 1
  }
  X
}

# Cheapest cell first: columns are filled in time order, each one from its
# cheapest cells. Without backorders this gives the optimal solution.
# (If an unused unit has a cost, using it saves that cost.)
ap_cheapest <- function(tab) {
  supply <- tab$supply
  J <- length(tab$demand)
  X <- matrix(0, length(supply), J + 1)
  for (j in 1:J) {
    left <- tab$demand[j]
    for (i in order(tab$C[, j] - tab$idle, na.last = NA)) {
      x <- min(supply[i], left)
      X[i, j] <- x
      supply[i] <- supply[i] - x
      left <- left - x
    }
  }
  X[, J + 1] <- supply
  X
}

# Plan table of a transportation solution
ap_transport_plan <- function(s, tab, X, W) {
  T <- length(s$D)
  made <- rowSums(X[, 1:(T + 1), drop = FALSE])
  g <- function(type) made[tab$type == type]
  p <- ap_plan(s, W, g("Regular"), g("Overtime"), g("Subcontract"))
  p$U <- pmax(X[tab$type == "Regular", T + 2], 0)
  p
}


# ---------------------------------------------------------------------
# 4) DISAGGREGATION: square-root rule
#   minimize  sum( A_j L_j / Y_j )   subject to  sum(Y_j) = X, a_j <= Y_j <= b_j
#   Y_j = X sqrt(A_j L_j) / sum( sqrt(A_i L_i) )
#   (A = setup cost, L = annual demand). Families outside their limits are
#   fixed at the limit and the rule is repeated for the others.
# ---------------------------------------------------------------------
ap_square_root <- function(X, A, L, a = 0 * A, b = Inf + 0 * A) {
  Y <- rep(NA_real_, length(A))
  free <- rep(TRUE, length(A))
  root <- sqrt(A * L)
  while (any(free)) {
    left <- X - sum(Y[!free])
    y <- left * root / sum(root[free])
    low <- free & y < a
    high <- free & y > b
    under <- sum((a - y)[low])
    over <- sum((y - b)[high])
    if (!any(low | high)) {
      Y[free] <- y[free]
      break
    }
    if (over >= under) Y[high] <- b[high]
    if (under >= over) Y[low] <- a[low]
    free <- is.na(Y)
  }
  Y
}


# ---------------------------------------------------------------------
# 5) SCREEN (UI)
# All pages use the same id, so they share the data and the costs.
# ---------------------------------------------------------------------
ap_example <- data.frame(
  name = c("January", "February", "March", "April", "May", "June"),
  D = c(1280, 640, 900, 1200, 2000, 1400), n = c(20, 24, 18, 26, 22, 15))

ap_example_families <- data.frame(
  name = c("Family A", "Family B", "Family C"), A = c(200, 120, 80),
  L = c(6000, 5000, 4000), a = c(0, 0, 0), b = c(NA, NA, NA))

# A table of input boxes
ap_grid <- function(ns, x, prefix, titles) {
  cell <- function(i, j) {
    id <- ns(paste(prefix, names(x)[j], i, sep = "_"))
    tags$td(style = "padding: 0 6px 0 0;",
            if (j == 1) textInput(id, NULL, x[i, j], width = "150px")
            else numericInput(id, NULL, x[i, j], min = 0, width = "120px"))
  }
  tags$table(
    tags$tr(lapply(titles, function(h) tags$th(h, style = "padding: 0 6px 6px 0;"))),
    lapply(seq_len(nrow(x)), function(i) tags$tr(lapply(seq_along(x), function(j) cell(i, j)))))
}

aggregate_planning_ui <- function(id, page) {
  ns <- NS(id)
  num <- function(name, label, value, ...) numericInput(ns(name), label, value, min = 0, ...)

  plan_output <- function(prefix) tagList(
    h4(textOutput(ns(paste0(prefix, "_title")))),
    plotOutput(ns(paste0(prefix, "_plot")), height = "340px"),
    h4("Cost of the plan"),
    tableOutput(ns(paste0(prefix, "_cost"))),
    p("In the plan tables, regular time, overtime, subcontract and idle are in units."),
    h4(textOutput(ns(paste0(prefix, "_h1")))),
    div(style = "overflow-x: auto;", tableOutput(ns(paste0(prefix, "_plan1")))),
    h4(textOutput(ns(paste0(prefix, "_h2")))),
    div(style = "overflow-x: auto;", tableOutput(ns(paste0(prefix, "_plan2")))))

  switch(page,
    data = fluidPage(
      fluidRow(
        column(6,
          h4("Demand forecasts and working days"),
          fileInput(ns("file"), "Upload an Excel or csv file (period, demand, working days)",
                    accept = c(".xlsx", ".xls", ".csv")),
          actionLink(ns("example"), "Use the example data"),
          p(em(textOutput(ns("source"), inline = TRUE))),
          p("All cells below, including the period names, can be edited."),
          uiOutput(ns("period_grid"))),
        column(3,
          h4("Costs"),
          num("cH", "Hiring cost per worker", 500),
          num("cF", "Firing cost per worker", 1000),
          num("cI", "Holding cost per unit per period", 80),
          radioButtons(ns("wage"), "Regular time cost is given",
                       c("per unit" = "unit", "per worker per day" = "worker")),
          num("cR", "Regular time cost", 100),
          num("cO", "Overtime cost per unit (full cost)", 150),
          num("cS", "Subcontracting cost per unit", 200),
          num("cU", "Extra cost per unit of idle time", 0)),
        column(3,
          h4("Plant data"),
          num("W0", "Starting workforce", 300),
          num("I0", "Starting inventory", 500),
          num("IT", "Required ending inventory", 600),
          h4("Productivity"),
          radioButtons(ns("Kmode"), "K (units per worker per day)",
                       c("Compute from past data" = "past", "Enter directly" = "direct")),
          conditionalPanel("input.Kmode == 'direct'", ns = ns, num("K", "K", 0.147, step = 0.001)),
          conditionalPanel("input.Kmode == 'past'", ns = ns,
            num("past_units", "Units produced", 245),
            num("past_workers", "Number of workers", 76),
            num("past_days", "Working days", 22)),
          strong(textOutput(ns("K_text"))))
      ),
      h4("Net demand"),
      tableOutput(ns("net"))
    ),

    heuristic = sidebarLayout(
      sidebarPanel(
        radioButtons(ns("plan"), "Plan",
                     c("Zero-inventory (chase) plan" = "chase",
                       "Constant-workforce (level) plan" = "level", "Mixed plan" = "mixed")),
        conditionalPanel("input.plan == 'mixed'", ns = ns,
          checkboxGroupInput(ns("change"), "The workforce changes at the start of", NULL),
          p(em("The workforce can always change at the start of the first period.")))),
      mainPanel(h4("Comparison of the three plans (total cost)"),
                tableOutput(ns("compare")), plan_output("heu"))),

    lp = sidebarLayout(
      sidebarPanel(
        checkboxGroupInput(ns("options"), "Options in the model",
                           c("Overtime" = "overtime", "Idle time" = "idle",
                             "Subcontracting" = "subcontract"),
                           selected = c("overtime", "idle", "subcontract")),
        conditionalPanel("input.options.indexOf('overtime') >= 0", ns = ns,
          num("lp_ot", "Largest overtime, % of regular capacity (empty = no limit)", 25)),
        conditionalPanel("input.options.indexOf('subcontract') >= 0", ns = ns,
          num("lp_sub", "Most subcontracted units per period (empty = no limit)", 500)),
        p(em("After rounding the workers up, the other decisions are optimized again."))),
      mainPanel(plan_output("lp"))),

    transport = sidebarLayout(
      sidebarPanel(
        radioButtons(ns("solution"), "Solution to show",
                     c("Optimal (cheapest cell first)" = "optimal",
                       "Starting solution (north-west corner)" = "northwest")),
        radioButtons(ns("capmode"), "Capacities",
                     c("From a constant workforce" = "workers", "Enter for each period" = "table")),
        conditionalPanel("input.capmode == 'workers'", ns = ns,
          num("tr_W", "Number of workers (empty = starting workforce)", NA),
          num("tr_ot", "Overtime capacity, % of regular capacity", 25),
          num("tr_sub", "Subcontracting capacity per period", 500)),
        conditionalPanel("input.capmode == 'table'", ns = ns, uiOutput(ns("cap_grid")))),
      mainPanel(
        plan_output("tr"),
        h4(textOutput(ns("tr_cells_title"))),
        p("Each cell shows the units and, in brackets, the unit cost. A dash means not allowed."),
        div(style = "overflow-x: auto;", tableOutput(ns("tr_cells"))))),

    disaggregation = sidebarLayout(
      sidebarPanel(
        selectInput(ns("dis_source"), "Aggregate production from",
                    c("Heuristic plan" = "heu", "Linear programming" = "lp",
                      "Transportation method" = "tr", "Enter one quantity" = "manual")),
        conditionalPanel("input.dis_source == 'manual'", ns = ns,
          num("dis_X", "Aggregate production quantity", 1000)),
        p(em("Whole-worker plans are used. Subcontracted units are not included.")),
        fileInput(ns("fam_file"), paste("Upload an Excel or csv file (family, setup cost,",
                  "annual demand, lower limit, upper limit)"), accept = c(".xlsx", ".xls", ".csv")),
        num("fam_n", "Number of product families", 3, step = 1)),
      mainPanel(
        h4("Product families"),
        div(style = "overflow-x: auto;", uiOutput(ns("fam_grid"))),
        p("Limits are for one period. Leave the upper limit empty if there is none."),
        h4("Production of each family"),
        div(style = "overflow-x: auto;", tableOutput(ns("dis_table"))),
        plotOutput(ns("dis_plot"), height = "320px"),
        plotOutput(ns("dis_cum"), height = "320px"),
        h4("Average annual setup cost"),
        p("Sum of setup cost x annual demand / quantity over the families."),
        tableOutput(ns("dis_cost"))))
  )
}


# ---------------------------------------------------------------------
# 6) CALCULATIONS (SERVER)
# ---------------------------------------------------------------------
aggregate_planning_server <- function(id) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns
    fmt <- function(x, digits = 2) format(round(x, digits), big.mark = ",", nsmall = digits,
                                          trim = TRUE, scientific = FALSE)
    check <- function(x, name, positive = FALSE) {
      validate(need(isTRUE(is.finite(x)) && (if (positive) x > 0 else x >= 0),
                    paste0(name, " must be a number ", if (positive) "above zero." else "of zero or more.")))
      x
    }
    # Reads a table of input boxes
    read_grid <- function(prefix, cols, n) {
      x <- lapply(cols, function(k) lapply(1:n, function(i) input[[paste(prefix, k, i, sep = "_")]]))
      req(!any(sapply(unlist(x, recursive = FALSE), is.null)))
      names(x) <- cols
      as.data.frame(lapply(x, function(v) unlist(lapply(v, function(z) if (length(z) == 0) NA else z))),
                    stringsAsFactors = FALSE)
    }

    # --- Period data ----------------------------------------------------
    data <- reactiveValues(x = ap_example, name = "example data", version = 1)

    load_file <- function(file, use) {
      x <- tryCatch(fc_read_file(file$datapath, file$name), error = function(e) e)
      msg <- if (inherits(x, "error")) paste("The file could not be read:", conditionMessage(x)) else use(x)
      if (is.character(msg)) showNotification(msg, type = "error", duration = 10)
    }

    observeEvent(input$file, load_file(input$file, function(x) {
      if (ncol(x) < 3) return("The file needs three columns: period, demand and working days.")
      # Columns are found by their names, otherwise by their order
      find <- function(pattern, k) {
        j <- grep(pattern, names(x), ignore.case = TRUE)
        if (length(j)) j[1] else k
      }
      jd <- find("demand|forecast", 2)
      jn <- find("day", 3)
      if (jd == jn || !is.numeric(x[[jd]]) || !is.numeric(x[[jn]]))
        return("The demand and working days columns must be numeric.")
      jp <- find("period|month|week|quarter|name", 1)
      if (jp %in% c(jd, jn)) jp <- setdiff(seq_along(x), c(jd, jn))[1]
      y <- data.frame(name = as.character(x[[jp]]), D = x[[jd]], n = x[[jn]])
      y <- y[!(is.na(y$D) & is.na(y$n)), ]
      if (nrow(y) < 2) return("At least two periods are needed.")
      if (nrow(y) > 36) return("At most 36 periods can be planned.")
      data$x <- y
      data$name <- input$file$name
      data$version <- data$version + 1
      NULL
    }))
    observeEvent(input$example, {
      data$x <- ap_example
      data$name <- "example data"
      data$version <- data$version + 1
    })
    output$source <- renderText(paste0("Current data: ", data$name, " (", nrow(data$x), " periods)"))
    output$period_grid <- renderUI(ap_grid(ns, data$x, paste0("p", data$version),
                                           c("Period", "Demand forecast", "Working days")))
    outputOptions(output, "period_grid", suspendWhenHidden = FALSE)

    # --- All settings in one list ----------------------------------------
    productivity <- reactive({
      if (input$Kmode == "direct") check(input$K, "K", TRUE)
      else check(input$past_units, "Units produced", TRUE) /
        (check(input$past_workers, "Number of workers", TRUE) *
           check(input$past_days, "Working days", TRUE))
    })
    output$K_text <- renderText(paste("K =", round(productivity(), 5), "units per worker per day"))

    settings <- reactive({
      g <- read_grid(paste0("p", data$version), c("name", "D", "n"), nrow(data$x))
      validate(need(all(is.finite(g$D)) && all(g$D >= 0), "Every demand must be a number of zero or more."),
               need(all(is.finite(g$n)) && all(g$n > 0), "Working days must be above zero in every period."))
      blank <- is.na(g$name) | trimws(g$name) == ""
      g$name[blank] <- paste("Period", which(blank))
      K <- productivity()
      s <- list(name = g$name, D = g$D, n = g$n, K = K,
                W0 = check(input$W0, "The starting workforce"),
                I0 = check(input$I0, "The starting inventory"),
                IT = check(input$IT, "The ending inventory"),
                cH = check(input$cH, "The hiring cost"), cF = check(input$cF, "The firing cost"),
                cI = check(input$cI, "The holding cost"), cR = check(input$cR, "The regular time cost"),
                cO = check(input$cO, "The overtime cost"), cS = check(input$cS, "The subcontracting cost"),
                cU = check(input$cU, "The idle time cost"))
      if (input$wage == "worker") {
        # Workers are paid for idle time too, so both get the unit wage
        s$cR <- s$cR / K
        s$cU <- s$cU + s$cR
      }
      s
    })

    output$net <- renderTable({
      s <- settings()
      net <- ap_cum_net(s)
      x <- data.frame(s$name, s$D, s$n, diff(c(0, net)), net, s$K * s$n)
      names(x) <- c("Period", "Demand", "Working days", "Net demand", "Cumulative net demand",
                    "Units per worker")
      x
    })

    # --- Outputs that are the same on every plan page ---------------------
    # get() returns: title, s, plans (named list: original, whole workers)
    show_plan <- function(prefix, get, W_shown = function() TRUE) {
      out <- function(name) paste(prefix, name, sep = "_")
      table_of <- function(p, s) {
        x <- data.frame(Period = s$name, Demand = s$D)
        if (W_shown()) x <- cbind(x, Workers = p$W, Hired = p$H, Fired = p$F)
        x <- cbind(x, "Regular time" = p$R)
        if (any(p$O > 1e-6)) x$Overtime <- p$O
        if (any(p$S > 1e-6)) x$Subcontract <- p$S
        if (any(p$U > 1e-6)) x$Idle <- p$U
        x[["Ending inventory"]] <- p$I
        total <- lapply(x, function(v) if (is.numeric(v)) sum(v) else "Total")
        total$Workers <- if (W_shown()) NA
        rbind(x, as.data.frame(total[names(x)], check.names = FALSE))
      }
      output[[out("title")]] <- renderText({
        r <- get()
        tot <- sapply(r$plans, function(p) sum(ap_cost(p, r$s)))
        paste0(r$title, " - total cost: ", fmt(tot[1]),
               if (length(tot) > 1) paste0(" (whole workers: ", fmt(tot[2]), ")"))
      })
      output[[out("cost")]] <- renderTable({
        r <- get()
        m <- sapply(c(r$plans, r$also), ap_cost, s = r$s)
        m <- rbind(m, "Total" = colSums(m))
        data.frame(Cost = rownames(m), apply(m, 2, fmt), check.names = FALSE)
      }, align = function() paste0("l", strrep("r", length(c(get()$plans, get()$also)))))
      for (k in 1:2) local({
        k <- k
        output[[out(paste0("h", k))]] <- renderText({
          r <- get()
          if (length(r$plans) >= k) names(r$plans)[k] else "The number of workers is already whole."
        })
        output[[out(paste0("plan", k))]] <- renderTable({
          r <- get()
          req(length(r$plans) >= k)
          table_of(r$plans[[k]], r$s)
        }, na = "")
      })
      output[[out("plot")]] <- renderPlot({
        r <- get()
        cumulative_plot(r$s, r$plans, r$title)
      })
    }

    cumulative_plot <- function(s, plans, title) {
      T <- length(s$D)
      net <- c(0, ap_cum_net(s))
      made <- lapply(plans, function(p) c(0, cumsum(p$R + p$O + p$S)))
      color <- c("#2F6FB0", "#B4501E")
      plot(0:T, net, type = "o", pch = 19, col = "grey30", xaxt = "n", xlab = "",
           ylim = extendrange(c(net, unlist(made)), f = c(0.04, 0.2)),
           ylab = "Cumulative units", main = title)
      axis(1, 0:T, c("Start", s$name))
      for (k in rev(seq_along(made))) lines(0:T, made[[k]], type = "o", pch = 17, lty = 3 - k, col = color[k])
      legend("topleft", bty = "n", pch = c(19, rep(17, length(made))),
             lty = c(1, 3 - seq_along(made)), col = c("grey30", color[seq_along(made)]),
             legend = c("Cumulative net demand", paste("Cumulative production:", names(made))))
    }

    # Original plan, and the whole-worker plan if it is different
    both <- function(original, rounded) {
      if (all(abs(original$W - ap_round_up(original$W)) < 1e-6)) list("Plan (whole workers)" = original)
      else list("Original plan (fractional workers)" = original, "Whole-worker plan" = rounded)
    }

    # --- Heuristic plans ----------------------------------------------------
    observeEvent(settings()$name, {
      nm <- settings()$name
      T <- length(nm)
      old <- isolate(input$change)
      if (length(old) == 0 || any(as.integer(old) > T)) old <- floor(T / 2) + 1
      updateCheckboxGroupInput(session, "change", selected = old,
                               choices = setNames(as.character(2:T), nm[-1]))
    })

    heuristic <- function(type) {
      s <- settings()
      W <- switch(type, chase = ap_chase(s), level = ap_blocks(s),
                  mixed = {
                    ch <- as.integer(input$change)
                    ap_blocks(s, ch[ch <= length(s$D)])
                  })
      list(s = s, plans = both(ap_plan(s, W), ap_plan(s, ap_round_up(W))),
           title = switch(type, chase = "Zero-inventory (chase) plan",
                          level = "Constant-workforce (level) plan", mixed = "Mixed plan"))
    }
    heu <- reactive(heuristic(input$plan))
    show_plan("heu", heu)
    output$compare <- renderTable({
      r <- lapply(c("chase", "level", "mixed"), heuristic)
      tot <- sapply(r, function(z) {
        v <- sapply(z$plans, function(p) sum(ap_cost(p, z$s)))
        c(v[1], tail(v, 1))
      })
      data.frame(Plan = sapply(r, function(z) z$title), "Original" = fmt(tot[1, ]),
                 "Whole workers" = fmt(tot[2, ]), check.names = FALSE)
    }, align = "lrr")

    # --- Linear programming ---------------------------------------------------
    lp <- reactive({
      s <- settings()
      o <- input$options
      limit <- function(x, name) if (length(x) == 0 || is.na(x)) Inf else check(x, name)
      run <- function(W = NULL) ap_lp(s, "overtime" %in% o, "idle" %in% o, "subcontract" %in% o,
        limit(input$lp_ot, "The overtime limit") / 100, limit(input$lp_sub, "The subcontracting limit"), W)
      p <- run()
      validate(need(p, "There is no feasible plan with these options."))
      q <- run(ap_round_up(p$W))
      validate(need(q, "There is no feasible plan with whole workers."))
      list(s = s, plans = both(p, q), title = "Linear programming plan")
    })
    show_plan("lp", lp)

    # --- Transportation method ---------------------------------------------------
    output$cap_grid <- renderUI({
      s <- settings()
      x <- isolate({
        W <- s$W0
        data.frame(name = s$name, r = round(s$K * s$n * W), o = round(0.25 * s$K * s$n * W), s = 500)
      })
      tags$div(style = "overflow-x: auto;",
        tags$table(tags$tr(lapply(c("Period", "Regular", "Overtime", "Subcontract"), tags$th)),
          lapply(seq_len(nrow(x)), function(i) tags$tr(tags$td(x$name[i]),
            lapply(c("r", "o", "s"), function(k) tags$td(style = "padding-left: 4px;",
              numericInput(ns(paste("cap", k, i, sep = "_")), NULL, x[i, k], min = 0, width = "85px")))))))
    })
    outputOptions(output, "cap_grid", suspendWhenHidden = FALSE)

    tr <- reactive({
      s <- settings()
      T <- length(s$D)
      solve <- function(W) {
        if (input$capmode == "workers") {
          reg <- s$K * s$n * W
          ot <- reg * check(input$tr_ot, "The overtime capacity") / 100
          sub <- rep(check(input$tr_sub, "The subcontracting capacity"), T)
          workers <- rep(W, T)
        } else {
          g <- read_grid("cap", c("r", "o", "s"), T)
          validate(need(all(is.finite(as.matrix(g))) && all(g >= 0),
                        "Every capacity must be a number of zero or more."))
          reg <- g$r
          ot <- g$o
          sub <- g$s
          workers <- rep(s$W0, T)            # no hiring or firing in this case
        }
        tab <- ap_transport_table(s, reg, ot, sub)
        k <- ap_transport_short(tab)
        validate(need(is.na(k), paste0("The capacity up to ", s$name[k],
          " is not enough for the demand. Please increase a capacity.")))
        X <- list(optimal = ap_cheapest(tab), northwest = ap_northwest(tab))
        list(tab = tab, X = X, plans = lapply(X, function(x) ap_transport_plan(s, tab, x, workers)))
      }
      W <- if (length(input$tr_W) == 0 || is.na(input$tr_W)) s$W0 else check(input$tr_W, "The number of workers")
      a <- solve(W)
      pick <- input$solution
      other <- setdiff(c("optimal", "northwest"), pick)
      label <- c(optimal = "Optimal", northwest = "North-west corner")
      last <- a
      plans <- setNames(list(a$plans[[pick]]), paste(label[pick], "solution"))
      if (input$capmode == "workers" && abs(W - ap_round_up(W)) > 1e-6) {
        last <- solve(ap_round_up(W))
        plans[[paste(label[pick], "solution, whole workers")]] <- last$plans[[pick]]
      }
      list(s = s, plans = plans, title = paste("Transportation method,", label[pick], "solution"),
           also = setNames(list(last$plans[[other]]), paste(label[other], "solution")),
           tab = last$tab, X = last$X[[pick]], optimal = last$plans$optimal)
    })
    show_plan("tr", tr, function() input$capmode == "workers")
    output$tr_cells_title <- renderText({
      tr()
      if (input$solution == "optimal") "Optimal transportation table"
      else "Starting transportation table (north-west corner)"
    })
    output$tr_cells <- renderTable({
      r <- tr()
      C <- r$tab$C
      X <- r$X
      cell <- ifelse(is.na(C), "-", paste0(ifelse(X > 1e-6, paste0(fmt(X, 1), " "), ""), "[", fmt(C, 1), "]"))
      cell <- as.data.frame(matrix(cell, nrow(C)))
      names(cell) <- r$tab$col
      x <- cbind(Source = r$tab$row, cell, Capacity = fmt(r$tab$supply, 1))
      total <- c("Demand", fmt(c(r$tab$demand, sum(r$tab$supply) - sum(r$tab$demand)), 1),
                 fmt(sum(r$tab$supply), 1))
      rbind(x, setNames(as.data.frame(as.list(total)), names(x)))
    }, align = "r")

    # --- Disaggregation -------------------------------------------------------------
    fam <- reactiveValues(x = ap_example_families, version = 1)
    observeEvent(input$fam_file, load_file(input$fam_file, function(x) {
      if (ncol(x) < 3) return("The file needs the columns: family, setup cost, annual demand.")
      if (!all(sapply(x[2:3], is.numeric))) return("Setup cost and annual demand must be numeric.")
      if (nrow(x) > 20) return("At most 20 families can be used.")
      y <- data.frame(name = as.character(x[[1]]), A = x[[2]], L = x[[3]],
                      a = if (ncol(x) >= 4) suppressWarnings(as.numeric(x[[4]])) else 0,
                      b = if (ncol(x) >= 5) suppressWarnings(as.numeric(x[[5]])) else NA_real_)
      y$a[is.na(y$a)] <- 0
      fam$x <- y
      fam$version <- fam$version + 1
      updateNumericInput(session, "fam_n", value = nrow(y))
      NULL
    }))
    observeEvent(input$fam_n, {
      n <- input$fam_n
      req(n >= 1, n <= 20, n == round(n), n != nrow(fam$x))
      now <- tryCatch(families(), error = function(e) fam$x)     # keep the edits
      now$b[is.infinite(now$b)] <- NA
      more <- max(0, n - nrow(now))
      if (more > 0) now <- rbind(now, data.frame(
        name = paste("Family", nrow(now) + 1:more), A = 100, L = 1000, a = 0, b = NA))
      fam$x <- now[1:n, ]
      fam$version <- fam$version + 1
    })
    output$fam_grid <- renderUI(ap_grid(ns, fam$x, paste0("f", fam$version),
      c("Family", "Setup cost", "Annual demand", "Lower limit", "Upper limit")))

    families <- reactive({
      g <- read_grid(paste0("f", fam$version), c("name", "A", "L", "a", "b"), nrow(fam$x))
      g$b <- as.numeric(g$b)
      g$a[is.na(g$a)] <- 0
      g$b[is.na(g$b)] <- Inf
      validate(need(all(is.finite(g$A)) && all(g$A > 0) && all(is.finite(g$L)) && all(g$L > 0),
                    "Setup costs and annual demands must be above zero."),
               need(all(g$a >= 0) && all(g$a <= g$b), "Every lower limit must be between zero and the upper limit."))
      g
    })

    dis_plan <- reactive({
      switch(input$dis_source, heu = heu(), lp = lp(), tr = {
        r <- tr()
        r$plans <- list("Optimal solution" = r$optimal)
        r$title <- "Transportation method, optimal solution"
        r
      })
    })

    dis <- reactive({
      g <- families()
      if (input$dis_source == "manual") {
        X <- check(input$dis_X, "The aggregate production quantity", TRUE)
        name <- "Aggregate plan"
      } else {
        r <- dis_plan()
        p <- tail(r$plans, 1)[[1]]
        X <- p$R + p$O
        name <- r$s$name
      }
      bad <- which(X > 1e-6 & (X < sum(g$a) - 1e-6 | X > sum(g$b) + 1e-6))[1]
      validate(need(is.na(bad), paste0("The production of ", name[bad], " (", fmt(X[bad]),
        ") does not fit between the sum of the lower limits and the sum of the upper limits.")))
      Y <- t(sapply(X, function(x) if (x > 1e-6) ap_square_root(x, g$A, g$L, g$a, g$b) else 0 * g$A))
      Y <- matrix(Y, nrow = length(X))
      list(g = g, X = X, Y = Y, name = name)
    })

    output$dis_table <- renderTable({
      r <- dis()
      x <- data.frame(r$name, r$X, r$Y)
      names(x) <- c("Period", "Aggregate production", r$g$name)
      if (nrow(x) > 1) {
        total <- c(list("Total"), as.list(colSums(x[-1])))
        x <- rbind(x, setNames(as.data.frame(total), names(x)))
      }
      share <- sqrt(r$g$A * r$g$L)
      top <- c(list("Share by the square-root rule (%)"), 100, as.list(100 * share / sum(share)))
      rbind(x, setNames(as.data.frame(top), names(x)))
    })
    output$dis_plot <- renderPlot({
      r <- dis()
      colors <- rep(c("#2F6FB0", "#E09F3E", "#5B9279", "#B4501E", "#7A6BA8", "#9AA5B1"),
                    length.out = ncol(r$Y))
      barplot(t(r$Y), names.arg = r$name, col = colors, border = "white", ylab = "Units",
              ylim = c(0, max(r$X) * 1.25), main = "Production by product family")
      legend("topleft", bty = "n", horiz = ncol(r$Y) <= 6, fill = colors, legend = r$g$name)
    })
    output$dis_cum <- renderPlot({
      validate(need(input$dis_source != "manual",
                    "The cumulative plot is shown when a plan with several periods is used."))
      r <- dis_plan()
      cumulative_plot(r$s, tail(r$plans, 1), paste("Aggregate plan:", r$title))
    })
    output$dis_cost <- renderTable({
      r <- dis()
      ok <- r$X > 1e-6
      AL <- r$g$A * r$g$L
      setup <- function(Y) rowSums(matrix(AL, nrow(Y), ncol(Y), byrow = TRUE) / Y)
      equal <- matrix(r$X[ok] / ncol(r$Y), sum(ok), ncol(r$Y))
      prop <- outer(r$X[ok], r$g$L / sum(r$g$L))
      data.frame(Period = r$name[ok],
                 "Square-root rule" = fmt(setup(r$Y[ok, , drop = FALSE])),
                 "Equal split" = fmt(setup(equal)),
                 "Split by annual demand" = fmt(setup(prop)), check.names = FALSE)
    }, align = "r")
  })
}
