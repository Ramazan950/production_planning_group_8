# =====================================================================
# Topic: Inventory Planning (Nahmias, Chapters 4 and 5)
#
#   ABC analysis, EOQ and reorder point, production lot size (EPQ),
#   all-units quantity discount, single period (newsvendor) model
#
# Notation: lambda demand rate, K ordering (setup) cost, c unit cost,
#   h holding cost per unit per year, I interest rate (h = I c),
#   tau lead time, P production rate, Q order quantity, R reorder point
#
# All rates are converted to years before any calculation.
# Only base R and shiny are used (tables come from input_grid.R, files are
# read with fc_read_file from forecasting.R).
# =====================================================================


# ---------------------------------------------------------------------
# 1) CALCULATIONS
# ---------------------------------------------------------------------

# Number of periods in one year; a day is a working day
iv_per_year <- function(unit, workdays) {
  switch(unit, day = workdays, week = 52, month = 12, year = 1)
}

# Rounds up to whole units (very small differences are not counted)
iv_up <- function(x) ceiling(x - 1e-9 * pmax(1, abs(x)))

# --- ABC analysis -----------------------------------------------------
# Items are sorted by annual volume. An item is A if the cumulative % is
# not above limit A, B if it is not above limit B, otherwise C.
# The largest item is always A.
iv_abc <- function(code, demand, cost, limit_a = 80, limit_b = 95) {
  v <- demand * cost
  o <- order(-v)
  cum <- 100 * cumsum(v[o]) / sum(v)
  class <- ifelse(cum <= limit_a + 1e-9, "A", ifelse(cum <= limit_b + 1e-9, "B", "C"))
  class[1] <- "A"
  data.frame(code = code[o], demand = demand[o], cost = cost[o], volume = v[o],
             share = 100 * v[o] / sum(v), cum = cum, class = class, stringsAsFactors = FALSE)
}

# --- EOQ --------------------------------------------------------------
iv_eoq <- function(lambda, K, h) sqrt(2 * K * lambda / h)

# Annual costs of a policy. "ss" is the safety stock. For a production lot
# h is replaced by h (1 - lambda / P).
iv_cost <- function(Q, lambda, K, h, ss = 0, h_ss = h) {
  c(order = K * lambda / Q, hold = h * Q / 2 + h_ss * ss)
}

# Reorder point R = lambda tau + safety stock. If the lead time is longer
# than the cycle, some orders are already on the way when a new one is
# placed, so the stock on hand at that moment is lower than R.
iv_reorder <- function(Q, lambda, tau, ss = 0) {
  need <- lambda * tau
  on_way <- floor(need / Q + 1e-9)
  R <- need + ss
  c(R = R, on_way = on_way, on_hand = R - on_way * Q)
}

# --- All-units quantity discount ----------------------------------------
# from[j] is the smallest quantity with price[j]. For every price the
# candidate is the EOQ if it falls in the range, otherwise the nearest end.
iv_discount <- function(from, price, lambda, K, h) {
  first <- iv_up(from)
  last <- c(first[-1] - 1, Inf)
  Q <- iv_eoq(lambda, K, h)
  below <- Q < from
  above <- Q >= c(from[-1], Inf)
  candidate <- pmax(1, pmin(pmax(iv_up(Q), first), last))
  cost <- lambda * price + K * lambda / candidate + h * candidate / 2
  data.frame(from = from, to = last, price = price, h = h, EOQ = Q,
             realizable = ifelse(below, "no, below the range", ifelse(above, "no, above the range", "yes")),
             candidate = candidate, purchase = lambda * price, order = K * lambda / candidate,
             hold = h * candidate / 2, total = cost, stringsAsFactors = FALSE)
}

# --- Newsvendor ----------------------------------------------------------
# Expected units left over and expected shortage for the stock level S
iv_leftover <- function(S, demand) {
  if (demand$type == "normal") {
    z <- (S - demand$mean) / demand$sd
    short <- demand$sd * (dnorm(z) - z * (1 - pnorm(z)))
    c(over = S - demand$mean + short, short = short)
  } else {
    c(over = sum(demand$p * pmax(S - demand$x, 0)), short = sum(demand$p * pmax(demand$x - S, 0)))
  }
}

# Normal demand: Q = mean + z sd.   Discrete demand: the smallest value
# whose cumulative probability is not below the critical ratio.
iv_newsvendor <- function(co, cu, demand) {
  ratio <- cu / (cu + co)
  Q <- if (demand$type == "normal") demand$mean + qnorm(ratio) * demand$sd
       else demand$x[which(cumsum(demand$p) >= ratio - 1e-9)[1]]
  list(ratio = ratio, Q = max(0, Q))
}

# --- Text helpers ----------------------------------------------------------
iv_fmt <- function(x, d = 2) {
  vapply(x, function(v) {
    if (is.na(v)) "" else format(round(v, d), big.mark = ",", scientific = FALSE, trim = TRUE)
  }, "")
}

# A length of time (in years) in the most readable unit
iv_time <- function(years, workdays) {
  weeks <- years * 52
  x <- if (weeks < 1) c(years * workdays, "working day")
       else if (weeks < 13) c(weeks, "week")
       else if (years < 2) c(years * 12, "month")
       else c(years, "year")
  n <- iv_fmt(as.numeric(x[1]), 1)
  paste0(n, " ", x[2], if (n != "1") "s")
}


# ---------------------------------------------------------------------
# 2) EXAMPLE DATA
# ---------------------------------------------------------------------
iv_example <- data.frame(
  "Item code" = paste0("IT-", 101:112),
  "Annual demand" = c(2600, 480, 12000, 150, 3600, 900, 7500, 60, 1800, 24000, 320, 5200),
  "Unit cost" = c(26, 310, 1.5, 85, 4.2, 145, 0.8, 520, 6.5, 0.35, 12, 2.1),
  "Ordering cost" = c(40, 60, 25, 40, 25, 60, 20, 75, 25, 20, 30, 25),
  "Lead time (weeks)" = c(1.5, 4, 1, 3, 2, 6, 1, 8, 2, 1, 2, 1),
  check.names = FALSE)
iv_breaks <- matrix(c(1, 0.30,  500, 0.29,  1000, 0.28), 3, byrow = TRUE,
                    dimnames = list(paste("Price", 1:3), c("From quantity", "Unit price")))
iv_demand <- matrix(c(10, 0.10,  15, 0.20,  20, 0.30,  25, 0.25,  30, 0.15), 5, byrow = TRUE,
                    dimnames = list(paste("Value", 1:5), c("Demand", "Probability")))

# Finds the columns of an item list by their names
iv_read_items <- function(x) {
  nm <- tolower(names(x))
  used <- integer(0)
  find <- function(pattern) {
    j <- setdiff(grep(pattern, nm), used)
    if (length(j) == 0) return(NA)
    used <<- c(used, j[1])
    j[1]
  }
  unit_of <- function(j, default) {
    if (is.na(j)) return(default)
    for (u in c("day", "week", "month", "year")) if (grepl(u, nm[j])) return(u)
    default
  }
  k <- c(K = find("order|setup|fixed"), h = find("hold"), I = find("interest"), tau = find("lead"),
         P = find("production|capacity"), price = find("sell|sale"), salvage = find("salvage"),
         mean = find("mean"), sd = find("deviation|^sd|std"), demand = find("demand|usage"),
         cost = find("cost|price|value"), code = find("item|code|name|product|sku"))
  # Without known names, the first three columns are used
  for (i in 1:3) {
    key <- c("code", "demand", "cost")[i]
    if (is.na(k[key]) && ncol(x) >= i && !(i %in% used)) {
      k[key] <- i
      used <- c(used, i)
    }
  }
  if (anyNA(k[c("code", "demand", "cost")]))
    return("The file needs the columns: item code, annual demand, unit cost.")
  out <- data.frame(code = as.character(x[[k["code"]]]), stringsAsFactors = FALSE)
  for (key in setdiff(names(k), "code")) {
    out[[key]] <- if (is.na(k[key])) NA_real_ else suppressWarnings(as.numeric(x[[k[key]]]))
  }
  out <- out[!(is.na(out$code) & is.na(out$demand) & is.na(out$cost)), , drop = FALSE]
  if (nrow(out) == 0) return("The file has no items.")
  empty <- is.na(out$code) | trimws(out$code) == ""
  out$code[empty] <- paste("Row", which(empty))
  out$I <- ifelse(!is.na(out$I) & out$I > 1, out$I / 100, out$I)
  attr(out, "units") <- c(demand = unit_of(k["demand"], "year"), tau = unit_of(k["tau"], NA),
                          P = unit_of(k["P"], "year"))
  out
}


# ---------------------------------------------------------------------
# 3) SCREEN (UI)
# All pages use the same id, so they share the uploaded item list.
# ---------------------------------------------------------------------
iv_units <- c("per day" = "day", "per week" = "week", "per month" = "month", "per year" = "year")
iv_times <- c("days" = "day", "weeks" = "week", "months" = "month", "years" = "year")

inventory_planning_ui <- function(id, page) {
  ns <- NS(id)
  num <- function(name, label, value, ...) numericInput(ns(name), label, value, min = 0, ...)
  two <- function(a, b) fluidRow(column(7, a), column(5, b))

  # Inputs that several single-item pages need
  item <- function(p) selectInput(ns(paste0(p, "_item")), "Item data", c("Enter manually" = ""))
  demand <- function(p, value, unit) two(
    num(paste0(p, "_lambda"), "Demand rate", value),
    selectInput(ns(paste0(p, "_lambda_u")), "Unit", iv_units, unit))
  lead <- function(p, value, unit) two(
    num(paste0(p, "_tau"), "Lead time", value),
    selectInput(ns(paste0(p, "_tau_u")), "Unit", iv_times, unit))
  workdays <- function(p) num(paste0(p, "_days"), "Working days per year", 260, step = 1)
  holding <- function(p, I, h, cost) tagList(
    if (!is.null(cost)) num(paste0(p, "_c"), "Unit cost c", cost),
    radioButtons(ns(paste0(p, "_hmode")), "Holding cost",
                 c("I x c (interest rate x unit cost)" = "I", "Enter h directly" = "h")),
    conditionalPanel(paste0("input.", p, "_hmode == 'I'"), ns = ns,
                     num(paste0(p, "_I"), "Interest rate I per year (0.20 = 20%)", I, step = 0.01)),
    conditionalPanel(paste0("input.", p, "_hmode == 'h'"), ns = ns,
                     num(paste0(p, "_h"), "h per unit per year", h, step = 0.1)))

  downloads <- function(name) p(
    downloadButton(ns(paste0(name, "_csv")), "Download csv"),
    downloadButton(ns(paste0(name, "_csv2")), "Download csv (semicolon, decimal comma)"))

  # The summary is the only place where input problems are shown
  results <- function(p, ..., plot_height = "360px") mainPanel(class = "inv-page",
    div(class = "inv-summary", textOutput(ns(paste0(p, "_summary")))),
    plotOutput(ns(paste0(p, "_plot")), height = plot_height),
    h4("Results"),
    div(style = "overflow-x: auto;", tableOutput(ns(paste0(p, "_table")))),
    downloads(p), ...)

  tagList(
    tags$style(paste(
      ".inv-page .shiny-output-error-validation {display: none;}",
      ".inv-page .inv-summary .shiny-output-error-validation {display: block; color: #A61C00;",
      "  background: #FCE8E3; border-left: 4px solid #A61C00; padding: 10px; white-space: pre-line;}",
      ".inv-page td:first-child {white-space: nowrap;}",
      ".inv-summary {font-size: 17px; margin: 8px 0 14px 0;}")),
    switch(page,
      abc = sidebarLayout(
        sidebarPanel(
          fileInput(ns("file"), "Upload the item list (Excel or csv)", accept = c(".xlsx", ".xls", ".csv")),
          actionLink(ns("example"), "Use the example data"),
          p(em(textOutput(ns("source"), inline = TRUE))),
          p("Needed columns: item code, annual demand, unit cost."),
          p("Optional columns: ordering cost, lead time, production rate, holding cost, interest rate.",
            "The other pages can then take their inputs from this list."),
          num("limit_a", "Class A: cumulative % up to", 80),
          num("limit_b", "Class B: cumulative % up to", 95)),
        mainPanel(class = "inv-page",
          div(class = "inv-summary", textOutput(ns("abc_summary"))),
          plotOutput(ns("abc_plot"), height = "380px"),
          h4("Classes"), tableOutput(ns("abc_classes")),
          h4("Items"), downloads("abc"), tableOutput(ns("abc_table")))),

      eoq = sidebarLayout(
        sidebarPanel(item("eoq"), demand("eoq", 50, "week"), num("eoq_K", "Ordering cost K per order", 40),
                     holding("eoq", 0.20, 5.2, 26), lead("eoq", 1.5, "week"),
                     num("eoq_ss", "Safety stock (optional)", 0), workdays("eoq")),
        results("eoq",
          h4("Policy table for all items in the list"),
          p("Ordering cost, lead time and holding cost come from the list if it has them, otherwise from the inputs on the left."),
          textOutput(ns("policy_note")),
          downloads("policy"),
          div(style = "overflow-x: auto;", tableOutput(ns("policy_table"))))),

      epq = sidebarLayout(
        sidebarPanel(item("epq"), demand("epq", 2500, "year"),
                     two(num("epq_P", "Production rate P", 10000),
                         selectInput(ns("epq_P_u"), "Unit", iv_units, "year")),
                     num("epq_K", "Setup cost K per lot", 50), holding("epq", 0.30, 0.6, 2),
                     workdays("epq")),
        results("epq")),

      discount = sidebarLayout(
        sidebarPanel(item("dis"), demand("dis", 600, "year"), num("dis_K", "Ordering cost K per order", 8),
                     holding("dis", 0.20, 0.06, NULL), lead("dis", 1, "month"), workdays("dis"),
                     h4("Price breaks"),
                     p("Each price is valid from its quantity up to the next one, for all units."),
                     input_grid_ui(ns("breaks"), "Upload price breaks (Excel or csv)")),
        results("dis", h4("Policy"), tableOutput(ns("dis_policy")), plot_height = "400px")),

      newsvendor = sidebarLayout(
        sidebarPanel(item("nv"), num("nv_c", "Unit cost", 0.25, step = 0.05),
                     num("nv_p", "Selling price", 0.75, step = 0.05),
                     numericInput(ns("nv_s"), "Salvage value (negative = disposal cost)", 0.10, step = 0.05),
                     num("nv_g", "Penalty cost for a lost customer (optional)", 0, step = 0.05),
                     num("nv_u", "Starting inventory u", 0),
                     radioButtons(ns("nv_type"), "Demand", c("Normal distribution" = "normal", "Discrete table" = "discrete")),
                     conditionalPanel("input.nv_type == 'normal'", ns = ns,
                                      num("nv_mean", "Mean", 11.73), num("nv_sd", "Standard deviation", 4.74)),
                     conditionalPanel("input.nv_type == 'discrete'", ns = ns,
                                      input_grid_ui(ns("nv_demand"), "Upload demand and probability (Excel or csv)"))),
        results("nv")))
  )
}


# ---------------------------------------------------------------------
# 4) SERVER
# ---------------------------------------------------------------------
inventory_planning_server <- function(id) {
  moduleServer(id, function(input, output, session) {
    fmt <- iv_fmt
    money <- function(x) iv_fmt(x, 2)

    # --- Input checks -------------------------------------------------------
    # Collects all problems and shows them together
    check_all <- function(...) {
      bad <- unlist(list(...))
      validate(need(length(bad) == 0, paste(bad, collapse = "\n")))
    }
    bad_number <- function(x, name, positive = TRUE) {
      if (length(x) == 0 || is.na(x)) paste(name, "is missing.")
      else if (x < 0) paste(name, "cannot be negative.")
      else if (positive && x == 0) paste(name, "must be above zero.")
    }

    # Reads the common inputs of a page and converts them to years
    common <- function(p, cost = TRUE, tau = TRUE, hold = TRUE) {
      g <- function(name) input[[paste0(p, "_", name)]]
      by_I <- identical(g("hmode"), "I")
      check_all(bad_number(g("lambda"), "The demand rate"), bad_number(g("K"), "The ordering or setup cost"),
                bad_number(g("days"), "The number of working days per year"),
                if (isTRUE(g("days") > 366)) "There cannot be more than 366 working days in a year.",
                if (cost && by_I) bad_number(g("c"), "The unit cost"),
                if (cost && !by_I && isTRUE(g("c") < 0)) "The unit cost cannot be negative.",
                if (by_I) bad_number(g("I"), "The interest rate") else bad_number(g("h"), "The holding cost"),
                if (tau) bad_number(g("tau"), "The lead time", FALSE))
      days <- g("days")
      list(lambda = g("lambda") * iv_per_year(g("lambda_u"), days), K = g("K"), days = days, by_I = by_I,
           I = g("I"), h = if (!by_I) g("h") else if (cost) g("I") * g("c"),
           c = if (cost && length(g("c")) == 1) g("c") else NA,
           tau = if (tau) g("tau") / iv_per_year(g("tau_u"), days) else 0)
    }

    # --- Downloads -------------------------------------------------------------
    add_download <- function(name, get, file) {
      make <- function(writer) downloadHandler(
        filename = function() paste0(file, ".csv"),
        content = function(path) {
          x <- tryCatch(get(), error = function(e) data.frame(Message = "Please correct the inputs first."))
          writer(x, path, row.names = FALSE, na = "")
        })
      output[[paste0(name, "_csv")]] <- make(write.csv)
      output[[paste0(name, "_csv2")]] <- make(write.csv2)
    }

    # --- Item list ----------------------------------------------------------------
    items <- reactiveValues(x = iv_read_items(iv_example), name = "example data")
    observeEvent(input$file, {
      x <- tryCatch(iv_read_items(fc_read_file(input$file$datapath, input$file$name)),
                    error = function(e) "The file could not be read.")
      if (is.character(x)) showNotification(x, type = "error", duration = 10)
      else {
        items$x <- x
        items$name <- input$file$name
      }
    })
    observeEvent(input$example, {
      items$x <- iv_read_items(iv_example)
      items$name <- "example data"
    })
    output$source <- renderText(paste0("Current data: ", items$name, " (", nrow(items$x), " items)"))

    observeEvent(items$x, {
      choices <- c("Enter manually" = "", setNames(seq_len(nrow(items$x)), items$x$code))
      for (p in c("eoq", "epq", "dis", "nv")) updateSelectInput(session, paste0(p, "_item"), choices = choices, selected = "")
    })
    # Choosing an item fills in the inputs that the list knows
    lapply(c("eoq", "epq", "dis", "nv"), function(p) observeEvent(input[[paste0(p, "_item")]], {
      k <- as.integer(input[[paste0(p, "_item")]])
      req(!is.na(k), k <= nrow(items$x))
      it <- items$x[k, ]
      units <- attr(items$x, "units")
      put <- function(name, value) if (!is.na(value)) updateNumericInput(session, paste0(p, "_", name), value = value)
      unit <- function(name, value) if (!is.na(value)) updateSelectInput(session, paste0(p, "_", name), selected = value)
      put("c", it$cost)
      if (p == "nv") {
        put("p", it$price)
        put("s", it$salvage)
        put("mean", it$mean)
        put("sd", it$sd)
      } else {
        put("lambda", it$demand)
        unit("lambda_u", units[["demand"]])
        put("K", it$K)
        put("tau", it$tau)
        if (!is.na(it$tau)) unit("tau_u", units[["tau"]])
        put("P", it$P)
        if (!is.na(it$P)) unit("P_u", units[["P"]])
        put("I", it$I)
        put("h", it$h)
        if (!is.na(it$h) || !is.na(it$I))
          updateRadioButtons(session, paste0(p, "_hmode"), selected = if (!is.na(it$h)) "h" else "I")
      }
    }, ignoreInit = TRUE))

    # --- ABC analysis -----------------------------------------------------------------
    list_problems <- function(x) {
      rows <- function(bad, text) if (any(bad)) {
        k <- x$code[bad]
        paste0(text, ": ", paste(head(k, 8), collapse = ", "), if (length(k) > 8) paste(" and", length(k) - 8, "more"), ".")
      }
      c(rows(is.na(x$demand), "Annual demand is missing for"), rows(is.na(x$cost), "Unit cost is missing for"),
        rows(!is.na(x$demand) & x$demand < 0, "Annual demand is negative for"),
        rows(!is.na(x$cost) & x$cost < 0, "Unit cost is negative for"),
        rows(duplicated(x$code), "The item code is used more than once"))
    }
    annual <- reactive(items$x$demand * iv_per_year(attr(items$x, "units")[["demand"]], 260))
    abc <- reactive({
      x <- items$x
      a <- input$limit_a
      b <- input$limit_b
      check_all(list_problems(x), bad_number(a, "The class A limit"), bad_number(b, "The class B limit"),
                if (isTRUE(a >= b)) "The class A limit must be smaller than the class B limit.",
                if (isTRUE(b > 100)) "The class limits cannot be above 100%.")
      check_all(if (sum(x$demand * x$cost) <= 0) "The total annual volume is zero.")
      iv_abc(x$code, annual(), x$cost, a, b)
    })
    abc_out <- reactive({
      r <- abc()
      data.frame("Rank" = seq_len(nrow(r)), "Item code" = r$code, "Annual demand" = r$demand, "Unit cost" = r$cost,
                 "Annual $ volume" = round(r$volume, 2), "% of volume" = round(r$share, 2),
                 "Cumulative %" = round(r$cum, 2), "Class" = r$class, check.names = FALSE)
    })
    abc_classes <- reactive({
      r <- abc()
      f <- factor(r$class, c("A", "B", "C"))
      n <- as.integer(table(f))
      v <- as.numeric(tapply(r$volume, f, sum))
      v[is.na(v)] <- 0
      data.frame(Class = levels(f), Items = n, "% of items" = 100 * n / nrow(r),
                 "Annual $ volume" = v, "% of volume" = 100 * v / sum(v), check.names = FALSE)
    })
    output$abc_summary <- renderText({
      s <- abc_classes()
      paste0("Control the class A items most closely (", s$Items[1], " in total): they are ", fmt(s[1, 3], 1),
             "% of the items but ", fmt(s[1, 5], 1), "% of the annual $ volume.")
    })
    output$abc_classes <- renderTable({
      s <- abc_classes()
      s[[4]] <- money(s[[4]])
      s
    }, digits = 1, align = "lrrrr")
    output$abc_table <- renderTable({
      x <- abc_out()
      for (j in 3:5) x[[j]] <- fmt(x[[j]])
      x
    }, align = "rlrrrrrc")
    output$abc_plot <- renderPlot({
      r <- abc()
      n <- nrow(r)
      col <- c(A = "#B4501E", B = "#E09F3E", C = "#9DB4CF")
      par(mar = c(if (n <= 40) 6 else 4, 4.5, 3, 4.5))
      b <- barplot(r$share, col = col[r$class], border = if (n <= 60) "white" else NA, ylim = c(0, 105),
                   names.arg = if (n <= 40) r$code else NULL, las = 2, ylab = "% of annual $ volume",
                   main = "Pareto chart")
      lines(b, r$cum, type = if (n <= 60) "o" else "l", pch = 19, col = "grey25", lwd = 2)
      abline(h = c(input$limit_a, input$limit_b), lty = 3, col = "grey50")
      axis(4, seq(0, 100, 20), las = 1)
      mtext("Cumulative %", side = 4, line = 3)
      legend("right", inset = 0.02, bg = "white", box.col = "grey80", fill = c(col, NA), border = NA,
             lty = c(NA, NA, NA, 1), pch = c(NA, NA, NA, 19), col = "grey25",
             legend = c("Class A", "Class B", "Class C", "Cumulative %"))
    })
    add_download("abc", abc_out, "abc_analysis")

    # --- Shared outputs of the single-item pages ----------------------------------------
    # get() returns a list with "table" (text for the screen), "summary" and "plot"
    show_page <- function(p, get, file) {
      output[[paste0(p, "_summary")]] <- renderText(get()$summary)
      output[[paste0(p, "_table")]] <- renderTable(get()$table, na = "",
        align = function() paste0("l", strrep("r", ncol(get()$table) - 1)))
      output[[paste0(p, "_plot")]] <- renderPlot(get()$plot())
      add_download(p, function() if (is.null(get()$raw)) get()$table else get()$raw, file)
    }
    # Numbers as text; "d" gives the decimals of each row
    result_table <- function(rows, exact, rounded, d) {
      f <- function(x) mapply(function(v, k) fmt(v, k), x, d)
      data.frame("Measure" = rows, "Exact" = f(exact), "Rounded policy" = f(rounded),
                 check.names = FALSE, row.names = NULL)
    }
    raw_table <- function(rows, exact, rounded) {
      data.frame("Measure" = rows, "Exact" = exact, "Rounded policy" = rounded, check.names = FALSE, row.names = NULL)
    }

    # Time axis of the inventory plots
    time_axis <- function(span, days) {
      if (span * 52 < 3) c(days, "Working days")
      else if (span < 2) c(52, "Weeks")
      else c(12, "Months")
    }

    # How to say when an order is placed
    when_text <- function(r, T, days) {
      paste0(if (r["on_way"] == 0) paste0("when the stock falls to ", fmt(r["R"], 0), " units")
             else paste0("when the stock on hand falls to ", fmt(r["on_hand"], 0), " units with ", r["on_way"],
                         if (r["on_way"] == 1) " order" else " orders", " already on the way (reorder point ", fmt(r["R"], 0), ")"),
             "; this happens about every ", iv_time(T, days))
    }

    # Inventory on hand over time for an order quantity Q
    order_plot <- function(Q, lambda, tau, r, days, title) {
      T <- Q / lambda
      n <- min(12, max(3, ceiling(tau / T) + 2))
      ax <- time_axis(n * T, days)
      u <- as.numeric(ax[1])
      low <- unname(r["R"]) - lambda * tau         # stock just before an arrival
      x <- rep((0:n) * T, each = 2)[-c(1, 2 * n + 2)] * u
      y <- rep(c(low + Q, low), n)
      plot(x, y, type = "l", lwd = 2, col = "#2F6FB0", xlab = ax[2], ylab = "Inventory on hand", main = title,
           ylim = c(0, (low + Q) * 1.28), xlim = c(0, n * T * u))
      abline(h = r["on_hand"], lty = 2, col = "#B4501E")
      if (low > 1) abline(h = low, lty = 3, col = "grey50")
      arrive <- (1:n) * T
      place <- arrive - tau
      ok <- place >= -1e-9
      points(place[ok] * u, rep(r["on_hand"], sum(ok)), pch = 19, col = "#B4501E", cex = 1.3)
      if (any(ok) && tau > 0) {
        k <- which(ok)[1]
        h <- (low + Q) * 1.07
        arrows(place[k] * u, h, arrive[k] * u, h, code = 3, length = 0.08, col = "grey35")
        text((place[k] + arrive[k]) / 2 * u, h, "lead time", pos = 3, cex = 0.95, col = "grey25")
      }
      legend("topright", bty = "n", horiz = TRUE, lty = c(1, 2, NA), pch = c(NA, NA, 19), lwd = c(2, 1, NA),
             col = c("#2F6FB0", "#B4501E", "#B4501E"),
             legend = c("Inventory", "Stock on hand when ordering", "Order placed"))
    }

    # --- EOQ and reorder point --------------------------------------------------------------
    eoq <- reactive({
      s <- common("eoq")
      ss <- if (length(input$eoq_ss) == 0 || is.na(input$eoq_ss)) 0 else input$eoq_ss
      check_all(bad_number(ss, "The safety stock", FALSE))
      Q <- iv_eoq(s$lambda, s$K, s$h)
      Q2 <- iv_up(Q)
      ss2 <- iv_up(ss)
      r <- iv_reorder(Q, s$lambda, s$tau, ss)
      r2 <- iv_reorder(Q2, s$lambda, s$tau, ss2)
      r2["R"] <- iv_up(r2["R"])
      r2["on_hand"] <- r2["R"] - r2["on_way"] * Q2
      column <- function(Q, r, ss) {
        cost <- iv_cost(Q, s$lambda, s$K, s$h, ss)
        c(Q, s$lambda / Q, Q / s$lambda * 52, Q / s$lambda * s$days, ss, r["R"], r["on_way"], r["on_hand"],
          s$lambda, s$h, cost, sum(cost), s$lambda * s$c, sum(cost) + s$lambda * s$c)
      }
      rows <- c("Order quantity Q", "Orders per year", "Time between orders (weeks)",
                "Time between orders (working days)", "Safety stock", "Reorder point R (on hand + on order)",
                "Orders already on the way when ordering", "Stock on hand when ordering", "Annual demand",
                "Holding cost h per unit per year", "Annual ordering cost", "Annual holding cost",
                "Total annual cost (ordering + holding)", "Annual purchase cost", "Total including purchase")
      keep <- if (is.na(s$c)) 1:13 else 1:15
      a <- column(Q, r, ss)[keep]
      b <- column(Q2, r2, ss2)[keep]
      list(table = result_table(rows[keep], a, b, c(2, 2, 2, 1, 2, 2, 0, 2, 2, 4, 2, 2, 2, 2, 2)[keep]),
           raw = raw_table(rows[keep], a, b),
           summary = paste0("Order ", fmt(Q2, 0), " units ", when_text(r2, Q2 / s$lambda, s$days),
                            " and costs ", money(b[13]), " per year (ordering + holding)."),
           plot = function() order_plot(Q2, s$lambda, s$tau, r2, s$days, "Inventory level over time (rounded policy)"))
    })
    show_page("eoq", eoq, "eoq_policy")

    # Policy table for the whole item list
    policy <- reactive({
      x <- items$x
      s <- common("eoq")
      check_all(list_problems(x))
      units <- attr(x, "units")
      lambda <- x$demand * iv_per_year(units[["demand"]], s$days)
      K <- ifelse(is.na(x$K), s$K, x$K)
      h <- ifelse(!is.na(x$h), x$h, ifelse(!is.na(x$I), x$I * x$cost, if (s$by_I) s$I * x$cost else s$h))
      tau_unit <- if (is.na(units[["tau"]])) input$eoq_tau_u else units[["tau"]]
      tau <- ifelse(is.na(x$tau), s$tau, x$tau / iv_per_year(tau_unit, s$days))
      ok <- lambda > 0 & K > 0 & h > 0 & tau >= 0
      check_all(if (!any(ok)) "No item in the list has valid data.")
      Q <- iv_up(iv_eoq(lambda, K, h)[ok])
      l <- lambda[ok]
      need <- l * tau[ok]
      R <- iv_up(need)
      way <- floor(need / Q + 1e-9)
      class <- tryCatch({
        a <- abc()
        a$class[match(x$code[ok], a$code)]
      }, error = function(e) NA)
      out <- data.frame("Item code" = x$code[ok], "Class" = class, "Order quantity" = Q, "Reorder point" = R,
        "Orders on the way" = way, "Stock on hand when ordering" = R - way * Q,
        "Weeks between orders" = round(52 * Q / l, 1),
        "Annual ordering + holding cost" = round(K[ok] * l / Q + h[ok] * Q / 2, 2),
        "Annual demand" = l, "Ordering cost" = K[ok], "Holding cost h" = round(h[ok], 4),
        "Lead time (working days)" = round(tau[ok] * s$days, 1), "Orders per year" = round(l / Q, 2),
        check.names = FALSE)
      attr(out, "skipped") <- x$code[!ok]
      out
    })
    output$policy_note <- renderText({
      k <- attr(policy(), "skipped")
      if (length(k) > 0) paste("Left out because a value is zero or negative:", paste(k, collapse = ", "))
    })
    output$policy_table <- renderTable({
      x <- policy()
      for (j in which(sapply(x, is.numeric))) x[[j]] <- fmt(x[[j]])
      x
    }, align = paste0("lc", strrep("r", 11)), na = "")
    add_download("policy", policy, "policy_table")

    # --- Production lot size --------------------------------------------------------------------
    epq <- reactive({
      s <- common("epq", tau = FALSE)
      check_all(bad_number(input$epq_P, "The production rate"))
      P <- input$epq_P * iv_per_year(input$epq_P_u, s$days)
      check_all(if (P <= s$lambda) paste0("The production rate must be larger than the demand rate (P > lambda). ",
        "Now P = ", fmt(P), " and lambda = ", fmt(s$lambda), " units per year, so demand cannot be met."))
      h2 <- s$h * (1 - s$lambda / P)
      column <- function(Q) {
        T <- Q / s$lambda
        cost <- iv_cost(Q, s$lambda, s$K, h2)
        c(Q, s$lambda / Q, T * s$days, Q / P * s$days, (T - Q / P) * s$days, Q * (1 - s$lambda / P),
          s$lambda, P, s$h, h2, cost, sum(cost), s$lambda * s$c, sum(cost) + s$lambda * s$c)
      }
      rows <- c("Lot size Q", "Lots per year", "Cycle time (working days)", "Uptime (working days)",
                "Downtime (working days)", "Maximum inventory", "Annual demand", "Annual production rate",
                "Holding cost h per unit per year", "Modified holding cost h' = h (1 - lambda / P)",
                "Annual setup cost", "Annual holding cost", "Total annual cost (setup + holding)",
                "Annual production cost", "Total including production")
      keep <- if (is.na(s$c)) 1:13 else 1:15
      Q <- iv_eoq(s$lambda, s$K, h2)
      Q2 <- iv_up(Q)
      a <- column(Q)[keep]
      b <- column(Q2)[keep]
      list(table = result_table(rows[keep], a, b, c(2, 2, 1, 1, 1, 2, 2, 2, 4, 4, 2, 2, 2, 2, 2)[keep]),
           raw = raw_table(rows[keep], a, b),
           summary = paste0("Produce ", fmt(Q2, 0), " units per lot and start a new lot when the stock runs out; this happens about every ",
             iv_time(Q2 / s$lambda, s$days), ", the plant works ", iv_time(Q2 / P, s$days),
             " for each lot, and the policy costs ", money(b[13]), " per year (setup + holding)."),
           plot = function() {
             T <- Q2 / s$lambda
             up <- Q2 / P
             H <- Q2 * (1 - s$lambda / P)
             ax <- time_axis(3 * T, s$days)
             u <- as.numeric(ax[1])
             x <- c(0, as.numeric(rbind((0:2) * T + up, (1:3) * T))) * u
             plot(x, c(0, rep(c(H, 0), 3)), type = "n", xlab = ax[2], ylab = "Inventory on hand",
                  ylim = c(0, H * 1.25), main = "Inventory level over time (rounded policy)")
             for (k in 0:2) rect(k * T * u, 0, (k * T + up) * u, H, col = "#E3ECF5", border = NA)
             lines(x, c(0, rep(c(H, 0), 3)), lwd = 2, col = "#2F6FB0")
             abline(h = H, lty = 2, col = "#B4501E")
             legend("topright", bty = "n", horiz = TRUE, lty = c(1, 2, NA), lwd = c(2, 1, NA), pch = c(NA, NA, 15), pt.cex = 2,
                    col = c("#2F6FB0", "#B4501E", "#CFDDEB"),
                    legend = c("Inventory", paste("Maximum inventory =", fmt(H, 1)), "Production (uptime)"))
           })
    })
    show_page("epq", epq, "epq_policy")

    # --- All-units quantity discount ----------------------------------------------------------------
    breaks <- input_grid_server("breaks", iv_breaks, corner = "Range", max_rows = 12, row_label = "Price")
    discount <- reactive({
      s <- common("dis", cost = FALSE)
      B <- breaks()
      from <- unname(B[, 1])
      price <- unname(B[, 2])
      check_all(if (any(from < 0)) "Price break quantities cannot be negative.",
                if (any(price <= 0)) "Every unit price must be above zero.",
                if (any(diff(from) <= 0)) "The price break quantities must be in increasing order.")
      check_all(if (any(diff(iv_up(from)) <= 0)) "Every price range must contain at least one whole unit.")
      h <- if (s$by_I) s$I * price else rep(s$h, length(price))
      r <- iv_discount(from, price, s$lambda, s$K, h)
      best <- which.min(r$total)
      Q <- r$candidate[best]
      ro <- iv_reorder(Q, s$lambda, s$tau)
      ro["R"] <- iv_up(ro["R"])
      ro["on_hand"] <- ro["R"] - ro["on_way"] * Q
      out <- data.frame("Unit price" = r$price, "From" = r$from, "To" = ifelse(is.finite(r$to), r$to, NA),
        "h" = r$h, "EOQ" = r$EOQ, "EOQ realizable?" = r$realizable, "Candidate Q" = r$candidate, "Purchase" = r$purchase,
        "Ordering" = r$order, "Holding" = r$hold, "Total annual cost" = r$total,
        "Best" = ifelse(seq_along(price) == best, "<- best", ""), check.names = FALSE)
      show <- out
      show[[1]] <- fmt(out[[1]], 4)
      show[[4]] <- fmt(out[[4]], 4)
      for (j in c(2, 3, 5, 7:11)) show[[j]] <- fmt(out[[j]])
      show[[3]][is.na(out[[3]])] <- "no limit"
      list(table = show, raw = out, s = s, r = r, best = best, Q = Q, ro = ro,
           summary = paste0("Order ", fmt(Q, 0), " units at a unit price of ", fmt(price[best], 4), " ",
             when_text(ro, Q / s$lambda, s$days), " and costs ", money(r$total[best]), " per year including purchase.",
             if (any(diff(price) >= 0)) " Note: the prices do not decrease with the quantity; please check them."),
           plot = function() {
             n <- length(price)
             start <- pmax(from, 1)
             hi <- max(1.4 * max(start), 1.6 * max(r$candidate), 1.3 * max(r$EOQ))
             lo <- max(1, 0.35 * min(r$EOQ, r$candidate))
             q <- seq(lo, hi, length.out = 500)
             G <- sapply(seq_len(n), function(j) s$lambda * price[j] + s$K * s$lambda / q + h[j] * q / 2)
             col <- rep(c("#2F6FB0", "#E09F3E", "#5B9279", "#7A6BA8", "#9A5B4F", "#5E7F8C"), length.out = n)
             yl <- range(r$total)
             pad <- max(diff(yl), 0.02 * yl[2])
             plot(NA, xlim = c(lo, hi), ylim = c(min(G) - 0.15 * pad, yl[2] + 1.6 * pad), xlab = "Order quantity Q",
                  ylab = "Total annual cost", main = "Annual cost at each price (solid where the price is valid)")
             end <- c(from[-1], Inf)
             for (j in seq_len(n)) {
               lines(q, G[, j], col = col[j], lty = 3)
               valid <- q >= from[j] & q < end[j]
               lines(q[valid], G[valid, j], col = col[j], lwd = 3)
             }
             if (n > 1) abline(v = from[-1], lty = 3, col = "grey70")
             points(r$candidate, r$total, pch = 21, bg = "white", col = col, cex = 1.4, lwd = 2)
             points(Q, r$total[best], pch = 19, col = "#B4501E", cex = 1.8)
             legend("topright", bg = "white", box.col = "grey80", lwd = c(rep(3, n), NA, NA), pch = c(rep(NA, n), 21, 19),
                    col = c(col, "grey30", "#B4501E"),
                    legend = c(paste("Price", fmt(price, 4)), "Candidate", paste("Best: Q =", fmt(Q, 0))))
           })
    })
    show_page("dis", discount, "quantity_discount")
    output$dis_policy <- renderTable({
      r <- discount()
      data.frame(Measure = c("Order quantity", "Reorder point R (on hand + on order)", "Orders already on the way when ordering",
                             "Stock on hand when ordering", "Orders per year", "Time between orders", "Total annual cost"),
                 Value = c(fmt(r$Q), fmt(r$ro["R"]), fmt(r$ro["on_way"]), fmt(r$ro["on_hand"]), fmt(r$s$lambda / r$Q),
                           iv_time(r$Q / r$s$lambda, r$s$days), money(r$r$total[r$best])))
    }, align = "lr")

    # --- Newsvendor ------------------------------------------------------------------------------------
    nv_grid <- input_grid_server("nv_demand", iv_demand, corner = "", max_rows = 40, row_label = "Value")
    newsvendor <- reactive({
      c0 <- input$nv_c
      p <- input$nv_p
      s <- input$nv_s
      g <- if (length(input$nv_g) == 0 || is.na(input$nv_g)) 0 else input$nv_g
      u <- if (length(input$nv_u) == 0 || is.na(input$nv_u)) 0 else input$nv_u
      check_all(bad_number(c0, "The unit cost"), bad_number(p, "The selling price"),
                if (length(s) == 0 || is.na(s)) "The salvage value is missing.",
                bad_number(g, "The penalty cost", FALSE), bad_number(u, "The starting inventory", FALSE))
      co <- c0 - s
      cu <- p - c0 + g
      check_all(if (co <= 0) "The salvage value must be smaller than the unit cost; otherwise ordering more never costs anything.",
                if (cu <= 0) "The selling price (plus the penalty cost) must be larger than the unit cost.")
      if (input$nv_type == "normal") {
        check_all(bad_number(input$nv_mean, "The mean"), bad_number(input$nv_sd, "The standard deviation"))
        demand <- list(type = "normal", mean = input$nv_mean, sd = input$nv_sd)
        average <- demand$mean
      } else {
        D <- nv_grid()
        x <- unname(D[, 1])
        pr <- unname(D[, 2])
        check_all(if (any(x < 0)) "Demand values cannot be negative.", if (any(pr < 0)) "Probabilities cannot be negative.",
                  if (any(duplicated(x))) "Every demand value must appear only once.",
                  if (all(pr >= 0) && abs(sum(pr) - 1) > 0.001) paste0("The probabilities must add up to 1 (now ", fmt(sum(pr), 4), ")."))
        o <- order(x)
        demand <- list(type = "discrete", x = x[o], p = pr[o] / sum(pr))
        average <- sum(demand$x * demand$p)
      }
      z <- iv_newsvendor(co, cu, demand)
      Q2 <- iv_up(z$Q)
      column <- function(Q) {
        S <- max(Q, u)                         # stock level after ordering
        e <- iv_leftover(S, demand)
        cost <- co * e["over"] + cu * e["short"]
        c(co, cu, z$ratio, Q, max(Q - u, 0), S, e["over"], e["short"], cost, (p - c0) * average - cost)
      }
      rows <- c("Overage cost co = unit cost - salvage", "Underage cost cu = price - unit cost + penalty",
                "Critical ratio cu / (cu + co)", "Optimal stock level Q*", "Units to order (Q* - u)",
                "Stock level after ordering", "Expected units left over", "Expected shortage",
                "Expected overage + underage cost", "Expected profit")
      a <- column(z$Q)
      b <- column(Q2)
      list(table = result_table(rows, a, b, c(4, 4, 4, 2, 2, 2, 2, 2, 3, 3)), raw = raw_table(rows, a, b),
           summary = paste0(
             if (u == 0) paste0("Order ", fmt(Q2, 0), " units for the period")
             else if (Q2 > u) paste0("Order ", fmt(Q2 - u, 0), " units to raise the stock from ", fmt(u), " to ", fmt(Q2, 0))
             else paste0("Do not order: the starting inventory of ", fmt(u), " is already at or above Q* = ", fmt(Q2, 0)),
             "; the critical ratio is ", fmt(z$ratio, 3), " and the expected cost of ordering too much or too little is ", fmt(b[9], 3), "."),
           plot = function() {
             par(mfrow = c(1, 2))
             if (demand$type == "normal") {
               lo <- max(0, demand$mean - 3.5 * demand$sd)
               hi <- max(demand$mean + 3.5 * demand$sd, Q2 * 1.05)
               x <- seq(lo, hi, length.out = 400)
               plot(x, pnorm(x, demand$mean, demand$sd), type = "l", lwd = 2, col = "#2F6FB0", ylim = c(0, 1),
                    xlab = "Demand", ylab = "Cumulative probability F(x)", main = "Demand distribution")
             } else {
               x <- demand$x
               lo <- min(x, Q2) - 0.05 * diff(range(x))
               hi <- max(x) + 0.05 * diff(range(x))
               plot(stepfun(x, c(0, cumsum(demand$p))), lwd = 2, col = "#2F6FB0", ylim = c(0, 1), xlim = c(lo, hi), pch = 19,
                    xlab = "Demand", ylab = "Cumulative probability F(x)", main = "Demand distribution")
             }
             segments(lo - (hi - lo), z$ratio, z$Q, z$ratio, lty = 2, col = "#B4501E")
             segments(z$Q, 0, z$Q, z$ratio, lty = 2, col = "#B4501E")
             points(z$Q, z$ratio, pch = 19, col = "#B4501E", cex = 1.4)
             legend("bottomright", bty = "n", pch = 19, col = "#B4501E", legend = "Critical ratio and Q*")
             S <- seq(max(0, lo), hi, length.out = 200)
             G <- sapply(S, function(v) sum(iv_leftover(v, demand) * c(co, cu)))
             plot(S, G, type = "l", lwd = 2, col = "#2F6FB0", xlab = "Stock level", ylab = "Expected overage + underage cost",
                  main = "Expected cost", ylim = c(0, max(G) * 1.1))
             points(Q2, sum(iv_leftover(Q2, demand) * c(co, cu)), pch = 19, col = "#B4501E", cex = 1.4)
             if (u > 0) abline(v = u, lty = 3)
             legend("top", bty = "n", pch = c(19, if (u > 0) NA), lty = c(0, if (u > 0) 3), col = c("#B4501E", if (u > 0) "black"),
                    legend = c(paste("Q* =", fmt(Q2, 0)), if (u > 0) paste("u =", fmt(u))))
           })
    })
    show_page("nv", newsvendor, "newsvendor_policy")
  })
}
