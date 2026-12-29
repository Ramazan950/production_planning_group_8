# =====================================================================
# Topic: Facility Location
#
#   Weighted factor rating and break-even analysis
#   Load-distance method and centre of gravity
#   Single new facility : rectilinear (weighted median) and
#                         Euclidean (Weiszfeld) minisum solutions
#
# Only base R and shiny are used (tables come from input_grid.R).
# =====================================================================


# ---------------------------------------------------------------------
# 1) CALCULATIONS
# ---------------------------------------------------------------------

# Distance from the point (x, y) to every existing point
fa_distance <- function(P, x, y, type) {
  if (type == "rectilinear") abs(P[, 1] - x) + abs(P[, 2] - y)
  else sqrt((P[, 1] - x)^2 + (P[, 2] - y)^2)
}

# Centre of gravity: weighted averages of the coordinates
fa_gravity <- function(P, w) c(sum(w * P[, 1]), sum(w * P[, 2])) / sum(w)

# All crossover volumes of the total cost lines, and the cheapest site
# in every volume range
fa_breakeven <- function(fixed, variable) {
  n <- length(fixed)
  k <- t(combn(n, 2))
  q <- (fixed[k[, 2]] - fixed[k[, 1]]) / (variable[k[, 1]] - variable[k[, 2]])
  ok <- is.finite(q) & q > 0
  k <- k[ok, , drop = FALSE]
  q <- q[ok]
  o <- order(q)
  k <- k[o, , drop = FALSE]
  q <- q[o]
  cost <- fixed[k[, 1]] + variable[k[, 1]] * q
  lowest <- vapply(q, function(v) min(fixed + variable * v), 0)
  on_lowest <- cost <= lowest + 1e-9 * (1 + abs(lowest))
  # Ranges between the crossovers that change the cheapest site
  cut <- unique(q[on_lowest])
  from <- c(0, cut)
  to <- c(cut, Inf)
  middle <- ifelse(is.finite(to), (from + to) / 2, from + 1 + from)
  best <- vapply(middle, function(v) which.min(fixed + variable * v), 1L)
  keep <- c(TRUE, diff(best) != 0)
  from <- from[keep]
  list(pairs = k, q = q, cost = cost, on_lowest = on_lowest, from = from,
       to = c(from[-1], Inf), best = best[keep])
}

# Weighted median rule for one coordinate: sort, accumulate the weights and
# take the first coordinate where the sum reaches half of the total.
# If the sum is exactly one half, all values up to the next one are optimal.
fa_median <- function(v, w) {
  o <- order(v)
  cum <- cumsum(w[o])
  half <- sum(w) / 2
  k <- which(cum >= half - 1e-9 * sum(w))[1]
  upper <- k
  if (abs(cum[k] - half) <= 1e-9 * sum(w)) upper <- which(cum > half + 1e-9 * sum(w))[1]
  list(order = o, cum = cum, half = half, k = k, value = v[o][k], upper = v[o][upper])
}

# Weiszfeld method for the Euclidean problem, started from the gravity point
#   x_new = sum(w_i a_i / d_i) / sum(w_i / d_i)
fa_weiszfeld <- function(P, w, tol = 1e-4, max_iter = 100) {
  cost <- function(z) sum(w * fa_distance(P, z[1], z[2], "euclidean"))
  z <- fa_gravity(P, w)
  path <- data.frame(Iteration = 0, x = z[1], y = z[2], Cost = cost(z), Move = NA)
  size <- max(1e-12, diff(range(P[, 1])), diff(range(P[, 2])))
  done <- FALSE
  for (k in seq_len(max_iter)) {
    d <- fa_distance(P, z[1], z[2], "euclidean")
    at <- d < 1e-9 * size                    # is z on an existing point?
    if (all(at | w == 0)) {
      done <- TRUE
      break
    }
    g <- ifelse(at, 0, w / d)
    new <- c(sum(g * P[, 1]), sum(g * P[, 2])) / sum(g)
    if (any(at)) {
      # The formula cannot divide by zero: leave the point only if it helps
      pull <- sqrt(sum((new - z)^2)) * sum(g)
      step <- if (pull > 0) max(0, 1 - sum(w[at]) / pull) else 0
      new <- z + step * (new - z)
    }
    move <- sqrt(sum((new - z)^2))
    z <- new
    path[nrow(path) + 1, ] <- c(k, z, cost(z), move)
    if (move < tol) {
      done <- TRUE
      break
    }
  }
  # An existing point is optimal if the pull of the others is not larger
  # than its own weight. The iterations only approach such a point slowly.
  point <- NA
  for (i in which(w > 0)) {
    d <- fa_distance(P, P[i, 1], P[i, 2], "euclidean")
    far <- d > 1e-9 * size
    pull <- c(sum(w[far] * (P[far, 1] - P[i, 1]) / d[far]), sum(w[far] * (P[far, 2] - P[i, 2]) / d[far]))
    if (sqrt(sum(pull^2)) <= sum(w[!far]) * (1 + 1e-9)) {
      point <- i
      z <- P[i, ]
      break
    }
  }
  list(z = as.numeric(z), cost = cost(z), path = path, done = done, point = point)
}


# ---------------------------------------------------------------------
# 2) EXAMPLE DATA
# ---------------------------------------------------------------------
fa_factors <- c("Labor cost", "Closeness to market", "Transportation", "Taxes", "Quality of life")
fa_sites <- c("Site A", "Site B", "Site C")
fa_scores <- matrix(c(0.30, 70, 85, 60,  0.25, 80, 60, 90,  0.20, 75, 80, 70,
                      0.15, 60, 90, 65,  0.10, 85, 70, 80), 5, byrow = TRUE,
                    dimnames = list(fa_factors, c("Weight", fa_sites)))
fa_costs <- matrix(c(30000, 75,  60000, 45,  110000, 25), 3, byrow = TRUE,
                   dimnames = list(fa_sites, c("Fixed cost", "Variable cost")))
fa_points <- matrix(c(2, 8, 20,  5, 2, 35,  9, 9, 15,  12, 4, 40,  6, 6, 25), 5, byrow = TRUE,
                    dimnames = list(paste("Customer", 1:5), c("x", "y", "Load")))
fa_candidates <- matrix(c(4, 5,  8, 4,  10, 7), 3, byrow = TRUE,
                        dimnames = list(fa_sites, c("x", "y")))


# ---------------------------------------------------------------------
# 3) SCREEN (UI)
# ---------------------------------------------------------------------
facility_location_ui <- function(id, page) {
  ns <- NS(id)
  list_of <- function(x) paste(x, collapse = ", ")
  switch(page,
    rating = fluidPage(tabsetPanel(
      tabPanel("Weighted factor rating", br(),
        fluidRow(
          column(6, textInput(ns("factors"), "Factors (separated by commas)", list_of(fa_factors), width = "100%")),
          column(6, textInput(ns("sites"), "Candidate sites (separated by commas)", list_of(fa_sites), width = "100%"))),
        h4("Weights and scores"),
        input_grid_ui(ns("scores")),
        h4(textOutput(ns("fr_title"))),
        textOutput(ns("fr_note")),
        h4("Weighted scores"),
        uiOutput(ns("fr_table")),
        h4("Ranking"),
        tableOutput(ns("fr_rank")),
        plotOutput(ns("fr_plot"), height = "300px")),
      tabPanel("Break-even analysis", br(),
        fluidRow(
          column(7, h4("Cost of each site"), input_grid_ui(ns("costs"))),
          column(5, numericInput(ns("volume"), "Volume (units)", 1500, 0))),
        h4(textOutput(ns("be_title"))),
        plotOutput(ns("be_plot"), height = "380px"),
        fluidRow(
          column(6, h4("Cheapest site for each volume range"), tableOutput(ns("be_range"))),
          column(6, h4("Total cost at the given volume"), tableOutput(ns("be_volume")))),
        h4("Crossover volumes"),
        tableOutput(ns("be_cross"))))),

    load = fluidPage(
      fluidRow(
        column(5, h4("Existing points"), input_grid_ui(ns("ld_points"))),
        column(4, h4("Candidate sites"), input_grid_ui(ns("ld_sites"))),
        column(3, radioButtons(ns("ld_type"), "Distance",
                               c("Rectilinear" = "rectilinear", "Euclidean" = "euclidean")))),
      h4(textOutput(ns("ld_title"))),
      h4(textOutput(ns("ld_gravity"))),
      plotOutput(ns("ld_plot"), height = "400px"),
      h4("Load-distance scores"),
      tableOutput(ns("ld_scores")),
      h4("Load x distance for each point"),
      uiOutput(ns("ld_detail")),
      h4("Centre of gravity"),
      tableOutput(ns("ld_cg"))),

    single = fluidPage(
      fluidRow(
        column(6, h4("Existing points"), input_grid_ui(ns("sf_points"))),
        column(3, numericInput(ns("tol"), "Stop when the move is below", 0.0001, 0, step = 0.0001)),
        column(3, numericInput(ns("iter"), "Largest number of iterations", 100, 1, 1000, 1))),
      h4("Solutions"),
      tableOutput(ns("sf_result")),
      textOutput(ns("sf_note")),
      plotOutput(ns("sf_plot"), height = "420px"),
      h4("Rectilinear solution: weighted median rule"),
      p("The coordinates are sorted. The first one whose cumulative weight reaches half of the total weight is optimal (highlighted)."),
      strong(textOutput(ns("sf_half"))),
      fluidRow(column(6, h4("x coordinates"), uiOutput(ns("sf_x"))),
               column(6, h4("y coordinates"), uiOutput(ns("sf_y")))),
      h4("Euclidean solution: Weiszfeld iterations"),
      p("Iteration 0 is the centre of gravity."),
      tableOutput(ns("sf_path")))
  )
}


# ---------------------------------------------------------------------
# 4) SERVER
# ---------------------------------------------------------------------
facility_location_server <- function(id) {
  moduleServer(id, function(input, output, session) {
    fmt <- function(x, d = 2) format(round(x, d), big.mark = ",", trim = TRUE, scientific = FALSE)
    color <- c("#2F6FB0", "#B4501E", "#5B9279", "#E09F3E", "#7A6BA8", "#9AA5B1")

    # --- Weighted factor rating --------------------------------------------
    factors <- names_reactive(input, "factors", 1, 20, "factors")
    sites <- names_reactive(input, "sites", 2, 10, "sites")
    score_cols <- reactive(c("Weight", sites()))
    scores <- input_grid_server("scores", fa_scores, factors, score_cols, "Factor", max_rows = 20,
      on_names = function(rows, cols) {
        updateTextInput(session, "factors", value = paste(rows, collapse = ", "))
        updateTextInput(session, "sites", value = paste(cols[-1], collapse = ", "))
      })
    rating <- reactive({
      M <- scores()
      validate(need(ncol(M) >= 3, "At least two sites are needed."),
               need(all(M >= 0), "Weights and scores cannot be negative."),
               need(sum(M[, 1]) > 0, "At least one weight must be above zero."))
      W <- M[, 1] * M[, -1, drop = FALSE]
      list(w = M[, 1], W = W, total = colSums(W))
    })
    output$fr_title <- renderText({
      t <- rating()$total
      best <- names(t)[t >= max(t) - 1e-9]
      paste0("Best site: ", paste(best, collapse = " and "), " (score ", fmt(max(t)), ")")
    })
    output$fr_note <- renderText({
      s <- sum(rating()$w)
      if (min(abs(s - c(1, 100))) > 1e-6) paste0("Note: the weights add up to ", fmt(s, 4),
        ", not to 1 (or 100). The ranking is still correct.")
    })
    output$fr_table <- renderUI({
      r <- rating()
      M <- rbind(cbind(Weight = r$w, r$W), Total = c(sum(r$w), r$total))
      mark <- M < -Inf
      mark[nrow(M), -1] <- r$total >= max(r$total) - 1e-9
      matrix_table(M, mark, row(M) == nrow(M), "Factor")
    })
    output$fr_rank <- renderTable({
      t <- rating()$total
      o <- order(-t)
      data.frame(Rank = rank(-round(t, 9), ties.method = "min")[o], Site = names(t)[o], Score = t[o])
    }, digits = 2)
    output$fr_plot <- renderPlot({
      t <- sort(rating()$total, decreasing = TRUE)
      b <- barplot(t, col = c("#B4501E", rep("#9DB4CF", length(t) - 1)), border = NA,
                   ylim = c(0, max(t, 1e-9) * 1.15), ylab = "Weighted score", main = "Weighted factor rating")
      text(b, t, fmt(t), pos = 3)
    })

    # --- Break-even analysis --------------------------------------------------
    costs <- input_grid_server("costs", fa_costs, corner = "Site", max_rows = 10)
    be <- reactive({
      M <- costs()
      validate(need(all(M >= 0), "Costs cannot be negative."),
               need(isTRUE(input$volume >= 0), "The volume must be zero or more."))
      total <- M[, 1] + M[, 2] * input$volume
      c(fa_breakeven(unname(M[, 1]), unname(M[, 2])),
        list(M = M, name = rownames(M), total = total, volume = input$volume))
    })
    output$be_title <- renderText({
      r <- be()
      best <- r$name[r$total <= min(r$total) + 1e-9 * (1 + min(r$total))]
      paste0("Cheapest site for ", fmt(r$volume), " units: ", paste(best, collapse = " and "),
             " (total cost ", fmt(min(r$total)), ")")
    })
    output$be_plot <- renderPlot({
      r <- be()
      top <- max(1.25 * r$volume, 1.35 * max(c(r$q[r$on_lowest], 0)), 1)
      ends <- r$M[, 1] + r$M[, 2] * top
      col <- rep(color, length.out = length(r$name))
      plot(NA, xlim = c(0, top), ylim = c(0, max(ends, r$M[, 1]) * 1.05), xlab = "Volume (units)",
           ylab = "Total cost", main = "Total cost of each site")
      for (i in seq_along(r$name)) lines(c(0, top), c(r$M[i, 1], ends[i]), col = col[i], lwd = 2)
      abline(v = r$volume, lty = 3, col = "grey40")
      k <- r$on_lowest
      points(r$q[k], r$cost[k], pch = 19, cex = 1.3)
      if (any(k)) text(r$q[k], r$cost[k], fmt(r$q[k], 0), pos = 1)
      legend("topleft", bty = "n", lwd = 2, col = col, legend = r$name)
    })
    output$be_range <- renderTable({
      r <- be()
      data.frame("From (units)" = fmt(r$from), "To (units)" = ifelse(is.finite(r$to), fmt(r$to), "no limit"),
                 "Cheapest site" = r$name[r$best], check.names = FALSE)
    }, align = "rrl")
    output$be_volume <- renderTable({
      r <- be()
      o <- order(r$total)
      data.frame(Site = r$name[o], "Total cost" = fmt(r$total[o]), check.names = FALSE)
    }, align = "lr")
    output$be_cross <- renderTable({
      r <- be()
      validate(need(length(r$q) > 0, "The cost lines do not cross at a positive volume."))
      data.frame("Sites" = paste(r$name[r$pairs[, 1]], "and", r$name[r$pairs[, 2]]),
                 "Crossover volume" = fmt(r$q), "Total cost" = fmt(r$cost),
                 "Changes the cheapest site" = ifelse(r$on_lowest, "yes", "no"), check.names = FALSE)
    }, align = "lrrl")

    # --- Load-distance and centre of gravity ---------------------------------------
    check_points <- function(P) {
      validate(need(all(P[, 3] >= 0), "Loads cannot be negative."),
               need(sum(P[, 3]) > 0, "At least one load must be above zero."))
      P
    }
    draw_points <- function(P, others, title) {
      all_x <- c(P[, 1], others[, 1])
      all_y <- c(P[, 2], others[, 2])
      plot(P[, 1], P[, 2], pch = 21, bg = "#CFDCEB", col = "#2F6FB0",
           cex = 1.5 + 4 * sqrt(P[, 3] / max(P[, 3])), xlab = "x", ylab = "y", main = title, asp = 1,
           xlim = extendrange(all_x, f = 0.12), ylim = extendrange(all_y, f = 0.12))
      text(P[, 1], P[, 2], rownames(P), pos = 3, offset = 1.1, cex = 0.9)
    }

    ld_points <- input_grid_server("ld_points", fa_points, corner = "Point")
    ld_sites <- input_grid_server("ld_sites", fa_candidates, corner = "Site", max_rows = 15)
    ld <- reactive({
      P <- check_points(ld_points())
      S <- ld_sites()
      D <- sapply(seq_len(nrow(S)), function(j) fa_distance(P, S[j, 1], S[j, 2], input$ld_type))
      D <- matrix(D, nrow(P), dimnames = list(rownames(P), rownames(S)))
      list(P = P, S = S, D = D, L = P[, 3] * D, score = colSums(P[, 3] * D), g = fa_gravity(P, P[, 3]))
    })
    output$ld_title <- renderText({
      r <- ld()
      best <- names(r$score)[r$score <= min(r$score) + 1e-9]
      paste0("Best candidate: ", paste(best, collapse = " and "), " (load-distance score ", fmt(min(r$score)), ")")
    })
    output$ld_gravity <- renderText({
      g <- ld()$g
      paste0("Centre of gravity: x = ", fmt(g[1]), ", y = ", fmt(g[2]))
    })
    output$ld_plot <- renderPlot({
      r <- ld()
      draw_points(r$P, rbind(unname(r$S), r$g), "Existing points (size = load), candidates and centre of gravity")
      best <- r$score <= min(r$score) + 1e-9
      points(r$S, pch = 17, cex = 1.8, col = ifelse(best, "#B4501E", "grey45"))
      text(r$S, labels = rownames(r$S), pos = 1, cex = 0.9)
      points(r$g[1], r$g[2], pch = 8, cex = 1.8, lwd = 2, col = "#5B9279")
      legend("topright", bty = "n", pch = c(21, 17, 17, 8), pt.bg = "#CFDCEB",
             col = c("#2F6FB0", "#B4501E", "grey45", "#5B9279"),
             legend = c("Existing point", "Best candidate", "Other candidate", "Centre of gravity"))
    })
    output$ld_scores <- renderTable({
      r <- ld()
      at_g <- sum(r$P[, 3] * fa_distance(r$P, r$g[1], r$g[2], input$ld_type))
      o <- order(r$score)
      rbind(data.frame(Rank = as.character(rank(round(r$score, 9), ties.method = "min")[o]),
                       Site = names(r$score)[o], x = r$S[o, 1], y = r$S[o, 2], Score = r$score[o]),
            data.frame(Rank = "-", Site = "Centre of gravity (for comparison)", x = r$g[1], y = r$g[2], Score = at_g))
    })
    output$ld_detail <- renderUI({
      r <- ld()
      M <- rbind(cbind(Load = r$P[, 3], r$L), Total = c(sum(r$P[, 3]), r$score))
      mark <- M < -Inf
      mark[nrow(M), -1] <- r$score <= min(r$score) + 1e-9
      matrix_table(M, mark, row(M) == nrow(M), "Point")
    })
    output$ld_cg <- renderTable({
      r <- ld()
      P <- r$P
      x <- data.frame(Point = rownames(P), x = P[, 1], y = P[, 2], Load = P[, 3],
                      "Load * x" = P[, 3] * P[, 1], "Load * y" = P[, 3] * P[, 2], check.names = FALSE)
      s <- colSums(x[4:6])
      rbind(x, setNames(data.frame("Total", NA, NA, s[1], s[2], s[3]), names(x)),
            setNames(data.frame("Centre of gravity (total / total load)", NA, NA, NA, r$g[1], r$g[2]), names(x)))
    }, na = "")

    # --- Single new facility ------------------------------------------------------------
    sf_points <- input_grid_server("sf_points", fa_points, corner = "Point")
    sf <- reactive({
      P <- check_points(sf_points())
      validate(need(isTRUE(input$tol > 0), "The stopping value must be above zero."),
               need(isTRUE(input$iter >= 1 && input$iter <= 1000), "The number of iterations must be between 1 and 1000."))
      w <- unname(P[, 3])
      list(P = P, w = w, mx = fa_median(unname(P[, 1]), w), my = fa_median(unname(P[, 2]), w),
           e = fa_weiszfeld(unname(P), w, input$tol, floor(input$iter)), g = fa_gravity(P, w))
    })
    output$sf_result <- renderTable({
      r <- sf()
      z <- rbind(c(r$mx$value, r$my$value), r$e$z, r$g)
      total <- function(type) apply(z, 1, function(p) sum(r$w * fa_distance(r$P, p[1], p[2], type)))
      data.frame(Solution = c("Rectilinear (weighted median)", "Euclidean (Weiszfeld)", "Centre of gravity"),
                 x = z[, 1], y = z[, 2], "Total weight x rectilinear distance" = total("rectilinear"),
                 "Total weight x Euclidean distance" = total("euclidean"), check.names = FALSE)
    }, digits = 3)
    output$sf_note <- renderText({
      r <- sf()
      range_text <- function(m, name) if (m$upper > m$value) paste0("Every ", name, " between ", fmt(m$value),
        " and ", fmt(m$upper), " is optimal in the rectilinear problem. ")
      paste0(range_text(r$mx, "x"), range_text(r$my, "y"),
             if (!is.na(r$e$point)) paste0("The Euclidean optimum is exactly at ", rownames(r$P)[r$e$point], ". ")
             else if (!r$e$done) "The Weiszfeld method did not converge yet; please allow more iterations.")
    })
    output$sf_plot <- renderPlot({
      r <- sf()
      z <- rbind(c(r$mx$value, r$my$value), r$e$z, r$g)
      draw_points(r$P, z, "Existing points (size = weight) and the solutions")
      rect(r$mx$value, r$my$value, r$mx$upper, r$my$upper, border = "#B4501E", col = "#F6C9A866")
      lines(r$e$path$x, r$e$path$y, col = "grey50")
      points(z, pch = c(17, 15, 8), cex = 1.8, lwd = 2, col = c("#B4501E", "#7A6BA8", "#5B9279"))
      legend("topright", bty = "n", pch = c(17, 15, 8), col = c("#B4501E", "#7A6BA8", "#5B9279"),
             legend = c("Rectilinear", "Euclidean", "Centre of gravity"))
    })
    output$sf_half <- renderText({
      r <- sf()
      paste0("Total weight = ", fmt(sum(r$w)), ", half of it = ", fmt(sum(r$w) / 2))
    })
    median_table <- function(axis) renderUI({
      r <- sf()
      m <- if (axis == 1) r$mx else r$my
      M <- cbind(r$P[m$order, axis], r$w[m$order], m$cum)
      dimnames(M) <- list(rownames(r$P)[m$order], c(c("x", "y")[axis], "Weight", "Cumulative weight"))
      matrix_table(M, row(M) == m$k, corner = "Point")
    })
    output$sf_x <- median_table(1)
    output$sf_y <- median_table(2)
    output$sf_path <- renderTable({
      p <- sf()$e$path
      p$Iteration <- as.integer(p$Iteration)
      names(p)[4] <- "Total cost"
      p
    }, digits = 4, na = "")
  })
}
