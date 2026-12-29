# =====================================================================
# Topic: Facility Layout
#
#   From-to chart      : cost = trips x distance x cost per unit distance
#   Assignment model   : Hungarian method
#   Pairwise exchange  : improvement with the CRAFT idea
#
# Only base R and shiny are used (tables come from input_grid.R).
# =====================================================================


# ---------------------------------------------------------------------
# 1) CALCULATIONS
# ---------------------------------------------------------------------

# --- Assignment model: Hungarian method -------------------------------
# C is a square cost matrix. Steps:
#   1. subtract the smallest value of each row
#   2. subtract the smallest value of each column
#   3. cover all zeros with the fewest lines; if there are n lines, the
#      optimal assignment can be made on the zeros
#   4. otherwise subtract the smallest uncovered value from the uncovered
#      cells, add it to the cells covered twice, and go back to 3
# Returns the assigned column of each row and all the steps.
fl_hungarian <- function(C) {
  n <- nrow(C)
  tol <- 1e-9 * max(1, abs(C))
  steps <- list()
  add <- function(title, M, row = rep(FALSE, n), col = rep(FALSE, n)) {
    steps[[length(steps) + 1]] <<- list(title = title, M = M, row = row, col = col)
  }
  M <- C - apply(C, 1, min)
  add("Row reduction: the smallest value of each row is subtracted", M)
  M <- sweep(M, 2, apply(M, 2, min))
  add("Column reduction: the smallest value of each column is subtracted", M)

  repeat {
    zero <- M <= tol
    # Largest set of independent zeros
    row_of <- rep(0, n)                      # row matched to each column
    try_row <- function(i) {
      for (j in which(zero[i, ] & !seen)) {
        seen[j] <<- TRUE
        if (row_of[j] == 0 || try_row(row_of[j])) {
          row_of[j] <<- i
          return(TRUE)
        }
      }
      FALSE
    }
    for (i in 1:n) {
      seen <- rep(FALSE, n)
      try_row(i)
    }
    # Fewest lines that cover all zeros: mark the unassigned rows, then the
    # columns with zeros in marked rows, then the rows assigned in marked
    # columns. Lines = unmarked rows and marked columns.
    row_mark <- !(1:n %in% row_of)
    col_mark <- rep(FALSE, n)
    repeat {
      new_col <- !col_mark & colSums(zero[row_mark, , drop = FALSE]) > 0
      if (!any(new_col)) break
      col_mark <- col_mark | new_col
      row_mark[row_of[new_col]] <- TRUE
    }
    lines <- sum(!row_mark) + sum(col_mark)
    add(paste0("Zeros covered with ", lines, " line(s)",
               if (lines == n) ": the assignment is optimal" else paste0(", fewer than ", n)),
        M, !row_mark, col_mark)
    if (lines == n) break
    k <- min(M[row_mark, !col_mark])
    M[row_mark, !col_mark] <- M[row_mark, !col_mark] - k
    M[!row_mark, col_mark] <- M[!row_mark, col_mark] + k
    M[abs(M) <= tol] <- 0
    add(paste("Adjustment with the smallest uncovered value,", round(k, 4)), M)
  }
  list(assign = match(1:n, row_of), steps = steps)
}

# --- Pairwise exchange ------------------------------------------------
# Total flow x rectilinear distance between the centroids
fl_layout_cost <- function(xy, flow) {
  d <- abs(outer(xy[, 1], xy[, 1], "-")) + abs(outer(xy[, 2], xy[, 2], "-"))
  sum(flow * d)
}

# In every iteration all pairs are tried by swapping their centroids, and
# the best exchange is applied until no exchange reduces the cost.
fl_craft <- function(xy, flow) {
  n <- nrow(xy)
  pairs <- t(combn(n, 2))
  current <- fl_layout_cost(xy, flow)
  history <- list()
  repeat {
    cost <- apply(pairs, 1, function(p) {
      z <- xy
      z[p, ] <- xy[rev(p), ]
      fl_layout_cost(z, flow)
    })
    best <- which.min(cost)
    better <- cost[best] < current - 1e-9 * max(1, current)
    history[[length(history) + 1]] <- list(before = current, cost = cost,
                                           best = if (better) best else NA)
    if (!better) break
    p <- pairs[best, ]
    xy[p, ] <- xy[rev(p), ]
    current <- cost[best]
  }
  list(xy = xy, cost = current, pairs = pairs, history = history)
}


# ---------------------------------------------------------------------
# 2) EXAMPLE DATA
# ---------------------------------------------------------------------
fl_dept <- c("Cutting", "Milling", "Drilling", "Assembly", "Packing")
fl_trips <- matrix(c(0, 40, 25, 10, 0,   5, 0, 45, 20, 0,   0, 10, 0, 50, 5,
                     0, 0, 5, 0, 60,     0, 0, 0, 5, 0), 5, byrow = TRUE, dimnames = list(fl_dept, fl_dept))
fl_dist <- matrix(c(0, 20, 45, 60, 80,  20, 0, 25, 40, 60,  45, 25, 0, 30, 50,
                    60, 40, 30, 0, 20,  80, 60, 50, 20, 0), 5, byrow = TRUE, dimnames = list(fl_dept, fl_dept))
fl_machines <- c("Machine 1", "Machine 2", "Machine 3")
fl_places <- c("Location A", "Location B", "Location C", "Location D")
fl_assign <- matrix(c("12", "9", "14", "7",  "8", "M", "10", "6",  "11", "13", "9", "5"),
                    3, byrow = TRUE, dimnames = list(fl_machines, fl_places))
fl_centroid <- matrix(c(10, 10,  30, 10,  50, 10,  10, 30,  30, 30,  50, 30), 6, byrow = TRUE,
                      dimnames = list(LETTERS[1:6], c("x", "y")))
fl_flow <- matrix(c(0, 5, 2, 30, 0, 40,   0, 0, 35, 5, 10, 0,   0, 0, 0, 0, 25, 5,
                    0, 0, 0, 0, 5, 20,    0, 0, 0, 0, 0, 10,    0, 0, 0, 0, 0, 0), 6, byrow = TRUE,
                  dimnames = list(LETTERS[1:6], LETTERS[1:6]))


# ---------------------------------------------------------------------
# 3) SCREEN (UI)
# ---------------------------------------------------------------------
facility_layout_ui <- function(id, page) {
  ns <- NS(id)
  list_of <- function(x) paste(x, collapse = ", ")
  switch(page,
    fromto = fluidPage(
      fluidRow(
        column(7, textInput(ns("dept"), "Departments (separated by commas)", list_of(fl_dept), width = "100%")),
        column(3, numericInput(ns("unit"), "Cost per unit distance", 0.5, 0, step = 0.1)),
        column(2, numericInput(ns("top"), "Cells to highlight", 3, 0, step = 1))),
      fluidRow(
        column(6, h4("Number of trips (from row to column)"), input_grid_ui(ns("trips"))),
        column(6, h4("Distances (from row to column)"), input_grid_ui(ns("dist")))),
      h4(textOutput(ns("ft_title"))),
      p("The largest cells are highlighted. These departments should be close to each other."),
      uiOutput(ns("ft_table")),
      h4("Largest cells"),
      tableOutput(ns("ft_top"))),

    assignment = fluidPage(
      fluidRow(
        column(6, textInput(ns("machines"), "Machines (separated by commas)", list_of(fl_machines), width = "100%")),
        column(6, textInput(ns("places"), "Locations (separated by commas)", list_of(fl_places), width = "100%"))),
      h4("Cost of assigning each machine to each location"),
      p("Enter M if a machine cannot be placed at a location."),
      input_grid_ui(ns("assign")),
      h4(textOutput(ns("as_title"))),
      textOutput(ns("as_note")),
      tableOutput(ns("as_result")),
      h4("Cost matrix with the optimal assignment"),
      uiOutput(ns("as_matrix")),
      h4("Steps of the Hungarian method"),
      p("Covered rows and columns are shaded."),
      uiOutput(ns("as_steps"))),

    exchange = fluidPage(
      fluidRow(
        column(4, h4("Department centroids"), input_grid_ui(ns("centroid"))),
        column(8, h4("Flow between departments (from row to column)"), input_grid_ui(ns("flow")))),
      h4(textOutput(ns("ex_title"))),
      plotOutput(ns("ex_plot"), height = "380px"),
      h4("Iterations"),
      tableOutput(ns("ex_iter")),
      h4("Cost of every candidate exchange"),
      p("The exchange applied in each iteration is highlighted. In the last iteration no exchange reduces the cost."),
      uiOutput(ns("ex_table")),
      h4("Final centroids"),
      tableOutput(ns("ex_final")),
      p(em("Swapping two centroids is exact when the two departments have the same area; otherwise it is an estimate.")))
  )
}


# ---------------------------------------------------------------------
# 4) SERVER
# ---------------------------------------------------------------------
facility_layout_server <- function(id) {
  moduleServer(id, function(input, output, session) {
    fmt <- function(x) format(round(x, 2), big.mark = ",", trim = TRUE, scientific = FALSE)
    positive <- function(M, what) {
      validate(need(all(M >= 0), paste(what, "cannot be negative.")))
      M
    }
    set_names <- function(box) function(rows, cols) {
      updateTextInput(session, box, value = paste(rows, collapse = ", "))
    }

    # --- From-to chart --------------------------------------------------
    dept <- names_reactive(input, "dept", 2, 15, "departments")
    trips <- input_grid_server("trips", fl_trips, dept, dept, "From / to", diagonal = FALSE,
                               max_rows = 15, on_names = set_names("dept"))
    dist <- input_grid_server("dist", fl_dist, dept, dept, "From / to", diagonal = FALSE,
                              max_rows = 15, on_names = set_names("dept"))
    fromto <- reactive({
      a <- positive(trips(), "Trips")
      b <- positive(dist(), "Distances")
      req(identical(dim(a), dim(b)))
      validate(need(isTRUE(input$unit >= 0), "The cost per unit distance must be zero or more."))
      a * b * input$unit
    })
    top_cells <- reactive({
      C <- fromto()
      k <- if (isTRUE(input$top >= 1)) floor(input$top) else 0
      k <- min(k, sum(C > 0))
      if (k == 0) return(arrayInd(integer(0), dim(C)))
      limit <- sort(C, decreasing = TRUE)[k]             # ties are included
      o <- order(-C)
      arrayInd(o[C[o] >= limit - 1e-9], dim(C))
    })
    output$ft_title <- renderText(paste("Cost matrix - total cost:", fmt(sum(fromto()))))
    output$ft_table <- renderUI({
      C <- fromto()
      mark <- C < 0
      mark[top_cells()] <- TRUE
      M <- rbind(cbind(C, Total = rowSums(C)), Total = c(colSums(C), sum(C)))
      mark <- rbind(cbind(mark, FALSE), FALSE)
      shade <- row(M) == nrow(M) | col(M) == ncol(M)
      matrix_table(M, mark, shade, "From / to")
    })
    output$ft_top <- renderTable({
      k <- top_cells()
      req(nrow(k) > 0)
      C <- fromto()
      data.frame(From = rownames(C)[k[, 1]], To = colnames(C)[k[, 2]], Trips = trips()[k],
                 Distance = dist()[k], Cost = C[k], "Share of total (%)" = 100 * C[k] / sum(C),
                 check.names = FALSE)
    })

    # --- Assignment model --------------------------------------------------
    machines <- names_reactive(input, "machines", 2, 12, "machines")
    places <- names_reactive(input, "places", 2, 12, "locations")
    cells <- input_grid_server("assign", fl_assign, machines, places, "Machine", text = TRUE,
      fill = "0", max_rows = 12, on_names = function(rows, cols) {
        updateTextInput(session, "machines", value = paste(rows, collapse = ", "))
        updateTextInput(session, "places", value = paste(cols, collapse = ", "))
      })
    assignment <- reactive({
      x <- cells()
      txt <- toupper(trimws(x))
      not_allowed <- txt == "M"
      C <- suppressWarnings(matrix(as.numeric(sub(",", ".", txt, fixed = TRUE)), nrow(x), dimnames = dimnames(x)))
      validate(need(all(not_allowed | is.finite(C)), "Every cell must be a number, or M if it is not allowed."),
               need(nrow(C) <= ncol(C), paste("There are more machines than locations.",
                                              "Please add locations or remove machines.")),
               need(!all(not_allowed), "At least one pair must be allowed."))
      real <- nrow(C)
      # M is a number larger than the cost of any possible assignment
      big <- 10 * ncol(C) * (max(abs(C[!not_allowed])) + 1)
      cost <- C
      cost[not_allowed] <- big
      dummies <- ncol(C) - nrow(C)
      if (dummies > 0) {
        extra <- matrix(0, dummies, ncol(C), dimnames = list(paste("Dummy", seq_len(dummies)), NULL))
        cost <- rbind(cost, extra)
        not_allowed <- rbind(not_allowed, extra > 0)
      }
      h <- fl_hungarian(unname(cost))
      pick <- cbind(seq_len(nrow(cost)), h$assign)
      validate(need(!any(not_allowed[pick]),
                    "There is no assignment that avoids all the pairs marked with M."))
      list(cost = cost, big = big, bad = not_allowed, pick = pick, steps = h$steps, dummies = dummies,
           total = sum(cost[pick]))
    })
    # Shows very large values as M
    with_M <- function(M, big) {
      out <- M
      out[] <- fmt_each(M)
      out[M > big / 2] <- "M"
      out
    }
    fmt_each <- function(M) sapply(M, function(v) format(round(v, 2), big.mark = ",", scientific = FALSE))

    output$as_title <- renderText(paste("Optimal assignment - total cost:", fmt(assignment()$total)))
    output$as_note <- renderText({
      d <- assignment()$dummies
      if (d > 0) paste0("There are more locations than machines, so ", d,
                        " dummy machine(s) with zero cost were added. A location given to a dummy stays empty.")
    })
    output$as_result <- renderTable({
      r <- assignment()
      data.frame(Machine = rownames(r$cost), Location = colnames(r$cost)[r$pick[, 2]], Cost = r$cost[r$pick])
    })
    output$as_matrix <- renderUI({
      r <- assignment()
      mark <- r$cost < -Inf
      mark[r$pick] <- TRUE
      matrix_table(with_M(r$cost, r$big), mark, corner = "Machine")
    })
    output$as_steps <- renderUI({
      r <- assignment()
      lapply(seq_along(r$steps), function(k) {
        s <- r$steps[[k]]
        M <- s$M
        dimnames(M) <- dimnames(r$cost)
        mark <- M < -Inf
        if (k == length(r$steps)) mark[r$pick] <- TRUE
        tagList(p(strong(paste0(k, ". ", s$title))),
                matrix_table(with_M(M, r$big), mark, outer(s$row, s$col, "|"), "Machine"))
      })
    })

    # --- Pairwise exchange ----------------------------------------------------
    centroid <- input_grid_server("centroid", fl_centroid, corner = "Department", max_rows = 15)
    dept2 <- debounce(reactive(rownames(centroid())), 500)
    flow <- input_grid_server("flow", fl_flow, dept2, dept2, "From / to", diagonal = FALSE, max_rows = 15)
    exchange <- reactive({
      xy <- centroid()
      f <- positive(flow(), "Flows")
      req(nrow(xy) == nrow(f))
      c(fl_craft(unname(xy), unname(f)), list(start = xy, flow = f, name = rownames(xy)))
    })
    pair_name <- function(r) paste(r$name[r$pairs[, 1]], "-", r$name[r$pairs[, 2]])

    output$ex_title <- renderText({
      r <- exchange()
      first <- r$history[[1]]$before
      paste0("Total flow x distance: ", fmt(first), " at the start, ", fmt(r$cost), " after ",
             length(r$history) - 1, " exchange(s)",
             if (first > 0) paste0(" (", round(100 * (first - r$cost) / first, 1), "% less)"))
    })
    output$ex_plot <- renderPlot({
      r <- exchange()
      par(mfrow = c(1, 2))
      show <- function(xy, title) {
        plot(xy[, 1], xy[, 2], type = "n", xlab = "x", ylab = "y", main = title,
             xlim = extendrange(xy[, 1], f = 0.15), ylim = extendrange(xy[, 2], f = 0.2))
        W <- r$flow + t(r$flow)
        for (i in seq_len(nrow(W))) for (j in seq_len(i - 1)) if (W[i, j] > 0) {
          segments(xy[i, 1], xy[i, 2], xy[j, 1], xy[j, 2], col = "#B9C7D6", lwd = 0.5 + 7 * W[i, j] / max(W))
        }
        moved <- rowSums(abs(xy - r$start)) > 1e-9
        points(xy, pch = 22, cex = 5, bg = ifelse(moved, "#F6C9A8", "white"), col = "#2F6FB0")
        text(xy, labels = substr(r$name, 1, 8), cex = 0.9)
      }
      show(unname(r$start), "Starting layout")
      show(r$xy, "Final layout (moved departments in orange)")
    })
    output$ex_iter <- renderTable({
      r <- exchange()
      nm <- pair_name(r)
      do.call(rbind, lapply(seq_along(r$history), function(k) {
        h <- r$history[[k]]
        done <- is.na(h$best)
        data.frame(Iteration = k, "Cost before" = h$before,
                   "Best exchange" = if (done) "none (stop)" else nm[h$best],
                   "Cost after" = if (done) h$before else h$cost[h$best],
                   Saving = if (done) 0 else h$before - h$cost[h$best], check.names = FALSE)
      }))
    })
    output$ex_table <- renderUI({
      r <- exchange()
      M <- sapply(r$history, function(h) h$cost)
      M <- matrix(M, nrow(r$pairs), dimnames = list(pair_name(r), paste("Iteration", seq_along(r$history))))
      mark <- M < -Inf
      for (k in seq_along(r$history)) if (!is.na(r$history[[k]]$best)) mark[r$history[[k]]$best, k] <- TRUE
      before <- sapply(r$history, function(h) h$before)
      M <- rbind("Cost before the exchange" = before, M)
      mark <- rbind(FALSE, mark)
      matrix_table(M, mark, row(M) == 1, "Exchange")
    })
    output$ex_final <- renderTable({
      r <- exchange()
      data.frame(Department = r$name, "Start x" = r$start[, 1], "Start y" = r$start[, 2],
                 "Final x" = r$xy[, 1], "Final y" = r$xy[, 2], check.names = FALSE)
    })
  })
}
