# =====================================================================
# Helper: an editable table of input boxes, used by the Facility Layout
# and Facility Location modules.
#
#   input_grid_ui(id, label)
#   input_grid_server(id, start, rows, cols, ...)  returns a reactive matrix
#
# start : matrix with the starting values (with row and column names)
# rows  : reactive with the row names, or NULL if the user can edit the
#         row names and the number of rows inside the table
# cols  : reactive with the column names, or NULL for fixed columns
# text  : TRUE if the cells may hold text (e.g. M for "not allowed")
# diagonal : FALSE hides the diagonal of a square table (its value is 0)
# row_label: name given to new rows
# on_names : function(rows, cols) called when a file with names is loaded
# =====================================================================

# "A, B, C" -> c("A", "B", "C")
parse_names <- function(txt) {
  x <- trimws(strsplit(txt, ",")[[1]])
  make.unique(x[x != ""], sep = " ")
}

# Text box for names. The names are used shortly after typing stops.
names_reactive <- function(input, id, lo = 2, hi = 15, what = "names") {
  raw <- debounce(reactive(input[[id]]), 700)
  reactive({
    x <- parse_names(raw())
    validate(need(length(x) >= lo && length(x) <= hi,
                  paste0("Please enter ", lo, " to ", hi, " ", what, ", separated by commas.")))
    x
  })
}

input_grid_ui <- function(id, label = "Upload an Excel or csv file (optional)") {
  ns <- NS(id)
  tagList(
    tags$style(".input-grid .form-group {margin-bottom: 3px;} .input-grid td, .input-grid th {padding: 0 4px 0 0;}"),
    div(class = "input-grid", style = "overflow-x: auto;", uiOutput(ns("grid"))),
    fileInput(ns("file"), label, accept = c(".xlsx", ".xls", ".csv"))
  )
}

input_grid_server <- function(id, start, rows = NULL, cols = NULL, corner = "",
                              text = FALSE, diagonal = TRUE, fill = 0,
                              max_rows = 30, on_names = NULL, row_label = "Point") {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns
    own_names <- is.null(rows)
    # v keeps all values, also those of rows that are hidden at the moment
    st <- reactiveValues(v = unname(start), names = rownames(start), n = nrow(start), load = 0)
    shown <- reactiveVal(NULL)
    last <- list(ver = 0, load = 0)
    fixed_cols <- colnames(start)

    cell_id <- function(ver, i, j) paste("c", ver, i, j, sep = "_")

    # Writes the current boxes into v, so that edits are kept
    keep_edits <- function() {
      s <- shown()
      if (is.null(s)) return()
      for (i in seq_along(s$rows)) {
        for (j in seq_along(s$cols)) {
          x <- input[[cell_id(s$ver, i, j)]]
          if (!is.null(x)) st$v[i, j] <- if (length(x) == 0) NA else x
        }
        if (own_names) {
          x <- input[[cell_id(s$ver, i, 0)]]
          if (!is.null(x)) st$names[i] <- x
        }
      }
    }

    observeEvent(list(if (own_names) st$n else rows(), if (!is.null(cols)) cols(), st$load), {
      if (last$load == st$load) keep_edits()
      nc <- if (is.null(cols)) fixed_cols else cols()
      nr <- if (own_names) st$n else length(rows())
      v <- st$v
      if (ncol(v) < length(nc)) v <- cbind(v, matrix(fill, nrow(v), length(nc) - ncol(v)))
      if (nrow(v) < nr) {
        if (own_names) st$names <- c(st$names, paste(row_label, seq_len(nr)))[seq_len(nr)]
        v <- rbind(v, matrix(fill, nr - nrow(v), ncol(v)))
      }
      st$v <- v
      last <<- list(ver = last$ver + 1, load = st$load)
      shown(list(ver = last$ver, rows = if (own_names) st$names[seq_len(nr)] else rows(),
                 cols = nc, v = v))
    })

    output$grid <- renderUI({
      s <- shown()
      req(s)
      box <- if (text) textInput else numericInput
      tagList(
        if (own_names) numericInput(ns("n"), "Number of rows", isolate(st$n), 2, max_rows, 1, width = "120px"),
        tags$table(
          tags$tr(tags$th(corner), lapply(s$cols, tags$th)),
          lapply(seq_along(s$rows), function(i) tags$tr(
            if (own_names) tags$td(textInput(ns(cell_id(s$ver, i, 0)), NULL, s$rows[i], width = "130px"))
            else tags$th(s$rows[i]),
            lapply(seq_along(s$cols), function(j) tags$td(
              if (!diagonal && i == j) "-"
              else box(ns(cell_id(s$ver, i, j)), NULL, s$v[i, j], width = "98px")))))))
    })

    observeEvent(input$n, {
      n <- input$n
      if (isTRUE(n >= 2 && n <= max_rows && n == round(n))) st$n <- n
    })

    observeEvent(input$file, {
      x <- tryCatch(fc_read_file(input$file$datapath, input$file$name), error = function(e) NULL)
      fail <- function(msg) showNotification(msg, type = "error", duration = 10)
      if (is.null(x) || nrow(x) < 1) return(fail("The file could not be read."))
      # A table with fixed columns may come without a name column
      no_names <- own_names && is.numeric(x[[1]]) && ncol(x) == length(fixed_cols)
      has_names <- !no_names && (own_names || !is.numeric(x[[1]]))
      rn <- if (has_names) as.character(x[[1]]) else if (no_names) paste(row_label, seq_len(nrow(x))) else names(x)
      if (has_names) x <- x[-1]
      if (!has_names && !no_names && nrow(x) != ncol(x)) return(fail("The first column must hold the names."))
      if (ncol(x) < 1 || nrow(x) < 2) return(fail("The table in the file is too small."))
      if (nrow(x) > max_rows) return(fail(paste("At most", max_rows, "rows can be used.")))
      if (is.null(cols) && ncol(x) < length(fixed_cols))
        return(fail(paste("The file needs a name column and then:", paste(fixed_cols, collapse = ", "))))
      if (is.null(cols)) x <- x[seq_along(fixed_cols)]
      if (!text && !all(sapply(x, function(z) is.numeric(z) || all(is.na(z)))))
        return(fail("All cells except the names must be numbers."))
      if (!diagonal && nrow(x) != ncol(x)) return(fail("The table must have as many rows as columns."))
      v <- unname(as.matrix(as.data.frame(lapply(x, if (text) as.character else as.numeric))))
      if (!diagonal) diag(v) <- 0
      st$v <- v
      st$names <- rn
      st$n <- nrow(v)
      st$load <- st$load + 1
      clean <- function(z) gsub(",", " ", z)
      if (!is.null(on_names)) on_names(clean(rn), clean(names(x)))
    })

    reactive({
      s <- shown()
      req(s)
      M <- matrix(if (text) "" else 0, length(s$rows), length(s$cols))
      nm <- s$rows
      for (i in seq_along(s$rows)) {
        if (own_names) {
          nm[i] <- req(input[[cell_id(s$ver, i, 0)]], cancelOutput = FALSE)
        }
        for (j in seq_along(s$cols)) {
          if (!diagonal && i == j) next
          x <- input[[cell_id(s$ver, i, j)]]
          req(!is.null(x))
          M[i, j] <- if (length(x) == 0) NA else x
        }
      }
      if (!text) validate(need(all(is.finite(M)), "Please fill in every cell of the table with a number."))
      dimnames(M) <- list(make.unique(nm, sep = " "), s$cols)
      M
    })
  })
}

# Draws a matrix as an HTML table.
# highlight: logical matrix (orange cells); shade: logical matrix (grey cells)
matrix_table <- function(M, highlight = M == Inf, shade = highlight & FALSE, corner = "") {
  if (is.numeric(M)) {
    M[] <- format(round(M, 2), big.mark = ",", trim = TRUE, scientific = FALSE, drop0trailing = TRUE)
  }
  div(style = "overflow-x: auto;", tags$table(class = "table shiny-table", style = "width: auto;",
    tags$thead(tags$tr(tags$th(corner), lapply(colnames(M), tags$th, style = "text-align: right;"))),
    tags$tbody(lapply(seq_len(nrow(M)), function(i) tags$tr(tags$th(rownames(M)[i]),
      lapply(seq_len(ncol(M)), function(j) tags$td(M[i, j], style = paste0("text-align: right;",
        if (isTRUE(highlight[i, j])) "background: #F6C9A8; font-weight: bold;"
        else if (isTRUE(shade[i, j])) "background: #E3E8EE;"))))))))
}
