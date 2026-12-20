ensure_output_parent <- function(path) {
  parent <- dirname(path)
  if (!dir.exists(parent) && !dir.create(parent, recursive = TRUE)) {
    stop("Cannot create output directory: ", parent, call. = FALSE)
  }
  invisible(path)
}

require_columns <- function(data, columns, description) {
  missing <- setdiff(columns, colnames(data))
  if (length(missing)) {
    stop(description, " is missing columns: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  invisible(data)
}

align_score_table <- function(table, value_column, cell_ids) {
  require_columns(table, value_column, "CytoTRACE score table")
  if (ncol(table) < 2L || colnames(table)[1L] == value_column) {
    stop("The score CSV must retain the cell identifiers in its first column.", call. = FALSE)
  }
  score_ids <- as.character(table[[1L]])
  if (anyNA(score_ids) || anyDuplicated(score_ids) || any(!nzchar(score_ids))) {
    stop("Score CSV cell identifiers must be nonempty and unique.", call. = FALSE)
  }
  positions <- match(cell_ids, score_ids)
  if (anyNA(positions)) {
    stop("Score CSV is missing cells from the target object; regenerate it with cytotrace2.R.", call. = FALSE)
  }
  values <- table[[value_column]][positions]
  names(values) <- cell_ids
  values
}

root_node_from_assignments <- function(closest_vertex, cell_ids, node_names) {
  if (!length(cell_ids)) stop("No cells match the original root cell type.", call. = FALSE)
  root_index <- as.numeric(names(which.max(table(closest_vertex[cell_ids, , drop = FALSE]))))
  if (length(root_index) != 1L || is.na(root_index) ||
      root_index < 1L || root_index > length(node_names)) {
    stop("The original root-cell rule did not identify a valid principal node.", call. = FALSE)
  }
  node_names[root_index]
}
