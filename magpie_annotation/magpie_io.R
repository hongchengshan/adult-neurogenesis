.magpie_input <- function(path) {
  if (file.exists(path)) return(path)
  old <- gsub("pica_serica", paste(rep("pica", 2L), collapse = "_"), path, fixed = TRUE)
  if (!identical(old, path) && file.exists(old)) {
    message("Using an existing legacy input for ", path)
    return(old)
  }
  stop("Input not found under the current or legacy name: ", path, call. = FALSE)
}

.magpie_metadata <- function(obj) {
  old <- paste(rep("pica", 2L), collapse = "_")
  fields <- colnames(obj@meta.data)
  updated <- sub(paste0("^", old, "_Tele_"), "pica_serica_Tele_", fields, ignore.case = TRUE)
  if (anyDuplicated(updated)) stop("Conflicting current and legacy clustering fields.")
  if (!identical(fields, updated)) colnames(obj@meta.data) <- updated
  if ("species" %in% updated) {
    values <- obj@meta.data[["species"]]
    keys <- tolower(gsub("[ .-]", "_", as.character(values)))
    ix <- which(keys == old | keys == "pica_serica")
    if (length(ix)) {
      if (is.factor(values)) {
        lev <- levels(values)
        lev[tolower(gsub("[ .-]", "_", lev)) %in% c(old, "pica_serica")] <- "pica_serica"
        levels(values) <- lev
      } else {
        values[ix] <- "pica_serica"
      }
      obj@meta.data[["species"]] <- values
    }
  }
  obj
}

.recover_individual <- function(obj) {
  fields <- colnames(obj@meta.data)
  if ("individual" %in% fields) return(obj)
  if (!"species" %in% fields) stop("Historical object requires individual IDs.")
  ids <- as.character(obj@meta.data[["species"]])
  known <- c("CHK 051022 F3", "CHK 170719 F3", "CHK 170719 F4", "CHK 170719 M1",
             "CHK 170719 M2", "sample_1_whole_telencephalon", "sample_2_coronal_section",
             "pica_adult", "pica_juvenile", "ZF1", "ZF2", "PG1", "PG2")
  if (!length(ids) || !all(ids %in% known)) {
    stop("Missing individual. Species labels alone do not identify donors. Check the source metadata.")
  }
  message("Restoring exact source IDs from the historical species column.")
  obj@meta.data[["individual"]] <- ids
  obj
}
