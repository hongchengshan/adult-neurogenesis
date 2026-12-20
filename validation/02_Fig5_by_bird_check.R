# Descriptive check for the author. No inference, reclassification, or edits to the source.
# Rscript check_Fig5_by_bird.R <Seurat.rds or metadata.csv> <new directory> [library column] [label column]
# For CSV, one row per nucleus with cell_id, species, celltype_final, sample, predicted.id.
# Seurat input requires SeuratObject. Use the object before cluster-size filtering.
summarize_magpie <- function(m, library_col = "sample", label_col = "predicted.id") {
  required <- c("cell_id", "species", "celltype_final", library_col, label_col)
  if (length(setdiff(required,names(m)))) {
    stop("Missing fields: ", paste(setdiff(required,names(m)),collapse=", "),
         ". Join library IDs by the original unique keys before running this check.")
  }
  keys <- tolower(gsub("[ .-]", "_", as.character(m$species)))
  m <- m[keys %in% c("pica_serica", "magpie",paste(rep("pica",2L),collapse="_")) &
         m$celltype_final %in% c("IMNs","IMN"),,drop=FALSE]
  if (!nrow(m) || anyNA(m$cell_id) || any(!nzchar(trimws(m$cell_id))) ||
      anyDuplicated(m$cell_id)) stop("Check magpie IMN selection and unique cell IDs.")
  samples <- c("LDVR","LHp","Lwulst","RDVR","RHp","RWulst","yaDVR","yaHp","yaWulst")
  expected <- c(834,787,987,562,674,1405,1552,1205,2702)
  lib <- as.character(m[[library_col]])
  k <- match(lib, samples)
  if (anyNA(k)) stop("Unexpected library IDs: ",paste(unique(lib[is.na(k)]),collapse=", "))
  qc <- data.frame(library=samples, S1f=expected, observed=tabulate(k,nbins=9))
  if (any(qc$observed!=qc$S1f)) {
    print(qc)
    stop("Counts differ from S1f. Check the object, filters and cell IDs before comparison.")
  }
  bird <- c(rep("Adult",6),rep("Subadult",3))[k]
  region <- rep(c("DVR","Hp","Wulst"),3)[k]
  if ("individual" %in% names(m)) {
    ids <- as.character(m$individual)
    mismatch <- (ids %in% "pica_adult" & bird!="Adult") |
                (ids %in% "pica_juvenile" & bird!="Subadult")
    if (any(mismatch)) stop("Inconsistent donor and library fields.")
  }
  label <- trimws(as.character(m[[label_col]]))
  label[is.na(label) | label==""] <- "(unassigned)"
  if (length(unique(label))<2L) stop("Check the label column.")
  f <- function(id, area) {
    z <- as.data.frame(table(bird=id, dissection=area, label=label),stringsAsFactors=FALSE)
    names(z)[4] <- "n"
    z$all_IMNs_in_region <- ave(z$n,z$bird,z$dissection,FUN=sum)
    z$all_IMNs_with_label <- ave(z$n,z$bird,z$label,FUN=sum)
    z$label_pct_within_region <- ifelse(z$all_IMNs_in_region>0,100*z$n/z$all_IMNs_in_region,NA)
    z$region_pct_within_label <- ifelse(z$all_IMNs_with_label>0,100*z$n/z$all_IMNs_with_label,NA)
    z$region_pct_all_IMNs <- 100*z$all_IMNs_in_region/ave(z$n,z$bird,FUN=sum)
    z
  }
  list(library_QC=qc, by_bird=f(bird,region), pooled=f(rep("Pooled",nrow(m)),region),
       by_library=f(bird,lib)[c("bird","dissection","label","n","all_IMNs_in_region","label_pct_within_region")])
}
run_check <- function(args) {
  if (length(args)<2L || length(args)>4L) stop("Arguments: input output_dir [library_col] [label_col]")
  if (file.exists(args[2])) stop("Choose a new output directory.")
  if (grepl("\\.rds$",args[1],ignore.case=TRUE)) {
    if (!requireNamespace("SeuratObject",quietly=TRUE)) stop("Install SeuratObject for RDS input.")
    obj <- readRDS(args[1])
    m <- obj[[]]
    m$cell_id <- rownames(m)
  } else m <- read.csv(args[1],check.names=FALSE,stringsAsFactors=FALSE,colClasses="character")
  res <- summarize_magpie(m, if(length(args)>=3) args[3] else "sample",
                         if(length(args)>=4) args[4] else "predicted.id")
  names(res$by_library) <- c("bird","library","label","n","all_IMNs_in_library","label_pct_within_library")
  res$by_library <- res$by_library[res$by_library$all_IMNs_in_library>0,]
  if(!dir.create(args[2],recursive=TRUE)) stop("Could not create output directory.")
  for (nm in names(res)) write.csv(res[[nm]],file.path(args[2],paste0(nm,".csv")),row.names=FALSE)
  message("Inspect the original label names and compare pooled values with Fig. 5C before interpretation.")
}
if (sys.nframe()==0L) run_check(commandArgs(trailingOnly=TRUE))
