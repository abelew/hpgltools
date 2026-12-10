## counts.R: Functions to help deal with matrices of expression data.

#' @include 01_hpgltools.R
NULL

#' Sum the reads/gene for multiple sequencing runs of a single condition/batch.
#'
#' On occasion we have multiple technical replicates of a sequencing run.  This
#' can use a column in the experimental design to identify those replicates and
#' sum the counts into a single column in the count tables.
#'
#' Untested as of 2016-12-01, but used in a couple of projects where sequencing
#' runs got repeated.
#'
#' @param se Experiment class containing the requisite metadata and count tables.
#' @param column Column of the design matrix used to specify which samples are replicates.
#' @return Se with the concatenated counts, new design matrix, batches, conditions, etc.
#' @seealso [Biobase] [assay()] [rowData()] [colData()] [create_se()]
#' @examples
#' \dontrun{
#'  compressed <- concatenate_runs(se)
#' }
#' @export
concatenate_runs <- function(se, column = "replicate") {
  design <- colData(se)
  message("The original expressionset has ", nrow(design), " samples.")
  replicates <- levels(as.factor(design[[column]]))
  final_se <- se
  final_data <- NULL
  final_design <- NULL
  column_names <- list()
  colors <- list()
  conditions <- list()
  batches <- list()
  samplenames <- list()
  for (rep in replicates) {
    ## expression <- paste0(column, "=='", rep, "'")
    expression <- glue("{column} == '{rep}'")
    tmp_se <- subset_se(se, expression)
    tmp_data <- rowSums(assay(tmp_se))
    tmp_design <- colData(tmp_se)[1, ]
    final_data <- cbind(final_data, tmp_data)
    final_design <- rbind(final_design, tmp_design)
    column_names[[rep]] <- as.character(tmp_design[, "sampleid"])
    colors[[rep]] <- as.character(tmp_se[["colors"]][1])
    batches[[rep]] <- as.character(colData(tmp_se)[["batch"]][1])
    conditions[[rep]] <- as.character(colData(tmp_se)[["condition"]][1])
    samplenames[[rep]] <- paste(conditions[[rep]], batches[[rep]], sep = "-")
    colnames(final_data) <- column_names
  }
  metadata <- new("AnnotatedDataFrame", final_design)
  sampleNames(metadata) <- colnames(final_data)
  feature_data <- new("AnnotatedDataFrame", rowData(se))
  featureNames(feature_data) <- rownames(final_data)
  experiment <- new("ExpressionSet", assay = final_data,
                    phenoData = metadata, featureData = feature_data)
  final_se[["expressionset"]] <- experiment
  final_se[["samples"]] <- final_design
  final_se[["colors"]] <- as.character(colors)
  final_se[["samplenames"]] <- as.character(samplenames)
  message("The final expressionset has ", nrow(colData(final_se)), " samples.")
  return(final_se)
}
setGeneric("concatenate_runs")

#' Sum the reads/gene for multiple sequencing runs of a single condition/batch.
#'
#' On occasion we have multiple technical replicates of a sequencing run.  This
#' can use a column in the experimental design to identify those replicates and
#' sum the counts into a single column in the count tables.
#'
#' Untested as of 2016-12-01, but used in a couple of projects where sequencing
#' runs got repeated.
#'
#' @param se Experiment class containing the requisite metadata and count tables.
#' @param column Column of the design matrix used to specify which samples are replicates.
#' @return Se with the concatenated counts, new design matrix, batches, conditions, etc.
#' @seealso [Biobase] [assay()] [rowData()] [colData()] [create_se()]
#' @examples
#' \dontrun{
#'  compressed <- concatenate_runs(se)
#' }
#' @export
setMethod(
  "concatenate_runs", signature(se = "SummarizedExperiment", column = "character"),
  definition = function(se, column = "replicate") {
    design <- colData(se)
    message("The original SE has ", nrow(design), " samples.")
    replicates <- levels(as.factor(design[[column]]))
    final_data <- NULL
    final_design <- NULL
    column_names <- list()
    colors <- list()
    conditions <- list()
    batches <- list()
    samplenames <- list()
    for (rep in replicates) {
      idx <- design[[column]] == rep
      sub <- se[, idx]
      tmp_data <- rowSums(assay(sub))
      tmp_design <- colData(sub)[1, ]
      final_data <- cbind(final_data, tmp_data)
      final_design <- rbind(final_design, tmp_design)
      column_names[[rep]] <- as.character(tmp_design[, "sampleid"])
      colors[[rep]] <- as.character(get_colors(sub)[1])
      batches[[rep]] <- as.character(batches(sub)[1])
      conditions[[rep]] <- as.character(conditions(sub)[1])
      samplenames[[rep]] <- paste(conditions[[rep]], batches[[rep]], sep = "-")
      colnames(final_data) <- column_names
    }

    metadata <- new("AnnotatedDataFrame", as.data.frame(final_design))
    sampleNames(metadata) <- colnames(final_data)
    feature_data <- new("AnnotatedDataFrame", as.data.frame(rowData(se)))
    featureNames(feature_data) <- rownames(final_data)
    experiment <- SummarizedExperiment(assays = final_data,
                                       colData = as.data.frame(final_design),
                                       rowData = as.data.frame(rowData(se)))
    colors(experiment) <- colors
    message("The final SE has ", nrow(colData(experiment)), " samples.")
    return(experiment)
  })

#' Read a bunch of count tables and create a usable data frame from them.
#'
#' It is worth noting that this function has some logic intended for the elsayed
#' lab's data storage structure. It shouldn't interfere with other usages, but
#' it attempts to take into account different ways the data might be stored.
#'
#' Used primarily in create_se()
#' This is responsible for reading count tables given a list of filenames.  It
#' tries to take into account upper/lowercase filenames and uses data.table to
#' speed things along.
#'
#' @param ids List of experimental ids.
#' @param files List of files to read.
#' @param header Whether or not the count tables include a header row.
#' @param include_summary_rows Whether HTSeq summary rows should be included.
#' @param all.x When merging (as opposed to join), choose the x data column.
#' @param all.y When merging (as opposed to join), choose the y data column.
#' @param merge_type Choose one, merge or join.
#' @param suffix Optional suffix to add to the filenames when reading them.
#' @param tx_gene_map Dataframe which provides a mapping between
#'  transcript IDs and gene IDs.
#' @param file_type Short circuit the file format autodetection.
#' @param ignore_tx_version Pass along TRUE to tximport's parameter
#'  ignoreTxIds to alleviate the headaches associated with salmon's
#'  stupid transcript ID .x suffix.
#' @param ... More options for happy time!
#' @return Data frame of count tables.
#' @seealso [data.table] [create_se()] [tximport]
#' @examples
#' \dontrun{
#'  count_tables <- read_counts(as.character(sample_ids), as.character(count_filenames))
#' }
#' @export
read_counts <- function(ids, files, header = FALSE, include_summary_rows = FALSE,
                        all.x = TRUE, all.y = FALSE, merge_type = "merge",
                        sep = "\t", assay_rownames = NULL,
                        suffix = NULL, tx_gene_map = NULL,
                        remove_trailing_number = TRUE,
                        file_type = NULL, ignore_tx_version = TRUE, ...) {
  ## load first sample
  retlist <- list()
  ## Add an optional directory if I don't feel like specifying in the sample sheet.
  skippers <- (files == "" | files == "undef" | is.null(files) | is.na(files))
  files <- files[!skippers]
  ids <- ids[!skippers]
  skippers <- (ids == "" | ids == "undef" | is.null(ids) | is.na(ids))
  if (sum(skippers) > 0) {
    message("Checking for NULL/undefined/NA filenames resulted in skipping ",
            sum(skippers), " files.")
    files <- files[!skippers]
    ids <- ids [!skippers]
  }

  retlist[["kept_ids"]] <- ids
  retlist[["kept_files"]] <- files
  ## lower_filenames <- files
  count_table <- NULL
  for (f in seq_along(files)) {
    ## Get rid of any lurking spaces
    files[f] <- gsub(pattern = " ", replacement = "", x = files[f])
    ## Check if these are relative or absolute paths and standardize them to absolute.
    if (!grepl(pattern = "^\\/", x = files[f])) {
      files[f] <- file.path(getwd(), files[f])
    }
  }

  ## When I start using sailfish/salmon/etc, I will need to add more conditions to this
  ## and probably change it to a switch to more prettily take them into account.

  ## Likely important options:
  ## txOut: When true, do not back-convert to gene-level.
  ## Otherwise, tximport requires a tx2gene data frame with 2 columns, TXNAME and GENEID.
  ## These columns should be definition be available in my rowData annotation.
  ## Therefore, I will set the flags tx2gene and txOut accordingly.
  mesg("Reading count tables.")
  txout <- TRUE
  if (!is.null(tx_gene_map)) {
    mesg("Using the transcript to gene mapping.")
    message("In some cases, (notably salmon) the format of the IDs used by this can be tricky.
It is likely to require the transcript ID followed by a '.' and the ensembl column:
'transcript_version', which is explicitly different than the gene version column.
If this is not correctly performed, very few genes will be observed")
    txout <- FALSE
  }
  na_to_zero <- FALSE

  if (is.null(file_type)) {
    if (grepl(pattern = "kraken_.*\\.tsv", x = files[1])) {
      ## Make an explicit kraken type
      file_type <- "table"
      all.x = TRUE
      all.y = TRUE
      na_to_zero = TRUE
    } else if (grepl(pattern = "\\.tsv|\\.h5", x = files[1])) {
      file_type <- "kallisto"
    } else if (grepl(pattern = "\\.genes\\.results", x = files[1])) {
      file_type <- "rsem"
    } else if (grepl(pattern = "\\.sf", x = files[1])) {
      file_type <- "salmon"
    } else if (grepl(pattern = "fcounts\\.csv", x = files[1])) {
      file_type <- "featureCounts"
    } else if (grepl(pattern = "\\.bw\\.*.*", x = files[1])) {
      file_type = "bigwig"
    } else {
      file_type <- "table"
    }
  }

  if (file_type == "kallisto") {
    kallisto_counts <- read_counts_kallisto(files, ids, tx_gene_map = tx_gene_map,
                                            ignore_tx_version = ignore_tx_version, txout = txout)
    retlist[["count_table"]] <- kallisto_counts[["count_table"]]
    retlist[["source"]] <- kallisto_counts[["source"]]
  } else if (file_type == "rsem") {
    rsem_counts <- read_counts_rsem(files, ids, tx_gene_map = tx_gene_map,
                                    ignore_tx_version = ignore_tx_version, txout = txout)
    retlist[["count_table"]] <- rsem_counts[["count_table"]]
    retlist[["source"]] <- rsem_counts[["source"]]    
  } else if (file_type == "salmon") {
    salmon_counts <- read_counts_salmon(files, ids, tx_gene_map = tx_gene_map,
                                        ignore_tx_version = ignore_tx_version, txout = txout,
                                        remove_trailing_number = remove_trailing_number)
    retlist[["count_table"]] <- salmon_counts[["count_table"]]
    retlist[["source"]] <- salmon_counts[["source"]]        
  } else if (file_type == "featureCounts") {
    fc_counts <- read_counts_featurecounts(files, ids, header = header, sep = sep, merge_type = merge_type,
                                           all.x = all.x, all.y = all.y, na_to_zero = na_to_zero)
    retlist[["count_table"]] <- fc_counts[["count_table"]]
    retlist[["source"]] <- fc_counts[["source"]]    
  } else if (file_type == "table") {
    table_counts <- read_counts_table(files, ids, header = header, sep = sep, merge_type = merge_type,
                                      all.x = all.x, all.y = all.y, include_summary_rows = include_summary_rows)
    retlist[["count_table"]] <- table_counts[["count_table"]]
    retlist[["source"]] <- table_counts[["source"]]        
  } else if (file_type == "bigwig") {
    bw_counts <- read_counts_bigwig(files, ids, merge_type = merge_type, all.x = all.x, all.y = all.y)
    retlist[["count_table"]] <- bw_counts[["count_table"]]
    retlist[["source"]] <- bw_counts[["source"]]        
  } else {
    stop("I do not understand this count data type.")
  }

  if (!is.null(assay_rownames)) {
    message("Assay rownames is set and length: ", length(assay_rownames), ".")
    if (length(assay_rownames) == 2) {
      ## Then this is a from:to pair for a regex
      retlist[["count_table"]][["rownames"]] <- gsub(x = retlist[["count_table"]][["rownames"]],
                                                     from = assay_rownames[1], to = assay_rownames[2])
    } else if (length(assay_rownames) == nrow(retlist[["count_table"]])) {
      message("Setting rownames to the vector of assay_rownames.")
      retlist[["count_table"]][["rownames"]] <- make.names(assay_rownames, unique = TRUE)
    } else {
      stop("assay_rownames was set, but I do not know how to use it.")
    }
  }
  
  mesg("Finished reading count data, final matrix has ", nrow(count_table),
       " rows and ", ncol(count_table), " columns.")
  return(retlist)
}

read_counts_bigwig <- function(files, ids, merge_type = "merge", all.x = TRUE, all.y = FALSE) {
  retlist <- list()  
  count_df <- as.data.frame(rtracklayer::import(files[1]))
  count_df[["rownames"]] <- paste0(count_df[["seqnames"]], "_", count_df[["start"]], "_",
                                   count_df[["end"]])
  count_table <- count_df[, c("rownames", "score")]
  colnames(count_table) <- c("rownames", ids[1])
  ##tmp_count <- as.data.table(count_table)
  pre_merge <- nrow(count_table)
  ## We are going to immediately check for NA, so I think we can suppress warnings.
  count_table[, 2] <- suppressWarnings(as.numeric(count_table[, 2]))
  na_idx <- is.na(count_table[[2]])
  ## This is a bit more circuituous than I would like.
  ## I want to make sure that na_rownames does not evaluate to something
  ## annoying like 'logical(0)' which it will if there are no nas in the count
  ## table and you just ask for is.na(count_table).
  na_rownames <- ""
  if (sum(na_idx) > 0) {
    na_rownames <- count_table[na_idx, "rownames"]
  }
  keepers_idx <- count_table[["rownames"]] != na_rownames
  count_table <- count_table[keepers_idx, ]
  ##count_table <- as.data.table(count_table)
  ##count_table <- setkey(count_table, rownames)
  first_rownames <- sort(count_table[["rownames"]])
  if (class(count_table)[1] == "try-error") {
    stop("There was an error reading: ", files[1])
  }
  mesg(files[1], " contains ", length(rownames(count_table)), " rows.")
  ## iterate over and append remaining samples
  for (num in seq(from = 2, to = length(files))) {
    table <- files[num]
    if (file.exists(tolower(table))) {
      table <- tolower(table)
    }
    tmp_count <- as.data.frame(rtracklayer::import(table))
    tmp_count[["rownames"]] <- paste0(tmp_count[["seqnames"]], "_", tmp_count[["start"]], "_",
                                      tmp_count[["end"]])
    tmp_count <- tmp_count[, c("rownames", "score")]
    colnames(tmp_count) <- c("rownames", ids[num])
    ## Drop the rows with NAs before coercing to numeric.
    keepers_idx <- tmp_count[[1]] != na_rownames
    tmp_count <- tmp_count[keepers_idx, ]
    if (merge_type == "merge") {
      count_table <- merge(count_table, tmp_count, by = "rownames",
                           all.x = all.x, all.y = all.y)
    } else {
      count_table <- plyr::join(count_table, tmp_count)
    }
    ## rownames(count_table) <- count_table[, "Row.names"]
    ## count_table <- count_table[, -1, drop = FALSE]
    ## post_merge <- length(rownames(count_table))
    post_merge <- nrow(count_table)
    mesg(table, " contains ", pre_merge, " rows and merges to ", post_merge, " rows.")
  } ## End iterating over the files to read.
  na_idx <- is.na(count_table)
  count_table[na_idx] <- 0
  ## retlist[["count_table"]] <- setkey(count_table, rownames)
  retlist[["source"]] <- "bigwig"
  return(retlist)
}

read_counts_featurecounts <- function(files, ids, header = FALSE, sep = "\t", merge_type = "merge",
                                       all.x = TRUE, all.y = FALSE, na_to_zero = TRUE) {
  mesg("Reading featureCounts with read.table().")
  retlist <- list()  
  ## Use this codepath when we are working with htseq
  count_table <- try(read.table(files[1], header = header, stringsAsFactors = FALSE, skip = 2, sep = sep))
  if ("try-error" %in% class(count_table)) {
    warning("There was a problem reading: ", files[1], ".")
  }
  ## Ok, here is the thing, data.table failed me.  However, data.frame is too slow,
  ## perhaps it is time to revisit tbl_df/tibble
  count_table <- count_table[, c(1, 7)]
  colnames(count_table) <- c("rownames", ids[1])
  rownames(count_table) <- make.names(count_table[["rownames"]], unique = TRUE)
  ## We are going to immediately check for NA, so I think we can suppress warnings.
  count_table[, 2] <- suppressWarnings(as.numeric(count_table[, 2]))
  na_idx <- is.na(count_table[[2]])
  ## This is a bit more circuituous than I would like.
  ## I want to make sure that na_rownames does not evaluate to something
  ## annoying like 'logical(0)' which it will if there are no nas in the count
  ## table and you just ask for is.na(count_table).
  na_rownames <- ""
  if (sum(na_idx) > 0) {
    na_rownames <- count_table[na_idx, "rownames"]
  }
  if (isTRUE(na_to_zero)) {
    na_idx <- is.na(count_table)
    count_table[na_idx] <- 0
  }
  keepers_idx <- count_table[["rownames"]] != na_rownames
  count_table <- count_table[keepers_idx, ]
  ##count_table <- as.data.table(count_table)
  ##count_table <- setkey(count_table, rownames)
  count_table <- as.data.frame(count_table)
  first_rownames <- sort(count_table[["rownames"]])
  column_sum <- formatC(sum(count_table[[2]]), format = "e", digits = 2)
  column_sums <- c(column_sum)
  mesg(files[1], " contains ", length(rownames(count_table)), " rows, sum: ", column_sum, ".")
  ## iterate over and append remaining samples
  for (num in seq(from = 2, to = length(files))) {
    table <- files[num]
    if (file.exists(tolower(table))) {
      table <- tolower(table)
    }
    tmp_count <- try(read.table(table, header = header, skip = 2, sep = sep))
    tmp_count <- tmp_count[, c(1, 7)]
    ## Drop the rows with NAs before coercing to numeric.
    keepers_idx <- tmp_count[[1]] != na_rownames
    tmp_count <- tmp_count[keepers_idx, ]
    current_rownames <- sort(tmp_count[[1]])
    mismatched_rownames <- sum(first_rownames != current_rownames)
    if (mismatched_rownames > 0) {
      warning("The file: ", table, " has mismatched rownames.")
    }
    tmp_count[, 2] <- as.numeric(tmp_count[, 2])
    if (class(tmp_count)[1] == "try-error") {
      stop("There was an error reading: ", table)
    }
    sample_name <- ids[num]
    colnames(tmp_count) <- c("rownames", sample_name)
    ##tmp_count <- as.data.table(tmp_count)
    tmp_count <- as.data.frame(tmp_count)
    column_sum <- formatC(sum(tmp_count[[sample_name]]), format = "e", digits = 2)
    column_sums <- c(column_sums, column_sum)
    pre_merge <- nrow(tmp_count)
    if (merge_type == "merge") {
      count_table <- merge(count_table, tmp_count, by = "rownames",
                           all.x = all.x, all.y = all.y)
    } else {
      count_table <- plyr::join(count_table, tmp_count)
    }
    ## count_table <- count_table[, -1, drop = FALSE]
    ## post_merge <- length(rownames(count_table))
    post_merge <- nrow(count_table)
    mesg(table, " contains ", pre_merge, " rows, merges ", post_merge,
         " rows, sum: ", column_sum, ".")
  } ## End for loop
  rownames(count_table) <- count_table[["rownames"]]
  count_table[["rownames"]] <- NULL
  retlist[["count_table"]] <- count_table
  retlist[["source"]] <- "featureCounts"
  ##retlist[["count_table"]] <- setkey(retlist[["count_table"]], rownames)
  return(retlist)
}

read_counts_kallisto <- function(files, ids, tx_gene_map = NULL, ignore_tx_version = TRUE, txout = TRUE, remove_trailing_number = TRUE) {
  retlist <- list()
  mesg("Reading kallisto data with tximport.")
  ## This hits if we are using the kallisto outputs.
  names(files) <- ids
  if (!all(file.exists(files))) {
    warning(files)
  }
  import <- NULL
  import_scaled <- NULL
  if (is.null(tx_gene_map)) {
    warning("Check that these count column names are correct, it may be the case that \\
tximport failed and we need to set the colnames as per salmon.")
    import <- sm(tximport::tximport(files = files, type = "kallisto", txOut = txout))
    import_scaled <- sm(tximport::tximport(
      files = files, type = "kallisto",
      txOut = txout, countsFromAbundance = "lengthScaledTPM"))
  } else {
    warning("Check that these count column names are correct, \\
it may be the case that tximport failed and we need to set the colnames as per salmon.")
    import <- sm(tximport::tximport(
      files = files, type = "kallisto", tx2gene = tx_gene_map, txOut = txout))
    import_scaled <- sm(tximport::tximport(
      files = files, type = "kallisto", tx2gene = tx_gene_map,
      txOut = txout, countsFromAbundance = "lengthScaledTPM"))
  }
  ##retlist[["count_table"]] <- as.data.table(
  ##  import[["counts"]], keep.rownames = "rownames")
  retlist[["count_table"]] <- as.data.frame(import[["counts"]])
  ## retlist[["count_table"]] <- setkey(retlist[["count_table"]], rownames)
  retlist[["tximport"]] <- import
  retlist[["tximport_scaled"]] <- import_scaled
  retlist[["source"]] <- "tximport"
  return(retlist)
}

read_counts_rsem <- function(files, ids, tx_gene_map = NULL, ignore_tx_version = TRUE, txout = TRUE) {
  mesg("Reading rsem data with tximport.")
  retlist <- list()  
  names(files) <- ids
  import <- NULL
  import_scaled <- NULL
  if (is.null(tx_gene_map)) {
    warning("Check that these count column names are correct, \\
it may be the case that tximport failed and we need to set the colnames as per salmon.")
    import <- tximport::tximport(files = files, type = "rsem", txOut = txout)
    import_scaled <- tximport::tximport(files = files, type = "rsem",
                                        txOut = txout, countsFromAbundance = "lengthScaledTPM")
  } else {
    import <- tximport::tximport(files = files, type = "rsem",
                                 tx2gene = tx_gene_map, txOut = txout)
    import_scaled <- tximport::tximport(files = files, type = "rsem", tx2gene = tx_gene_map,
                                        txOut = txout, countsFromAbundance = "lengthScaledTPM")
  }
  ##retlist[["count_table"]] <- as.data.table(import[["counts"]],
  ##                                          keep.rownames = "rownames")
  retlist[["count_table"]] <- as.data.frame(import[["counts"]])
  retlist[["tximport"]] <- import
  retlist[["tximport_scaled"]] <- import_scaled
  retlist[["source"]] <- "tximport"
  return(retlist)
}

read_counts_salmon <- function(files, ids, tx_gene_map = NULL, ignore_tx_version = TRUE,
                               txout = TRUE, remove_trailing_number = TRUE) {
  mesg("Reading salmon data with tximport.")
  retlist <- list()  
  ## This hits if we are using the salmon outputs.
  names(files) <- ids
  missing_idx <- !file.exists(files)
  if (sum(missing_idx) > 0) {
    missing_files <- files[missing_idx]
    warning("Not all the files exist: ", toString(missing_files))
  }
  import <- NULL
  import_scaled <- NULL
  if (is.null(tx_gene_map)) {
    files <- as.character(files)
    import <- tximport::tximport(files = files, type = "salmon",
                                 txOut = txout, ignoreTxVersion = ignore_tx_version)
    import_scaled <- sm(tximport::tximport(
      files = files, type = "salmon",
      txOut = txout, countsFromAbundance = "lengthScaledTPM",
      ignoreTxVersion = ignore_tx_version))
  } else {
    ## Add a little test to see how well the tx_gene_map versions
    ## match those in the results from salmon.
    if (isTRUE(ignore_tx_version)) {
      message("Rewriting the transcript<->gene map to remove tx versions.")
      tx_gene_map[["novers"]] = gsub(x = tx_gene_map[["transcript"]], pattern = "^(.*)\\..*$", replacement = "\\1")
      tx_gene_map <- tx_gene_map[, c("novers", "ensembl_gene_id")]
      colnames(tx_gene_map) <- c("transcript", "gene")
    }
    import <- tximport::tximport(
      files = as.character(files), type = "salmon",
      tx2gene = tx_gene_map, txOut = txout,
      ignoreTxVersion = ignore_tx_version)
    colnames(import[["abundance"]]) <- ids
    colnames(import[["counts"]]) <- ids
    colnames(import[["length"]]) <- ids
    
    ## It appears that something in tximport recently changed which causes it to no longer
    ## put the actual sampleIDs as the colnames of its return.
    ## And, since I use the count table columns as the primary arbiter of the sample IDs
    ## when merging the sample annotations (metadata) and the counts, this does not end well.
    import_scaled <- sm(tximport::tximport(
      files = files, type = "salmon", tx2gene = tx_gene_map,
      txOut = txout, countsFromAbundance = "lengthScaledTPM",
      ignoreTxVersion = ignore_tx_version))
    colnames(import_scaled[["abundance"]]) <- ids
    colnames(import_scaled[["counts"]]) <- ids
    colnames(import_scaled[["length"]]) <- ids
  }
  ## Once again I think data.table is doing something problematic, I presume it is coming from the fact that
  ## this particular assembly has '|' characters in the protein IDs, which are what salmon keyed from.
  ##retlist[["count_table"]] <- as.data.table(
  ##  import[["counts"]], keep.rownames = "rownames")
  if (isTRUE(remove_trailing_number)) {
    ## There appears to be a problem when I do not need txout leading it to get confused and add a
    ## autoincrementing number to each ID.
    num_trailing_numbers <- grepl(x = rownames(import[["counts"]]), pattern = "\\.[[:digit:]]+$")
    if (sum(num_trailing_numbers) > 10) {
      message("There are ", sum(num_trailing_numbers), " rows with trailing numbers, removing them.")
      rownames(import[["counts"]]) <- gsub(x = rownames(import[["counts"]]), pattern = "\\.[[:digit:]]+$",
                                           replacement = "")
      rownames(import[["abundance"]]) <- gsub(x = rownames(import[["abundance"]]), pattern = "\\.[[:digit:]]+$",
                                              replacement = "")
      rownames(import[["length"]]) <- gsub(x = rownames(import[["length"]]), pattern = "\\.[[:digit:]]+$",
                                           replacement = "")
    }
  }
  
  retlist[["count_table"]] <- as.data.frame(import[["counts"]])
  colnames(retlist[["count_table"]]) <- ids
  ##retlist[["count_table"]] <- setkey(retlist[["count_table"]], rownames)
  retlist[["tximport"]] <- import
  retlist[["tximport_scaled"]] <- import_scaled
  retlist[["source"]] <- "tximport"
  return(retlist)
}

read_counts_table <- function(files, ids, header = FALSE, sep = "\t", merge_type = "merge",
                              all.x = TRUE, all.y = FALSE, include_summary_rows = FALSE) {
  retlist <- list()
  ## Use this codepath when we are working with htseq
  count_table <- read.table(files[1], header = header, stringsAsFactors = FALSE, sep = sep)
  colnames(count_table) <- c("rownames", ids[1])
  ## We are going to immediately check for NA, so I think we can suppress warnings.
  count_table[, 2] <- suppressWarnings(as.numeric(count_table[, 2]))
  na_idx <- is.na(count_table[[2]])
  ## This is a bit more circuituous than I would like.
  ## I want to make sure that na_rownames does not evaluate to something
  ## annoying like 'logical(0)' which it will if there are no nas in the count
  ## table and you just ask for is.na(count_table).
  na_rownames <- ""
  if (sum(na_idx) > 0) {
    na_rownames <- count_table[na_idx, "rownames"]
  }
  keepers_idx <- count_table[["rownames"]] != na_rownames
  count_table <- count_table[keepers_idx, ]
  count_table <- as.data.frame(count_table)
  first_rownames <- sort(count_table[["rownames"]])
  if (class(count_table)[1] == "try-error") {
    stop("There was an error reading: ", files[1])
  }
  mesg(files[1], " contains ", length(rownames(count_table)), " rows.")
  ## iterate over and append remaining samples
  for (num in seq(from = 2, to = length(files))) {
    table <- files[num]
    if (file.exists(tolower(table))) {
      table <- tolower(table)
    }
    tmp_count <- try(read.table(table, header = header))
    ## Drop the rows with NAs before coercing to numeric.
    keepers_idx <- tmp_count[[1]] != na_rownames
    tmp_count <- tmp_count[keepers_idx, ]
    current_rownames <- sort(tmp_count[[1]])
    mismatched_rownames <- sum(first_rownames != current_rownames)
    if (mismatched_rownames > 0) {
      warning("The file: ", table, " has mismatched rownames.")
    }
    tmp_count[, 2] <- as.numeric(tmp_count[, 2])
    if (class(tmp_count)[1] == "try-error") {
      stop("There was an error reading: ", table)
    }
    colnames(tmp_count) <- c("rownames", ids[num])
    ##tmp_count <- as.data.table(tmp_count)
    tmp_count <- as.data.frame(tmp_count)
    pre_merge <- nrow(tmp_count)
    if (merge_type == "merge") {
      count_table <- merge(count_table, tmp_count, by = "rownames",
                           all.x = all.x, all.y = all.y)
    } else {
      count_table <- plyr::join(count_table, tmp_count)
    }
    post_merge <- nrow(count_table)
    mesg(table, " contains ", pre_merge, " rows and merges to ", post_merge, " rows.")
  } ## End iterating over the files to read.
  ## remove summary fields added by HTSeq
  if (!isTRUE(include_summary_rows)) {
    ## Depending on what happens when the data is read in, these rows may get prefixed with 'X'
    ## In theory, only 1 of these two cases should ever be true.
    htseq_meta_rows <- c("__no_feature", "__ambiguous", "__too_low_aQual",
                         "__not_aligned", "__alignment_not_unique",
                         "X__no_feature", "X__ambiguous", "X__too_low_aQual",
                         "X__not_aligned", "X__alignment_not_unique")
    drop_rows <- count_table[["rownames"]] %in% htseq_meta_rows
    if (sum(drop_rows) > 0) {
      message("Dropping ", sum(drop_rows), " htseq summary rows.")
      count_table <- count_table[!drop_rows, ]
    }
  } ## End the difference between tximport and reading tables.
  rownames(count_table) <- count_table[["rownames"]]
  count_table[["rownames"]] <- NULL
  ## retlist[["count_table"]] <- setkey(count_table, rownames)
  retlist[["count_table"]] <- count_table      
  retlist[["source"]] <- "htseq"
  return(retlist)
}

#' I want an easy way to sum counts in eupathdb-derived data sets.
#' These have a few things which should make this relatively easy.
#' Notably: The gene IDs look like: "exon_ID-1 exon_ID-2 exon_ID-3"
#' Therefore we should be able to quickly merge these.
#'
#' @param counts Matrix/df/dt of count data.
#' @return The same data type but with the exons summed.
sum_eupath_exon_counts <- function(counts) {
  rownames(counts) <- gsub(pattern = "^exon_", replacement = "", x = rownames(counts))
  rownames(counts) <- gsub(pattern = "\\-1$", replacement = "", x = rownames(counts))
  multi_exon_idx <- grep(pattern = "\\-\\d+$", x = rownames(counts))
  for (idx in multi_exon_idx) {
    gene <- gsub(pattern = "\\-\\d+$", replacement = "", x = rownames(counts)[idx])
    exon_counts <- counts[idx, ]
    gene_counts <- counts[gene, ]
    total_counts <- gene_counts + exon_counts
    counts[gene, ] <- total_counts
  }
  counts <- counts[-multi_exon_idx, ]
  counts <- as.matrix(counts)
  return(counts)
}
