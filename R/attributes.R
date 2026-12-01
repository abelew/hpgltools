## attributes.R: A bunch of S4 methods to help deal with the various datastructures
## used throughout this code.

## I think I would like to have functions named
## set_xyz() and xyz() to set and get values respectively
## then set the infix set function as an alias to the set_xyz
## Thus I will be able to switch between infix pipelines and
## more traditional invocations of the various functions at will.
## If implemented completely, each attribute of note will have 3
## functions associated with it:
## get_something, set_something, and something<- where the last just
## points to some invocation of the middle.
## I would like therefore to order these functions in that order for
## each attribute in this file.

## Some notes which are relevant to April's clarification of S4 dispatch
## 1.  The generic needs to have a 'normal' function declaration
##     before the various setMethods start

## I thought I was starting to get a decent handle on S4
## and then I started getting the following error apropros of nothing:
## ! Failed to load R/zzz_attributes.R
## Caused by error in `setMethod()`:
## ! no existing definition for function ‘conditions<-’
## I my mind, the original definition of conditions<- is in BiocGenerics
## and I have an explicit import of it in 01_hpgltools.R
## Let us see what happens if I made an explicit import here
## and use the roxygen include tag.
## Trying suggestions from: https://stackoverflow.com/questions/69846121/no-definition-for-classes-from-another-package

## Also, I have a mess of color functions which need to be sorted out.
## I think I get it; when I started getting a bunch of new weirdo errors about
## missing function declarations in BiocGenerics/SummarizedExperiment/Biobase
## I had deleted the NAMESPACE file in order to regenerate it
## I think therefore that those generics were not getting loaded.

#' @include 01_hpgltools.R
#' @include expt.R
#' @include se.R
NULL

#' Generic get_annotations function calling to BiocGenerics.
#'
#' I do not think I should need to define this, I have an importFrom
#' in 01_hpgltools.R and this file includes that.
#'
#' @param object Input data structure.
#' @param ... Other options
#' @importFrom BiocGenerics annotation
annotation <- function(object, ...) {
  BiocGenerics::annotation(object, ...)
}

#' Generic set_annotations function calling to BiocGenerics.
#'
#' I do not think I should need to define this, I have an importFrom
#' in 01_hpgltools.R and this file includes that.
#'
#' @param object Input data structure.
#' @param ... Other options.
#' @param value New annotation identifier.
#' @importFrom BiocGenerics annotation
`annotation<-` <- function(object, ..., value) {
  BiocGenerics::annotation(object) <- value
  return(x)
}

#' Get the batch column from a se.
#'
#' @param object Input summarized experiment.
#' @example inst/examples/attributes_se.R
#' @export
setMethod(
  "annotation", signature(object = "SummarizedExperiment"),
  definition = function(object) {
    annotation_pkg <- mcols(object)[["annotation"]]
    return(annotation_pkg)
  })

#' Create a generic set_batches function in case I pass something unknown.
#'
#' I like to think in terms of conditions and batches.  This function
#' is intended to set the latter for a dataset.
#'
#' @param exp Input data structure.
#' @param annot Annotation package name to give to the input data structure.
#' @param ... Arguments passed along.
#' @export
set_annotation <- function(exp, annot, ...) {
  message("set_annotation was passed an object of type ", class(exp),
          " and does not know what to do with it.")
  standardGeneric("set_annotation")
  return(exp)
}
setGeneric("set_annotation")

#' Get the annotation pkg from a SummarizedExperiment
#'
#' @param exp Input SE
#' @param annot Annotation package name
#' @param ... The rest of the arguments to set_annotation()
#' @export
setMethod(
  "set_annotation", signature(exp = "SummarizedExperiment"),
  definition = function(exp, annot, ...) {
    mcols(exp)[["annotation"]] <- annot
    return(exp)
  })

## #' Add a annotation mcolumn to a se.
## #'
## #' @param object Summarized Experiment to modify.
## #' @param ... Arbitrary arguments.
## #' @param value vector of batches.
## `annotation<-` <- function(object, ..., value) {
##   BiocGenerics::annotation(object, ...) <- value
##   return(object)
## }
## setGeneric("annotation<-")

#' Ensure we have an annotation setter for SEs
#'
#' @param object Input SE
#' @param ... Other arguments.
#' @param value Character vector of annotations.
#' @export
setMethod(
  "annotation<-", signature(object = "SummarizedExperiment",
                            value = "character"),
  definition = function(object, ..., value) {
    object <- set_annotation(object, value, ...)
    return(object)
  })

#' If you mess up the NAMESPACE file, the following becomes necessary
#'
#' message("I am from SummarizedExperiment and am explicitly imported, wtf.")
#' @param x The SummarizedExperiment input
#' @param i undef
#' @param withDimnames undef
#' @param ... extra args.
#' @export
assay <- function(x, i, withDimnames = TRUE, ...) {
  SummarizedExperiment::assay(x, i, withDimnames = withDimnames, ...)
}

#' A getter to pull the assay data from an ExpressionSet.
#'
#' @param x One of my various expressionset analogs, expt,
#'  expressionSet, or summarizedExperiment.
#' @param i I am guessing a subsetter
#' @param withDimnames I do not know.
#' @param ... Extra args!
#' @export
setMethod(
  "assay", signature(x = "ExpressionSet"),
  definition = function(x, i, withDimnames = TRUE, ...) {
    Biobase::exprs(x)
  })

#' A generic assay setter with a reminder if I pass it something unknown.
#'
#' @param exp Input data structure.
#' @param value New value
#' @param ... Extra arguments.
#' @export
set_assay <- function(exp, value, ...) {
  message("This function is intended to set the expression data for a dataset.")
  message("It was passed an object of type ", class(exp),
          " and does not know what to do.")
  standardGeneric("set_assay")
}
setGeneric("set_assay")

#' Set the asay of a Summarized Experiment
#'
#' This is a shortcut so I can easily pass assay along in a pipeline.
#'
#' @param exp Input SummarizedExperiment
#' @param values New assay values.
#' @export
setMethod(
  "set_assay", signature(exp = "SummarizedExperiment"),
  definition = function(exp, values) {
    assay(exp) <- values
    return(exp)
  })

#' If you mess up the NAMESPACE file, the following becomes necessary
#'
#' message("I am from SummarizedExperiment and am explicitly imported, wtf.")
#' @param x The SummarizedExperiment input
#' @param i undef
#' @param withDimnames undef
#' @param ... extra args.
#' @param value New value.
#' @export
`assay<-` <- function(x, i, withDimnames = TRUE, ..., value) {
  SummarizedExperiment::assay(x, i, withDimnames = withDimnames, ...) <- value
  return(x)
}

#' A setter to put the assay data into an ExpressionSet.
#'
#' @param x One of my various expressionset analogs, expt,
#'  expressionSet, or summarizedExperiment.
#' @param i Subset to replace.
#' @param withDimnames I do not know, I need to look this up.
#' @param ... Extra args.
#' @param value New values for the expressionset.
#' @export
setMethod(
  "assay<-", signature(x = "ExpressionSet"),
  definition = function(x, i, withDimnames = TRUE, ..., value) {
    Biobase::exprs(x) <- value
    return(x)
  })

#' Generic get_batches function with a reminder if I pass it something new.
#'
#' @param exp Input data structure.
#' @export
batches <- function(exp) {
  message("This function is intended to extract the 'batches' from a dataset.")
  message("It was passed an object of type ", class(exp),
          " and does not know what to do.")
  standardGeneric("batches")
}
setGeneric("batches")

#' Get the batch column from a se.
#'
#' @param exp Input summarized experiment.
#' @example inst/examples/attributes_se.R
#' @export
setMethod(
  "batches", signature(exp = "SummarizedExperiment"),
  definition = function(exp) {
    batches <- colData(exp)[["batch"]]
    names(batches) <- Biobase::sampleNames(exp)
    return(batches)
  })

#' Create a generic set_batches function in case I pass something unknown.
#'
#' I like to think in terms of conditions and batches.  This function
#' is intended to set the latter for a dataset.
#'
#' @param exp Input data structure.
#' @param ... Arguments passed along.
#' @export
set_batches <- function(exp, ...) {
  message("set_batches was passed an object of type ", class(exp),
          " and does not know what to do with it.")
  standardGeneric("set_batches")
  return(exp)
}
setGeneric("set_batches")

#' Get the batches from a SummarizedExperiment
#'
#' @param exp Input SE
#' @param ... The rest of the arguments to set_se_batches()
#' @export
setMethod(
  "set_batches", signature(exp = "SummarizedExperiment"),
  definition = function(exp, ...) {
    se <- set_se_batches(exp, ...)
    return(se)
  })

#' Add a batch column to a se.
#'
#' @param se Summarized Experiment to modify.
#' @param value vector of batches.
#' @export
`batches<-` <- function(se, value) {
  se <- set_batches(se, value)
  colData(se)[["batch"]] <- value
  return(se)
}
setGeneric("batches<-")

#' If you mess up the NAMESPACE file, the following becomes necessary
#'
#' message("I am from SummarizedExperiment and am explicitly imported, wtf.")
#' @param x The SummarizedExperiment input
#' @param i undef
#' @param withDimnames undef
#' @param ... extra args.
#' @export
colData <- function(x, i, withDimnames = TRUE, ...) {
  SummarizedExperiment::colData(x, i, withDimnames = withDimnames, ...)
}

#' A getter to pull the sample data from an ExpressionSet.
#'
#' @inherit colData
#' @export
setMethod(
  "colData", signature(x = "ExpressionSet"),
  definition = function(x, i, withDimnames = TRUE, ...) {
    Biobase::pData(x)
  })

#' If you mess up the NAMESPACE file, the following becomes necessary
#'
#' message("I am from SummarizedExperiment and am explicitly imported, wtf.")
#' @param x Data structure from which to acquire column information (sample metadata).
#' @param ... Other options.
#' @param value New column data to replace the existing values.
#' @export
`colData<-` <- function(x, ..., value) {
  SummarizedExperiment::colData(x, ...) <- value
  return(x)
}

#' A setter to put the sample data into an ExpressionSet.
#'
#' @inherit colData<-
#' @export
setMethod(
  "colData<-", signature(x = "ExpressionSet"),
  definition = function(x, ..., value) {
    Biobase::pData(x) <- value
    return(x)
  })

#' A setter to put the sample data into an ExpressionSet.
#'
#' @inherit colData<-
#' @export
setMethod(
  "colData<-", signature(x = "SummarizedExperiment", value = "data.frame"),
  definition = function(x, ..., value) {
    value <- DataFrame(value)
    SummarizedExperiment::colData(x, ...) <- value
    return(x)
  })

#' While I am struggling with S4 dispatch, here is a garbage generic.
#'
#' @param exp Input
#' @param ... Other arguments
#' @export
get_colors <- function(exp, ...) {
  message("This is intended to extract colors from an object.")
  message("It was passed an object of class ", class(exp),
          " and does not know what to do with it.")
  standardGeneric("get_colors")
  return(NULL)
}
setGeneric("get_colors")

#' Get colors from a dataframe.
#'
#' @inherit get_colors
#' @export
setMethod(
  "get_colors", signature(exp = "data.frame"),
  definition = function(exp, ...) {
    arglist <- list(...)
    chosen_column <- "color"
    if (!is.null(arglist[["color_column"]])) {
      chosen_column <- arglist[["color_column"]]
    }
    if (is.null(exp[[chosen_column]])) {
      warning("This dataframe does not have information in the ", chosen_column, " returning a new df.")
      new_exp <- set_colors(exp, ...)
      return(new_exp)
    }
    exp[[chosen_column]]
  })

#' Get colors from the weirdo S4 dataframe
#'
#' @inherit get_colors
#' @export
setMethod(
  "get_colors", signature(exp = "DFrame"),
  definition = function(exp, ...) {
    recast <- as.data.frame(exp)
    get_colors(recast)
  })

#' Get colors from a SE.
#'
#' @param exp Input se
#' @param ... Arguments passed along
#' @export
setMethod(
  "get_colors", signature(exp = "SummarizedExperiment"),
  definition = function(exp, ...) {
    ## This needs to be a little bit smart and check that the subset
    ## has the correct samples in case a subset was done via []
    exp_colors <- S4Vectors::metadata(exp)[["colors"]]
    check_colors <- names(exp_colors) %in% rownames(colData(exp))
    if (sum(!check_colors) > 0) {
      message("A subset operation de-synced the colors.")
      exp_colors <- exp_colors[check_colors]
    }
    if (is.null(exp_colors)) {
      warning("This summarized experiment has no colors, setting them and returning a new instance.")
      new_exp <- set_colors(exp, ...)
      return(new_exp)
    }
    return(exp_colors)
  })

#' Alias function to get_colors()
#'
#' @inherit get_colors
#' @export
colors <- function(exp, ...) {
  get_colors(exp, ...)
}

#' Add colors to a dataset
#'
#' @param exp Object to modify
#' @param ... extra arguments.
#' @param value vector of colors
#' @export
`colors<-` <- function(exp, ..., value) {
  set_colors(exp, value, ...)
}
setGeneric("colors<-")

#' Get a list of colors by condition instead of by sample id.
#'
#' Usually we give a vector of all samples by colors.  This just
#' simplifies that to one element each.  Currently only used in
#' combine_de_tables() but I think it will have use elsewhere.
#'
#' @param exp Expression from which to gather colors.
#' @param fact Use this metadata column to set the colors.
#' @param levels When not null, colors may be set to arbitrary samples.
#' @param ... Arguments to pass along.
#' @return List of colors by condition.
#' @export
get_colors_by_condition <- function(exp, fact = "condition", levels = NULL, ...) {
  message("This function is intended to print 1 color per experimental condition.")
  message("It was passed an object of type ", class(exp),
          " and does not know what to do.")
  return(NULL)
  standardGeneric("get_colors_by_condition")
}
setGeneric("get_colors_by_condition")

#' Get a named vector of colors by condition.
#'
#' @inherit get_colors_by_condition
#' @export
setMethod(
  "get_colors_by_condition", signature(exp = "SummarizedExperiment"),
  definition = function(exp, fact = "condition", levels = NULL) {
    meta <- colData(exp)
    all_colors <- get_colors(exp)
    ## This needs to be a little bit smart and check that the subset
    ## has the correct samples in case a subset was done via []
    check_colors <- names(all_colors) %in% rownames(colData(exp))
    if (sum(!check_colors) > 0) {
      message("A subset operation de-synced the colors.")
      all_colors <- all_colors[check_colors]
    }

    interesting_fact <- as.factor(meta[[fact]])
    names(all_colors) <- rownames(colData(exp))
    color_levels <- levels(as.factor(all_colors))
    conditions_by_sample <- conditions(exp)
    condition_levels <- levels(conditions_by_sample)
    names(color_levels) <- condition_levels

    if (is.null(color_levels)) {
      condition_fact <- levels(droplevels(interesting_fact))
      colors_by_condition <- as.character(condition_fact)
      names(colors_by_condition) <- as.character(condition_fact)
    } else {
      colors_by_condition <- color_levels
    }

    all_color_vector <- as.character(all_colors)
    for (f in seq_along(colors_by_condition)) {
      element <- names(colors_by_condition[f])
      element_color <- colors_by_condition[f]
      ## See if there are more than 1 color per sample type
      choice_idx <- conditions_by_sample == element
      potential_colors <- unique(all_color_vector[choice_idx])
      if (length(potential_colors) > 1) {
        warning("Condition: ", element, " has multiple colors, chosing the first.")
        colors_by_condition[element] <- potential_colors[1]
      } else if (length(potential_colors) < 1) {
        warning("Condition: ", element, " has no color, setting it to red.")
        colors_by_condition[element] <- "#dd0000"
      }
    }
    return(colors_by_condition)
  })

#' Figure out likely colors from a dataframe.
#'
#' @inherit get_colors_by_condition
#' @export
setMethod(
  "get_colors_by_condition", signature(exp = "data.frame"),
  definition = function(exp, fact = "condition", levels = NULL) {
    all_colors <- get_colors(exp)
  })

#' Create a simple generic for setting colors in expressionsets/SEs/etc.
#'
#' @param exp Datastructure to modify.
#' @param colors Vector/List/etc to explicitly define desired colors.
#' @param color_column metadta column containing colors.
#' @param change_by Metadata column to use to define colors.
#' @param chosen_palette ColorBrewer palette used when choosing colors.
#' @param ... Args passed to the various setters.
#' @return Modified data structure.
#' @export
set_colors <- function(exp, colors = NULL, color_column = "color",
                       change_by = "condition", chosen_palette = "Dark2", ...) {
  message("This function is intended to set the colors of a dataset.")
  message("It was passed an object of type ", class(exp),
          " and does not know what to do.")
  return(exp)
}
setGeneric("set_colors")

#' Modify colors for a dataframe and character.
#'
#' @inherit set_colors
#' @export
setMethod(
  "set_colors", signature(exp = "data.frame", colors = "character"),
  definition = function(exp, colors = NULL, color_column = "color",
                        change_by = "condition", chosen_palette = "Dark2", ...) {
    num_levels <- length(levels(as.factor(exp[[change_by]])))
    if (length(colors) == nrow(exp)) {
      exp[[color_column]] <- as.factor(colors)
    } else if (length(colors) == num_levels) {
      if (is.null(names(colors))) {
        message("The colors have no names associated with them, setting them to:")
        color_names <- levels(as.factor(exp[[change_by]]))
        names(colors) <- color_names
        print(colors)
      }
      exp[[color_column]] <- "black"
      for (col in seq_along(colors)) {
        this_color <- colors[col]
        this_name <- names(colors)[col]
        element_idx <- exp[[change_by]] == this_name
        exp[element_idx, color_column] <- this_color
      }
      exp[[color_column]] <- as.factor(exp[[color_column]])
    }
    return(exp)
  })

#' I want to move the logic of these various functions to their simplest
#' accessors...
#' Thus, use this as a starting point and then create methods for
#' each of the pieces here.
#'
#' @inherit set_colors
#' @export
setMethod(
  "set_colors", signature(exp = "data.frame", colors = "factor"),
  definition = function(exp, colors = NULL, color_column = "color",
                        change_by = "condition", chosen_palette = "Dark2", ...) {
    exp[[color_column]] <- colors
    return(exp)
  })

#' Set colors when we are working with a df and list.
#'
#' @inherit set_colors
#' @export
setMethod(
  "set_colors", signature(exp = "data.frame", colors = "list"),
  definition = function(exp, colors = NULL, color_column = "color",
                        change_by = "condition", chosen_palette = "Dark2", ...) {
    sample_names <- rownames(exp)
    cond_names <- levels(as.factor(exp[[change_by]]))
    current_conds <- as.character(exp[[change_by]])
    list_names <- names(colors)
    list_len <- length(colors)
    sample_comparison <- list_names %in% sample_names
    cond_comparison <- list_names %in% cond_names
    change_by_sample <- FALSE
    change_by_condition <- FALSE

    if (sum(sample_comparison) == list_len) {
      mesg("Changing colors to match specific samples in the color list.")
      change_by_sample <- TRUE
    } else if (sum(cond_comparison) == length(cond_names)) {
      ## Change this logic slightly, rather than enforce sum(cond_comparison) == list_len,
      ## We should ensure that every element of cond_comparison is in the set of condition names.
      ## Thus rather than checking the list_len, we should check the cond_names.
      ## This change makes it possible to have more colors than observed factors in case we decide to add them.
      mesg("Changing colors to match specific conditions in the color list.")
      change_by_condition <- TRUE
    } else {
      warning("This list does not match the samples nor conditions.")
      exp <- set_colors(exp)
      return(exp)
    }

    if (is.null(exp[[change_by]])) {
      warning("There are no original colors, setting defaults.")
      exp <- set_colors(exp)
    }

    old_colors <- as.character(exp[[color_column]])
    if (length(old_colors) == 0) {
      ## In case the colors have not yet been added to the metadata.
      exp[[color_column]] <- "undefined"
      old_colors <- as.character(exp[[color_column]])
    }
    names(old_colors) <- rownames(exp)
    new_colors <- old_colors
    if (isTRUE(change_by_condition)) {
      change_conditions <- names(colors)
      for (col in seq_along(change_conditions)) {
        change_condition <- change_conditions[col]
        new_color <- colors[[col]]
        new_idx <- which(current_conds == change_condition)
        mesg("Setting: ", toString(new_idx), " to ", new_color, ".")
        new_colors[new_idx] <- new_color
      }
      exp[[color_column]] <- as.factor(new_colors)
    } else if (isTRUE(change_by_sample)) {
      change_samples <- names(colors)
      for (sam in seq_along(change_samples)) {
        change_sample <- change_samples[sam]
        new_color <- colors[change_sample]
        new_colors[change_sample] <- new_color
        exp[change_sample, change_by] <- new_colors
      }
      exp[[color_column]] <- as.factor(new_colors)
    }
    return(exp)
  })

#' Set the colors of a dataframe with no provided colors.
#'
#' @inherit set_colors
#' @export
setMethod(
  "set_colors", signature(exp = "data.frame", colors = "NULL"),
  definition = function(exp, colors = NULL,
                        change_by = "condition", chosen_palette = "Dark2", ...) {
    arglist <- list(...)
    message("Setting colors with no pre-defined colors, using the ", chosen_palette, " palette.")
    change_by <- arglist[["change_by"]]
    if (is.null(change_by)) {
      change_by <- "condition"
    }
    color_column <- arglist[["color_column"]]
    if (is.null(color_column)) {
      color_column <- "color"
    }
    condition_factor <- as.factor(exp[[change_by]])
    num_conditions <- length(levels(condition_factor))
    chosen_colors <- condition_factor
    chosen_names <- levels(chosen_colors)
    sample_colors <- sm(
      grDevices::colorRampPalette(
        RColorBrewer::brewer.pal(num_conditions, chosen_palette))(num_conditions))
    mapping <- setNames(sample_colors, unique(chosen_colors))
    chosen_colors <- mapping[chosen_colors]
    names(chosen_colors) <- rownames(exp)
    exp[[color_column]] <- chosen_colors
    return(exp)
  })

#' Change colors of a DFrame
#'
#' @inherit set_colors
#' @export
setMethod(
  "set_colors", signature(exp = "DFrame"),
  definition = function(exp, colors = NULL, color_column = "color",
                        change_by = "condition", chosen_palette = "Dark2", ...) {
    recast <- as.data.frame(exp)
    new_exp <- set_colors(recast, colors = colors, color_column = color_column,
                          change_by = change_by, chosen_palette = chosen_palette, ...)
    return(new_exp)
  })

#' Set colors for a SE.
#'
#' @inherit set_colors
#' @export
setMethod(
  "set_colors", signature(exp = "SummarizedExperiment"),
  definition = function(exp, colors = NULL, color_column = "color",
                        change_by = "condition", chosen_palette = "Dark2", ...) {
    meta <- as.data.frame(colData(exp))
    new_meta <- set_colors(meta, colors = colors, color_column = color_column,
                           change_by = change_by, chosen_palette = chosen_palette, ...)
    new_colors <- new_meta[[color_column]]
    colData(exp) <- new_meta
    metadata(exp)[["colors"]] <- new_colors
    return(exp)
  })

#' Set the colors when colors is TRUE/FALSE
#' @inherit set_colors
#' @export
setMethod(
  "set_colors", signature(exp = "SummarizedExperiment", colors = "logical"),
  definition = function(exp, colors = NULL, color_column = "color",
                        change_by = "condition", chosen_palette = "Dark2", ...) {
    meta <- as.data.frame(colData(exp))
    if (isTRUE(colors)) {
      new_meta <- set_colors(meta, colors = NULL, color_column = color_column,
                             change_by = change_by, chosen_palette = chosen_palette, ...)
      new_colors <- new_meta[[color_column]]
      colData(exp) <- new_meta
      metadata(exp)[["colors"]] <- new_colors
      return(exp)
    } else {
      return(exp)
    }
  })

#' Infix color setter for a SE.
#'
#' @param exp Input SE
#' @param ... Arguments passed along to set_colors().
#' @param value New colors
#' @export
setMethod(
  "colors<-", signature(exp = "SummarizedExperiment"),
  definition = function(exp, ...) {
    se <- set_colors(exp, ...)
    return(se)
  })

#' A setter to put the colors into a SummarizedExperiment.
#'
#' @param exp A SummarizedExperiment.
#' @param ... extra args.
#' @param value List of new colors.
#' @example inst/examples/attributes_se.R
#' @export
setMethod(
  "colors<-", signature(exp = "SummarizedExperiment"),
  definition = function(exp, ..., value) {
    S4Vectors::metadata(exp)[["colors"]] <- value
    return(exp)
  })

#' Generic condition extractor.
#'
#' @param exp Input datastructure.
#' @export
conditions <- function(exp) {
  message("This function is intended to extract the 'conditions' from a dataset.")
  message("It was passed an object of type ", class(exp),
          " and does not know what to do.")
  standardGeneric("conditions")
  return(NULL)
}
setGeneric("conditions")

#' Get the condition column from a se.
#'
#' @param exp Input summarized experiment.
#' @example inst/examples/attributes_se.R
#' @export
setMethod(
  "conditions", signature(exp = "SummarizedExperiment"),
  definition = function(exp) {
    conditions <- colData(exp)[["condition"]]
    names(conditions) <- Biobase::sampleNames(exp)
    return(conditions)
  })

#' Generic prefix condition setter.
#'
#' @param exp Input datastructure.
#' @param ... Arguments passed along to methods.
#' @export
set_conditions <- function(exp, ...) {
  message("This function is intended to set the conditions of a datastructure.")
  message("It was passed an object of type ", class(exp),
          " and does not know what to do.")
  standardGeneric("set_conditions")
  return(NULL)
}
setGeneric("set_conditions")

#' Set conditions to a se.
#'
#' @param exp Input se
#' @param fact Factor of conditions
#' @param ids Set of ids to change.
#' @param prefix Prefix of each sample name
#' @param handle_na Redefine NA as this.
#' @param drop Drop empty factor levels.
#' @param null_cell If a cell is null, what to change it to?
#' @param colors Set the colors as well?
#' @param ... Arbitrary arguments.
#' @export
setMethod(
  "set_conditions", signature(exp = "SummarizedExperiment"),
  definition = function(exp, fact = NULL, ids = NULL, prefix = NULL, handle_na = "unknown",
                        drop = TRUE, null_cell = "null", colors = TRUE, ...) {
    arglist <- list(...)
    if (!is.null(arglist[["factor"]])) {
      warning("I probably should change this argument to factor, but it is 'fact'.")
      fact <- arglist[["factor"]]
    }
    se <- exp
    original_conditions <- colData(se)[["condition"]]
    original_length <- length(original_conditions)
    new_se <- se  ## Explicitly copying se to new_se
    ## because when I run this as a function call() it seems to be not properly setting
    ## the conditions and I do not know why.
    fact_name <- "condition"
    if (!is.null(ids)) {
      ## Change specific id(s) to given condition(s).
      mesg("Setting condition for ids ", toString(ids), " to ", fact, ".")
      old_pdata <- colData(se)
      old_cond <- as.character(old_pdata[["condition"]])
      names(old_cond) <- rownames(old_pdata)
      new_cond <- old_cond
      new_cond[ids] <- fact
      new_pdata <- old_pdata
      new_pdata[["condition"]] <- new_cond
      colData(new_se) <- new_pdata
    } else if (length(fact) == 1) {
      fact_name <- fact
      ## Assume it is a column in the design
      if (fact %in% colnames(colData(se))) {
        new_fact <- colData(se)[[fact]]
        null_ids <- is.na(new_fact) | is.null(new_fact)
        ## Only do this if there are some null entries.
        if (sum(null_ids) > 0) {
          new_fact[null_ids] <- null_cell
        }
        if (!is.null(prefix)) {
          new_fact <- paste0(prefix, new_fact)
        }
        colData(new_se)[["condition"]] <- new_fact
        ## new_se[["design"]][["condition"]] <- new_fact
      } else {
        stop("The provided factor is not in the design matrix.")
      }
    } else if (length(fact) != original_length) {
      stop("The new factor of conditions is not the same length as the original.")
    } else {
      colData(new_se)[["condition"]] <- fact
      ## new_se[["design"]][["condition"]] <- fact
    }

    if (!is.null(handle_na)) {
      fact <- colData(new_se)[["condition"]]
      na_idx <- is.na(fact)
      if (sum(na_idx) > 0) {
        fact[na_idx] <- handle_na
      }
      na_idx <- is.null(fact)
      if (sum(na_idx) > 0) {
        fact[na_idx] <- handle_na
      }
      colData(new_se)[["condition"]] <- fact
    }

    message("The numbers of samples by condition are: ")
    if (isTRUE(drop)) {
      colData(new_se)[["condition"]] <- droplevels(as.factor(colData(new_se)[["condition"]]))
    } else {
      colData(new_se)[["condition"]] <- as.factor(colData(new_se)[["condition"]])
    }
    print(table(colData(new_se)[["condition"]]))
    condition_states <- levels(as.factor(colData(new_se)[["condition"]]))
    if (class(colors)[1] == "list") {
      ## A list of colors may either be a color_choices list or
      ## a hash of states->color which could/should be a named vector.
      color_state_names <- names(colors)
      found_colors <- sum(color_state_names %in% condition_states)
      found_names <- sum(fact_name %in% color_state_names)
      ## In this first instance, the choices should be in this element.
      if (found_names > 0) {
        mesg("The colors appear to be a list delineated by state name.")
        colors <- colors[[fact]]
      } else if (found_colors > 0) {
        mesg("The colors appear to be a single list delineated by condition.")
      } else {
        message("A list of colors was provided, but element ", fact,
                " is not in it; using defaults")
        colors <- NULL
      }
    }
    new_se <- set_colors(new_se, colors = colors, change_by = fact_name)
    return(new_se)
  })

#' The infix version of set_conditions.
#'
#' @param exp Input data structure
#' @param ... Other args passed along to set_conditions()
#' @param value new values
#' @export
`conditions<-` <- function(exp, ..., value) {
  message("This function is intended to set the conditions factor of a dataset.")
  message("It was passed an object of type ", class(exp),
          " and does not know what to do.")
  standardGeneric("conditions<-")
  return(NULL)
}
setGeneric("conditions<-")

#' Get the condition column from a se.
#'
#' @param exp Input summarized experiment.
#' @param ... Arguments passed to set_conditions.
#' @param value The new value (currently in ... I think)
#' @example inst/examples/attributes_se.R
#' @export
setMethod(
  "conditions<-", signature(exp = "SummarizedExperiment"),
  definition = function(exp, ...) {
    se <- set_conditions(exp, ...)
    return(se)
  })

#' Extract library sizes.
#'
#' @param x input
#' @example inst/examples/attributes_se.R
#' @export
libsize <- function(x) {
  message("libsize() extracts the relative sizes of every sample in an experiment.")
}
setGeneric("libsize")

#' Setter for library sizes.
#'
#' @param x Starting data
#' @param ... extra args.
#' @param value New library sizes
#' @export
`libsize<-` <- function(x, ..., value) {
  message("On occasion one might wish to set the relative sizes of samples in an experiment.")
  return(x)
}
setGeneric("libsize<-")

#' Remove/keep specifically named genes from a data structure.
#'
#' I find subsetting weirdly confusing.  Hopefully this function will allow one
#' to include/exclude specific genes/families based on string comparisons.
#'
#' @param input Data structure to filter.
#' @param invert The default is to remove the genes with the semantic strings.
#'  Keep them when inverted.
#' @param topn Take the topn most abundant genes rather than a text based heuristic.
#' @param semantic Character list of strings to search for in the annotation
#'  data.
#' @param semantic_column Column in the annotations to search.
#' @return A presumably smaller expt.
#' @seealso [Biobase]
#' @export
semantic_filter <- function(input, invert = FALSE, topn = NULL,
                            semantic = c("mucin", "sialidase", "RHS", "MASP", "DGF", "GP63"),
                            semantic_column = "description") {
  mtrx <- assay(input)
  annots <- as.data.frame(rowData(input))
  if (isTRUE(invert)) {
    new_annots <- data.frame()
    new_mtrx <- data.frame()
  } else {
    new_annots <- annots
    new_mtrx <- mtrx
  }
  start_rows <- nrow(mtrx)
  if (semantic_column == "rownames") {
    annot_strings <- rownames(annots)
  } else {
    annot_strings <- annots[[semantic_column]]
  }
  if (is.null(annot_strings)) {
    stop("The column ", semantic_column, " does not appear in the annotations.")
  }

  type = "kept"
  if (is.null(topn)) {
    for (string in semantic) {
      idx <- NULL
      if (isTRUE(invert)) {
        ## Keep the rows which match the ~7 strings above.
        ## For these, we will re-grep the full table each time and just add the matches.
        type <- "kept"
        idx <- grepl(pattern = string, x = annot_strings)
        message("Hit ", sum(idx), " genes for term ", string, ".")
        ## Then, after grepping, just append the matched rows to the new annotations and matrix.
        tmp_annots <- annots[idx, ]
        tmp_mtrx <- mtrx[idx, ]
        new_annots <- rbind(new_annots, tmp_annots)
        new_mtrx <- rbind(new_mtrx, tmp_mtrx)
      } else {
        type <- "removed"
        ## In the case of removals, I need to only grep what is left after each iteration.
        if (semantic_column == "rownames") {
          idx <- grepl(pattern = string, x = rownames(new_annots))
        } else {
          idx <- grepl(pattern = string, x = new_annots[, semantic_column])
        }
        mesg("Hit ", sum(idx), " genes for term ", string, ".")
        idx <- ! idx
        ## So, we take the index of stuff to keep, and just subset on that index.
        new_annots <- new_annots[idx, ]
        new_mtrx <- new_mtrx[idx, ]
      }
    } ## End for loop
    end_rows <- nrow(new_mtrx)
    lost_rows <- start_rows - end_rows
    message("semantic_filter(): ", type, ", ", lost_rows, " genes.")
  } else {
    ## Instead of a string based sematic filter, take the topn most abundant
    medians <- rowMedians(mtrx)
    new_order <- order(medians, decreasing = TRUE)
    reordered <- mtrx[new_order, ]
    subset <- rownames(head(reordered, n = topn))
    new_annots <- annots[subset, ]
  }

  keepers <- rownames(new_annots)
  new_data <- input[keepers, ]
  return(new_data)
}
setGeneric("semantic_filter")

#' Set the batches for a summarized experiment.
#'
#' @param se Input se
#' @param fact factor of new batches
#' @param ids specific IDs to change
#' @param handle_na Fill NA values with this.
#' @param drop Drop levels with no elements?
#' @export
set_se_batches <- function(se, fact, ids = NULL, handle_na = "unknown", drop = TRUE) {
  original_batches <- colData(se)[["batch"]]
  original_length <- length(original_batches)
  if (length(fact) == 1) {
    ## Assume it is a column in the design
    if (fact %in% colnames(colData(se))) {
      fact <- colData(se)[[fact]]
    } else {
      stop("The provided factor is not in the design matrix.")
    }
  }
  if (length(fact) != original_length) {
    stop("The new factor of batches is not the same length as the original.")
  }
  if (!is.null(handle_na)) {
    na_idx <- is.na(fact)
    if (sum(na_idx) > 0) {
      fact[na_idx] <- handle_na
    }
    na_idx <- is.null(fact)
    if (sum(na_idx) > 0) {
      fact[na_idx] <- handle_na
    }
  }
  fact <- as.factor(fact)
  if (isTRUE(drop)) {
    fact <- droplevels(fact)
  }
  colData(se)[["batch"]] <- fact

  message("The number of samples by batch are: ")
  print(table(colData(se)[["batch"]]))
  return(se)
}

## I think this can be deleted now!  Yay dropping bad code
## #' Set the colors of a summarized experiment.
## #'
## #' @param se Input se
## #' @param colors Set of colors to add.
## #' @param chosen_palette If colors is TRUE, use this palette to set colors.
## #' @param change_by Use this factor to set the colors.
## #' @export
## set_se_colors <- function(se, colors = TRUE,
##                           chosen_palette = "Dark2", change_by = "condition") {
##   condition_factor <- as.factor(colData(se)[[change_by]])
##
##   ## Since I already have logic for named characters, just convert a list to one...
##   if ("list" %in% class(colors)) {
##     new_colors <- as.character(colors)
##     names(new_colors) <- names(colors)
##     colors <- new_colors
##   }
##
##   num_conditions <- length(levels(condition_factor))
##   ## chosen_colors <- se[["conditions"]]
##   chosen_colors <- condition_factor
##   chosen_names <- names(chosen_colors)
##   sample_colors <- NULL
##   if (is.null(colors) || isTRUE(colors)) {
##     sample_colors <- sm(
##       grDevices::colorRampPalette(
##         RColorBrewer::brewer.pal(num_conditions, chosen_palette))(num_conditions))
##     mapping <- setNames(sample_colors, unique(chosen_colors))
##     chosen_colors <- mapping[chosen_colors]
##     names(chosen_colors) <- rownames(colData(se))
##   } else if (class(colors) == "factor") {
##     if (change_by == "condition") {
##       mesg("The new colors are a factor, changing according to condition.")
##       ## In this case, we have every color accounted for in the set of conditions.
##       colors_allocated <- names(colors) %in% levels(colData(se)[["condition"]])
##       if (sum(colors_allocated) < length(colors)) {
##         missing_colors <- colors[!colors_allocated]
##         stop("Colors for the following categories are not being used: ",
##              toString(names(missing_colors)), ".")
##       }
##       possible_conditions <- levels(colData(se)[["condition"]])
##       conditions_allocated <- possible_conditions %in% names(colors)
##       if (sum(conditions_allocated) < length(possible_conditions)) {
##         missing_conditions <- possible_conditions[!conditions_allocated]
##         missing_samples <- c()
##         for (cond in missing_conditions) {
##           missing_by_condition <- colData(se)[["condition"]] == cond
##           missing_samples_by_cond <- rownames(colData(se))[missing_by_condition]
##           missing_samples <- c(missing_samples, missing_samples_by_cond)
##         }
##         warning("Some conditions do not have a color: ", missing_conditions, ".")
##         warning("These samples are: ", missing_samples, ".")
##       }
##       mapping <- colors
##       chosen_colors <- mapping[as.character(chosen_colors)]
##       names(chosen_colors) <- chosen_names
##     } else if (change_by == "sample") {
##       mesg("The new colors are a factor, changing according to sampleID.")
##       ## This is changing them by sample id.
##       ## In this instance, we are changing specific colors to the provided colors.
##       chosen_colors <- se[["colors"]]
##       for (snum in seq_along(names(colors))) {
##         sampleid <- names(colors)[snum]
##         sample_color <- colors[[snum]]
##         chosen_colors[[sampleid]] <- sample_color
##       }
##     }
##     chosen_idx <- complete.cases(chosen_colors)
##     chosen_colors <- chosen_colors[chosen_idx]
##   } else if (class(colors) == "character") {
##     if (is.null(names(colors))) {
##       names(colors) <- levels(as.factor(se[["conditions"]]))
##     }
##     if (change_by == "condition") {
##       mesg("The new colors are a character, changing according to condition.")
##       ## In this case, we have every color accounted for in the set of conditions.
##       mapping <- colors
##       pd_factor <- as.factor(colData(se)[["condition"]])
##       possible_conditions <- levels(pd_factor)
##       colors_allocated <- names(colors) %in% possible_conditions
##       if (sum(colors_allocated) < length(colors)) {
##         missing_colors <- colors[!colors_allocated]
##         warning("Colors for the following categories are not being used: ",
##                 toString(names(missing_colors)), ".")
##       }
##       conditions_allocated <- possible_conditions %in% names(colors)
##       if (sum(conditions_allocated) < length(possible_conditions)) {
##         missing_conditions <- possible_conditions[!conditions_allocated]
##         missing_samples <- c()
##         for (cond in missing_conditions) {
##           missing_by_condition <- colData(se)[["condition"]] == cond
##           missing_samples_by_cond <- rownames(colData(se))[missing_by_condition]
##           missing_samples <- c(missing_samples, missing_samples_by_cond)
##        }
##        warning("Some conditions do not have a color: ", missing_conditions, ".")
##        warning("These samples are: ", missing_samples, ".")
##      }
##      chosen_colors <- mapping[as.character(chosen_colors)]
##      names(chosen_colors) <- chosen_names
##    } else if (change_by == "sample") {
##      mesg("The new colors are a character, changing according to sampleID.")
##       ## This is changing them by sample id.
##       ## In this instance, we are changing specific colors to the provided colors.
##       chosen_colors <- metadata(se)[["colors"]]
##       for (snum in seq_along(names(colors))) {
##         sampleid <- names(colors)[snum]
##         sample_color <- colors[[snum]]
##         chosen_colors[[sampleid]] <- sample_color
##       }
##     }
##     chosen_idx <- complete.cases(chosen_colors)
##     chosen_colors <- chosen_colors[chosen_idx]
##   } else if (class(colors) == "list") {
##     if (change_by == "condition") {
##       mesg("The new colors are a list, changing according to condition.")
##       ## In this case, we have every color accounted for in the set of conditions.
##       mapping <- as.character(colors)
##       names(mapping) <- names(colors)
##       chosen_colors <- mapping[chosen_colors]
##     } else if (change_by == "sample") {
##       mesg("The new colors are a list, changing according to sampleID.")
##       ## This is changing them by sample id.
##       ## In this instance, we are changing specific colors to the provided colors.
##       chosen_colors <- se[["colors"]]
##       for (snum in seq_along(names(colors))) {
##         sampleid <- names(colors)[snum]
##         sample_color <- colors[[snum]]
##         chosen_colors[[sampleid]] <- sample_color
##         ## Set the condition for the changed samples to something unique.
##         original_condition <- colData(se)[sampleid, "condition"]
##         changed_condition <- glue("{original_condition}{snum}")
##         ## se[["design"]][sampleid, "condition"] <- changed_condition
##         tmp_pdata <- colData(se)
##         old_levels <- levels(tmp_pdata[["condition"]])
##         new_levels <- c(old_levels, changed_condition)
##         levels(tmp_pdata[["condition"]]) <- new_levels
##         tmp_pdata[sampleid, "condition"] <- changed_condition
##         colData(se) <- tmp_pdata
##       }
##     }
##     chosen_idx <- complete.cases(chosen_colors)
##     chosen_colors <- chosen_colors[chosen_idx]
##   } else if (is.null(colors)) {
##     mesg("Setting colors according to a color ramp.")
##     colors <- sm(
##       grDevices::colorRampPalette(
##         RColorBrewer::brewer.pal(num_conditions, chosen_palette))(num_conditions))
##     ## Check that all conditions are named in the color list:
##     mapping <- setNames(colors, unique(chosen_colors))
##     chosen_colors <- mapping[chosen_colors]
##   } else {
##     warning("Number of colors provided does not match the number of conditions nor samples.")
##     warning("Unsure of what to do, so choosing colors with RColorBrewer.")
##     sample_colors <- suppressWarnings(
##       grDevices::colorRampPalette(
##         RColorBrewer::brewer.pal(num_conditions, chosen_palette))(num_conditions))
##     mapping <- setNames(sample_colors, unique(chosen_colors))
##     chosen_colors <- mapping[chosen_colors]
##   }
##
##   ## Catchall in case I forgot to set the names before now.
##   names(chosen_colors) <- rownames(colData(se))
##   metadata(se)[["colors"]] <- chosen_colors
##   return(se)
## }

#' Set arbitrary experimental design factors.
#'
#' I do not use this function very often, perhaps just remove it.
#'
#' @param se Input datastructure
#' @param condition condition factor
#' @param batch batch factor
#' @param ids Set of ids to change
#' @param table Optionally change gene annotations
#' @param class Set the column(s) to this class
#' @param columns columns to change
#' @param ... Extra args to pass along.
#' @export
set_factors <- function(se, condition = NULL, batch = NULL, ids = NULL,
                        table = "metadata", class = "factor",
                        columns = NULL, ...) {
  if (!is.null(condition)) {
    se <- set_conditions(se, fact = condition, ...)
  }
  if (!is.null(batch)) {
    se <- set_batches(se, fact = batch, ...)
  }
  fd <- rowData(se)
  pd <- colData(se)
  if (!is.null(columns)) {
    if (is.null(class)) {
      stop("If columns is set, then this assumes you want to set those columns to a given class.")
    }
    meta_columns <- colnames(pd)
    for (col in columns) {
      if (! col %in% meta_columns) {
        warning("The column: ", col, " is not in the metadata, skipping it.")
        next
      }
      mesg("Setting ", col, " to type ", class, ".")
      if (class == "factor") {
        if (table == "metadata") {
          pd[[col]] <- as.factor(pd[[col]])
        } else {
          fd[[col]] <- as.factor(fd[[col]])
        }
      } else if (class == "character") {
        if (table == "metadata") {
          pd[[col]] <- as.character(pd[[col]])
        } else {
          fd[[col]] <- as.character(fd[[col]])
        }
      } else if (class == "numeric") {
        if (table == "metadata") {
          pd[[col]] <- as.numeric(pd[[col]])
        } else {
          fd[[col]] <- as.numeric(fd[[col]])
        }
      } else {
        stop("I do not know this class.")
      }
    }
  }
  colData(se) <- pd
  rowData(se) <- fd
  return(se)
}
setGeneric("set_factors")

#' Generic function to change gene names of a datastructure
#'
#' @param exp Input datastructure
#' @param ... Extra arguments passed along.
#' @export
set_genenames <- function(exp, ...) {
  message("This function is intended to set the gene IDs of a datastructure.")
  message("It was passed an object of type ", class(exp),
          " and does not know what to do.")
  standardGeneric("set_genenames")
  return(NULL)
}
setGeneric("set_genenames")

#' Set the genenames of a SE
#'
#' @param exp Input se
#' @param ids IDs to change
#' @param column Use this annotation column.
#' @param ... Extra args passed along.
#' @export
setMethod(
  "set_genenames", signature(exp = "SummarizedExperiment"),
  definition = function(exp, ids = NULL, column = NULL, ...) {
    se <- exp
    if (is.null(column) && is.null(ids)) {
      stop("Nothing was provided to change the IDs.")
    } else if (is.null(column)) {
      rownames(se) <- ids
    } else if (is.null(ids)) {
      new_ids <- make.names(rowData(se)[[column]], unique = TRUE)
      rownames(se) <- new_ids
    } else {
      message("Both a set of IDs and a column was provided, I am going to use the IDs.")
      rownames(se) <- ids
    }
    return(se)
  })

#' Get the state of the data in a se.
#'
#' @param input Experiment containing the state.
state <- function(input) {
  message("I am responsible for getting state from input data.")
}
setGeneric("state")

#' Set the state of the data in a se.
#'
#' @param input Experiment requiring a state update.
#' @param value New state!
`state<-` <- function(input, value) {
  message("I am responsible for setting the state of input.")
  return(input)
}
setGeneric("state<-")

#' Print a string describing what happened to this data.
#'
#' Sometimes it is nice to have a string like: log2(cpm(data)) describing what
#' happened to the data.
#'
#' @param exp The input data.
#' @param transform How was it transformed?
#' @param convert How was it converted?
#' @param norm How was it normalized?
#' @param filter How was it filtered?
#' @param batch How was it batch-corrected?
#' @param impute Was the data imputed?
#' @return An expression describing what has been done to this data.
#' @seealso [create_expt()] [normalize()]
#' @export
what_happened <- function(exp = NULL, transform = "raw", convert = "raw",
                          norm = "raw", filter = "raw", batch = "raw",
                          impute = "raw") {
  if (is.null(transform)) {
    transform <- "raw"
  }
  if (is.null(batch)) {
    batch <- "raw"
  }
  if (is.null(convert)) {
    convert <- "raw"
  }
  if (is.null(norm)) {
    norm <- "raw"
  }
  if (is.null(filter)) {
    filter <- "raw"
  }
  if (is.null(impute)) {
    impute <- "raw"
  }

  if (!is.null(exp)) {
    current <- state(exp)
    if (!is.null(current[["transform"]])) {
      transform <- current[["transform"]]
    }
    if (!is.null(current[["batch"]])) {
      batch <- current[["batch"]]
    }
    if (!is.null(current[["conversion"]])) {
      convert <- current[["conversion"]]
    }
    if (!is.null(current[["normalization"]])) {
      norm <- current[["normalization"]]
    }
    if (!is.null(current[["impute"]])) {
      norm <- current[["impute"]]
    }
    if (!is.null(current[["filter"]])) {
      filter <- current[["filter"]]
    }
  }
  ## Short circuit if nothing was done.
  if (transform == "raw" && batch == "raw" &&
        convert == "raw" && norm == "raw" &&
        filter == "raw") {
    what <- "raw(data)"
    return(what)
  }

  what <- ""
  if (impute != "raw") {
    what <- glue("{what}{impute}(")
  }
  if (transform != "raw") {
    what <- glue("{what}{transform}(")
  }
  if (batch != "raw") {
    if (isTRUE(batch)) {
      what <- glue("{what}batch-correct(")
    } else {
      what <- glue("{what}{batch}(")
    }
  }
  if (convert != "raw") {
    what <- glue("{what}{convert}(")
  }
  if (norm != "raw") {
    what <- glue("{what}{norm}(")
  }
  if (filter != "raw") {
    what <- glue("{what}{filter}(")
  }
  what <- glue("{what}data")
  if (transform != "raw") {
    what <- glue("{what})")
  }
  if (batch != "raw") {
    what <- glue("{what})")
  }
  if (convert != "raw") {
    what <- glue("{what})")
  }
  if (norm != "raw") {
    what <- glue("{what})")
  }
  if (filter != "raw") {
    what <- glue("{what})")
  }
  return(what)
}

#' If you mess up the NAMESPACE file, the following becomes necessary
#'
#' message("I am from Biobase and am explicitly imported, wtf.")
#' @param object Input object
#' @export
exprs <- function(object) {
  Biobase::exprs(object)
}

#' A getter to pull the expression data from a SummarizedExperiment.
#'
#' @param object A SummarizedExperiment.
#' @export
setMethod(
  "exprs", signature(object = "SummarizedExperiment"),
  definition = function(object) {
    SummarizedExperiment::assay(object)
  })

#' If you mess up the NAMESPACE file, the following becomes necessary
#'
#' message("I am from Biobase and am explicitly imported, wtf.")
#' @param object Input object
#' @param value new value
#' @export
`exprs<-` <- function(object, value) {
  message("I am from Biobase and am explicitly imported, wtf.")
  object <- Biobase::exprs(object, value)
  return(object)
}
setGeneric("exprs<-")

#' A setter to put the expression data into an expt.
#'
#' @param object ExpressionSet to modify.
#' @param value New expression data.
#' @export
setMethod(
  "exprs<-", signature(object = "ExpressionSet", value = "data.frame"),
  definition = function(object, value) {
    testthat::expect_equal(colnames(Biobase::exprs(object)),
                           colnames(value))
    object <- as.matrix(Biobase::exprs(value))
    Biobase::exprs(object) <- value
    return(object)
  })

#' A setter to put the expression data to a SummarizedExperiment.
#'
#' @param object A SummarizedExperiment.
#' @param value New expression data.
#' @export
setMethod(
  "exprs<-", signature(object = "SummarizedExperiment"),
  definition = function(object, value) {
    testthat::expect_equal(colnames(Biobase::exprs(object)),
                           colnames(value))
    if (class(value)[1] == "data.frame") {
      value <- as.matrix(value)
    }
    SummarizedExperiment::assay(object) <- value
    return(object)
  })

#' If you mess up the NAMESPACE file, the following becomes necessary
#'
#' message("I am from Biobase and am explicitly imported, wtf.")
#' @param object Input object
#' @export
fData <- function(object) {
  Biobase::fData(object)
}

#' A getter to pull the gene annotation data from a SummarizedExperiment.
#'
#' @param object A SummarizedExperiment.
#' @export
setMethod(
  "fData", signature(object = "SummarizedExperiment"),
  definition = function(object) {
    SummarizedExperiment::rowData(object)
  })

#' If you mess up the NAMESPACE file, the following becomes necessary
#'
#' message("I am from Biobase and am explicitly imported, wtf.")
#' @param object Input object
#' @param value new value
#' @export
`fData<-` <- function(object, value) {
  Biobase::fData(object) <- value
  return(object)
}

#' A setter to put the gene annotation data into a SummarizedExperiment.
#'
#' @param object A SummarizedExperiment.
#' @param value New annotations for the se.
#' @export
setMethod(
  "fData<-", signature(object = "SummarizedExperiment"),
  definition = function(object, value) {
    testthat::expect_equal(rownames(Biobase::fData(object)),
                           rownames(value))
    SummarizedExperiment::rowData(object) <- value
    return(object)
  })

#' Get the library sizes of a summarized experiment.
#'
#' @param x a summarized experiment.
#' @export
setMethod(
  "libsize", signature(x = "SummarizedExperiment"),
  definition = function(x) {
    meta <- S4Vectors::metadata(x)
    meta[["libsize"]]
  })

#' Setter for library sizes in a se.
#'
#' @param x se to add library sizes
#' @param ... extra args
#' @param value new library sizes
#' @export
setMethod(
  "libsize<-", signature(x = "SummarizedExperiment", value = "ANY"),
  definition = function(x, ..., value) {
    meta <- S4Vectors::metadata(x)
    meta[["libsize"]] <- vector
    S4Vectors::metadata(x) <- meta
    return(x)
  })

libsize_factor <- function(object) {
  libsizes <- libsize(object)
  max_libsize <- max(libsizes)
  norm_factor <- libsizes / max_libsize
  names(norm_factor) <- Biobase::sampleNames(object)
  return(norm_factor)
}

#' If you mess up the NAMESPACE file, the following becomes necessary
#'
#' message("I am from Biobase and am explicitly imported, wtf.")
#' @param object Input object
#' @export
notes <- function(object) {
  Biobase::notes(object)
}
setGeneric("notes")

#' If you mess up the NAMESPACE file, the following becomes necessary
#'
#' message("I am from Biobase and am explicitly imported, wtf.")
#' @param object Input object
#' @export
pData <- function(object) {
  Biobase::pData(object)
}

#' A getter to pull the experimental metadata from a SummarizedExperiment.
#'
#' This is essentially synonymous with colData, except I cannot seem
#' to remember that function when I am working; so I just added
#' another signature to pData.
#'
#' @param object An expt.
#' @export
setMethod(
  "pData", signature(object = "SummarizedExperiment"),
  definition = function(object) {
    SummarizedExperiment::colData(object)
  })

#' If you mess up the NAMESPACE file, the following becomes necessary
#'
#' message("I am from Biobase and am explicitly imported, wtf.")
#' @param object Input object
#' @param value new value
#' @export
`pData<-` <- function(object, value) {
  message("I am from Biobase and am explicitly imported, wtf.")
  Biobase::pData(object) <- value
  return(object)
}
setGeneric("pData<-")

#' A setter to put the experimental metadata into a SummarizedExperiment.
#'
#' This is essentially synonymous with colData, except I cannot seem
#' to remember that function when I am working; so I just added
#' another signature to pData.
#'
#' @param object An expt.
#' @param value New metadata.
#' @export
setMethod(
  "pData<-", signature(object = "SummarizedExperiment"),
  definition = function(object, value) {
    testthat::expect_equal(
      rownames(SummarizedExperiment::colData(object)),
      rownames(value))
    SummarizedExperiment::colData(object) <- value
    return(object)
  })

#' If you mess up the NAMESPACE file, the following becomes necessary
#'
#' message("I am from SummarzedExperiment and am explicitly imported, wtf.")
#' @param x Input object
#' @param use.names new value
#' @param ... extra args
#' @export
rowData <- function(x, use.names = TRUE, ...) {
  SummarizedExperiment::rowData(x, use.names = use.names, ...)
}
setGeneric("rowData")

#' A getter of the gene information from an ExpressionSet, synonymous with fData().
#'
#' @param x Input
#' @param use.names yes
#' @param ... them too!
#' @export
setMethod(
  "rowData", signature(x = "ExpressionSet"),
  definition = function(x, use.names = TRUE, ...) {
    Biobase::fData(x)
  })

#' If you mess up the NAMESPACE file, the following becomes necessary
#'
#' message("I am from SummarzedExperiment and am explicitly imported, wtf.")
#' @param x Input object
#' @param ... extra args
#' @param value new value.
#' @export
`rowData<-` <- function(x, ..., value) {
  SummarizedExperiment::rowData(x, use.names = TRUE, ...) <- value
  return(x)
}

#' If you mess up the NAMESPACE file, the following becomes necessary
#'
#' message("I am from Biobase and am explicitly imported, wtf.")
#' @param object Input object
#' @export
sampleNames <- function(object) {
  Biobase::sampleNames(object)
}

#' A getter to get the samples names from a SummarizedExperiment.
#'
#' @param object Input
#' @export
setMethod(
  "sampleNames", signature(object = "SummarizedExperiment"),
  definition = function(object) {
    BiocGenerics::colnames(object)
  })

#' If you mess up the NAMESPACE file, the following becomes necessary
#'
#' message("I am from Biobase and am explicitly imported, wtf.")
#' @param object Input object
#' @param value new value
#' @export
`sampleNames<-` <- function(object, value) {
  Biobase::sampleNames(object) <- value
  return(object)
}
setGeneric("sampleNames<-")

#' A setter to put the samples names into a SummarizedExperiment.
#'
#' @param object Input
#' @param value new names.
#' @export
setMethod(
  "sampleNames<-", signature(object = "SummarizedExperiment", value = "character"),
  definition = function(object, value) {
    BiocGenerics::colnames(object) <- value
    return(object)
  })

#' Get the state from a SummarizedExperiment.
#'
#' @param input Input summarized experiment.
#' @export
setMethod(
  "state", signature(input = "SummarizedExperiment"),
  definition = function(input) {
    S4Vectors::metadata(input)[["state"]]
  })

#' Put the state into a SummarizedExperiment.
#'
#' @param input Input summarized experiment.
#' @param value new state.
#' @export
setMethod(
  "state<-", signature(input = "SummarizedExperiment"),
  definition = function(input, value) {
    S4Vectors::metadata(input)[["state"]] <- value
    return(input)
  })

#' A predicate to check for the various tabular formats.
#'
#' I might want an argument to recast the input to a specific datatype.
#' @param x Datum to check.
tabularp <- function(x) {
  tabular <- FALSE
  if ("data.frame" %in% class(x) || "DFrame" %in% class(x) ||
        "tbl_df" %in% class(x) || "tibble" %in% class(x) ||
          "data.table" %in% class(x) || "matrix" %in% class(x)) {
    tabular <- TRUE
  }
  return(tabular)
}

txinfo <- function(se) {
  tximport_info <- S4Vectors::metadata(se)[["tximport"]]
  return(tximport_info)
}
setGeneric("txinfo")

`txinfo<-` <- function(se, value) {
  S4Vectors::metadata(se)[["tximport"]] <- value
  return(se)
}
setGeneric("txinfo<-")

## EOF
