#' Read a SAS format catalog
#'
#' @description Reads a format catalog (sas7bcat), the file in which SAS keeps
#' value labels. Variables of a data set refer to them by the name of their
#' format, e.g. `sex.`. Pass the result as `catalog` to [read_sas()] to get
#' factors. `file` can be the path to a file or a URL.
#'
#' @details The catalog is returned as a list with one data frame per value
#' format. Printing it gives an overview. Catalogs written on big endian systems
#' are not supported.
#'
#' Each row of a value format maps the values from `start` to `end` to `label`:
#' \itemize{
#' \item `start_excl` and `end_excl` mark bounds which are not part of the
#' range. For numeric formats `-Inf` and `Inf` are `low` and `high`, for
#' character formats `NA` is.
#' \item `other` marks the label for all remaining values.
#' \item `missing` holds a missing value such as `.` if it has a label of its
#' own.
#' \item If a format refers to another format, `label` is missing and `nested`
#' contains its name, e.g. `"DOLLAR12.2"`.
#' }
#' Names of character formats start with `$`. Numeric formats have the attribute
#' `fuzz`, the tolerance used to match values. Formats with overlapping ranges,
#' where a value has several labels, have the attribute `multilabel`, formats
#' that keep their ranges in the order they were defined the attribute
#' `notsorted`.
#'
#' What is not a value format is returned in attributes of the list:
#' \itemize{
#' \item `pictures`: the picture formats. `label` is the template, `prefix`,
#' `fill`, `mult` (the multiplier), `decsep`, `dig3sep` (the separators of
#' decimals and thousands) and `datatype` (`"date"`, `"time"` or `"datetime"`
#' for templates of date directives) describe it. Pictures which round
#' have the attribute `round`.
#' \item `informats`: the informats. `start` and `end` are the input, `label`
#' the value which is read. `special` holds results which are not a value:
#' `_same_`, `_error_` and missing values such as `.` or `.A`.
#' \item `entries`: the names and types of all other things a catalog can
#' hold, for example macros or screens. Their content is not read.
#' }
#' Picture formats and informats are not applied by [read_sas()] and not written
#' by [write_cat()].
#'
#' @param file path to a sas7bcat file or a URL
#' @param encoding encoding of the strings, used if the catalog does not record
#' one. By default such strings are returned as stored.
#' @param debug print what is found in the file, see [read_sas()]
#' @param x a catalog returned by `read_cat()`
#' @param ... not used
#' @return A list of class `sas7bcat`, see details.
#' @seealso [write_cat()], [read_sas()]
#'
#' @examples
#' fl <- system.file("extdata", "formats.sas7bcat", package = "readsas")
#' fmts <- read_cat(fl)
#' fmts
#' fmts[[1]]
#'
#' # a catalog with picture formats and informats
#' fl <- system.file("extdata", "formats_informats.sas7bcat", package = "readsas")
#' fmts <- read_cat(fl)
#' fmts
#' attr(fmts, "pictures")$PSEP
#' attr(fmts, "informats")$NINF
#'
#' @export
read_cat <- function(file, encoding = NULL, debug = FALSE) {

  check_flag(debug, "debug")

  # a URL is downloaded
  input <- get.filepath(file)
  filepath <- input$path
  if (input$temporary) on.exit(unlink(filepath))

  parsed <- readsas7bcat(filepath, debug)

  file_encoding <- sas_encoding(attr(parsed, "encoding"))
  if (file_encoding != "")
    encoding <- file_encoding

  catalog_object(parsed, encoding)
}

# the sas7bcat object of what the C++ readers of catalogs return
catalog_object <- function(parsed, encoding) {

  res <- list()
  pictures <- list()
  informats <- list()

  for (i in seq_along(parsed)) {

    name <- names(parsed)[i]

    df <- as.data.frame(parsed[[i]]$data, stringsAsFactors = FALSE)

    # tolerance used to match numeric values
    kind <- parsed[[i]]$kind
    if (parsed[[i]]$numeric && kind != "informat")
      attr(df, "fuzz") <- parsed[[i]]$fuzz
    if (parsed[[i]]$multilabel)
      attr(df, "multilabel") <- TRUE
    if (parsed[[i]]$notsorted)
      attr(df, "notsorted") <- TRUE
    if (parsed[[i]]$round)
      attr(df, "round") <- TRUE

    # convert strings to UTF-8
    vars <- which(vapply(df, is.character, logical(1)))
    for (var in vars) {
      if (!is.null(encoding) && encoding != "") {
        df[[var]] <- to_utf8(df[[var]], encoding)
      } else {
        utf8 <- validUTF8(df[[var]]) & !is.na(df[[var]])
        Encoding(df[[var]][utf8]) <- "UTF-8"
      }
    }

    if (kind == "picture") {
      pictures[[name]] <- df
    } else if (kind == "informat") {
      informats[[name]] <- df
    } else {
      res[[name]] <- df
    }
  }

  entries <- data.frame(name = attr(parsed, "other_names"), type = attr(parsed, "other_types"))

  # also without value formats a named list is returned
  if (!length(res) && (length(pictures) || length(informats) || nrow(entries)))
    names(res) <- character()
  if (length(pictures)) attr(res, "pictures") <- pictures
  if (length(informats)) attr(res, "informats") <- informats
  if (nrow(entries)) attr(res, "entries") <- entries

  class(res) <- "sas7bcat"
  res
}

#' @rdname read_cat
#' @aliases read.cat
#' @description `read.cat()` is the same function as `read_cat()`.
#' @export
read.cat <- read_cat

#' @rdname read_cat
#' @export
print.sas7bcat <- function(x, ...) {

  sets <- list(format = unclass(x), picture = attr(x, "pictures"), informat = attr(x, "informats"))
  entries <- attr(x, "entries")

  cat("SAS catalog with", length(x), "value formats,", length(sets$picture), "picture formats,",
      length(sets$informat), "informats and", NROW(entries), "other entries\n")

  out <- NULL
  for (kind in names(sets)) {
    for (name in names(sets[[kind]])) {
      fmt <- sets[[kind]][[name]]
      labels <- as.character(fmt$label[!is.na(fmt$label)])
      labels <- paste(utils::head(labels, 3), collapse = ", ")
      if (nchar(labels) > 40) labels <- paste0(substr(labels, 1, 37), "...")
      out <- rbind(out, data.frame(name = name, kind = kind, rows = nrow(fmt), labels = labels))
    }
  }

  if (!is.null(out)) print(out, row.names = FALSE, right = FALSE)
  if (NROW(entries)) {
    types <- table(entries$type)
    cat("Other entries:", paste0(names(types), " (", types, ")", collapse = ", "), "\n")
  }
  cat("Use x[[name]] for value formats and attr(x, \"pictures\"), attr(x, \"informats\") or attr(x, \"entries\") for the rest.\n")

  invisible(x)
}
