#' read.sas7bcat
#'
#' @description reads the value labels of a SAS format catalog (sas7bcat).
#' Picture formats and informats are returned for information only, they are
#' neither applied by [read.sas()] nor written by [write.sas7bcat()].
#'
#' @param file file to read
#' @param encoding encoding of the strings, used if the catalog does not record
#' one. By default such strings are returned as stored.
#'
#' @return A named list with one data frame per format. Names of character
#' formats start with `$`. Each row maps the values from `start` to `end` to
#' `label`. `start_excl` and `end_excl` mark excluded bounds, `other` the entry
#' for all remaining values. `missing` holds numeric missing values such as `.`
#' or `.A`. If a format refers to another format, `label` is missing and `nested`
#' contains its name. The tolerance used for numeric values is stored in the
#' attribute `fuzz`, multilabel formats have the attribute `multilabel`.
#'
#' The attributes of the result hold what is not a value format. `pictures` is a
#' list of picture formats, with the template in `label` and the columns `prefix`,
#' `fill`, `mult` (multiplier), `decsep`, `dig3sep` and `datatype`. Pictures which
#' round have the attribute `round`. `informats` is a list of informats, where
#' `start` and `end` are the input and `label` is the resulting value. `special`
#' is used for `_same_`, `_error_` and missing results. `entries` lists the names
#' and types of all other catalog entries, their content is not read.
#'
#' @examples
#' \dontrun{
#' labels <- read.sas7bcat("formats.sas7bcat")
#' read.sas("data.sas7bdat", catalog = labels)
#' }
#'
#' @export
read.sas7bcat <- function(file, encoding = NULL) {

  if (length(grep("^(http|ftp|https)://", file))) {
    filepath <- tempfile()
    on.exit(unlink(filepath))
    download.file(file, filepath, quiet = TRUE, mode = "wb")
  } else {
    filepath <- get.filepath(file)
  }
  if (!file.exists(filepath))
    return(message("File not found."))

  parsed <- readsas7bcat(filepath)

  file_encoding <- sas_encoding(attr(parsed, "encoding"))
  if (file_encoding != "")
    encoding <- file_encoding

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
    if (parsed[[i]]$round)
      attr(df, "round") <- TRUE

    # convert strings to UTF-8
    vars <- which(vapply(df, is.character, logical(1)))
    for (var in vars) {
      if (!is.null(encoding) && encoding != "") {
        df[[var]] <- stringi::stri_encode(df[[var]], from = encoding, to = "UTF-8")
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

#' @param x a catalog read by `read.sas7bcat()`
#' @param ... unused
#' @rdname read.sas7bcat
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
