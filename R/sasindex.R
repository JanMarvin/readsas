#' Use the index of a data set
#'
#' @description `sas_index()` lists the indexes of a data set. `sas_index_rows()`
#' looks up values in such an index and returns the numbers of the matching rows,
#' to be passed to `select.rows` of [read.sas()]. The data set does not have to be
#' read to find them. The index is taken from the file with the name of the data
#' set and the extension `.sas7bndx`. Only indexes written by SAS on 64 bit Linux
#' or Unix are supported.
#'
#' @details The rows are those listed by the index. An index which does not
#' belong to the current data can list wrong rows or miss some, a warning is
#' given if its number of entries does not match the number of rows. To make sure,
#' compare the values of the rows read.
#'
#' @param file the sas7bdat file
#' @param keys a named list or data frame of the values to look up. The names are
#' variables of one index. Each position or row is one combination of values.
#' `NA` finds all kinds of missing values.
#' @param password a password of a protected data set, see [read.sas()]
#'
#' @return `sas_index()`: a data frame with a row per index and its variables.
#' `sas_index_rows()`: an integer vector of row numbers, empty if nothing matches.
#'
#' @examples
#' \dontrun{
#' sas_index("data.sas7bdat")
#' rows <- sas_index_rows("data.sas7bdat", list(id = c(17, 42)))
#' read.sas("data.sas7bdat", select.rows = rows)
#' }
#'
#' @export
sas_index <- function(file, password = NULL) {

  filepath <- path.expand(file)
  if (!file.exists(filepath) || !endsWith(tolower(filepath), ".sas7bdat"))
    stop("file must be an existing sas7bdat file")
  indexpath <- paste0(substr(filepath, 1, nchar(filepath) - 9), ".sas7bndx")
  if (!file.exists(indexpath))
    stop("there is no index file ", indexpath)

  variables <- names(read.sas(filepath, select.rows = 0, password = password))
  indexes <- readsasndx(indexpath)

  data.frame(
    index = seq_along(indexes),
    variables = vapply(indexes, function(x) paste(variables[x$variables], collapse = ", "), "")
  )
}

#' @rdname sas_index
#' @export
sas_index_rows <- function(file, keys, password = NULL) {

  filepath <- path.expand(file)
  if (!file.exists(filepath) || !endsWith(tolower(filepath), ".sas7bdat"))
    stop("file must be an existing sas7bdat file")
  indexpath <- paste0(substr(filepath, 1, nchar(filepath) - 9), ".sas7bndx")
  if (!file.exists(indexpath))
    stop("there is no index file ", indexpath)

  named <- is.list(keys) && length(keys) && !is.null(names(keys)) && !anyDuplicated(names(keys))
  if (!named || length(unique(lengths(keys))) != 1)
    stop("keys must be a named list or data frame with values of equal length")

  header <- read.sas(filepath, select.rows = 0, password = password)
  variables <- names(header)
  encoding <- attr(header, "encoding")

  unknown <- setdiff(names(keys), variables)
  if (length(unknown))
    stop("unknown variables: ", paste(unknown, collapse = ", "))
  wanted <- match(names(keys), variables)

  indexes <- readsasndx(indexpath)
  usable <- which(vapply(indexes, function(x) all(wanted %in% x$variables), NA))
  if (!length(usable)) {
    listed <- vapply(indexes, function(x) paste(variables[x$variables], collapse = ", "), "")
    stop("no index contains these variables. Indexed are: ", paste(listed, collapse = "; "))
  }
  # the one with the shortest keys is the fastest to read
  index <- indexes[usable][[which.min(vapply(indexes[usable], function(x) sum(x$widths), 0))]]

  pos <- match(wanted, index$variables)
  offsets <- cumsum(c(0L, index$widths))[pos]
  widths <- index$widths[pos]
  types <- index$types[pos]

  values <- unname(as.list(keys))
  for (i in seq_along(values)) {
    value <- values[[i]]
    if (is.factor(value)) value <- as.character(value)

    if (types[i] == 1) {
      if (widths[i] != 8)
        stop(names(keys)[i], " is stored with less than 8 bytes, this is not supported")
      # SAS counts days and seconds from 1960-01-01
      if (inherits(value, "Date")) value <- as.numeric(value) + 3653
      if (inherits(value, "POSIXct")) value <- as.numeric(value) + 3653 * 86400
      if (!is.numeric(value) && !all(is.na(value)))
        stop(names(keys)[i], " is numeric")
      value <- as.numeric(value)
    } else {
      if (!is.character(value))
        stop(names(keys)[i], " is a character variable")
      value[is.na(value)] <- ""
      value <- enc2utf8(value)
      if (length(encoding) == 1 && !is.na(encoding) && nzchar(encoding) && length(value))
        value <- stringi::stri_encode(value, from = "UTF-8", to = encoding, to_raw = TRUE)
      else
        value <- lapply(value, charToRaw)
    }
    values[[i]] <- value
  }

  rids <- readsasndx_rids(indexpath, index$tree, sum(index$widths), offsets, widths, types, values)

  tempstr <- tempfile()
  on.exit(unlink(tempstr))
  # the first value of select.rows reads no rows, only the rows of the records are located
  data <- readsas(filepath, FALSE, -1L, NULL, FALSE, tempstr, FALSE, as.numeric(rids))

  live <- attr(data, "obs") - attr(data, "deleted_rows")
  if (attr(rids, "entries") != live)
    warning("the index lists ", attr(rids, "entries"), " of ", live, " rows. It may be outdated or ignore missing values")

  rows <- attr(data, "ridrows")
  if (any(rows == 0))
    stop("the index does not match the data set")

  sort(as.integer(rows))
}
