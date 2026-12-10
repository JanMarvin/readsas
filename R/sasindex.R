#' Use the index of a data set
#'
#' @description `sas_index()` lists the indexes of a data set.
#' `sas_index_rows()` looks up values in such an index and returns the numbers
#' of the matching rows, to be passed to `select_rows` of [read_sas()]. The data
#' set does not have to be read to find them. The index is taken from the file
#' with the name of the data set and the extension `.sas7bndx`. Indexes of 64
#' bit Linux, Unix and Windows files are supported, as written by SAS or
#' [write_sas()].
#'
#' @details It cannot be guaranteed that an index belongs to a data set, as
#' neither file identifies the other. An index is only used if the data set
#' declares an index with this number and these variables, the update cycles and
#' time stamps of both files fit and the rows it lists exist. A warning is given
#' if its number of entries does not match the number of rows. An index passing
#' these checks can still be a wrong one and list wrong rows or miss some. If
#' this matters, read the data without the index and select the rows afterwards.
#'
#' @param file the sas7bdat file
#' @param keys a named list or data frame of the values to look up. The names
#' are variables of one index. Each position or row is one combination of
#' values. `NA` finds all kinds of missing values.
#' @param password the password of a protected data set, see [read_sas()]
#' @param debug print what is found in the index file, see [read_sas()]
#'
#' @return `sas_index()`: a data frame with a row per index, the name of the
#' index as declared (`""` for simple indexes) and its variables.
#' `sas_index_rows()`: an integer vector of row numbers, empty if nothing
#' matches.
#'
#' @examples
#' tmp <- tempfile(fileext = ".sas7bdat")
#' dat <- data.frame(id = c(5, 3, 8, 3), grp = c("a", "b", "a", "b"))
#' write_sas(dat, tmp, indexes = list("id", ig = c("grp", "id")))
#'
#' sas_index(tmp)
#' rows <- sas_index_rows(tmp, list(id = 3))
#' rows
#' read_sas(tmp, select_rows = rows)
#'
#' # the same, with where
#' read_sas(tmp, where = list(grp = "a", id = 8))
#'
#' @export
sas_index <- function(file, password = NULL, debug = FALSE) {

  check_string(file, "file")
  check_flag(debug, "debug")
  filepath <- path.expand(file)
  if (!file.exists(filepath) || !endsWith(tolower(filepath), ".sas7bdat"))
    stop("file must be an existing sas7bdat file")
  indexpath <- paste0(file_stem(filepath, ".sas7bdat"), ".sas7bndx")
  if (!file.exists(indexpath))
    stop("there is no index file ", indexpath)

  # no rows are read, the index declarations are still returned
  header <- read_sas(filepath, select_rows = c(0, 0), password = password)
  variables <- names(header)
  declared <- attr(header, "indexes")
  indexes <- readsasndx(indexpath, debug)

  index_names <- character(length(indexes))
  for (i in seq_along(indexes)) {
    match_declared <- which(vapply(declared, identical, NA, variables[indexes[[i]]$variables]))
    if (length(match_declared)) index_names[i] <- names(declared)[match_declared[1]]
  }

  data.frame(
    index = seq_along(indexes),
    name = index_names,
    variables = vapply(indexes, function(x) paste(variables[x$variables], collapse = ", "), "")
  )
}

#' @rdname sas_index
#' @export
sas_index_rows <- function(file, keys, password = NULL, debug = FALSE) {

  check_string(file, "file")
  check_flag(debug, "debug")
  filepath <- path.expand(file)
  if (!file.exists(filepath) || !endsWith(tolower(filepath), ".sas7bdat"))
    stop("file must be an existing sas7bdat file")

  lookup_rows(filepath, keys, password, scan = FALSE, debug = debug)
}

# Numbers of the rows matching the keys, found with an index. With scan the
# variables are read and compared if there is no index which can be relied on.
lookup_rows <- function(filepath, keys, password, scan, debug = FALSE) {

  named <- is.list(keys) && length(keys) && !is.null(names(keys)) && !anyDuplicated(names(keys))
  if (!named || length(unique(lengths(keys))) != 1)
    stop("keys must be a named list or data frame with values of equal length")

  header <- read_sas(filepath, select_rows = 0, password = password)
  variables <- names(header)
  encoding <- attr(header, "encoding")

  unknown <- setdiff(names(keys), variables)
  if (length(unknown))
    stop("unknown variables: ", paste(unknown, collapse = ", "))
  wanted <- match(names(keys), variables)
  numeric_var <- attr(header, "vartyps")[wanted] == 1

  # the values as stored by SAS
  values <- unname(as.list(keys))
  for (i in seq_along(values)) {
    value <- values[[i]]
    if (is.factor(value)) value <- as.character(value)

    if (numeric_var[i]) {
      # SAS counts days and seconds from 1960-01-01
      if (inherits(value, "Date")) value <- as_date(value)
      if (inherits(value, "POSIXct")) value <- as_datetime(value)
      if (!is.numeric(value) && !all(is.na(value)))
        stop(names(keys)[i], " is a numeric variable")
      value <- as.numeric(value)
      value[is.na(value)] <- NA_real_
    } else {
      if (!is.character(value))
        stop(names(keys)[i], " is a character variable")
      value[is.na(value)] <- ""
      value <- trimws(enc2utf8(value), "right", whitespace = " ")
    }
    values[[i]] <- value
  }

  rows <- tryCatch({
    indexpath <- paste0(file_stem(filepath, ".sas7bdat"), ".sas7bndx")
    if (!endsWith(tolower(filepath), ".sas7bdat") || !file.exists(indexpath))
      stop("there is no index file ", indexpath)

    indexes <- readsasndx(indexpath, debug)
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
    short <- types == 1 & widths != 8
    if (any(short))
      stop(names(keys)[short][1], " is stored with less than 8 bytes, this is not supported by the index lookup")

    encoded <- values
    for (i in which(!numeric_var)) {
      if (length(encoding) == 1 && !is.na(encoding) && nzchar(encoding) && length(values[[i]]))
        encoded[[i]] <- if (recode_supported(encoding))
          lapply(recode_strings(enc2utf8(as.character(values[[i]])), encoding, FALSE, TRUE), charToRaw)
        else if (requireNamespace("stringi", quietly = TRUE))
          stringi::stri_encode(values[[i]], from = "UTF-8", to = encoding, to_raw = TRUE)
        else
          stop("converting to ", encoding, " requires the package stringi")
      else
        encoded[[i]] <- lapply(values[[i]], charToRaw)
    }

    rids <- readsasndx_rids(indexpath, index$tree, sum(index$widths), offsets, widths, types, encoded,
                            debug)

    # the first value of select_rows reads no rows, only the rows of the records are located.
    # Without records a single -1 would read only up to the column descriptions, but the
    # checks below need the declaration of the index, which can be on a later page
    no_rows <- if (length(rids)) -1L else c(-1L, -1L)
    data <- readsas(filepath, FALSE, no_rows, NULL, FALSE, FALSE, as.numeric(rids))

    # The data set is created before the index and stamped after it. Building the
    # index takes a while, so the data set can be much newer than the index
    if (attr(data, "created") > attr(rids, "created") + 1 ||
          attr(rids, "modified") > attr(data, "modified") + 1)
      stop("the time stamps of the index and the data set do not fit")

    # number and columns of the index
    if (!any(vapply(attr(data, "indexes"), identical, NA, as.integer(c(index$tree[3], index$variables)))))
      stop("the data set does not declare this index")

    # SAS rejects an index which was not updated together with the data set
    if (attr(rids, "update_cycle") != attr(data, "update_cycle"))
      stop("the update cycles of the index and the data set do not match")

    live <- attr(data, "obs") - attr(data, "deleted_rows")
    if (attr(rids, "entries") != live) {
      msg <- paste0("the index lists ", attr(rids, "entries"), " of ", live,
                    " rows. It may be outdated or ignore missing values")
      if (scan) stop(msg) else warning(msg)
    }

    found <- attr(data, "ridrows")
    if (any(found == 0))
      stop("the index does not match the data set")

    sort(as.integer(found))
  }, error = function(e) if (scan) NULL else stop(conditionMessage(e), call. = FALSE))

  if (!is.null(rows))
    return(rows)

  data <- read_sas(filepath, select_cols = names(keys), convert_dates = FALSE)

  # number the distinct values per variable and combine the numbers of all
  # variables to one code per row, missing values stay missing
  code_data <- code_keys <- 1
  for (i in seq_along(values)) {
    column <- data[[names(keys)[i]]]
    if (numeric_var[i]) {
      column <- as.numeric(column)
      column[is.na(column)] <- NA_real_
    }
    distinct <- unique(values[[i]])
    m_data <- match(column, distinct)
    m_keys <- match(values[[i]], distinct)
    code_data <- (code_data - 1) * length(distinct) + m_data
    code_keys <- (code_keys - 1) * length(distinct) + m_keys
    # codes stay below the number of keys squared
    combined <- unique(code_keys)
    code_data <- match(code_data, combined)
    code_keys <- match(code_keys, combined)
  }
  hit <- if (length(values[[1]])) code_data %in% code_keys else logical(nrow(data))

  # the row names are the numbers of the rows in the file
  if (.row_names_info(data) < 0) {
    row_numbers <- seq_len(nrow(data))
  } else {
    row_numbers <- as.integer(rownames(data))
  }

  row_numbers[hit]
}
