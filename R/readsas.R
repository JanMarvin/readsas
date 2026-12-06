#' read.sas
#'
#' @description `read.sas` is a general function for reading sas7bdat files.
#' It supports a variety of complex sas7bdat files, x86 and x64, big and small
#' endian, and both compression types. It has been tested with numeric and
#' character data, and provides helper functions for converting sas7bdat to R
#' types `Date` and `POSIXct`. Time variables are converted to characters.
#' Conversion to date variables is applied if a known date, datetime or time
#' format is found in the sas7bdat file. For user-defined formats, the package
#' provides functions to convert from sas7bdat to R.
#'
#' Input files may contain deleted rows that are marked as deleted instead of
#' being removed from the input data. These are removed on import, if you still
#' need them look at `remove_deleted`. Formats and informats (e.g. `DATETIME22.3`),
#' labels and additional file information are available with `attributes()`.
#' The attribute `name_hash` tells whether all variable names are found in the
#' hash table of the names stored in the file. It is `NA` if the file has no such
#' table or a variable name contains characters it cannot be checked for.
#'
#' @param file file to read
#' @param debug print debug information
#' @param convert_dates default is `TRUE`
#' @param recode default is `TRUE`
#' @param select.rows \emph{integer.} Vector of rows to import. Minimum 0. Rows
#' imported are sorted. If 0 is in `select.rows`, zero rows are returned.
#' @param select.cols \emph{character or integer:} Variables to select, by name or
#' position. They are returned in the order of the file.
#' @param remove_deleted logical if deleted rows should be removed from data
#' @param rownames first column will be used as rowname and removed from data
#' @param empty_to_na logical. In SAS empty characters are missing. this option
#' allows to convert `""` to `NA_character_` when importing.
#' @param convert logical convert missings `.I` and `.M` to Inf and -Inf
#' @param catalog a SAS format catalog, either the path to a sas7bcat file, the
#' result of [read.sas7bcat()] or `TRUE` for the file with the name of the data set
#' and the extension `.sas7bcat`. Variables using one of its formats are returned
#' as factors of the labels. Values without a label are kept, missing values stay
#' missing.
#' @param password a password of a protected data set. A message is printed if it matches neither
#' the read, write nor alter password. The data is read either way, as it is not encrypted.
#' @param where a named list or data frame of values. Only rows with these values
#' are read. The names are variables, each position or row is one combination of
#' values, `NA` finds all kinds of missing values. An index of the data set is used
#' if it contains the variables and passes some checks. It cannot be guaranteed
#' that it matches the data, see [sas_index_rows()]. Otherwise the variables are
#' read and compared. Cannot be used with `select.rows`.
#' @param threads number of threads used to decompress the rows of compressed
#' files. Defaults to the option `readsas.threads` or 1. Uncompressed files and
#' the creation of strings are not affected.
#'
#' @useDynLib readsas, .registration=TRUE
#' @importFrom utils download.file
#'
#' @seealso \link[foreign]{read.xport}
#'
#' @examples
#' fl <- system.file("extdata", "cars.sas7bdat", package = "readsas")
#' read.sas(fl)
#'
#' @export
read.sas <- function(file, debug = FALSE, convert_dates = TRUE, recode = TRUE,
                     select.rows = NULL, select.cols = NULL, remove_deleted = TRUE,
                     rownames = FALSE, empty_to_na = FALSE, convert = FALSE,
                     catalog = NULL, password = NULL, where = NULL,
                     threads = getOption("readsas.threads", 1L)) {

  # Check if path is a url
  if (length(grep("^(http|ftp|https)://", file))) {
    tmp <- tempfile()
    download.file(file, tmp, quiet = TRUE, mode = "wb")
    filepath <- tmp
    on.exit(unlink(filepath))
  } else {
    # construct filepath and read file
    filepath <- get.filepath(file)
  }
  if (!file.exists(filepath))
    return(message("File not found."))

  if (!is.null(password)) {
    if (!is.character(password) || length(password) != 1 || is.na(password))
      stop("password must be a single string")
    stored <- file_passwords(filepath)
    pw <- toupper(password)
    ch <- strsplit(pw, "")[[1]]
    valid <- length(ch) %in% 1:8 && all(ch %in% c(LETTERS, 0:9, "_"))
    # the data is not encrypted and can be read without the password
    if (!all(is.na(stored)) && !(valid && password_hash(pw) %in% stored))
      message("wrong password, the data set is read anyway")
  }


  if (!is.null(where)) {
    if (!is.null(select.rows)) stop("use either select.rows or where")
    select.rows <- lookup_rows(filepath, where, NULL, scan = TRUE)
    if (!length(select.rows)) select.rows <- 0
  }

  # some select.row checks
  if (!is.null(select.rows)) {

    # check that it is a numeric
    if (!is.numeric(select.rows)) {
      return(message("select.rows must be of type numeric"))
    } else {
      if (any(select.rows < 0)) stop("select.rows must be >= 0")

      select.rows <- sort(select.rows - 1)
    }

  }

  tempstr <- tempfile()
  on.exit(unlink(tempstr), add = TRUE)

  if (is.numeric(select.cols)) {
    # no rows are read, only the names of the variables
    variables <- names(readsas(filepath, FALSE, -1L, NULL, FALSE, tempstr, FALSE, numeric(0)))
    select.cols <- variables[select.cols]
    if (anyNA(select.cols)) stop("select.cols is out of range")
  }

  if (!is.null(select.cols) && !is.character(select.cols)) {
    return(message("select.cols must be of type character or numeric"))
  }

  threads <- as.integer(threads)
  if (length(threads) != 1 || is.na(threads) || threads < 1) stop("threads must be a positive number")

  data <- readsas(filepath, debug, select.rows, select.cols, empty_to_na,
                  tempstr, convert, numeric(0), recode, threads)

  cvec <- ifelse(rownames, -1, substitute())

  # rownames start at 0
  row_names <- attr(data, "rvec") + 1

  # only if a row was returned
  # row.names<- checks for duplicates, this takes long for large data
  if (is.null(select.rows)) {
    attr(data, "row.names") <- .set_row_names(length(row_names))
  } else if (nrow(data)) {
    row.names(data) <- row_names
  }

  if (rownames) {
    rownames(data) <- data[[1]]
    data[[1]] <- NULL
  }


  encoding <- attr(data, "encoding")

  # variables of the declared indexes, by index number, composite indexes are named
  declared <- attr(data, "indexes")
  by_number <- order(vapply(declared, function(x) x[1], 0L))
  # positions of the columns of data in the file
  in_file <- which(attr(data, "cvec") >= 0)
  indexes <- lapply(declared[by_number], function(x) names(data)[match(x[-1], in_file)])
  names(indexes) <- attr(data, "indexnames")[by_number]
  attr(data, "indexes") <- attr(data, "indexnames") <- NULL
  attr(data, "ridrows") <- attr(data, "obs") <- attr(data, "update_cycle") <- NULL
  non_ascii <- attr(data, "non_ascii")
  # the strings of the data are converted to UTF-8 already
  recoded <- attr(data, "recoded")
  replaced <- attr(data, "replaced")
  attr(data, "non_ascii") <- attr(data, "recoded") <- attr(data, "replaced") <- NULL

  ## shorten attributes and reassign
  labels  <- attr(data, "labels")  <- attr(data, "labels")[cvec]
  formats <- attr(data, "formats") <- attr(data, "formats")[cvec]

  attr(data, "varnames") <- attr(data, "varnames")[cvec]
  informats <- attr(data, "informats")[cvec]
  fmt_width  <- attr(data, "fmt_width")[cvec]
  fmt_decim  <- attr(data, "fmt_decim")[cvec]
  ifmt_width <- attr(data, "ifmt_width")[cvec]
  ifmt_decim <- attr(data, "ifmt_decim")[cvec]
  attr(data, "fmt_width") <- attr(data, "fmt_decim") <- NULL
  attr(data, "ifmt_width") <- attr(data, "ifmt_decim") <- NULL
  attr(data, "dataset") <- trimws(attr(data, "dataset"), "right", whitespace = "[ ]")
  attr(data, "colwidth") <- attr(data, "colwidth")[cvec]
  attr(data, "vartyps")  <- attr(data, "vartyps")[cvec]


  # override encoding argument if file contains no valid information
  if (encoding == "")
    recode <- FALSE

  # encodings readsas does not convert require stringi. ICU lacks a few
  # encodings, for example most of the old Mac ones
  if (recode && !recode_supported(encoding)) {
    if (!requireNamespace("stringi", quietly = TRUE)) {
      recode <- FALSE
      warning("cannot convert from ", encoding, " without the package stringi, strings are returned as stored")
    } else {
      recode <- tryCatch({
        stringi::stri_encode("a", from = encoding)
        TRUE
      }, error = function(e) FALSE)
      if (!recode) warning("cannot convert from ", encoding, ", strings are returned as stored")
    }
  }

  if (convert_dates) {
    vars <- which(toupper(formats) %in% toupper(date_formats))

    for (var in vars) {
      data[[var]] <- convert_to_date(data[[var]])
    }

    vars <- which(toupper(formats) %in% toupper(datetime_formats))

    for (var in vars) {
      data[[var]] <- convert_to_datetime(data[[var]])
    }

    vars <- which(toupper(formats) %in% toupper(time_formats))

    for (var in vars) {
      # tod shows the time of day of a datetime value
      if (toupper(formats[var]) == "TOD") data[[var]] <- data[[var]] %% 86400
      data[[var]] <- convert_to_time(data[[var]])
    }

  }

  if (recode && !recoded) {

    vars <- which(vapply(data, is.character, logical(1)))

    # most encodings keep the ASCII bytes, then only other strings need conversion.
    # stateful encodings like ISO-2022 warn about the shift and escape bytes here,
    # which only means that they do not keep them
    ascii <- rawToChar(as.raw(1:127))
    ascii_kept <- suppressWarnings(identical(stringi::stri_encode(ascii, from = encoding, to = "UTF-8"), ascii))

    if (rownames) non_ascii <- non_ascii[-1]
    if (ascii_kept) vars <- vars[non_ascii[vars]]

    for (var in vars) {
      x <- data[[var]]
      todo <- if (ascii_kept) which(!stringi::stri_enc_isascii(x)) else seq_along(x)
      # without a target, stringi converts to the encoding of the session
      x[todo] <- stringi::stri_encode(x[todo], from = encoding, to = "UTF-8")
      data[[var]] <- x
    }

  }

  if (recode) {

    if (recoded && replaced > 0)
      warning(replaced, " strings contained bytes not valid in ", encoding, ", these were replaced")

    labels <- to_utf8(labels, encoding)
    attr(data, "labels") <- labels
    attr(data, "varnames") <- to_utf8(attr(data, "varnames"), encoding)
    attr(data, "dataset") <- to_utf8(attr(data, "dataset"), encoding)
    attr(data, "dataset_label") <- to_utf8(attr(data, "dataset_label"), encoding)

    names(data) <- to_utf8(names(data), encoding)

    indexes <- lapply(indexes, to_utf8, encoding = encoding)
    if (length(indexes)) names(indexes) <- to_utf8(names(indexes), encoding)

  }

  indexes <- Filter(function(x) all(x %in% names(data)), indexes)
  if (length(indexes)) attr(data, "indexes") <- indexes

  created    <- attr(data, "created")
  modified   <- attr(data, "modified")
  created2   <- attr(data, "created2")
  modified2  <- attr(data, "modified2")
  thrdts     <- attr(data, "thrdts")

  created  <- as.POSIXct(created - created2,
                         origin = "1960-01-01", tz = "UTC")
  modified <- as.POSIXct(modified - modified2,
                         origin = "1960-01-01", tz = "UTC")
  thrdts   <- as.POSIXct(thrdts,
                         origin = "1960-01-01", tz = "UTC")

  attr(data, "created")  <- created
  attr(data, "modified") <- modified
  attr(data, "thrdts")   <- thrdts

  attr(data, "created2")  <- NULL
  attr(data, "modified2") <- NULL

  if (remove_deleted) {

    sel <- row_names
    # a selection contains only some of the deleted rows
    all_rows <- is.null(select.rows)
    del_rows <- attr(data, "deleted_rows")

    val <- attr(data, "valid")[sel]
    del <- attr(data, "deleted")[sel]
    attr(data, "deleted") <- NULL
    attr(data, "valid") <- NULL

    if (del_rows > 0) {

      # deleted row in compressed data
      if (!all(val)) {

        if (all_rows && del_rows != length(val[val == FALSE]))
          warning("number of deleted rows does not match the indicated number of deleted rows")

        data <- data[val, , drop = FALSE]

      } else {

        if (all_rows && del_rows != length(del[del == TRUE]))
          warning("number of deleted rows does not match the indicated number of deleted rows")

        data <- data[!del, , drop = FALSE]
      }

    }

    # better safe than sorry
    if (all_rows && del_rows > 0 && (all(isFALSE(del)) || all(isTRUE(val))))
      warning("file indicated deleted rows, but none was found")

    if (all_rows && del_rows == 0 && (any(del) || !all(val)))
      warning("file indicated no deleted rows, but some were found")
  }

  if (!debug) {
    attr(data, "cvec") <- attr(data, "rvec") <- NULL
  }

  if (isTRUE(catalog)) {
    catalog <- if (endsWith(tolower(file), ".sas7bdat")) substr(file, 1, nchar(file) - 9) else file
    catalog <- paste0(catalog, ".sas7bcat")
  }

  if (!is.null(catalog) && !isFALSE(catalog)) {

    # catalogs without an encoding use the one of the data file
    if (is.character(catalog))
      catalog <- read.sas7bcat(catalog, encoding = if (recode) encoding)

    formats <- toupper(attr(data, "formats"))

    for (var in which(formats %in% names(catalog))) {

      fmt <- catalog[[formats[var]]]
      x <- data[[var]]
      values <- unique(x[!is.na(x)])

      # SAS uses the first matching row of the format
      single <- which(!fmt$other & is.na(fmt$missing) & fmt$start == fmt$end &
                        !fmt$start_excl & !fmt$end_excl)
      single <- single[!duplicated(fmt$start[single])]
      fuzz <- 0

      lo <- fmt$start
      hi <- fmt$end
      val <- values
      if (is.character(values)) {
        row <- single[match(values, fmt$start[single])]

        # character ranges are compared bytewise as in SAS, not locale dependent
        sorted <- sort(unique(c(values, lo, hi)), method = "radix")
        val <- match(values, sorted)
        lo <- match(lo, sorted)
        hi <- match(hi, sorted)
        lo[is.na(lo)] <- 0L
        hi[is.na(hi)] <- length(sorted) + 1L
      } else {
        if (!is.null(attr(fmt, "fuzz"))) fuzz <- attr(fmt, "fuzz")

        # the closest single value not larger than value plus fuzz
        single <- single[order(fmt$start[single])]
        found <- findInterval(values + fuzz, fmt$start[single])
        found[found == 0L] <- NA_integer_
        row <- single[found]
        row[which(abs(values - fmt$start[row]) > fuzz)] <- NA_integer_
      }

      for (i in setdiff(which(!fmt$other & is.na(fmt$missing)), single)) {
        above <- if (fmt$start_excl[i]) val > lo[i] else val >= lo[i] - fuzz
        below <- if (fmt$end_excl[i]) val < hi[i] else val <= hi[i] + fuzz
        row[above & below & (is.na(row) | row > i)] <- i
      }

      row[is.na(row)] <- which(fmt$other)[1]

      label <- fmt$label[row]
      label[is.na(label)] <- as.character(values)[is.na(label)]

      label <- label[match(x, values)]
      data[[var]] <- factor(label, levels = unique(label[order(x, method = "radix")]))
    }

  }

  # formats and informats as written in SAS, e.g. BEST12. or DATETIME22.3
  strings <- sprintf("%s%s.%s", formats, ifelse(fmt_width > 0, fmt_width, ""), ifelse(fmt_decim > 0, fmt_decim, ""))
  strings[!nzchar(formats) & fmt_width == 0 & fmt_decim == 0] <- ""
  attr(data, "formats") <- strings
  strings <- sprintf("%s%s.%s", informats, ifelse(ifmt_width > 0, ifmt_width, ""), ifelse(ifmt_decim > 0, ifmt_decim, ""))
  strings[!nzchar(informats) & ifmt_width == 0 & ifmt_decim == 0] <- ""
  attr(data, "informats") <- strings
  attr(data, "varnames") <- names(data)

  data
}

#' helper function to convert SAS date numeric to date
#' @param x date or datetime variable
#' @examples
#'  # 2000-03-17
#'  convert_to_date(14686)
#' @name converttimedate
#' @export
convert_to_date <- function(x) {

  # leap year bug in year 4000/8000
  feb29_4k <- 745154
  feb29_8k <- 2206123
  late <- which(x >= feb29_4k)
  later <- which(x >= feb29_8k)
  x[late] <- x[late] + 1
  x[later] <- x[later] + 1

  as.Date(
    as.POSIXct(x * 24 * 60 * 60,
               origin = "1960-01-01")
  )
}

#' @rdname converttimedate
#' @examples
#'  # 2012-11-10 03:49:19
#'  convert_to_datetime(1668138559)
#' @export
convert_to_datetime <- function(x) {

  # leap year bug in year 4000/8000
  feb29_4k <- 64381305600
  feb29_8k <- 190609027200
  late <- which(x >= feb29_4k)
  later <- which(x >= feb29_8k)
  x[late] <- x[late] + 24 * 60 * 60
  x[later] <- x[later] + 24 * 60 * 60

  as.POSIXct(x,
             origin = "1960-01-01",
             tz = "UTC")
}

#' @rdname converttimedate
#' @examples
#'  # 04:04:46, a hms object if the hms package is loaded
#'  convert_to_time(14686)
#' @export
convert_to_time <- function(x) {
  secs <- as.numeric(x)
  if (isNamespaceLoaded("hms"))
    return(structure(secs, units = "secs", class = c("hms", "difftime")))

  total <- floor(abs(secs))
  out <- sprintf("%02.0f:%02.0f:%02.0f", total %/% 3600, total %/% 60 %% 60, total %% 60)
  negative <- which(secs < 0)
  out[negative] <- paste0("-", out[negative])
  out[is.na(secs)] <- NA_character_
  out
}


as_date <- function(x) {
  days <- as.vector(
    julian(x, as.Date("1960-1-1", tz = "UTC"))
  )

  # reverse of the leap year correction in convert_to_date()
  late <- which(days > 745154)
  later <- which(days > 2206124)
  days[late] <- days[late] - 1
  days[later] <- days[later] - 1
  days
}

as_datetime <- function(x) {
  # From SAS blog: Number of seconds between 01JAN1960 and 01JAN1970: 315619200
  secs <- as.numeric(x) + 315619200

  # reverse of the leap year correction in convert_to_datetime()
  late <- which(secs >= 745155 * 24 * 60 * 60)
  later <- which(secs >= 2206125 * 24 * 60 * 60)
  secs[late] <- secs[late] - 24 * 60 * 60
  secs[later] <- secs[later] - 24 * 60 * 60
  secs
}

# stored values of the read, write and alter passwords of a sas7bdat file, NA if
# there is none or the file is not a sas7bdat file
file_passwords <- function(filepath) {
  header <- readBin(filepath, "raw", 312)
  if (length(header) < 312 || !identical(header[13:16], as.raw(c(0xc2, 0xea, 0x81, 0x60))))
    return(rep(NA_real_, 3))

  # 4 bytes of salt, followed by the three passwords XORed with it
  offset <- 288 + 4 * (header[33] == charToRaw("3")) + 4 * (header[36] == charToRaw("3"))
  salt <- header[offset + 1:4]
  stored <- vapply(1:3, function(i) {
    sum(as.integer(xor(header[offset + 4 * i + 1:4], salt)) * 256^(0:3))
  }, 0)

  # "LNoe" is no password, some files not written by SAS use 0
  stored[stored %in% c(0, 0x656F4E4C)] <- NA
  stored
}
