#' Read a SAS data set
#'
#' @description Reads a sas7bdat file into a data frame. Files written by SAS on
#' Windows, Linux and Unix, with 32 or 64 bit and either byte order, are
#' supported, with and without compression. `file` can be the path to a file or
#' a URL. Files of the sequential (tape) engines are read as well, such as the
#' members of a `V9TAPE` library (`.sas7sdat`).
#'
#' @details Variables with a date, datetime or time format are converted to
#' `Date`, `POSIXct` and times (text like `"02:14:13"`, or an `hms` object if
#' the package hms is loaded), see [convert_to_date()]. This can be switched off
#' with `convert_dates`. All other variables keep their SAS values.
#'
#' Rows which were deleted in SAS but are still stored in the file are removed.
#'
#' The data frame has the attributes `labels` (variable labels), `formats` and
#' `informats` (as written in SAS, e.g. `"DATETIME22.3"`) and `varnames`, as
#' well as information about the file, such as `dataset`, `dataset_label`,
#' `encoding`, `compression`, `created`, `modified`, `sasrel` (the SAS release)
#' and `osname`. [write_sas()] uses them to write a file which looks like the
#' one that was read. The attribute `name_hash` tells whether all variable names
#' are found in the hash table of the names stored in the file. It is `NA` if
#' the file has no such table or a variable name contains characters it cannot
#' be checked for.
#'
#' If the data set is sorted, the attribute `sortedby` is a list: `by` the key
#' variables in the order of the sort (also those not selected), `descending`
#' for each key whether it is sorted in descending order, `validated` whether
#' SAS sorted the data (`FALSE` if the order was only asserted with the data set
#' option `SORTEDBY=`), `nodupkey` and `noduprecs` for the options of the
#' same name, and `sortseq` the collating sequence, e.g. `"EBCDIC"`, or `""` for
#' the default.
#'
#' Integrity constraints of little endian files are in the attribute
#' `constraints`, a list with one list per constraint: `name`, `type` (`"primary
#' key"`, `"unique"`, `"not null"`, `"check"`, `"foreign key"`, or `"referential"`
#' for a foreign key of another data set referring to the primary key),
#' `columns` and `message`, and `msgtype` (`"user"`) if the message replaces the
#' one of SAS. Foreign keys have `key`, the name of the primary key
#' they refer to, and both have `references` (library and member of the other
#' data set), `path` (of its library), `on_delete` and `on_update`. The condition
#' of a check is not read.
#'
#' The attribute `indexes` lists the variables of every index, composite indexes
#' are named. It has the attributes `unique` and `nomiss`, one value per index.
#'
#' Value labels are not part of a data set, SAS keeps them in a format catalog.
#' Pass it as `catalog` to get factors, see [read_cat()].
#'
#' @param file path to a sas7bdat file or a URL
#' @param debug if `TRUE` what is found in the file is printed: the header, the
#' pages and their subheaders, the columns and the number of rows. This helps to
#' find out why a file cannot be read. It is printed as it is read, the last
#' lines show where reading stopped.
#' @param convert_dates if `TRUE` variables with a date, datetime or time format
#' are converted, see details
#' @param recode if `TRUE` strings are converted to UTF-8, using the encoding
#' stored in the file. Strings returned as stored are written back unchanged by
#' [write_sas()] and [write_xpt()].
#' @param select_rows integer vector of the rows to read. The rows are returned
#' sorted and once, even if they are selected twice. If `0` is included, no rows
#' are returned (only the structure of the data set). Rows are counted as stored
#' in the file. In uncompressed files this includes rows marked as deleted, in
#' compressed files it does not.
#' @param select_cols character vector of names or integer vector of positions
#' of the variables to read. A name like `"a:c"` selects all variables from `a`
#' to `c`, in the order of the file. The variables are returned in the order of
#' the file. Names which are not found give a warning.
#' @param remove_deleted if `TRUE` rows marked as deleted in the file are
#' removed
#' @param rownames if `TRUE` the first column is used as row names and removed
#' @param empty_to_na in SAS an empty string is a missing value. If `TRUE` empty
#' strings are returned as `NA`.
#' @param convert if `TRUE` the special missing values `.I` and `.M` are
#' returned as `Inf` and `-Inf`. All other missing values are `NA`.
#' @param missing_type if `TRUE` the attribute `missing` is added. SAS knows 28
#' kinds of missing values: `.`, `.A` to `.Z` and `._`. In R all of them are
#' `NA`. The attribute is a list with a vector for each numeric variable (`NULL`
#' for strings). The vectors are `NA` for values which are not missing and
#' otherwise contain the kind of the missing value: `0` for `.`, `1` to `26` for
#' `.A` to `.Z` and `27` for `._`. Values returned as `Inf` or `-Inf` by
#' `convert` are not missing.
#' @param catalog a SAS format catalog: the path or URL of a sas7bcat file, the
#' result of [read_cat()] or `TRUE` for the file with the name of the data set
#' and the extension `.sas7bcat` (`.sas7scat` for a `.sas7sdat` file). Variables
#' using one of its formats are returned as factors of the labels. Values
#' without a label are kept, missing values stay missing.
#' @param password the password of a protected data set. A message is printed if
#' it matches neither the read, write nor alter password. The data is read
#' either way, as it is not encrypted.
#' @param where a named list or data frame of values. Only rows with these
#' values are read. The names are variables, each position or row is one
#' combination of values, `NA` finds all kinds of missing values. If the data
#' set has an index (a sas7bndx file next to it) containing these variables, the
#' index is used to find the rows, see [sas_index_rows()] for the checks which
#' are made. Otherwise the variables are read and compared. Cannot be used
#' together with `select_rows`.
#' @return A data frame.
#' @seealso [write_sas()], [read_cat()], [sas_index()]
#' @useDynLib readsas, .registration=TRUE
#' @importFrom utils download.file
#'
#' @examples
#' fl <- system.file("extdata", "cars.sas7bdat", package = "readsas")
#' cars <- read_sas(fl)
#' head(cars)
#'
#' # variable labels and the formats used in SAS
#' attr(cars, "labels")
#' attr(cars, "formats")
#'
#' # only some variables and rows
#' fl <- system.file("extdata", "mtcars.sas7bdat", package = "readsas")
#' read_sas(fl, select_cols = c("mpg", "hp"), select_rows = 1:5)
#' read_sas(fl, select_cols = c("mpg:disp", "wt"), select_rows = 1:5)
#'
#' # rows with certain values
#' read_sas(fl, where = list(cyl = 6), select_cols = c("mpg", "cyl"))
#'
#' # value labels from a format catalog are returned as factors
#' tmp <- tempfile(fileext = ".sas7bdat")
#' dat <- data.frame(id = 1:3, sex = factor(c("male", "female", "male")))
#' write_sas(dat, tmp, catalog = TRUE)
#' read_sas(tmp, catalog = TRUE)$sex
#'
#' \donttest{
#' # data sets can be read from the web
#' url <- "https://github.com/JanMarvin/readsas/raw/main/inst/extdata/cars.sas7bdat"
#' tryCatch(head(read_sas(url)),
#'          error = function(e) message("no download: ", conditionMessage(e)))
#' }
#'
#' @export
read_sas <- function(file, debug = FALSE, convert_dates = TRUE, recode = TRUE,
                     select_rows = NULL, select_cols = NULL, remove_deleted = TRUE,
                     rownames = FALSE, empty_to_na = FALSE, convert = FALSE,
                     catalog = NULL, password = NULL, where = NULL,
                     missing_type = FALSE) {

  check_flag(debug, "debug")

  # a URL is downloaded
  input <- get.filepath(file)
  filepath <- input$path
  if (input$temporary) on.exit(unlink(filepath))

  if (!is.null(password)) {
    check_string(password, "password")
    stored <- file_passwords(filepath)
    pw <- toupper(password)
    # the data is not encrypted and can be read without the password
    if (!all(is.na(stored)) && !(valid_password(pw) && password_hash(pw) %in% stored))
      message("wrong password, the data set is read anyway")
  }


  if (!is.null(where)) {
    if (!is.null(select_rows)) stop("use either select_rows or where")
    select_rows <- lookup_rows(filepath, where, NULL, scan = TRUE, debug = debug)
    if (!length(select_rows)) select_rows <- 0
  }

  # some select.row checks
  if (!is.null(select_rows)) {

    # check that it is a numeric
    if (!is.numeric(select_rows)) {
      stop("select_rows must be of type numeric")
    } else {
      if (anyNA(select_rows)) stop("select_rows must not be missing")
      if (any(select_rows < 0)) stop("select_rows must be >= 0")

      # rows are passed as integers, larger ones do not exist
      select_rows <- sort(pmin(trunc(select_rows), .Machine$integer.max) - 1)
      # a row is returned once. Two zeros read the whole header, see sas_index()
      select_rows <- select_rows[!duplicated(select_rows) | select_rows < 0]
    }

  }

  if (!is.null(select_cols)) {
    if (!is.numeric(select_cols) && !is.character(select_cols))
      stop("select_cols must be of type character or numeric")

    # no rows are read, only the names of the variables as stored in the file
    header <- readsas(filepath, FALSE, -1L, NULL, FALSE, FALSE, numeric(0))
    variables <- names(header)

    if (is.numeric(select_cols)) {
      select_cols <- variables[select_cols]
      if (anyNA(select_cols)) stop("select_cols is out of range")
    } else {
      # names are given as returned, converted to UTF-8
      shown <- variables
      header_encoding <- attr(header, "encoding")
      if (recode && length(variables) && nzchar(header_encoding))
        shown <- tryCatch(to_utf8(variables, header_encoding), error = function(e) variables)
      shown <- enc2utf8(shown)
      wanted <- enc2utf8(select_cols)
      pos <- as.list(match(wanted, shown))
      # "from:to" selects all variables from one to the other
      for (i in which(vapply(pos, anyNA, NA) & grepl(":", wanted, fixed = TRUE))) {
        ends <- match(strsplit(wanted[i], ":", fixed = TRUE)[[1]], shown)
        if (length(ends) == 2 && !anyNA(ends)) pos[[i]] <- seq(ends[1], ends[2])
      }
      unknown <- vapply(pos, anyNA, NA)
      if (any(unknown))
        warning("unknown variables in select_cols: ", paste(select_cols[unknown], collapse = ", "))
      select_cols <- variables[unlist(pos[!unknown])]
    }
  }

  data <- readsas(filepath, debug, select_rows, select_cols, empty_to_na,
                  convert, numeric(0), recode, missing_type)

  missing_types <- attr(data, "mtype")
  attr(data, "mtype") <- NULL

  keep_cols <- if (rownames) -1 else TRUE

  # rownames start at 0
  row_names <- attr(data, "rvec") + 1

  # only if a row was returned
  # row.names<- checks for duplicates, this takes long for large data
  if (is.null(select_rows)) {
    attr(data, "row.names") <- .set_row_names(length(row_names))
  } else if (nrow(data)) {
    row.names(data) <- row_names
  }

  # variables of the declared indexes, by index number, composite indexes are named
  declared <- attr(data, "indexes")
  by_number <- order(vapply(declared, function(x) x[1], 0L))
  # positions of the columns of data in the file
  in_file <- which(attr(data, "cvec") >= 0)
  indexes <- lapply(declared[by_number], function(x) names(data)[match(x[-1], in_file)])
  names(indexes) <- attr(data, "indexnames")[by_number]
  index_flags <- attr(data, "indexflags")[by_number]
  attr(data, "indexes") <- attr(data, "indexnames") <- attr(data, "indexflags") <- NULL

  # key columns of the sort order, also if they are not selected
  sortedby <- attr(data, "sortedby")
  sort_flags <- attr(data, "sort_flags")
  sort_descending <- attr(data, "sort_descending")
  sort_sequence <- attr(data, "sort_sequence")
  attr(data, "sortedby") <- attr(data, "sort_flags") <- attr(data, "sort_descending") <- NULL
  attr(data, "sort_sequence") <- NULL
  constraints <- attr(data, "constraints")
  attr(data, "constraints") <- NULL

  if (rownames) {
    rownames(data) <- data[[1]]
    data[[1]] <- NULL
    missing_types[1] <- NULL
  }


  encoding <- attr(data, "encoding")

  attr(data, "ridrows") <- attr(data, "obs") <- attr(data, "update_cycle") <- NULL
  non_ascii <- attr(data, "non_ascii")
  # the strings of the data are converted to UTF-8 already
  recoded <- attr(data, "recoded")
  replaced <- attr(data, "replaced")
  attr(data, "non_ascii") <- attr(data, "recoded") <- attr(data, "replaced") <- NULL

  ## shorten attributes and reassign
  labels  <- attr(data, "labels")  <- attr(data, "labels")[keep_cols]
  formats <- attr(data, "formats") <- attr(data, "formats")[keep_cols]

  attr(data, "varnames") <- attr(data, "varnames")[keep_cols]
  informats <- attr(data, "informats")[keep_cols]
  fmt_width  <- attr(data, "fmt_width")[keep_cols]
  fmt_decim  <- attr(data, "fmt_decim")[keep_cols]
  ifmt_width <- attr(data, "ifmt_width")[keep_cols]
  ifmt_decim <- attr(data, "ifmt_decim")[keep_cols]
  attr(data, "fmt_width") <- attr(data, "fmt_decim") <- NULL
  attr(data, "ifmt_width") <- attr(data, "ifmt_decim") <- NULL
  attr(data, "dataset") <- trimws(attr(data, "dataset"), "right", whitespace = "[ ]")
  attr(data, "colwidth") <- attr(data, "colwidth")[keep_cols]
  attr(data, "vartyps")  <- attr(data, "vartyps")[keep_cols]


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
    # only numeric variables hold dates
    numeric_var <- vapply(data, is.numeric, NA)

    vars <- which(toupper(formats) %in% toupper(date_formats) & numeric_var)

    for (var in vars) {
      data[[var]] <- convert_to_date(data[[var]])
    }

    vars <- which(toupper(formats) %in% toupper(datetime_formats) & numeric_var)

    for (var in vars) {
      data[[var]] <- convert_to_datetime(data[[var]])
    }

    vars <- which(toupper(formats) %in% toupper(time_formats) & numeric_var)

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

    sortedby <- to_utf8(sortedby, encoding)

    constraints <- lapply(constraints, function(con) {
      for (field in c("name", "columns", "message", "key", "references", "path"))
        if (!is.null(con[[field]])) con[[field]] <- to_utf8(con[[field]], encoding)
      con
    })

  }

  if (length(sortedby)) {
    attr(data, "sortedby") <- list(
      by = sortedby,
      descending = sort_descending,
      validated = bitwAnd(sort_flags, 2L) > 0,
      nodupkey = bitwAnd(sort_flags, 128L) > 0,
      noduprecs = bitwAnd(sort_flags, 64L) > 0,
      sortseq = sort_sequence
    )
  }

  if (length(constraints)) attr(data, "constraints") <- constraints

  keep <- vapply(indexes, function(x) all(x %in% names(data)), NA)
  indexes <- indexes[keep]
  if (length(indexes)) {
    attr(indexes, "unique") <- bitwAnd(index_flags[keep], 2L) > 0
    attr(indexes, "nomiss") <- bitwAnd(index_flags[keep], 4L) > 0
    attr(data, "indexes") <- indexes
  }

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
    all_rows <- is.null(select_rows)
    del_rows <- attr(data, "deleted_rows")

    val <- attr(data, "valid")[sel]
    del <- attr(data, "deleted")[sel]
    attr(data, "deleted") <- NULL
    attr(data, "valid") <- NULL

    if (del_rows > 0) {

      # deleted row in compressed data
      if (!all(val)) {

        if (all_rows && del_rows != sum(!val))
          warning("number of deleted rows does not match the indicated number of deleted rows")

        data <- data[val, , drop = FALSE]
        missing_types <- lapply(missing_types, function(x) x[val])

      } else {

        if (all_rows && del_rows != sum(del))
          warning("number of deleted rows does not match the indicated number of deleted rows")

        data <- data[!del, , drop = FALSE]
        missing_types <- lapply(missing_types, function(x) x[!del])
      }

    }

    # better safe than sorry
    if (all_rows && del_rows > 0 && !any(del) && all(val))
      warning("file indicated deleted rows, but none was found")

    if (all_rows && del_rows == 0 && (any(del) || !all(val)))
      warning("file indicated no deleted rows, but some were found")
  }

  if (missing_type) {
    names(missing_types) <- names(data)
    attr(data, "missing") <- missing_types
  }

  if (!debug) {
    attr(data, "cvec") <- attr(data, "rvec") <- NULL
  }

  if (isTRUE(catalog)) {
    # the catalog of a sequential file is a sequential one
    sequential <- endsWith(tolower(file), ".sas7sdat")
    stem <- file_stem(file, if (sequential) ".sas7sdat" else ".sas7bdat")
    catalog <- paste0(stem, if (sequential) ".sas7scat" else ".sas7bcat")
  }

  if (!is.null(catalog) && !isFALSE(catalog)) {

    # catalogs without an encoding use the one of the data file
    if (is.character(catalog))
      catalog <- read_cat(catalog, encoding = if (recode) encoding, debug = debug)

    data <- apply_catalog(data, toupper(attr(data, "formats")), catalog)
  }

  # formats and informats as written in SAS, e.g. BEST12. or DATETIME22.3
  attr(data, "formats") <- format_string(formats, fmt_width, fmt_decim)
  attr(data, "informats") <- format_string(informats, ifmt_width, ifmt_decim)
  attr(data, "varnames") <- names(data)
  if (!recode) attr(data, "recode") <- FALSE

  data
}

#' @rdname read_sas
#' @aliases read.sas
#' @description `read.sas()` is the older name of `read_sas()`. It takes the
#' arguments `select.rows`, `select.cols` and `missing.type` in their older
#' spelling.
#' @param select.rows,select.cols,missing.type the older names of `select_rows`,
#' `select_cols` and `missing_type`, used by `read.sas()`
#' @export
read.sas <- function(file, debug = FALSE, convert_dates = TRUE, recode = TRUE,
                     select.rows = NULL, select.cols = NULL, remove_deleted = TRUE,
                     rownames = FALSE, empty_to_na = FALSE, convert = FALSE,
                     catalog = NULL, password = NULL, where = NULL,
                     missing.type = FALSE) {
  read_sas(file, debug = debug, convert_dates = convert_dates, recode = recode,
           select_rows = select.rows, select_cols = select.cols,
           remove_deleted = remove_deleted, rownames = rownames,
           empty_to_na = empty_to_na, convert = convert, catalog = catalog,
           password = password, where = where, missing_type = missing.type)
}

#' Convert SAS dates and times
#'
#' @description SAS stores dates as the number of days since 1960-01-01,
#' datetimes as the number of seconds since 1960-01-01 00:00:00 and times as the
#' number of seconds since midnight. [read_sas()] applies these functions to
#' variables with a date, datetime or time format. They are useful for variables
#' with other formats.
#'
#' @param x a numeric vector, days for `convert_to_date()`, seconds for
#' `convert_to_datetime()` and `convert_to_time()`
#' @return `convert_to_date()` returns a `Date`, `convert_to_datetime()` a
#' `POSIXct` in UTC. The result of `convert_to_time()` depends on whether the
#' namespace of the package hms is loaded: if it is, an `hms` object is
#' returned, otherwise text like `"04:04:46"`.
#'
#' @examples
#' convert_to_date(0)  # 1960-01-01
#' convert_to_date(14686)  # 2000-03-17
#' convert_to_datetime(1668138559)  # 2012-11-10 03:49:19 UTC
#' convert_to_time(3723)  # 01:02:03
#'
#' @name converttimedate
#' @export
convert_to_date <- function(x) {

  # leap year bug in year 4000/8000
  late <- which(x >= sas_leap_days[1])
  later <- which(x >= sas_leap_days[2])
  x[late] <- x[late] + 1
  x[later] <- x[later] + 1

  as.Date(
    as.POSIXct(x * 24 * 60 * 60,
               origin = "1960-01-01")
  )
}

#' @rdname converttimedate
#' @export
convert_to_datetime <- function(x) {

  # leap year bug in year 4000/8000
  late <- which(x >= sas_leap_days[1] * 24 * 60 * 60)
  later <- which(x >= sas_leap_days[2] * 24 * 60 * 60)
  x[late] <- x[late] + 24 * 60 * 60
  x[later] <- x[later] + 24 * 60 * 60

  as.POSIXct(x,
             origin = "1960-01-01",
             tz = "UTC")
}

#' @rdname converttimedate
#' @export
convert_to_time <- function(x) {
  secs <- as.numeric(x)
  if (isNamespaceLoaded("hms") || isNamespaceLoaded("hmslite"))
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
  late <- which(days > sas_leap_days[1])
  later <- which(days > sas_leap_days[2] + 1)
  days[late] <- days[late] - 1
  days[later] <- days[later] - 1
  days
}

as_datetime <- function(x) {
  # From SAS blog: Number of seconds between 01JAN1960 and 01JAN1970: 315619200
  secs <- as.numeric(x) + 315619200

  # reverse of the leap year correction in convert_to_datetime()
  late <- which(secs >= (sas_leap_days[1] + 1) * 24 * 60 * 60)
  later <- which(secs >= (sas_leap_days[2] + 2) * 24 * 60 * 60)
  secs[late] <- secs[late] - 24 * 60 * 60
  secs[later] <- secs[later] - 24 * 60 * 60
  secs
}

# stored values of the read, write and alter passwords of a sas7bdat file, NA if
# there is none or the file is not a sas7bdat file
file_passwords <- function(filepath) {
  header <- readBin(filepath, "raw", 312)
  # byte 15 is 0x70 in sequential files
  if (length(header) < 312 || !identical(header[c(85:92, 157:160)], charToRaw("SAS FILEDATA")) || header[16] == as.raw(0x70))
    return(rep(NA_real_, 3))

  # 4 bytes of salt, followed by the three passwords XORed with it, little endian
  # words in big endian files as well
  offset <- 288 + 4 * (header[33] == charToRaw("3")) + 4 * (header[36] == charToRaw("3"))
  place <- 256^(0:3)
  salt <- header[offset + 1:4]
  stored <- vapply(1:3, function(i) {
    sum(as.integer(xor(header[offset + 4 * i + 1:4], salt)) * place)
  }, 0)

  # the bytes "LNoe" are no password, some files not written by SAS use 0
  stored[stored %in% c(0, sum(as.integer(charToRaw("LNoe")) * place))] <- NA
  stored
}

# variables with a format of the catalog become factors
apply_catalog <- function(data, catalog_formats, catalog) {

  for (var in which(catalog_formats %in% names(catalog))) {

    fmt <- catalog[[catalog_formats[var]]]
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

    data[[var]] <- factor(label[match(x, values)],
                          levels = unique(label[order(values, method = "radix")]))
  }

  data
}
