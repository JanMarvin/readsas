#' Read SAS transport files
#'
#' @description Reads files in the SAS transport format XPORT, version 5 and 8,
#' usually named `.xpt`. Files of `PROC CPORT` are read with [read_cpt()].
#'
#' @param file path or URL of the file
#' @param member number or name of the data set to read, a file can contain more
#' than one. The names of all of them are returned as attribute `members`.
#' @param convert_dates if `TRUE` numeric variables with a date, datetime or
#' time format are converted. Times are returned as text like `hh:mm:ss`,
#' without fractions of a second, or as an `hms` object if the package hms is
#' loaded.
#' @param encoding encoding of the strings. Transport files do not name it. The
#' default is UTF-8 if all strings are valid UTF-8 and windows-1252 otherwise.
#' @param recode if `FALSE` strings are returned as stored and written back
#' unchanged by [write_xpt()] and [write_sas()]
#' @param catalog formats as returned by [read_cat()], a path to a format
#' catalog or `TRUE` for the `.sas7bcat` next to the file. Variables using these
#' formats become factors.
#' @inheritParams read_sas
#'
#' @details Version 5 files do not record the number of rows. A file cut off
#' between two rows and records cannot be recognized as incomplete.
#'
#' @return a `data.frame` with attributes like those of [read_sas()], so that it
#' can be written with [write_sas()] or [write_xpt()]
#'
#' @examples
#' fl <- tempfile(fileext = ".xpt")
#' write_xpt(mtcars, fl)
#' head(read_xpt(fl))
#'
#' @export
read_xpt <- function(file, convert_dates = TRUE, recode = TRUE,
                     select_rows = NULL, select_cols = NULL, rownames = FALSE,
                     empty_to_na = FALSE, convert = FALSE, catalog = NULL,
                     where = NULL, missing_type = FALSE, member = 1, encoding = NULL) {

  check_flag(convert_dates, "convert_dates")
  check_flag(recode, "recode")
  check_flag(rownames, "rownames")
  check_flag(empty_to_na, "empty_to_na")
  check_flag(convert, "convert")
  check_flag(missing_type, "missing_type")
  if (length(member) != 1 || is.na(member) || !(is.numeric(member) || is.character(member)))
    stop("member must be a single number or name")
  if (!is.null(encoding)) encoding <- sas_write_encoding(encoding)$name

  input <- get.filepath(file)
  if (input$temporary) on.exit(unlink(input$path))

  number <- 0L
  if (is.numeric(member)) {
    if (member != trunc(member) || member < 1 || member > .Machine$integer.max) stop("there is no member ", member)
    number <- as.integer(member)
  }
  wanted_member <- if (is.character(member)) enc2utf8(member) else ""

  if (!is.null(select_rows)) {
    if (!is.null(where)) stop("use either select_rows or where")
    if (!is.numeric(select_rows)) stop("select_rows must be of type numeric")
    if (anyNA(select_rows)) stop("select_rows must not be missing")
    if (any(select_rows < 0)) stop("select_rows must be >= 0")
    select_rows <- unique(sort(trunc(as.numeric(select_rows))))
  }

  if (!is.null(select_cols) || !is.null(where)) {
    if (!is.null(select_cols) && !is.numeric(select_cols) && !is.character(select_cols))
      stop("select_cols must be of type character or numeric")

    # no rows are read, only the names as returned later
    header <- readxpt(input$path, number, wanted_member, FALSE, numeric(0), NULL)
    variables <- header$names
    if (recode) {
      from <- if (!is.null(encoding)) encoding else if (header$utf8) "UTF-8" else "windows-1252"
      variables <- to_utf8(variables, sas_write_encoding(from)$name)
    }
    variables <- enc2utf8(variables)
  }

  columns <- NULL
  if (!is.null(select_cols)) columns <- transport_columns(select_cols, variables)

  if (!is.null(where)) {
    check_where(where, variables)
    keys <- read_xpt(input$path, convert_dates = FALSE, recode = recode, select_cols = names(where),
                     member = member, encoding = encoding)
    select_rows <- where_rows(where, keys)
  }

  xpt <- readxpt(input$path, number, wanted_member, convert, select_rows, columns)

  if (isTRUE(catalog)) catalog <- paste0(file_stem(file, ".xpt"), ".sas7bcat")
  data <- transport_frame(xpt, convert_dates, recode, rownames, empty_to_na, missing_type, select_rows,
                          encoding, catalog)
  attr(data, "xport_version") <- xpt$version
  data
}

# the positions of the variables in select_cols
transport_columns <- function(select_cols, variables) {

  if (is.numeric(select_cols)) {
    columns <- seq_along(variables)[select_cols]
    if (anyNA(columns)) stop("select_cols is out of range")
    return(sort(unique(columns)))
  }

  wanted <- enc2utf8(select_cols)
  pos <- as.list(match(wanted, variables))
  # "from:to" selects all variables from one to the other
  for (i in which(vapply(pos, anyNA, NA) & grepl(":", wanted, fixed = TRUE))) {
    ends <- match(strsplit(wanted[i], ":", fixed = TRUE)[[1]], variables)
    if (length(ends) == 2 && !anyNA(ends)) pos[[i]] <- seq(ends[1], ends[2])
  }
  unknown <- vapply(pos, anyNA, NA)
  if (any(unknown))
    warning("unknown variables in select_cols: ", paste(select_cols[unknown], collapse = ", "))
  sort(unique(as.integer(unlist(pos[!unknown]))))
}

check_where <- function(where, variables) {
  named <- is.list(where) && length(where) && !is.null(names(where)) && !anyDuplicated(names(where))
  if (!named || length(unique(lengths(where))) != 1)
    stop("where must be a named list or data frame with values of equal length")
  unknown <- setdiff(names(where), variables)
  if (length(unknown)) stop("unknown variables: ", paste(unknown, collapse = ", "))
}

# the rows of keys holding one of the combinations of values of where
where_rows <- function(where, keys) {
  # one code per combination of values, rows with other values become missing
  code_data <- code_where <- 0
  for (name in names(where)) {
    value <- where[[name]]
    if (is.factor(value)) value <- as.character(value)
    column <- keys[[name]]
    if (is.numeric(column)) {
      if (inherits(value, "Date")) value <- as_date(value)
      if (inherits(value, "POSIXt")) value <- as_datetime(value)
      if (!is.numeric(value) && !all(is.na(value))) stop(name, " is a numeric variable")
      value <- as.numeric(value)
      value[is.na(value)] <- NA_real_
      column <- as.numeric(column)
    } else {
      if (!is.character(value)) stop(name, " is a character variable")
      value[is.na(value)] <- ""
      value <- trimws(enc2utf8(value), "right", whitespace = " ")
      column <- enc2utf8(column)
    }
    distinct <- unique(value)
    code_data <- code_data * length(distinct) + match(column, distinct) - 1
    code_where <- code_where * length(distinct) + match(value, distinct) - 1
  }
  as.numeric(which(code_data %in% code_where))
}

# a data set as returned by the C++ readers of XPORT and CPORT files, with the
# attributes of read_sas()
transport_frame <- function(xpt, convert_dates, recode, rownames, empty_to_na, missing_type, select_rows,
                            encoding, catalog = NULL) {


  data <- xpt$data
  type <- xpt$type
  names_out <- xpt$names
  labels <- xpt$labels
  format_name <- xpt$format
  informat_name <- xpt$informat
  members <- xpt$members
  dataset_label <- xpt$dataset_label

  # the strings are returned as stored, valid UTF-8 is marked as such
  if (is.null(encoding)) encoding <- if (xpt$utf8) "UTF-8" else sas_write_encoding("windows-1252")$name
  if (recode && (encoding != "UTF-8" || !xpt$utf8)) {
    names_out <- to_utf8(names_out, encoding)
    labels <- to_utf8(labels, encoding)
    format_name <- to_utf8(format_name, encoding)
    informat_name <- to_utf8(informat_name, encoding)
    members <- to_utf8(members, encoding)
    dataset_label <- to_utf8(dataset_label, encoding)
    for (j in which(type == 2)) data[[j]] <- to_utf8(data[[j]], encoding)
  }
  # the writers take unmarked strings of other encodings as bytes
  if (!recode && encoding != "UTF-8") {
    Encoding(names_out) <- Encoding(labels) <- Encoding(members) <- Encoding(dataset_label) <- "unknown"
    for (j in which(type == 2)) Encoding(data[[j]]) <- "unknown"
  }
  if (empty_to_na) {
    for (j in which(type == 2)) data[[j]][!nzchar(data[[j]])] <- NA_character_
  }

  if (convert_dates) {
    formats_upper <- toupper(format_name)
    for (j in which(type == 1 & formats_upper %in% toupper(date_formats))) data[[j]] <- convert_to_date(data[[j]])
    for (j in which(type == 1 & formats_upper %in% toupper(datetime_formats))) data[[j]] <- convert_to_datetime(data[[j]])
    for (j in which(type == 1 & formats_upper %in% toupper(time_formats))) {
      # tod shows the time of day of a datetime value
      if (formats_upper[j] == "TOD") data[[j]] <- data[[j]] %% 86400
      data[[j]] <- convert_to_time(data[[j]])
    }
  }

  # ddMMMyy:hh:mm:ss, independent of the locale
  stamps <- c(xpt$created, xpt$modified)
  parts <- lapply(c(1, 6, 9, 12, 15), function(i) suppressWarnings(as.integer(substr(stamps, i, i + 1))))
  month <- match(toupper(substr(stamps, 3, 5)), toupper(month.abb))
  year <- parts[[2]] + ifelse(parts[[2]] < 60, 2000L, 1900L)
  times <- ISOdatetime(year, month, parts[[1]], parts[[3]], parts[[4]], parts[[5]], tz = "UTC")

  names(data) <- names_out
  attr(data, "row.names") <- .set_row_names(xpt$rows)
  class(data) <- "data.frame"

  # selected rows keep their number in the file
  if (!is.null(select_rows) && xpt$rows > 0)
    row.names(data) <- format(select_rows[select_rows >= 1][seq_len(xpt$rows)], scientific = FALSE, trim = TRUE)

  formats_stored <- format_name
  missing_types <- xpt$missing
  vartyps <- type
  colwidth <- xpt$width
  keep <- seq_along(data)
  if (rownames && length(data)) {
    row.names(data) <- data[[1]]
    data[[1]] <- NULL
    keep <- keep[-1]
    missing_types <- missing_types[-1]
  }

  if (!is.null(catalog) && !isFALSE(catalog)) {
    if (is.character(catalog)) catalog <- read_cat(catalog, encoding = if (recode) encoding)
    data <- apply_catalog(data, toupper(formats_stored[keep]), catalog)
  }

  attr(data, "labels") <- labels[keep]
  attr(data, "formats") <- format_string(format_name, xpt$format_width, xpt$format_decimals)[keep]
  attr(data, "informats") <- format_string(informat_name, xpt$informat_width, xpt$informat_decimals)[keep]
  attr(data, "varnames") <- names(data)
  attr(data, "vartyps") <- vartyps[keep]
  attr(data, "colwidth") <- colwidth[keep]
  attr(data, "dataset") <- members[xpt$member]
  attr(data, "dataset_label") <- dataset_label
  attr(data, "sasfile") <- xpt$sasfile
  attr(data, "filetype") <- if (nzchar(xpt$filetype)) xpt$filetype else "DATA"
  attr(data, "sasrel") <- xpt$sasrel
  attr(data, "osname") <- xpt$osname
  attr(data, "rowcount") <- as.numeric(nrow(data))
  attr(data, "rowlength") <- xpt$rowlength
  attr(data, "deleted_rows") <- 0
  if (any(xpt$justify[keep] != 0)) attr(data, "justify") <- xpt$justify[keep]
  attr(data, "encoding") <- encoding
  attr(data, "compression") <- ""
  attr(data, "created") <- times[1]
  attr(data, "modified") <- times[2]
  attr(data, "members") <- members
  if (!recode) attr(data, "recode") <- FALSE
  if (missing_type) {
    names(missing_types) <- names(data)
    attr(data, "missing") <- missing_types
  }

  data
}

#' @rdname read_xpt
#' @aliases read.xpt
#' @description `read.xpt()` is the same function as `read_xpt()`.
#' @export
read.xpt <- read_xpt

#' Write SAS transport files
#'
#' @description Writes the SAS transport format XPORT, version 5 or 8. Version 5
#' limits names to 8 bytes, labels to 40 and strings to 200. Version 8 allows
#' names of 32 bytes, labels of 256 and strings of 32767.
#'
#' @param dat a `data.frame` or a named list of them, one per data set
#' @param filepath path of the file to write
#' @param version 5 or 8
#' @param varlabels variable labels, one per column. Only for a single data set.
#' @param formats,informats named character vectors of formats and informats,
#' e.g. `c(x = "8.2")`. Only for a single data set.
#' @param dataset_name name of the data set, by default the name of the file.
#' Only for a single data set.
#' @param dataset_label label of the data set, up to 40 bytes. Only for a single
#' data set.
#' @param encoding encoding of the strings, the file does not record it
#' @param catalog if `TRUE`, factors and labelled columns are written as values
#' with formats, which are saved in a `.sas7bcat` next to the file. An existing
#' catalog is only replaced with `in_place = TRUE`.
#' @inheritParams write_sas
#'
#' @details Labels, formats and column widths of data read with [read_xpt()] or
#' [read_sas()] are kept. `NA` is written as `.`, `Inf` and `-Inf` as `.I` and
#' `.M`. An attribute `missing` as returned with `missing_type = TRUE` sets the
#' kind of the missing values. Date-times are stored as UTC, whatever their time
#' zone.
#'
#' @return the path of the file, invisibly
#'
#' @examples
#' fl <- tempfile(fileext = ".xpt")
#' write_xpt(list(CARS = cars, IRIS = iris), fl, version = 8)
#' head(read_xpt(fl, member = "IRIS"))
#'
#' @export
write_xpt <- function(dat, filepath, version = 5, varlabels, encoding = "UTF-8", formats,
                      dataset_name, dataset_label, overwrite = TRUE, in_place = FALSE,
                      catalog = FALSE, platform = c("linux", "windows", "windows32"),
                      informats) {

  # data read from a transport file is written as it was, arguments take precedence
  if (missing(version) && isTRUE(attr(dat, "xport_version") %in% c(5, 8))) version <- attr(dat, "xport_version")
  if (missing(encoding) && !inherits(try(sas_write_encoding(attr(dat, "encoding")), silent = TRUE), "try-error"))
    encoding <- attr(dat, "encoding")

  if (length(version) != 1 || !version %in% c(5, 8)) stop("version must be 5 or 8")
  platform <- match.arg(platform)
  write_transport(dat, filepath, as.integer(version), varlabels, encoding, formats, dataset_name, dataset_label,
                  overwrite, in_place, catalog, platform, informats, keep_encoding = missing(encoding))
}

# XPORT version 5 and 8, version 0 is CPORT
write_transport <- function(dat, filepath, version, varlabels, encoding, formats, dataset_name, dataset_label,
                            overwrite, in_place, catalog, platform, informats, keep_encoding, compress = TRUE) {

  # CPORT files hold catalogs as well, XPORT files only data sets
  if (version == 0 && inherits(dat, "sas7bcat")) {
    if (!missing(varlabels) || !missing(formats) || !missing(informats) || !missing(dataset_label))
      stop("labels and formats can only be given for a data set")
    dat <- list(dat)
    names(dat) <- if (missing(dataset_name)) "FORMATS" else dataset_name
    return(write_transport(dat, filepath, version, encoding = encoding, overwrite = overwrite, in_place = in_place,
                           catalog = catalog, platform = platform, keep_encoding = keep_encoding, compress = compress))
  }

  extension <- if (version == 0) ".cpt" else ".xpt"
  check_string(filepath, "filepath")
  check_flag(catalog, "catalog")
  check_flag(overwrite, "overwrite")
  check_flag(in_place, "in_place")
  to <- sas_write_encoding(encoding)$name
  filepath <- path.expand(filepath)
  catalog_path <- paste0(file_stem(filepath, extension), ".sas7bcat")
  if (!overwrite && file.exists(filepath)) stop("file already exists: ", filepath)
  if (version != 0 && catalog && file.exists(catalog_path) && !(overwrite && in_place))
    stop("catalog already exists, use in_place = TRUE to replace it: ", catalog_path)
  value_labels <- list()
  limit_name <- if (version == 5) 8 else 32

  # strings read with recode = FALSE are written as they were stored
  sources <- if (is.data.frame(dat) || !is.list(dat)) list(dat) else dat
  raw <- vapply(sources, function(d) isFALSE(attr(d, "recode")), NA)
  if (any(raw)) {
    if (catalog) stop("a catalog requires data read with recode = TRUE")
    stored_in <- vapply(sources[raw], function(d) {
      known <- !inherits(try(sas_write_encoding(attr(d, "encoding")), silent = TRUE), "try-error")
      if (known) sas_write_encoding(attr(d, "encoding"))$name else "ISO-8859-1"
    }, "")
    # all bytes stay if no other encoding is asked for and no data set was converted
    same <- all(raw) && length(unique(stored_in)) == 1 && (keep_encoding || to == stored_in[1])
    sources[raw] <- Map(function(d, from) {
      if (!inherits(d, "sas7bcat")) return(stored_strings(d, from, same))
      parts <- attributes(d)
      d <- stored_strings(unclass(d), from, same)
      for (part in intersect(c("pictures", "informats", "entries"), names(parts))) attr(d, part) <- parts[[part]]
      names(d) <- stored_strings(parts$names, from, same)
      structure(d, class = "sas7bcat")
    }, sources[raw], stored_in)
    # the encoding named in the file
    named <- if (same) stored_in[1] else to
    if (same) {
      if (!missing(varlabels)) varlabels <- stored_strings(varlabels, stored_in[1], same)
      if (!missing(dataset_name)) dataset_name <- stored_strings(dataset_name, stored_in[1], same)
      if (!missing(dataset_label)) dataset_label <- stored_strings(dataset_label, stored_in[1], same)
      if (!missing(formats)) names(formats) <- stored_strings(names(formats), stored_in[1], same)
      if (!missing(informats)) names(informats) <- stored_strings(names(informats), stored_in[1], same)
      if (!is.data.frame(dat) && is.list(dat)) names(sources) <- stored_strings(names(dat), stored_in[1], same)
      to <- "ISO-8859-1"
    }
    dat <- if (is.data.frame(dat) || !is.list(dat)) sources[[1]] else sources
  }

  if (!any(raw)) named <- to
  if (!length(named)) named <- to

  single <- is.data.frame(dat) || !is.list(dat)
  if (single) {
    # the name of the data read or of the file, as far as it fits
    if (missing(dataset_name)) {
      dataset_name <- attr(dat, "dataset")
      if (!isTRUE(nzchar(dataset_name)) || nchar(dataset_name, "bytes") > limit_name) {
        if (!isTRUE(nzchar(dataset_name))) dataset_name <- file_stem(basename(filepath), extension)
        chars <- strsplit(toupper(dataset_name), "")[[1]]
        chars[!chars %in% c(LETTERS, 0:9, "_")] <- "_"
        if (!length(chars) || chars[1] %in% 0:9) chars <- c("_", chars)
        dataset_name <- paste(chars[seq_len(min(length(chars), limit_name))], collapse = "")
      }
    }
    check_string(dataset_name, "dataset_name")
    sets <- list(as.data.frame(dat))
    names(sets) <- dataset_name
  } else {
    if (!missing(varlabels) || !missing(formats) || !missing(informats) || !missing(dataset_name) || !missing(dataset_label))
      stop("labels, formats and names can only be given for a single data set")
    sets <- lapply(dat, function(d) if (version == 0 && inherits(d, "sas7bcat")) d else as.data.frame(d))
    if (!length(sets) || is.null(names(sets)) || any(!nzchar(names(sets))) || anyDuplicated(toupper(names(sets))))
      stop("dat must be a list of data sets with unique names")
  }

  limit_label <- if (version == 5) 40 else 256
  limit_string <- if (version == 5) 200 else 32767

  now <- as.POSIXlt(Sys.time())
  stamp <- sprintf("%02d%s%02d:%02d:%02d:%02d", now$mday, toupper(month.abb[now$mon + 1]), now$year %% 100,
                   now$hour, now$min, as.integer(now$sec))

  members <- vector("list", length(sets))

  # new formats must not take the names of those in catalogs of the file
  given_catalogs <- vapply(sets, inherits, NA, "sas7bcat")
  if (catalog) for (d in sets[given_catalogs]) value_labels <- c(value_labels, unclass(d))
  known_formats <- length(value_labels)

  for (m in seq_along(sets)) {
    d <- sets[[m]]
    if (given_catalogs[m]) {
      catalog_name <- to_sas_encoding(toupper(names(sets)[m]), to)
      if (is.na(catalog_name) || nchar(catalog_name, "bytes") > limit_name)
        stop("catalog names are limited to ", limit_name, " bytes: ", names(sets)[m])
      if (length(attr(d, "pictures")) || length(attr(d, "informats")) || NROW(attr(d, "entries")))
        warning("only value formats of ", names(sets)[m], " are written")
      members[[m]] <- list(name = catalog_name, formats = prepare_formats(d, to))
      next
    }
    k <- ncol(d)
    n <- nrow(d)
    # without variables the format cannot hold any rows
    if ((k < 1 && n > 0) || k > 32767) stop("number of columns must be between 1 and 32767")

    member_name <- to_sas_encoding(names(sets)[m], to)
    if (is.na(member_name) || nchar(member_name, "bytes") > limit_name)
      stop("data set names are limited to ", limit_name, " bytes: ", names(sets)[m])

    label_set <- attr(d, "dataset_label")
    if (single && !missing(dataset_label)) label_set <- dataset_label
    if (is.null(label_set)) label_set <- ""
    check_string(label_set, "dataset_label")
    if (!validUTF8(enc2utf8(label_set))) stop("dataset_label cannot be represented in ", to)
    label_set <- replace_unknown(label_set, to)
    limit_set <- if (version == 0) 256 else 40
    if (nchar(to_sas_encoding(label_set, to), "bytes") > limit_set)
      warning("dataset_label is shortened to ", limit_set, " bytes")
    label_set <- to_sas_encoding(shorten_to(label_set, limit_set, to), to)

    # attributes of data read from a file belong to its variables by name
    from <- match(names(d), attr(d, "varnames"))
    file_attr <- function(which, empty) {
      value <- attr(d, which)[from]
      if (!length(value)) return(rep(empty, k))
      value[is.na(value)] <- empty
      value
    }
    labels <- file_attr("labels", "")
    if (single && !missing(varlabels)) {
      if (length(varlabels) != k) stop("varlabels must have one entry per column")
      labels <- varlabels
      labels[is.na(labels)] <- ""
    }
    format <- file_attr("formats", "")
    informat <- file_attr("informats", "")
    colwidth <- file_attr("colwidth", 0L)
    justify <- file_attr("justify", 0L)
    set_type <- attr(d, "filetype")
    if (!isTRUE(set_type != "DATA" && nchar(set_type, "bytes") <= 8)) set_type <- ""

    # times of a file are read as strings hh:mm:ss
    types_file <- file_attr("vartyps", 0L)
    for (j in which(types_file == 1 & vapply(d, is.character, NA))) {
      parsed <- parse_format(format[j])
      if (is.null(parsed) || !tolower(parsed$name) %in% time_formats) next
      x <- d[[j]]
      negative <- startsWith(x, "-") %in% TRUE
      parts <- strsplit(substring(x, 1 + negative), ":", fixed = TRUE)
      ok <- lengths(parts) == 3
      secs <- rep(NA_real_, length(x))
      secs[ok] <- colSums(matrix(suppressWarnings(as.numeric(unlist(parts[ok]))), nrow = 3) * c(3600, 60, 1))
      secs[negative] <- -secs[negative]
      if (all(!is.na(secs) | x %in% c(NA, ""))) d[[j]] <- as.difftime(secs, units = "secs")
    }

    if (catalog) {
      given_formats <- if (single && !missing(formats)) names(formats) else character()
      names(given_formats) <- given_formats
      converted <- value_formats(d, given_formats, value_labels, limit_name)
      added <- setdiff(names(converted$formats), given_formats)
      format[match(added, names(d))] <- converted$formats[added]
      d <- converted$data
      value_labels <- converted$value_labels
    }

    ff <- vapply(d, is.factor, NA)
    d[ff] <- lapply(d[ff], as.character)
    supported <- vapply(d, function(x) {
      is.null(dim(x)) && !inherits(x, "integer64") &&
        (is.numeric(x) || is.character(x) || is.logical(x) || inherits(x, c("Date", "POSIXt")) ||
           (inherits(x, "difftime") && units(x) %in% c("secs", "mins", "hours")))
    }, NA)
    if (!all(supported)) stop("unsupported column type: ", paste(names(d)[!supported], collapse = ", "))
    is_chr <- vapply(d, is.character, NA)

    # formats of the file are kept if they still fit the type of the column
    same_type <- types_file == ifelse(is_chr, 2L, 1L)
    format[nzchar(format) & startsWith(format, "$") != is_chr & !same_type] <- ""
    informat[nzchar(informat) & startsWith(informat, "$") != is_chr & !same_type] <- ""

    # dates and times need a format to be recognized
    kind <- vapply(d, function(x) {
      if (inherits(x, "Date")) "date" else if (inherits(x, "POSIXt")) "datetime" else
        if (inherits(x, "difftime")) "time" else ""
    }, "")
    for (j in which(nzchar(kind))) {
      parsed <- parse_format(format[j])
      fits <- list(date = date_formats, datetime = datetime_formats, time = time_formats)[[kind[j]]]
      if (is.null(parsed) || !tolower(parsed$name) %in% fits)
        format[j] <- c(date = "DATE9.", datetime = "DATETIME19.", time = "TIME8.")[[kind[j]]]
    }

    for (given in c("formats", "informats")) {
      if (!single || (given == "formats" && missing(formats)) || (given == "informats" && missing(informats))) next
      value <- if (given == "formats") formats else informats
      if (!is.character(value) || is.null(names(value)) || anyNA(match(names(value), names(d))))
        stop(given, " must be a character vector named after columns")
      if (given == "formats") format[match(names(value), names(d))] <- value else informat[match(names(value), names(d))] <- value
    }

    names_enc <- to_sas_encoding(names(d), to)
    if (anyNA(names_enc) || any(!nzchar(names_enc)) || any(nchar(names_enc, "bytes") > limit_name) ||
          anyDuplicated(toupper(names(d))))
      stop("variable names must be unique and have 1 to ", limit_name, " bytes")

    labels_enc <- to_sas_encoding(labels, to)
    if (anyNA(labels_enc)) stop("variable labels cannot be represented in ", to)
    long <- nchar(labels_enc, "bytes") > limit_label
    if (any(long)) {
      warning("labels are shortened to ", limit_label, " bytes: ", paste(names(d)[long], collapse = ", "))
      labels_enc[long] <- to_sas_encoding(shorten_to(labels[long], limit_label, to), to)
    }

    # name, width and decimals of formats and informats
    parts <- list()
    for (given in c("format", "informat")) {
      value <- if (given == "format") format else informat
      name <- full <- character(k)
      w <- dec <- integer(k)
      for (j in which(nzchar(value))) {
        parsed <- parse_format(value[j])
        if (is.null(parsed) || parsed$width > 32767 || parsed$decimals > 32767) stop("invalid ", given, ": ", value[j])
        name[j] <- to_sas_encoding(toupper(parsed$name), to)
        full[j] <- to_sas_encoding(toupper(value[j]), to)
        w[j] <- parsed$width
        dec[j] <- parsed$decimals
        if (is.na(name[j]) || nchar(name[j], "bytes") > limit_name)
          stop(given, " names are limited to ", limit_name, " bytes: ", value[j])
      }
      parts[[given]] <- list(name = name, full = full, width = w, decimals = dec)
    }

    # values of each column, numbers as stored by SAS, strings in the encoding
    values <- vector("list", k)
    kinds <- vector("list", k)
    types <- attr(d, "missing")
    for (j in seq_len(k)) {
      x <- d[[j]]
      if (is_chr[j]) {
        x <- to_sas_encoding(x, to)
        if (any(is.na(x) & !is.na(d[[j]]))) stop(names(d)[j], ": strings cannot be converted to ", to)
        colwidth[j] <- max(1L, nchar(x[!is.na(x)], "bytes"), colwidth[j])
        if (colwidth[j] > limit_string) stop(names(d)[j], ": strings are limited to ", limit_string, " bytes")
        values[[j]] <- x
      } else {
        values[[j]] <- as.double(
          if (kind[j] == "date") as_date(x) else if (kind[j] == "datetime") as_datetime(x) else
            if (kind[j] == "time") as.numeric(x, units = "secs") else x
        )
        code <- types[[names(d)[j]]]
        if (length(code) == n) kinds[[j]] <- as.integer(code)
      }
    }

    # the order of a sort by SAS, if the variables are still there
    sort_position <- integer(k)
    sorted <- attr(d, "sortedby")
    if (version == 0 && isTRUE(sorted$validated) && identical(sorted$sortseq, "")) {
      by <- match(sorted$by, names(d))
      if (length(by) && length(by) <= 127 && !anyNA(by) && !anyDuplicated(by))
        sort_position[by] <- seq_along(by) * ifelse(sorted$descending, -1L, 1L)
    }
    # the collation rules of a linguistic sort are not known
    if (version == 0 && isTRUE(sorted$validated) && isTRUE(nzchar(sorted$sortseq)))
      warning("sort orders with a collating sequence are not written")

    # integrity constraints and indexes of CPORT files
    constraints <- list()
    constraint_columns <- list()
    indexes <- list()
    index_columns <- list()
    index_names <- character()
    index_flags <- integer()
    # column attributes: 1 simple index, 2 part of a composite index
    indexed <- integer(k)
    # 1 no missing values, 2 unique index of this variable alone
    variable_flags <- integer(k)
    has_constraints <- has_indexes <- FALSE
    if (version == 0) {
      set_names <- toupper(names(sets)[!given_catalogs])
      has_check <- has_foreign <- FALSE
      for (con in attr(sets[[m]], "constraints")) {
        type <- con$type
        # a foreign key of another data set, which is written with that one
        if (identical(type, "referential")) next
        if (identical(type, "check")) {
          has_check <- TRUE
          next
        }
        codes <- c("unique" = 1L, "not null" = 4L, "primary key" = 8L, "foreign key" = 16L)
        flags <- c("unique" = 129L, "not null" = 4L, "primary key" = 136L, "foreign key" = 176L)
        if (!isTRUE(type %in% names(codes))) stop("unknown type of integrity constraint: ", type)
        columns <- match(con$columns, names(d))
        if (anyNA(columns)) next
        if (!length(columns) || (type == "not null" && length(columns) != 1))
          stop("invalid columns of the integrity constraint ", con$name)
        flags <- flags[[type]]
        if (!is.null(con$msgtype)) {
          if (!identical(con$msgtype, "user")) stop("msgtype of an integrity constraint must be \"user\"")
          flags <- flags + 4096L
        }
        has_constraints <- TRUE
        if (type %in% c("not null", "primary key")) variable_flags[columns] <- bitwOr(variable_flags[columns], 1L)
        if (type != "not null") {
          # these constraints have an index, which has no span of its own
          has_indexes <- TRUE
          indexed[columns] <- bitwOr(indexed[columns], if (length(columns) > 1) 2L else 1L)
          constraint_columns <- c(constraint_columns, list(con$columns))
          if (type != "foreign key" && length(columns) == 1) variable_flags[columns] <- bitwOr(variable_flags[columns], 2L)
        }
        message <- if (is.null(con$message)) "" else con$message
        strings <- to_sas_encoding(c(con$name, message), to)
        if (length(strings) != 2 || anyNA(strings) || !nzchar(strings[1]) || nchar(strings[1], "bytes") > 32)
          stop("integrity constraints need a name of up to 32 bytes and a message which can be represented in ", to)
        prepared <- list(type = codes[[type]], flags = flags, name = strings[1], message = strings[2],
                         columns = columns, on_delete = 0L, on_update = 0L, key = "", libref = "", member = "")
        if (type == "foreign key") {
          references <- strsplit(to_sas_encoding(as.character(con$references), to), ".", fixed = TRUE)
          actions <- c("restrict" = 1L, "cascade" = 2L, "set null" = 4L)
          key <- to_sas_encoding(as.character(con$key), to)
          if (length(references) != 1 || length(references[[1]]) != 2 || length(key) != 1 ||
                !isTRUE(con$on_delete %in% names(actions)) || !isTRUE(con$on_update %in% names(actions)) ||
                any(nchar(c(key, references[[1]]), "bytes") > c(32, 8, 32)))
            stop("invalid foreign key: ", con$name)
          # as SAS, which writes them only into files of a whole library
          if (!toupper(strsplit(con$references, ".", fixed = TRUE)[[1]][2]) %in% set_names) {
            has_foreign <- TRUE
            next
          }
          prepared$on_delete <- actions[[con$on_delete]]
          prepared$on_update <- actions[[con$on_update]]
          prepared$key <- key
          prepared$libref <- references[[1]][1]
          prepared$member <- references[[1]][2]
        }
        constraints <- c(constraints, list(prepared))
      }
      if (has_check) warning("check constraints are not written")
      if (has_foreign) warning("foreign keys are only written together with the data set they refer to")

      indexes <- as.list(attr(sets[[m]], "indexes"))
      for (property in c("unique", "nomiss")) {
        value <- attr(indexes, property)
        if (!is.null(value) && (!is.logical(value) || length(value) != length(indexes) || anyNA(value)))
          stop("the attributes unique and nomiss of indexes need TRUE or FALSE for every index")
      }
      given_names <- names(indexes)
      if (is.null(given_names)) given_names <- character(length(indexes))
      for (i in seq_along(indexes)) {
        variables <- indexes[[i]]
        if (!is.character(variables) || !length(variables) || anyDuplicated(variables))
          stop("indexes must be a list of variable names")
        columns <- match(variables, names(d))
        if (anyNA(columns) || any(vapply(constraint_columns, identical, NA, variables))) next
        index_name <- to_sas_encoding(if (length(columns) == 1) variables else given_names[i], to)
        if (is.na(index_name) || !nzchar(index_name) || nchar(index_name, "bytes") > 32)
          stop("composite indexes need a name of up to 32 bytes")
        unique_index <- isTRUE(attr(indexes, "unique")[i])
        nomiss_index <- isTRUE(attr(indexes, "nomiss")[i])
        index_columns <- c(index_columns, list(columns))
        index_names <- c(index_names, index_name)
        index_flags <- c(index_flags, 16L + 2L * unique_index + 4L * nomiss_index)
        has_indexes <- TRUE
        indexed[columns] <- bitwOr(indexed[columns], if (length(columns) > 1) 2L else 1L)
        if (length(columns) == 1) variable_flags[columns] <- bitwOr(variable_flags[columns], 2L * unique_index + nomiss_index)
      }
      # SAS marks a data set with a foreign key, also if it is not written
      has_constraints <- has_constraints || has_foreign
      has_indexes <- has_indexes || has_foreign
    }

    members[[m]] <- list(
      sort = sort_position, nodupkey = isTRUE(sorted$nodupkey), noduprecs = isTRUE(sorted$noduprecs), name = member_name, label = label_set, type = set_type, justify = as.integer(justify), rows = n, data = values, missing = kinds,
      names = names_enc, labels = labels_enc, colwidth = as.integer(colwidth),
      format = parts$format$name, format_full = parts$format$full,
      format_width = parts$format$width, format_decimals = parts$format$decimals,
      informat = parts$informat$name, informat_full = parts$informat$full,
      informat_width = parts$informat$width, informat_decimals = parts$informat$decimals,
      indexed = indexed, variable_flags = variable_flags, has_indexes = has_indexes,
      has_constraints = has_constraints, constraints = constraints, index_columns = index_columns,
      index_names = index_names, index_flags = index_flags
    )
  }

  # CPORT files hold the new formats in a catalog of their own
  if (version == 0 && length(value_labels) > known_formats) {
    new_formats <- value_labels[seq.int(known_formats + 1, length(value_labels))]
    at <- which(given_catalogs & toupper(names(sets)) == "FORMATS")
    if (length(at)) {
      members[[at[1]]]$formats <- c(members[[at[1]]]$formats, prepare_formats(new_formats, to))
    } else {
      members <- c(members, list(list(name = "FORMATS", formats = prepare_formats(new_formats, to))))
    }
  }
  if (version == 0) catalog <- FALSE

  # fail before anything is written
  if (catalog) {
    check <- tempfile()
    write_cat(value_labels, check, platform, encoding = to)
    unlink(check)
  }

  # an existing file is only replaced by a complete one
  out <- write_target(filepath, in_place)
  on.exit(unlink(out$target))
  if (version == 0) {
    writecport(out$target, cport_encoding(named), compress, members, as_datetime(Sys.time()), stamp)
  } else {
    writexpt(out$target, version, stamp, members)
  }
  finish_target(out)
  if (catalog) write_cat(value_labels, catalog_path, platform, in_place = in_place, encoding = to)

  invisible(filepath)
}

#' @rdname write_xpt
#' @aliases write.xpt
#' @description `write.xpt()` is the same function as `write_xpt()`.
#' @export
write.xpt <- write_xpt
