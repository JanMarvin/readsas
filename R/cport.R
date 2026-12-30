# the names of encodings in CPORT files
cport_encodings <- c(
  utf8 = "UTF-8", wlt1 = "windows-1252", wlt2 = "windows-1250", wcyr = "windows-1251",
  wgrk = "windows-1253", wtur = "windows-1254", wheb = "windows-1255", warb = "windows-1256",
  wbal = "windows-1257", wvie = "windows-1258", lat1 = "ISO-8859-1", lat2 = "ISO-8859-2",
  lat9 = "ISO-8859-15", ansi = "US-ASCII", zeuc = "GBK", jeuc = "EUC-JP", sjis = "CP932"
)

cport_encoding <- function(encoding) {
  known <- vapply(cport_encodings, function(x) {
    resolved <- try(sas_write_encoding(x), silent = TRUE)
    !inherits(resolved, "try-error") && resolved$name == encoding
  }, NA)
  if (!any(known)) stop("CPORT files cannot be written in ", encoding)
  names(cport_encodings)[which(known)[1]]
}

#' Read SAS CPORT files
#'
#' @description Reads the transport files of `PROC CPORT`, compressed or not.
#' SAS does not publish this format. Data sets are returned as data frames,
#' format catalogs as returned by [read_cat()].
#'
#' @param member numbers or names of the data sets and catalogs to read, by
#' default all
#' @param catalog formats to turn values into factors: `TRUE` for those in the
#' file itself, otherwise as for [read_sas()]
#' @param select_rows,select_cols,where rows and variables to read as for
#' [read_sas()], they apply to each data set
#' @param encoding encoding of the strings, by default the one named in the file
#' @inheritParams read_xpt
#'
#' @return a named list of data frames with attributes like those of
#' [read_sas()], among them `sortedby`, `indexes` and `constraints`, and of
#' catalogs of class `sas7bcat`. Extended attributes with character values are
#' in the attribute `xattr`, a named character vector, of the data frame and of
#' its columns. They are not written.
#'
#' @examples
#' fl <- tempfile(fileext = ".cpt")
#' write_cpt(list(CARS = cars, IRIS = iris), fl)
#' str(read_cpt(fl), max.level = 1)
#'
#' @export
read_cpt <- function(file, convert_dates = TRUE, recode = TRUE,
                       select_rows = NULL, select_cols = NULL, rownames = FALSE,
                       empty_to_na = FALSE, convert = FALSE, missing_type = FALSE,
                       member = NULL, encoding = NULL, catalog = NULL,
                       where = NULL) {

  check_flag(convert_dates, "convert_dates")
  check_flag(recode, "recode")
  check_flag(rownames, "rownames")
  check_flag(empty_to_na, "empty_to_na")
  check_flag(convert, "convert")
  check_flag(missing_type, "missing_type")
  if (!is.null(encoding)) encoding <- sas_write_encoding(encoding)$name
  if (!is.null(where) && !is.null(select_rows)) stop("use either select_rows or where")
  if (!is.null(select_rows)) {
    if (!is.numeric(select_rows) || anyNA(select_rows) || any(select_rows < 0))
      stop("select_rows must be numbers >= 0")
    select_rows <- unique(sort(trunc(as.numeric(select_rows))))
  }
  if (!is.null(select_cols) && !is.numeric(select_cols) && !is.character(select_cols))
    stop("select_cols must be of type character or numeric")

  input <- get.filepath(file)
  if (input$temporary) on.exit(unlink(input$path))

  cport <- readcport(input$path, convert)
  members <- character(length(cport$is_catalog))
  members[!cport$is_catalog] <- vapply(cport$sets, function(x) x$member, "")
  members[cport$is_catalog] <- cport$catalog_names

  wanted <- seq_along(members)
  if (is.numeric(member)) {
    wanted <- member
    if (anyNA(match(wanted, seq_along(members)))) stop("there is no member ", paste(member, collapse = ", "))
  } else if (!is.null(member)) {
    wanted <- match(toupper(member), toupper(members))
    if (anyNA(wanted)) stop("there is no member ", paste(member[is.na(wanted)], collapse = ", "))
  }

  # catalogs do not name their encoding, the data sets of the file do
  from_sets <- unique(unname(cport_encodings[vapply(cport$sets, function(x) x$encoding, "")]))
  from_catalog <- encoding
  if (is.null(from_catalog) && length(from_sets) == 1 && !is.na(from_sets) && from_sets != "US-ASCII")
    from_catalog <- sas_write_encoding(from_sets)$name
  catalogs <- lapply(cport$catalogs, function(x) {
    res <- catalog_object(x, if (recode) from_catalog)
    if (!recode) attr(res, "recode") <- FALSE
    if (!is.null(from_catalog)) attr(res, "encoding") <- from_catalog
    res
  })

  if (isTRUE(catalog)) {
    catalog <- list()
    for (x in catalogs) catalog <- c(catalog, unclass(x))
  } else if (is.character(catalog)) {
    catalog <- read_cat(catalog, encoding = if (recode) from_catalog)
  }

  # the number of each member among those of its kind
  number <- ifelse(cport$is_catalog, cumsum(cport$is_catalog), cumsum(!cport$is_catalog))

  res <- lapply(wanted, function(i) {
    if (cport$is_catalog[i]) return(catalogs[[number[i]]])
    set <- cport$sets[[number[i]]]


    from <- if (!is.null(encoding)) encoding else unname(cport_encodings[set$encoding])
    if (is.na(from)) {
      warning("unknown encoding ", set$encoding, " of ", set$member)
      from <- NULL
    } else {
      from <- sas_write_encoding(from)$name
    }
    # US-ASCII sessions store bytes beyond it as well
    if (identical(from, "US-ASCII") && is.null(encoding)) from <- NULL

    names_utf8 <- if (recode && !is.null(from)) to_utf8(set$names, from) else set$names

    columns <- seq_along(set$data)
    if (!is.null(select_cols)) columns <- transport_columns(select_cols, enc2utf8(names_utf8))

    set$members <- members
    set$member <- match(set$member, members)
    set$created <- set$modified <- ""
    set$sasfile <- ""
    set$sasrel <- cport$sasrel
    set$osname <- cport$osname

    rows <- NULL
    if (!is.null(select_rows)) {
      if (length(select_rows) && select_rows[length(select_rows)] > set$rows)
        warning("row > ", set$rows, " selected. Reducing select_rows")
      rows <- select_rows[select_rows >= 1 & select_rows <= set$rows]
    }
    if (!is.null(where)) {
      check_where(where, enc2utf8(names_utf8))
      key_columns <- match(names(where), enc2utf8(names_utf8))
      key_set <- set
      for (part in c("data", "missing", "names", "labels", "format", "format_width", "format_decimals",
                     "informat", "informat_width", "informat_decimals", "type", "width"))
        key_set[[part]] <- set[[part]][key_columns]
      key_set$justify <- integer(length(key_columns))
      rows <- where_rows(where, transport_frame(key_set, FALSE, recode, FALSE, FALSE, FALSE, NULL, from))
    }
    if (!is.null(rows)) {
      set$data <- lapply(set$data, function(x) x[rows])
      set$missing <- lapply(set$missing, function(x) x[rows])
      set$rows <- length(rows)
    }

    sort_key <- set$sort
    for (part in c("data", "missing", "names", "labels", "format", "format_width", "format_decimals",
                   "informat", "informat_width", "informat_decimals", "type", "width"))
      set[[part]] <- set[[part]][columns]

    set$justify <- integer(length(columns))

    data <- transport_frame(set, convert_dates, recode, rownames, empty_to_na, missing_type, rows, from, catalog)
    attr(data, "members") <- if (recode && !is.null(from)) to_utf8(members, from) else members
    attr(data, "compression") <- if (set$compression == "NO") "" else set$compression

    all_names <- if (recode && !is.null(from)) names_utf8 else set$names
    if (!is.null(select_cols)) all_names <- names_utf8
    keys <- which(sort_key != 0)
    if (length(keys)) {
      keys <- keys[order(abs(sort_key[keys]))]
      attr(data, "sortedby") <- list(by = all_names[keys], descending = sort_key[keys] < 0,
                                     validated = TRUE, nodupkey = set$nodupkey, noduprecs = set$noduprecs,
                                     sortseq = set$sortseq)
    }
    # as in data sets: the variables of every index, composite indexes are named
    indexes <- lapply(set$index_columns, function(x) all_names[x])
    index_names <- if (recode && !is.null(from)) to_utf8(set$index_names, from) else set$index_names
    names(indexes) <- ifelse(lengths(indexes) == 1, "", index_names)
    keep <- vapply(indexes, function(x) all(x %in% names(data)), NA)
    indexes <- indexes[keep]
    if (length(indexes)) {
      attr(indexes, "unique") <- bitwAnd(set$index_flags[keep], 2L) > 0
      attr(indexes, "nomiss") <- bitwAnd(set$index_flags[keep], 4L) > 0
      attr(data, "indexes") <- indexes
    }
    # the constraints with the names of their variables, whether selected or not
    constraints <- lapply(set$constraints, function(con) {
      con$columns <- all_names[con$columns]
      if (recode && !is.null(from)) {
        for (field in c("name", "message", "key", "references"))
          if (!is.null(con[[field]])) con[[field]] <- to_utf8(con[[field]], from)
      }
      con
    })
    if (length(constraints)) attr(data, "constraints") <- constraints
    # extended attributes of the data set and of the selected variables
    attribute_names <- set$attribute_names
    values <- set$attribute_values
    if (recode && !is.null(from)) {
      attribute_names <- to_utf8(attribute_names, from)
      values <- to_utf8(values, from)
    }
    column <- set$attribute_columns
    if (anyNA(column)) warning("extended attributes of unknown variables of ", members[i], " are not read")
    repeated <- duplicated(data.frame(column, attribute_names))
    if (any(repeated)) warning("repeated extended attributes of ", members[i], " are not read")
    keep <- !is.na(column) & !repeated
    for (position in unique(column[keep])) {
      of_column <- keep & column %in% position
      value <- structure(values[of_column], names = attribute_names[of_column])
      if (position == 0) {
        attr(data, "xattr") <- value
      } else if (all_names[position] %in% names(data)) {
        attr(data[[all_names[position]]], "xattr") <- value
      }
    }
    data
  })
  all_members <- members
  if (recode) all_members <- vapply(seq_along(members), function(i) {
    if (!cport$is_catalog[i] || is.null(from_catalog)) members[i] else to_utf8(members[i], from_catalog)
  }, "")
  names(res) <- all_members[wanted]
  data_sets <- !cport$is_catalog[wanted]
  names(res)[data_sets] <- vapply(res[data_sets], attr, "", "dataset")

  res
}

#' @rdname read_cpt
#' @aliases read.cpt
#' @description `read.cpt()` is the same function as `read_cpt()`.
#' @export
read.cpt <- read_cpt

#' Write SAS CPORT files
#'
#' @description Writes data sets in the format of `PROC CPORT`, to be restored
#' with `PROC CIMPORT`. SAS does not publish this format. Prefer [write_xpt()]
#' where a published format is wanted.
#'
#' @param compress if `TRUE` runs of blanks and zero bytes are compressed, as
#' SAS does by default
#' @inheritParams write_xpt
#'
#' @param catalog if `TRUE` factors and labelled variables are written as numbers
#' or strings with value formats, which are stored in the catalog `FORMATS` of
#' the file
#'
#' @details `dat` is a data frame, a catalog as returned by [read_cat()] or a
#' named list of both. Of catalogs only value formats are written. Names are
#' limited to 32 bytes, labels to 256 and strings to 32767.
#'
#' Indexes and integrity constraints are taken from the attributes `indexes`,
#' with `unique` and `nomiss`, and `constraints` as [read_cpt()] returns them.
#' Not written are check constraints, whose compiled condition is not known, and
#' sort orders with a collating sequence. As SAS does, foreign keys are only
#' written if the data set they refer to is part of the file.
#'
#' @return the path of the file, invisibly
#'
#' @examples
#' fl <- tempfile(fileext = ".cpt")
#' write_cpt(mtcars, fl)
#' head(read_cpt(fl)[[1]])
#'
#' @export
write_cpt <- function(dat, filepath, compress = TRUE, varlabels, encoding = "UTF-8", formats,
                        dataset_name, dataset_label, overwrite = TRUE, in_place = FALSE, informats,
                        catalog = FALSE) {

  check_flag(compress, "compress")
  keep_encoding <- missing(encoding)
  if (keep_encoding) {
    # of a list the encoding all data sets share
    sources <- if (is.data.frame(dat) || inherits(dat, "sas7bcat") || !is.list(dat)) list(dat) else dat
    stored <- unique(unlist(lapply(sources, attr, "encoding")))
    if (!inherits(try(cport_encoding(sas_write_encoding(stored)$name), silent = TRUE), "try-error"))
      encoding <- stored
  }

  write_transport(dat, filepath, 0L, varlabels, encoding, formats, dataset_name, dataset_label,
                  overwrite, in_place, catalog, "linux", informats, keep_encoding = keep_encoding, compress = compress)
}

#' @rdname write_cpt
#' @aliases write.cpt
#' @description `write.cpt()` is the same function as `write_cpt()`.
#' @export
write.cpt <- write_cpt
