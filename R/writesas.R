#' Write a SAS data set
#'
#' @description Writes a data frame as a sas7bdat file. The file can be read by
#' SAS and other software. Some older SAS releases cannot read these files.
#'
#' @details Data read with [read_sas()] is written with the formats, informats,
#' variable labels, lengths, data set name and label, encoding, compression and
#' page sizes of the file it was read from, so that the new file looks like the
#' original. These are stored as attributes of the data frame. Selecting columns
#' with `[` removes them, selecting rows keeps them. Arguments of `write_sas()`
#' take precedence over the attributes.
#'
#' Not carried over are constraints, passwords of the original, deleted rows,
#' fractions of seconds of times and the date part of values with a `TOD`
#' format. Of the sort information only the key variables and their direction
#' are written again, see `sortedby`.
#'
#' `Date`, `POSIXct` and `hms` columns get a SAS date, datetime and time format.
#' `POSIXct` columns are written as UTC times. Other columns use a format
#' depending on their type. These defaults can be changed with the options
#' `readsas.numeric_format`, `readsas.character_format`, `readsas.date_format`,
#' `readsas.datetime_format`, `readsas.time_format` and `readsas.raw_format`,
#' e.g. `options(readsas.date_format = "yymmddn8.")`.
#'
#' @param dat data frame to save
#' @param filepath path of the file to write
#' @param compress `0` writes an uncompressed file, `1` uses run length encoding
#' (SAS `compress=char`), `2` uses Ross data compression (SAS
#' `compress=binary`). Like SAS, the file is not compressed if the rows are too
#' short to benefit from it. In a sequential file every row is compressed on its
#' own.
#' @param debug print debug information
#' @param bit32 if `TRUE` a 32 bit file is written
#' @param varlabels optional variable labels, one per column
#' @param size optional size of header and pages in bytes: one value for header
#' and page size, or two
#' @param encoding encoding of the strings in the file, a name such as
#' `"latin1"`, `"windows-1250"` or `"Shift_JIS"` or the code SAS uses for it.
#' The default 20 is UTF-8, 62 is windows-1252. Encodings have to be compatible
#' with ASCII. It is an error if strings or names cannot be represented.
#' @param formats optional named character vector of SAS formats, e.g.
#' `c(d = "date9.", x = "8.2")`. Only the columns to change have to be named.
#' Formats which SAS does not know are written with a warning, SAS needs a
#' format catalog to read such a file.
#' @param dataset_name name stored in the file, defaults to the file name
#' without the extension in upper case
#' @param dataset_label optional label of the data set
#' @param overwrite if `TRUE` an existing file is replaced, otherwise it is an
#' error
#' @param in_place by default a temporary file is written next to `filepath` and
#' renamed once it is complete, a failed or interrupted write leaves an existing
#' file as it was. If `TRUE` the file is written directly, which needs less disk
#' space and keeps its owner and permissions. It is also required to replace an
#' existing format catalog, see `catalog`.
#' @param password optional passwords of the data set. A single unnamed value is
#' used to read, write and alter it (like SAS `pw=`), otherwise name them, e.g.
#' `c(read = "abc", write = "def")`. A password has up to 8 letters, digits or
#' underscores, does not start with a digit and is not case sensitive. The data
#' is not encrypted: SAS asks for the password, other software, including
#' [read_sas()], can read the file without it. An existing file with a password
#' is only replaced if the new passwords match its own or if the new file has
#' none.
#' @param catalog if `TRUE`, factors are written as their integer codes and
#' columns with a `labels` attribute (a named vector of values, e.g. labelled
#' vectors of other packages) as their values. The labels are written into a
#' format catalog next to the data set, with the extension `.sas7bcat`. An
#' existing catalog is only replaced with `in_place = TRUE`, otherwise it is an
#' error. Columns named in `formats` are not changed. The catalog is not
#' password protected. To use it, SAS needs e.g.
#' `options fmtsearch=(libref.filename);`.
#' @param platform the platform the data set and the catalog are written for:
#' `"linux"`, `"windows"` for 64 bit Windows or `"windows32"` for 32 bit
#' Windows, see also [write_cat()]. 64 bit Windows stores the integers of data
#' sets with 4 bytes, as 32 bit platforms do.
#' @param indexes optional indexes of the data set, a list of variable names,
#' e.g. `list("id", gi = c("grp", "id"))`. A composite index of several
#' variables needs a name. The indexes are written into a file next to the data
#' set, with the extension `.sas7bndx`. Indexes are written for 64 bit Linux and,
#' with `platform = "windows"`, for 64 bit Windows. SAS does not use the indexes
#' of the other platform. All indexes of these files are ordinary ones, neither
#' unique nor `nomiss`. Declarations of sequential files take both properties from
#' the logical attributes `unique` and `nomiss` of the list, with one value per
#' index. The values of the variables are not checked against them.
#' The indexes of a file read with [read_sas()] are written again. An existing
#' index file of the data set is removed if the new one has no indexes.
#' @param sequential if `TRUE` a sequential file is written, as SAS writes with
#' its tape engine (`V9TAPE`). It is the default for the extension `.sas7sdat`.
#' Such files are read from the start to the end. They
#' are written for 64 bit Linux, with `bit32` for 32 bit Linux, and for Windows,
#' see `platform`. Indexes are not written, only their declarations, and only
#' into files of 64 bit Linux: SAS creates the indexes when it copies the data
#' set to a disk library. With `catalog` the catalog is a sequential one as
#' well, with the extension `.sas7scat`.
#' @param endian byte order of the file, `"little"` or `"big"`. Big endian files
#' are those of big endian Unix platforms. Passwords are supported, but readsas
#' does not write indexes or catalogs for them. Data read from a big endian file
#' is written big endian again.
#' @param informats optional named character vector of SAS informats, e.g.
#' `c(d = "date9.", s = "$char20.")`, used by SAS to read values of the
#' variables. Only the columns to change have to be named, `""` removes an
#' informat. Character columns need an informat starting with `$`, other columns
#' one without.
#' @param sortedby optional variable names the rows are sorted by, or a list
#' like the attribute `sortedby` of [read_sas()] with the names in `by` and
#' whether they are sorted in `descending` order. The sort order of a file read
#' with [read_sas()] is written again. It is only written if the rows are in this
#' order, compared as SAS compares them, otherwise it is an error, or a warning
#' for the order of a read file. It is not written for variables whose order
#' cannot be checked: numbers with infinite values or `NaN`, strings with
#' control characters, and strings beyond ASCII in other encodings than UTF-8 and
#' latin1. SAS treats it as an order that was asserted, as with the data set
#' option `SORTEDBY=`, not as validated by a sort.
#' @return Nothing, the file is written.
#' @seealso [read_sas()], [write_cat()]
#' @author Jan Marvin Garbuszus \email{jan.garbuszus@@ruhr-uni-bochum.de}
#' @useDynLib readsas, .registration=TRUE
#'
#' @examples
#' tmp <- tempfile(fileext = ".sas7bdat")
#' dat <- data.frame(
#'   id = 1:3,
#'   day = as.Date("2024-02-28") + 0:2,
#'   name = c("Anna", "Bjorn", "Chloe")
#' )
#' write_sas(dat, tmp)
#' read_sas(tmp)
#'
#' # SAS formats and variable labels
#' write_sas(dat, tmp, formats = c(day = "ddmmyy10."),
#'           varlabels = c("Id", "Day", "Name"))
#' res <- read_sas(tmp)
#' attr(res, "formats")
#' attr(res, "labels")
#'
#' # value labels are written into a format catalog
#' dat$group <- factor(c("a", "b", "a"), labels = c("first", "second"))
#' write_sas(dat, tmp, catalog = TRUE)
#' read_sas(tmp, catalog = TRUE)$group
#'
#' @export
write_sas <- function(dat, filepath, compress = 0, debug = FALSE, bit32 = FALSE,
                      varlabels, size, encoding = 20, formats,
                      dataset_name, dataset_label = "", overwrite = TRUE, in_place = FALSE,
                      password = NULL, catalog = FALSE, platform = c("linux", "windows", "windows32"),
                      indexes = NULL, sequential = endsWith(tolower(filepath), ".sas7sdat"),
                      endian = c("little", "big"), informats, sortedby) {

  if (!inherits(dat, "data.frame")) dat <- as.data.frame(dat)

  check_string(filepath, "filepath")
  check_flag(overwrite, "overwrite")
  check_flag(in_place, "in_place")
  check_flag(catalog, "catalog")
  check_flag(bit32, "bit32")

  filepath <- path.expand(filepath)
  platform <- match.arg(platform)
  endian_given <- !missing(endian)
  endian <- match.arg(endian)
  bit32_given <- !missing(bit32)
  check_flag(sequential, "sequential")
  has_ext <- endsWith(tolower(filepath), if (sequential) ".sas7sdat" else ".sas7bdat")
  stem <- file_stem(filepath, if (sequential) ".sas7sdat" else ".sas7bdat")
  catalog_path <- paste0(stem, if (sequential) ".sas7scat" else ".sas7bcat")

  # strings read with recode = FALSE are written as they were stored
  stored <- isFALSE(attr(dat, "recode"))
  bytewise <- FALSE
  if (stored) {
    if (catalog) stop("a catalog requires data read with recode = TRUE")
    known <- !inherits(try(sas_write_encoding(attr(dat, "encoding")), silent = TRUE), "try-error")
    stored_in <- if (known) sas_write_encoding(attr(dat, "encoding"))$name else "ISO-8859-1"
    bytewise <- missing(encoding) || identical(sas_write_encoding(encoding)$name, stored_in)
    dat <- stored_strings(dat, stored_in, bytewise)
    if (bytewise) {
      if (!missing(varlabels)) varlabels <- stored_strings(varlabels, stored_in, bytewise)
      if (!missing(dataset_name)) dataset_name <- stored_strings(dataset_name, stored_in, bytewise)
      if (!missing(dataset_label)) dataset_label <- stored_strings(dataset_label, stored_in, bytewise)
      if (!missing(formats)) names(formats) <- stored_strings(names(formats), stored_in, bytewise)
    }
  }

  # data read from a sas7bdat file is written as it was, arguments take precedence
  file_vars <- attr(dat, "varnames")
  from_file <- inherits(dat, "data.frame") && !is.null(file_vars) && !is.null(attr(dat, "vartyps"))
  file_pos <- if (from_file) match(names(dat), file_vars) else rep(NA_integer_, NCOL(dat))
  file_formats <- file_informats <- rep(NA_character_, length(file_pos))
  file_labels <- character(length(file_pos))
  file_types <- file_widths <- rep(NA_integer_, length(file_pos))
  if (from_file) {
    file_formats <- attr(dat, "formats")[file_pos]
    file_informats <- attr(dat, "informats")[file_pos]
    file_labels <- attr(dat, "labels")[file_pos]
    file_labels[is.na(file_labels)] <- ""
    file_types <- attr(dat, "vartyps")[file_pos]
    file_widths <- attr(dat, "colwidth")[file_pos]

    # the compression of a data set is named SASYZCRL or SASYZCR2, that of a sequential
    # file CHAR, YES or BINARY. Sequential files are written for 64 bit, whatever the
    # source was
    if (missing(compress)) {
      stored <- attr(dat, "compression")
      compress <- 0
      if (any(stored %in% c("SASYZCRL", "CHAR", "YES"))) compress <- 1
      if (any(stored %in% c("SASYZCR2", "BINARY"))) compress <- 2
    }
    if (missing(bit32) && !sequential) {
      bit32 <- isTRUE(attr(dat, "bit32"))
      # the blocks of sequential files are no pages
      if (missing(size) && !isTRUE(attr(dat, "sequential")) && !is.null(attr(dat, "pagesize")))
        size <- c(attr(dat, "headersize"), attr(dat, "pagesize"))
    }
    if (!endian_given && identical(attr(dat, "endian"), "big") && platform == "linux")
      endian <- "big"
    if (missing(encoding) && !inherits(try(sas_write_encoding(attr(dat, "encoding")), silent = TRUE), "try-error"))
      encoding <- attr(dat, "encoding")
    if (missing(dataset_name) && isTRUE(nzchar(attr(dat, "dataset"))))
      dataset_name <- attr(dat, "dataset")
    if (missing(dataset_label) && !is.null(attr(dat, "dataset_label")))
      dataset_label <- attr(dat, "dataset_label")
  }

  # the 4 byte integers of 64 bit Windows are part of the platform, a 32 bit source is no reason
  if (platform == "windows" && bit32_given && bit32) stop("use platform = \"windows32\" for 32 bit Windows")
  if (platform == "windows") bit32 <- FALSE
  if (platform == "windows32") bit32 <- TRUE
  windows <- platform != "linux"

  index_path <- paste0(stem, ".sas7bndx")
  index_wanted <- !missing(indexes)
  if (!index_wanted && from_file) {
    # indexes of the file, as far as their variables are still there
    indexes <- as.list(attr(dat, "indexes"))
    keep <- vapply(indexes, function(x) all(x %in% names(dat)), NA)
    indexes <- structure(indexes[keep], unique = attr(indexes, "unique")[keep], nomiss = attr(indexes, "nomiss")[keep])
    unusable <- bit32 || (sequential && windows) || endian == "big" || (!sequential && (NROW(dat) == 0 || !has_ext))
    if (length(indexes) && unusable) {
      warning("indexes are only written into little endian sas7bdat files of 64 bit Linux or Windows with rows")
      indexes <- NULL
    }
  }
  indexes <- as.list(indexes)
  if (length(indexes)) {
    if (bit32) stop("indexes are only supported for 64 bit files")
    if (sequential && windows) stop("sequential files of Windows are written without indexes")
    if (endian == "big") stop("indexes are only written little endian")
    if (!sequential && !has_ext) stop("indexes need a file with the extension .sas7bdat")
    if (!sequential && NROW(dat) == 0) stop("indexes need at least one row")
    if (!all(vapply(indexes, function(x) is.character(x) && length(x) > 0 && !anyDuplicated(x), NA)))
      stop("indexes must be a list of variable names")
    unknown <- setdiff(unlist(indexes), names(dat))
    if (length(unknown)) stop("indexes refer to unknown columns: ", paste(unknown, collapse = ", "))
    if (anyDuplicated(unname(indexes))) stop("an index is listed twice")
    for (property in c("unique", "nomiss")) {
      value <- attr(indexes, property)
      if (!is.null(value) && (!is.logical(value) || length(value) != length(indexes) || anyNA(value)))
        stop("the attributes unique and nomiss of indexes need TRUE or FALSE for every index")
    }
  }

  # the sort order, taken from a file read with read_sas() unless given
  sort_given <- !missing(sortedby)
  if (!sort_given) sortedby <- attr(dat, "sortedby")
  sort_by <- if (is.list(sortedby)) sortedby$by else sortedby
  sort_desc <- if (is.list(sortedby) && !is.null(sortedby$descending)) sortedby$descending else
    rep(FALSE, length(sort_by))
  sort_problem <- NULL
  if (length(sort_by)) {
    if (!is.character(sort_by) || anyNA(sort_by) || anyDuplicated(sort_by) || length(sort_by) > 127 ||
          !is.logical(sort_desc) || anyNA(sort_desc) || length(sort_desc) != length(sort_by))
      sort_problem <- "sortedby must be up to 127 variable names or a list of them and whether they are descending"
    else if (!all(sort_by %in% names(dat)))
      sort_problem <- paste("sortedby refers to unknown columns:", paste(setdiff(sort_by, names(dat)), collapse = ", "))
  }
  if (!is.null(sort_problem)) {
    if (sort_given) stop(sort_problem)
    warning("the sort order of the file is not written: ", sort_problem)
    sort_by <- character()
  }
  sort_cols <- match(sort_by, names(dat))

  if (!overwrite && file.exists(filepath)) stop("file already exists: ", filepath)
  if (!overwrite && !sequential && length(indexes) && file.exists(index_path)) stop("file already exists: ", index_path)
  if (!overwrite && catalog && file.exists(catalog_path)) stop("file already exists: ", catalog_path)
  # an existing catalog might contain other formats
  if (!in_place && catalog && file.exists(catalog_path))
    stop("catalog already exists, use in_place = TRUE to replace it: ", catalog_path)
  if (length(compress) != 1 || !compress %in% c(0, 1, 2)) stop("compress must be 0 (none), 1 (char) or 2 (binary)")
  if (sequential && catalog && platform != "linux") stop("sequential catalogs are only written for linux")
  if (endian == "big" && windows) stop("files of Windows are little endian")
  if (endian == "big" && catalog) stop("catalogs are only written little endian")

  passwords <- c(read = "", write = "", alter = "")
  if (!is.null(password)) {
    pw_names <- names(password)
    if (!is.character(password) || anyNA(password) || length(password) == 0 ||
          (is.null(pw_names) && length(password) != 1) ||
          (!is.null(pw_names) && (!all(pw_names %in% names(passwords)) || anyDuplicated(pw_names))))
      stop("password must be a single value or named read, write and alter")
    # the messages must not contain the passwords
    if (!all(valid_password(password)))
      stop("passwords must have up to 8 letters, digits or underscores and not start with a digit")
    if (is.null(pw_names)) pw_names <- names(passwords)
    passwords[pw_names] <- toupper(password)
  }

  # a protected file is not replaced by one with other passwords
  if (!is.null(password) && file.exists(filepath) && !dir.exists(filepath)) {
    old <- file_passwords(filepath)
    new <- vapply(passwords, function(p) if (nzchar(p)) password_hash(p) else NA_real_, 0)
    same <- old == new
    if (!all(is.na(old)) && (any(!same, na.rm = TRUE) || !any(same, na.rm = TRUE)))
      stop("the existing file is protected with another password. Use its password, write without one ",
           "or delete the file first")
  }

  if (missing(varlabels)) {
    varlabels <- if (from_file) file_labels else rep("", ncol(dat))
  }

  if (missing(size)) {

    hsize <- 65536
    psize <- 65536

    if (bit32) {
      hsize <- 1024
      psize <- 8192
    }

    size <- c(hsize, psize)
  } else {
    if (!is.numeric(size) || !length(size) %in% 1:2 || anyNA(size) || any(size > .Machine$integer.max))
      stop("size must be one or two numbers")
    if (length(size) == 1) size <- c(size, size)
  }

  enc <- sas_write_encoding(encoding)
  encoding <- enc$code
  # the file keeps its encoding, the strings are already its bytes
  to <- if (bytewise) "ISO-8859-1" else enc$name
  if (any(!nzchar(names(dat)))) stop("variable names must not be empty")
  if (length(varlabels) != ncol(dat)) stop("varlabels must have one entry per column")
  varlabels[is.na(varlabels)] <- ""

  if (missing(formats)) formats <- character()
  if (length(formats) > 0 && (!is.character(formats) || is.null(names(formats))))
    stop("formats must be a named character vector")

  # factors and labelled columns are written as values with a format of the catalog
  value_labels <- list()
  if (catalog) {
    converted <- value_formats(dat, formats, value_labels, 32)
    dat <- converted$data
    formats <- converted$formats
    value_labels <- converted$value_labels
    # fail before anything is written
    check <- tempfile()
    write_cat(value_labels, check, platform, encoding = to)
    unlink(check)
  }

  # names of the formats of the file without width and decimals
  base <- tolower(vapply(file_formats, function(x) {
    parsed <- parse_format(x)
    if (is.null(parsed)) "" else parsed$name
  }, "", USE.NAMES = FALSE))

  # times of a file are read as strings hh:mm:ss
  for (i in which(file_types %in% 1 & base %in% time_formats & vapply(dat, is.character, NA))) {
    x <- dat[[i]]
    negative <- startsWith(x, "-") %in% TRUE
    parts <- strsplit(substring(x, 1 + negative), ":", fixed = TRUE)
    ok <- lengths(parts) == 3
    m <- matrix(suppressWarnings(as.numeric(unlist(parts[ok]))), nrow = 3)
    secs <- rep(NA_real_, length(x))
    secs[ok] <- colSums(m * c(3600, 60, 1))
    secs[negative] <- -secs[negative]
    if (all(!is.na(secs) | x %in% c(NA, ""))) dat[[i]] <- as.difftime(secs, units = "secs")
  }

  index_columns <- lapply(unname(indexes), function(x) match(x, names(dat)) - 1L)
  index_names <- names(indexes)
  if (is.null(index_names)) index_names <- character(length(indexes))
  # 2 unique, 4 nomiss, only declarations of sequential files hold them
  index_flags <- integer(length(indexes))
  if (!is.null(attr(indexes, "unique"))) index_flags <- index_flags + 2L * attr(indexes, "unique")
  if (!is.null(attr(indexes, "nomiss"))) index_flags <- index_flags + 4L * attr(indexes, "nomiss")

  # convert from factor
  ff <- vapply(dat, is.factor, logical(1))
  dat[ff] <- lapply(dat[ff], as.character)

  is_chr <- vapply(dat, is.character, logical(1))
  supported <- vapply(dat, function(x) {
    is.null(dim(x)) && !inherits(x, "integer64") &&
      (is.numeric(x) || is.character(x) || is.logical(x) || is.raw(x) || inherits(x, c("Date", "POSIXt", "difftime")))
  }, logical(1))
  if (!all(supported)) stop("unsupported column type: ", paste(names(dat)[!supported], collapse = ", "))

  # preferred formats per column type, formats takes precedence
  type <- vapply(dat, function(x) {
    if (inherits(x, "Date")) "date"
    else if (inherits(x, "POSIXt")) "datetime"
    else if (inherits(x, "difftime") && units(x) %in% c("secs", "mins", "hours")) "time"
    else if (is.character(x)) "character"
    else if (is.raw(x)) "raw"
    else "numeric"
  }, "")
  preferred <- lapply(type, function(x) getOption(paste0("readsas.", x, "_format")))
  valid <- vapply(preferred, function(x) is.null(x) || (is.character(x) && length(x) == 1), logical(1))
  if (!all(valid)) stop("the format options must be character strings")
  preferred <- unlist(preferred)

  # formats of the file, if they still fit the type of the column
  if (from_file) {
    fits <- !is.na(file_formats) & startsWith(file_formats, "$") == (type == "character")
    fits[type == "date"] <- base[type == "date"] %in% date_formats
    fits[type == "datetime"] <- base[type == "datetime"] %in% datetime_formats
    fits[type == "time"] <- base[type == "time"] %in% time_formats
    # no format in the file
    none <- !is.na(file_formats) & !nzchar(file_formats) & type == "numeric" & file_types %in% 1
    file_formats[none] <- "."
    fits <- fits & nzchar(file_formats) | none
    keep <- file_formats[fits]
    names(keep) <- names(dat)[fits]
    formats <- c(formats, keep[!names(keep) %in% names(formats)])
  }
  formats <- c(formats, preferred[!names(preferred) %in% names(formats)])

  user_pos <- integer()
  user_name <- character()
  user_width <- user_decim <- integer()
  if (length(formats) > 0) {
    user_pos <- match(names(formats), names(dat))
    if (anyNA(user_pos)) stop("formats refers to unknown columns: ", paste(names(formats)[is.na(user_pos)], collapse = ", "))

    for (i in seq_along(formats)) {
      if (sum(strsplit(formats[[i]], "")[[1]] %in% ".") != 1)
        stop("a format needs exactly one period: ", formats[[i]])
      parsed <- parse_format(formats[[i]])
      if (is.null(parsed)) stop("invalid format: ", formats[[i]])

      user_name[i] <- toupper(parsed$name)
      user_width[i] <- parsed$width
      user_decim[i] <- parsed$decimals

      if (nchar(user_name[i], "bytes") > 32 || user_width[i] > 32767 || user_decim[i] > 31)
        stop("invalid format: ", formats[[i]])
      if (startsWith(user_name[i], "$") != (is.character(dat[[user_pos[i]]])))
        stop("character columns need a format starting with $, other columns a format without: ", formats[[i]])
    }
  }

  if (missing(informats)) informats <- character()
  if (length(informats) > 0 && (!is.character(informats) || is.null(names(informats))))
    stop("informats must be a named character vector")
  user_ipos <- match(names(informats), names(dat))
  if (anyNA(user_ipos)) stop("informats refers to unknown columns: ", paste(names(informats)[is.na(user_ipos)], collapse = ", "))
  user_informats <- vector("list", length(informats))
  for (i in seq_along(informats)) {
    if (identical(informats[[i]], "")) {
      user_informats[[i]] <- list(name = "", width = 0L, decimals = 0L)
      next
    }
    parsed <- parse_format(informats[[i]])
    if (is.null(parsed) || nchar(parsed$name, "bytes") > 32 || parsed$width > 32767 || parsed$decimals > 31)
      stop("invalid informat: ", informats[[i]])
    parsed$name <- toupper(parsed$name)
    if (startsWith(parsed$name, "$") != is.character(dat[[user_ipos[i]]]))
      stop("character columns need an informat starting with $, other columns an informat without: ", informats[[i]])
    user_informats[[i]] <- parsed
  }

  # SAS cannot read a file with a format it does not know, unless a format catalog provides it
  unknown <- nzchar(user_name) & !user_name %in% c(sas_formats, names(value_labels))
  if (any(unknown))
    warning("unknown SAS format, SAS needs a format catalog to read the file: ",
            paste0(unique(user_name[unknown]), collapse = ", "))

  if (missing(dataset_name)) dataset_name <- toupper(basename(stem))
  check_string(dataset_name, "dataset_name")
  check_string(dataset_label, "dataset_label")
  # unknown characters in the data set name and label are replaced
  dataset_name <- to_sas_encoding(shorten_to(replace_unknown(dataset_name, to), 64, to), to)
  dataset_label <- to_sas_encoding(replace_unknown(dataset_label, to), to)
  if (nchar(dataset_label, "bytes") > 256) stop("dataset_label is limited to 256 bytes")

  # the sort order is only written if the rows are in that order, compared as SAS
  # does: strings byte by byte padded with blanks, missing numbers lowest
  sortkeys <- integer(ncol(dat))
  if (length(sort_cols)) {
    keys <- lapply(sort_cols, function(j) {
      x <- dat[[j]]
      if (is.character(x)) {
        x <- enc2utf8(x)
        x[is.na(x)] <- ""
        # the byte order is only that of the characters for these encodings
        ascii <- !is.na(iconv(x, "UTF-8", "ASCII"))
        if (!all(ascii) && !to %in% c("UTF-8", "ISO-8859-1")) return(NULL)
        # control characters sort before the blanks SAS pads with
        for (ch in intToUtf8(1:31, multiple = TRUE))
          if (any(grepl(ch, x, fixed = TRUE))) return(NULL)
        return(trimws(x, "right", whitespace = " "))
      }
      x <- if (is.raw(x)) as.integer(x) else as.numeric(x)
      # special missing values, infinite values and NaN sort otherwise in SAS
      if (any(is.nan(x) | is.infinite(x))) return(NULL)
      x[is.na(x)] <- -Inf
      x
    })
    unknown <- vapply(keys, is.null, NA)
    msg <- NULL
    if (any(unknown))
      msg <- paste("the order cannot be checked for", paste(sort_by[unknown], collapse = ", "))
    else if (!identical(do.call(order, c(unname(keys), list(decreasing = sort_desc, method = "radix"))),
                        seq_len(nrow(dat))))
      msg <- paste("the rows are not in the order of sortedby:", paste(sort_by, collapse = ", "))
    if (is.null(msg))
      sortkeys[sort_cols] <- seq_along(sort_cols) + 128L * sort_desc
    else if (sort_given)
      stop(msg)
    else
      warning("the sort order of the file is not written: ", msg)
  }

  dat[is_chr] <- lapply(dat[is_chr], function(x) {
    out <- to_sas_encoding(x, to)
    if (any(is.na(out) & !is.na(x))) stop("strings cannot be represented in ", to)
    out[is.na(out)] <- ""
    out
  })
  varnames <- enc2utf8(names(dat))
  varlabels <- enc2utf8(varlabels)
  if (anyNA(varnames) || anyNA(to_sas_encoding(varnames, to)) || anyNA(to_sas_encoding(varlabels, to)))
    stop("variable names or labels cannot be represented in ", to)
  short <- shorten_to(varnames, 32, to)
  short_labels <- shorten_to(varlabels, 256, to)
  # SAS names are case insensitive
  if (anyDuplicated(tolower(short))) stop("variable names must be unique in the first 32 bytes, ignoring case")
  if (any(short != varnames)) warning("varname was shortened to 32 bytes")
  if (any(short_labels != varlabels)) warning("varlabel was shortened to 256 bytes")
  names(dat) <- to_sas_encoding(short, to)
  varlabels <- to_sas_encoding(short_labels, to)

  vartypes <- vapply(dat, is.character, logical(1)) + 1
  colwidth <- vapply(dat, function(x) {
    if (is.character(x)) max(1L, nchar(x, type = "bytes")) else 8L
  }, integer(1))

  # strings keep at least the length they had
  longer <- vartypes == 2 & file_types %in% 2
  colwidth[longer] <- pmax(colwidth[longer], file_widths[longer])

  if (any(colwidth > 32767L)) stop("character variables are limited to 32767 bytes")

  is_num <- vapply(dat, is.numeric, logical(1))

  column_formats <- character(ncol(dat))
  column_formats[is_num] <- "BEST"

  width <- numeric(ncol(dat))
  width[is_num] <- 32

  decim <- integer(ncol(dat))

  is_date <- vapply(dat, function(x) inherits(x, "Date"), logical(1))
  dat[is_date] <- lapply(dat[is_date], as_date)
  column_formats[is_date] <- "DATE"
  width[is_date] <- 9

  is_datetime <- vapply(dat, function(x) inherits(x, "POSIXt"), logical(1))
  dat[is_datetime] <- lapply(dat[is_datetime], as_datetime)
  column_formats[is_datetime] <- "DATETIME"
  width[is_datetime] <- 22
  decim[is_datetime] <- 3

  # durations in days or weeks stay plain numbers
  is_time <- vapply(dat, function(x) inherits(x, "difftime") && units(x) %in% c("secs", "mins", "hours"), logical(1))
  dat[is_time] <- lapply(dat[is_time], as.numeric, units = "secs")
  column_formats[is_time] <- "TIME"
  width[is_time] <- 8

  is_raw <- vapply(dat, is.raw, logical(1))
  column_formats[is_raw] <- "HEX"
  width[is_raw] <- 2

  # numbers stored with less than 8 bytes, unless this would change values
  for (i in which(vartypes == 1 & file_types %in% 1 & file_widths %in% 3:7)) {
    x <- as.numeric(dat[[i]])
    x <- x[is.finite(x)]
    bytes <- matrix(writeBin(x, raw(), endian = "little"), 8)
    if (all(bytes[seq_len(8 - file_widths[i]), ] == 0))
      colwidth[i] <- file_widths[i]
    else
      warning(names(dat)[i], " is stored with 8 bytes, ", file_widths[i], " would change values")
  }

  # informats of the file, if they still fit the type of the column
  informat_name <- character(ncol(dat))
  informat_width <- informat_decim <- integer(ncol(dat))
  for (i in which(!is.na(file_informats) & nzchar(file_informats))) {
    if (startsWith(file_informats[i], "$") != (vartypes[i] == 2)) next
    parsed <- parse_format(file_informats[i])
    if (is.null(parsed)) next
    informat_name[i] <- parsed$name
    informat_width[i] <- parsed$width
    informat_decim[i] <- parsed$decimals
  }

  # informats given take precedence
  for (i in seq_along(user_informats)) {
    informat_name[user_ipos[i]] <- user_informats[[i]]$name
    informat_width[user_ipos[i]] <- user_informats[[i]]$width
    informat_decim[user_ipos[i]] <- user_informats[[i]]$decimals
  }

  user_name <- to_sas_encoding(user_name, to)
  if (anyNA(user_name)) stop("format names cannot be represented in ", to)
  column_formats[user_pos] <- user_name
  width[user_pos] <- user_width
  decim[user_pos] <- user_decim

  if (debug) {
    # nocov start
    message("vartypes")
    print(vartypes)
    message("colwidth")
    print(colwidth)
    message("formats")
    print(column_formats)
    message("width")
    print(width)
    message("decim")
    print(decim)
    # nocov end
  }

  composite <- lengths(index_columns) > 1
  index_names[!composite] <- ""
  if (any(composite)) {
    wanted <- enc2utf8(index_names[composite])
    stored <- to_sas_encoding(wanted, to)
    if (any(!nzchar(wanted)) || anyNA(stored) || any(nchar(stored, "bytes") > 32))
      stop("composite indexes need a name of up to 32 bytes")
    if (anyDuplicated(tolower(wanted)) || any(tolower(wanted) %in% tolower(short)))
      stop("index names must be unique and differ from the variable names")
    index_names[composite] <- stored
  }
  used <- unlist(index_columns) + 1L
  if (any(vartypes[used] == 1 & colwidth[used] != 8))
    stop("indexed numeric variables must be stored with 8 bytes")

  attr(dat, "vartypes")  <- as.integer(vartypes)
  attr(dat, "colwidth")  <- as.integer(colwidth)
  attr(dat, "formats")   <- column_formats
  attr(dat, "width")     <- width
  attr(dat, "decim")     <- decim
  attr(dat, "informats") <- to_sas_encoding(informat_name, to)
  attr(dat, "iwidth")    <- informat_width
  attr(dat, "idecim")    <- informat_decim
  attr(dat, "varlabels") <- varlabels
  attr(dat, "dataset_name")  <- dataset_name
  attr(dat, "dataset_label") <- dataset_label

  out <- write_target(filepath, in_place)
  if (!in_place) on.exit(unlink(out$target))

  # sequential files hold the declarations of the indexes only
  index_target <- if (sequential) "" else index_path
  if (!sequential && !in_place && length(index_columns)) {
    index_target <- tempfile(".readsas", tmpdir = dirname(out$filepath))
    on.exit(unlink(index_target), add = TRUE)
  }

  writesas(out$target, dat, compress = as.integer(compress), debug = debug, bit32 = bit32,
           headersize = size[1], pagesize = size[2],
           dateval = as_datetime(Sys.time()), encoding32 = encoding, passwords = passwords,
           indexes = index_columns, indexnames = index_names, indexflags = index_flags,
           indexpath = index_target,
           sequential = sequential, windows = windows, big_endian = endian == "big", sortkeys = sortkeys)

  finish_target(out)
  if (!sequential && index_target != index_path && !file.rename(index_target, index_path))
    stop("could not write ", index_path)
  if (!sequential && overwrite && !length(index_columns) && file.exists(index_path)) unlink(index_path)
  if (catalog)
    write_cat(value_labels, catalog_path, platform, in_place = in_place, encoding = to, sequential = sequential)
  invisible()
}

#' @rdname write_sas
#' @aliases write.sas
#' @description `write.sas()` is the same function as `write_sas()`.
#' @export
write.sas <- write_sas

# factors and labelled columns become values, their labels formats of a catalog
value_formats <- function(dat, formats, value_labels, limit_name) {

  for (i in which(!names(dat) %in% names(formats))) {
    x <- dat[[i]]
    if (is.factor(x)) {
      start <- seq_along(levels(x))
      label <- levels(x)
      x <- as.integer(x)
    } else if (!is.null(attr(x, "labels")) && (is.numeric(x) || is.character(x)) &&
                 !inherits(x, c("Date", "POSIXt", "difftime"))) {
      start <- unname(unclass(attr(x, "labels")))
      label <- names(attr(x, "labels"))
      x <- unclass(x)
      attributes(x) <- NULL
    } else {
      next
    }
    dat[[i]] <- x
    if (length(start) == 0) next

    # format names consist of letters, digits and underscores and do not start or end with a digit
    chars <- strsplit(toupper(names(dat)[i]), "")[[1]]
    chars[!chars %in% c(LETTERS, 0:9, "_")] <- "_"
    if (chars[1] %in% 0:9) chars <- c("_", chars)
    # the limit includes the $ of character formats
    limit <- limit_name - is.character(x)
    chars <- chars[seq_len(min(length(chars), limit))]
    if (chars[length(chars)] %in% 0:9) {
      if (length(chars) < limit) chars <- c(chars, "_") else chars[limit] <- "_"
    }
    stem_chars <- chars
    name <- paste0(if (is.character(x)) "$", paste(chars, collapse = ""))
    # names taken by another format get more trailing underscores
    taken <- 0
    while (name %in% c(names(value_labels), sas_formats)) {
      taken <- taken + 1
      keep <- seq_len(min(length(stem_chars), limit - taken))
      name <- paste0(if (is.character(x)) "$", paste(c(stem_chars[keep], rep("_", taken)), collapse = ""))
    }

    rows <- data.frame(start = start, label = label, stringsAsFactors = FALSE)
    if (!is.character(x)) {
      rows$start <- as.double(rows$start)
      rows$end <- rows$start
      rows$missing <- ifelse(is.na(rows$start), ".", NA_character_)
    }
    value_labels[[name]] <- rows[!duplicated(rows$start), ]
    formats[names(dat)[i]] <- paste0(name, ".")
  }

  list(data = dat, formats = formats, value_labels = value_labels)
}
