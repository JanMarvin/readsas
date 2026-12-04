#' write.sas
#'
#'@author Jan Marvin Garbuszus \email{jan.garbuszus@@ruhr-uni-bochum.de}
#'
#'@param dat data frame to save
#'@param filepath path to save file to
#'@param compress 0 writes an uncompressed file, 1 uses run length encoding (SAS `compress=char`),
#' 2 uses Ross data compression (SAS `compress=binary`).
#' Like SAS, the file is not compressed if the rows are too short to benefit from it.
#'@param debug print debug information
#'@param bit32 write 32bit file
#'@param varlabels optional variable labels
#'@param size optional header/pagesize
#'@param encoding encoding 62 = windows, 20 = utf
#'@param formats optional named character vector of SAS formats, e.g.
#' `c(d = "date9.", x = "8.2")`. Columns not named use a default format.
#'@param dataset_name name stored in the file, defaults to the file name
#'@param dataset_label optional label of the data set
#'
#'@useDynLib readsas, .registration=TRUE
#'
#'@export
write.sas <- function(dat, filepath, compress = 0, debug = FALSE, bit32 = FALSE,
                      varlabels, size, encoding = 20, formats,
                      dataset_name, dataset_label = "") {

  filepath <- path.expand(filepath)
  if (!compress %in% c(0, 1, 2)) stop("compress must be 0 (none), 1 (char) or 2 (binary)")

  if (missing(varlabels)) {
    varlabels <- rep("", ncol(dat))
  }

  if (missing(size)) {

    hsize <- 65536
    psize <- 65536

    if (bit32) {
      hsize <- 1024
      psize <- 8192
    }

    size <- c(hsize, psize)
  } else if (length(size) != 2) {
    size <- c(size[1], size[1])
  }

  if (!inherits(dat, "data.frame")) {
    dat <- as.data.frame(dat)
  }

  if (!encoding %in% c(20, 62)) stop("encoding must be 20 (UTF-8) or 62 (windows)")
  if (any(!nzchar(names(dat)))) stop("variable names must not be empty")
  if (length(varlabels) != ncol(dat)) stop("varlabels must have one entry per column")
  varlabels[is.na(varlabels)] <- ""

  # convert from factor
  ff <- vapply(dat, is.factor, logical(1))
  dat[ff] <- lapply(dat[ff], as.character)

  is_chr <- vapply(dat, is.character, logical(1))
  supported <- vapply(dat, function(x) {
    is.null(dim(x)) && !inherits(x, "integer64") &&
      (is.numeric(x) || is.character(x) || is.logical(x) || is.raw(x) || inherits(x, c("Date", "POSIXt", "difftime")))
  }, logical(1))
  if (!all(supported)) stop("unsupported column type: ", paste(names(dat)[!supported], collapse = ", "))
  to <- if (encoding == 62) "windows-1252" else "UTF-8"

  user_pos <- integer()
  user_name <- character()
  user_width <- user_decim <- integer()
  if (!missing(formats) && length(formats) > 0) {
    if (!is.character(formats) || is.null(names(formats)))
      stop("formats must be a named character vector")
    user_pos <- match(names(formats), names(dat))
    if (anyNA(user_pos)) stop("formats refers to unknown columns: ", paste(names(formats)[is.na(user_pos)], collapse = ", "))

    for (i in seq_along(formats)) {
      chars <- strsplit(formats[[i]], "")[[1]]
      dot <- which(chars == ".")
      if (length(dot) != 1) stop("a format needs exactly one period: ", formats[[i]])
      before <- chars[seq_len(dot - 1)]
      after <- chars[seq_along(chars) > dot]
      last <- max(0, which(!before %in% 0:9))

      if (!all(after %in% 0:9)) stop("invalid format: ", formats[[i]])

      user_name[i] <- toupper(paste(before[seq_len(last)], collapse = ""))
      user_width[i] <- as.integer(paste(c("0", before[seq_along(before) > last]), collapse = ""))
      user_decim[i] <- as.integer(paste(c("0", after), collapse = ""))

      if (nchar(user_name[i], "bytes") > 32 || user_width[i] > 32767 || user_decim[i] > 31)
        stop("invalid format: ", formats[[i]])
      if (startsWith(user_name[i], "$") != (is.character(dat[[user_pos[i]]])))
        stop("character columns need a format starting with $, other columns a format without: ", formats[[i]])
    }
  }

  if (missing(dataset_name)) dataset_name <- toupper(sub(".sas7bdat", "", basename(filepath), fixed = TRUE))
  dataset_name <- iconv(enc2utf8(dataset_name), from = "UTF-8", to = to, sub = "_")
  dataset_label <- iconv(enc2utf8(dataset_label), from = "UTF-8", to = to, sub = "_")
  if (nchar(dataset_label, "bytes") > 256) stop("dataset_label is limited to 256 bytes")

  dat[is_chr] <- lapply(dat[is_chr], function(x) {
    out <- enc2utf8(x)
    # iconv() is slow, it is only needed to change the encoding
    if (to == "UTF-8") out[!validUTF8(out)] <- NA else out <- iconv(out, from = "UTF-8", to = to)
    if (any(is.na(out) & !is.na(x))) stop("strings cannot be represented in ", to)
    out[is.na(out)] <- ""
    out
  })
  # SAS names are case insensitive and limited to 32 bytes
  short <- iconv(tolower(enc2utf8(names(dat))), from = "UTF-8", to = to)
  short <- lapply(short, function(x) charToRaw(x)[1:32])
  if (anyDuplicated(short)) stop("variable names must be unique in the first 32 bytes, ignoring case")
  names(dat) <- iconv(enc2utf8(names(dat)), from = "UTF-8", to = to)
  varlabels <- iconv(enc2utf8(varlabels), from = "UTF-8", to = to)
  if (anyNA(names(dat)) || anyNA(varlabels)) stop("variable names or labels cannot be represented in ", to)

  vartypes <- vapply(dat, is.character, logical(1)) + 1
  colwidth <- vapply(dat, function(x) {
    if (is.character(x)) max(1L, nchar(x, type = "bytes")) else 8L
  }, integer(1))

  if (any(colwidth > 32767L)) stop("character variables are limited to 32767 bytes")

  labels <- "testlab"

  vartypen <- vapply(dat, is.numeric, logical(1))

  column_formats <- NA
  column_formats[vartypen] <- "BEST"
  column_formats[!vartypen] <- ""

  width <- 0
  width[vartypen] <- 32 # fix for now
  width[!vartypen] <- 0 # colwidth[!vartypen]

  decim <- integer(ncol(dat))

  is.Date <- function(x) inherits(x, "Date")
  is.POSIX <- function(x) inherits(x, "POSIXt")

  vartypen <- vapply(dat, is.Date, logical(1))
  dat[vartypen] <- lapply(dat[vartypen], as_date)
  column_formats[vartypen] <- "DATE"
  width[vartypen] <- 9

  vartypen <- vapply(dat, is.POSIX, logical(1))
  dat[vartypen] <- lapply(dat[vartypen], as_datetime)
  column_formats[vartypen] <- "DATETIME"
  width[vartypen] <- 22
  decim[vartypen] <- 3

  # durations in days or weeks stay plain numbers
  vartypen <- vapply(dat, function(x) inherits(x, "difftime") && units(x) %in% c("secs", "mins", "hours"), logical(1))
  dat[vartypen] <- lapply(dat[vartypen], as.numeric, units = "secs")
  column_formats[vartypen] <- "TIME"
  width[vartypen] <- 8

  vartypen <- vapply(dat, is.raw, logical(1))
  column_formats[vartypen] <- "HEX"
  width[vartypen] <- 2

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
    message("labels")
    print(labels)
    # nocov end
  }

  attr(dat, "vartypes")  <- as.integer(vartypes)
  attr(dat, "colwidth")  <- as.integer(colwidth)
  attr(dat, "formats")   <- column_formats
  attr(dat, "width")     <- width
  attr(dat, "decim")     <- decim
  attr(dat, "labels")    <- labels
  attr(dat, "varlabels") <- varlabels
  attr(dat, "dataset_name")  <- dataset_name
  attr(dat, "dataset_label") <- dataset_label

  # write next to the target and rename, a failed write must not damage an existing file
  replace <- file.exists(filepath)
  if (replace) {
    if (file.access(filepath, 2) != 0) stop("no write permission: ", filepath)
    # replace the file a symlink points to, not the link
    filepath <- normalizePath(filepath)
  }
  tmp <- tempfile(".readsas", tmpdir = dirname(filepath))
  on.exit(unlink(tmp))

  writesas(tmp, dat, compress = as.integer(compress), debug = debug, bit32 = bit32,
           headersize = size[1], pagesize = size[2],
           dateval = as_datetime(Sys.time()), encoding32 = encoding)

  if (replace) Sys.chmod(tmp, file.mode(filepath), use_umask = FALSE)
  if (!file.rename(tmp, filepath)) stop("could not write ", filepath)
  invisible()
}
