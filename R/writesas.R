#' write.sas
#'
#'@author Jan Marvin Garbuszus \email{jan.garbuszus@@ruhr-uni-bochum.de}
#'
#'@param dat data frame to save
#'@param filepath path to save file to
#'@param compress option to compress file
#'@param debug print debug information
#'@param bit32 write 32bit file
#'@param varlabels optional variable labels
#'@param size optional header/pagesize
#'@param encoding encoding 62 = windows, 20 = utf
#'
#'@useDynLib readsas, .registration=TRUE
#'
#'@export
write.sas <- function(dat, filepath, compress = 0, debug = FALSE, bit32 = FALSE,
                      varlabels, size, encoding = 20) {

  filepath <- path.expand(filepath)
  if (compress != 0) warning("compression is not supported, writing an uncompressed file")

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
  ff <- sapply(dat, is.factor)
  dat[ff] <- lapply(dat[ff], as.character)

  is_chr <- vapply(dat, is.character, logical(1))
  supported <- vapply(dat, function(x) {
    is.null(dim(x)) && (is.numeric(x) || is.character(x) || is.logical(x) || is.raw(x) ||
                          inherits(x, c("Date", "POSIXt", "difftime")))
  }, logical(1))
  if (!all(supported)) stop("unsupported column type: ", paste(names(dat)[!supported], collapse = ", "))
  to <- if (encoding == 62) "windows-1252" else "UTF-8"

  dat[is_chr] <- lapply(dat[is_chr], function(x) {
    out <- iconv(enc2utf8(x), from = "UTF-8", to = to)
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

  vartypes <- sapply(dat, is.character) + 1
  colwidth <- vapply(dat, function(x) {
    if (is.character(x)) max(1L, nchar(x, type = "bytes")) else 8L
  }, integer(1))

  if (any(colwidth > 32767L)) stop("character variables are limited to 32767 bytes")

  labels <- "testlab"

  vartypen <- sapply(dat, is.numeric)

  formats <- NA
  formats[vartypen] <- "BEST"
  formats[!vartypen] <- ""

  width <- 0
  width[vartypen] <- 32 # fix for now
  width[!vartypen] <- 0 # colwidth[!vartypen]

  decim <- integer(ncol(dat))

  is.Date <- function(x) inherits(x, "Date")
  is.POSIX <- function(x) inherits(x, "POSIXt")

  vartypen <- sapply(dat, is.Date)
  dat[vartypen] <- lapply(dat[vartypen], as_date)
  formats[vartypen] <- "DATE"
  width[vartypen] <- 9

  vartypen <- sapply(dat, is.POSIX)
  dat[vartypen] <- lapply(dat[vartypen], as_datetime)
  formats[vartypen] <- "DATETIME"
  width[vartypen] <- 22
  decim[vartypen] <- 3

  if (debug) {
    message("vartypes")
    print(vartypes)
    message("colwidth")
    print(colwidth)
    message("formats")
    print(formats)
    message("width")
    print(width)
    message("decim")
    print(decim)
    message("labels")
    print(labels)
  }

  # for numerics
  # formats <- rep("BEST", ncol(dat))

  attr(dat, "vartypes")  <- as.integer(vartypes)
  attr(dat, "colwidth")  <- as.integer(colwidth)
  attr(dat, "formats")   <- formats
  attr(dat, "width")     <- width
  attr(dat, "decim")     <- decim
  attr(dat, "labels")    <- labels
  attr(dat, "varlabels") <- varlabels

  writesas(filepath, dat, compress = 0, debug = debug, bit32 = bit32,
           headersize = size[1], pagesize = size[2],
           dateval = as_datetime(Sys.time()), encoding32 = encoding)
}
