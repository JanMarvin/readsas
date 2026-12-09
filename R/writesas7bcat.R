#' Write a SAS format catalog
#'
#' @description Writes value labels as a SAS format catalog (sas7bcat). The
#' labels of a data set are looked up by the name of its format, a variable with
#' the format `sex.` uses the format `sex` of the catalog. Unlike data sets,
#' catalogs can only be used by SAS on the platform they were written for.
#' Supported are 64 bit SAS on Linux and 64 and 32 bit SAS on Windows. The
#' Windows layouts are derived from catalogs created with SAS, but written files
#' have not been tested with SAS. For 32 bit Windows, character formats can only
#' map single values, not ranges.
#'
#' @details Only value formats are written, not picture formats and informats.
#' A catalog returned by [read_cat()] can be written again, the other parts
#' are ignored.
#'
#' @param x a named list of data frames, one per format, as returned by
#' [read_cat()]. Names of character formats start with `$`. The columns `start`
#' and `label` are required. `end` defaults to `start`. `start_excl`, `end_excl`
#' and `other` default to `FALSE`, `missing` and `nested` to `NA`. For numeric
#' formats `-Inf` and `Inf` are `low` and `high`, for character formats `NA` is.
#' The attribute `fuzz` of a numeric format defaults to `1e-12`. Overlapping
#' ranges require the attribute `multilabel` to be `TRUE`. The ranges are
#' sorted, unless the attribute `notsorted` is `TRUE`.
#' @param filepath path of the file to write
#' @param platform the platform the catalog is written for
#' @param overwrite if `TRUE` an existing file is replaced, otherwise it is an
#' error
#' @param in_place by default a temporary file is written next to `filepath` and
#' renamed once it is complete. If `TRUE` the file is written directly.
#' @param encoding encoding of labels and character values, see [write_sas()].
#' It has to match the encoding of the SAS session, as it is not recorded in the
#' file. To read such a catalog pass the same name to [read_cat()].
#' @param sequential if `TRUE` a sequential catalog is written, as SAS writes
#' with its tape engine (`V9TAPE`). It is the default for the extension
#' `.sas7scat`. SAS can only use the formats after copying the catalog to a disk
#' library. Only written for 64 bit Linux.
#' @return Nothing, the file is written.
#' @seealso [read_cat()], [write_sas()]
#'
#' @examples
#' labels <- list(
#'   # a numeric format
#'   sex = data.frame(start = c(1, 2), label = c("male", "female")),
#'   # a character format
#'   "$yn" = data.frame(start = c("y", "n"), label = c("yes", "no")),
#'   # ranges, the last one is for everything else
#'   age = data.frame(
#'     start = c(-Inf, 18, NA),
#'     end = c(18, Inf, NA),
#'     label = c("minor", "adult", "unknown"),
#'     end_excl = c(TRUE, FALSE, FALSE),
#'     other = c(FALSE, FALSE, TRUE)
#'   )
#' )
#' tmp <- tempfile(fileext = ".sas7bcat")
#' write_cat(labels, tmp)
#' read_cat(tmp)
#'
#' @export
write_cat <- function(x, filepath, platform = c("linux", "windows", "windows32"), overwrite = TRUE, in_place = FALSE,
                           encoding = "UTF-8", sequential = endsWith(tolower(filepath), ".sas7scat")) {

  check_string(filepath, "filepath")
  check_flag(overwrite, "overwrite")
  check_flag(in_place, "in_place")
  platform <- match.arg(platform)
  check_flag(sequential, "sequential")
  if (sequential && platform != "linux") stop("sequential catalogs are only written for linux")
  to <- sas_write_encoding(encoding)$name
  filepath <- path.expand(filepath)
  if (!overwrite && file.exists(filepath)) stop("file already exists: ", filepath)

  if (!is.list(x) || is.data.frame(x) || (length(x) && is.null(names(x))))
    stop("x must be a named list of data frames")

  fmt_names <- toupper(names(x))
  # letters, digits and underscores, neither starting nor ending with a digit
  plain <- substring(fmt_names, 1 + startsWith(fmt_names, "$"))
  valid <- nchar(fmt_names) <= 32 & vapply(strsplit(plain, ""), function(ch) {
    length(ch) > 0 && all(ch %in% c(LETTERS, 0:9, "_")) && !any(ch[c(1, length(ch))] %in% 0:9)
  }, NA)
  if (!all(valid)) stop("invalid format names: ", paste(names(x)[!valid], collapse = ", "))
  if (anyDuplicated(fmt_names)) stop("format names must be unique")

  fuzz_default <- 1e-12

  # directory entries are sorted by type and name
  character_format <- startsWith(fmt_names, "$")
  type <- ifelse(character_format, "FORMATC ", "FORMAT  ")
  sorted <- order(type, plain, method = "radix")

  formats <- list()

  for (j in sorted) {

    name <- fmt_names[j]
    df <- x[[j]]
    is_chr <- character_format[j]

    if (!is.data.frame(df) || !all(c("start", "label") %in% names(df)) || nrow(df) == 0)
      stop(name, ": a data frame with the columns start and label is required")

    n <- nrow(df)
    start <- df[["start"]]
    end <- if (is.null(df[["end"]])) start else df[["end"]]
    start_excl <- if (is.null(df[["start_excl"]])) logical(n) else df[["start_excl"]]
    end_excl <- if (is.null(df[["end_excl"]])) logical(n) else df[["end_excl"]]
    other <- if (is.null(df[["other"]])) logical(n) else df[["other"]]
    missing <- if (is.null(df[["missing"]])) rep(NA_character_, n) else as.character(df[["missing"]])
    nested <- if (is.null(df[["nested"]])) rep(NA_character_, n) else toupper(df[["nested"]])
    label <- to_sas_encoding(as.character(df[["label"]]), to)
    if (any(is.na(label) & !is.na(df[["label"]]))) stop(name, ": labels cannot be represented in ", to)

    if (anyNA(start_excl) || anyNA(end_excl) || anyNA(other))
      stop(name, ": start_excl, end_excl and other must not be missing")
    if (sum(other) > 1) stop(name, ": only one entry can be other")
    if (any(is.na(label) & is.na(nested))) stop(name, ": labels must not be missing")

    use <- which(!other)
    m <- length(use)

    # ranges with the same label share it, other has its own and is the last one
    key <- ifelse(is.na(nested), paste0("L", label), paste0("N", nested))[use]
    label_rows <- c(use[!duplicated(key)], which(other))
    label_index <- match(key, unique(key)) - 1
    nlabels <- length(label_rows)
    is_nested <- !is.na(nested[label_rows])
    text <- label[label_rows]
    width <- integer(nlabels)
    # decimals of nested formats, 255 if there are none
    decimals <- rep(255L, nlabels)

    for (i in seq_len(nlabels)) {
      if (!is_nested[i]) {
        width[i] <- nchar(text[i], type = "bytes")
        if (width[i] > 32767) stop(name, ": labels are limited to 32767 bytes")
      } else {
        # name, width, a dot and optionally decimals
        ch <- strsplit(nested[label_rows[i]], "")[[1]]
        dot <- match(".", ch, nomatch = length(ch) + 1L)
        body <- ch[seq_len(dot - 1L)]
        dec <- ch[-seq_len(dot)]
        digits <- rev(cumprod(rev(body %in% 0:9))) == 1
        if (dot > length(ch) || length(dec) > 2 || !all(dec %in% 0:9) || !any(digits) || all(digits) ||
              !all(body %in% c(LETTERS, 0:9, "_", "$")))
          stop(name, ": nested formats must look like name and width, e.g. DATE9. or DOLLAR12.2")
        if (length(dec)) decimals[i] <- as.integer(paste(dec, collapse = ""))
        width[i] <- as.integer(paste(body[digits], collapse = ""))
        text[i] <- paste(body[!digits], collapse = "")
      }
    }

    flags <- start_excl[use] * 4L + end_excl[use] * 8L
    fuzz <- 0
    multilabel <- FALSE
    notsorted <- isTRUE(attr(df, "notsorted"))
    lo_tag <- hi_tag <- NULL

    if (is_chr) {

      if (!is.character(start) && !is.factor(start) && !all(is.na(start)))
        stop(name, ": start of a character format must be character")

      lo <- to_sas_encoding(as.character(start[use]), to)
      hi <- to_sas_encoding(as.character(end[use]), to)
      if (any(is.na(lo) & !is.na(start[use])) || any(is.na(hi) & !is.na(end[use])))
        stop(name, ": values cannot be represented in ", to)
      low <- is.na(lo)
      high <- is.na(hi)
      flags <- flags + low * 1L + high * 2L

      if (any(nchar(c(lo, hi), type = "bytes") > 32767, na.rm = TRUE))
        stop(name, ": values are limited to 32767 bytes")
      if (platform == "windows32" && any(low | high | lo != hi | start_excl[use] | end_excl[use]))
        stop(name, ": character ranges are not supported for windows32")

      # records are sorted bytewise by their start, low comes first
      ord <- order(!low, lo, method = "radix")

      # bytewise ranks of the keys, low and high are the outermost ones
      all_keys <- sort(unique(c(lo, hi)), method = "radix")
      a <- match(lo[ord], all_keys)
      b <- match(hi[ord], all_keys)
      a[is.na(a)] <- 0L
      b[is.na(b)] <- length(all_keys) + 1L
      if (any(a > b)) stop(name, ": start is greater than end")

      if (m > 1) {
        prev <- seq_len(m - 1)
        multilabel <- any(b[prev] > a[prev + 1] |
                            (b[prev] == a[prev + 1] & !end_excl[use][ord][prev] & !start_excl[use][ord][prev + 1]))
      }

      # ranges of notsorted formats keep their order
      if (notsorted) ord <- seq_len(m)
      lo <- lo[ord]
      hi <- hi[ord]

    } else {

      if (!is.numeric(start) && !all(is.na(start)))
        stop(name, ": start of a numeric format must be numeric")

      lo <- as.double(start[use])
      hi <- as.double(end[use])
      tags <- c("._", ".", paste0(".", LETTERS))
      parts <- strsplit(toupper(missing[use]), "-", fixed = TRUE)
      lo_tag <- match(vapply(parts, `[`, "", 1), tags) - 1L
      hi_tag <- match(vapply(parts, function(p) p[length(p)], ""), tags) - 1L
      is_missing <- !is.na(missing[use])

      if (any(is_missing & (is.na(lo_tag) | is.na(hi_tag))))
        stop(name, ": missing values are ._ . .A to .Z or ranges of them like .A-.C")
      if (any(!is_missing & (is.na(lo) | is.na(hi))))
        stop(name, ": use the column missing for missing values")

      flags <- flags + (!is_missing & lo == -Inf) * 1L + (!is_missing & hi == Inf) * 2L
      fuzz <- if (is.null(attr(df, "fuzz"))) fuzz_default else attr(df, "fuzz")
      if (!is.numeric(fuzz) || length(fuzz) != 1 || !is.finite(fuzz) || fuzz < 0)
        stop(name, ": the attribute fuzz must be a number >= 0")

      # missing values come first
      ord <- order(!is_missing, ifelse(is_missing, lo_tag, lo))

      # the offset only sorts missing values before numbers; overlaps between
      # missing values and numbers are not compared
      a <- ifelse(is_missing, lo_tag - 100, lo)[ord]
      b <- ifelse(is_missing, hi_tag - 100, hi)[ord]
      if (any(a > b)) stop(name, ": start is greater than end")

      if (m > 1) {
        prev <- seq_len(m - 1)
        # missing values and numbers cannot overlap
        multilabel <- any(is_missing[ord][prev] == is_missing[ord][prev + 1] &
                            (b[prev] > a[prev + 1] |
                               (b[prev] == a[prev + 1] & !end_excl[use][ord][prev] & !start_excl[use][ord][prev + 1])))
      }

      if (notsorted) ord <- seq_len(m)
      lo <- lo[ord]
      hi <- hi[ord]
      lo_tag <- lo_tag[ord]
      hi_tag <- hi_tag[ord]
      lo_tag[!is_missing[ord]] <- NA
    }

    if (multilabel && !isTRUE(attr(df, "multilabel")))
      stop(name, ": ranges overlap, set attr(, \"multilabel\") to TRUE if this is intended")

    formats[[length(formats) + 1]] <- list(
      name = name, label = text, nested = is_nested, width = width, decimals = decimals,
      index = as.integer(label_index[ord]), flags = as.integer(flags[ord]),
      lo = lo, hi = hi, lo_tag = lo_tag, hi_tag = hi_tag,
      other = any(other), multilabel = multilabel, notsorted = notsorted, fuzz = as.double(fuzz)
    )
  }

  # the member name of a sequential catalog, the name of the file if it is a valid one
  member <- toupper(basename(filepath))
  if (endsWith(member, ".SAS7SCAT")) member <- substr(member, 1, nchar(member) - 9)
  chars <- strsplit(member, "")[[1]]
  if (!length(chars) || length(chars) > 32 || !all(chars %in% c(LETTERS, 0:9, "_")) || chars[1] %in% 0:9)
    member <- "FORMATS"

  out <- writesas7bcat(formats, platform, as_datetime(Sys.time()), sequential, member)

  target <- filepath
  replace <- !in_place && file.exists(filepath)
  if (replace) {
    if (file.access(filepath, 2) != 0) stop("no write permission: ", filepath)
    # replace the file a symlink points to, not the link
    filepath <- normalizePath(filepath)
  }
  if (!in_place) {
    # a failed write must not damage an existing file
    target <- tempfile(".readsas", tmpdir = dirname(filepath))
    on.exit(unlink(target))
  }

  writeBin(out, target)
  if (!identical(file.size(target), as.double(length(out)))) stop("could not write file")

  if (replace) Sys.chmod(target, file.mode(filepath), use_umask = FALSE)
  if (!in_place && !file.rename(target, filepath)) stop("could not write ", filepath)
  invisible()
}

#' @rdname write_cat
#' @aliases write.cat
#' @description `write.cat()` is the same function as `write_cat()`.
#' @usage NULL
#' @export
write.cat <- write_cat
