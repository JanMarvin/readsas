# cat2qol
#
# converts the value formats of a SAS catalog into format
# containers of the package qol. Needs readsas and qol.
#
# param catalog a catalog read by read.cat() or the path to a sas7bcat file
#
# details Value formats with single values become `discrete_format()`s, formats
# with ranges become `interval_format()`s. The names are converted to lower case
# and end with a dot, a `$` is dropped. Labels are kept as text. qol has no
# counterpart for nested formats, special missing values, `other` in interval
# formats and character ranges. Such rows are skipped with a warning. Picture
# formats and informats are not converted.
#
# return A named list of format containers.
#
# Usage: formats <- cat2qol("formats.sas7bcat")
cat2qol <- function(catalog) {

  if (!requireNamespace("qol", quietly = TRUE))
    stop("cat2qol() needs the package qol.")

  if (is.character(catalog))
    catalog <- readsas::read.cat(catalog)

  res <- list()

  for (name in names(catalog)) {

    fmt <- catalog[[name]]
    chr <- startsWith(name, "$")

    nested <- !is.na(fmt$nested)
    dot <- !nested & !is.na(fmt$missing) & fmt$missing == "."
    other <- !nested & fmt$other
    point <- !nested & !fmt$other & is.na(fmt$missing) & !fmt$start_excl & !fmt$end_excl & fmt$start == fmt$end
    point[is.na(point)] <- FALSE
    range <- !nested & !fmt$other & is.na(fmt$missing) & !point

    if (chr || !any(range)) {
      use <- which(point | other | dot)
      values <- fmt$start[use]
      labels <- fmt$label[use]
      groups <- unique(labels)
      args <- lapply(groups, function(x) {
        v <- values[labels == x]
        if (any(other[use][labels == x])) {
          v <- as.character(v)
          v[other[use][labels == x]] <- "other"
        }
        v
      })
      names(args) <- groups
      cont <- suppressMessages(do.call(qol::discrete_format, c(args, list(as_character = TRUE))))
    } else {
      use <- which(point | range)
      parts <- vector("list", length(use))
      for (i in seq_along(use)) {
        row <- use[i]
        lo <- if (is.infinite(fmt$start[row]) || is.na(fmt$start[row])) "low" else fmt$start[row]
        hi <- if (is.infinite(fmt$end[row]) || is.na(fmt$end[row])) "high" else fmt$end[row]
        args <- list(c(lo, hi))
        names(args) <- fmt$label[row]
        parts[[i]] <- suppressMessages(do.call(qol::interval_format, c(args, list(include_lower = !fmt$start_excl[row],
                                                                                  include_upper = !fmt$end_excl[row],
                                                                                  as_character = TRUE))))
      }
      cont <- data.table::rbindlist(parts)
    }

    if (length(use) < nrow(fmt))
      warning(name, ": ", nrow(fmt) - length(use), " row(s) have no counterpart in qol and were skipped",
              call. = FALSE)

    res[[name]] <- cont
  }

  names(res) <- make.unique(paste0(tolower(sub("^\\$", "", names(res))), "."))
  res
}

# qol2cat
#
# converts format containers of the package qol to a list for
# readsas::write.cat(). Needs readsas, qol is only needed to create the formats.
#
# @param formats a named list of discrete_format() and interval_format() results,
# e.g. list(age. = age., sex. = sex.). The names become the format names, a trailing
# dot is dropped.
# @param file if given, the catalog is written to this path
# @param ... passed on to readsas::write.cat()
#
# Discrete formats with text values become character formats, their names start
# with a $. The value "other" of qol becomes the other range of SAS. Bounds which
# qol excluded by moving them by a tiny step are written as excluded bounds again.
# Overlapping values or ranges make the format a multilabel format.
#
# Usage: qol2cat(list(age. = age., sex. = sex.), "formats.sas7bcat")
qol2cat <- function(formats, file = NULL, ...) {

  if (!is.list(formats) || is.data.frame(formats) || is.null(names(formats)))
    stop("formats must be a named list of qol formats")

  res <- list()
  step <- .Machine$double.eps * 1000

  for (i in seq_along(formats)) {

    fmt <- as.data.frame(formats[[i]])
    name <- toupper(sub("\\.$", "", names(formats)[i]))
    label <- as.character(fmt$label)

    if (all(c("from", "to") %in% names(fmt))) {

      from <- fmt$from
      to <- fmt$to
      from[from <= -.Machine$double.xmax] <- -Inf
      to[to >= .Machine$double.xmax] <- Inf

      # qol excludes a bound by moving it by (abs(bound) + 1) * step
      start <- ifelse(abs(from) < 10, round(from, 9), signif(from, 12))
      end <- ifelse(abs(to) < 10, round(to, 9), signif(to, 12))
      start_excl <- is.finite(from) & from != start & abs(from - (start + (abs(start) + 1) * step)) <= (abs(start) + 1) * step / 100
      end_excl <- is.finite(to) & to != end & abs(to - (end - (abs(end) + 1) * step)) <= (abs(end) + 1) * step / 100
      start[!start_excl] <- from[!start_excl]
      end[!end_excl] <- to[!end_excl]

      out <- data.frame(start = start, end = end, label = label, start_excl = start_excl, end_excl = end_excl)

      ord <- order(from)
      if (nrow(out) > 1 && any(from[ord][-1] <= cummax(to[ord])[-nrow(out)]))
        attr(out, "multilabel") <- TRUE

    } else if ("value" %in% names(fmt)) {

      value <- fmt$value
      numeric_values <- is.numeric(value)
      if (!numeric_values) {
        number <- suppressWarnings(as.numeric(value))
        numeric_values <- !anyNA(number[!is.na(value)])
        if (numeric_values) value <- number
      }

      other <- !is.na(value) & value == .Machine$integer.max
      missing <- is.na(value)

      if (!numeric_values) name <- paste0("$", name)

      value[other] <- NA
      out <- data.frame(start = value, label = label, other = other, missing = ifelse(missing, ".", NA_character_))
      if (!numeric_values) out$missing <- NA_character_

      if (anyDuplicated(value[!other & !missing]))
        attr(out, "multilabel") <- TRUE

    } else {
      stop(names(formats)[i], " is neither a discrete nor an interval format")
    }

    res[[name]] <- out
  }

  if (!is.null(file))
    readsas::write.cat(res, file, ...)

  invisible(res)
}
