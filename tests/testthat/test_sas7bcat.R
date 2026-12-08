fmt <- system.file("extdata", "formats.sas7bcat", package = "readsas")

test_that("format catalogs are read", {

  res <- read.cat(fmt)

  # informats and picture formats are no value formats
  expect_false(any(c("INF", "@INF", "PCT") %in% names(res)))
  expect_true(all(c("NUM", "$CHR", "A_FORMAT_NAME_WITH_32_CHARACTERS") %in% names(res)))

  num <- res$NUM
  expect_equal(num$missing[1:4], c("._", ".", ".A", ".Z"))
  expect_equal(num$start[5:10], c(-1.5, 0, 1, 2, 3.5, 1e10))
  expect_equal(num$label[5], "negative")

  rng <- res$RNG
  expect_equal(rng$start, c(-Inf, 0, 0, 11, 13, 15, 20, 30, NA))
  expect_equal(rng$end, c(0, 0, 10, 11, 13, 15, 30, Inf, NA))
  expect_equal(which(rng$start_excl), c(3L, 7L))
  expect_equal(which(rng$end_excl), c(1L, 7L))
  expect_equal(rng$label[rng$other], "rest")

  chr <- res[["$CHR"]]
  expect_equal(chr$start, c("", "a", "a rather long character key 0123456789", "bb", "x", NA))
  expect_equal(chr$end[5], "z")

  expect_equal(res$UMLAUT$label, c("\u00c4rger", "\u00d6sterreich", "Ma\u00df", "\u20ac 100"))
  expect_equal(res[["$UMLKEY"]]$start, c("\u00d6l", "\u00e4"))
  expect_equal(nchar(res$LONGLAB$label), c(500L, 5L))
  expect_equal(res$DFLT$nested, c(NA, "DATE9."))

})

test_that("a catalog is applied to the data", {

  dd <- data.frame(
    r = c(-5, 0, 5, 20, 25, 30, 99, NA),
    s = c("a", "bb", "y", "c", "", "x", "zz", "a"),
    d = c(1, 2, 1, 2, 1, 2, 1, 2),
    n = c(3.5, 1, 4, 1, NA, 0, 2, 1)
  )

  tmp <- tempfile(fileext = ".sas7bdat")
  suppressWarnings(write.sas(dd, tmp, formats = c(r = "rng.", s = "$chr.", d = "dflt.", n = "num.")))

  df <- read.sas(tmp, catalog = fmt)

  expect_equal(
    as.character(df$r),
    c("below zero", "zero", "to ten", "rest", "open", "thirty up", "thirty up", NA)
  )
  expect_equal(
    as.character(df$s),
    c("Alpha", "Beta", "x to z", "other", "blank", "x to z", "other", "Alpha")
  )
  # DFLT formats other values with another format, these are kept
  expect_equal(as.character(df$d), rep(c("first", "2"), 4))
  expect_equal(
    as.character(df$n),
    c("three and a half", "one", "4", "one", NA, "zero", "two", "one")
  )
  expect_equal(levels(df$n), c("zero", "one", "two", "three and a half", "4"))

  expect_identical(read.sas(tmp, catalog = read.cat(fmt)), df)
  expect_equal(read.sas(tmp, catalog = fmt, select.cols = "s", select.rows = 3)$s, factor("x to z"))

})

test_that("catalogs of older releases are read", {

  skip_on_cran()
  skip_if_offline()

  url <- "https://github.com/tidyverse/haven/raw/main/tests/testthat/sas/tagged-na.sas7bcat"
  tmp <- tempfile(fileext = ".sas7bcat")
  download.file(url, tmp, quiet = TRUE, mode = "wb")

  res <- read.cat(tmp)
  expect_equal(res$XFMT$missing, c(".A", ".Z"))

})

test_that("other files are rejected", {

  fl <- system.file("extdata", "cars.sas7bdat", package = "readsas")
  expect_error(read.cat(fl), "not a SAS catalog file")

  fmt <- system.file("extdata", "formats.sas7bcat", package = "readsas")
  tmp <- tempfile(fileext = ".sas7bcat")
  writeBin(readBin(fmt, "raw", 16384), tmp)
  expect_error(read.cat(tmp), "invalid catalog")

})

test_that("ranges and fuzz match SAS", {

  fmt <- test_path("..", "fixtures", "formats_ranges.sas7bcat")
  skip_if_not(file.exists(fmt), "the files written by SAS are not available")
  res <- read.cat(fmt)

  long <- res[["$LONG"]]
  expect_equal(long$start[3], "b")
  expect_equal(long$end[3], strrep("b", 30))
  expect_equal(res$MISSR$missing, c("._", ".", ".A-.C", ".Y-.Z", NA, NA))

  x <- c(0.1 + 0.2, 1 - 1e-13, 2 - 1e-13, 3, 4, 9)
  s <- c("a", "d", "e", "i", "kk", "xa")
  tmp <- tempfile(fileext = ".sas7bdat")
  suppressWarnings(
    write.sas(data.frame(x = x, m = x, s = s), tmp, formats = c(x = "fuzz.", m = "multi.", s = "$short."))
  )

  df <- read.sas(tmp, catalog = fmt)

  expect_equal(as.character(df$x), c("point three", "one", "two", "other", "other", "other"))
  # the first matching range is used
  expect_equal(as.character(df$m)[4:6], c("range first", "range first", "second range"))
  expect_equal(
    as.character(df$s),
    c("a to c", "other", "after d to f", "other", "open", "high")
  )

})

test_that("written catalogs are read back", {

  tmp <- tempfile(fileext = ".sas7bcat")

  # enough formats for a directory of several pages and a label of several blocks
  many <- setNames(
    lapply(1:200, function(i) data.frame(start = i, label = paste("value", i))),
    sprintf("many%03dx", 1:200)
  )
  many$long <- data.frame(start = 1, label = strrep("a", 10000))

  for (platform in c("linux", "windows")) {

    # the catalog with ranges is not part of the package
    fls <- c(system.file("extdata", "formats.sas7bcat", package = "readsas"),
             test_path("..", "fixtures", "formats_ranges.sas7bcat"))
    for (fl in fls[file.exists(fls)]) {
      res <- read.cat(fl)
      write.cat(res, tmp, platform = platform)
      # only value formats are written
      attributes(res) <- attributes(res)["names"]
      expect_identical(unclass(read.cat(tmp)), res)
    }

    write.cat(list(), tmp, platform = platform)
    expect_equal(unname(unclass(read.cat(tmp))), list())

    write.cat(many, tmp, platform = platform)
    res <- read.cat(tmp)
    expect_setequal(names(res), toupper(names(many)))
    expect_equal(res$MANY200X$label, "value 200")
    expect_equal(res$LONG$label, strrep("a", 10000))

  }

})

test_that("32 bit Windows catalogs are written", {

  tmp <- tempfile(fileext = ".sas7bcat")

  res <- read.cat(system.file("extdata", "formats.sas7bcat", package = "readsas"))
  single <- vapply(res, function(d) !is.character(d$start) || identical(d$start, d$end), logical(1))
  res <- res[single]
  res[["$ONE"]] <- data.frame(start = c("a", strrep("b", 30)), label = c("short", "long"))

  write.cat(res, tmp, platform = "windows32")
  out <- read.cat(tmp)
  expect_equal(out[["$ONE"]]$start, c("a", strrep("b", 30)))
  expect_identical(out[names(res)[-length(res)]], res[-length(res)])

  expect_error(
    write.cat(list("$a" = data.frame(start = "a", end = "b", label = "x")), tmp, platform = "windows32"),
    "ranges are not supported"
  )

})

test_that("32 bit Windows catalogs are read", {

  skip_on_cran()
  skip_if_offline()

  url <- "https://github.com/antuki/reprex/raw/master/tidyverse_haven_312/"
  fmt <- tempfile(fileext = ".sas7bcat")
  tmp <- tempfile(fileext = ".sas7bdat")
  download.file(paste0(url, "formats.sas7bcat"), fmt, quiet = TRUE, mode = "wb")
  download.file(paste0(url, "dataset_format.sas7bdat"), tmp, quiet = TRUE, mode = "wb")

  res <- read.cat(fmt, encoding = "windows-1252")
  expect_equal(res[["$A"]]$start, c("\u00e01", "\u00e02"))
  expect_equal(res[["$B"]]$label, paste0("modalit\u00e9 b", 1:3))

  df <- read.sas(tmp, catalog = fmt)
  expect_equal(as.character(df$a), paste0("modalit\u00e9 \u00e0", c(1, 2, 2)))

})

test_that("catalogs created on Windows are rewritten", {

  skip_on_cran()
  skip_if_offline()

  url <- "https://github.com/tidyverse/haven/raw/main/tests/testthat/sas/formats.sas7bcat"
  tmp <- tempfile(fileext = ".sas7bcat")
  download.file(url, tmp, quiet = TRUE, mode = "wb")

  res <- read.cat(tmp)
  out <- tempfile(fileext = ".sas7bcat")
  write.cat(res, out, platform = "windows")

  expect_identical(read.cat(out), res)
  expect_equal(file.size(out), file.size(tmp))

})

test_that("invalid formats are not written", {

  tmp <- tempfile(fileext = ".sas7bcat")
  ok <- data.frame(start = 1, label = "a")

  expect_error(write.cat(ok, tmp), "named list")
  expect_error(write.cat(list(a1 = ok), tmp), "invalid format names")
  expect_error(write.cat(list(a = ok, A = ok), tmp), "unique")
  expect_error(write.cat(list("$a" = ok), tmp), "must be character")
  expect_error(write.cat(list(a = data.frame(start = 2, end = 1, label = "a")), tmp), "greater")
  expect_error(write.cat(list(a = rbind(ok, ok)), tmp), "overlap")
  expect_false(file.exists(tmp))

  write.cat(list(a = ok), tmp)
  expect_error(write.cat(list(a = ok), tmp, overwrite = FALSE), "already exists")

})

test_that("picture formats and informats are read", {

  res <- read.cat(system.file("extdata", "formats_informats.sas7bcat", package = "readsas"))
  expect_length(res, 0)

  pic <- attr(res, "pictures")
  expect_equal(sort(names(pic)), c("PDT", "PEXCL", "PMULTI", "PNEST", "PROUND", "PSEP", "PTIME", "PTRUNC"))
  expect_true(attr(pic$PROUND, "round"))
  expect_null(attr(pic$PTRUNC, "round"))
  expect_true(attr(pic$PMULTI, "multilabel"))
  expect_equal(c(pic$PSEP$decsep, pic$PSEP$dig3sep, pic$PSEP$label), c(",", ".", "000.000.009,99"))
  expect_equal(pic$PSEP$mult, 100)
  expect_equal(c(pic$PDT$datatype, pic$PTIME$datatype), c("datetime", "time"))
  expect_equal(pic$PEXCL$prefix, c("<", ""))
  expect_equal(pic$PEXCL$fill, c("#", " "))
  expect_equal(pic$PNEST$nested, c(NA, "DOLLAR12.2"))

  inf <- attr(res, "informats")
  expect_equal(sort(names(inf)), c("$CINF", "$CNEST", "$CSAME", "NINF", "NJUST", "NNEST", "NRNG", "NSAME"))
  expect_equal(inf$NINF$start, c("high", "low", "mid", NA))
  expect_equal(inf$NINF$label, c(3, 1, 2, NA))
  expect_equal(inf$NINF$special, c(NA, NA, NA, "."))
  expect_equal(inf$NRNG$start, c(-Inf, 1, 5, NA))
  expect_equal(inf$NRNG$label, c(NA, 10, 20, NA))
  expect_equal(inf$NRNG$special, c(".A", NA, NA, "_error_"))
  expect_equal(inf$NSAME$special, c(".", "_same_", NA, "._", "_same_"))
  expect_equal(inf$NJUST$label, c(-1.5, 1e10))
  expect_equal(inf$NNEST$nested, c(NA, "COMMA9."))
  expect_equal(inf[["$CINF"]]$label, c("first", "alpha", "beta", "z"))
  expect_equal(inf[["$CSAME"]]$special, c("_same_", NA, "_error_"))
  expect_equal(inf[["$CNEST"]]$nested, c(NA, "$UPCASE8."))

})

test_that("nested formats with decimals are written", {

  tmp <- tempfile(fileext = ".sas7bcat")
  x <- list(a = data.frame(start = 1:2, label = NA_character_, nested = c("DOLLAR12.2", "COMMA9.")))
  write.cat(x, tmp)
  expect_equal(read.cat(tmp)$A$nested, c("DOLLAR12.2", "COMMA9."))

})

test_that("catalogs are printed", {

  res <- read.cat(system.file("extdata", "formats_informats.sas7bcat", package = "readsas"))
  out <- capture.output(print(res))
  expect_match(out[1], "0 value formats, 8 picture formats, 8 informats")
  expect_true(any(grepl("NINF", out)))
  expect_length(out, 19)

  res <- read.cat(system.file("extdata", "formats.sas7bcat", package = "readsas"))
  expect_s3_class(res, "sas7bcat")
  capture.output(expect_identical(print(res), res))

})
