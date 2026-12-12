test_that("transport files are written and read", {

  fl <- tempfile(fileext = ".xpt")
  x <- c(0, -1, 1 / 16, 16, 1 - 2^-53, pi * 10^(-70:70), 7e75, 6e-79, NA)
  d <- data.frame(x = x, s = rep_len(c("", " lead", "K\u00f6ln"), length(x)),
                  day = as.Date("1960-01-01") + seq_along(x),
                  at = as.POSIXct("2026-12-10 12:34:56", tz = "UTC") + seq_along(x))

  for (version in c(5, 8)) {
    write_xpt(d, fl, version = version, dataset_name = "TEST", dataset_label = "a label")
    got <- read_xpt(fl)
    expect_identical(got$x, d$x)
    expect_identical(got$s, d$s)
    expect_identical(got$day, d$day)
    expect_equal(got$at, d$at, ignore_attr = TRUE)
    expect_identical(attr(got, "xport_version"), as.integer(version))
    expect_identical(attr(got, "dataset"), "TEST")
    expect_identical(attr(got, "dataset_label"), "a label")
    expect_identical(file.size(fl) %% 80, 0)
  }

  write_xpt(d, fl, encoding = "latin1")
  expect_identical(read_xpt(fl)$s, d$s)
  expect_identical(attr(read_xpt(fl), "encoding"), "windows-1252")
})

test_that("long names, labels and formats need version 8", {

  fl <- tempfile(fileext = ".xpt")
  d <- data.frame(a_long_variable_name = 1:3, y = c(strrep("z", 500), "", ""))
  labels <- c(strrep("L", 100), "short")

  expect_warning(write_xpt(d["a_long_variable_name"], fl), "a_long_v")
  expect_error(write_xpt(d["y"], fl), "limited to 200 bytes")
  expect_error(write_xpt(data.frame(a = 1, A = 2), fl), "1 to 8 bytes")

  for (format in c("8.2", "MY_VERY_LONG_FORMAT8.2")) {
    write_xpt(d, fl, version = 8, varlabels = labels, formats = c(a_long_variable_name = format))
    got <- read_xpt(fl)
    expect_identical(names(got), names(d))
    expect_identical(got$y, d$y)
    expect_identical(attr(got, "labels"), labels)
    expect_identical(attr(got, "formats"), c(format, ""))
  }

  expect_warning(write_xpt(data.frame(a = 1), fl, varlabels = strrep("L", 41)), "shortened")
  expect_identical(attr(read_xpt(fl), "labels"), strrep("L", 40))
})

test_that("blank rows at the end are kept in version 8", {

  fl <- tempfile(fileext = ".xpt")
  d <- data.frame(s = c("a", "", ""))
  write_xpt(d, fl, version = 8)
  expect_identical(read_xpt(fl)$s, d$s)
  expect_warning(write_xpt(d, fl), "blank rows")
  expect_identical(read_xpt(fl)$s, "a")

  write_xpt(d[0, , drop = FALSE], fl, version = 8)
  expect_identical(dim(read_xpt(fl)), c(0L, 1L))
})

test_that("a transport file holds several data sets", {

  fl <- tempfile(fileext = ".xpt")
  for (version in c(5, 8)) {
    write_xpt(list(CARS = cars, MTCARS = mtcars), fl, version = version)
    expect_message(got <- read_xpt(fl), "returning member 1 of 2: CARS. Other members: MTCARS")
    expect_equal(got, cars, ignore_attr = TRUE)
    expect_identical(attr(got, "members"), c("CARS", "MTCARS"))
    expect_no_message(read_xpt(fl, member = 1))
    expect_equal(read_xpt(fl, member = "mtcars"), read_xpt(fl, member = 2))
    expect_equal(read_xpt(fl, member = 2)$mpg, mtcars$mpg)
  }
  expect_error(read_xpt(fl, member = 3), "no member")
  expect_error(read_xpt(system.file("extdata", "cars.sas7bdat", package = "readsas")), "not a SAS transport")
})

test_that("missing values and attributes are kept", {

  fl <- tempfile(fileext = ".xpt")
  d <- data.frame(x = c(NA, NA, NA, Inf, -Inf, 1))
  attr(d, "missing") <- list(x = c(1L, 27L, 0L, NA, NA, NA))
  write_xpt(d, fl)

  got <- read_xpt(fl, convert = TRUE, missing_type = TRUE)
  expect_identical(got$x, d$x)
  expect_identical(attr(got, "missing")$x, attr(d, "missing")$x)
  expect_identical(read_xpt(fl, missing_type = TRUE)$x, c(NA, NA, NA, NA, NA, 1))

  sas <- tempfile(fileext = ".sas7bdat")
  write_sas(mtcars, sas, varlabels = paste("label of", names(mtcars)))
  write_xpt(read_sas(sas), fl)
  got <- read_xpt(fl)
  expect_identical(attr(got, "labels"), paste("label of", names(mtcars)))
  write_sas(got, sas)
  expect_equal(read_sas(sas), mtcars, ignore_attr = TRUE)
})

test_that("deviations of other writers are read", {

  fl <- tempfile(fileext = ".xpt")
  read_raw <- function() readBin(fl, "raw", file.size(fl))

  # a second number behind the count of long labels
  write_xpt(data.frame(x = 1), fl, version = 8, varlabels = strrep("L", 41))
  raw <- read_raw()
  at <- grepRaw("LABELV8", raw, fixed = TRUE) - 20L
  raw[at + 48:79] <- charToRaw(sprintf("%15d%15d  ", 1L, 0L))
  writeBin(raw, fl)
  expect_identical(attr(read_xpt(fl), "labels"), strrep("L", 41))

  # positions which do not follow the order of the variables
  write_xpt(data.frame(x = 1, s = "ab"), fl)
  raw <- read_raw()
  at <- grepRaw("NAMESTR", raw, fixed = TRUE) - 20L + 80L
  raw[at + 87L] <- as.raw(2)
  raw[at + 140L + 87L] <- as.raw(0)
  writeBin(raw, fl)
  expect_identical(read_xpt(fl)$x, 1)
  expect_identical(read_xpt(fl)$s, "ab")

  # a long name in a version 5 file
  write_xpt(data.frame(longname = 1), fl)
  raw <- read_raw()
  at <- grepRaw("NAMESTR", raw, fixed = TRUE) - 20L + 80L
  raw[at + 88:99] <- charToRaw("longname_too")
  writeBin(raw, fl)
  expect_identical(names(read_xpt(fl)), "longname_too")

  # files appended to each other
  write_xpt(data.frame(y = c("a", "b")), fl, version = 8, dataset_name = "two")
  two <- read_raw()
  write_xpt(data.frame(x = 1:3), fl, dataset_name = "one")
  writeBin(c(read_raw(), two), fl)
  expect_identical(read_xpt(fl)$x, c(1, 2, 3))
  expect_identical(read_xpt(fl, member = "two")$y, c("a", "b"))

  writeBin(charToRaw(paste0("**COMPRESSED** ", strrep(" ", 300))), fl)
  expect_error(read_xpt(fl), "CPORT")
})

test_that("damaged files are not read silently", {

  fl <- tempfile(fileext = ".xpt")
  write_xpt(data.frame(x = 1:100, y = 101:200, z = 1), fl)
  raw <- readBin(fl, "raw", file.size(fl))

  writeBin(raw[seq_len(length(raw) - 80L)], fl)
  expect_warning(read_xpt(fl), "behind the last row")
  writeBin(raw[seq_len(length(raw) - 100L)], fl)
  expect_warning(expect_warning(read_xpt(fl), "complete records"), "behind the last row")
})

test_that("rows, columns and where are selected as with read_sas", {
  d <- data.frame(g = c("a", "b", "a", "c"), x = c(1.5, NA, 3, 4), d = as.Date("2020-01-01") + 0:3,
                  s = c("q", "r", "s", "t"))
  xpt <- tempfile(fileext = ".xpt")
  sas <- tempfile(fileext = ".sas7bdat")
  write_xpt(d, xpt)
  write_sas(d, sas)

  expect_identical(dim(read_xpt(xpt, select_rows = 0)), c(0L, 4L))

  for (args in list(list(select_rows = c(4, 2, 9)), list(select_cols = c("s", "x")),
                    list(select_cols = "x:s", select_rows = 3), list(select_cols = -1),
                    list(where = list(g = c("a", "c"))), list(where = list(d = as.Date("2020-01-03"), x = 3)),
                    list(rownames = TRUE, select_cols = c("g", "x"), select_rows = c(1, 2)))) {
    # rows which do not exist are ignored with a warning
    check <- if (9 %in% args$select_rows) function(x) expect_warning(x, "Reducing") else identity
    check(got <- do.call(read_xpt, c(list(xpt), args)))
    check(want <- do.call(read_sas, c(list(sas), args)))
    expect_equal(got, want, ignore_attr = c("labels", "formats", "informats", "varnames", "vartyps", "colwidth",
                                            names(attributes(want))[-(1:3)], names(attributes(got))[-(1:3)]))
    expect_identical(attr(got, "varnames"), names(got))
  }
})

test_that("factors, formats and metadata survive a round trip", {
  d <- data.frame(f = factor(c("x", "y", NA)), n = c(1, 2, 3), t = as.difftime(c(5, 90, NA), units = "secs"))
  fl <- tempfile(fileext = ".xpt")
  fl2 <- tempfile(fileext = ".xpt")

  write_xpt(d, fl, version = 8, catalog = TRUE, formats = c(n = "z4."), dataset_label = "a label")
  expect_error(write_xpt(d, fl, catalog = TRUE), "catalog already exists")
  got <- read_xpt(fl, catalog = TRUE)
  expect_identical(got$f, d$f)
  write_xpt(got, fl2, catalog = TRUE)
  again <- read_xpt(fl2, catalog = TRUE)
  expect_identical(again$f, d$f)
  expect_identical(again$t, got$t)
  for (a in c("formats", "labels", "colwidth", "vartyps", "dataset_label", "xport_version"))
    expect_identical(attr(again, a), attr(got, a))

  # without a catalog the factor is written as strings, its numeric format is dropped
  write_xpt(got, fl2)
  expect_identical(attr(read_xpt(fl2), "formats"), c("", "Z4.", "TIME8."))
})

test_that("the writer reports what the format cannot hold", {
  fl <- tempfile(fileext = ".xpt")
  expect_error(write_xpt(data.frame(x = 1:3)[, FALSE, drop = FALSE], fl), "number of columns")
  expect_warning(write_xpt(data.frame(x = 1), fl, dataset_label = strrep("a", 41)), "shortened")
  expect_identical(attr(read_xpt(fl), "dataset_label"), strrep("a", 40))
})

test_that("files without variables and unnamed formats of strings round trip", {
  fl <- tempfile(fileext = ".xpt")
  write_xpt(data.frame(), fl)
  expect_identical(dim(read_xpt(fl)), c(0L, 0L))

  write_xpt(data.frame(s = "ab"), fl, formats = c(s = "8."), informats = c(s = "8."))
  got <- read_xpt(fl)
  write_xpt(got, fl)
  expect_identical(attr(read_xpt(fl), "formats"), attr(got, "formats"))
  expect_identical(attr(read_xpt(fl), "informats"), "8.")

  bad <- "\xb5g"
  Encoding(bad) <- "UTF-8"
  expect_error(write_xpt(data.frame(x = 1), fl, varlabels = bad), "label")
  expect_error(write_xpt(data.frame(x = 1), fl, dataset_label = bad), "dataset_label")
  expect_error(write_xpt(data.frame(x = 1), fl, varlabels = "\u20ac", encoding = "latin1"), "label")
})

test_that("strings read with recode = FALSE are written back byte for byte", {
  fl <- tempfile(fileext = ".xpt")
  fl2 <- tempfile(fileext = ".xpt")
  sas <- tempfile(fileext = ".sas7bdat")
  sas2 <- tempfile(fileext = ".sas7bdat")
  bytes <- function(x) lapply(x, function(s) as.integer(charToRaw(s)))
  # micro sign, two bytes which also are valid UTF-8, and undefined in windows-1252
  d <- data.frame(s = c("\u00b5g", "\u00c3\u0178", "a"))

  write_xpt(d, fl, encoding = "windows-1252", varlabels = "\u00b5 label")
  x <- readBin(fl, "raw", 5000)
  x[x == as.raw(0x61) & seq_along(x) > length(x) - 80] <- as.raw(0x81)
  writeBin(x, fl)
  got <- read_xpt(fl, recode = FALSE)
  write_xpt(got, fl2)
  again <- read_xpt(fl2, recode = FALSE)
  expect_identical(bytes(again$s), bytes(got$s))
  expect_identical(bytes(attr(again, "labels")), bytes(attr(got, "labels")))
  expect_identical(bytes(again$s)[[3]], 129L)

  # added strings are converted to the encoding of the file
  got$s[1] <- "\u00e4"
  write_xpt(got, fl2)
  expect_identical(bytes(read_xpt(fl2, recode = FALSE)$s)[[1]], 228L)
  # another encoding converts
  got <- read_xpt(fl, recode = FALSE, select_cols = 1)
  got$s[3] <- "a"
  write_xpt(got, fl2, encoding = "UTF-8")
  expect_identical(read_xpt(fl2)$s, d$s)

  write_sas(d, sas, encoding = "windows-1252", varlabels = "\u00b5 label")
  got <- read_sas(sas, recode = FALSE)
  write_sas(got, sas2)
  again <- read_sas(sas2, recode = FALSE)
  expect_identical(bytes(again$s), bytes(got$s))
  expect_identical(bytes(attr(again, "labels")), bytes(attr(got, "labels")))
  expect_identical(attr(again, "encoding"), attr(got, "encoding"))
  write_xpt(got, fl2)
  expect_identical(bytes(read_xpt(fl2, recode = FALSE)$s), bytes(got$s))
})

test_that("more than 9999 variables fit both versions", {
  fl <- tempfile(fileext = ".xpt")
  d <- as.data.frame(matrix(1, 1, 10001, dimnames = list(NULL, paste0("v", 1:10001))))
  for (version in c(5, 8)) {
    write_xpt(d, fl, version = version)
    expect_identical(names(read_xpt(fl)), names(d))
  }
})

test_that("a row count which includes deleted rows does not add rows", {
  fl <- tempfile(fileext = ".xpt")
  # rows of 8 bytes and of 2 + 8 bytes, the latter followed by padding
  for (d in list(data.frame(x = 1:20), data.frame(s = rep("ab", 21), x = 1:21))) {
    write_xpt(d, fl, version = 8)
    bytes <- readBin(fl, "raw", file.size(fl))
    count <- grepRaw("OBSV8   HEADER RECORD!!!!!!!", bytes, fixed = TRUE) + 28
    for (wrong in c(nrow(d) + 2, 1000)) {
      bytes[count + 0:14] <- charToRaw(sprintf("%15d", wrong))
      writeBin(bytes, fl)
      expect_warning(got <- read_xpt(fl), "deleted rows")
      expect_identical(got$x, as.numeric(d$x))
    }
  }
})

test_that("the largest numbers of the format survive a round trip", {
  fl <- tempfile(fileext = ".xpt")
  d <- data.frame(x = c(2^252, -2^252))
  expect_silent(write_xpt(d, fl))
  expect_identical(read_xpt(fl)$x, d$x)
})

test_that("long variable names are shortened", {
  fl <- tempfile(fileext = ".xpt")
  d <- as.data.frame(matrix(1:12, 1, 12))
  names(d) <- sprintf("variable_%02d", 1:12)
  expect_warning(write_xpt(d, fl), "shortened to 8 bytes: variable_01 -> variable, variable_02 -> variabl2")
  got <- read_xpt(fl)
  expect_identical(names(got), c("variable", paste0("variabl", 2:9), "variab10", "variab11", "variab12"))
  expect_identical(attr(got, "labels")[c(1, 12)], c("variable_01", "variable_12"))
  d <- data.frame(longname_one = 1, longname_two = 2, short = 3)
  expect_warning(write_xpt(d, fl, varlabels = c("given", "", "")), "longname_one -> longname")
  expect_identical(attr(read_xpt(fl), "labels"), c("given", "longname_two", ""))
  expect_no_warning(write_xpt(d, fl, version = 8))
})
