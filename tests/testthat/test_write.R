test_that("basic write sas works", {

  # this x64 file works fine in SAS studio
  tmp <- tempfile(fileext = ".sas7bdat")

  write.sas(mtcars, tmp)
  df <- read.sas(tmp)
  expect_equal(df, mtcars, ignore_attr = TRUE)

  # # 32 bit
  # write.sas(mtcars, tmp, bit32 = TRUE)
  # df <- read.sas(tmp)
  # expect_equal(df, mtcars, ignore_attr = TRUE)

})

test_that("basic write sas works", {

  # this x64 file works fine in SAS studio
  data <- iris
  data$Species <- as.character(data$Species)
  tmp <- tempfile(fileext = ".sas7bdat")

  write.sas(data, tmp)
  df <- read.sas(tmp)
  expect_equal(df, data, ignore_attr = TRUE)

  # # 32 bit
  # write.sas(data, tmp)
  # df <- read.sas(tmp)
  # expect_equal(df, data, ignore_attr = TRUE)

})

test_that("formats work", {

  dd <- data.frame(
    datetime = as.POSIXct("1950-01-02 23:45:43 12:23:45"),
    date = as.Date(Sys.time()),
    num = 1,
    char = "a"
  )

  tmp <- tempfile(fileext = ".sas7bdat")
  write.sas(dd, tmp, bit32 = FALSE)

  attributes(df)$formats


  df <- read.sas(tmp)
  expect_equal(dd, df, ignore_attr = TRUE)

  exp <- c("DATETIME22.3", "DATE9.", "BEST32.", "")
  got <- attributes(df)$formats
  expect_equal(exp, got)

})

test_that("missing and non-ascii strings can be written", {

  dd <- data.frame(a = c("\u00e4\u00f6\u00fc", NA, ""), b = c(1, 2, 3))
  exp <- data.frame(a = c("\u00e4\u00f6\u00fc", "", ""), b = c(1, 2, 3))

  tmp <- tempfile(fileext = ".sas7bdat")
  write.sas(dd, tmp)

  expect_equal(read.sas(tmp), exp, ignore_attr = TRUE)

})

test_that("32 bit files can be written", {

  tmp <- tempfile(fileext = ".sas7bdat")
  dd <- mtcars
  dd$mpg[2] <- NA
  write.sas(dd, tmp, bit32 = TRUE)

  expect_equal(read.sas(tmp), dd, ignore_attr = TRUE)

})

test_that("metadata can span multiple pages", {

  k <- 5000
  dd <- as.data.frame(matrix(rep(c("a", "b"), k), 2, k))
  names(dd) <- sprintf("a_rather_long_name_%d", seq_len(k))
  labs <- sprintf("label of column %d", seq_len(k))

  for (bit32 in c(FALSE, TRUE)) {
    tmp <- tempfile(fileext = ".sas7bdat")
    write.sas(dd, tmp, bit32 = bit32, varlabels = labs)
    got <- read.sas(tmp)
    # the column list spans several subheaders
    expect_true(attr(got, "name_hash"))

    expect_equal(got, dd, ignore_attr = TRUE)
    expect_identical(names(got), names(dd))
    expect_identical(attr(got, "labels"), labs)
    expect_identical(attr(got, "formats"), rep("", k))
  }

})

test_that("SAS limits on names and strings are enforced", {
  fl <- tempfile(fileext = ".sas7bdat")
  d <- data.frame(a = 1, A = 2)
  expect_error(write.sas(d, fl), "unique")
  names(d) <- paste0(strrep("x", 32), c("a", "b"))
  expect_error(write.sas(d, fl), "unique")
  expect_error(write.sas(data.frame(a = strrep("x", 32768)), fl), "32767")
})

test_that("labels of up to 256 bytes are kept", {
  fl <- tempfile(fileext = ".sas7bdat")
  lab <- c(strrep("a", 256), strrep("b", 255))
  d <- data.frame(a = 1, b = 2)
  write.sas(d, fl, varlabels = lab)
  expect_equal(unname(attr(read.sas(fl), "labels")), lab)
  expect_warning(write.sas(d, fl, varlabels = c(strrep("a", 257), "")), "256")
  write.sas(d, fl, bit32 = TRUE, varlabels = lab)
  expect_equal(unname(attr(read.sas(fl), "labels")), lab)
})

test_that("multiple data pages with missing datetimes read back silently", {
  fl <- tempfile(fileext = ".sas7bdat")
  d <- data.frame(i = seq_len(20000) + 0, s = "abc")
  d$t <- as.POSIXct("2020-01-01", tz = "UTC") + d$i
  d$t[c(1, 2, 20000)] <- NA
  for (bit32 in c(FALSE, TRUE)) {
    expect_silent(write.sas(d, fl, bit32 = bit32))
    expect_silent(g <- read.sas(fl))
    expect_equal(g, d, ignore_attr = TRUE)
  }
})

test_that("special missing values are told by their tag byte", {
  fl <- tempfile(fileext = ".sas7bdat")
  write.sas(data.frame(x = c(Inf, -Inf, NA)), fl)

  # the bytes below the tag are not used by SAS
  bytes <- readBin(fl, "raw", file.size(fl))
  for (pos in which(bytes %in% as.raw(c(0xf1, 0xf5)))) {
    if (identical(bytes[pos + 1:2], as.raw(c(0xff, 0xff)))) bytes[pos - 5] <- as.raw(1)
  }
  writeBin(bytes, fl)

  expect_identical(read.sas(fl, convert = TRUE)$x, c(Inf, -Inf, NA))
  expect_identical(read.sas(fl)$x, c(NA_real_, NA_real_, NA_real_))
})

test_that("the release is written without the os version", {
  fl <- tempfile(fileext = ".sas7bdat")
  write.sas(data.frame(x = 1:2), fl)
  got <- read.sas(fl)
  expect_identical(attr(got, "osver"), "")
  expect_identical(attr(got, "sasrel"), "9.0401M7")
  expect_identical(attr(got, "sasserv"), "Linux")
  expect_identical(attr(got, "osname"), "x86_64")
  unlink(fl)
})

test_that("format decimals are written", {
  fl <- tempfile(fileext = ".sas7bdat")
  d <- data.frame(x = 1.5, t = as.POSIXct("2020-01-01", tz = "UTC"))
  write.sas(d, fl)
  expect_equal(attr(read.sas(fl), "formats"), c("BEST32.", "DATETIME22.3"))
})

test_that("infinite values are written as special missing values", {
  fl <- tempfile(fileext = ".sas7bdat")
  d <- data.frame(x = c(1, NA, NaN, Inf, -Inf))
  for (bit32 in c(FALSE, TRUE)) {
    write.sas(d, fl, bit32 = bit32)
    expect_identical(read.sas(fl)$x, c(1, NA, NA, NA, NA))
    expect_identical(read.sas(fl, convert = TRUE)$x, c(1, NA, NA, Inf, -Inf))
  }
})

test_that("invalid input is rejected", {
  fl <- tempfile(fileext = ".sas7bdat")
  expect_error(write.sas(data.frame(a = 1, b = 2), fl, varlabels = "x"), "varlabels")
  expect_error(write.sas(data.frame(a = 1i), fl), "unsupported")
  expect_error(write.sas(data.frame(a = I(matrix(1:4, 2))), fl), "unsupported")
  expect_error(write.sas(data.frame(a = 1), fl, encoding = 78), "encoding")
  expect_error(write.sas(setNames(data.frame(1), ""), fl), "empty")
  d <- setNames(data.frame(1), paste0("a", strrep("\u00e4", 20)))
  expect_warning(write.sas(d, fl), "32 bytes")
  expect_identical(names(read.sas(fl)), paste0("a", strrep("\u00e4", 15)))
})

test_that("formats and durations are written", {
  df <- data.frame(
    d = as.Date("2026-12-03") + 0:1,
    x = c(1.5, NA),
    s = c("a", "b"),
    h = as.difftime(c(90061, NA), units = "secs"),
    m = as.difftime(c(2, 3), units = "mins"),
    w = as.difftime(c(5, 6), units = "days")
  )
  for (bit32 in c(FALSE, TRUE)) {
    fl <- tempfile(fileext = ".sas7bdat")
    write.sas(df, fl, bit32 = bit32, formats = c(d = "yymmn6.", x = "8.2", s = "$char10."),
              dataset_label = "some label")
    got <- read.sas(fl)

    expect_equal(attr(got, "formats"), c("YYMMN6.", "8.2", "$CHAR10.", "TIME8.", "TIME8.", ""))
    expect_equal(got$d, df$d, ignore_attr = TRUE)
    if (isNamespaceLoaded("hms") || isNamespaceLoaded("hmslite")) {
      expect_s3_class(got$h, "hms")
      expect_equal(as.numeric(got$h), c(90061, NA))
      expect_equal(as.numeric(got$m), c(120, 180))
    } else {
      expect_equal(got$h, c("25:01:01", NA))
      expect_equal(got$m, c("00:02:00", "00:03:00"))
    }
    expect_equal(got$w, c(5, 6))
  }

  expect_equal(attr(got, "dataset"), toupper(sub(".sas7bdat", "", basename(fl), fixed = TRUE)))
})

test_that("invalid formats are rejected", {
  df <- data.frame(x = 1, s = "a")
  fl <- tempfile()
  expect_error(write.sas(df, fl, formats = "8.2"), "named")
  expect_error(write.sas(df, fl, formats = c(y = "8.2")), "unknown")
  expect_error(write.sas(df, fl, formats = c(x = "date9")), "period")
  expect_error(write.sas(df, fl, formats = c(x = "$8.")), "starting with")
  expect_error(write.sas(df, fl, formats = c(s = "8.")), "starting with")
  expect_error(write.sas(df, fl, formats = c(x = "8.x")), "invalid")
})

test_that("compressed files are written", {
  n <- 3000
  df <- data.frame(
    x = c(seq_len(n - 3), NA, Inf, -Inf),
    s = rep_len(c("", "a", strrep("b", 5000), strrep(" ", 30), strrep("@", 40), "abc  def"), n),
    t = paste0(strrep("xyz", 30), seq_len(n))
  )
  cases <- expand.grid(bit32 = c(FALSE, TRUE), compress = 1:2)
  for (i in seq_len(nrow(cases))) {
    bit32 <- cases$bit32[i]
    fl <- tempfile()
    plain <- tempfile()
    write.sas(df, fl, compress = cases$compress[i], bit32 = bit32)
    write.sas(df, plain, bit32 = bit32)
    got <- read.sas(fl, convert = TRUE)

    expect_equal(attr(got, "compression"), c("SASYZCRL", "SASYZCR2")[cases$compress[i]])
    expect_equal(got, read.sas(plain, convert = TRUE), ignore_attr = TRUE)
    expect_equal(got$x, df$x)
    expect_equal(got$t, df$t)
    expect_lt(file.size(fl), file.size(plain))

    write.sas(df[0, ], fl, compress = cases$compress[i], bit32 = bit32)
    expect_equal(dim(read.sas(fl)), c(0L, 3L))
  }
  expect_error(write.sas(df, tempfile(), compress = 3), "compress")
})

test_that("the page size is increased to hold a row", {
  df <- data.frame(i = seq_len(20), s = strrep("x", 6000))
  fl <- tempfile()
  for (compress in 0:1) {
    write.sas(df, fl, compress = compress, bit32 = TRUE, size = c(1024, 4096))
    expect_equal(readBin(fl, "integer", 51)[51], 6144L)
    expect_equal(read.sas(fl), df, ignore_attr = TRUE)
  }
})

test_that("compression is detected if the column text is not on page one", {
  df <- data.frame(i = seq_len(20), s = strrep("x", 600))
  fl <- tempfile()
  write.sas(df, fl, compress = 1, size = c(1024, 1024))
  got <- read.sas(fl)
  expect_equal(attr(got, "compression"), "SASYZCRL")
  expect_equal(got, df, ignore_attr = TRUE)
})

test_that("metadata as long as a row is not read as data", {
  set.seed(1)
  x <- replicate(100, paste(sample(c(letters, 0:9), 40, TRUE), collapse = ""))
  df <- data.frame(i = seq_len(100), x = rnorm(100), s = x)
  fl <- tempfile()
  for (bit32 in c(FALSE, TRUE)) {
    write.sas(df, fl, compress = 1, bit32 = bit32)
    expect_equal(read.sas(fl), df, ignore_attr = TRUE)
  }
})

test_that("compressed files have an observation index", {
  set.seed(1)
  s <- replicate(500, paste(sample(c(letters, 0:9), 600, TRUE), collapse = ""))
  df <- data.frame(i = seq_len(500), s = s)
  fl <- tempfile()
  for (bit32 in c(FALSE, TRUE)) {
    write.sas(df, fl, compress = 1, bit32 = bit32, size = c(1024, 1024))
    expect_equal(read.sas(fl), df, ignore_attr = TRUE)
    bytes <- readBin(fl, "raw", file.size(fl))
    pages <- matrix(bytes[-seq_len(1024)], nrow = 1024)
    offset <- if (bit32) 17 else 33
    index <- pages[offset + 1, ] %in% as.raw(c(0x80, 0x90))
    # one root and several leaves
    expect_gt(sum(index), 2)

    # one row per page, all but the first one store the observation number
    at <- if (bit32) 9 else 17
    first <- as.integer(pages[at, !index]) + 256L * as.integer(pages[at + 1, !index])
    expect_equal(sort(first[first > 0]), 2:500)
  }
})

test_that("raw columns are written with a hex format", {
  df <- data.frame(r = as.raw(c(0, 10, 255)))
  fl <- tempfile()
  write.sas(df, fl)
  got <- read.sas(fl)
  expect_equal(attr(got, "formats"), "HEX2.")
  expect_equal(got$r, c(0, 10, 255))
})

test_that("times are formatted without the hms package", {
  skip_if(isNamespaceLoaded("hms") || isNamespaceLoaded("hmslite"))
  expect_equal(convert_to_time(c(14686, 90061.5, -61, NA)), c("04:04:46", "25:01:01", "-00:01:01", NA))
})

test_that("dates after the years 4000 and 8000 round trip", {

  d <- as.Date(c("2024-02-29", "4000-02-28", "4000-03-01", "6000-02-29",
                 "8000-02-28", "8000-03-01", "9999-12-31", NA))
  x <- data.frame(d = d, t = as.POSIXct(as.numeric(d) * 86400 + 86399, origin = "1970-01-01", tz = "UTC"))

  fl <- tempfile(fileext = ".sas7bdat")
  write.sas(x, fl)

  got <- read.sas(fl)
  expect_equal(format(got$d), format(x$d))
  expect_equal(format(got$t), format(x$t))

  got <- read.sas(fl, convert_dates = FALSE)
  expect_equal(got$d[c(2, 3, 5, 6)], c(745153, 745154, 2206122, 2206123))

})

test_that("write.sas checks its input", {

  fl <- tempfile(fileext = ".sas7bdat")

  expect_error(write.sas(mtcars, fl, compress = 3), "compress must be")
  expect_error(write.sas(mtcars, fl, encoding = 1), "unknown encoding")
  expect_error(write.sas(mtcars, fl, formats = c(mpg = "8")), "exactly one period")
  expect_error(write.sas(mtcars, fl, formats = c(mpg = "8.a")), "invalid format")
  expect_error(write.sas(mtcars, fl, formats = c(mpg = "8.99")), "invalid format")
  expect_error(write.sas(mtcars, fl, dataset_label = strrep("a", 257)), "256 bytes")
  expect_error(write.sas(mtcars[0], fl), "number of columns")
  expect_error(write.sas(mtcars, fl, size = c(100, 65536)), "headersize")
  expect_error(write.sas(mtcars, fl, size = c(65536, 100)), "pagesize")
  expect_error(write.sas(mtcars, file.path(fl, "no", "dir")), "could not open")

  x <- "a\xff"
  Encoding(x) <- "UTF-8"
  expect_error(write.sas(data.frame(x = x), fl), "cannot be represented")

})

test_that("write.sas accepts a matrix, a single size and windows encoding", {

  fl <- tempfile(fileext = ".sas7bdat")

  m <- matrix(1:6, 3, dimnames = list(NULL, c("a", "b")))
  write.sas(m, fl, size = 65536)
  expect_equal(read.sas(fl), as.data.frame(m), ignore_attr = TRUE)

  x <- data.frame(x = c("\u00e4\u00f6\u00fc", NA))
  write.sas(x, fl, encoding = 62)
  got <- read.sas(fl)
  expect_equal(got$x, c("\u00e4\u00f6\u00fc", ""))
  expect_equal(attr(got, "encoding"), "windows-1252")

  invisible(capture.output(suppressMessages(expect_message(write.sas(x, fl, debug = TRUE), "vartypes"))))

})

test_that("compressed files with rows as long as metadata are read", {

  fl <- tempfile(fileext = ".sas7bdat")

  # row lengths of 304 and 600 bytes
  for (w in c(304, 600)) {
    x <- data.frame(s = strrep(c("a", "b", "c"), w))
    for (compress in 1:2) {
      write.sas(x, fl, compress = compress)
      expect_equal(read.sas(fl), x, ignore_attr = TRUE)
    }
  }

})

test_that("compressed files stay readable if rows are not compressed", {

  fl <- tempfile(fileext = ".sas7bdat")

  # rows shorter than a subheader pointer
  x <- data.frame(s = rep(c("a", "b"), 5000))
  for (bit32 in c(FALSE, TRUE)) {
    expect_warning(write.sas(x, fl, compress = 1, bit32 = bit32), "too short")
    expect_equal(read.sas(fl), x, ignore_attr = TRUE)
  }

  # an incompressible row starting like a metadata signature
  v <- readBin(as.raw(c(0xfe, 0xfb, 0xff, 0xff, 0x12, 0x34, 0xf0, 0x3f)), "double", endian = "little")
  x <- data.frame(a = c(1.5, v), b = c(pi, exp(1)))
  expect_warning(write.sas(x, fl, compress = 1, bit32 = TRUE), "metadata")
  expect_equal(read.sas(fl), x, ignore_attr = TRUE, tolerance = 0)

})

test_that("a failed write does not damage an existing file", {

  d <- tempfile()
  dir.create(d)
  fl <- file.path(d, "a.sas7bdat")

  write.sas(mtcars, fl)
  expect_error(write.sas(mtcars, fl, size = c(100, 4096)), "headersize")
  expect_equal(nrow(read.sas(fl)), nrow(mtcars))

  write.sas(iris, fl)
  expect_equal(nrow(read.sas(fl)), nrow(iris))
  expect_equal(list.files(d, all.files = TRUE, no.. = TRUE), "a.sas7bdat")

  expect_error(suppressWarnings(write.sas(mtcars, d)), "could not write")
  expect_error(write.sas(mtcars, file.path(d, "no", "a.sas7bdat")), "could not open")

})

test_that("values that would be lost are rejected", {

  fl <- tempfile(fileext = ".sas7bdat")

  # data.frame() of R before 4.2 rejects classes without an as.data.frame method
  x <- data.frame(x = 0)
  x$x <- structure(0, class = "integer64")
  expect_error(write.sas(x, fl), "unsupported column type")
  expect_error(write.sas(data.frame(a = 1), fl, varlabels = "\u4e2d", encoding = 62), "represented")
  expect_error(write.sas(setNames(data.frame(1), "\u4e2d"), fl, encoding = 62), "represented")
  expect_false(file.exists(fl))

})

test_that("pages with more than 32767 rows are written and read", {

  fl <- tempfile(fileext = ".sas7bdat")
  x <- data.frame(s = rep(c("a", "b"), 1e5))
  write.sas(x, fl, size = c(65536, 1048576))
  expect_equal(read.sas(fl), x, ignore_attr = TRUE)

})

test_that("the file can be written in place", {

  d <- tempfile()
  dir.create(d)
  fl <- file.path(d, "a.sas7bdat")

  write.sas(mtcars, fl, in_place = TRUE)
  write.sas(iris, fl, in_place = TRUE)
  expect_equal(nrow(read.sas(fl)), nrow(iris))
  expect_equal(list.files(d, all.files = TRUE, no.. = TRUE), "a.sas7bdat")

})

test_that("existing files are only replaced if overwrite is TRUE", {

  fl <- tempfile(fileext = ".sas7bdat")

  write.sas(mtcars, fl, overwrite = FALSE)
  for (in_place in c(FALSE, TRUE)) {
    expect_error(write.sas(iris, fl, overwrite = FALSE, in_place = in_place), "already exists")
  }
  expect_equal(nrow(read.sas(fl)), nrow(mtcars))

})

test_that("preferred formats can be set as options", {

  fl <- tempfile(fileext = ".sas7bdat")
  x <- data.frame(d = Sys.Date(), e = Sys.Date(), n = 1, s = "a", p = Sys.time(),
                  t = as.difftime(1, units = "secs"), r = as.raw(1))

  op <- options(readsas.date_format = "yymmddn8.", readsas.numeric_format = "8.2",
                readsas.character_format = "$char12.", readsas.datetime_format = "e8601dt19.",
                readsas.time_format = "hhmm5.", readsas.raw_format = "hex4.")
  on.exit(options(op))

  write.sas(x, fl, formats = c(e = "date9."))
  got <- read.sas(fl, convert_dates = FALSE)
  expect_equal(attr(got, "formats"), c("YYMMDDN8.", "DATE9.", "8.2", "$CHAR12.", "E8601DT19.", "HHMM5.", "HEX4."))

  options(readsas.date_format = 9)
  expect_error(write.sas(x, fl), "character strings")

})

test_that("unknown formats are written with a warning", {

  fl <- tempfile(fileext = ".sas7bdat")
  x <- data.frame(d = Sys.Date(), s = "a")

  expect_warning(write.sas(x, fl, formats = c(d = "yyddn6.")), "unknown SAS format.*YYDDN")
  expect_equal(attr(read.sas(fl, convert_dates = FALSE), "formats"), c("YYDDN6.", ""))

  expect_warning(write.sas(x, fl, formats = c(s = "$mine.")), "[$]MINE")

  op <- options(readsas.date_format = "mine8.")
  on.exit(options(op))
  expect_warning(write.sas(x, fl), "MINE")

  options(readsas.date_format = "deudfdd10.")
  expect_silent(write.sas(x, fl, formats = c(s = "$utf8x10.")))

})

test_that("passwords are written like SAS stores them", {
  df <- data.frame(x = 1:3)
  tmp <- tempfile(fileext = ".sas7bdat")

  # read, write and alter, stored in the header XORed with the 4 bytes before them
  stored <- function(...) {
    unlink(tmp)
    write.sas(df, tmp, ...)
    b <- readBin(tmp, "raw", 312)
    vapply(0:2, function(i) paste(xor(b[301:304 + 4 * i], b[297:300]), collapse = ""), "")
  }

  # values taken from files created with SAS
  none <- "4c4e6f65" # "LNoe"
  expect_equal(stored(), rep(none, 3))
  expect_equal(stored(password = "secret"), rep("ba2c1705", 3))
  expect_equal(stored(password = c(read = "A", write = "_", alter = "ABCDEFGH")),
               c("b20b28af", "99f4864d", "2335b2c3"))
  expect_equal(stored(password = c(write = "a09g")), c(none, "9babc269", none))
  expect_equal(read.sas(tmp)$x, 1:3)

  err <- "passwords must have"
  expect_error(write.sas(df, tmp, password = "toolongpw"), err)
  expect_error(write.sas(df, tmp, password = "1abc"), err)
  expect_error(write.sas(df, tmp, password = "a b"), err)
  expect_error(write.sas(df, tmp, password = "\u00e4"), err)
  expect_error(write.sas(df, tmp, password = ""), err)
  expect_error(write.sas(df, tmp, password = c("a", "b")), "single value or named")
  expect_error(write.sas(df, tmp, password = c(pw = "a")), "single value or named")
})

test_that("passwords are checked", {
  df <- data.frame(x = 1:3)
  tmp <- tempfile(fileext = ".sas7bdat")
  write.sas(df, tmp, password = c(read = "abc", write = "def"))

  wrong <- "wrong password"
  expect_message(read.sas(tmp, password = "abd"), wrong)
  expect_message(read.sas(tmp, password = "not valid!"), wrong)
  expect_no_message(read.sas(tmp, password = "ABC"))
  expect_no_message(read.sas(tmp, password = "def"))
  expect_no_message(read.sas(tmp))
  expect_error(read.sas(tmp, password = c("a", "b")), "single string")

  err <- "protected with another password"
  before <- readBin(tmp, "raw", file.size(tmp))
  expect_error(write.sas(df, tmp, password = "abc"), err)
  expect_error(write.sas(df, tmp, password = c(read = "x")), err)
  expect_error(write.sas(df, tmp, password = c(alter = "x")), err)
  expect_identical(readBin(tmp, "raw", file.size(tmp)), before)

  # matching passwords, further ones can be added
  expect_silent(write.sas(df, tmp, password = c(read = "Abc", write = "def", alter = "g")))
  expect_silent(write.sas(df, tmp, password = c(read = "abc")))
  # and the protection can be removed
  expect_silent(write.sas(df, tmp))
  expect_no_message(read.sas(tmp, password = "anything"))
  expect_silent(write.sas(df, tmp, password = "new"))
})

test_that("factors and labelled columns are written with a catalog", {
  df <- data.frame(sex = factor(c("m", "f", NA, "m")), q1 = c(1, 2, 9, 1), yn = c("y", "n", "", "y"),
                   date = factor(c("b", "a", "a", "b")), x = 1:4, stringsAsFactors = FALSE)
  attr(df$q1, "labels") <- c(no = 1, yes = 2, unknown = NA)
  class(df$q1) <- c("haven_labelled", "double")
  attr(df$yn, "labels") <- c(Yes = "y", No = "n")

  tmp <- tempfile(fileext = ".sas7bdat")
  bcat <- sub(".sas7bdat", ".sas7bcat", tmp, fixed = TRUE)

  write.sas(df, tmp)
  expect_false(file.exists(bcat))
  expect_equal(read.sas(tmp)$sex, c("m", "f", "", "m"))

  expect_silent(write.sas(df, tmp, catalog = TRUE))
  expect_named(read.cat(bcat), c("DATE_", "Q1_", "SEX", "$YN"), ignore.order = TRUE)

  raw <- read.sas(tmp)
  expect_equal(raw$sex, c(2, 1, NA, 2))
  expect_equal(raw$q1, c(1, 2, 9, 1))
  expect_equal(attr(raw, "formats"), c("SEX.", "Q1_.", "$YN.", "DATE_.", "BEST32."))

  got <- read.sas(tmp, catalog = TRUE)
  expect_equal(got$sex, df$sex)
  expect_equal(as.character(got$q1), c("no", "yes", "9", "no"))
  expect_equal(as.character(got$yn), c("Yes", "No", "", "Yes"))
  expect_equal(got$date, df$date)
  expect_equal(got$x, 1:4)

  # an existing catalog is not replaced, nothing is written
  unlink(tmp)
  before <- readBin(bcat, "raw", file.size(bcat))
  expect_error(write.sas(df, tmp, catalog = TRUE), "catalog already exists")
  expect_false(file.exists(tmp))
  expect_identical(readBin(bcat, "raw", file.size(bcat)), before)
  expect_error(write.sas(df, tmp, catalog = TRUE, in_place = TRUE, overwrite = FALSE), "already exists")
  expect_silent(write.sas(df["sex"], tmp, catalog = TRUE, in_place = TRUE))
  expect_named(read.cat(bcat), "SEX")
  unlink(bcat)

  # a given format is kept
  write.sas(df["sex"], tmp, catalog = TRUE, formats = c(sex = "$char1."))
  expect_equal(read.sas(tmp)$sex, c("m", "f", "", "m"))
  expect_length(read.cat(bcat), 0)
  expect_equal(read.sas(tmp, catalog = TRUE)$sex, c("m", "f", "", "m"))
})

test_that("further encodings are written", {
  # Shift_JIS and GB18030 are converted by stringi
  skip_if_not_installed("stringi")
  tmp <- tempfile(fileext = ".sas7bdat")
  bcat <- sub(".sas7bdat", ".sas7bcat", tmp, fixed = TRUE)

  cases <- list(
    list("latin1", "ISO-8859-1", "M\u00fcller"),
    list("cp1250", "windows-1250", "\u0141\u00f3d\u017a"),
    list(61, "windows-1251", "\u0414\u0430"),
    list("Shift_JIS", "Shift_JIS", "\u6771\u4eac"),
    list("GB18030", "GB18030", "\u4e2d\U0001f600")
  )
  for (case in cases) {
    df <- data.frame(x = case[[3]], f = factor(case[[3]]))
    names(df)[1] <- case[[3]]
    write.sas(df, tmp, encoding = case[[1]], catalog = TRUE, in_place = TRUE,
              varlabels = c(case[[3]], ""), dataset_label = case[[3]])
    got <- read.sas(tmp, catalog = TRUE)
    expect_equal(attr(got, "encoding"), case[[2]])
    expect_equal(names(got), names(df))
    expect_equal(got[[1]], case[[3]])
    expect_equal(as.character(got$f), case[[3]])
    expect_equal(attr(got, "labels")[1], case[[3]], ignore_attr = TRUE)
    unlink(c(tmp, bcat))
  }

  # characters are not split, 2 bytes each in Shift_JIS
  long <- paste(rep("\u6771", 200), collapse = "")
  df <- setNames(data.frame(1), paste0("a", long))
  expect_warning(expect_warning(write.sas(df, tmp, encoding = "Shift_JIS", varlabels = long),
                                "varname was shortened"), "varlabel was shortened")
  got <- read.sas(tmp)
  expect_equal(names(got), paste0("a", substr(long, 1, 15)))

  unlink(tmp)
  expect_error(write.sas(data.frame(x = "\u6771"), tmp, encoding = "latin1"), "cannot be represented")
  expect_error(write.sas(data.frame(f = factor("\u6771")), tmp, encoding = "latin1", catalog = TRUE),
               "cannot be represented")
  expect_error(write.sas(data.frame(x = 1), tmp, encoding = "nope"), "unknown encoding")
  expect_error(write.sas(data.frame(x = 1), tmp, encoding = "IBM037"), "not supported")
  expect_error(write.sas(data.frame(x = 1), tmp, encoding = "UTF-16"), "unknown encoding")
  expect_false(file.exists(tmp))
  expect_false(file.exists(bcat))

  # character values of formats are compared in the target encoding
  fmt <- list("$cur" = data.frame(start = c("\u20ac", "\u00e4", "z"), label = c("euro", "ae", "zed")))
  write.cat(fmt, bcat, encoding = "windows-1252")
  got <- read.cat(bcat, encoding = "windows-1252")
  expect_equal(got[["$CUR"]]$start, c("z", "\u20ac", "\u00e4"))
})

test_that("data read from a file is written as it was", {
  fl <- tempfile(fileext = ".sas7bdat")
  d <- data.frame(n = c(1.5, NA), s = c("ab", ""), d = as.Date("2026-01-01") + 0:1, i = c(1, 2), t = c(-61, NA))
  write.sas(d, fl, formats = c(n = "comma12.2", s = "$char10.", d = "ddmmyy10.", t = "time8."),
            varlabels = c("N", "S", "D", "", "T"),
            dataset_label = "my label", dataset_name = "ORIGINAL", compress = 1)
  x <- read.sas(fl)

  out <- tempfile(fileext = ".sas7bdat")
  write.sas(x, out)
  y <- read.sas(out)
  same <- c("formats", "informats", "labels", "colwidth", "vartyps", "dataset", "dataset_label",
            "compression", "encoding", "pagesize", "headersize", "bit32")
  expect_equal(y, x, ignore_attr = TRUE)
  expect_equal(attributes(y)[same], attributes(x)[same])

  # arguments and changed columns take precedence
  x$d <- format(x$d)
  write.sas(x, out, formats = c(n = "8.1"), dataset_name = "OTHER", compress = 0)
  y <- read.sas(out)
  expect_equal(attr(y, "dataset"), "OTHER")
  expect_equal(attr(y, "compression"), "")
  expect_equal(attr(y, "formats")[1:3], c("8.1", "$CHAR10.", ""))
})

test_that("the hash table of the names is found", {
  f <- tempfile(fileext = ".sas7bdat")
  d <- as.data.frame(setNames(as.list(1:300 + 0), paste0("variable_", 1:300)))
  write.sas(d, f)
  expect_true(attr(read.sas(f, select.rows = 0), "name_hash"))
  write.sas(d[1], f)
  expect_identical(attr(read.sas(f), "name_hash"), NA)
  names(d)[1:3] <- c("\u00e4rger", "Gr\u00f6\u00dfe", "\u00ff")
  write.sas(d, f)
  expect_true(attr(read.sas(f), "name_hash"))
  # no table is written if it cannot be built for a name
  names(d)[1] <- "\u03c9"
  write.sas(d, f)
  x <- read.sas(f)
  expect_identical(attr(x, "name_hash"), NA)
  expect_identical(names(x), names(d))
})

test_that("further date formats are converted", {
  f <- tempfile(fileext = ".sas7bdat")
  d <- data.frame(a = as.Date("2021-01-02"), b = as.POSIXct("2021-01-02 03:04:05", tz = "UTC"))
  attr(d$a, "format.sas") <- "NLDATEL18."
  attr(d$b, "format.sas") <- "NLDATML30."
  write.sas(d, f)
  x <- read.sas(f)
  expect_identical(format(x$a), "2021-01-02")
  expect_identical(format(x$b, "%Y-%m-%d %H:%M:%S", tz = "UTC"), "2021-01-02 03:04:05")
})

test_that("unknown words of the row size subheader do not stop reading", {
  f <- tempfile(fileext = ".sas7bdat")
  d <- data.frame(a = 1:10 + 0)
  write.sas(d, f, bit32 = TRUE)
  b <- readBin(f, "raw", file.size(f))
  rowsize <- grepRaw(as.raw(rep(0xf7, 4)), b, fixed = TRUE)
  b[rowsize + 440] <- as.raw(8)
  writeBin(b, f)
  expect_equal(read.sas(f)$a, d$a)
})

test_that("the column list stores the capped free space of its page", {
  fil <- tempfile(fileext = ".sas7bdat")
  write.sas(data.frame(a = 1, b = 2), fil, size = 131072)
  raws <- readBin(fil, "raw", file.size(fil))
  at <- grepRaw(as.raw(c(0xfe, rep(0xff, 7))), raws, fixed = TRUE)
  expect_equal(readBin(raws[at + 10:11], "integer", size = 2, endian = "little"), 32764 - 52)
})

test_that("the column counts include every variable length subheader", {
  fil <- tempfile(fileext = ".sas7bdat")
  dat <- as.data.frame(setNames(as.list(1:300), paste0("variable", 1:300)))
  write.sas(dat, fil, size = 4096)
  raws <- readBin(fil, "raw", file.size(fil))
  starts <- grepRaw(as.raw(c(0, 0xfc, rep(0xff, 6))), raws, fixed = TRUE, all = TRUE)
  at <- starts[raws[starts + 112] == as.raw(12)]
  kinds <- readBin(raws[at + 16:19], "integer", size = 4, endian = "little")
  expect_gt(kinds, 4)
  expect_equal(read.sas(fil), dat, ignore_attr = TRUE)
})

test_that("indexes are written and read back", {

  fil <- tempfile(fileext = ".sas7bdat")
  ndx <- sub(".sas7bdat", ".sas7bndx", fil, fixed = TRUE)
  n <- 20000
  dat <- data.frame(
    id = as.double(c(NA, -1.5, 0, seq_len(n - 3))),
    grp = c("", "M\u00fcller", rep(c("a", "b"), length.out = n - 2)),
    one = 1,
    k = sprintf("%0700d", n:1)
  )
  indexes <- list("id", "grp", gi = c("grp", "id"), "one", "k")
  names(indexes)[names(indexes) != "gi"] <- ""
  attr(indexes, "unique") <- attr(indexes, "nomiss") <- logical(5)

  for (compress in 0:2) {
    write.sas(dat, fil, compress = compress, indexes = indexes)
    got <- read.sas(fil)
    expect_equal(got, dat, ignore_attr = TRUE)
    expect_identical(attr(got, "indexes"), indexes)
    expect_equal(sas_index(fil)$variables, c("id", "grp", "grp, id", "one", "k"))
    expect_identical(sas_index(fil)$name, c("", "", "gi", "", ""))
    expect_identical(sas_index_rows(fil, list(id = c(NA, 17, n))), c(1L, 20L))
    expect_identical(sas_index_rows(fil, list(grp = "M\u00fcller")), 2L)
    expect_identical(sas_index_rows(fil, list(grp = c("a", ""), id = c(0, NA))), c(1L, 3L))
    # more rows than fit on a page of the index
    expect_identical(sas_index_rows(fil, list(one = 1)), seq_len(n))
    # a tree with several levels
    expect_identical(sas_index_rows(fil, list(k = dat$k[c(1, 9999, n)])), c(1L, 9999L, as.integer(n)))
  }

  # data read from a file keeps its indexes, as far as the variables are there
  copy <- tempfile(fileext = ".sas7bdat")
  write.sas(got, copy)
  expect_identical(attr(read.sas(copy), "indexes"), indexes)
  expect_true(file.exists(sub(".sas7bdat", ".sas7bndx", copy, fixed = TRUE)))
  write.sas(got, copy, indexes = NULL)
  expect_null(attr(read.sas(copy), "indexes"))
  expect_identical(attr(read.sas(fil, select.cols = c("id", "k")), "indexes"), structure(indexes[c(1, 5)], unique = logical(2), nomiss = logical(2)))

  expect_error(write.sas(dat, fil, indexes = "nope"), "unknown columns")
  expect_error(write.sas(dat, fil, indexes = list(c("id", "grp"))), "need a name")
  expect_error(write.sas(dat, fil, indexes = list(id = c("id", "grp"))), "differ from the variable names")
  expect_error(write.sas(dat, fil, indexes = list("id", "id")), "twice")
  expect_error(write.sas(dat, fil, indexes = "id", bit32 = TRUE), "64 bit")
  expect_error(write.sas(dat[0, ], fil, indexes = "id"), "one row")
  expect_warning(write.sas(got, copy, bit32 = TRUE), "indexes are only written")

  unlink(c(fil, ndx, copy))

})

test_that("indexes of Windows files are written and read back", {

  fil <- tempfile(fileext = ".sas7bdat")
  ndx <- sub(".sas7bdat", ".sas7bndx", fil, fixed = TRUE)
  n <- 20000
  dat <- data.frame(id = c(NA, seq_len(n - 1)), grp = c("", "b", rep("a", n - 2)), one = 1)
  indexes <- list("id", gi = c("grp", "id"), "one")
  names(indexes)[names(indexes) != "gi"] <- ""

  for (compress in 0:1) {
    write.sas(dat, fil, compress = compress, indexes = indexes, platform = "windows")
    expect_equal(readBin(ndx, "raw", 40)[c(33, 40)], charToRaw("\"2"))
    expect_equal(sas_index(fil)$variables, c("id", "grp, id", "one"))
    expect_identical(sas_index_rows(fil, list(id = c(NA, 17, n - 1))), c(1L, 18L, as.integer(n)))
    expect_identical(sas_index_rows(fil, list(grp = "b", id = 1)), 2L)
    expect_identical(sas_index_rows(fil, list(one = 1)), seq_len(n))
  }

  expect_error(write.sas(dat, fil, indexes = "id", platform = "windows32"), "64 bit")

  unlink(c(fil, ndx))

})

test_that("index names are mapped with rownames", {

  fil <- tempfile(fileext = ".sas7bdat")
  copy <- tempfile(fileext = ".sas7bdat")
  dat <- data.frame(
    rn = c(10L, 20L, 30L, 40L),
    id = c(3, 1, 2, 4),
    grp = c("a", "b", "a", "b")
  )
  indexes <- list("id", g = c("grp", "id"))
  names(indexes)[1] <- ""
  attr(indexes, "unique") <- attr(indexes, "nomiss") <- logical(2)

  write.sas(dat, fil, indexes = indexes)
  got <- read.sas(fil, rownames = TRUE)
  expect_identical(rownames(got), c("10", "20", "30", "40"))
  expect_identical(attr(got, "indexes"), indexes)

  write.sas(got, copy)
  expect_identical(sas_index(copy)$variables, c("id", "grp, id"))

  unlink(c(fil, copy, sub(".sas7bdat", ".sas7bndx", c(fil, copy), fixed = TRUE)))
})

test_that("formats keep their case with and without a catalog", {

  fil <- tempfile(fileext = ".sas7bdat")
  dat <- data.frame(a = c(1, 2), s = factor(c("x", "y")))
  write.sas(dat, fil, formats = c(a = "comma8.2"), catalog = TRUE)

  # SAS accepts format names in lower case, the writer uses upper case
  bytes <- readBin(fil, "raw", file.size(fil))
  name <- charToRaw("COMMA")
  for (pos in which(bytes == name[1])) {
    if (identical(bytes[pos + 0:4], name)) bytes[pos + 0:4] <- charToRaw("comma")
  }
  writeBin(bytes, fil)

  expect_identical(attr(read.sas(fil), "formats")[1], "comma8.2")
  got <- read.sas(fil, catalog = TRUE)
  expect_identical(attr(got, "formats")[1], "comma8.2")
  expect_s3_class(got$s, "factor")

  unlink(c(fil, sub(".sas7bdat", ".sas7bcat", fil, fixed = TRUE)))
})

test_that("an index file of a replaced data set is removed", {

  fil <- tempfile(fileext = ".sas7bdat")
  ndx <- sub(".sas7bdat", ".sas7bndx", fil, fixed = TRUE)
  dat <- data.frame(id = 1:3)

  write.sas(dat, fil, indexes = "id")
  expect_true(file.exists(ndx))
  write.sas(dat, fil)
  expect_false(file.exists(ndx))
  expect_null(attr(read.sas(fil), "indexes"))

  write.sas(dat, fil, indexes = "id")
  write.sas(dat, fil, in_place = TRUE)
  expect_false(file.exists(ndx))

  unlink(fil)
})

test_that("generated format names do not end in a digit", {

  fil <- tempfile(fileext = ".sas7bdat")
  dat <- data.frame(
    a = factor(c("x", "y", "x")),
    b = factor(c("u", "v", "v")),
    c = factor(c("p", "q", "p"))
  )
  names(dat) <- c(paste0(strrep("a", 24), "1x"), "a1", "a2")
  write.sas(dat, fil, catalog = TRUE)

  got <- read.sas(fil, catalog = TRUE)
  expect_true(all(vapply(got, is.factor, NA)))
  expect_equal(got, dat, ignore_attr = TRUE)
  fmt <- attr(got, "formats")
  expect_false(any(substr(fmt, nchar(fmt) - 1, nchar(fmt) - 1) %in% 0:9))
  expect_identical(anyDuplicated(fmt), 0L)

  unlink(c(fil, sub(".sas7bdat", ".sas7bcat", fil, fixed = TRUE)))
})

test_that("the extension is handled the same way for all files", {

  # the directory contains the extension as well
  dir <- tempfile(fileext = ".sas7bdat.d")
  dir.create(dir)
  dat <- data.frame(id = 1:3, g = factor(c("a", "b", "a")))

  for (name in c("x.sas7bdat", "Y.SAS7BDAT")) {
    fil <- file.path(dir, name)
    write.sas(dat, fil, indexes = "id", catalog = TRUE)
    stem <- substr(name, 1, nchar(name) - 9)
    expect_true(all(file.exists(file.path(dir, paste0(stem, c(".sas7bndx", ".sas7bcat"))))))
    expect_identical(sas_index(fil)$variables, "id")
    expect_identical(sas_index_rows(fil, list(id = 2)), 2L)
    expect_identical(attr(read.sas(fil), "dataset"), toupper(stem))
    expect_s3_class(read.sas(fil, catalog = TRUE)$g, "factor")
  }
  expect_identical(length(list.files(dir)), 6L)

  unlink(dir, recursive = TRUE)
})

test_that("only columns with non-ASCII strings are converted", {
  fl <- tempfile(fileext = ".sas7bdat")
  df <- data.frame(a = c("x", "y"), b = c("x", "M\u00fcnchen"), c = c("K\u00f6ln", "y"),
                   d = strrep("z", 40))

  for (compress in 0:2) {
    write.sas(df, fl, encoding = 62, compress = compress)
    expect_equal(read.sas(fl), df, ignore_attr = TRUE)
    expect_equal(read.sas(fl, select.rows = 2)$b, df$b[2])
    expect_equal(read.sas(fl, select.cols = c("a", "c")), df[c("a", "c")], ignore_attr = TRUE)
  }

  write.sas(df, fl, encoding = 62)
  got <- read.sas(fl, rownames = TRUE)
  expect_equal(got$c, df$c[1:2])
  expect_equal(rownames(got), df$a)
})

test_that("32 bit files use the platform bytes of 32 bit Linux", {
  fl <- tempfile(fileext = ".sas7bdat")
  write.sas(mtcars, fl, bit32 = TRUE)
  header <- as.integer(readBin(fl, "raw", 80))
  expect_equal(header[c(40, 50, 64, 73, 74) + 1], c(1, 2, 1, 32, 2))
})

test_that("files with other number formats or EBCDIC stop with an error", {
  fl <- tempfile(fileext = ".sas7bdat")
  write.sas(mtcars, fl)
  file <- readBin(fl, "raw", file.size(fl))

  for (format in c(1, 4)) {
    x <- file
    x[39] <- as.raw(format)
    writeBin(x, fl)
    expect_error(read.sas(fl), "not supported")
  }

  x <- file
  x[85:92] <- as.raw(c(0xe2, 0xc1, 0xe2, 0x40, 0xc6, 0xc9, 0xd3, 0xc5))
  writeBin(x, fl)
  expect_error(read.sas(fl), "EBCDIC")
})

test_that("index and data set have the same update cycle", {
  fl <- tempfile(fileext = ".sas7bdat")
  ndx <- sub("sas7bdat$", "sas7bndx", fl)
  df <- data.frame(a = as.double(1:100), b = as.double(100:1), c = strrep("x", 40))
  cycle <- function(file, at) readBin(readBin(file, "raw", at + 4)[at + 1:4], "integer", size = 4, endian = "little")

  for (indexes in list("a", list("a", "b"), list("a", "b", "c", d = c("a", "b")))) {
    for (compress in 0:1) {
      write.sas(df, fl, indexes = indexes, compress = compress)
      expect_equal(sas_index_rows(fl, list(a = 5)), 5L)

      bytes <- readBin(fl, "raw", file.size(fl))
      rowsize <- grepRaw(as.raw(c(0xf7, 0xf7, 0xf7, 0xf7, 0, 0, 0, 0)), bytes, offset = 8192, fixed = TRUE)
      expect_equal(cycle(ndx, 8192 + 88), cycle(fl, rowsize - 1 + 16))
    }
  }

  x <- readBin(ndx, "raw", file.size(ndx))
  x[8192 + 89] <- as.raw(as.integer(x[8192 + 89]) + 1L)
  writeBin(x, ndx)
  expect_error(sas_index_rows(fl, list(a = 5)), "update cycles")
})

test_that("index keys of dates are converted like written dates", {

  fil <- tempfile(fileext = ".sas7bdat")
  dat <- data.frame(
    d = as.Date(c("1960-01-01", "4000-03-01", "2000-03-17", "8100-01-01")),
    t = as.POSIXct(c("1960-01-01", "4000-03-01", "2000-03-17", "8100-01-01"), tz = "UTC"),
    n = 1:4
  )
  write.sas(dat, fil, indexes = list("d", "t"))

  expect_identical(sas_index_rows(fil, list(d = dat$d[c(2, 4)])), c(2L, 4L))
  expect_identical(sas_index_rows(fil, list(t = dat$t[c(2, 4)])), c(2L, 4L))
  expect_identical(sas_index_rows(fil, list(d = dat$d[3])), 3L)
  expect_error(sas_index_rows(fil, list(d = "a")), "is a numeric variable")

  unlink(c(fil, sub(".sas7bdat", ".sas7bndx", fil, fixed = TRUE)))
})

test_that("index lookups without matching rows", {

  fil <- tempfile(fileext = ".sas7bdat")
  write.sas(data.frame(id = 1:8, s = letters[1:8]), fil, indexes = list("id", "s"))

  expect_identical(sas_index_rows(fil, list(id = 99)), integer(0))
  expect_identical(sas_index_rows(fil, list(s = "z")), integer(0))
  expect_identical(sas_index_rows(fil, list(id = numeric(0))), integer(0))
  expect_identical(nrow(read.sas(fil, where = list(id = 99))), 0L)

})

test_that("rows are read in blocks", {

  set.seed(42)
  n <- 3000
  df <- data.frame(
    x = rnorm(n),
    i = sample(c(1:5, NA), n, TRUE),
    s = sample(c("a", "bb", "\u00e4\u00f6", "", strrep("z", 30)), n, TRUE),
    d = as.Date("2020-01-01") + seq_len(n)
  )

  fil <- tempfile(fileext = ".sas7bdat")

  for (compress in 0:2) {
    write.sas(df, fil, compress = compress)

    got <- read.sas(fil)
    expect_equal(got$x, df$x)
    expect_equal(got$i, df$i)
    expect_identical(got$d, df$d)
    expect_identical(got$s, df$s)

    rows <- c(1, 7, 64, 65, 1500, 3000)
    expect_identical(read.sas(fil, select.rows = rows)$s, df$s[rows])
    expect_identical(read.sas(fil, select.cols = "s")$s, got$s)
  }

})

test_that("numbers stored with less than 8 bytes are read", {

  # values that are kept if the low bytes are dropped
  vals <- c(1, -2.5, NA, 1024, 0.5, 0)
  df <- data.frame(a3 = vals, a4 = vals, a5 = vals, a6 = vals, a7 = vals)

  fil <- tempfile(fileext = ".sas7bdat")
  write.sas(df, fil, compress = 0)

  short <- read.sas(fil)
  attr(short, "colwidth") <- 3:7

  for (compress in 0:2) {
    write.sas(short, fil, compress = compress)
    expect_identical(attr(read.sas(fil, select.rows = 0), "colwidth"), 3:7)

    got <- read.sas(fil)
    expect_equal(got[names(df)], df, ignore_attr = TRUE)
  }

})

test_that("language prefixed date formats are read as dates", {
  fl <- tempfile(fileext = ".sas7bdat")
  on.exit(unlink(fl))

  x <- data.frame(
    d = as.Date("2000-03-17") + 0:1,
    t = as.POSIXct("2012-11-10 03:49:19", tz = "UTC") + 0:1
  )
  write.sas(x, fl, formats = c(d = "deudfdd10.", t = "deudfdt20."))
  got <- read.sas(fl)
  expect_s3_class(got$d, "Date")
  expect_s3_class(got$t, "POSIXct")
  expect_equal(got$d, x$d)
  expect_equal(as.numeric(got$t), as.numeric(x$t))
})

test_that("generated format names use up to 32 bytes", {

  fil <- tempfile(fileext = ".sas7bdat")
  dat <- data.frame(
    a = factor(c("x", "y", "x")),
    b = factor(c("u", "v", "v")),
    c = c("p", "q", "p"),
    d = c("p", "q", "q")
  )
  names(dat) <- c(strrep("a", 32), paste0(strrep("b", 31), "1"), strrep("c", 32), paste0(strrep("c", 31), "d"))
  for (i in 3:4) attr(dat[[i]], "labels") <- c(first = "p", second = "q")
  write.sas(dat, fil, catalog = TRUE)

  got <- read.sas(fil, catalog = TRUE)
  fmt <- attr(got, "formats")
  expect_identical(fmt[1], paste0(strrep("A", 32), "."))
  expect_identical(fmt[2], paste0(strrep("B", 31), "_."))
  expect_identical(anyDuplicated(fmt), 0L)
  expect_true(all(nchar(fmt) <= 33))
  expect_equal(got[1:2], dat[1:2], ignore_attr = TRUE)

  unlink(c(fil, sub(".sas7bdat", ".sas7bcat", fil, fixed = TRUE)))
})

# names and labels in several heaps, a long format and informat name, as in a file of SAS
seq_wide <- as.data.frame(as.list(as.numeric(1:300)), col.names = paste0("v", 1:300))
seq_wide$x <- 0
seq_wide$j <- 1
seq_wide_file <- tempfile(fileext = ".sas7bdat")
suppressWarnings(write_sas(seq_wide, seq_wide_file, formats = c(x = "LONGFORMATNAME."),
  varlabels = c(sprintf("a fairly long label for variable number %d to fill the string heap", 1:300), "", "")))
seq_wide <- read_sas(seq_wide_file)
attr(seq_wide, "informats")[301] <- "LONGINFORMATNAME."
unlink(seq_wide_file)

test_that("sequential files are written", {
  dir <- tempfile()
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))

  dat <- seq_wide
  tmp <- file.path(dir, "wide.sas7sdat")
  expect_warning(write_sas(dat, tmp), "LONGFORMATNAME")
  got <- read_sas(tmp)
  expect_equal(got, dat, ignore_attr = TRUE)
  for (a in c("labels", "formats", "informats"))
    expect_identical(attr(got, a), attr(dat, a))
  # the header and a single block
  expect_equal(file.size(tmp), 131072 * 2)

  # length words never span two blocks
  n <- 20000
  big <- data.frame(c = sprintf("%020d", seq_len(n)), i = seq_len(n) + 0.5)
  tmp <- file.path(dir, "big.sas7sdat")
  write_sas(big, tmp, dataset_label = "rows over several blocks", formats = c(i = "DOLLAR8.2"))
  got <- read_sas(tmp)
  expect_equal(got, big, ignore_attr = TRUE)
  expect_equal(attr(got, "dataset_label"), "rows over several blocks")
  expect_equal(attr(got, "formats"), c("", "DOLLAR8.2"))

  # the end marker is not in the last block: every length word is read
  raw_file <- readBin(tmp, "raw", file.size(tmp))
  writeBin(c(raw_file, raw(131072)), tmp)
  expect_equal(read_sas(tmp), got)
  expect_equal(read_sas(tmp, select_rows = n), big[n, ], ignore_attr = TRUE)
  # a file cut within the rows, with a page count of 0 as SAS writes it into a stream
  cut <- raw_file[seq_len(131072 * 3 + 1000)]
  cut[209:216] <- as.raw(0)
  writeBin(cut, tmp)
  expect_error(read_sas(tmp), "invalid row in the sequential file")

  # factors, a sequential catalog and declarations of indexes
  dat <- data.frame(id = 1:3, sex = factor(c("m", "f", "m")), s = c("a", "b", "c"))
  tmp <- file.path(dir, "fac.sas7sdat")
  write_sas(dat, tmp, catalog = TRUE, indexes = list("id", ids = c("id", "s")))
  expect_true(file.exists(file.path(dir, "fac.sas7scat")))
  expect_false(file.exists(file.path(dir, "fac.sas7bndx")))
  got <- read_sas(tmp, catalog = TRUE)
  expect_equal(got, dat, ignore_attr = TRUE)
  indexes <- list("id", ids = c("id", "s"))
  names(indexes)[1] <- ""
  attr(indexes, "unique") <- attr(indexes, "nomiss") <- logical(2)
  expect_identical(attr(got, "indexes"), indexes)

  # no rows and a single column
  tmp <- file.path(dir, "one.sas7sdat")
  write_sas(data.frame(x = numeric()), tmp)
  expect_equal(dim(read_sas(tmp)), c(0L, 1L))

  expect_error(write_sas(dat, tmp, bit32 = TRUE, indexes = list("id")), "64 bit")
  expect_error(write_sas(dat, tmp, platform = "windows", indexes = list("id")), "without indexes")
  expect_error(write_sas(dat, tmp, platform = "windows", bit32 = TRUE), "windows32")
  expect_error(write_sas(dat, tmp, sequential = NA), "TRUE or FALSE")
})

test_that("missing values keep their kind on Linux and Windows", {
  tmp <- tempfile(fileext = ".sas7sdat")
  on.exit(unlink(tmp))

  # .A and ._ with the tags of Linux
  a <- readBin(as.raw(c(0, 0, 0, 0, 0, 0xfd, 0xff, 0xff)), "double", endian = "little")
  u <- readBin(as.raw(c(0, 0, 0, 0, 0, 0xff, 0xff, 0xff)), "double", endian = "little")
  dat <- data.frame(x = c(1, NA, Inf, -Inf, a, u))

  # Linux numbers the tags, Windows stores the complement of the character
  tags <- list(linux = c(0xfe, 0xf5, 0xf1, 0xfd, 0xff), windows = c(0xd1, 0xb6, 0xb2, 0xbe, 0xd2),
               windows32 = c(0xd1, 0xb6, 0xb2, 0xbe, 0xd2))
  data_set <- tempfile(fileext = ".sas7bdat")
  on.exit(unlink(data_set), add = TRUE)
  for (platform in names(tags)) {
    # sequential files and data sets
    for (fl in c(tmp, data_set)) {
      write_sas(dat, fl, platform = platform)
      raw_file <- readBin(fl, "raw", file.size(fl))
      for (tag in tags[[platform]]) {
        value <- as.raw(c(0, 0, 0, 0, 0, tag, 0xff, 0xff))
        found <- vapply(seq_len(length(raw_file) - 7L), function(i) identical(raw_file[i:(i + 7L)], value), NA)
        expect_true(any(found))
      }

      got <- read_sas(fl, convert = TRUE, missing_type = TRUE)
      expect_equal(got$x, c(1, NA, Inf, -Inf, NA, NA))
      expect_equal(attr(got, "missing")$x, c(NA, 0L, NA, NA, 1L, 27L))
    }
  }

  # numbers of 3 bytes keep the kind as well, .I and .M are 9 and 13
  short <- read_sas(tmp)
  short$x <- dat$x
  attr(short, "colwidth") <- 3L
  fil <- tempfile(fileext = ".sas7bdat")
  on.exit(unlink(fil), add = TRUE)
  write_sas(short, fil)
  got <- read_sas(fil, missing_type = TRUE)
  expect_equal(attr(got, "missing")$x, c(NA, 0L, 9L, 13L, 1L, 27L))
})

test_that("data sets of Windows are written", {
  dir <- tempfile()
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))

  n <- 5000
  dat <- data.frame(c = sprintf("%020d", seq_len(n)), i = seq_len(n) + 0.5, x = c(NA, Inf, -Inf, rep(1, n - 3)))
  labels <- c("a string", "a number", "missing values")

  # 4 byte integers, 64 bit Windows aligns the header to 8 bytes
  bytes <- list(windows = c(0x22, 0x33, 0x33, 0x32), windows32 = c(0x22, 0x32, 0x22, 0x32))
  for (platform in names(bytes)) {
    for (compress in 0:2) {
      tmp <- file.path(dir, paste0(platform, compress, ".sas7bdat"))
      write_sas(dat, tmp, platform = platform, compress = compress, varlabels = labels)
      expect_equal(as.integer(readBin(tmp, "raw", 40)[c(33, 36, 37, 40)]), bytes[[platform]])
      got <- read_sas(tmp, convert = TRUE)
      expect_true(attr(got, "bit32"))
      expect_equal(attr(got, "compression"), c("", "SASYZCRL", "SASYZCR2")[compress + 1])
      expect_equal(attr(got, "labels"), labels)
      expect_equal(got, dat, ignore_attr = TRUE)
      expect_equal(read_sas(tmp, select_rows = n), dat[n, ], ignore_attr = TRUE)
    }
  }

  # a 32 bit source is written for 64 bit Windows, unless bit32 is set
  got <- read_sas(file.path(dir, "windows320.sas7bdat"))
  write_sas(got, tmp, platform = "windows")
  expect_equal(as.integer(readBin(tmp, "raw", 40)[c(33, 36, 37, 40)]), bytes$windows)
  expect_error(write_sas(dat, tmp, platform = "windows", bit32 = TRUE), "windows32")
  write_sas(dat, tmp, platform = "windows", indexes = list("i"))
  expect_equal(sas_index(tmp)$variables, "i")
})

test_that("big endian files are written", {
  dir <- tempfile()
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))

  n <- 5000
  dat <- data.frame(c = sprintf("%020d", seq_len(n)), i = seq_len(n) + 0.5, x = c(NA, Inf, -Inf, rep(pi, n - 3)))
  labels <- c("a string", "a number", "missing values")

  for (bit32 in c(FALSE, TRUE)) {
    # data sets, uncompressed and compressed, and sequential files
    files <- file.path(dir, paste0("big", bit32, c("0.sas7bdat", "1.sas7bdat", "2.sas7bdat", ".sas7sdat")))
    for (i in seq_along(files)) {
      compress <- if (i < 4) i - 1 else 0
      write_sas(dat, files[i], bit32 = bit32, compress = compress, endian = "big", varlabels = labels,
                dataset_label = "big endian")
      # byte 37 is 0 for big endian files
      expect_equal(as.integer(readBin(files[i], "raw", 38)[38]), 0L)
      got <- read_sas(files[i], convert = TRUE)
      expect_equal(attr(got, "endian"), "big")
      expect_equal(attr(got, "bit32"), bit32)
      expect_equal(attr(got, "labels"), labels)
      expect_equal(attr(got, "dataset_label"), "big endian")
      expect_equal(got, dat, ignore_attr = TRUE)
      expect_equal(read_sas(files[i], select_rows = n), dat[n, ], ignore_attr = TRUE)
      # the number of rows in the row size subheader has 8 bytes, also in 32 bit files
      if (i < 4) {
        raw_file <- readBin(files[i], "raw", file.size(files[i]))
        at <- grepRaw(as.raw(rep(0xf7, 4)), raw_file, fixed = TRUE) + if (bit32) 448 else 776
        expect_equal(readBin(raw_file[at + 0:7], "integer", n = 2, endian = "big"), c(0L, n))
      }
      # the observation index: 1 as an integer of 4 or 8 bytes before the page type
      if (compress > 0) {
        head <- as.raw(c(rep(0, if (bit32) 3 else 7), 1, 0x90, 0))
        expect_length(grepRaw(head, readBin(files[i], "raw", file.size(files[i])), fixed = TRUE), 1L)
      }
    }
  }

  # names, labels and formats on several pages
  tmp <- file.path(dir, "wide.sas7bdat")
  suppressWarnings(write_sas(seq_wide, tmp, endian = "big"))
  got <- read_sas(tmp)
  expect_equal(got, seq_wide, ignore_attr = TRUE)
  expect_identical(attr(got, "labels"), attr(seq_wide, "labels"))

  # numbers of 3 and 4 bytes keep their most significant bytes, data of a big endian
  # file is written big endian again
  sh <- data.frame(s3 = c(1, 2, -3, NA), s4 = c(100, 65536, -5, 0.5))
  write_sas(sh, tmp)
  short <- read_sas(tmp)
  attr(short, "colwidth") <- c(3L, 4L)
  write_sas(short, tmp, endian = "big")
  got <- read_sas(tmp)
  expect_equal(got, sh, ignore_attr = TRUE)
  expect_equal(attr(got, "colwidth"), c(3L, 4L))
  write_sas(got, tmp)
  expect_equal(attr(read_sas(tmp), "endian"), "big")
  write_sas(got, tmp, endian = "little")
  expect_equal(attr(read_sas(tmp), "endian"), "little")

  # the tags of missing values are those of Linux, the bytes are reversed
  a <- readBin(as.raw(c(0, 0, 0, 0, 0, 0xfd, 0xff, 0xff)), "double", endian = "little")
  write_sas(data.frame(x = c(NA, Inf, -Inf, a)), tmp, endian = "big")
  raw_file <- readBin(tmp, "raw", file.size(tmp))
  for (tag in c(0xfe, 0xf5, 0xf1, 0xfd)) {
    value <- as.raw(c(0xff, 0xff, tag, 0, 0, 0, 0, 0))
    found <- vapply(seq_len(length(raw_file) - 7L), function(i) identical(raw_file[i:(i + 7L)], value), NA)
    expect_true(any(found))
  }
  got <- read_sas(tmp, convert = TRUE, missing_type = TRUE)
  expect_equal(got$x, c(NA, Inf, -Inf, NA))
  expect_equal(attr(got, "missing")$x, c(0L, NA, NA, 1L))

  # the column list hashes the names as words in the byte order of the file, the
  # entries are those of a file written by SAS on a big endian platform
  write_sas(data.frame(Name = "a", Sex = "b", Age = 1, Height = 2, Weight = 3), tmp, endian = "big")
  raw_file <- readBin(tmp, "raw", file.size(tmp))
  at <- grepRaw(as.raw(c(rep(0xff, 7), 0xfe)), raw_file, fixed = TRUE)
  entries <- readBin(raw_file[at + 38:51], "integer", n = 7, size = 2, endian = "big")
  expect_equal(entries, c(3L, 5L, 0L, 0L, 1L, 4L, 2L))
  expect_true(attr(read_sas(tmp), "name_hash"))

  # the passwords are the bytes of little endian files, also in big endian ones
  for (bit32 in c(FALSE, TRUE)) {
    unlink(tmp)
    write_sas(data.frame(x = 1:3), tmp, bit32 = bit32, endian = "big", password = c(read = "A", alter = "ABCDEFGH"))
    head <- readBin(tmp, "raw", 312)
    at <- if (bit32) 292 else 296
    stored <- vapply(1:3, function(i) paste(xor(head[at + 4 * i + 1:4], head[at + 1:4]), collapse = ""), "")
    expect_equal(stored, c("b20b28af", "4c4e6f65", "2335b2c3"))
    expect_message(read_sas(tmp, password = "abd"), "wrong password")
    expect_no_message(read_sas(tmp, password = "a"))
    expect_error(write_sas(data.frame(x = 1:3), tmp, endian = "big", password = "b"), "another password")
  }

  expect_error(write_sas(dat, tmp, endian = "big", platform = "windows"), "little endian")
  expect_error(write_sas(dat, tmp, endian = "big", indexes = list("i")), "little endian")
})

test_that("sequential files of 32 bit SAS and of Windows are written", {
  dir <- tempfile()
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))

  wide <- seq_wide
  n <- 20000
  big <- data.frame(c = sprintf("%020d", seq_len(n)), i = seq_len(n) + 0.5)

  # 4 byte words; 64 bit Windows aligns to 8 bytes, the 32 bit platforms to 4
  layouts <- list(
    linux32 = list(platform = "linux", bit32 = TRUE, bytes = c(0x22, 0x32, 0x22, 0x31)),
    windows = list(platform = "windows", bit32 = FALSE, bytes = c(0x22, 0x33, 0x33, 0x32)),
    windows32 = list(platform = "windows32", bit32 = FALSE, bytes = c(0x22, 0x32, 0x22, 0x32))
  )
  for (layout in names(layouts)) {
    x <- layouts[[layout]]

    # names, labels and long format names in several heaps
    tmp <- file.path(dir, paste0(layout, ".sas7sdat"))
    expect_warning(write_sas(wide, tmp, platform = x$platform, bit32 = x$bit32), "LONGFORMATNAME")
    expect_equal(as.integer(readBin(tmp, "raw", 40)[c(33, 36, 37, 40)]), x$bytes)
    got <- read_sas(tmp)
    expect_true(attr(got, "bit32"))
    expect_equal(got, wide, ignore_attr = TRUE)
    for (a in c("labels", "formats", "informats"))
      expect_identical(attr(got, a), attr(wide, a))

    # length words never span two blocks
    tmp <- file.path(dir, paste0(layout, "_big.sas7sdat"))
    write_sas(big, tmp, platform = x$platform, bit32 = x$bit32, dataset_label = "several blocks")
    got <- read_sas(tmp)
    expect_equal(got, big, ignore_attr = TRUE)
    expect_equal(attr(got, "dataset_label"), "several blocks")
    expect_equal(read_sas(tmp, select_rows = n), big[n, ], ignore_attr = TRUE)
  }
})

test_that("variable records and index declarations of sequential files are laid out as SAS does", {
  dir <- tempfile()
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))

  # the lengths of long format and informat names and the name flag are words in the
  # byte order of the file
  dat <- data.frame(x = 1:2, a_long_variable_name = 3:4)
  tmp <- file.path(dir, "words.sas7bdat")
  expect_warning(write_sas(dat, tmp, formats = c(x = "LONGFORMATX.")), "LONGFORMATX")
  dat <- read_sas(tmp)
  attr(dat, "informats")[1] <- "LONGINFORMATX."
  tmp <- file.path(dir, "words.sas7sdat")
  expect_warning(write_sas(dat, tmp, endian = "big"), "LONGFORMATX")
  raw_file <- readBin(tmp, "raw", file.size(tmp))
  at <- grepRaw("NAME", raw_file, fixed = TRUE, all = TRUE)
  expect_length(at, 2L)
  expect_equal(readBin(raw_file[at[1] + 8:15], "integer", n = 2, endian = "big"), c(0L, 11L))
  expect_equal(readBin(raw_file[at[1] + 16:23], "integer", n = 2, endian = "big"), c(0L, 13L))
  expect_equal(readBin(raw_file[at[1] + 40:47], "integer", n = 2, endian = "big"), c(0L, 448L))
  expect_equal(readBin(raw_file[at[2] + 40:47], "integer", n = 2, endian = "big"), c(0L, 384L))
  got <- read_sas(tmp)
  expect_equal(got, dat, ignore_attr = TRUE)
  expect_equal(attr(got, "formats")[1], "LONGFORMATX.")
  expect_equal(attr(got, "informats")[1], "LONGINFORMATX.")
  for (a in c("formats", "informats"))
    expect_identical(attr(got, a), attr(dat, a))

  # a declaration holds the length of its name and is padded to a multiple of 4 bytes
  dat <- data.frame(x = 1:3, y = c("a", "b", "c"), z = 4:6)
  indexes <- list("x", xy = c("x", "y"), xyz = c("x", "y", "z"))
  names(indexes)[1] <- ""
  attr(indexes, "unique") <- attr(indexes, "nomiss") <- logical(3)
  tmp <- file.path(dir, "declarations.sas7sdat")
  write_sas(dat, tmp, indexes = indexes)
  raw_file <- readBin(tmp, "raw", file.size(tmp))
  at <- grepRaw("#IDX    ", raw_file, fixed = TRUE, all = TRUE)
  expect_length(at, 3L)
  sizes <- vapply(at, function(i) readBin(raw_file[i - 8:1], "integer", n = 2)[1], 1L)
  name_lengths <- vapply(at, function(i) readBin(raw_file[i + 42:43], "integer", size = 2), 1L)
  columns <- vapply(at, function(i) readBin(raw_file[i + 46:47], "integer", size = 2), 1L)
  expect_equal(sizes[order(columns)], c(52L, 52L, 56L))
  expect_equal(name_lengths[order(columns)], 1:3)
  # the member header holds their number and the length of the longest one
  member <- 131072
  expect_equal(readBin(raw_file[member + 72 + 1:8], "integer", n = 2), c(3L, 0L))
  expect_equal(readBin(raw_file[member + 80 + 1:8], "integer", n = 2), c(56L, 0L))
  expect_identical(attr(read_sas(tmp), "indexes"), indexes)
})

test_that("compressed sequential files are read and written", {
  dir <- tempfile()
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))

  # rows which shrink, a row which does not and is stored as it is, over several blocks
  n <- 9000
  dat <- data.frame(
    s = rep(c(strrep("a", 40), "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMN", "ab"), n / 3),
    x = rep(c(1, pi, 2), n / 3)
  )
  plain <- file.path(dir, "plain.sas7sdat")
  write_sas(dat, plain)
  member <- 131072
  names <- c("CHAR", "BINARY")

  for (compress in 1:2) {
    tmp <- file.path(dir, paste0("compress", compress, ".sas7sdat"))
    write_sas(dat, tmp, compress = compress)
    expect_lt(file.size(tmp), file.size(plain))
    raw_file <- readBin(tmp, "raw", file.size(tmp))
    # the name of the compression is in the member header, every row follows its
    # stored length
    expect_equal(rawToChar(raw_file[member + 24 + 1:8]), formatC(names[compress], width = -8))
    rows_at <- grepRaw(as.raw(c(0xfe, rep(0xff, 7))), raw_file, fixed = TRUE) + 8
    first <- readBin(raw_file[rows_at + 0:7], "integer", n = 2)[1]
    expect_lt(first, 48L)
    expect_equal(readBin(raw_file[rows_at + 8 + first + 0:7], "integer", n = 2)[1], 48L)

    got <- read_sas(tmp)
    expect_equal(got, dat, ignore_attr = TRUE)
    expect_equal(attr(got, "compression"), names[compress])
    expect_equal(read_sas(tmp, select_rows = c(2, n)), dat[c(2, n), ], ignore_attr = TRUE)
    expect_equal(nrow(read_sas(tmp, where = list(x = pi))), n / 3)

    # the compression is carried over to a data set and back
    fil <- file.path(dir, paste0("compress", compress, ".sas7bdat"))
    write_sas(got, fil)
    back <- read_sas(fil)
    expect_equal(back, dat, ignore_attr = TRUE)
    expect_equal(attr(back, "compression"), c("SASYZCRL", "SASYZCR2")[compress])
    write_sas(back, tmp)
    expect_equal(attr(read_sas(tmp), "compression"), names[compress])

    # other layouts
    write_sas(dat, tmp, compress = compress, endian = "big")
    expect_equal(read_sas(tmp), got, ignore_attr = TRUE)
    write_sas(dat, tmp, compress = compress, bit32 = TRUE)
    expect_equal(read_sas(tmp), got, ignore_attr = TRUE)
    write_sas(dat, tmp, compress = compress, platform = "windows")
    expect_equal(read_sas(tmp), got, ignore_attr = TRUE)
  }

  # SAS also stores YES for run length encoding
  tmp <- file.path(dir, "compress1.sas7sdat")
  write_sas(dat, tmp, compress = 1)
  raw_file <- readBin(tmp, "raw", file.size(tmp))
  raw_file[member + 24 + 1:8] <- charToRaw("YES     ")
  writeBin(raw_file, tmp)
  got <- read_sas(tmp)
  expect_equal(got, dat, ignore_attr = TRUE)
  expect_equal(attr(got, "compression"), "YES")

  # a stored row is never longer than the row
  rows_at <- grepRaw(as.raw(c(0xfe, rep(0xff, 7))), raw_file, fixed = TRUE) + 8
  damaged <- raw_file
  damaged[rows_at + 0:7] <- as.raw(c(49, rep(0, 7)))
  writeBin(damaged, tmp)
  expect_error(read_sas(tmp), "invalid row in the sequential file")

  raw_file[member + 24 + 1:8] <- charToRaw("OTHER   ")
  writeBin(raw_file, tmp)
  expect_error(read_sas(tmp), "unknown compression 'OTHER' of the sequential file")
})

test_that("sequential catalogs are read and written", {
  cat <- list(LONGFORMATNAME = data.frame(start = 0:1, label = c("zero", "one")),
              "$CHR" = data.frame(start = c("a", "b"), label = c("first", "second")))

  tmp <- tempfile(fileext = ".sas7scat")
  on.exit(unlink(tmp))
  write_cat(cat, tmp)
  got <- read_cat(tmp)
  expect_equal(got$LONGFORMATNAME$label, c("zero", "one"))
  expect_equal(got[["$CHR"]]$label, c("first", "second"))
  expect_error(write_cat(cat, tmp, platform = "windows"), "only written for linux")

  # a catalog of SAS, not part of the package
  fl <- test_path("..", "fixtures", "formats.sas7scat")
  skip_if_not(file.exists(fl), "the files written by SAS are not available")
  cat <- read_cat(fl)
  expect_equal(cat$LONGFORMATNAME$label, c("zero", "one"))
  expect_equal(attr(cat, "informats")$LONGINFORMATNAME$start, c("a", "b"))
  write_cat(cat, tmp)
  got <- read_cat(tmp)
  expect_equal(got$LONGFORMATNAME, cat$LONGFORMATNAME)
})

test_that("notsorted formats keep their order", {
  fmt <- data.frame(start = c(3, 1), label = c("c", "a"))
  attr(fmt, "notsorted") <- TRUE
  for (ext in c(".sas7bcat", ".sas7scat")) {
    tmp <- tempfile(fileext = ext)
    write_cat(list(ns = fmt, plain = fmt[, 1:2]), tmp)
    got <- read_cat(tmp)
    unlink(tmp)
    expect_equal(got$NS$start, c(3, 1))
    expect_true(attr(got$NS, "notsorted"))
    expect_null(attr(got$NS, "multilabel"))
    expect_equal(got$PLAIN$start, c(1, 3))
    expect_null(attr(got$PLAIN, "notsorted"))
  }
})

test_that("files are converted between sas7bdat and sas7sdat", {
  dir <- tempfile()
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  keep <- c("formats", "informats", "labels", "colwidth", "vartyps", "dataset_label", "encoding")

  # a compressed source
  fil <- file.path(dir, "compressed.sas7bdat")
  write_sas(data.frame(s = strrep(c("a", "b"), 50), x = 1:2), fil, compress = 1)
  dat <- read_sas(fil)
  expect_equal(attr(dat, "compression"), "SASYZCRL")
  tmp <- file.path(dir, "compressed.sas7sdat")
  write_sas(dat, tmp)
  got <- read_sas(tmp)
  expect_equal(got, dat, ignore_attr = TRUE)
  expect_identical(attributes(got)[keep], attributes(dat)[keep])
  expect_true(attr(got, "sequential"))

  # short numbers are kept
  sh <- data.frame(s3 = c(1, 2, -3, NA), s4 = c(100, 65536, -5, 0.5), s8 = c(pi, 1, 2, 3))
  tmp <- file.path(dir, "short.sas7bdat")
  write_sas(sh, tmp)
  short <- read_sas(tmp)
  attr(short, "colwidth") <- c(3L, 4L, 8L)
  tmp <- file.path(dir, "short.sas7sdat")
  write_sas(short, tmp)
  got <- read_sas(tmp)
  expect_equal(got, sh, ignore_attr = TRUE)
  expect_equal(attr(got, "colwidth"), c(3L, 4L, 8L))

  # the blocks of sequential files do not become pages of a data set. A sequential file
  # with the declaration of an index, which is written for a data set
  car <- data.frame(name = rownames(mtcars), mtcars)
  tmp <- file.path(dir, "idx.sas7sdat")
  write_sas(car, tmp, indexes = list("cyl"))
  dat <- read_sas(tmp)
  indexes <- list("cyl")
  names(indexes) <- ""
  attr(indexes, "unique") <- attr(indexes, "nomiss") <- logical(1)
  expect_identical(attr(dat, "indexes"), indexes)
  expect_equal(read_sas(tmp, where = list(cyl = 4, am = 1))$name, car$name[car$cyl == 4 & car$am == 1])
  attr(dat, "headersize") <- 512L
  attr(dat, "pagesize") <- 512L
  tmp <- file.path(dir, "idx.sas7bdat")
  write_sas(dat, tmp)
  got <- read_sas(tmp)
  expect_equal(got, dat, ignore_attr = TRUE)
  expect_false(attr(got, "sequential"))
  expect_true(file.exists(file.path(dir, "idx.sas7bndx")))
})

test_that("arguments are checked", {

  fl <- system.file("extdata", "cars.sas7bdat", package = "readsas")
  tmp <- tempfile(fileext = ".sas7bdat")

  expect_error(read.sas(c(fl, fl)), "file must be a single string")
  expect_error(read.sas(NA_character_), "file must be a single string")
  expect_error(read.cat(NA_character_), "file must be a single string")
  expect_error(sas_index(c(fl, fl)), "file must be a single string")
  expect_error(sas_index_rows(NA_character_, list(a = 1)), "file must be a single string")

  expect_error(write.sas(mtcars, c(tmp, tmp)), "filepath must be a single string")
  expect_error(write.sas(mtcars, tmp, compress = c(0, 1)), "compress must be")
  expect_error(write.sas(mtcars, tmp, catalog = NA), "catalog must be TRUE or FALSE")
  expect_error(write.sas(mtcars, tmp, overwrite = "yes"), "overwrite must be TRUE or FALSE")
  expect_error(write.sas(mtcars, tmp, size = "a"), "size must be")
  expect_error(write.sas(mtcars, tmp, size = 1e12), "size must be")
  expect_error(write.sas(mtcars, tmp, dataset_name = c("a", "b")), "dataset_name must be")
  expect_error(write.sas(mtcars, tmp, dataset_label = NA), "dataset_label must be")
  expect_false(file.exists(tmp))

  x <- data.frame(start = 1, label = "x")
  attr(x, "fuzz") <- "a"
  expect_error(write.cat(list(a = x), tempfile(fileext = ".sas7bcat")), "fuzz must be")
  expect_error(write.cat(list(), c(tmp, tmp)), "filepath must be a single string")
})

test_that("informats are written", {

  fl <- tempfile(fileext = ".sas7bdat")
  d <- data.frame(a = 1, s = "x", d = as.Date("2024-01-02"))

  write.sas(d, fl, informats = c(a = "comma10.2", s = "$char20."))
  got <- read.sas(fl)
  expect_identical(attr(got, "informats"), c("COMMA10.2", "$CHAR20.", ""))

  # the informats of the file are kept, unless replaced or removed
  write.sas(got, fl, informats = c(d = "date9.", s = ""))
  expect_identical(attr(read.sas(fl), "informats"), c("COMMA10.2", "", "DATE9."))

  write.sas(d, fl, informats = c(a = "a_long_informat_name_of_32_bytes."), sequential = TRUE)
  expect_identical(attr(read.sas(fl), "informats"), c("A_LONG_INFORMAT_NAME_OF_32_BYTES.", "", ""))

  expect_error(write.sas(d, fl, informats = c(a = "$char8.")), "need an informat starting with")
  expect_error(write.sas(d, fl, informats = c(s = "char8.")), "need an informat starting with")
  expect_error(write.sas(d, fl, informats = c(b = "8.")), "unknown columns: b")
  expect_error(write.sas(d, fl, informats = c(a = "8")), "invalid informat")
  expect_error(write.sas(d, fl, informats = "8."), "named character vector")
})

test_that("a column list that does not fit one subheader continues in further ones", {

  fl <- tempfile(fileext = ".sas7bdat")
  dat <- as.data.frame(matrix("a", 1, 600))

  # 787 slots of 2 bytes on pages of 1024 bytes
  write_sas(dat, fl, size = c(1024, 1024))
  got <- read_sas(fl)
  expect_equal(got, dat, ignore_attr = TRUE)
  expect_true(attr(got, "name_hash"))

  # more slots than the subheaders hold: the first one has 600 columns at 2 il + 8 and
  # the slots at 2 il + 10
  raw <- readBin(fl, "raw", file.size(fl))
  at <- grepRaw(as.raw(c(0xfe, rep(0xff, 7))), raw, fixed = TRUE, all = TRUE)
  at <- at[vapply(at, function(a) identical(raw[a + 24:25], as.raw(c(0x58, 0x02))), NA)]
  raw[at + 26:27] <- as.raw(c(0xff, 0x03))
  writeBin(raw, fl)
  expect_warning(got <- read_sas(fl), "has 787 entries for 1023 slots", fixed = TRUE)
  expect_true(is.na(attr(got, "name_hash")))

  write_sas(dat, fl, bit32 = TRUE, size = c(1024, 1024))
  got <- read_sas(fl)
  expect_true(attr(got, "name_hash"))

  # big endian files leave it out
  write_sas(dat, fl, endian = "big", size = c(1024, 1024))
  got <- read_sas(fl)
  expect_equal(got, dat, ignore_attr = TRUE)
  expect_true(is.na(attr(got, "name_hash")))

  unlink(fl)
})

test_that("a column list can have more than 32767 slots", {

  fl <- tempfile(fileext = ".sas7bdat")
  dat <- as.data.frame(setNames(rep(list(1), 26000), paste0("v", seq_len(26000))))

  write_sas(dat, fl)
  expect_true(attr(read_sas(fl), "name_hash"))

  unlink(fl)
})

test_that("the sort order is written", {

  fl <- tempfile(fileext = ".sas7bdat")
  dat <- data.frame(g = c("", "a", "a", "b"), v = c(3, 2, NA, 1), w = 4:1)

  write_sas(dat, fl, sortedby = list(by = c("g", "v"), descending = c(FALSE, TRUE)))
  got <- attr(read_sas(fl), "sortedby")
  expect_identical(got$by, c("g", "v"))
  expect_identical(got$descending, c(FALSE, TRUE))
  # asserted, as with SORTEDBY=
  expect_false(got$validated)

  # missing numbers are the lowest values
  write_sas(dat[c(3, 4, 2, 1), ], fl, sortedby = "v")
  expect_identical(attr(read_sas(fl), "sortedby")$by, "v")

  for (platform in c("windows", "windows32")) {
    write_sas(dat, fl, sortedby = c("g"), platform = platform, compress = 1)
    expect_identical(attr(read_sas(fl), "sortedby")$by, "g")
  }

  # the order of a read file is written again, as long as the rows are in it
  x <- read_sas(fl)
  write_sas(x, fl)
  expect_identical(attr(read_sas(fl), "sortedby")$by, "g")
  y <- x[4:1, ]
  attr(y, "sortedby") <- attr(x, "sortedby")
  expect_warning(write_sas(y, fl), "not in the order")
  expect_null(attr(read_sas(fl), "sortedby"))

  expect_error(write_sas(dat, fl, sortedby = "w"), "not in the order of sortedby: w")
  expect_error(write_sas(dat, fl, sortedby = "zz"), "unknown columns: zz")
  expect_error(write_sas(dat, fl, sortedby = list(by = "g", descending = NA)), "sortedby must be")
  expect_error(write_sas(data.frame(v = c(1, Inf)), fl, sortedby = "v"), "cannot be checked for v")
  expect_error(write_sas(data.frame(s = c("a", "a\t")), fl, sortedby = "s"), "cannot be checked for s")

  write_sas(dat, fl, sortedby = list(by = c("g", "v"), descending = c(FALSE, TRUE)), endian = "big")
  got <- attr(read_sas(fl), "sortedby")
  expect_identical(got$by, c("g", "v"))
  expect_identical(got$descending, c(FALSE, TRUE))

  # the collating sequence of a sort, e.g. EBCDIC, is read from the first text block
  write_sas(dat, fl, sortedby = "g")
  expect_identical(attr(read_sas(fl), "sortedby")$sortseq, "")
  raw <- readBin(fl, "raw", file.size(fl))
  at <- grepRaw(paste0(strrep(" ", 16), "DATASTEP"), raw, fixed = TRUE)
  raw[at + 0:5] <- charToRaw("EBCDIC")
  writeBin(raw, fl)
  expect_identical(attr(read_sas(fl), "sortedby")$sortseq, "EBCDIC")

  # sequential files of 8 and 4 byte words, little and big endian
  tmp <- tempfile(fileext = ".sas7sdat")
  for (opt in list(list("linux", "little"), list("windows32", "little"), list("linux", "big"))) {
    write_sas(dat, tmp, sortedby = list(by = c("g", "v"), descending = c(FALSE, TRUE)),
              platform = opt[[1]], endian = opt[[2]])
    got <- attr(read_sas(tmp), "sortedby")
    expect_identical(got$by, c("g", "v"))
    expect_identical(got$descending, c(FALSE, TRUE))
    expect_false(got$validated)
  }

  # flags 2 of a sort by SAS at 90 of the member header
  write_sas(dat, tmp, sortedby = "g")
  raw <- readBin(tmp, "raw", file.size(tmp))
  at <- grepRaw("XOEA", raw, fixed = TRUE) - 8
  raw[at + 90] <- as.raw(2)
  writeBin(raw, tmp)
  expect_true(attr(read_sas(tmp), "sortedby")$validated)

  unlink(c(fl, tmp))
})

test_that("declarations of sequential files hold unique and nomiss indexes", {
  dir <- tempfile()
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  tmp <- file.path(dir, "properties.sas7sdat")
  d <- data.frame(id = 1:3, g = c("a", "b", "c"), x = c(1, 2, 3))
  indexes <- list("id", gx = c("g", "x"), "x")
  names(indexes)[c(1, 3)] <- ""
  attr(indexes, "unique") <- c(TRUE, TRUE, FALSE)
  attr(indexes, "nomiss") <- c(FALSE, TRUE, TRUE)

  write_sas(d, tmp, indexes = indexes)
  raw_file <- readBin(tmp, "raw", file.size(tmp))
  at <- grepRaw("#IDX    ", raw_file, fixed = TRUE, all = TRUE)
  expect_equal(vapply(at, function(i) readBin(raw_file[i + 44:45], "integer", size = 2), 1L), c(2L, 6L, 4L))
  res <- read_sas(tmp)
  expect_identical(attr(res, "indexes"), indexes)
  # the properties are kept when the file is written again, also without recoding
  write_sas(res, tmp)
  expect_identical(attr(read_sas(tmp), "indexes"), indexes)
  write_sas(read_sas(tmp, recode = FALSE), tmp)
  expect_identical(attr(read_sas(tmp), "indexes"), indexes)
  # indexes of columns which were removed are dropped together with their properties
  res$id <- NULL
  write_sas(res, tmp)
  expect_identical(attr(read_sas(tmp), "indexes"),
                   structure(indexes[2:3], unique = c(TRUE, FALSE), nomiss = c(TRUE, TRUE)))

  raw_file[at[1] + 44] <- as.raw(10)
  writeBin(raw_file, tmp)
  expect_warning(read_sas(tmp), "unknown flags 10 of an index declaration")
  attr(indexes, "unique") <- TRUE
  expect_error(write_sas(d, tmp, indexes = indexes), "unique and nomiss")
})

test_that("unique and nomiss are read from the index declarations of data sets", {
  dir <- tempfile()
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  tmp <- file.path(dir, "declared.sas7bdat")
  write_sas(data.frame(id = 1:3), tmp, indexes = list("id"))
  raw_file <- readBin(tmp, "raw", file.size(tmp))
  # a declaration: signature, number, name (6 bytes, zeros), flags
  declaration <- c(as.raw(c(0xfa, rep(0xff, 7), 1)), raw(13), as.raw(c(0x10, 0)))
  at <- grepRaw(declaration, raw_file, fixed = TRUE)
  expect_length(at, 1L)
  properties <- function(flags) {
    raw_file[at + 22:23] <- as.raw(flags)
    writeBin(raw_file, tmp)
    indexes <- attr(read_sas(tmp), "indexes")
    c(attr(indexes, "unique"), attr(indexes, "nomiss"))
  }
  expect_identical(properties(c(0x10, 0)), c(FALSE, FALSE))
  expect_identical(properties(c(0x12, 0)), c(TRUE, FALSE))
  expect_identical(properties(c(0x14, 0)), c(FALSE, TRUE))
  expect_identical(properties(c(0x02, 0x40)), c(TRUE, FALSE))
  expect_warning(properties(c(0x30, 0)), "unknown flags 48 of an index declaration")
})
