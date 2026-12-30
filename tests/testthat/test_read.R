
# files written by SAS that are not part of the package, the tests using them are skipped
# if they are missing
fixtures <- test_path("..", "fixtures")

### basic read
fl <- system.file("extdata", "cars.sas7bdat", package = "readsas")

ds <- read.sas(fl)

test_that("read sas", {
  expect_equal(cars, ds, ignore_attr = TRUE)
})


test_that("read file with deleted rows", {
  skip_if_not(dir.exists(fixtures), "the files written by SAS are not available")

  # read full file
  fl <- file.path(fixtures, "test.sas7bdat")
  exp <- data.frame(x = 1:3)
  got <- read.sas(fl)
  expect_equal(exp, got, ignore_attr = TRUE)

  # read file with deleted: delete x = 2
  fl <- file.path(fixtures, "test2.sas7bdat")
  exp <- data.frame(x = 1:3)[c(1, 3), , drop = FALSE]
  got <- read.sas(fl)
  expect_equal(exp, got, ignore_attr = TRUE)

  # read file with deleted: delete x > 1
  fl <- file.path(fixtures, "test3.sas7bdat")
  exp <- data.frame(x = 1:3)[c(1), , drop = FALSE]
  got <- read.sas(fl)
  expect_equal(exp, got, ignore_attr = TRUE)

  # read file with deleted: delete x = 1
  fl <- file.path(fixtures, "test4.sas7bdat")
  exp <- data.frame(x = 1:3)[-c(1), , drop = FALSE]
  got <- read.sas(fl)
  expect_equal(exp, got, ignore_attr = TRUE)

  # read file with deleted: delete x < 3
  fl <- file.path(fixtures, "test5.sas7bdat")
  exp <- data.frame(x = 1:3)[-c(1, 2), , drop = FALSE]
  got <- read.sas(fl)
  expect_equal(exp, got, ignore_attr = TRUE)

  # skip row
  fl <- file.path(fixtures, "test2.sas7bdat")
  exp <- data.frame(x = 1:3)[c(1), , drop = FALSE]
  got <- read.sas(fl, select.rows = c(1, 2))
  expect_equal(exp, got, ignore_attr = TRUE)

})


### select rows
fl <- system.file("extdata", "mtcars.sas7bdat", package = "readsas")

dd <- read.sas(fl, select.rows = c(2:5), rownames = TRUE)

test_that("select.rows", {
  expect_equal(dd, mtcars[2:5,], ignore_attr = TRUE)
})


### select cols
fl <- system.file("extdata", "mtcars.sas7bdat", package = "readsas")

dd <- read.sas(fl, select.cols = c("VAR1", "mpg", "hp"), rownames = TRUE)

test_that("select.rows", {
  expect_equal(dd, mtcars[,c("mpg", "hp")], ignore_attr = TRUE)
})


### select cols & rows - read rows 2 to 5
fl <- system.file("extdata", "mtcars.sas7bdat", package = "readsas")

dd <- read.sas(fl, select.cols = c("VAR1", "mpg", "hp"), select.rows = c(2:5), rownames = TRUE)

test_that("select.rows", {
  expect_equal(dd, mtcars[2:5,c("mpg", "hp")], ignore_attr = TRUE)
})


### select cols & rows pt 2 - read rows 2 and 5
fl <- system.file("extdata", "mtcars.sas7bdat", package = "readsas")

dd <- read.sas(fl, select.cols = c("VAR1", "mpg", "hp"), select.rows = c(2,5), rownames = TRUE)

test_that("select.rows", {
  expect_equal(dd, mtcars[c(2,5), c("mpg", "hp")], ignore_attr = TRUE)
})


### select cols & rows pt 3 - read zero rows
fl <- system.file("extdata", "mtcars.sas7bdat", package = "readsas")

dd <- read.sas(fl, select.cols = c("VAR1", "mpg", "hp"), select.rows = c(0), rownames = TRUE)

test_that("select.rows", {
  expect_equal(dd, mtcars[NULL, c("mpg", "hp")], ignore_attr = TRUE)
})


test_that("convert time and date", {

  exp <- structure(11033, class = "Date")
  got <- convert_to_date(14686)
  expect_equal(exp, got)

  exp <- structure(1352519359, tzone = "UTC", class = c("POSIXct", "POSIXt"))
  got <- convert_to_datetime(1668138559)
  expect_equal(exp, got)

  ## corrected for SAS leap year bug in year 4000
  exp <- structure(741502, class = "Date")
  got <- convert_to_date(745154)
  expect_equal(exp, got)

  exp <- structure(64065772800, tzone = "UTC", class = c("POSIXct", "POSIXt"))
  got <- convert_to_datetime(64381305600)
  expect_equal(exp, got)

  ## 28FEB8000 and 01MAR8000
  got <- format(convert_to_date(c(2206122, 2206123)))
  expect_equal(got, c("8000-02-28", "8000-03-01"))

  got <- format(convert_to_datetime(c(2206122, 2206123) * 86400), "%Y-%m-%d")
  expect_equal(got, c("8000-02-28", "8000-03-01"))

})

test_that("compression works", {
  skip_if_not(dir.exists(fixtures), "the files written by SAS are not available")

  fl <- file.path(fixtures, "mtcars_char.sas7bdat")
  exp <- mtcars
  got <- read.sas(fl)
  expect_equal(exp, got, ignore_attr = TRUE)

  fl <- file.path(fixtures, "mtcars_bin.sas7bdat")
  got <- read.sas(fl)
  expect_equal(exp, got, ignore_attr = TRUE)

})

test_that("missing values", {
  skip_if_not(dir.exists(fixtures), "the files written by SAS are not available")

  fl <- file.path(fixtures, "missing_values.sas7bdat")
  exp <- c(Inf, -Inf)
  got <- read.sas(fl, convert = TRUE)[c(10, 14), 1]
  expect_equal(exp, got)

  got <- read.sas(fl, convert = TRUE)[c(10, 14), 2]
  expect_equal(exp, got)

  got <- read.sas(fl)
  expect_true(all(is.na(got)))

})

test_that("compression works", {
  skip_if_not(dir.exists(fixtures), "the files written by SAS are not available")
  # char
  fl <- file.path(fixtures, "compression_char.sas7bdat")
  got <- read.sas(fl)

  expect_equal(attr(got, "compression"), "SASYZCRL")
  expect_true(all(got$rle_spaces == "Text                                                   End"))
  expect_true(all(got$rle_zeros == "1234567890"))
  expect_true(all(got$rle_chars == "BBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBCCCCCCCCCCC"))

  # binary
  fl <- file.path(fixtures, "compression_short.sas7bdat")
  got <- read.sas(fl)

  expect_equal(attr(got, "compression"), "SASYZCR2")
  expect_true(all(got$short_rle == "ZZZZZZZZZZ"))
  expect_true(all(got$short_lz77 == "1234567812345678"))

  fl <- file.path(fixtures, "compression_test.sas7bdat")
  got <- read.sas(fl)

  expect_equal(attr(got, "compression"), "SASYZCR2")
  expect_true(all(got$long_rle == "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"))
  expect_true(all(got$long_lz77 == "ABCDE12345FGHIJ67890KLMNO12345PQRST67890UVWXY12345ABCDE12345FGHIJ67890KLMNO12345PQRST67890UVWXY12345ABCDE12345FGHIJ67890KLMNO12345PQRST67890UVWXY12345"))
})

test_that("several missing dates can be converted", {
  expect_equal(is.na(convert_to_date(c(NA, NA, 1))), c(TRUE, TRUE, FALSE))
  expect_equal(is.na(convert_to_datetime(c(NA, NA, 1))), c(TRUE, TRUE, FALSE))
})

test_that("files written by SAS are read", {
  skip_if_not(dir.exists(fixtures), "the files written by SAS are not available")
  num <- c(1, 2, 3, 4, 5, 6)
  num[3] <- NA

  exp <- data.frame(
    num = c(1 / 7, 2 / 7, NA, NA, Inf, -Inf),
    int = num,
    lgl = c(1, 0, NA, 0, 1, 0),
    s = c("a", "\u00e4\u00f6\u00fc", " lead", "", "x", "y"),
    f = c("u", "vv", "u", "vv", "u", "vv"),
    d = as.Date("1900-01-01") + num
  )
  secs <- as.numeric(as.POSIXct("2026-12-03 12:34:56", tz = "UTC")) + num + 0.5

  files <- c(sas_types = "", sas_types_char = "SASYZCRL", sas_types_binary = "SASYZCR2")
  for (name in names(files)) {
    fl <- file.path(fixtures, paste0(name, ".sas7bdat"))
    got <- read.sas(fl, convert = TRUE)

    expect_equal(attr(got, "compression"), files[[name]])
    expect_equal(got[names(exp)], exp, ignore_attr = TRUE)
    expect_equal(as.numeric(got$t), secs)
    expect_equal(attr(got, "formats"), c("BEST32.", "BEST32.", "", "", "", "DATE9.", "DATETIME22.3"))
  }
})

test_that("input is checked", {

  fl <- system.file("extdata", "cars.sas7bdat", package = "readsas")

  expect_error(read.sas("~/does_not_exist.sas7bdat"), "File not found")
  expect_error(read.sas(fl, select.rows = "a"), "select.rows must be of type numeric")
  expect_error(read.sas(fl, select.cols = TRUE), "select.cols must be of type character")
  expect_equal(read.sas(fl, select.cols = 2), read.sas(fl)["dist"], ignore_attr = TRUE)
  expect_error(read.sas(fl, select.cols = 1000), "out of range")
  expect_error(read.sas(fl, select.rows = -1), "select.rows must be >= 0")
  expect_warning(got <- read.sas(fl, select.rows = 49:60), "Reducing select.rows")
  expect_equal(got$speed, c(24, 25))

})

test_that("encoding byte is translated", {

  fl <- system.file("extdata", "cars.sas7bdat", package = "readsas")
  raw <- readBin(fl, "raw", file.size(fl))
  tmp <- tempfile(fileext = ".sas7bdat")

  encoding <- function(code) {
    raw[71] <- as.raw(code)
    writeBin(raw, tmp)
    attr(read.sas(tmp, recode = FALSE), "encoding")
  }

  got <- vapply(0:255, encoding, character(1))
  expect_equal(got[c(20, 62, 126, 248) + 1], c("UTF-8", "windows-1252", "windows-936", "Shift_JIS"))
  expect_gt(length(unique(got)), 60)

  # no ICU converter exists for this one
  raw[71] <- as.raw(245)
  writeBin(raw, tmp)
  expect_warning(got <- read.sas(tmp), "cannot convert from")
  expect_equal(got$speed, cars$speed)

})

test_that("broken files are rejected", {

  fl <- system.file("extdata", "cars.sas7bdat", package = "readsas")
  raw <- readBin(fl, "raw", file.size(fl))
  tmp <- tempfile(fileext = ".sas7bdat")

  writeBin(raw[seq_len(100)], tmp)
  expect_error(read.sas(tmp), "ends unexpectedly")

  expect_error(read.sas(system.file("DESCRIPTION", package = "readsas")), "not a SAS data set")

  # some writers leave the magic number 0
  writeBin(replace(raw, 13:28, as.raw(0)), tmp)
  expect_equal(read.sas(tmp), read.sas(fl), ignore_attr = TRUE)

  writeBin(raw[seq_len(length(raw) - 66000)], tmp)
  expect_error(suppressWarnings(read.sas(tmp)))

})

test_that("rows and columns of compressed files can be selected", {

  fl <- tempfile(fileext = ".sas7bdat")
  x <- data.frame(a = 1:5000, b = rep(c("", "text"), 2500), c = 5000:1, d = strrep("d", 20))

  for (compress in 0:2) {
    write.sas(x, fl, compress = compress)

    got <- read.sas(fl, select.rows = c(2, 4000), select.cols = "c")
    expect_equal(got$c, x$c[c(2, 4000)])

    got <- read.sas(fl, empty_to_na = TRUE)
    expect_equal(got$b[1:2], c(NA, "text"))
  }

})

test_that("big endian files with truncated numerics", {

  skip_if_not(dir.exists(parso), "parso is not available")

  fl <- tempfile(fileext = ".sas7bdat")
  file.copy(file.path(parso, "bugs", "54-class.sas7bdat"), fl)

  exp <- read.sas(fl)
  # the names are hashed as big endian words
  expect_true(attr(exp, "name_hash"))

  # shorten the last numeric column from 8 to 5 bytes
  raw <- readBin(fl, "raw", file.size(fl))
  widths <- attr(exp, "colwidth")
  num <- which(attr(exp, "vartyps") == 1)
  offset <- sum(widths[num[-length(num)]])
  be <- function(x) writeBin(as.integer(x), raw(), endian = "big")
  hit <- grepRaw(c(be(offset), be(8)), raw, fixed = TRUE)
  raw[hit + 4:7] <- be(5)
  writeBin(raw, fl)

  # the other columns stay where they are, their offsets are unchanged
  got <- read.sas(fl)
  expect_equal(got, exp, ignore_attr = TRUE)

})

test_that("updated and deleted rows in compressed files", {

  skip_online_checks()

  for (fl in c("0x02", "0x06", "0x09", "0x0d")) {
    url <- sprintf("https://github.com/WizardMac/ReadStat/raw/dev/resources/compression_type_%s.sas7bdat", fl)
    tmp <- tempfile(fileext = ".sas7bdat")
    download.file(url, tmp, quiet = TRUE, mode = "wb")

    # these files trigger warnings about unknown header fields
    got <- suppressWarnings(read.sas(tmp))

    # the third row was updated in the first two files and deleted in the others
    exp <- if (fl %in% c("0x02", "0x06")) 1:5 else c(1:2, 4:5)
    expect_equal(got$id, exp, ignore_attr = TRUE)
    expect_equal(got$category, paste0("CATEGORY_", exp))
  }

})

test_that("page counts beyond the file size are rejected", {

  tmp <- tempfile(fileext = ".sas7bdat")
  write.sas(mtcars, tmp)
  raw <- readBin(tmp, "raw", file.size(tmp))

  # the 64 bit page count is stored at offset 208
  raw[209:216] <- as.raw(c(0, 0, 0, 0, 0, 0, 1, 0))
  writeBin(raw, tmp)
  expect_error(read.sas(tmp), "pagecount does not match the file size")

  tmp <- tempfile(fileext = ".sas7sdat")
  write.sas(mtcars, tmp)
  writeBin(readBin(tmp, "raw", 4000), tmp)
  expect_error(read.sas(tmp), "smaller than its header")

})

test_that("selected rows of compressed files equal those of the full data", {

  fl <- tempfile(fileext = ".sas7bdat")
  set.seed(1)
  n <- 3000
  # compressible and incompressible rows
  x <- data.frame(a = seq_len(n) + 0.5, b = vapply(seq_len(n), function(i) {
    if (i %% 3) strrep("b", 100) else paste(sample(letters, 100, TRUE), collapse = "")
  }, ""))

  for (compress in 1:2) {
    write.sas(x, fl, compress = compress, size = c(4096, 4096))
    for (rows in list(1, n, c(1, 2, 3), c(5, 1500, 1501, 2999), (n - 9):n, sort(sample(n, 100)))) {
      got <- read.sas(fl, select.rows = rows)
      expect_equal(got$a, x$a[rows])
      expect_equal(got$b, x$b[rows])
    }
    expect_equal(nrow(read.sas(fl, select.rows = 0)), 0)
  }

})

test_that("runs of at signs in compressed rows are read", {

  fl <- tempfile(fileext = ".sas7bdat")
  dat <- data.frame(id = 1:3, s = c(strrep("@", 40), "ab", strrep("@", 40)), pad = "x")
  write.sas(dat, fl, compress = 1)
  expect_equal(read.sas(fl), dat, ignore_attr = TRUE)

  # the writer repeats the byte with the command 0x40, the command 0x50 repeats the at sign
  # and 0xd0 adds two more
  bytes <- readBin(fl, "raw", file.size(fl))
  run <- as.raw(c(0x40, 22, 0x40))
  patched <- 0
  for (pos in which(bytes == run[1])) {
    if (identical(bytes[pos + 0:2], run)) {
      bytes[pos + 0:2] <- as.raw(c(0x50, 21, 0xd0))
      patched <- patched + 1
    }
  }
  expect_gt(patched, 0)
  writeBin(bytes, fl)
  expect_equal(read.sas(fl), dat, ignore_attr = TRUE)

  unlink(fl)
})

test_that("rows beyond the end of the file are reported", {

  fl <- system.file("extdata", "cars.sas7bdat", package = "readsas")
  n <- nrow(read.sas(fl))

  expect_warning(got <- read.sas(fl, select.rows = (n + 5):(n + 10)), "Reducing select.rows")
  expect_identical(nrow(got), 0L)

  expect_warning(got <- read.sas(fl, select.rows = c(1, n + 5)), "Reducing select.rows")
  expect_identical(nrow(got), 1L)

  expect_no_warning(got <- read.sas(fl, select.rows = c(1, n)))
  expect_identical(nrow(got), 2L)
})

test_that("rows can be selected by value", {

  fl <- tempfile(fileext = ".sas7bdat")
  x <- data.frame(
    id = c(1, 2, NA, 4, 2, 6),
    grp = c("a", "b", "b", "", "M\u00fcller", "a"),
    day = as.Date("2020-01-01") + 0:5,
    pad = strrep("x", 100)
  )

  for (compress in 0:2) {
    write.sas(x, fl, compress = compress)
    expect_equal(read.sas(fl, where = list(id = c(2, 6)))$day, x$day[c(2, 5, 6)])
    expect_equal(read.sas(fl, where = list(id = NA))$day, x$day[3])
    expect_equal(read.sas(fl, where = list(grp = c("M\u00fcller", NA)))$day, x$day[4:5])
    expect_equal(read.sas(fl, where = data.frame(grp = c("a", "b"), id = c(6, 2)))$day, x$day[c(2, 6)])
    expect_equal(read.sas(fl, where = list(day = x$day[4]))$id, 4)
    expect_equal(nrow(read.sas(fl, where = list(id = 100))), 0)
    expect_equal(read.sas(fl, where = list(id = c(2, NA), grp = c("b", "b")))$day, x$day[2:3])
    expect_equal(read.sas(fl, where = list(grp = c("a", "b"), id = c(NA, 2), pad = rep(strrep("x", 100), 2)))$day, x$day[2])
  }

  expect_error(read.sas(fl, where = list(nope = 1)), "unknown variables")
  expect_error(read.sas(fl, where = list(id = "a")), "numeric")
  expect_error(read.sas(fl, where = list(id = 1), select.rows = 1), "either")

})

test_that("equal strings, blanks and leading nuls are read as before", {
  fil <- tempfile(fileext = ".sas7bdat")
  dat <- data.frame(a = c("xx", "xx", "", "", "yy", "xx", "\u00fc", "\u00fc"), b = c("", "q", "q ", " q", "q", "qq", "q", ""))
  write.sas(dat, fil)
  exp <- dat
  exp$b[3] <- "q"
  expect_equal(read.sas(fil), exp, ignore_attr = TRUE)
  exp[exp == ""] <- NA
  expect_equal(read.sas(fil, empty_to_na = TRUE), exp, ignore_attr = TRUE)
})

test_that("data sets and catalogs are read from a url", {

  skip_on_cran()

  base <- "https://github.com/JanMarvin/readsas/raw/main/inst/extdata/"
  tmp <- tempfile()
  ok <- tryCatch(suppressWarnings(utils::download.file(paste0(base, "cars.sas7bdat"), tmp, quiet = TRUE, mode = "wb")) == 0,
                 error = function(e) FALSE)
  skip_if(!ok, "no internet connection")

  local <- system.file("extdata", "cars.sas7bdat", package = "readsas")
  expect_identical(read.sas(paste0(base, "cars.sas7bdat")), read.sas(local))

  local <- system.file("extdata", "formats.sas7bcat", package = "readsas")
  expect_identical(read.cat(paste0(base, "formats.sas7bcat")), read.cat(local))

})

test_that("missing.type keeps the kind of missing values", {
  df <- data.frame(x = c(1, NA, 3, NA), s = letters[1:4])
  f <- tempfile(fileext = ".sas7bdat")
  on.exit(unlink(f))
  write.sas(df, f)

  raw_file <- readBin(f, "raw", file.size(f))
  na_bytes <- as.raw(c(0, 0, 0, 0, 0, 0xfe, 0xff, 0xff))
  hits <- which(vapply(seq_len(length(raw_file) - 7L),
                       function(i) identical(raw_file[i:(i + 7L)], na_bytes), NA))
  # tag byte of .A and ._
  raw_file[hits[1] + 5L] <- as.raw(0xfd)
  raw_file[hits[2] + 5L] <- as.raw(0xff)
  writeBin(raw_file, f)

  expect_null(attr(read.sas(f), "missing"))

  dat <- read.sas(f, missing.type = TRUE)
  expect_true(all(is.na(dat$x[c(2, 4)])))
  miss <- attr(dat, "missing")
  expect_equal(names(miss), c("x", "s"))
  expect_null(miss$s)
  expect_equal(sort(miss$x[!is.na(miss$x)]), c(1L, 27L))
  expect_true(all(is.na(miss$x[c(1, 3)])))

  sel <- read.sas(f, select.rows = c(2, 3), missing.type = TRUE)
  expect_equal(attr(sel, "missing")$x, miss$x[2:3])
})

test_that("where scans do not mix up neighboring combinations", {

  fl <- tempfile(fileext = ".sas7bdat")
  on.exit(unlink(fl))

  # 20000^4 is far beyond 2^53
  n <- 20000
  dat <- data.frame(a = c(n, 1), b = c(n, 1), c = c(n, 1), d = c(n - 1, 1))
  write.sas(dat, fl)
  keys <- data.frame(a = seq_len(n), b = seq_len(n), c = seq_len(n), d = seq_len(n))

  got <- read.sas(fl, where = keys)
  expect_equal(got, dat[2, ], ignore_attr = TRUE)
})

test_that("dotted names are the same functions", {
  expect_identical(read.cat, read_cat)
  expect_identical(write.sas, write_sas)
  expect_identical(write.cat, write_cat)
})

test_that("read.sas takes the older argument names", {

  fl <- system.file("extdata", "mtcars.sas7bdat", package = "readsas")
  exp <- read_sas(fl, select_rows = 2:4, select_cols = c("mpg", "hp"), missing_type = TRUE)
  got <- read.sas(fl, select.rows = 2:4, select.cols = c("mpg", "hp"), missing.type = TRUE)
  expect_identical(got, exp)
})

test_that("sequential files are read", {
  skip_if_not(dir.exists(fixtures), "the files written by SAS are not available")
  # rows of numbers and strings of any length, the declaration of a simple index on Age
  fl <- file.path(fixtures, "idx.sas7sdat")
  dat <- read_sas(fl)
  expect_equal(dim(dat), c(19L, 5L))
  expect_equal(names(dat), c("Name", "Sex", "Age", "Height", "Weight"))
  expect_equal(dat$Name[c(1, 19)], c("Alfred", "William"))
  expect_equal(dat$Weight[c(1, 19)], c(112.5, 112))
  indexes <- list("Age")
  names(indexes) <- ""
  attr(indexes, "unique") <- attr(indexes, "nomiss") <- logical(1)
  expect_identical(attr(dat, "indexes"), indexes)

  sel <- read_sas(fl, select_rows = c(1, 19), select_cols = c("Name", "Weight"))
  expect_equal(sel, dat[c(1, 19), c("Name", "Weight")], ignore_attr = TRUE)
  expect_equal(nrow(read_sas(fl, select_rows = 0)), 0)

  got <- read_sas(fl, where = list(Age = 12, Sex = "M"))
  expect_equal(got$Name, c("James", "John", "Robert"))

  # names and labels in several heaps, long format and informat names
  fl <- file.path(fixtures, "wide.sas7sdat")
  dat <- read_sas(fl)
  expect_equal(dim(dat), c(1L, 302L))
  expect_equal(names(dat)[c(1, 127, 300:302)], c("v1", "v127", "v300", "x", "j"))
  expect_equal(unlist(dat[1, c(1, 127, 300)]), c(v1 = 1, v127 = 127, v300 = 300))
  labels <- attr(dat, "labels")
  expect_equal(labels[c(15, 300, 301)], c(
    "a fairly long label for variable number 15 to fill the string heap",
    "a fairly long label for variable number 300 to fill the string heap",
    ""
  ))
  expect_equal(attr(dat, "formats")[301], "LONGFORMATNAME.")
  expect_equal(attr(dat, "informats")[301], "LONGINFORMATNAME.")
})

test_that("a row count beyond the stored rows is an error", {

  fl <- tempfile(fileext = ".sas7bdat")
  write.sas(data.frame(a = as.numeric(1:10), b = letters[1:10]), fl)
  raw <- readBin(fl, "raw", file.size(fl))

  # the row count is the sixth integer of the row size subheader on the first page
  at <- grepRaw(as.raw(c(0xf7, 0xf7, 0xf7, 0xf7)), raw, offset = 65537) + 6 * 8
  expect_identical(raw[at], as.raw(10))

  raw[at] <- as.raw(13)
  writeBin(raw, fl)
  expect_error(read.sas(fl), "fewer rows than expected")

  raw[at + 0:7] <- as.raw(c(0, 0, 0, 0, 0, 0, 1, 0))
  writeBin(raw, fl)
  expect_error(read.sas(fl), "number of rows does not match the file size")

  # the row length is the fifth integer, compressed rows would be expanded to it
  write.sas(data.frame(a = as.numeric(1:10), b = strrep("b", 30)), fl, compress = 1)
  raw <- readBin(fl, "raw", file.size(fl))
  at <- grepRaw(as.raw(c(0xf7, 0xf7, 0xf7, 0xf7)), raw, offset = 65537) + 5 * 8
  raw[at + 0:3] <- as.raw(c(0xff, 0xff, 0xff, 0xff))
  writeBin(raw, fl)
  expect_error(read.sas(fl), "row length exceeds the page size")
})

test_that("selecting variables of damaged column metadata stays within the columns", {

  fl <- tempfile(fileext = ".sas7bdat")
  write.sas(data.frame(a = 1:3, b = 4:6), fl)
  raw <- readBin(fl, "raw", file.size(fl))

  # one column less in the column size and the column name subheader, the
  # attributes of both columns remain
  at <- grepRaw(as.raw(c(0xf6, 0xf6, 0xf6, 0xf6)), raw, offset = 65537)
  raw[at + 8] <- as.raw(1)
  names_at <- grepRaw(as.raw(c(rep(0xff, 8), 24, 0)), raw, offset = 65537)
  raw[names_at + 8] <- as.raw(16)
  writeBin(raw, fl)

  expect_identical(names(read.sas(fl, select.cols = "a")), "a")
  expect_identical(read.sas(fl, select.cols = "a")$a, c(1, 2, 3))
})

test_that("variables are selected by their names in UTF-8", {

  fl <- tempfile(fileext = ".sas7bdat")
  d <- data.frame(a = 1:3, b = c("x", "y", "z"))
  names(d)[1] <- "Gr\u00f6\u00dfe"

  for (encoding in c("UTF-8", "latin1")) {
    write.sas(d, fl, encoding = encoding)
    expect_identical(names(read.sas(fl, select.cols = "Gr\u00f6\u00dfe")), "Gr\u00f6\u00dfe")
    expect_identical(read.sas(fl, where = setNames(list(2), "Gr\u00f6\u00dfe"))$b, "y")
  }

  expect_warning(got <- read.sas(fl, select.cols = c("b", "nope")), "unknown variables in select.cols: nope")
  expect_identical(names(got), "b")
})

test_that("ranges of variables can be selected", {

  fl <- tempfile(fileext = ".sas7bdat")
  d <- data.frame(a = 1:2, b = c("x", "y"), c = 3:4, d = 5:6, e = 7:8)
  write_sas(d, fl)

  cols <- function(x) names(read_sas(fl, select_cols = x))
  expect_identical(cols("b:d"), c("b", "c", "d"))
  expect_identical(cols(c("e", "a:b")), c("a", "b", "e"))
  expect_identical(cols(c("a:c", "b:d", "c")), c("a", "b", "c", "d"))
  expect_identical(cols("c:c"), "c")
  expect_identical(cols("d:b"), c("b", "c", "d"))
  expect_identical(names(read.sas(fl, select.cols = "d:e")), c("d", "e"))

  for (bad in c("a:z", "z:a", "a:", ":b", "a:b:c"))
    expect_warning(expect_identical(cols(c(bad, "e")), "e"), paste("unknown variables in select_cols:", bad))

  # a name containing a colon is not a range
  names(d)[4] <- "a:c"
  write_sas(d, fl)
  expect_identical(cols("a:c"), "a:c")
})

test_that("selected rows are returned once", {

  fl <- system.file("extdata", "cars.sas7bdat", package = "readsas")
  ds <- read.sas(fl)

  got <- read.sas(fl, select.rows = c(3, 1, 3))
  expect_equal(got, ds[c(1, 3), ], ignore_attr = TRUE)
  expect_identical(rownames(got), c("1", "3"))

  expect_error(read.sas(fl, select.rows = c(1, NA)), "must not be missing")
  expect_warning(got <- read.sas(fl, select.rows = c(1, 1e10)), "Reducing select.rows")
  expect_identical(nrow(got), 1L)
})

test_that("character variables with a date format stay strings", {

  fl <- tempfile(fileext = ".sas7bdat")
  write.sas(data.frame(s = c("a", "b")), fl, formats = c(s = "$HEX8."))
  raw <- readBin(fl, "raw", file.size(fl))
  at <- grepRaw("$HEX", raw, fixed = TRUE)
  raw[at + 0:3] <- charToRaw("DATE")
  writeBin(raw, fl)

  got <- read.sas(fl)
  expect_identical(got$s, c("a", "b"))
  expect_identical(attr(got, "formats"), "DATE8.")
})
test_that("record references of a damaged index beyond any page are not found", {

  fl <- tempfile(fileext = ".sas7bdat")
  write.sas(data.frame(id = 5), fl, indexes = list("id"))
  ndx <- sub("bdat$", "bndx", fl)
  raw <- readBin(ndx, "raw", file.size(ndx))

  # the key of 5 in the leaf is followed by the page of the record, big endian
  key <- as.raw(c(0xc0, 0x14, 0, 0, 0, 0, 0, 0))
  at <- max(grepRaw(key, raw, all = TRUE)) + 8
  expect_identical(raw[at + 0:7], as.raw(c(rep(0, 7), 1)))
  raw[at + 0:7] <- as.raw(0xff)
  writeBin(raw, ndx)

  expect_error(sas_index_rows(fl, list(id = 5)), "does not match the data set")
  expect_identical(read.sas(fl, where = list(id = 5))$id, 5)
})

test_that("the sort order is read", {
  skip_if_not(dir.exists(fixtures), "the files written by SAS are not available")

  # columns x a b c y, sorted with PROC SORT and the data set option SORTEDBY=
  got <- read_sas(file.path(fixtures, "sort_ba.sas7bdat"))
  exp <- list(by = c("b", "a"), descending = c(FALSE, FALSE), validated = TRUE,
              nodupkey = FALSE, noduprecs = FALSE, sortseq = "")
  expect_identical(attr(got, "sortedby"), exp)

  # the keys are also returned if they are not selected
  got <- read_sas(file.path(fixtures, "sort_ba.sas7bdat"), select_cols = "x")
  expect_identical(attr(got, "sortedby")$by, c("b", "a"))

  got <- read_sas(file.path(fixtures, "sort_desc.sas7bdat"))
  expect_identical(attr(got, "sortedby")$by, "a")
  expect_true(attr(got, "sortedby")$descending)
  expect_identical(got$a, 5:1 + 0)

  got <- read_sas(file.path(fixtures, "sort_nodupkey.sas7bdat"))
  expect_true(attr(got, "sortedby")$nodupkey)
  expect_false(attr(got, "sortedby")$noduprecs)

  got <- read_sas(file.path(fixtures, "sort_sortedby.sas7bdat"))
  expect_identical(attr(got, "sortedby")$by, c("a", "b"))
  expect_false(attr(got, "sortedby")$validated)

  # a data set without a sort order
  expect_null(attr(read_sas(system.file("extdata", "cars.sas7bdat", package = "readsas")), "sortedby"))
})

test_that("unknown sort information is reported", {

  fl <- tempfile(fileext = ".sas7bdat")
  write_sas(data.frame(g = c("a", "b"), v = 1:2), fl, sortedby = c("g", "v"))
  raw <- readBin(fl, "raw", file.size(fl))
  le <- function(at, n) sum(as.integer(raw[at + seq_len(n)]) * 256^(seq_len(n) - 1))

  # the row size subheader is the first subheader of the first page (64 bit)
  page <- le(200, 4)
  start <- page + le(page + 40, 8)
  len <- le(page + 48, 8)
  expect_identical(le(start, 4), 0xF7F7F7F7)
  kind <- start + len - 52

  tmp <- tempfile(fileext = ".sas7bdat")
  odd <- raw
  odd[kind + 1] <- as.raw(7)
  writeBin(odd, tmp)
  expect_warning(got <- read_sas(tmp), "unknown values (kind 7, flags 1)", fixed = TRUE)
  expect_identical(attr(got, "sortedby")$by, c("g", "v"))

  # a count which does not match the key columns
  odd <- raw
  odd[kind + 5] <- as.raw(3)
  writeBin(odd, tmp)
  expect_warning(got <- read_sas(tmp), "not understood")
  expect_null(attr(got, "sortedby"))

  unlink(c(fl, tmp))
})

test_that("integrity constraints of files with 32 bit integers are read", {

  skip_online_checks()

  url <- "https://github.com/tk3369/SASLib.jl/raw/107523717293d084c6d426c1adb8d2d0625408dc/test/data_issue79/"
  for (fl in c("comp_pk", "comp_pk_deletes", "nocomp_pk_deletes")) {
    tmp <- tempfile(fileext = ".sas7bdat")
    download.file(paste0(url, fl, ".sas7bdat"), tmp, quiet = TRUE, mode = "wb")

    got <- attr(suppressWarnings(read_sas(tmp)), "constraints")
    expect_length(got, 1)
    expect_identical(got[[1]][c("name", "type", "message")], list(name = "pk", type = "primary key", message = ""))
    expect_identical(got[[1]]$columns, names(suppressWarnings(read_sas(tmp)))[1])
  }

})

test_that("integrity constraints are read", {
  skip_if_not(dir.exists(fixtures), "the files written by SAS are not available")

  # data sets of SAS with columns x a b c y, compressed with gzip
  unpack <- function(name) {
    gz <- file.path(fixtures, paste0(name, ".sas7bdat.gz"))
    raw <- memDecompress(readBin(gz, "raw", file.size(gz)), type = "gzip")
    fl <- tempfile(fileext = ".sas7bdat")
    writeBin(raw, fl)
    fl
  }

  fl <- unpack("ic_multi")
  got <- attr(read_sas(fl), "constraints")
  expect_identical(vapply(got, `[[`, "", "name"), c("pk", "uq", "nn", "ck"))
  expect_identical(vapply(got, `[[`, "", "type"), c("primary key", "unique", "not null", "check"))
  expect_identical(lapply(got, `[[`, "columns"), list("a", "c", "x", character()))
  # also of columns not selected
  expect_identical(attr(read_sas(fl, select_cols = "y"), "constraints"), got)

  # the type of the check at 28 of its subheader: 0x400 is added for a message with
  # MSGTYPE=USER
  raw <- readBin(fl, "raw", file.size(fl))
  at <- grepRaw(as.raw(c(0xfb, rep(0xff, 7), 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0x14)), raw, fixed = TRUE)
  raw[at + 29] <- as.raw(0x04)
  writeBin(raw, fl)
  expected <- got
  expected[[4]] <- c(got[[4]], msgtype = "user")
  expect_identical(attr(read_sas(fl), "constraints"), expected)

  # an unknown type is ignored
  raw[at + 29] <- as.raw(0)
  raw[at + 28] <- as.raw(0x40)
  writeBin(raw, fl)
  expect_warning(got <- attr(read_sas(fl), "constraints"), "unknown type 64 of an integrity constraint")
  expect_identical(vapply(got, `[[`, "", "name"), c("pk", "uq", "nn"))

  fl2 <- unpack("ic_msg")
  got <- attr(read_sas(fl2), "constraints")
  expect_identical(got, list(list(name = "pk", type = "primary key", columns = "a", message = "a must be unique")))

  # the primary key with the foreign keys of two data sets referring to it
  fl3 <- unpack("ic_parent")
  got <- attr(read_sas(fl3), "constraints")
  expect_identical(vapply(got, `[[`, "", "type"), c("primary key", "referential", "referential"))
  expect_identical(vapply(got[2:3], `[[`, "", "references"), c("IC.C_CHILD", "IC.C_SETNULL"))
  expect_identical(vapply(got[2:3], `[[`, "", "on_delete"), c("restrict", "set null"))
  expect_identical(vapply(got[2:3], `[[`, "", "on_update"), c("restrict", "restrict"))

  fl4 <- unpack("ic_setnull")
  got <- attr(read_sas(fl4), "constraints")[[1]]
  expect_identical(got[c("name", "type", "columns", "key", "references", "on_delete", "on_update")],
                   list(name = "fk", type = "foreign key", columns = "a", key = "pk",
                        references = "IC.C_PARENT", on_delete = "set null", on_update = "restrict"))

  # the actions of the foreign key, on delete at 40 and on update at 42 of its
  # subheader: 2 is cascade
  raw <- readBin(fl4, "raw", file.size(fl4))
  at <- grepRaw(as.raw(c(0xfb, rep(0xff, 7), 1, 0, 0, 0, 0, 0, 0, 0, 1, 0, 8)), raw, fixed = TRUE)
  raw[at + 42] <- as.raw(2)
  writeBin(raw, fl4)
  expect_identical(attr(read_sas(fl4), "constraints")[[1]]$on_update, "cascade")

  # an unknown action
  raw[at + 40] <- as.raw(9)
  writeBin(raw, fl4)
  expect_warning(got <- attr(read_sas(fl4), "constraints")[[1]], "unknown action 9 of the integrity constraint fk")
  expect_identical(got$on_delete, NA_character_)

  unlink(c(fl, fl2, fl3, fl4))
})
