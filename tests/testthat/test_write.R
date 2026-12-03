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

  exp <- c("DATETIME", "DATE", "BEST", "")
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

test_that("format decimals are written", {
  fl <- tempfile(fileext = ".sas7bdat")
  d <- data.frame(x = 1.5, t = as.POSIXct("2020-01-01", tz = "UTC"))
  write.sas(d, fl)
  expect_equal(unname(attr(read.sas(fl), "fmt32")), c(32, 22.3))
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
  expect_error(write.sas(data.frame(a = 1), fl, encoding = 29), "encoding")
  expect_error(write.sas(setNames(data.frame(1), ""), fl), "empty")
  d <- setNames(data.frame(1), paste0("a", strrep("\u00e4", 20)))
  expect_warning(write.sas(d, fl), "32 bytes")
  expect_identical(names(read.sas(fl)), paste0("a", strrep("\u00e4", 15)))
})
