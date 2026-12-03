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

  dd <- data.frame(a = c("äöü", NA, ""), b = c(1, 2, 3))
  exp <- data.frame(a = c("äöü", "", ""), b = c(1, 2, 3))

  tmp <- tempfile(fileext = ".sas7bdat")
  write.sas(dd, tmp)

  expect_equal(read.sas(tmp), exp, ignore_attr = TRUE)

})

test_that("too many columns error", {

  tmp <- tempfile(fileext = ".sas7bdat")
  expect_error(write.sas(as.data.frame(matrix(1, 1, 3000)), tmp), "too many columns")

})

test_that("32 bit files can be written", {

  tmp <- tempfile(fileext = ".sas7bdat")
  dd <- mtcars
  dd$mpg[2] <- NA
  write.sas(dd, tmp, bit32 = TRUE)

  expect_equal(read.sas(tmp), dd, ignore_attr = TRUE)

})
