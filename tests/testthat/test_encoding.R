test_that("single byte encodings are converted by readsas", {

  expect_true(readsas:::recode_supported("UTF-8"))
  expect_true(readsas:::recode_supported("windows-1252"))
  expect_true(readsas:::recode_supported("IBM037"))
  expect_false(readsas:::recode_supported("Shift_JIS"))

  # euro sign and umlaut in windows-1252
  bytes <- rawToChar(as.raw(c(0x80, 0x20, 0xe4)))
  got <- readsas:::recode_strings(bytes, "windows-1252", TRUE, TRUE)
  expect_identical(as.character(got), "\u20ac \u00e4")
  expect_identical(Encoding(got), "UTF-8")
  expect_identical(attr(got, "replaced"), 0L)

  # and back, characters missing in the encoding give NA or the substitute byte
  back <- readsas:::recode_strings(c("\u20ac \u00e4", "\u6771", "abc", NA), "windows-1252", FALSE, FALSE)
  expect_identical(charToRaw(back[1]), as.raw(c(0x80, 0x20, 0xe4)))
  expect_identical(back[2:4], c(NA, "abc", NA))
  sub <- readsas:::recode_strings("\u6771", "windows-1252", FALSE, TRUE)
  expect_identical(charToRaw(sub), as.raw(0x1a))

  # EBCDIC keeps no ASCII byte
  ebcdic <- rawToChar(as.raw(c(0xc1, 0xc2, 0x40, 0xf1)))
  expect_identical(as.character(readsas:::recode_strings(ebcdic, "IBM037", TRUE, TRUE)), "AB 1")
})

test_that("invalid UTF-8 is replaced", {

  bytes <- rawToChar(as.raw(c(0x41, 0xc3, 0x28, 0xe2, 0x82, 0x42, 0xff)))
  got <- readsas:::recode_strings(bytes, "UTF-8", TRUE, TRUE)
  expect_identical(as.character(got), "A\ufffd(\ufffdB\ufffd")
  expect_identical(attr(got, "replaced"), 1L)

  # in a data file
  fl <- tempfile(fileext = ".sas7bdat")
  write.sas(data.frame(x = c("QQQQQQQ", "ok")), fl, compress = 0)
  raw <- readBin(fl, "raw", file.size(fl))
  at <- which(raw == as.raw(0x51))
  at <- at[at + 6 <= length(raw) & raw[at + 6] == as.raw(0x51)][1]
  raw[at + 0:6] <- as.raw(c(0x41, 0xc3, 0x28, 0xe2, 0x82, 0x42, 0xff))
  writeBin(raw, fl)

  expect_warning(got <- read.sas(fl), "1 strings contained bytes not valid in UTF-8")
  expect_identical(got$x, c("A\ufffd(\ufffdB\ufffd", "ok"))
})

test_that("aliases of encodings are found without stringi", {

  fl <- tempfile(fileext = ".sas7bdat")
  df <- data.frame(x = c("M\u00fcller", "plain"))

  for (alias in c("latin9", "cp850", "utf8", "x-iso-8859-11")) {
    expected <- c(latin9 = "ISO-8859-15", cp850 = "IBM850", utf8 = "UTF-8",
                  "x-iso-8859-11" = "x-iso-8859-11")[[alias]]
    if (alias == "x-iso-8859-11") {
      write.sas(data.frame(x = "plain"), fl, encoding = alias)
    } else {
      write.sas(df, fl, encoding = alias)
      expect_identical(read.sas(fl)$x, df$x)
    }
    expect_identical(attr(read.sas(fl), "encoding"), expected)
  }
})
