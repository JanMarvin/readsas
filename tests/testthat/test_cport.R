test_that("data sets round trip, compressed or not", {
  d <- data.frame(
    n = c(0, 1.5, -2, NA, 1e10), s = c("a", "", "  b", "äö", "tail"),
    d = as.Date(c("1960-01-01", "2020-02-29", NA, "1959-12-31", "2026-12-11")),
    stringsAsFactors = FALSE
  )
  names(d)[1] <- "a_rather_long_variable_name"
  for (compress in c(TRUE, FALSE)) {
    fl <- tempfile(fileext = ".cpt")
    write_cport(list(ONE = d, TWO = d[0, ]), fl, compress = compress)
    res <- read_cport(fl)
    expect_identical(names(res), c("ONE", "TWO"))
    for (j in seq_along(d)) expect_equal(res$ONE[[j]], d[[j]], ignore_attr = TRUE)
    expect_identical(names(res$ONE), names(d))
    expect_identical(dim(res$TWO), c(0L, 3L))
    expect_identical(file.size(fl) %% 80, 0)
  }
})

test_that("runs of any length and the escape byte are compressed correctly", {
  x <- c(vapply(0:300, function(n) strrep(" ", n), ""), "¼", "a¼b")
  d <- data.frame(x = x, z = 0, stringsAsFactors = FALSE)
  for (encoding in c("UTF-8", "latin1")) {
    fl <- tempfile(fileext = ".cpt")
    write_cport(d, fl, encoding = encoding)
    res <- read_cport(fl)[[1]]
    expect_identical(res$x, trimws(x, "right"))
    expect_identical(res$z, d$z)
  }
})

test_that("attributes, special missings and the sort order are kept", {
  d <- data.frame(x = c(2, NA, NA), g = c("b", "a", "a"), stringsAsFactors = FALSE)
  attr(d, "missing") <- list(x = c(NA, 1L, 27L))
  attr(d, "sortedby") <- list(by = "g", descending = TRUE, validated = TRUE, sortseq = "")
  fl <- tempfile(fileext = ".cpt")
  write_cport(d, fl, varlabels = c("number", "group"), formats = c(x = "8.2"),
              informats = c(g = "$4."), dataset_name = "SET", dataset_label = "a label",
              encoding = "windows-1252")
  res <- read_cport(fl, missing_type = TRUE)$SET
  expect_identical(attr(res, "labels"), c("number", "group"))
  expect_identical(attr(res, "formats"), c("8.2", ""))
  expect_identical(attr(res, "informats"), c("", "$4."))
  expect_identical(attr(res, "dataset_label"), "a label")
  expect_identical(attr(res, "encoding"), "windows-1252")
  expect_identical(attr(res, "missing")$x, c(NA, 1L, 27L))
  expect_identical(attr(res, "sortedby")$by, "g")
  expect_true(attr(res, "sortedby")$descending)

  fl2 <- tempfile(fileext = ".cpt")
  write_cport(list(SET = res), fl2)
  again <- read_cport(fl2, missing_type = TRUE)$SET
  expect_identical(attr(again, "encoding"), "windows-1252")
  expect_identical(attributes(again), attributes(res))
})

test_that("members, rows and variables can be selected", {
  fl <- tempfile(fileext = ".cpt")
  write_cport(list(CARS = cars, IRIS = iris), fl)
  expect_warning(
    res <- read_cport(fl, member = "iris", select_rows = c(2, 1, 500), select_cols = "Species"),
    "row > 150 selected", fixed = TRUE
  )
  expect_identical(names(res), "IRIS")
  expect_identical(res$IRIS$Species, as.character(iris$Species[1:2]))
  expect_identical(names(read_cport(fl, member = 1)), "CARS")
  expect_error(read_cport(fl, member = 3), "no member")
  expect_warning(read_cport(fl, member = 1, select_cols = "nope"), "unknown variables")
})

test_that("incomplete and other files are rejected", {
  fl <- tempfile(fileext = ".cpt")
  write_cport(cars, fl, compress = FALSE)
  bytes <- readBin(fl, "raw", file.size(fl))
  writeBin(head(bytes, -400), fl)
  expect_error(read_cport(fl), "truncated")
  writeBin(charToRaw(strrep("x", 200)), fl)
  expect_error(read_cport(fl), "not a CPORT file")
})

test_that("nodupkey and noduprecs of the sort order are kept", {
  d <- data.frame(k = c(1, 2))
  attr(d, "sortedby") <- list(by = "k", descending = FALSE, validated = TRUE, nodupkey = TRUE, sortseq = "")
  fl <- tempfile(fileext = ".cpt")
  write_cport(d, fl)
  expect_true(attr(read_cport(fl)[[1]], "sortedby")$nodupkey)
  attr(d, "sortedby")$nodupkey <- FALSE
  attr(d, "sortedby")$noduprecs <- TRUE
  write_cport(d, fl)
  expect_true(attr(read_cport(fl)[[1]], "sortedby")$noduprecs)
})

test_that("catalogs round trip", {
  cat_in <- list(
    num = data.frame(start = c(-Inf, 0, NA, NA), end = c(0, Inf, NA, NA), label = c("neg", "pos", "gone", "else"),
                     end_excl = c(TRUE, FALSE, FALSE, FALSE), other = c(FALSE, FALSE, FALSE, TRUE),
                     missing = c(NA, NA, "._-.C", NA)),
    "$chr" = data.frame(start = c("a", "b"), label = c("A", "B")),
    "$rng" = data.frame(start = c(NA, "m"), end = c("c", NA), label = c("low", "high")),
    "$a_rather_long_name" = data.frame(start = strrep("x", 20), label = strrep("ä", 200)),
    nest = data.frame(start = 1, label = NA, nested = "DOLLAR12.2")
  )
  multi <- data.frame(start = c(1, 1), end = c(5, 9), label = c("low", "all"))
  attr(multi, "multilabel") <- TRUE
  cat_in$multi <- multi
  order <- data.frame(start = c("c", "a"), label = c("3", "1"))
  attr(order, "notsorted") <- TRUE
  cat_in[["$order"]] <- order

  ref <- tempfile(fileext = ".sas7bcat")
  write_cat(cat_in, ref)
  expected <- read_cat(ref)

  for (compress in c(TRUE, FALSE)) {
    fl <- tempfile(fileext = ".cpt")
    write_cport(expected, fl, compress = compress)
    res <- read_cport(fl)
    expect_identical(names(res), "FORMATS")
    expect_s3_class(res$FORMATS, "sas7bcat")
    expect_equal(unclass(res$FORMATS)[names(expected)], unclass(expected)[names(expected)], ignore_attr = "class")
  }
})

test_that("factors become formats of a catalog in the file", {
  d <- data.frame(sex = factor(c("m", "f", "m", NA)), x = 1:4)
  fl <- tempfile(fileext = ".cpt")
  write_cport(list(PEOPLE = d), fl, catalog = TRUE)

  res <- read_cport(fl)
  expect_identical(names(res), c("PEOPLE", "FORMATS"))
  expect_identical(attr(res$PEOPLE, "formats")[1], "SEX.")
  expect_identical(res$FORMATS$SEX$label, c("f", "m"))

  applied <- read_cport(fl, catalog = TRUE)$PEOPLE
  expect_identical(as.character(applied$sex), as.character(d$sex))
  expect_identical(read_cport(fl, member = "formats")$FORMATS, res$FORMATS)

  again <- tempfile(fileext = ".cpt")
  write_cport(res, again)
  expect_identical(read_cport(again)$FORMATS, res$FORMATS)
})

test_that("column ranges and where work as for the other readers", {
  fl <- tempfile(fileext = ".cpt")
  write_cport(list(CARS = mtcars), fl)
  res <- read_cport(fl, select_cols = c("mpg:disp", "wt"), where = list(cyl = 6))[[1]]
  expect_identical(names(res), c("mpg", "cyl", "disp", "wt"))
  expect_equal(res$mpg, mtcars$mpg[mtcars$cyl == 6])
  expect_identical(row.names(res), as.character(which(mtcars$cyl == 6)))
  expect_error(read_cport(fl, where = list(none = 1)), "unknown variables")
  expect_error(read_cport(fl, where = list(cyl = 6), select_rows = 1), "either")
})
