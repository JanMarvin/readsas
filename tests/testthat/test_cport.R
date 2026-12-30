test_that("data sets round trip, compressed or not", {
  d <- data.frame(
    n = c(0, 1.5, -2, NA, 1e10), s = c("a", "", "  b", "äö", "tail"),
    d = as.Date(c("1960-01-01", "2020-02-29", NA, "1959-12-31", "2026-12-11")),
    stringsAsFactors = FALSE
  )
  names(d)[1] <- "a_rather_long_variable_name"
  for (compress in c(TRUE, FALSE)) {
    fl <- tempfile(fileext = ".cpt")
    write_cpt(list(ONE = d, TWO = d[0, ]), fl, compress = compress)
    res <- read_cpt(fl)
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
    write_cpt(d, fl, encoding = encoding)
    res <- read_cpt(fl)[[1]]
    expect_identical(res$x, trimws(x, "right"))
    expect_identical(res$z, d$z)
  }
})

test_that("attributes, special missings and the sort order are kept", {
  d <- data.frame(x = c(2, NA, NA), g = c("b", "a", "a"), stringsAsFactors = FALSE)
  attr(d, "missing") <- list(x = c(NA, 1L, 27L))
  attr(d, "sortedby") <- list(by = "g", descending = TRUE, validated = TRUE, sortseq = "")
  fl <- tempfile(fileext = ".cpt")
  write_cpt(d, fl, varlabels = c("number", "group"), formats = c(x = "8.2"),
              informats = c(g = "$4."), dataset_name = "SET", dataset_label = "a label",
              encoding = "windows-1252")
  res <- read_cpt(fl, missing_type = TRUE)$SET
  expect_identical(attr(res, "labels"), c("number", "group"))
  expect_identical(attr(res, "formats"), c("8.2", ""))
  expect_identical(attr(res, "informats"), c("", "$4."))
  expect_identical(attr(res, "dataset_label"), "a label")
  expect_identical(attr(res, "encoding"), "windows-1252")
  expect_identical(attr(res, "missing")$x, c(NA, 1L, 27L))
  expect_identical(attr(res, "sortedby")$by, "g")
  expect_true(attr(res, "sortedby")$descending)

  fl2 <- tempfile(fileext = ".cpt")
  write_cpt(list(SET = res), fl2)
  again <- read_cpt(fl2, missing_type = TRUE)$SET
  expect_identical(attr(again, "encoding"), "windows-1252")
  expect_identical(attributes(again), attributes(res))
})

test_that("members, rows and variables can be selected", {
  fl <- tempfile(fileext = ".cpt")
  write_cpt(list(CARS = cars, IRIS = iris), fl)
  expect_warning(
    res <- read_cpt(fl, member = "iris", select_rows = c(2, 1, 500), select_cols = "Species"),
    "row > 150 selected", fixed = TRUE
  )
  expect_identical(names(res), "IRIS")
  expect_identical(res$IRIS$Species, as.character(iris$Species[1:2]))
  expect_identical(names(read_cpt(fl, member = 1)), "CARS")
  expect_error(read_cpt(fl, member = 3), "no member")
  expect_warning(read_cpt(fl, member = 1, select_cols = "nope"), "unknown variables")
})

test_that("incomplete and other files are rejected", {
  fl <- tempfile(fileext = ".cpt")
  write_cpt(cars, fl, compress = FALSE)
  bytes <- readBin(fl, "raw", file.size(fl))
  writeBin(head(bytes, -400), fl)
  expect_error(read_cpt(fl), "truncated")
  writeBin(charToRaw(strrep("x", 200)), fl)
  expect_error(read_cpt(fl), "not a CPORT file")
})

test_that("nodupkey and noduprecs of the sort order are kept", {
  d <- data.frame(k = c(1, 2))
  attr(d, "sortedby") <- list(by = "k", descending = FALSE, validated = TRUE, nodupkey = TRUE, sortseq = "")
  fl <- tempfile(fileext = ".cpt")
  write_cpt(d, fl)
  expect_true(attr(read_cpt(fl)[[1]], "sortedby")$nodupkey)
  attr(d, "sortedby")$nodupkey <- FALSE
  attr(d, "sortedby")$noduprecs <- TRUE
  write_cpt(d, fl)
  expect_true(attr(read_cpt(fl)[[1]], "sortedby")$noduprecs)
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
    write_cpt(expected, fl, compress = compress)
    res <- read_cpt(fl)
    expect_identical(names(res), "FORMATS")
    expect_s3_class(res$FORMATS, "sas7bcat")
    expect_equal(unclass(res$FORMATS)[names(expected)], unclass(expected)[names(expected)], ignore_attr = "class")
  }
})

test_that("factors become formats of a catalog in the file", {
  d <- data.frame(sex = factor(c("m", "f", "m", NA)), x = 1:4)
  fl <- tempfile(fileext = ".cpt")
  write_cpt(list(PEOPLE = d), fl, catalog = TRUE)

  res <- read_cpt(fl)
  expect_identical(names(res), c("PEOPLE", "FORMATS"))
  expect_identical(attr(res$PEOPLE, "formats")[1], "SEX.")
  expect_identical(res$FORMATS$SEX$label, c("f", "m"))

  applied <- read_cpt(fl, catalog = TRUE)$PEOPLE
  expect_identical(as.character(applied$sex), as.character(d$sex))
  expect_identical(read_cpt(fl, member = "formats")$FORMATS, res$FORMATS)

  again <- tempfile(fileext = ".cpt")
  write_cpt(res, again)
  expect_identical(read_cpt(again)$FORMATS, res$FORMATS)
})

test_that("column ranges and where work as for the other readers", {
  fl <- tempfile(fileext = ".cpt")
  write_cpt(list(CARS = mtcars), fl)
  res <- read_cpt(fl, select_cols = c("mpg:disp", "wt"), where = list(cyl = 6))[[1]]
  expect_identical(names(res), c("mpg", "cyl", "disp", "wt"))
  expect_equal(res$mpg, mtcars$mpg[mtcars$cyl == 6])
  expect_identical(row.names(res), as.character(which(mtcars$cyl == 6)))
  expect_error(read_cpt(fl, where = list(none = 1)), "unknown variables")
  expect_error(read_cpt(fl, where = list(cyl = 6), select_rows = 1), "either")
})

test_that("indexes, constraints, the collating sequence and extended attributes of files of SAS are read", {
  # the writer writes none of these, they are added to a written file as SAS stores them
  d <- data.frame(a = 1:3, b = c("x", "y", "z"), c = c(1.5, 2.5, 3.5))
  attr(d, "sortedby") <- list(by = "b", descending = FALSE, validated = TRUE, sortseq = "")
  fl <- tempfile(fileext = ".cpt")
  on.exit(unlink(fl))
  write_cpt(d, fl, compress = FALSE, dataset_name = "SET")
  raw_file <- readBin(fl, "raw", file.size(fl))

  # a span: its record with type and length, then the content padded to whole records
  span <- function(type, content) {
    n <- length(content)
    head <- sprintf("SPAN CONTROL %-6d%-9d%-9d%-14dL%12d", type, n, ceiling(n / 80), (n - 1) %% 80 + 1, n)
    c(charToRaw(formatC(head, width = -80)), content, rep(charToRaw(" "), -n %% 80))
  }
  # an index: length of the name, name, flags, number of variables, 5, the variables
  index <- function(name, flags, variables) {
    c(as.raw(c(0, nchar(name))), charToRaw(name), raw(32 - nchar(name)), as.raw(c(0, flags)),
      as.raw(c(0, 0, 0, length(variables), 0, 5)), as.raw(c(rbind(0, 0, 0, variables))))
  }
  # an extended attribute: 0x09 of the data set or 0x05 of a variable, lengths of name and
  # value, name, value and the name of the variable behind its length
  attribute <- function(kind, name, value, variable = NULL) {
    c(as.raw(c(kind, 0x40, 0, 0, 0, 0, 0, nchar(name), 0, 0, 0, nchar(value))), charToRaw(paste0(name, value)),
      if (length(variable)) c(as.raw(c(0, 0, 0, nchar(variable))), charToRaw(variable)))
  }
  # an integrity constraint: type, length of the name, name, number of variables, flags
  # and the variables, then what is particular to its kind
  constraint <- function(type, name, variables, more = raw()) {
    c(as.raw(c(0, 0, 0, type, 0, nchar(name))), charToRaw(name), as.raw(c(0, 0, 0, length(variables), 0, 0, 0, 0)),
      if (length(variables)) as.raw(c(rbind(0, 0, 0, variables))), more)
  }
  message <- function(text) c(as.raw(c(0xde, 0xad, 0xbe, 0xef, 0, 0, 0, nchar(text))), charToRaw(text))
  # a check has a compiled where clause behind its length
  where <- as.raw(c(0, 0, 0, 3, 1, 2, 3))
  # a foreign key: on delete set null, on update cascade, the primary key, libref and data set
  foreign <- c(as.raw(c(0, 0, 0, 4, 0, 0, 0, 2, 0, 0, 0, 2)), charToRaw("pk"), raw(30), charToRaw("LIB     "),
               as.raw(c(0, 6)), charToRaw("PARENT"), raw(26), charToRaw("DATA    "))
  added <- c(
    span(-2, index("a", 0x12, 1)), span(-2, index("bc", 0x10, 2:3)), span(-6, attribute(0x09, "note", "value")),
    span(-6, attribute(0x05, "unit", "years", "A")), span(-6, attribute(0x05, "role", "id", "a")),
    span(-6, attribute(0x05, "unit", "m", "c")),
    span(-8, constraint(1, "uq", 1, message("unique a "))),
    span(-8, constraint(4, "nn", 3)),
    span(-8, constraint(2, "ck", integer(), c(where, message("check")))),
    span(-8, constraint(8, "pk", 1:2)),
    span(-8, constraint(16, "fk", 2, c(foreign, message("no parent")))),
    span(-8, constraint(32, "xx", 1))
  )

  end <- grepRaw("End of Data", raw_file, fixed = TRUE)
  sort <- grepRaw("SPAN CONTROL -3", raw_file, fixed = TRUE) + 80
  raw_file[sort + 0:7] <- charToRaw("_UCA_   ")
  # a data set with extended attributes has another header and an X behind its encoding
  header <- grepRaw("D901", raw_file, fixed = TRUE)
  raw_file[header + 0:3] <- charToRaw("T904")
  raw_file[header + 80 + 68] <- charToRaw("X")
  writeBin(c(raw_file[seq_len(end - 1)], added, raw_file[end:length(raw_file)]), fl)

  expect_warning(res <- read_cpt(fl)$SET, "SET has an unknown kind of integrity constraint")
  expect_equal(res, d, ignore_attr = TRUE)
  expect_identical(attr(res, "xattr"), c(note = "value"))
  # the names of variables ignore the case
  expect_identical(attr(res$a, "xattr"), c(unit = "years", role = "id"))
  expect_identical(attr(res$c, "xattr"), c(unit = "m"))
  expect_null(attr(res$b, "xattr"))
  constraints <- list(
    list(name = "uq", type = "unique", columns = "a", message = "unique a"),
    list(name = "nn", type = "not null", columns = "c", message = ""),
    list(name = "ck", type = "check", columns = character(), message = "check"),
    list(name = "pk", type = "primary key", columns = c("a", "b"), message = ""),
    list(name = "fk", type = "foreign key", columns = "b", message = "no parent", key = "pk",
         references = "LIB.PARENT", on_delete = "set null", on_update = "cascade")
  )
  expect_identical(attr(res, "constraints"), constraints)
  indexes <- list("a", bc = c("b", "c"))
  names(indexes)[1] <- ""
  attr(indexes, "unique") <- c(TRUE, FALSE)
  attr(indexes, "nomiss") <- c(FALSE, FALSE)
  expect_identical(attr(res, "indexes"), indexes)
  expect_identical(attr(res, "sortedby")$sortseq, "_UCA_")
  expect_identical(attr(res, "encoding"), "UTF-8")

  # only indexes of selected columns are kept, the constraints are kept as they are
  res <- suppressWarnings(read_cpt(fl, select_cols = c("a", "c")))$SET
  expect_identical(attr(res, "indexes"), structure(indexes[1], unique = TRUE, nomiss = FALSE))
  expect_identical(attr(res, "constraints"), constraints)
})

test_that("unique and nomiss indexes of CPORT files are read, unknown flags warn", {
  d <- data.frame(a = 1:3, b = 4:6)
  fl <- tempfile(fileext = ".cpt")
  on.exit(unlink(fl))
  write_cpt(d, fl, compress = FALSE, dataset_name = "SET")
  raw_file <- readBin(fl, "raw", file.size(fl))
  # a span of an index of one variable with the given flags
  index <- function(name, flags, variable) {
    content <- c(as.raw(c(0, 1)), charToRaw(name), raw(31), as.raw(c(0, flags, 0, 0, 0, 1, 0, 5, 0, 0, 0, variable)))
    head <- sprintf("SPAN CONTROL %-6d%-9d%-9d%-14dL%12d", -2L, 46L, 1L, 46L, 46L)
    c(charToRaw(formatC(head, width = -80)), content, rep(charToRaw(" "), 80 - 46))
  }
  end <- grepRaw("End of Data", raw_file, fixed = TRUE)
  writeBin(c(raw_file[seq_len(end - 1)], index("a", 0x14, 1), index("b", 0x36, 2),
             raw_file[end:length(raw_file)]), fl)

  expect_warning(res <- read_cpt(fl)$SET, "unknown flags 54 of an index of the data set SET")
  indexes <- list("a", "b")
  names(indexes) <- c("", "")
  expect_identical(attr(res, "indexes"), structure(indexes, unique = c(FALSE, TRUE), nomiss = c(TRUE, TRUE)))
})

test_that("indexes and integrity constraints are written", {
  dir <- tempfile()
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  fl <- file.path(dir, "written.cpt")

  parent <- data.frame(a = 1:3, b = c("x", "y", "z"), c = c(1.5, 2.5, 3.5))
  indexes <- list("c", bc = c("b", "c"))
  names(indexes)[1] <- ""
  attr(indexes, "unique") <- c(FALSE, TRUE)
  attr(indexes, "nomiss") <- c(TRUE, FALSE)
  attr(parent, "indexes") <- indexes
  attr(parent, "constraints") <- list(
    list(name = "uq", type = "unique", columns = "b", message = "unique b", msgtype = "user"),
    list(name = "nn", type = "not null", columns = "c", message = ""),
    list(name = "pk", type = "primary key", columns = "a", message = "")
  )
  child <- data.frame(a = c(1L, 3L))
  attr(child, "constraints") <- list(
    list(name = "fk", type = "foreign key", columns = "a", message = "no parent", key = "pk",
         references = "SRC.PARENT", on_delete = "set null", on_update = "cascade")
  )

  expect_silent(write_cpt(list(CHILD = child, PARENT = parent), fl, compress = FALSE))
  res <- read_cpt(fl)
  for (name in c("indexes", "constraints")) {
    expect_identical(attr(res$PARENT, name), attr(parent, name))
    expect_identical(attr(res$CHILD, name), attr(child, name))
  }

  raw_file <- readBin(fl, "raw", file.size(fl))
  # indexes of the second record: I at byte 8, constraints: C at byte 10
  second <- grepRaw("D901", raw_file, fixed = TRUE, all = TRUE) + 80
  expect_identical(vapply(second, function(at) rawToChar(raw_file[at + 8:10]), ""), c("ISC", "ISC"))
  spans <- function(type) {
    at <- grepRaw(paste0("SPAN CONTROL ", type), raw_file, fixed = TRUE, all = TRUE)
    lapply(at, function(i) {
      n <- as.integer(rawToChar(raw_file[i + 19:27]))
      raw_file[i + 79 + seq_len(n)]
    })
  }
  number <- function(x) as.raw(c(0, 0, 0, x))
  # the composite index bc: name, flags, number of variables, 5 and their numbers
  expect_identical(spans(-2)[[2]], c(as.raw(c(0, 2)), charToRaw("bc"), raw(30), as.raw(c(0, 0x12)), number(2),
                                     as.raw(c(0, 5)), number(2), number(3)))
  constraint <- spans(-8)
  # the foreign key has 24 bytes at its end, the others have 32
  expect_identical(constraint[[2]], c(number(1), as.raw(c(0, 2)), charToRaw("uq"), number(1),
                                      as.raw(c(0, 0, 0x10, 0x81)), number(2), as.raw(c(0xde, 0xad, 0xbe, 0xef)),
                                      number(9), charToRaw("unique b "), raw(32)))
  expect_identical(constraint[[1]], c(number(16), as.raw(c(0, 2)), charToRaw("fk"), number(1), number(176),
                                      number(1), number(4), number(2), raw(2), as.raw(c(0, 2)), charToRaw("pk"),
                                      raw(30), charToRaw("SRC     "), as.raw(c(0, 6)), charToRaw("PARENT"), raw(26),
                                      charToRaw("DATA    "), as.raw(c(0xde, 0xad, 0xbe, 0xef)), number(10),
                                      charToRaw("no parent "), raw(24)))
  # of the variables: 0x0001 no missing values, 0x0002 a unique index of its own,
  # byte 58 is 1 for a simple and 2 for a part of a composite index
  variables <- spans(-1)[-1]
  expect_identical(vapply(variables, function(x) as.integer(x[40]), 1L), c(0xC3L, 0xC2L, 0xC1L))
  expect_identical(vapply(variables, function(x) as.integer(x[59]), 1L), c(1L, 3L, 3L))
})

test_that("what cannot be written of constraints and sort orders warns", {
  fl <- tempfile(fileext = ".cpt")
  on.exit(unlink(fl))
  d <- data.frame(a = 1:2)
  attr(d, "constraints") <- list(
    list(name = "ck", type = "check", columns = character(), message = ""),
    list(name = "fk", type = "foreign key", columns = "a", message = "", key = "pk",
         references = "SRC.OTHER", on_delete = "restrict", on_update = "restrict"),
    list(name = "fk", type = "referential", columns = character(), message = "")
  )
  attr(d, "indexes") <- list("a")
  expect_warning(expect_warning(write_cpt(d, fl), "check constraints are not written"),
                 "foreign keys are only written together")
  res <- read_cpt(fl)[[1]]
  expect_null(attr(res, "constraints"))
  # the index of a constraint has no span
  expect_null(attr(res, "indexes"))

  attr(d, "constraints") <- NULL
  attr(d, "sortedby") <- list(by = "a", descending = FALSE, validated = TRUE, sortseq = "_UCA_")
  expect_warning(write_cpt(d, fl), "collating sequence are not written")
  expect_null(attr(read_cpt(fl)[[1]], "sortedby"))

  attr(d, "sortedby") <- NULL
  attr(d, "indexes") <- list(c("a", "a"))
  expect_error(write_cpt(d, fl), "list of variable names")
  attr(d, "indexes") <- NULL
  attr(d, "constraints") <- list(list(name = "x", type = "other", columns = "a"))
  expect_error(write_cpt(d, fl), "unknown type of integrity constraint")
})

test_that("extended attributes of unknown kinds, variables and repeated ones warn", {
  fl <- tempfile(fileext = ".cpt")
  on.exit(unlink(fl))
  write_cpt(data.frame(a = 1), fl, compress = FALSE, dataset_name = "SET")
  raw_file <- readBin(fl, "raw", file.size(fl))
  # a span of an attribute "n" with the value "v" of the given kind, of a variable if given
  attribute <- function(kind, variable = NULL) {
    content <- c(as.raw(c(kind, 0x40, 0, 0, 0, 0, 0, 1, 0, 0, 0, 1)), charToRaw("nv"),
                 if (length(variable)) c(as.raw(c(0, 0, 0, nchar(variable))), charToRaw(variable)))
    n <- length(content)
    head <- sprintf("SPAN CONTROL %-6d%-9d%-9d%-14dL%12d", -6L, n, 1L, n, n)
    c(charToRaw(formatC(head, width = -80)), content, rep(charToRaw(" "), 80 - n))
  }
  end <- grepRaw("End of Data", raw_file, fixed = TRUE)
  read_with <- function(spans) {
    writeBin(c(raw_file[seq_len(end - 1)], spans, raw_file[end:length(raw_file)]), fl)
    read_cpt(fl)$SET
  }

  expect_warning(res <- read_with(attribute(0x0a)), "unknown kind of extended attribute")
  expect_null(attr(res, "xattr"))
  expect_warning(res <- read_with(attribute(0x05, "b")), "unknown variables of SET")
  expect_null(attr(res$a, "xattr"))
  expect_warning(res <- read_with(c(attribute(0x09), attribute(0x09))), "repeated extended attributes")
  expect_identical(attr(res, "xattr"), c(n = "v"))
})
