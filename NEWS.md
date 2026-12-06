# readsas (development version)

## New features

* `write.sas()` writes data frames as sas7bdat files. Compression, encodings,
  labels, formats, passwords and indexes are supported.

* `write.sas7bcat()` writes format catalogs. Factors and labelled variables
  are written as catalog by `write.sas()`.

* `read.cat()` reads sas7bcat format catalogs, including informats and
  picture formats. The `catalog` argument of `read.sas()` returns variables
  with a format of the catalog as factors. Catalogs and data sets can be read
  from a URL.

* `sas_index()` and `sas_index_rows()` read sas7bndx indexes. The `where`
  argument of `read.sas()` uses an index to find rows.

* `read.sas()` gained the arguments `select.cols`, `empty_to_na`, `convert`,
  `password` and `missing.type`. `select.cols` takes names or positions,
  `convert` returns the special missing values `.I` and `.M` as `Inf` and
  `-Inf` and `missing.type` keeps the kind of each missing value in the
  attribute `missing`.

* Time of day values (`TOD`) are returned as `hms` if the package is loaded.

## Minor changes

* Strings are converted to UTF-8 for more encodings.

* Reading is faster.

* The documentation was rewritten and extended with examples.

* The package stringi is only suggested.
