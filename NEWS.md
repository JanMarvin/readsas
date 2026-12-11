# readsas 0.13

## New features

* `read_xpt()` and `write_xpt()` read and write XPORT transport files of
  version 5 and 8.

* `read_cpt()` and `write_cpt()` read and write `PROC CPORT` transport files
  with data sets and format catalogs. Pictures and informats are read, but not
  written.

* `select_cols` accepts ranges of variables, e.g. `"var1:var9"`.

* `read_sas()` returns the sort order of a data set as attribute `sortedby` and
  the integrity constraints of little endian files as attribute `constraints`.

* `write_sas()` gained the argument `sortedby`. The sort order of a file read
  with `read_sas()` is written again.

* `write_sas()` writes indexes of 64 bit Windows, `sas_index()` and
  `sas_index_rows()` read them.

## Minor changes

* Data sets with a magic number of zero are read.

# readsas 0.12.4

## Breaking changes

* The arguments `select.rows`, `select.cols` and `missing.type` of
  `read_sas()` are now called `select_rows`, `select_cols` and
  `missing_type`. `read.sas()` keeps the older names.

## New features

* `write_sas()` gained the argument `informats`.

* The debug output of `read_sas()` was rewritten to be readable. It shows the
  header, the pages and their subheaders, the columns and the rows, and it is
  printed while reading, so the last lines show where reading stopped.
  `read_cat()`, `sas_index()` and `sas_index_rows()` gained a `debug`
  argument as well.

## Minor changes

* Each selected row is returned once.

* Names in `select_cols` are matched as UTF-8. Unknown names give a warning.

* Character variables with a date format remain strings.

* The arguments of the readers and writers are checked.

* Rows of mix pages are found with the padding given in the file.

* Improved hardening and minor fixes found by fuzzing.

* The package now depends on R 3.6.0, it used functions of R 3.5.0 and
  3.6.0 before.

# readsas 0.12.2

* `write_sas()` writes data sets of Windows (`platform = "windows"` and
  `"windows32"`).

* `write_sas()` writes big endian files (`endian = "big"`). This is
  experimental.

# readsas 0.12.1

* Sequential files of several operating systems are read and written.

* Truncated files are reported.

# readsas 0.12

* Sequential files of the tape engine (sas7sdat and sas7scat) are read and
  written.

* Catalogs know the option `notsorted`.

# readsas 0.11

* The functions are now called `read_sas()`, `write_sas()`, `read_cat()` and
  `write_cat()`. The older names `read.sas()`, `write.sas()`, `read.cat()`
  and `write.cat()` remain available.

* Several fixes for indexes, deleted rows, formats and catalogs.

# readsas 0.10

* `read.sas7bcat()` and `write.sas7bcat()` are now called `read.cat()` and
  `write.cat()`.

* `read.sas()` gained the argument `missing.type`.

* Reading rows is faster.

# readsas 0.9

* `read.sas7bcat()` reads sas7bcat format catalogs, including informats and
  picture formats. The `catalog` argument of `read.sas()` returns variables
  with a format of the catalog as factors. Catalogs and data sets can be read
  from a URL.

* `write.sas7bcat()` writes format catalogs. Factors and labelled variables
  are written as catalog by `write.sas()`.

* `write.sas()` writes passwords, more encodings and indexes.

* `sas_index()` and `sas_index_rows()` read sas7bndx indexes. The `where`
  argument of `read.sas()` uses an index to find rows.

* `read.sas()` gained the arguments `password` and `where`. `select.cols`
  takes names or positions, `select.rows` uncompresses only the selected rows.

* Files of EBCDIC, IBM mainframes and VAX give an error.

* Reading is faster.

* The documentation was rewritten and extended with examples.

* The package stringi is only suggested.

# readsas 0.8

* `write.sas()` writes data frames as sas7bdat files. Compression, encodings,
  labels and formats are supported.

* Time of day values (`TOD`) are returned as `hms` if the package is loaded.

* Fixes for compressed files with small pages and short rows, the format width
  of 64 bit files, row and column selection and missing dates.

# readsas 0.7

* Compressed files with padded rows are read.

# readsas 0.6

* `read.sas()` gained the argument `convert`, it returns the special missing
  values `.I` and `.M` as `Inf` and `-Inf`.

* Dates are corrected for the leap year bug of SAS.

* Fixes for compressed files.

# readsas 0.5

* Fixes for corner cases of `select.rows`.

# readsas 0.4

* `read.sas()` gained the arguments `select.rows`, `select.cols`, `rownames`
  and `empty_to_na`. `convert.dates` is now called `convert_dates` and
  `rowcount` was removed.

# readsas 0.2

* `read.sas()` gained the argument `remove_deleted`.

# readsas 0.1

* Initial release.
