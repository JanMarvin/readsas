
# readsas

<!-- badges: start -->

![R-CMD-check](https://github.com/JanMarvin/readsas/actions/workflows/check-standard.yaml/badge.svg)
[![Codecov test
coverage](https://codecov.io/gh/JanMarvin/readsas/branch/main/graph/badge.svg)](https://app.codecov.io/gh/JanMarvin/readsas?branch=main)
[![readsas status
badge](https://janmarvin.r-universe.dev/badges/readsas)](https://janmarvin.r-universe.dev/readsas)
<!-- badges: end -->

R package using Rcpp to read and write SAS files without SAS: data sets
(`sas7bdat`), format catalogs (`sas7bcat`), indexes (`sas7bndx`), the
sequential files of the tape engine (`sas7sdat`, `sas7scat`) and
transport files (XPORT and `PROC CPORT`).

- `read_sas()` reads data sets written by SAS on Windows, Linux and Unix
  (32 and 64 bit, both byte orders), uncompressed or compressed
  (`compress=char` and `compress=binary`). Formats, informats, variable
  labels and file information are returned as attributes. Dates,
  datetimes and times are converted. Files can be read from a URL, rows
  and columns can be selected while reading, and an index of the data
  set can be used to find rows.
- `write_sas()` writes data frames as sas7bdat files, optionally
  compressed, 32 or 64 bit, in many encodings, with passwords, SAS
  formats, labels, a format catalog and indexes. A data set read with
  `read_sas()` is written the way it was read.
- `read_cat()` and `write_cat()` read and write format catalogs: value
  formats, with ranges, multiple labels and nested formats. Picture
  formats, informats and the names of other catalog entries are returned
  for information.
- `read_xpt()` and `write_xpt()` read and write SAS transport files
  (XPORT), version 5 and 8.
- `read_cpt()` and `write_cpt()` read and write `PROC CPORT` files
  with data sets and format catalogs.

As with other releases of the `read` series, focus is on being as
accurate as possible. Speed is welcome, but a secondary goal. The file
formats are described in
[`inst/doc/sas_formats.md`](inst/doc/sas_formats.md).

## Installation

With `remotes`:

``` r
remotes::install_github("JanMarvin/readsas")
```

With `r-universe`:

``` r
options(repos = c(
  janmarvin = 'https://janmarvin.r-universe.dev',
  CRAN = 'https://cloud.r-project.org'))
install.packages('readsas')
```

## Reading data

``` r
fl <- system.file("extdata", "cars.sas7bdat", package = "readsas")

dd <- read_sas(fl)

head(dd)
#>   speed dist
#> 1     4    2
#> 2     4   10
#> 3     7    4
#> 4     7   22
#> 5     8   16
#> 6     9   10
```

Variable labels, SAS formats and information about the file are
attributes.

``` r
attr(dd, "labels")
#> [1] "" ""
attr(dd, "formats")
#> [1] "BEST12." "BEST12."
attr(dd, "encoding")
#> [1] "UTF-8"
```

A URL can be used instead of a path:

``` r
read_sas("https://github.com/JanMarvin/readsas/raw/main/inst/extdata/cars.sas7bdat")
```

## Select columns or rows

Unselected cells are skipped while reading, so it is fast and memory
efficient to load only specific columns or rows. The file header is
always read in its entirety. If the file header is large, it will still
take some time to read.

``` r
fl <- system.file("extdata", "mtcars.sas7bdat", package = "readsas")

dd <- read_sas(fl, select_cols = c("VAR1", "mpg", "hp"),
               select_rows = c(2:5), rownames = TRUE)

head(dd)
#>                    mpg  hp
#> Mazda RX4 Wag     21.0 110
#> Datsun 710        22.8  93
#> Hornet 4 Drive    21.4 110
#> Hornet Sportabout 18.7 175
```

`where` reads the rows with certain values. If the data set has an index
(a sas7bndx file next to it, as SAS creates it), the index is used to
find them.

``` r
read_sas(fl, where = list(cyl = 6), select_cols = c("mpg", "cyl"))
#>     mpg cyl
#> 1  21.0   6
#> 2  21.0   6
#> 4  21.4   6
#> 6  18.1   6
#> 10 19.2   6
#> 11 17.8   6
#> 30 19.7   6
```

## Writing data

``` r
tmp <- tempfile(fileext = ".sas7bdat")
dat <- data.frame(id = 1:3, day = as.Date("2024-02-28") + 0:2, name = c("Anna", "Bjorn", "Chloe"))

write_sas(dat, tmp, formats = c(day = "ddmmyy10."), compress = 0)

res <- read_sas(tmp)
res
#>   id        day  name
#> 1  1 2024-02-28  Anna
#> 2  2 2024-02-29 Bjorn
#> 3  3 2024-03-01 Chloe
attr(res, "formats")
#> [1] "BEST32."   "DDMMYY10." ""
```

## Format catalogs

SAS keeps value labels in a separate format catalog.
`write_sas(catalog = TRUE)` writes the labels of factors,
`read_sas(catalog = TRUE)` applies them.

``` r
dat$group <- factor(c("a", "b", "a"), labels = c("first", "second"))
write_sas(dat, tmp, catalog = TRUE)

read_sas(tmp, catalog = TRUE)$group
#> [1] first  second first 
#> Levels: first second
```

`read_cat()` returns the catalog. Printing it gives an overview.

``` r
fl <- system.file("extdata", "formats_informats.sas7bcat", package = "readsas")
fmts <- read_cat(fl)
fmts
#> SAS catalog with 0 value formats, 8 picture formats, 8 informats and 0 other entries
#>  name   kind     rows labels            
#>  PDT    picture  1    %Y-%0m-%0dT%0H:%0M
#>  PEXCL  picture  2    009, 009 pct      
#>  PMULTI picture  2    09, 009           
#>  PNEST  picture  2    009               
#>  PROUND picture  1    000.009           
#>  PSEP   picture  1    000.000.009,99    
#>  PTIME  picture  1    %0H:%0M:%0S       
#>  PTRUNC picture  1    000.009           
#>  NINF   informat 4    3, 1, 2           
#>  NJUST  informat 2    -1.5, 1e+10       
#>  NNEST  informat 2    1                 
#>  NRNG   informat 4    10, 20            
#>  NSAME  informat 5    2.5               
#>  $CINF  informat 4    first, alpha, beta
#>  $CNEST informat 2    b                 
#>  $CSAME informat 3    why               
#> Use x[[name]] for value formats and attr(x, "pictures"), attr(x, "informats") or attr(x, "entries") for the rest.

attr(fmts, "informats")$NINF
#>   start  end label start_excl end_excl other missing nested special
#> 1  high high     3      FALSE    FALSE FALSE    <NA>   <NA>    <NA>
#> 2   low  low     1      FALSE    FALSE FALSE    <NA>   <NA>    <NA>
#> 3   mid  mid     2      FALSE    FALSE FALSE    <NA>   <NA>    <NA>
#> 4  <NA> <NA>    NA      FALSE    FALSE  TRUE    <NA>   <NA>       .
```

`write_cat()` writes value formats, for the platform SAS runs on.

``` r
labels <- list(sex = data.frame(start = c(1, 2), label = c("male", "female")))
cat_file <- tempfile(fileext = ".sas7bcat")
write_cat(labels, cat_file)
read_cat(cat_file)$SEX
#>   start end  label start_excl end_excl other missing nested
#> 1     1   1   male      FALSE    FALSE FALSE    <NA>   <NA>
#> 2     2   2 female      FALSE    FALSE FALSE    <NA>   <NA>
```

## Thanks

The documentation of the sas7bdat package by Matt Shotwell and Clint
Cummins in their R package
[`sas7bdat`](https://github.com/BioStatMatt/sas7bdat), by Jared Hobbs
for the python library
[`sas7bdat`](https://bitbucket.org/jaredhobbs/sas7bdat/src/master/), and
by EPAM in the Java library [`parso`](https://github.com/epam/parso) was
crucial. Without their work on decoding the SAS format, this package
would not have been possible.

Further testing was done using the R package
[`haven`](https://github.com/tidyverse/haven) by Hadley Wickham and Evan
Miller.
