#' read.sas7bcat
#'
#' @description reads the value labels of a SAS format catalog (sas7bcat).
#' Informats, picture formats and other catalog entries are skipped.
#'
#' @param file file to read
#' @param encoding encoding of the strings, used if the catalog does not record
#' one. By default such strings are returned as stored.
#'
#' @return A named list with one data frame per format. Names of character
#' formats start with `$`. Each row maps the values from `start` to `end` to
#' `label`. `start_excl` and `end_excl` mark excluded bounds, `other` the entry
#' for all remaining values. `missing` holds numeric missing values such as `.`
#' or `.A`. If a format refers to another format, `label` is missing and `nested`
#' contains its name. The tolerance used for numeric values is stored in the
#' attribute `fuzz`, multilabel formats have the attribute `multilabel`.
#'
#' @examples
#' \dontrun{
#' labels <- read.sas7bcat("formats.sas7bcat")
#' read.sas("data.sas7bdat", catalog = labels)
#' }
#'
#' @export
read.sas7bcat <- function(file, encoding = NULL) {

  if (length(grep("^(http|ftp|https)://", file))) {
    filepath <- tempfile()
    on.exit(unlink(filepath))
    download.file(file, filepath, quiet = TRUE, mode = "wb")
  } else {
    filepath <- get.filepath(file)
  }
  if (!file.exists(filepath))
    return(message("File not found."))

  parsed <- readsas7bcat(filepath)

  file_encoding <- sas_encoding(attr(parsed, "encoding"))
  if (file_encoding != "")
    encoding <- file_encoding

  res <- list()

  for (name in names(parsed)) {

    df <- as.data.frame(parsed[[name]]$data, stringsAsFactors = FALSE)

    # tolerance used to match numeric values
    if (!startsWith(name, "$"))
      attr(df, "fuzz") <- parsed[[name]]$fuzz
    if (parsed[[name]]$multilabel)
      attr(df, "multilabel") <- TRUE

    # convert strings to UTF-8
    vars <- which(vapply(df, is.character, logical(1)))
    for (var in vars) {
      if (!is.null(encoding) && encoding != "") {
        df[[var]] <- stringi::stri_encode(df[[var]], from = encoding, to = "UTF-8")
      } else {
        utf8 <- validUTF8(df[[var]]) & !is.na(df[[var]])
        Encoding(df[[var]][utf8]) <- "UTF-8"
      }
    }

    res[[name]] <- df
  }

  res
}
