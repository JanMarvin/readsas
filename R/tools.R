#' Construct File Path
#'
#' @param path path to the file
#' @author Jan Marvin Garbuszus \email{jan.garbuszus@@ruhr-uni-bochum.de}
#' @author Sebastian Jeworutzki \email{sebastian.jeworutzki@@ruhr-uni-bochum.de}
#' @keywords internal
#' @noRd
get.filepath <- function(path = "") {
  if (substring(path, 1, 1) == "~") {
    filepath <- path.expand(path)
  } else {
    filepath <- path
  }
  if (!file.exists(filepath)) {
    stop("File not found.")
  }

  filepath
}

# stops unless x is a single string
check_string <- function(x, what) {
  if (!is.character(x) || length(x) != 1 || is.na(x))
    stop(what, " must be a single string")
}

# stops unless x is TRUE or FALSE
check_flag <- function(x, what) {
  if (!isTRUE(x) && !isFALSE(x))
    stop(what, " must be TRUE or FALSE")
}

# formats known to SAS 9.4, from dictionary.formats. "" is the w.d format
sas_formats <- c(
  "", "$", "$ASCII", "$BASE64X", "$BIDI", "$BINARY", "$BYVAL", "$CHAR", "$CPTDW", "$CPTWD", "$CSTR", "$EBCDIC",
  "$F", "$GEOREF", "$HEX", "$KANA", "$KANJI", "$KANJIM", "$KANJIX", "$KTRUNC", "$LOGVS", "$LOGVSR", "$MSGCASE",
  "$N8601B", "$N8601BA", "$N8601E", "$N8601EA", "$N8601EH", "$N8601EX", "$N8601H", "$N8601X", "$OCTAL", "$QUOTE",
  "$REVERJ", "$REVERS", "$ROMAJI", "$UCS2B", "$UCS2BE", "$UCS2L", "$UCS2LE", "$UCS2X", "$UCS2XE", "$UCS4B",
  "$UCS4BE", "$UCS4L", "$UCS4LE", "$UCS4X", "$UCS4XE", "$UESC", "$UESCE", "$UNCR", "$UNCRE", "$UPAREN", "$UPARENE",
  "$UPCASE", "$UTF8X", "$UTF8XE", "$UUID", "$VARYING", "$VSLOG", "$VSLOGR", "$XMLFXCD", "$XMLFXHC", "$XMLFXHX",
  "B8601DA", "B8601DN", "B8601DT", "B8601DX", "B8601DZ", "B8601LX", "B8601LZ", "B8601TM", "B8601TX", "B8601TZ",
  "BEST", "BESTD", "BESTDOTX", "BESTX", "BINARY", "COMMA", "COMMAX", "D", "DATE", "DATEAMPM", "DATETIME", "DAY",
  "DDMMYY", "DDMMYYB", "DDMMYYC", "DDMMYYD", "DDMMYYN", "DDMMYYP", "DDMMYYS", "DOLLAR", "DOLLARX", "DOWNAME",
  "DTDATE", "DTMONYY", "DTWEEKV", "DTWKDATX", "DTYEAR", "DTYYQC", "E", "E8601DA", "E8601DN", "E8601DT", "E8601DX",
  "E8601DZ", "E8601LX", "E8601LZ", "E8601TM", "E8601TX", "E8601TZ", "EURO", "EUROX", "F", "FLOAT", "FRACT",
  "HDATE", "HEBDATE", "HEX", "HHMM", "HOUR", "IB", "IBR", "IEEE", "IEEER", "IS8601DA", "IS8601DN", "IS8601DT",
  "IS8601DZ", "IS8601LZ", "IS8601TM", "IS8601TZ", "JDATEMD", "JDATEMDW", "JDATEMNW", "JDATEMON", "JDATEQRW",
  "JDATEQTR", "JDATESEM", "JDATESMW", "JDATEWK", "JDATEYDW", "JDATEYM", "JDATEYMD", "JDATEYMW", "JDATEYT",
  "JDATEYTW", "JNENGO", "JNENGOT", "JNENGOTW", "JNENGOW", "JTIMEH", "JTIMEHM", "JTIMEHMS", "JTIMEHW", "JTIMEMW",
  "JTIMESW", "JULDATE", "JULDAY", "JULIAN", "LOGPROB", "MDYAMPM", "MINGUO", "MMDDYY", "MMDDYYB", "MMDDYYC",
  "MMDDYYD", "MMDDYYN", "MMDDYYP", "MMDDYYS", "MMSS", "MMYY", "MMYYC", "MMYYD", "MMYYN", "MMYYP", "MMYYS",
  "MONNAME", "MONTH", "MONYY", "MRB", "NEGPAREN", "NENGO", "NLBEST", "NLD", "NLDATE", "NLDATEL", "NLDATEM",
  "NLDATEMD", "NLDATEMDL", "NLDATEMDM", "NLDATEMDS", "NLDATEMN", "NLDATES", "NLDATEW", "NLDATEWN", "NLDATEYM",
  "NLDATEYML", "NLDATEYMM", "NLDATEYMS", "NLDATEYQ", "NLDATEYQL", "NLDATEYQM", "NLDATEYQS", "NLDATEYR", "NLDATEYW",
  "NLDATM", "NLDATMAP", "NLDATMDT", "NLDATML", "NLDATMM", "NLDATMMD", "NLDATMMDL", "NLDATMMDM", "NLDATMMDS",
  "NLDATMMN", "NLDATMS", "NLDATMTM", "NLDATMTZ", "NLDATMW", "NLDATMWN", "NLDATMWZ", "NLDATMYM", "NLDATMYML",
  "NLDATMYMM", "NLDATMYMS", "NLDATMYQ", "NLDATMYQL", "NLDATMYQM", "NLDATMYQS", "NLDATMYR", "NLDATMYW", "NLDATMZ",
  "NLMNY", "NLMNYI", "NLNUM", "NLNUMI", "NLPCT", "NLPCTI", "NLPCTN", "NLPCTP", "NLPVALUE", "NLSTRMON", "NLSTRQTR",
  "NLSTRWK", "NLTIMAP", "NLTIME", "NUMX", "OCTAL", "ODDSR", "PCPIB", "PD", "PDJULG", "PDJULI", "PERCENT",
  "PERCENTN", "PIB", "PIBR", "PK", "PVALUE", "QTR", "QTRR", "RB", "ROMAN", "RSTDOCNY", "RSTDOCYY", "RSTDODB",
  "RSTDODN", "RSTDODS", "RSTDOMN", "RSTDOMY", "RSTDONYN", "RSTDOPH", "RSTDOPNY", "RSTDOPYN", "RSTDOPYY", "RSTDOZP",
  "S370FF", "S370FHEX", "S370FIB", "S370FIBU", "S370FPD", "S370FPDU", "S370FPIB", "S370FRB", "S370FZD", "S370FZDL",
  "S370FZDS", "S370FZDT", "S370FZDU", "SIZEK", "SIZEKB", "SIZEKMG", "SSN", "TIME", "TIMEAMPM", "TOD", "TWMDY",
  "UNXEPOCH", "VAXRB", "VMSZN", "WEEKDATE", "WEEKDATX", "WEEKDAY", "WEEKU", "WEEKV", "WEEKW", "WORDDATE",
  "WORDDATX", "WORDF", "WORDS", "XYYMMDD", "YEAR", "YEN", "YYMM", "YYMMC", "YYMMD", "YYMMDD", "YYMMDDB", "YYMMDDC",
  "YYMMDDD", "YYMMDDN", "YYMMDDP", "YYMMDDS", "YYMMN", "YYMMP", "YYMMS", "YYMON", "YYQ", "YYQC", "YYQD", "YYQN",
  "YYQP", "YYQR", "YYQRC", "YYQRD", "YYQRN", "YYQRP", "YYQRS", "YYQS", "YYQZ", "YYWEEKU", "YYWEEKV", "YYWEEKW",
  "Z", "ZD",
  # date formats per language
  paste0(rep(c(
    "AFR", "CAT", "CRO", "CSY", "DAN", "DES", "DEU", "ENG", "ESP", "EUR", "FIN", "FRA", "FRS", "HUN", "ITA", "MAC",
    "NLD", "NOR", "POL", "PTG", "RUS", "SLO", "SVE"
  ), each = 9), c(
    "DFDD", "DFDE", "DFDN", "DFDT", "DFDWN", "DFMN", "DFMY", "DFWDX", "DFWKX"
  )),
  # euro conversion
  paste0(rep(c("EURFR", "EURTO"), each = 25), c(
    "ATS", "BEF", "CHF", "CZK", "DEM", "DKK", "ESP", "FIM", "FRF", "GBP", "GRD", "HUF", "IEP", "ITL", "LUF", "NLG",
    "NOK", "PLZ", "PTE", "ROL", "RUR", "SEK", "SIT", "TRL", "YUD"
  )),
  # national money formats
  paste0(rep(c("NLMNI", "NLMNL"), each = 40), c(
    "AED", "AUD", "BGN", "BRL", "CAD", "CHF", "CNY", "CZK", "DKK", "EEK", "EGP", "EUR", "GBP", "HKD", "HRK", "HUF",
    "IDR", "ILS", "INR", "JPY", "KRW", "LTL", "LVL", "MOP", "MXN", "MYR", "NOK", "NZD", "PLN", "ROL", "RUB", "RUR",
    "SEK", "SGD", "SKK", "THB", "TRY", "TWD", "USD", "ZAR"
  ))
)

# SAS file encoding of a code or a name, as list(code, name)
sas_write_encoding <- function(encoding) {
  codes <- c(20L, 62L, setdiff(0:255, c(20L, 62L)))
  known <- vapply(codes, sas_encoding, "")
  codes <- codes[nzchar(known)]
  known <- known[nzchar(known)]

  if (length(encoding) != 1 || is.na(encoding)) stop("encoding must be a single code or name")
  if (is.numeric(encoding)) {
    pos <- match(encoding, codes)
  } else {
    pos <- match(tolower(encoding), tolower(known))
    if (is.na(pos)) {
      # aliases such as latin1, cp1250 or utf8: names without separators and
      # the prefix x-, latin numbers and code pages as windows or IBM names
      plain <- function(x) {
        x <- tolower(x)
        x <- ifelse(startsWith(x, "x-"), substring(x, 3), x)
        for (sep in c("-", "_", " ")) x <- gsub(sep, "", x, fixed = TRUE)
        x
      }
      latin <- c(latin1 = "iso88591", latin2 = "iso88592", latin3 = "iso88593", latin4 = "iso88594",
                 latin5 = "iso88599", latin7 = "iso885913", latin9 = "iso885915")
      wanted <- plain(encoding)
      if (wanted %in% names(latin)) wanted <- latin[[wanted]]
      if (startsWith(wanted, "cp")) wanted <- paste0(c("windows", "ibm"), substring(wanted, 3))
      pos <- match(wanted, plain(known))
      pos <- pos[!is.na(pos)][1]
      if (is.na(pos) && requireNamespace("stringi", quietly = TRUE)) {
        icu <- function(x) tryCatch(stringi::stri_enc_info(x)$Name.ICU, error = function(e) NA_character_)
        pos <- match(icu(encoding), vapply(known, icu, ""), incomparables = NA)
      }
    }
  }
  if (is.na(pos)) stop("unknown encoding: ", encoding)

  # header and metadata need ASCII, EBCDIC and encodings using escape sequences are not
  name <- known[pos]
  if (!recode_supported(name) && !requireNamespace("stringi", quietly = TRUE))
    stop("writing ", name, " requires the package stringi")
  ascii <- rawToChar(as.raw(32:126))
  compatible <- !grepl("2022", name, fixed = TRUE) && tryCatch(
    identical(charToRaw(to_sas_encoding(ascii, name)), charToRaw(ascii)),
    error = function(e) FALSE
  )
  if (!compatible) stop("writing is not supported for the encoding ", name)

  list(code = codes[pos], name = name)
}

# strings converted from the encoding to UTF-8. Encodings readsas does not
# convert require stringi
to_utf8 <- function(x, encoding) {
  # as stringi does it
  if (is.null(x)) x <- NA_character_
  if (!recode_supported(encoding)) {
    if (!requireNamespace("stringi", quietly = TRUE))
      stop("converting from ", encoding, " requires the package stringi")
    # without a target, stringi converts to the encoding of the session
    return(stringi::stri_encode(x, from = encoding, to = "UTF-8"))
  }

  out <- recode_strings(as.character(x), encoding, TRUE, TRUE)
  if (attr(out, "replaced") > 0)
    warning(attr(out, "replaced"), " strings contained bytes not valid in ", encoding, ", these were replaced")
  attr(out, "replaced") <- NULL
  out
}

# NA for strings which cannot be represented in the encoding
to_sas_encoding <- function(x, to) {
  x <- enc2utf8(x)
  x[!validUTF8(x)] <- NA
  if (to == "UTF-8" || length(x) == 0) return(x)
  if (recode_supported(to)) {
    out <- recode_strings(x, to, FALSE, FALSE)
    attr(out, "replaced") <- NULL
    return(out)
  }
  if (!requireNamespace("stringi", quietly = TRUE))
    stop("converting to ", to, " requires the package stringi")
  out <- suppressWarnings(stringi::stri_encode(x, "UTF-8", to))
  # stringi replaces unknown characters instead of failing
  back <- suppressWarnings(stringi::stri_encode(out, to, "UTF-8"))
  out[which(back != x)] <- NA
  out
}

# shorten to at most size bytes of the encoding without splitting characters, returns UTF-8
shorten_to <- function(x, size, to) {
  x <- enc2utf8(x)
  for (i in which(nchar(to_sas_encoding(x, to), "bytes") > size)) {
    ch <- strsplit(x[i], "")[[1]]
    x[i] <- paste(ch[cumsum(nchar(to_sas_encoding(ch, to), "bytes")) <= size], collapse = "")
  }
  x
}
