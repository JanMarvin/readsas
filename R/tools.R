#' Construct File Path
#'
#' @param path path to dta file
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
    return("File does not exist.")
  }

  filepath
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
