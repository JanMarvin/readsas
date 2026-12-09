# SAS has no 29 February in the years 4000 and 8000. The days since 1960-01-01 of
# 1 March 4000 and 1 March 8000 in SAS, from there on SAS counts one day less than R
sas_leap_days <- c(745154, 2206123)

# formats of dates, datetimes and times
language_prefixes <- c(
  "afr", "cat", "cro", "csy", "dan", "des", "deu", "eng", "esp", "eur", "fin",
  "fra", "frs", "hun", "ita", "mac", "nld", "nor", "pol", "ptg", "rus", "slo",
  "sve"
)

date_formats <- c(
  "b8601da", "e8601da", "date", "day", "ddmmyy", "ddmmyyb", "ddmmyyc",
  "ddmmyyd", "ddmmyyn", "ddmmyyp", "ddmmyys",
  "weekdate", "weekdatx", "weekday", "downame",
  "worddate", "worddatx", "julday", "julian", "nengo", "pdjulg", "pdjuli",
  "yymm", "yymmc", "yymmd", "yymmn", "yymmp", "yymms", "yymmdd",
  "yymmddb", "yymmddc", "yymmddd", "yymmddn", "yymmddp", "yymmdds",
  "yymon", "yyq", "yyqc", "yyqd", "yyqp", "yyqs", "yyqn", "yyqr",
  "yyqrc", "yyqrd", "yyqrp", "yyqrs", "yyqrn", "yyqz", "year",
  "mmddyy", "mmddyyb", "mmddyyc", "mmddyyd", "mmddyyn", "mmddyyp",
  "mmddyys", "mmyy", "mmyyc", "mmyyd", "mmyyn", "mmyyp", "mmyys",
  "monname", "month", "monyy", "qtr", "qtrr", "minguo", "is8601da",
  "nldate", "nldatecp", "nldatel", "nldatem", "nldatemd", "nldatemdl",
  "nldatemdm", "nldatemds", "nldatemn", "nldates", "nldatew", "nldatewn",
  "nldateym", "nldateyml", "nldateymm", "nldateyms", "nldateyq", "nldateyql",
  "nldateyqm", "nldateyqs", "nldateyr", "nldateyw",
  "weeku", "weekv", "weekw", "yyweeku", "yyweekv", "yyweekw",
  paste0(rep(language_prefixes, each = 8), c(
    "dfdd", "dfde", "dfdn", "dfdwn", "dfmn", "dfmy", "dfwdx", "dfwkx"
  ))
)

datetime_formats <- c(
  "e8601dn", "e8601dt", "e8601dx", "e8601dz", "e8601lx", "b8601dn",
  "b8601dt", "b8601dx", "b8601dz", "b8601lx", "dateampm", "datetime",
  "dtdate", "dtmonyy", "dtwkdatx", "dtyear", "mdyampm", "is8601dn",
  "is8601dt", "is8601dz", "dtweekv", "dtyyqc", "nldatm",
  "nldatmap", "nldatmcp", "nldatmdt", "nldatml", "nldatmm", "nldatmmd",
  "nldatmmdl", "nldatmmdm", "nldatmmds", "nldatmmn", "nldatms", "nldatmtm",
  "nldatmtz", "nldatmw", "nldatmwn", "nldatmwz", "nldatmym", "nldatmyml",
  "nldatmymm", "nldatmyms", "nldatmyq", "nldatmyql", "nldatmyqm",
  "nldatmyqs", "nldatmyr", "nldatmyw", "nldatmz",
  paste0(language_prefixes, "dfdt")
)

time_formats <- c(
  "time", "timeampm", "tod", "hhmm", "hour", "mmss", "systime",
  "b8601tm", "b8601tx", "b8601tz", "b8601lz", "e8601tm", "e8601tx",
  "e8601tz", "e8601lz", "is8601tm", "is8601tz", "is8601lz", "nltime",
  "nltimap"
)
