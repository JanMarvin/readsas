#ifndef SAS_H
#define SAS_H

#include <RcppCommon.h>

// check for 1.0.8.0
#if RCPP_DEV_VERSION >= 1000800
#include <Rcpp/Light>
#else
#include <Rcpp.h>
#endif

#include <algorithm>
#include <cmath>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <string>
#include <vector>

#include "swap_endian.h"

template <typename T>
inline void writebin(T t, std::fstream& sas, bool swapit)
{
  if (swapit==1){
    T t_s = swap_endian(t);
    sas.write((char*)&t_s, sizeof(t_s));
  } else {
    sas.write((char*)&t, sizeof(t));
  }
}


inline void writestr(std::string val_s, int32_t len, std::fstream& sas)
{

  std::stringstream val_stream;
  val_stream << std::left << std::setw(len) << std::setfill(' ') << val_s;
  std::string val_strl = val_stream.str();

  sas.write(val_strl.c_str(), static_cast<std::streamsize>(val_strl.length()));

}

template <typename T>
T readbin( T t , std::istream& sas, bool swapit)
{
  if (!sas.read ((char*)&t, sizeof(t)))
    Rcpp::stop("the file ends unexpectedly");
  if (swapit==0)
    return(t);
  else
    return(swap_endian(t));
}

template <typename T>
inline std::string readstring(std::string &mystring, T& sas)
{

  if (!sas.read(&mystring[0], static_cast<std::streamsize>(mystring.size())))
    Rcpp::stop("the file ends unexpectedly");

  return(mystring);
}

// PAGE_OFFSET_TABLE
struct PO_Tab {
  uint64_t SH_OFF = 0;
  uint64_t SH_LEN = 0;
  uint8_t COMPRESSION = 0;
  uint8_t SH_TYPE = 0;
};

// COLUMN_NAME_POINTER
struct CN_Poi {
  int16_t CN_IDX = 0;
  int16_t CN_OFF = 0;
  int16_t CN_LEN = 0;
  uint8_t sort   = 0;
};

struct CN_Att {
  int64_t CN_OFF  = 0;
  int32_t CN_WID  = 0;
  int16_t NM_FLAG = 0;
  int8_t  CN_TYP  = 0;
  int8_t  UNK8    = 0;
};


struct SCV {
  int64_t SIG = 0;
  int64_t FIRST = 0;
  int16_t F_POS = 0;
  int64_t LAST = 0;
  int16_t L_POS = 0;
};

struct idxofflen {
  int16_t IDX = 0;
  int16_t OFF = 0;
  int16_t LEN = 0;
};

// an integrity constraint, or a foreign key of another data set referring to the
// primary key (referential)
struct integrity {
  std::string type;
  idxofflen name, message, key, lib, member, path;
  std::vector<uint16_t> cols;
  uint16_t on_delete = 0, on_update = 0;
  bool user_message = false;
};


template <typename T>
inline std::string int_to_hex (T val) {
  std::stringstream stream;
  stream << std::hex << val;
  std::string res( stream.str() );
  return (res);
}

// For the debug output: a SAS datetime, seconds since 1960-01-01, as text. The date
// follows from the days with the civil calendar algorithm described by Howard Hinnant
inline std::string sas_datetime(double secs) {
  if (!std::isfinite(secs) || std::fabs(secs) > 1e14)
    return tfm::format("%g", secs);
  double const day = std::floor(secs / 86400.0);
  int64_t const sod = static_cast<int64_t>(secs - day * 86400.0);
  // days since 0000-03-01, 1960-01-01 is day 715815
  int64_t const days = static_cast<int64_t>(day) + 715815;
  int64_t const era = (days >= 0 ? days : days - 146096) / 146097;
  int64_t const doe = days - era * 146097;
  int64_t const yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
  int64_t const doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
  int64_t const mp = (5 * doy + 2) / 153;
  int64_t const d = doy - (153 * mp + 2) / 5 + 1;
  int64_t const m = mp < 10 ? mp + 3 : mp - 9;
  int64_t const y = yoe + era * 400 + (m <= 2 ? 1 : 0);
  return tfm::format("%04d-%02d-%02d %02d:%02d:%02d", y, m, d, sod / 3600, sod / 60 % 60, sod % 60);
}

// For the debug output: bytes as hex, e.g. "c2 ea 81 60"
inline std::string hex_bytes(const std::string& bytes) {
  std::string out;
  for (size_t i = 0; i < bytes.size(); ++i)
    out += tfm::format(i ? " %02x" : "%02x", static_cast<unsigned int>(static_cast<unsigned char>(bytes[i])));
  return out;
}

// For the debug output: a string with control bytes, e.g. nul, written as \xNN
inline std::string printable(const std::string& x) {
  std::string out;
  for (size_t i = 0; i < x.size(); ++i) {
    unsigned char const c = static_cast<unsigned char>(x[i]);
    if (c < 0x20 || c == 0x7f)
      out += tfm::format("\\x%02x", static_cast<unsigned int>(c));
    else
      out += x[i];
  }
  return out;
}

// For the debug output: a format as written in SAS, e.g. BEST12. or DATETIME22.3
inline std::string format_text(const std::string& name, int64_t width, int64_t decimals) {
  if (name.empty() && width == 0 && decimals == 0) return std::string();
  return printable(name) + (width > 0 ? std::to_string(width) : "") + "." +
    (decimals > 0 ? std::to_string(decimals) : "");
}

// column list: the upper case name in blocks of 4 bytes combined with xor. SAS
// upper cases other letters too. This is done for ASCII and, in UTF-8, for the
// letters U+00C0 to U+00FF. Returns false for names with any other character
inline bool name_hash(std::string const &name, bool utf8, bool big_endian, uint32_t &hash) {
  std::string upper = name;
  for (size_t b = 0; b < upper.size(); ++b) {
    unsigned char const c = static_cast<unsigned char>(upper[b]);
    if (c >= 'a' && c <= 'z') {
      upper[b] = static_cast<char>(c - 'a' + 'A');
    } else if (c >= 128) {
      if (!utf8 || c != 0xC3 || b + 1 == upper.size()) return false;
      unsigned char const d = static_cast<unsigned char>(upper[++b]);
      if (d == 0xBF) {  // y with diaeresis, its upper case is U+0178
        upper[b - 1] = static_cast<char>(0xC5);
        upper[b] = static_cast<char>(0xB8);
      } else if (d >= 0xA0 && d != 0xB7) {  // 0xB7 is the division sign
        upper[b] = static_cast<char>(d - 0x20);
      }
    }
  }
  // the name is read as 4 byte words in the byte order of the file
  hash = 0;
  for (size_t b = 0; b < upper.size(); ++b)
    hash ^= static_cast<uint32_t>(static_cast<unsigned char>(upper[b])) << (8 * (big_endian ? 3 - b % 4 : b % 4));
  return true;
}

inline std::string SASEncoding(uint8_t encval) {

  std::string enc = "";

  switch(encval)
  {
  case 70:
    enc = "x-MacArabic";
    break;
  case 245:
    enc = "x-MacCroatian";
    break;
  case 246:
    enc = "x-MacCyrillic";
    break;
  case 72:
    enc = "x-MacGreek";
    break;
  case 71:
    enc = "x-MacHebrew";
    break;
  case 163:
    enc = "x-MacIceland";
    break;
  case 34:
    enc = "ISO-8859-6";
    break;
  case 69:
    enc = "x-MacRoman";
    break;
  case 247:
    enc = "x-MacRomania";
    break;
  case 73:
    enc = "x-MacThai";
    break;
  case 75:
    enc = "x-MacTurkish";
    break;
  case 76:
    enc = "x-MacUkraine";
    break;
  case 123:
    enc = "Big5";
    break;
  case 33:
    enc = "ISO-8859-5";
    break;
  case 78:
    enc = "IBM037";
    break;
  case 95:
    enc = "x-IBM1025";
    break;
  case 207:
    enc = "x-IBM1097";
    break;
  case 98:
    enc = "x-IBM1112";
    break;
  case 99:
    enc = "x-IBM1122";
    break;
  case 183:
    enc = "IBM01140";
    break;
  case 184:
    enc = "IBM01141";
    break;
  case 185:
    enc = "IBM01142";
    break;
  case 186:
    enc = "IBM01143";
    break;
  case 187:
    enc = "IBM01144";
    break;
  case 188:
    enc = "IBM01145";
    break;
  case 189:
    enc = "IBM01146";
    break;
  case 190:
    enc = "IBM01147";
    break;
  case 191:
    enc = "IBM01148";
    break;
  case 211:
    enc = "IBM01149";
    break;
  case 87:
    enc = "IBM424";
    break;
  case 88:
    enc = "IBM500";
    break;
  case 89:
    enc = "IBM-Thai";
    break;
  case 90:
    enc = "IBM870";
    break;
  case 91:
    enc = "x-IBM875";
    break;
  case 125:
    enc = "GBK";
    break;
  case 134:
    enc = "EUC-JP";
    break;
  case 140:
    enc = "EUC-KR";
    break;
  case 119:
    enc = "x-EUC-TW";
    break;
  case 205:
    enc = "GB18030";
    break;
  case 35:
    enc = "ISO-8859-7";
    break;
  case 36:
    enc = "ISO-8859-8";
    break;
  case 128:
    enc = "x-IBM1381";
    break;
  case 130:
    enc = "x-IBM930";
    break;
  case 139:
    enc = "x-IBM933";
    break;
  case 124:
    enc = "x-IBM935";
    break;
  case 117:
    enc = "x-IBM937";
    break;
  case 129:
    enc = "x-IBM939";
    break;
  case 137:
    enc = "x-IBM942";
    break;
  case 142:
    enc = "x-IBM949";
    break;
  case 172:
    enc = "x-ISO2022-CN-CNS";
    break;
  case 169:
    enc = "x-ISO2022-CN-GB";
    break;
  case 167:
    enc = "ISO-2022-JP";
    break;
  case 168:
    enc = "ISO-2022-KR";
    break;
  case 29:
    enc = "ISO-8859-1";
    break;
  case 30:
    enc = "ISO-8859-2";
    break;
  case 31:
    enc = "ISO-8859-3";
    break;
  case 32:
    enc = "ISO-8859-4";
    break;
  case 37:
    enc = "ISO-8859-9";
    break;
  case 242:
    enc = "ISO-8859-13";
    break;
  case 40:
    enc = "ISO-8859-15";
    break;
  case 136:
    enc = "x-windows-iso2022jp";
    break;
  case 126:
    enc = "windows-936";
    break;
  case 141:
    enc = "x-windows-949";
    break;
  case 118:
    enc = "x-windows-950";
    break;
  case 173:
    enc = "IBM037";
    break;
  case 108:
    enc = "x-IBM1025";
    break;
  case 109:
    enc = "IBM1026";
    break;
  case 110:
    enc = "IBM1047";
    break;
  case 208:
    enc = "x-IBM1097";
    break;
  case 111:
    enc = "x-IBM1112";
    break;
  case 112:
    enc = "x-IBM1122";
    break;
  case 192:
    enc = "IBM01140";
    break;
  case 193:
    enc = "IBM01141";
    break;
  case 194:
    enc = "IBM01142";
    break;
  case 195:
    enc = "IBM01143";
    break;
  case 196:
    enc = "IBM01144";
    break;
  case 197:
    enc = "IBM01145";
    break;
  case 198:
    enc = "IBM01146";
    break;
  case 199:
    enc = "IBM01147";
    break;
  case 200:
    enc = "IBM01148";
    break;
  case 212:
    enc = "IBM01149";
    break;
  case 102:
    enc = "IBM424";
    break;
  case 103:
    enc = "IBM-Thai";
    break;
  case 104:
    enc = "IBM870";
    break;
  case 105:
    enc = "x-IBM875";
    break;
  case 234:
    enc = "x-IBM930";
    break;
  case 235:
    enc = "x-IBM933";
    break;
  case 236:
    enc = "x-IBM935";
    break;
  case 237:
    enc = "x-IBM937";
    break;
  case 238:
    enc = "x-IBM939";
    break;
  case 43:
    enc = "IBM437";
    break;
  case 44:
    enc = "IBM850";
    break;
  case 45:
    enc = "IBM852";
    break;
  case 58:
    enc = "IBM857";
    break;
  case 46:
    enc = "IBM00858";
    break;
  case 47:
    enc = "IBM862";
    break;
  case 51:
    enc = "IBM866";
    break;
  case 138:
    enc = "Shift_JIS";
    break;
  case 248:
    enc = "Shift_JIS";
    break;
  case 39:
    enc = "x-iso-8859-11";
    break;
  case 28:
    enc = "US-ASCII";
    break;
  case 20:
    enc = "UTF-8";
    break;
  case 66:
    enc = "windows-1256";
    break;
  case 67:
    enc = "windows-1257";
    break;
  case 61:
    enc = "windows-1251";
    break;
  case 63:
    enc = "windows-1253";
    break;
  case 65:
    enc = "windows-1255";
    break;
  case 62:
    enc = "windows-1252";
    break;
  case 60:
    enc = "windows-1250";
    break;
  case 64:
    enc = "windows-1254";
    break;
  case 68:
    enc = "windows-1258";
    break;
  }

  return enc;
}

inline bool any_keepr(const Rcpp::IntegerVector& rvec, int64_t idx) {
  return std::binary_search(rvec.begin(), rvec.end(), idx);
}

inline double check_na(double value, bool convert, bool windows) {
  uint64_t bits;
  std::memcpy(&bits, &value, sizeof(bits));

  // https://documentation.sas.com/doc/en/imlug/15.2/imlug_r_sect019.htm
  // a SAS missing has the sign, the exponent and the first four bits of the mantissa
  // set, the next byte is the tag of the missing value. Files of Windows store the
  // complement of the character as tag
  if (convert && (bits >> 48) == 0xffff) {
    uint32_t const tag = static_cast<uint32_t>((bits >> 40) & 0xff);
    if (tag == (windows ? 0xb6U : 0xf5U)) return R_PosInf; // .I
    if (tag == (windows ? 0xb2U : 0xf1U)) return R_NegInf; // .M
  }

  // all other missing values are NA
  return NA_REAL;
}

// 0 is `.`, 1 to 26 are `.A` to `.Z` and 27 is `._`. Linux numbers them, `.` is
// 0xfe, `.A` to `.Z` are 0xfd to 0xe4, `._` is 0xff. Windows stores the complement
// of the character, `.` is 0xd1, `.A` to `.Z` are 0xbe to 0xa5, `._` is 0xd2
inline int missing_type(double value, bool windows) {
  uint64_t bits;
  std::memcpy(&bits, &value, sizeof(bits));
  uint32_t const tag = static_cast<uint32_t>((bits >> 40) & 0xff);
  if (windows) {
    if (tag == 0xd2) return 27;
    if (tag <= 0xbe && tag >= 0xa5) return static_cast<int>(0xbe - tag) + 1;
    return 0;
  }
  if (tag == 0xff) return 27;
  if (tag <= 0xfd && tag >= 0xe4) return static_cast<int>(0xfd - tag) + 1;
  return 0;
}

void writesasndx(const char *filePath, std::string header, std::string const &rows, size_t rowlength,
                 std::vector<std::vector<uint32_t>> const &columns, std::vector<uint64_t> const &offsets,
                 Rcpp::IntegerVector widths, Rcpp::IntegerVector types, std::vector<uint32_t> const &page,
                 std::vector<uint32_t> const &record, uint32_t mask, uint64_t update_cycle, bool windows);

#endif
