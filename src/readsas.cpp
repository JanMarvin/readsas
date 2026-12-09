/*
 * Copyright (C) 2019, 2022-2026 Jan Marvin Garbuszus
 *
 * This program is free software; you can redistribute it and/or modify it
 * under the terms of the GNU General Public License as published by the
 * Free Software Foundation; either version 2 of the License, or (at your
 * option) any later version.
 *
 * This program is distributed in the hope that it will be useful, but WITHOUT
 * ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
 * FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for
 * more details.
 *
 * You should have received a copy of the GNU General Public License along
 * with this program. If not, see <http://www.gnu.org/licenses/>.
 */

#include <cmath>
#include <cstdio>
#include <stdint.h>
#include <string>
#include <fstream>
#include <sstream>
#include <unordered_set>
#include <algorithm>
#include <numeric>

#include "sas.h"
#include "recode.h"
#include "uncompress.h"

// bytes a column occupies in a row
static uint64_t column_bytes(int32_t wid, int32_t typ) {
  bool const used = wid > 0 && ((typ == 1 && wid <= 8) || typ == 2);
  return used ? static_cast<uint64_t>(wid) : 0;
}

// a selected column: its bytes in a row and the vector receiving them
struct Target {
  size_t pos = 0;
  size_t len = 0;
  R_xlen_t col = 0;
  double* numbers = nullptr; // numeric columns
  int* missing = nullptr;    // type of the missing values of numeric columns, if requested
  bool windows = false;      // the missing values have the tags of Windows
  SEXP strings = R_NilValue; // character columns
};

// a row of the file: its bytes in the file and whether they are compressed
struct RowRef {
  uint64_t off = 0;
  uint32_t len = 0;
  bool compressed = false;
};

// copy a numeric column of a single row into row i of the data frame
static void parse_number(const char* row, Target const& target, R_xlen_t i,
                         bool swapit, bool convert, bool debug) {

  size_t const len = target.len;
  double val_d = 0.0;

  if (len == sizeof(double)) {
    std::memcpy(&val_d, &row[target.pos], sizeof(val_d));
    if (swapit) val_d = swap_endian(val_d);
  } else {
    // truncated doubles keep the most significant bytes
    unsigned char bytes[sizeof(double)] = {0};
    for (size_t b = 0; b < len; ++b)
      bytes[swapit ? 7 - b : 8 - len + b] = static_cast<unsigned char>(row[target.pos + b]);
    std::memcpy(&val_d, bytes, sizeof(val_d));
  }

  // #nocov start
  if (debug && i == 0)
    Rcpp::Rcout << val_d << std::endl;
  // #nocov end

  if (std::isnan(val_d)) {
    target.numbers[i] = check_na(val_d, convert, target.windows);
    if (target.missing != nullptr && std::isnan(target.numbers[i]))
      target.missing[i] = missing_type(val_d, target.windows);
  } else {
    target.numbers[i] = val_d;
  }
}

// copy a numeric column of count rows into the data frame, starting at row i.
// The rows follow each other at a distance of width bytes
static void parse_numbers(const char* rows, size_t width, size_t count, Target const& target,
                          R_xlen_t i, bool swapit, bool convert, bool debug) {

  double* const numbers = target.numbers;
  const char* row = rows + target.pos;

  if (target.len == sizeof(double) && !swapit && !debug) {
    for (size_t r = 0; r < count; ++r, row += width) {
      double val_d = 0.0;
      std::memcpy(&val_d, row, sizeof(val_d));
      R_xlen_t const k = i + static_cast<R_xlen_t>(r);
      if (std::isnan(val_d)) {
        numbers[k] = check_na(val_d, convert, target.windows);
        if (target.missing != nullptr && std::isnan(numbers[k])) target.missing[k] = missing_type(val_d, target.windows);
      } else {
        numbers[k] = val_d;
      }
    }
    return;
  }

  // truncated doubles keep the most significant bytes. Copies of a fixed size are
  // inlined, a copy of a variable size is a function call for every value
  if (target.len >= 3 && target.len < sizeof(double) && !swapit && !debug) {
    size_t const len = target.len;
    for (size_t r = 0; r < count; ++r, row += width) {
      unsigned char bytes[sizeof(double)] = {0};
      switch (len) {
      case 3: std::memcpy(bytes + 5, row, 3); break;
      case 4: std::memcpy(bytes + 4, row, 4); break;
      case 5: std::memcpy(bytes + 3, row, 5); break;
      case 6: std::memcpy(bytes + 2, row, 6); break;
      default: std::memcpy(bytes + 1, row, 7); break;
      }
      double val_d = 0.0;
      std::memcpy(&val_d, bytes, sizeof(val_d));
      R_xlen_t const k = i + static_cast<R_xlen_t>(r);
      if (std::isnan(val_d)) {
        numbers[k] = check_na(val_d, convert, target.windows);
        if (target.missing != nullptr && std::isnan(numbers[k])) target.missing[k] = missing_type(val_d, target.windows);
      } else {
        numbers[k] = val_d;
      }
    }
    return;
  }

  for (size_t r = 0; r < count; ++r)
    parse_number(rows + r * width, target, i + static_cast<R_xlen_t>(r), swapit, convert, debug);
}

// copy the selected columns of a single row into row i of the data frame
static void parse_row(const char* row, const std::vector<Target>& targets, R_xlen_t i,
                      std::vector<int>& non_ascii, bool empty_to_na, bool debug,
                      Recoder const& rec, std::string& converted, R_xlen_t& replaced) {

  for (Target const& target : targets) {

    size_t const len = target.len;

    const char* const start = row + target.pos;
    size_t used = len;
    while (used > 0 && start[used - 1] == ' ') --used;
    // #nocov start
    if (debug && i == 0)
      Rcpp::Rcout << std::string(start, used) << std::endl;
    // #nocov end

    SEXP const vec = target.strings;
    if (empty_to_na && used == 0) {
      SET_STRING_ELT(vec, i, NA_STRING);
      continue;
    }
    // a string ends at the first nul
    const void* const nul = std::memchr(start, '\0', used);
    if (nul != nullptr) used = static_cast<size_t>(static_cast<const char*>(nul) - start);

    // columns without any such byte are not recoded
    unsigned char bits = 0;
    for (size_t b = 0; b < used; ++b)
      bits = static_cast<unsigned char>(bits | static_cast<unsigned char>(start[b]));
    if (bits & 0x80)
      non_ascii[static_cast<size_t>(target.col)] = 1;

    // strings are converted to UTF-8 if the encoding is known here
    const char* str = start;
    size_t size = used;
    cetype_t enc = CE_NATIVE;
    if (rec.active() && ((bits & 0x80) || !rec.ascii_kept)) {
      if (!to_utf8(start, used, rec, converted)) ++replaced;
      str = converted.data();
      size = converted.size();
      enc = CE_UTF8;
    }

    // equal values often follow each other, this spares the lookup in the string cache
    SEXP const last = i > 0 ? STRING_ELT(vec, i - 1) : R_BlankString;
    if (static_cast<size_t>(LENGTH(last)) == size && last != NA_STRING && std::memcmp(CHAR(last), str, size) == 0) {
      SET_STRING_ELT(vec, i, last);
    } else {
      SET_STRING_ELT(vec, i, Rf_mkCharLenCE(str, static_cast<int>(size), enc));
    }
  }
}

// [[Rcpp::export]]
std::string sas_encoding(uint8_t encval) {
  return SASEncoding(encval);
}

// whether strings of the encoding are converted without stringi
// [[Rcpp::export]]
bool recode_supported(std::string encoding) {
  return make_recoder(encoding).active();
}

/* Converts strings to UTF-8 from the encoding or from UTF-8 into it. Strings
 * with characters missing in the encoding are NA, unless substitute replaces
 * these. The attribute replaced counts the strings with replaced bytes.
 */
// [[Rcpp::export]]
Rcpp::CharacterVector recode_strings(Rcpp::CharacterVector x, std::string encoding,
                                     bool into_utf8, bool substitute) {

  Recoder rec = make_recoder(encoding);
  if (!rec.active())
    Rcpp::stop("cannot convert %s", encoding);

  // like stringi, latin1 is marked as such, other encodings as bytes
  cetype_t target = CE_UTF8;
  if (!into_utf8 && !rec.utf8)
    target = encoding == "ISO-8859-1" ? CE_LATIN1 : CE_BYTES;

  R_xlen_t const n = x.size();
  Rcpp::CharacterVector out(n);
  std::string buf;
  int32_t replaced = 0;

  for (R_xlen_t i = 0; i < n; ++i) {

    SEXP const s = STRING_ELT(x, i);
    if (s == NA_STRING) {
      SET_STRING_ELT(out, i, NA_STRING);
      continue;
    }

    const char* const c = CHAR(s);
    size_t const len = static_cast<size_t>(LENGTH(s));
    unsigned char bits = 0;
    for (size_t b = 0; b < len; ++b)
      bits = static_cast<unsigned char>(bits | static_cast<unsigned char>(c[b]));

    if (!(bits & 0x80) && rec.ascii_kept) {
      SET_STRING_ELT(out, i, Rf_mkCharLen(c, static_cast<int>(len)));
      continue;
    }

    bool const ok = into_utf8 ? to_utf8(c, len, rec, buf) : from_utf8(c, len, rec, buf, substitute);
    if (!ok && !into_utf8 && !substitute) {
      SET_STRING_ELT(out, i, NA_STRING);
      continue;
    }
    if (!ok) ++replaced;

    SET_STRING_ELT(out, i, Rf_mkCharLenCE(buf.data(), static_cast<int>(buf.size()), target));
  }

  out.attr("replaced") = replaced;
  return out;
}

//' Reads SAS data files
//'
//' @param filePath The full systempath to the sas7bdat file you want to import.
//' @param debug print debug information
//' @param selectrows_ integer vector of selected rows
//' @param selectcols_ character vector of selected columns
//' @param empty_to_na logical convert '' to NA_character_
//' @param convert logical convert missings `.I` and `.M` to Inf and -Inf
//' @param rids sorted record references of an index (page * 65536 + record)
//' @param recode convert strings to UTF-8, if the encoding is known here
//' @param keep_missing keep the type of the missing values in the attribute
//' mtype
//' @import Rcpp
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
Rcpp::List readsas(const char * filePath,
                   const bool debug,
                   Rcpp::Nullable<Rcpp::IntegerVector> selectrows_,
                   Rcpp::Nullable<Rcpp::CharacterVector> selectcols_,
                   const bool empty_to_na,
                   const bool convert,
                   Rcpp::NumericVector rids,
                   bool recode = false,
                   bool keep_missing = false)
{

  std::ifstream sas(filePath, std::ios::in | std::ios::binary | std::ios::ate);
  if (!sas)
    Rcpp::stop("could not open the file");

  std::streampos sas_size = sas.tellg();

  sas.seekg(0, std::ios_base::beg);

  int compr = 0;

  bool hasattributes = 0, hasproc = 1, swapit = 0, c5first = 0;
  int8_t  unk8  = 0;
  int8_t U64_CHECKER = 0;
  int8_t ALIGN_2_VALUE = 0;
  int8_t ENDIANNESS = 0;
  int16_t unk16 = 0;
  int32_t unk32 = 0;
  int64_t unk64 = 0;
  double unkdub = 0;

  int8_t u64 = 0;
  uint8_t encoding = 0;
  uint8_t mixpad = 0;
  int16_t swlen = 0, proclen = 0, comprlen = 0, textoff = 0, todata = 0,
    addtextoff = 0,
    fmt32 = 0, fmt322 = 0, ifmt32 = 0, ifmt322 = 0;
  int16_t PAGE_TYPE = 0;
  uint16_t BLOCK_COUNT = 0, SUBHEADER_COUNT = 0;

  uint32_t pageseqnum32 = 0;

  double created = 0, created2 = 0;   // 8
  double modified = 0, modified2 = 0; // 16

  std::string compression = "";
  std::string compstr = "";
  std::string proc = "";
  std::string enc = "";
  std::string sw = "";
  std::string sasfile  (8, '\0');
  std::string filetype (8, '\0');
  std::string sasrel   (8, '\0');
  std::string sasserv  (16, '\0');
  std::string osver    (16, '\0');
  std::string osmaker  (16, '\0');
  std::string osname   (16, '\0');
  std::string dataset  (64, '\0');

  std::vector<CN_Poi> cnpois;
  std::vector<idxofflen> fmt;
  std::vector<idxofflen> ifmt;
  std::vector<idxofflen> lbl;
  std::vector<idxofflen> unk;

  std::vector<int32_t> fmt_width, fmt_decim, ifmt_width, ifmt_decim;
  std::vector<int32_t> vartyps;
  std::vector<int32_t> colwidth;
  std::vector<int64_t> coloffset;
  std::vector<int16_t> page_type;
  std::vector<int16_t> cnidx;
  std::vector<int16_t> cnoff;
  std::vector<int16_t> cnlen;
  std::vector<int16_t> cnzer;
  std::vector<int16_t> hash_table;

  std::vector<std::string> labels;
  std::vector<std::string> formats;
  std::vector<std::string> varnames; // (k)

  // the strings of the variables of sequential files
  std::vector<std::string> seq_names, seq_formats, seq_informats, seq_labels, seq_indexnames;

  // read 2* 4*4 = 32
  // 0 - 31: Magic Number
  int32_t mn1 = 0, mn2 = 0, mn3 = 0, mn4 = 0;
  int32_t mn5 = 0, mn6 = 0, mn7 = 0, mn8 = 0;

  mn1 = readbin(mn1, sas, 0);
  mn2 = readbin(mn2, sas, 0);
  mn3 = readbin(mn3, sas, 0);
  mn4 = readbin(mn4, sas, 0);
  mn5 = readbin(mn5, sas, 0);
  mn6 = readbin(mn6, sas, 0);
  mn7 = readbin(mn7, sas, 0);
  mn8 = readbin(mn8, sas, 0);

  // #nocov start
  if (debug)
    Rprintf("Magicnumber: %d, %d, %d, %d, %d, %d, %d, %d  \n",
            mn1, mn2, mn3, mn4, mn5, mn6, mn7, mn8);
  // #nocov end

  // byte 15 of the magic number is 0x70 in files of the sequential (tape) engine
  unsigned char magic4[sizeof(mn4)];
  std::memcpy(magic4, &mn4, sizeof(mn4));
  if (magic4[0] != 0xc2 || magic4[1] != 0xea || magic4[2] != 0x81)
    Rcpp::stop("not a SAS data set");
  bool const sequential = magic4[3] == 0x70;
  // End Magicnumber

  /*
   * Most likely the following blocks of 4 are handled as fixed values. eg as
   *  int32 with a specific meaning.
   *
   */

  if (debug) Rcpp::Rcout << sas.tellg() << std::endl;

  if (debug) Rcpp::Rcout << " ---- block ---- " << sas.tellg()  << std::endl;
  // byte 32 is '3' for 8 byte integers, byte 35 is '3' for 4 bytes of padding
  /* begin block of 4 ----------------------------------------------------- */
  U64_CHECKER = readbin(U64_CHECKER, sas, 0); // 51 or 34
  if (U64_CHECKER == 51) u64 = 4;// 51 is b'3'
  if (debug) Rprintf("U64_CHECKER: %d \n", U64_CHECKER);

  unk8 = readbin(unk8, sas, 0);
  if (debug) Rprintf("%d\n", unk8);
  unk8 = readbin(unk8, sas, 0);
  if (debug) Rprintf("%d\n", unk8);
  int8_t ALIGN_CHECKER = 0;
  ALIGN_CHECKER = readbin(ALIGN_CHECKER, sas, 0);
  if (ALIGN_CHECKER == 51) ALIGN_2_VALUE = 4;
  if (debug) Rprintf("ALIGN_CHECKER: %d \n", ALIGN_CHECKER);
  // end block of 4

  if (debug) Rcpp::Rcout << " ---- block ---- " << sas.tellg()  << std::endl;
  /* begin block of 4 ----------------------------------------------------- */
  // byte 36 is '3' if the structures of sequential files are aligned to 8 bytes
  int8_t ALIGN_CHECKER3 = 0;
  ALIGN_CHECKER3 = readbin(ALIGN_CHECKER3, sas, 0);
  if (debug) Rprintf("ALIGN_CHECKER3: %d\n", ALIGN_CHECKER3);
  ENDIANNESS = readbin(ENDIANNESS, sas, 0);
  if (debug) Rprintf("ENDIANNESS: %d \n", ENDIANNESS);
  if (ENDIANNESS == 0) swapit = 1;
  // if (ENDIANNESS < 1) Rcpp::stop("Endiannes < 1 found");
  // floating point format: 2 IEEE, 1 IBM mainframe, 4 VAX
  unk8 = readbin(unk8, sas, swapit);
  if (debug) Rprintf("%d\n", unk8);
  if (unk8 == 1 || unk8 == 4)
    Rcpp::stop("numbers of IBM mainframe and VAX files are not supported");
  // (1) 49 Unix (2) 50 Win
  uint8_t PLATFORM = 0;
  PLATFORM = readbin(PLATFORM, sas, swapit);
  if (debug) Rprintf("PLATFORM: %d \n", PLATFORM);
  // end block of 4

  if (debug) Rcpp::Rcout << " ---- block ---- " << sas.tellg()  << std::endl;
  /* begin block of 4 ----------------------------------------------------- */
  unk8 = readbin(unk8, sas, swapit); // 1|4
  if (debug) Rprintf("%d\n", unk8);
  unk8 = readbin(unk8, sas, swapit); // 0
  if (debug) Rprintf("%d\n", unk8);
  unk8 = readbin(unk8, sas, swapit); // 0
  if (debug) Rprintf("%d\n", unk8);
  unk8 = readbin(unk8, sas, swapit); // 0
  if (debug) Rprintf("%d\n", unk8);

  if (debug) Rcpp::Rcout << " ---- block ---- " << sas.tellg()  << std::endl;
  /* begin block of 4 ----------------------------------------------------- */
  unk8 = readbin(unk8, sas, swapit); // 0
  if (debug) Rprintf("%d\n", unk8);
  unk8 = readbin(unk8, sas, swapit); // 0
  if (debug) Rprintf("%d\n", unk8);
  unk8 = readbin(unk8, sas, swapit); // 0
  if (debug) Rprintf("%d\n", unk8);
  unk8 = readbin(unk8, sas, swapit); // byte 47, not used
  if (debug) Rprintf("%d\n", unk8);

  if (debug) Rcpp::Rcout << " ---- block ---- " << sas.tellg()  << std::endl;
  /* begin block of 4 ----------------------------------------------------- */
  unk8 = readbin(unk8, sas, swapit); // 0
  if (debug) Rprintf("%d\n", unk8);
  unk8 = readbin(unk8, sas, swapit); // 0
  if (debug) Rprintf("%d\n", unk8);
  unk8 = readbin(unk8, sas, swapit); // 3
  if (debug) Rprintf("%d\n", unk8);
  unk8 = readbin(unk8, sas, swapit); // 1
  if (debug) Rprintf("%d\n", unk8);

  if (debug) Rcpp::Rcout << " ---- block ---- " << sas.tellg()  << std::endl;
  /* begin block of 4 ----------------------------------------------------- */
  unk8 = readbin(unk8, sas, swapit);
  if (debug) Rprintf("%d\n", unk8);
  unk8 = readbin(unk8, sas, swapit);
  if (debug) Rprintf("%d\n", unk8);
  unk8 = readbin(unk8, sas, swapit);
  if (debug) Rprintf("%d\n", unk8);
  unk8 = readbin(unk8, sas, swapit);
  if (debug) Rprintf("%d\n", unk8);

  int8_t ALIGN_CHECKER2 = 0;

  /* SAS written files repeat the first two blocks here */

  if (debug) Rcpp::Rcout << " ---- block ---- " << sas.tellg()  << std::endl;
  /* begin block of 4 ----------------------------------------------------- */
  unk8 = readbin(unk8, sas, swapit);
  if (debug) Rprintf("U64_CHECKER2 %d\n", unk8);
  unk8 = readbin(unk8, sas, swapit);
  if (debug) Rprintf("%d\n", unk8);
  unk8 = readbin(unk8, sas, swapit);
  if (debug) Rprintf("%d\n", unk8);
  ALIGN_CHECKER2 = readbin(ALIGN_CHECKER2, sas, swapit);
  if (debug) Rprintf("ALIGN_CHECKER2 %d\n", ALIGN_CHECKER2);

  if (debug) Rcpp::Rcout << " ---- block ---- " << sas.tellg()  << std::endl;
  /* begin block of 4 ----------------------------------------------------- */
  unk8 = readbin(unk8, sas, swapit);
  if (debug) Rprintf("%d\n", unk8);
  ENDIANNESS = readbin(ENDIANNESS, sas, swapit);
  if (debug) Rprintf("ENDIANNESS: %d \n", ENDIANNESS);
  unk8 = readbin(unk8, sas, swapit);
  if (debug) Rprintf("unk2 %d\n", unk8);
  unk8 = readbin(unk8, sas, swapit);
  if (debug) Rprintf("Platform2 %d\n", unk8);

  // o64

  if (debug) Rcpp::Rcout << " ---- block ---- " << sas.tellg() << std::endl;
  /* begin block of 4 ----------------------------------------------------- */
  unk8 = readbin(unk8, sas, swapit); // 4
  if (debug) Rprintf("%d\n", unk8);
  unk8 = readbin(unk8, sas, swapit); // 51
  if (debug) Rprintf("%d\n", unk8);
  unk8 = readbin(unk8, sas, swapit); // 1
  if (debug) Rprintf("%d\n", unk8);
  unk8 = readbin(unk8, sas, swapit); // 35
  if (debug) Rprintf("%d\n", unk8);

  if (debug) Rcpp::Rcout << " ---- block ---- " << sas.tellg()  << std::endl;
  /* begin block of 4 ----------------------------------------------------- */
  unk8 = readbin(unk8, sas, swapit);
  if (debug) Rprintf("%d\n", unk8);
  unk8 = readbin(unk8, sas, swapit);
  if (debug) Rprintf("%d\n", unk8);
  encoding = readbin(encoding, sas, swapit); // byte 70: file encoding
  if (debug) Rprintf("%d\n", encoding);
  enc = SASEncoding(encoding);
  unk8 = readbin(unk8, sas, swapit);
  if (debug) Rprintf("%d\n", unk8);

  if (debug) Rcpp::Rcout << " ---- block ---- " << sas.tellg()  << std::endl;
  /* begin block of 4 ----------------------------------------------------- */
  unk8 = readbin(unk8, sas, swapit); // 0
  if (debug) Rprintf("%d\n", unk8);
  unk8 = readbin(unk8, sas, swapit); // byte 73: 32 on Unix, 16 on Windows
  if (debug) Rprintf("%d\n", unk8);
  unk8 = readbin(unk8, sas, swapit); // 3
  if (debug) Rprintf("%d\n", unk8);
  unk8 = readbin(unk8, sas, swapit); // 1
  if (debug) Rprintf("%d\n", unk8);

  // o80
  unk32 = readbin(unk32, sas, swapit); // 0

  unk32 = readbin(unk32, sas, swapit); // 0

  // o84 SAS FILE
  sasfile = readstring(sasfile, sas);
  if (debug) Rcpp::Rcout << sasfile << std::endl;
  // "SAS FILE" in EBCDIC
  if (sasfile == "\xe2\xc1\xe2\x40\xc6\xc9\xd3\xc5")
    Rcpp::stop("EBCDIC encoded files (z/OS) are not supported");

  // o92 dataset name
  dataset = readstring(dataset, sas);
  dataset.erase(dataset.find_last_not_of(' ') + 1);
  if (debug) Rcpp::Rcout << dataset << std::endl;

  // o156 filetype 'DATA    '
  filetype = readstring(filetype, sas);
  filetype.erase(filetype.find_last_not_of(' ') + 1);
  if (debug) Rcpp::Rcout << filetype << std::endl;

  if (ALIGN_2_VALUE == 4) {
    unk32 = readbin(unk32, sas, swapit);
    if (debug) Rcpp::Rcout << unk32 << std::endl;
  }

  created = readbin(created, sas, swapit);
  if (debug) Rcpp::Rcout << created << std::endl;

  modified = readbin(modified, sas, swapit);
  if (debug) Rcpp::Rcout << modified << std::endl;

  created2 = readbin(created2, sas, swapit);
  if (debug) Rcpp::Rcout << created2 << std::endl;

  modified2 = readbin(modified2, sas, swapit);
  if (debug) Rcpp::Rcout << modified2 << std::endl;

  uint32_t headersize = 0;
  headersize = readbin(headersize, sas, swapit);
  if (debug) Rcpp::Rcout << "headersize: " << headersize << std::endl;
  if (headersize == 0) Rcpp::stop("invalid header size");

  uint32_t pagesize = 0;
  pagesize = readbin(pagesize, sas, swapit);
  if (debug) Rcpp::Rcout << "pagesize: " << pagesize << std::endl;
  if (pagesize == 0) Rcpp::stop("invalid page size");

  int64_t pagecount = 0;
  if (u64 == 4) {
    pagecount = readbin(pagecount, sas, swapit);
  } else {
    pagecount = readbin((int32_t)pagecount, sas, swapit);
  }
  // #nocov start
  if (debug)
    Rcpp::Rcout << "pagecount: " << pagecount << std::endl;
  // #nocov end

  uint64_t const filesize = static_cast<uint64_t>(static_cast<std::streamoff>(sas_size));
  if (headersize > filesize)
    Rcpp::stop("the file is incomplete, it is smaller than its header");
  if (pagecount < 0 ||
      static_cast<uint64_t>(pagecount) > (filesize - headersize + pagesize - 1) / pagesize)
    Rcpp::stop("pagecount does not match the file size");

  /*
   * theoretically every page contains data and/or varnames. practically
   * this must not be true. 1024 does not contain data, only varnames. 512
   * might contain both or only varnames.
   */

  size_t const npages = static_cast<size_t>(pagecount);
  std::vector<uint64_t> data_pos(npages, 0);
  std::vector<uint64_t> varname_pos;
  std::vector<uint64_t> label_pos;
  std::vector<int64_t>  rowsperpage(npages, 0);

  unkdub = readbin(unkdub, sas, swapit); // 0
  if (debug) Rcpp::Rcout << unkdub << std::endl;

  sasrel = readstring(sasrel, sas);
  if (debug) Rcpp::Rcout << "SAS release: " << sasrel << std::endl;

  sasserv = readstring(sasserv, sas);
  if (debug) Rcpp::Rcout << "SAS server: " << sasserv << std::endl;

  // osversion
  osver = readstring(osver, sas);
  if (debug) Rcpp::Rcout << "OS ver: " <<  osver << std::endl;

  // osmaker
  osmaker = readstring(osmaker, sas);
  if (debug) Rcpp::Rcout << "OS maker: " << osmaker << std::endl; // eg WIN

  // osname
  osname = readstring(osname, sas); // x86_64
  if (debug) Rcpp::Rcout << "OS name: " << osname << std::endl;

  uint32_t uunk32 = 0;

  // password check: low 32 bits of the creation time, then that value XORed with
  // the passwords for read, write and alter (0x656F4E4C if none is set)
  uunk32 = readbin(uunk32, sas, swapit);
  if (debug) Rcpp::Rcout << uunk32 << std::endl;

  uunk32 = readbin(uunk32, sas, swapit);
  if (debug) Rcpp::Rcout << uunk32 << std::endl;
  uunk32 = readbin(uunk32, sas, swapit);
  if (debug) Rcpp::Rcout << uunk32 << std::endl;
  uunk32 = readbin(uunk32, sas, swapit);
  if (debug) Rcpp::Rcout << uunk32 << std::endl;

  unkdub = readbin(unkdub, sas, swapit); // 0
  if (debug) Rcpp::Rcout << unkdub << std::endl;
  unkdub = readbin(unkdub, sas, swapit); // 0
  if (debug) Rcpp::Rcout << unkdub << std::endl;

  // page mask at 320 | 328. The first word of page i (counting from 1) is mask ^ i
  pageseqnum32 = readbin(pageseqnum32, sas, swapit);
  if (debug) Rcpp::Rcout << "pageseqnum: " << pageseqnum32 << std::endl;

  unk32 = readbin(unk32, sas, swapit);
  if (debug) Rprintf("unk32: %d \n", unk32);

  // third timestamp
  double thrdts = 0;
  thrdts = readbin(thrdts, sas, swapit);
  if (debug) Rcpp::Rcout << "3. TS " << thrdts << std::endl;

  if (static_cast<int64_t>(headersize) < static_cast<int64_t>(sas.tellg()))
    Rcpp::stop("the header is too small");

  // rest is filled with zeros. read it anyway.
  uint64_t num_zeros = static_cast<uint64_t>(static_cast<int64_t>(headersize) - static_cast<int64_t>(sas.tellg()));

  for (uint64_t i = 0; i < num_zeros; ++i) {
    int8_t zero = 0;
    zero = readbin(zero, sas, swapit);
    if (zero!=0 && debug)
      Rcpp::warning("debug: expected 0, is %d", zero);
  }

  // debug
  int64_t pagestart = sas.tellg();
  if (debug) Rcpp::Rcout << "position: " << pagestart << std::endl;

  // end of Header ---------------------------------------------------------//

  uint8_t alignval = 8;
  if (u64 != 4) alignval = 4;

  uint64_t rowlength = 0, delobs = 0, update_cycle = 0;
  int64_t colf_p1 = 0, colf_p2 = 0;
  int64_t n = 0, k = 0;

  int64_t totalrows = 0;
  std::vector<uint32_t> totalrowsvec(npages);
  std::vector<uint32_t> pageseqnum(npages);

  std::vector<std::string> pagedelmarker(npages);

  int8_t PAGE_BIT_OFFSET = 0;
  int8_t SUBHEADER_POINTER_LENGTH = 0;
  int8_t SUBHEADER_POINTERS_OFFSET = 8;

  if (u64 == 4) {
    PAGE_BIT_OFFSET = 32;
    SUBHEADER_POINTER_LENGTH = 24;
  } else {
    PAGE_BIT_OFFSET = 16;
    SUBHEADER_POINTER_LENGTH = 12;
  }

  uint64_t pre_pagenumx = 0;
  uint64_t pagenumx = 0;

  // rows of compressed files are located first. Only the selected ones are decompressed.
  bool const selecting = selectrows_.isNotNull();
  Rcpp::IntegerVector wanted;
  if (selecting)
    wanted = selectrows_.get();
  int64_t outrow = 0;
  // the selected rows of compressed files, decompressed once all pages are known
  std::vector<RowRef> rowrefs;
  // row numbers of the requested record references, 0 if there is no such row
  Rcpp::NumericVector ridrows(rids.size());
  Rcpp::List indexes;
  std::vector<idxofflen> index_ref;
  std::vector<uint16_t> page_sc(npages);
  auto keep_row = [&](size_t page_index, size_t pointer) {
    int64_t const row = outrow++;
    if (rids.size() > 0) {
      double const rid = static_cast<double>(page_index + 1) * 65536.0 + static_cast<double>(pointer + 1);
      Rcpp::NumericVector::iterator const it = std::lower_bound(rids.begin(), rids.end(), rid);
      if (it != rids.end() && !(rid < *it))
        ridrows[it - rids.begin()] = static_cast<double>(row + 1);
    }
    return !selecting || any_keepr(wanted, row);
  };

  // without rows, reading can stop once all columns are described
  bool const header_only = selecting && wanted.size() == 1 && wanted[0] < 0 && rids.size() == 0;
  auto columns_complete = [&]() {
    size_t const ncol = static_cast<size_t>(k);
    if (k <= 0 || cnpois.size() < ncol || vartyps.size() < ncol || fmt.size() < ncol)
      return false;
    size_t const blocks = varname_pos.size();
    auto known = [blocks](int16_t idx) { return idx >= 0 && static_cast<size_t>(idx) < blocks; };
    for (size_t i = 0; i < ncol; ++i) {
      if (!known(cnpois[i].CN_IDX) || !known(fmt[i].IDX) || !known(ifmt[i].IDX) || !known(lbl[i].IDX))
        return false;
    }
    return true;
  };

  /* Sequential files (written by the tape engine) have no
   * pages. After the header follows a single stream, cut into blocks of the page
   * size. Words have 8 bytes in files with 8 byte integers, otherwise 4. A length
   * word never spans two blocks: if fewer bytes are left in a block, the word
   * starts in the next one. Everything else continues across the blocks. The page
   * count can be 0.
   */
  if (sequential) {

    uint64_t const wordsize = u64 == 4 ? 8 : 4;
    uint64_t const alignment = ALIGN_CHECKER3 == 51 ? 8 : 4;

    uint64_t const stream_size = filesize - headersize;
    std::string block;
    uint64_t cached = UINT64_MAX;

    // copy len bytes from position at of the stream
    auto fetch = [&](uint64_t at, char* dst, uint64_t len) {
      while (len > 0) {
        uint64_t const blk = at / pagesize;
        if (blk != cached) {
          uint64_t const start = blk * pagesize;
          if (start >= stream_size)
            Rcpp::stop("the sequential file ends unexpectedly");
          block.resize(static_cast<size_t>(std::min(static_cast<uint64_t>(pagesize), stream_size - start)));
          sas.clear();
          sas.seekg(static_cast<std::streamoff>(headersize + start), sas.beg);
          if (!sas.read(&block[0], static_cast<std::streamsize>(block.size())))
            Rcpp::stop("the sequential file ends unexpectedly");
          cached = blk;
        }
        uint64_t const in_block = at - blk * pagesize;
        if (in_block >= block.size())
          Rcpp::stop("the sequential file ends unexpectedly");
        uint64_t const take = std::min(len, static_cast<uint64_t>(block.size()) - in_block);
        std::memcpy(dst, block.data() + in_block, static_cast<size_t>(take));
        dst += take;
        at += take;
        len -= take;
      }
    };

    // a length word, at is moved behind it
    auto word = [&](uint64_t& at) {
      if (pagesize - at % pagesize < wordsize)
        at += pagesize - at % pagesize;
      int64_t value = 0;
      if (wordsize == 8) {
        fetch(at, reinterpret_cast<char*>(&value), sizeof(value));
        if (swapit) value = swap_endian(value);
      } else {
        int32_t value32 = 0;
        fetch(at, reinterpret_cast<char*>(&value32), sizeof(value32));
        if (swapit) value32 = swap_endian(value32);
        value = value32;
      }
      at += wordsize;
      return value;
    };

    // an integer of the size of a word from a structure of the stream
    auto number = [&](std::istringstream& in) {
      if (wordsize == 8) {
        int64_t value = 0;
        return readbin(value, in, swapit);
      }
      int32_t value = 0;
      return static_cast<int64_t>(readbin(value, in, swapit));
    };

    // a length word and the bytes it counts
    auto item = [&](uint64_t& at) {
      int64_t const len = word(at);
      if (len < 0 || static_cast<uint64_t>(len) > stream_size - std::min(at, stream_size))
        Rcpp::stop("invalid length in the sequential file");
      std::string bytes(static_cast<size_t>(len), '\0');
      if (len > 0) fetch(at, &bytes[0], static_cast<uint64_t>(len));
      at += static_cast<uint64_t>(len);
      return bytes;
    };

    /* member header, 352 bytes with 8 byte words, 324 with 4 byte words. With 8
     * byte words: 32: number of variables, 40: row length, 56: 201, or 301 if the
     * strings table follows the directory, 84: length of the data set label, 86:
     * label. With 4 byte words at 32, 36, 44, 60 and 62. The last word is a check
     * value.
     */
    uint64_t at = 0;
    std::string const member = item(at);
    if (member.size() != (wordsize == 8 ? 352 : 324))
      Rcpp::stop("invalid member header in the sequential file");
    std::istringstream mh(member);
    int64_t nvar = 0, rowlen = 0, version = 0;
    mh.seekg(32);
    nvar = number(mh);
    rowlen = number(mh);
    mh.seekg(wordsize == 8 ? 56 : 44);
    version = number(mh);
    size_t const dslabel = wordsize == 8 ? 86 : 62;
    mh.seekg(static_cast<std::streamoff>(dslabel - 2));
    uint16_t dslablen = 0;
    dslablen = readbin(dslablen, mh, swapit);
    sw = member.substr(dslabel, std::min(static_cast<size_t>(dslablen), member.size() - dslabel));

    // #nocov start
    if (debug)
      Rcpp::Rcout << "sequential: " << nvar << " variables, row length " << rowlen
                  << ", version " << version << std::endl;
    // #nocov end

    if (nvar <= 0 || nvar > 32767 || rowlen <= 0 || static_cast<uint64_t>(rowlen) > stream_size)
      Rcpp::stop("invalid member header in the sequential file");
    if (version != 201 && version != 301)
      Rcpp::stop("unknown version %d of the sequential file", static_cast<int>(version));

    k = nvar;
    rowlength = static_cast<uint64_t>(rowlen);
    size_t const ncol = static_cast<size_t>(nvar);

    /* directory: 7 words, 0: number of name heaps, 1: number of label heaps, 2:
     * number of labels, 3: length of the column list. In version 301 follow the
     * numbers of the heaps of 8 additional kinds of strings: long format names,
     * long informat names and 6 unknown ones. Then one table of offsets (words) for
     * each kind with heaps, in this order, and then the heaps in the same order. A
     * heap holds the number of its strings after 8 bytes, or 4 if the structures
     * are aligned to 4 bytes. The entries of a table refer to these strings in
     * order, the offsets count from the start of their heap.
     */
    std::istringstream fixed(item(at));
    std::vector<int64_t> nheaps(10, 0);
    int64_t nlabels = 0, collist = 0;
    nheaps[0] = number(fixed);
    nheaps[1] = number(fixed);
    nlabels = number(fixed);
    collist = number(fixed);

    if (version == 301) {
      std::istringstream counts(item(at));
      for (size_t kind = 2; kind < nheaps.size(); ++kind)
        nheaps[kind] = number(counts);
    }

    // kinds of strings: 0 names, 1 labels, 2 formats, 3 informats
    std::vector<std::vector<int64_t>> offsets(nheaps.size());
    std::vector<std::vector<std::string>> heaps(nheaps.size());
    for (size_t kind = 0; kind < nheaps.size(); ++kind) {
      if (nheaps[kind] < 0)
        Rcpp::stop("invalid directory in the sequential file");
      if (nheaps[kind] == 0) continue;
      std::string const table = item(at);
      std::istringstream entries(table);
      offsets[kind].resize(table.size() / wordsize);
      for (size_t i = 0; i < offsets[kind].size(); ++i)
        offsets[kind][i] = number(entries);
    }
    for (size_t kind = 0; kind < nheaps.size(); ++kind) {
      for (int64_t h = 0; h < nheaps[kind]; ++h)
        heaps[kind].push_back(item(at));
    }

    // the heap of every entry of the tables, -1 if the entry has no string
    std::vector<std::vector<int64_t>> entry_heap(nheaps.size());
    for (size_t kind = 0; kind < nheaps.size(); ++kind) {
      size_t h = 0;
      int64_t used = 0;
      for (size_t i = 0; i < offsets[kind].size(); ++i) {
        entry_heap[kind].push_back(-1);
        if (offsets[kind][i] < 0) continue;
        while (h < heaps[kind].size()) {
          int64_t count = 0;
          if (heaps[kind][h].size() >= alignment + wordsize) {
            std::istringstream heap(heaps[kind][h]);
            heap.seekg(static_cast<std::streamoff>(alignment));
            count = number(heap);
          }
          if (used < count) break;
          ++h;
          used = 0;
        }
        if (h == heaps[kind].size())
          Rcpp::stop("invalid string in the sequential file");
        entry_heap[kind][i] = static_cast<int64_t>(h);
        ++used;
      }
    }

    // the string of a kind at entry i, empty if there is none
    auto heap_string = [&](size_t kind, size_t i, uint64_t len) {
      if (len == 0 || i >= offsets[kind].size() || entry_heap[kind][i] < 0)
        return std::string();
      std::string const& heap = heaps[kind][static_cast<size_t>(entry_heap[kind][i])];
      uint64_t const off = static_cast<uint64_t>(offsets[kind][i]);
      if (off > heap.size() || len > heap.size() - off)
        Rcpp::stop("invalid string in the sequential file");
      return heap.substr(static_cast<size_t>(off), static_cast<size_t>(len));
    };

    // column list, the same as in data sets
    if (collist > 0)
      item(at);

    /* one record per variable, 160 bytes with 8 byte words, 120 with 4 byte words
     * and an alignment to 8 bytes, otherwise 104. With 8 byte words:
     *   0: "NAME", 8: length of a long format name, 16: of a long informat name,
     *   24: format width and decimals, 28: informat width and decimals (16 bit),
     *   48: offset in the row, 56: width, 64: length of the name, 66: of the label,
     *   68: format name, 76: informat name (8 bytes, blank padded), 84: type (1 byte),
     *   86: 1 if the variable has a simple index (1 byte)
     * With 4 byte words at 4, 8, 12, 16, 32, 36, 44, 46, 48, 56, 64 and 66.
     */
    size_t const record_size = wordsize == 8 ? 160 : (alignment == 8 ? 120 : 104);
    hasattributes = true;
    size_t label_no = 0;
    for (size_t i = 0; i < ncol; ++i) {
      std::string const record = item(at);
      if (record.size() < record_size || record.compare(0, 4, "NAME") != 0)
        Rcpp::stop("invalid variable record in the sequential file");
      std::istringstream rec(record);

      uint32_t fmtlen = 0, ifmtlen = 0;
      rec.seekg(static_cast<std::streamoff>(wordsize));
      fmtlen = readbin(fmtlen, rec, swapit);
      rec.seekg(static_cast<std::streamoff>(2 * wordsize));
      ifmtlen = readbin(ifmtlen, rec, swapit);

      int16_t fw = 0, fd = 0, ifw = 0, ifd = 0;
      rec.seekg(static_cast<std::streamoff>(3 * wordsize));
      fw = readbin(fw, rec, swapit);
      fd = readbin(fd, rec, swapit);
      ifw = readbin(ifw, rec, swapit);
      ifd = readbin(ifd, rec, swapit);

      int64_t off = 0;
      int32_t wid = 0;
      rec.seekg(wordsize == 8 ? 48 : 32);
      off = number(rec);
      wid = readbin(wid, rec, swapit);

      uint16_t namelen = 0, lablen = 0;
      rec.seekg(wordsize == 8 ? 64 : 44);
      namelen = readbin(namelen, rec, swapit);
      lablen = readbin(lablen, rec, swapit);

      std::string fmtname(8, '\0'), ifmtname(8, '\0');
      fmtname = readstring(fmtname, rec);
      ifmtname = readstring(ifmtname, rec);
      fmtname.erase(fmtname.find_last_not_of(std::string(" \0", 2)) + 1);
      ifmtname.erase(ifmtname.find_last_not_of(std::string(" \0", 2)) + 1);

      uint8_t typ = 0;
      typ = readbin(typ, rec, swapit);

      std::string name = heap_string(0, i, namelen);
      std::string label;
      if (lablen > 0)
        label = heap_string(1, label_no++, lablen);
      if (fmtlen > 0)
        fmtname = heap_string(2, i, fmtlen);
      if (ifmtlen > 0)
        ifmtname = heap_string(3, i, ifmtlen);

      // #nocov start
      if (debug)
        Rcpp::Rcout << name << " " << static_cast<int32_t>(typ) << " " << off << " " << wid << " "
                    << fmtname << fw << "." << fd << " " << ifmtname << ifw << "." << ifd
                    << " " << label << std::endl;
      // #nocov end

      CN_Poi cnpoi;
      cnpoi.CN_LEN = static_cast<int16_t>(namelen);
      cnpois.push_back(cnpoi);
      seq_names.push_back(name);
      seq_labels.push_back(label);
      seq_formats.push_back(fmtname);
      seq_informats.push_back(ifmtname);
      vartyps.push_back(typ);
      colwidth.push_back(wid);
      coloffset.push_back(off);
      fmt_width.push_back(fw);
      fmt_decim.push_back(fd);
      ifmt_width.push_back(ifw);
      ifmt_decim.push_back(ifd);
    }

    if (label_no != static_cast<size_t>(nlabels))
      Rcpp::warning("the sequential file has %d labels, %d are used",
                    static_cast<int>(nlabels), static_cast<int>(label_no));

    /* items up to the start of the rows (-2). Index declarations begin with
     * "#IDX    ", followed by the name (32 bytes, nul padded), 40: 5, 46: number of
     * columns, 48: the columns, from 1 (16 bit each)
     */
    for (;;) {
      uint64_t next = at;
      if (word(next) == -2) {
        at = next;
        break;
      }
      std::string const declaration = item(at);
      if (declaration.compare(0, 8, "#IDX    ") != 0 || declaration.size() < 48)
        continue;
      std::istringstream decl(declaration);
      std::string name(32, '\0');
      decl.seekg(8);
      name = readstring(name, decl);
      name.erase(name.find_last_not_of(std::string(" \0", 2)) + 1);
      uint16_t ncols = 0;
      decl.seekg(46);
      ncols = readbin(ncols, decl, swapit);
      if (declaration.size() < 48 + 2 * static_cast<size_t>(ncols))
        Rcpp::stop("invalid index declaration in the sequential file");
      Rcpp::IntegerVector declared(1 + ncols);
      declared[0] = static_cast<int32_t>(indexes.size()) + 1;
      for (uint16_t i = 0; i < ncols; ++i) {
        uint16_t col = 0;
        col = readbin(col, decl, swapit);
        declared[1 + i] = col;
      }
      indexes.push_back(declared);
      index_ref.push_back(idxofflen());
      // a simple index has the name of its column
      seq_indexnames.push_back(ncols == 1 ? std::string() : name);
    }

    /* every row is a record of the row length, the rows end with -1. The positions
     * of the rows follow from the row length and the block rule, and the end marker
     * is in the last block. So only the last block is read to find the number of
     * rows. Only the positions of the selected rows are kept
     */
    bool counted = false;
    if (!header_only) {
      uint64_t const last_block = (stream_size - 1) / pagesize * pagesize;
      uint64_t pos = at;
      int64_t rows = 0;
      for (;;) {
        if (pagesize - pos % pagesize < wordsize)
          pos += pagesize - pos % pagesize;
        if (pos + wordsize > stream_size)
          break;
        if (pos >= last_block) {
          uint64_t next = pos;
          int64_t const len = word(next);
          if (len == -1) {
            counted = true;
            break;
          }
          if (len != rowlen)
            break;
        }
        pos += wordsize + rowlength;
        ++rows;
        if (rows % 1048576 == 0)
          Rcpp::checkUserInterrupt();
      }

      if (counted) {
        pos = at;
        for (int64_t row = 0; row < rows; ++row) {
          if (pagesize - pos % pagesize < wordsize)
            pos += pagesize - pos % pagesize;
          pos += wordsize;
          if (!selecting || any_keepr(wanted, row)) {
            RowRef ref;
            ref.off = headersize + pos;
            ref.len = static_cast<uint32_t>(rowlength);
            rowrefs.push_back(ref);
          }
          pos += rowlength;
        }
        outrow = rows;
      }
      // #nocov start
      if (debug)
        Rcpp::Rcout << "rows counted from the last block: " << counted << " " << rows << std::endl;
      // #nocov end
    }

    // otherwise every length word is read, this finds the place of an error
    while (!header_only && !counted) {
      int64_t const len = word(at);
      if (len == -1) break;
      if (len != rowlen || rowlength > stream_size - at)
        Rcpp::stop("invalid row in the sequential file");
      int64_t const row = outrow++;
      if (!selecting || any_keepr(wanted, row)) {
        RowRef ref;
        ref.off = headersize + at;
        ref.len = static_cast<uint32_t>(rowlength);
        rowrefs.push_back(ref);
      }
      at += rowlength;
      if (row % 1048576 == 0)
        Rcpp::checkUserInterrupt();
    }
    n = outrow;
  }

  // begin reading pages ---------------------------------------------------//
  for (size_t pg = 0; pg < npages && !sequential; ++pg) {
    Rcpp::checkUserInterrupt();

    /* should already be at this position for pg == 1 */
    if (pagecount > 0) {
      pre_pagenumx = pagenumx;
      pagenumx = headersize + static_cast<uint64_t>(pg) * pagesize;

      sas.seekg(static_cast<std::streamoff>(pagenumx), sas.beg);

      if (pagenumx <= pre_pagenumx)
        Rcpp::stop("invalid page position");
    }

    int64_t unk1 = 0, unk2 = 0;
    int64_t free_bytes = 0;

    /* Page header, 40 / 24 bytes
     *   0       : page mask ^ page number
     *   2 * il  : compressed files: number of the first row on the page, 0 if it
     *             is row 1 or the page has no rows. Index leaf pages: page number
     *             of the next leaf. (il: integer length, 8 / 4)
     *   3 * il  : free bytes on the page
     *   32 / 16 : page type, block count, subheader count (16 bit each)
     * Page types 0x9000 and 0x8000 hold the observation index, which SAS uses to
     * access rows of compressed files by number. It is not needed for reading;
     * its layout is described at obs_index() in writesas.cpp
     */
    if (u64 == 4) {
      pageseqnum32 = readbin(pageseqnum32, sas, swapit);
      unk32 = readbin(unk32, sas, swapit);
      unk1 = readbin(unk1, sas, swapit);
      unk2 = readbin(unk2, sas, swapit);
      free_bytes = readbin(free_bytes, sas, swapit);
    } else {
      pageseqnum32 = readbin(pageseqnum32, sas, swapit);
      unk1 = readbin((int32_t)unk1, sas, swapit);
      unk2 = readbin((int32_t)unk2, sas, swapit);
      free_bytes = readbin((int32_t)free_bytes, sas, swapit);
    }

    pageseqnum[pg] = pageseqnum32;

    if (debug) {
      // #nocov start
      Rcpp::Rcout << "pageseqnum: " << pageseqnum32 << std::endl;
      Rcpp::Rcout << unk1 << " " << unk2 << " " << free_bytes << std::endl;
      // #nocov end
    }

    PAGE_TYPE       = readbin(PAGE_TYPE, sas, swapit);
    BLOCK_COUNT     = readbin(BLOCK_COUNT, sas, swapit);
    SUBHEADER_COUNT = readbin(SUBHEADER_COUNT, sas, swapit);
    unk16           = readbin(unk16, sas, swapit);

    if(debug) {
      Rcpp::Rcout << "PAGE_TYPE: " << PAGE_TYPE <<
        " - BLOCK_COUNT: "  << BLOCK_COUNT <<
          " - SUBHEADER_COUNT: " << SUBHEADER_COUNT << std::endl;
    }

    page_type.push_back(PAGE_TYPE);

    rowsperpage[pg] = BLOCK_COUNT - SUBHEADER_COUNT;
    page_sc[pg] = SUBHEADER_COUNT;
    totalrows += rowsperpage[pg];
    totalrowsvec[pg] = static_cast<uint32_t>(totalrows);

    // #nocov start
    if (debug)
      Rprintf("PAGE_TYPE: %d ; BC: %d ; SC: %d ; unk16: %d ---- \n",
              PAGE_TYPE, BLOCK_COUNT, SUBHEADER_COUNT, unk16);
    // #nocov end

    std::vector<PO_Tab> potabs(static_cast<size_t>(SUBHEADER_COUNT));

    // subheader pointers: offset, length, compression (4 compressed row,
    // 1 truncated or the closing empty pointer), type (1 column metadata, in
    // compressed files rows as well)
    if ((
        PAGE_TYPE == 16384 ||                   // PAGE_META_TYPE_2
          PAGE_TYPE == 1024 ||                    // PAGE_AMD_TYPE
          PAGE_TYPE == 640 || PAGE_TYPE == 512 || // PAGE_MIX_TYPE_2   PAGE_MIX_TYPE_1
          PAGE_TYPE == 384 || PAGE_TYPE == 256 || // PAGE_DATA_TYPE_2  PAGE_DATA_TYPE
          PAGE_TYPE == 128 ||                     // PAGE_CMETA_TYPE
          PAGE_TYPE == 0))                        // PAGE_META_TYPE_1
    {

      // the pointers of a page are read at once, a read per field is slow for
      // compressed files with a pointer per row
      size_t const pointer_len = static_cast<size_t>(SUBHEADER_POINTER_LENGTH);
      std::string pointers(potabs.size() * pointer_len, '\0');
      if (!pointers.empty() && !sas.read(&pointers[0], static_cast<std::streamsize>(pointers.size())))
        Rcpp::stop("the file ends unexpectedly");

      for (size_t i = 0; i < potabs.size(); ++i) {

        const char* const ptr = pointers.data() + i * pointer_len;

        if (u64 == 4) {
          uint64_t off = 0, len = 0;
          std::memcpy(&off, ptr, sizeof(off));
          std::memcpy(&len, ptr + 8, sizeof(len));
          potabs[i].SH_OFF = swapit ? swap_endian(off) : off;
          potabs[i].SH_LEN = swapit ? swap_endian(len) : len;
          potabs[i].COMPRESSION = static_cast<uint8_t>(ptr[16]);
          potabs[i].SH_TYPE = static_cast<uint8_t>(ptr[17]);
        } else {
          uint32_t off = 0, len = 0;
          std::memcpy(&off, ptr, sizeof(off));
          std::memcpy(&len, ptr + 4, sizeof(len));
          potabs[i].SH_OFF = swapit ? swap_endian(off) : off;
          potabs[i].SH_LEN = swapit ? swap_endian(len) : len;
          potabs[i].COMPRESSION = static_cast<uint8_t>(ptr[8]);
          potabs[i].SH_TYPE = static_cast<uint8_t>(ptr[9]);
        }

        // #nocov start
        if (debug)
          Rcpp::Rcout << "SH_OFF: " << potabs[i].SH_OFF
                      << "SH_LEN: " << potabs[i].SH_LEN
                      << "COMPR.: " << potabs[i].COMPRESSION
                      << "SH_TYPE: " << potabs[i].SH_TYPE << std::endl;
        // #nocov end
      }

      uint64_t sh_end_pos = 0;

      if (PAGE_TYPE != 0) sh_end_pos = static_cast<uint64_t>(sas.tellg());

      data_pos[pg] = sh_end_pos;

      // #nocov start
      if (debug)
        Rcpp::Rcout << "sh_end_pos: " << sh_end_pos << std::endl;
      // #nocov end

      std::istringstream page;
      bool haspage = 0;

      // from now on, we will seek to every position inside the sas file
      for (size_t sc = 0; sc < potabs.size(); ++sc)
      {

        // #nocov start
        if (debug)
          Rcpp::Rcout << "Subheader Count: " << sc << std::endl;
        // #nocov end

        uint64_t pagepos = pagenumx + potabs[sc].SH_OFF;

        // a pointer without an offset ends the pointers of the page
        if(potabs[sc].SH_OFF == 0)
          break;

        // a deleted row leaves an empty pointer behind, further rows may follow
        if(potabs[sc].SH_LEN == 0)
          continue;

        /* Rows of compressed files updated in place. COMPRESSION 3: the row moved,
         * SH_OFF is the page and SH_LEN the pointer on this page (both start at 1).
         * 2 and 6: moved row (uncompressed / compressed), read via the reference.
         * 5: deleted row, 9 and 13: moved rows that were deleted afterwards.
         */
        uint8_t const sh_compr = potabs[sc].COMPRESSION;

        // truncated or closing pointer, the area can hold leftovers of older metadata
        if (sh_compr == 1)
          continue;

        if (compr > 0 && sh_compr == 3) {

          if (!keep_row(pg, static_cast<size_t>(sc)))
            continue;

          uint64_t const mpage = potabs[sc].SH_OFF, midx = potabs[sc].SH_LEN;
          uint64_t const plen = static_cast<uint64_t>(SUBHEADER_POINTER_LENGTH);

          if (mpage < 1 || mpage > static_cast<uint64_t>(pagecount) || midx < 1 || midx > pagesize / plen)
            Rcpp::stop("invalid reference to a moved row");

          uint64_t const mstart = headersize + (mpage - 1) * pagesize;
          uint64_t const mpointer = mstart + static_cast<uint64_t>(PAGE_BIT_OFFSET + 8) + (midx - 1) * plen;
          sas.seekg(static_cast<std::streamoff>(mpointer), sas.beg);

          uint64_t moff = 0, mlen = 0;
          if (u64 == 4) {
            moff = readbin(moff, sas, swapit);
            mlen = readbin(mlen, sas, swapit);
          } else {
            moff = readbin(static_cast<uint32_t>(moff), sas, swapit);
            mlen = readbin(static_cast<uint32_t>(mlen), sas, swapit);
          }
          uint8_t const mcompr = readbin(sh_compr, sas, swapit);

          if ((mcompr != 2 && mcompr != 6) || moff > pagesize || mlen > pagesize ||
              (mcompr == 2 && mlen != rowlength))
            Rcpp::stop("invalid reference to a moved row");

          RowRef ref;
          ref.off = mstart + moff;
          ref.len = static_cast<uint32_t>(mlen);
          ref.compressed = mcompr == 6;
          rowrefs.push_back(ref);
          continue;
        }

        if (compr > 0 && (sh_compr == 2 || sh_compr == 5 || sh_compr == 6 || sh_compr == 9 || sh_compr == 13))
          continue;

        if (compr > 0 && sh_compr == 4 && !keep_row(pg, static_cast<size_t>(sc)))
          continue;

        if (compr > 0 && sh_compr == 4) {
          if (potabs[sc].SH_LEN > pagesize)
            Rcpp::stop("compressed row is longer than a page");
          RowRef ref;
          ref.off = pagenumx + potabs[sc].SH_OFF;
          ref.len = static_cast<uint32_t>(potabs[sc].SH_LEN);
          ref.compressed = true;
          rowrefs.push_back(ref);
          continue;
        }

        // rows of compressed files are read from a copy of the page, because
        // every seek in the file discards its buffer
        bool const isrow = compr > 0 && (potabs[sc].COMPRESSION == 4 || (potabs[sc].COMPRESSION == 0 &&
                           potabs[sc].SH_TYPE == 1 && potabs[sc].SH_LEN == rowlength));

        if (isrow && !haspage) {
          std::string pagebuf(static_cast<size_t>(pagesize), '\0');
          sas.seekg(static_cast<std::streamoff>(pagenumx), sas.beg);
          sas.read(&pagebuf[0], static_cast<std::streamsize>(pagebuf.size()));
          pagebuf.resize(static_cast<size_t>(sas.gcount()));
          sas.clear();
          page.str(pagebuf);
          haspage = 1;
        }

        std::istream& src = isrow ? static_cast<std::istream&>(page) : static_cast<std::istream&>(sas);
        std::streamoff const srcpos = static_cast<std::streamoff>(isrow ? potabs[sc].SH_OFF : pagepos);
        src.seekg(srcpos, src.beg);

        int64_t sas_offset = alignval;
        // rows can be shorter than a signature
        if (! ((potabs[sc].COMPRESSION == 4) ||
            (PAGE_TYPE == -28672) ||
            (isrow && potabs[sc].SH_LEN < static_cast<uint64_t>(alignval)) ) ) {
          if (u64 == 4) {
            sas_offset = readbin(sas_offset, src, swapit);
          } else {
            sas_offset = readbin((int32_t)sas_offset, src, swapit);
          }
        }

        // compressed rows have no signature, formatting one for each of them is slow
        std::string const sas_hex = potabs[sc].COMPRESSION == 4 ? std::string() : int_to_hex(sas_offset);

        // #nocov start
        if (debug)
          Rcpp::Rcout << "SAS Hex: " << sas_hex << std::endl;
        // #nocov end

        int32_t sas_offset_table = 0;
        if (sas_hex.compare("f7f7f7f7") == 0 ||
            sas_hex.compare("fffffffff7f7f7f7") == 0 ||
            sas_hex.compare("f7f7f7f700000000") == 0 ||
            sas_hex.compare("f7f7f7f7fffffbfe") == 0 )
          sas_offset_table = 1;
        if (sas_hex.compare("fffffc00") == 0 ||
            sas_hex.compare("fffffffffffffc00") == 0 )
          sas_offset_table = 2;
        if (sas_hex.compare("fffffbfe") == 0 ||
            sas_hex.compare("fffffffffffffbfe") == 0)
          sas_offset_table = 3;
        if (sas_hex.compare("f6f6f6f6") == 0 ||
            sas_hex.compare("fffffffff6f6f6f6") == 0 ||
            sas_hex.compare("f6f6f6f600000000") == 0 ||
            sas_hex.compare("f6f6f6f6fffffbfe") == 0 )
          sas_offset_table = 4;
        if (sas_hex.compare("fffffffd") == 0 ||
            sas_hex.compare("fffffffffffffffd") == 0)
          sas_offset_table = 5;
        if (sas_hex.compare("ffffffff") == 0 ||
            sas_hex.compare("ffffffffffffffff") == 0)
          sas_offset_table = 6;
        if (sas_hex.compare("fffffffc") == 0 ||
            sas_hex.compare("fffffffffffffffc") == 0)
          sas_offset_table = 7;
        if (sas_hex.compare("fffffffe") == 0 ||
            sas_hex.compare("fffffffffffffffe") == 0)
          sas_offset_table = 8;
        if (sas_hex.compare("fffffffa") == 0 ||
            sas_hex.compare("fffffffffffffffa") == 0)
          sas_offset_table = 11;

        // there can be uncompressed rows in the data. metadata of the same length has a known signature
        if (sas_offset_table == 0 && potabs[sc].COMPRESSION == 0 && potabs[sc].SH_TYPE == 1 &&
            potabs[sc].SH_LEN == rowlength && compr > 0) {

          // #nocov start
          if (debug)
            Rcpp::Rcout << "-------- case 0 "<< sas.tellg()  << std::endl;
          // #nocov end

          if (!keep_row(pg, static_cast<size_t>(sc)))
            continue;

          RowRef ref;
          ref.off = pagenumx + potabs[sc].SH_OFF;
          ref.len = static_cast<uint32_t>(rowlength);
          ref.compressed = false;
          rowrefs.push_back(ref);
          continue;
        }

        // metadata that looks like a row is parsed from the file
        if (isrow && sas_offset_table != 0)
          sas.seekg(static_cast<std::streamoff>(pagepos + (u64 == 4 ? 8 : 4)), sas.beg);

        switch(sas_offset_table)
        {

        case 1:
          {

            /* Row Size
             * Offsets are 64 bit / 32 bit, see writesas() for the same fields.
             * Fields f1 to f17 are integers of 8 / 4 bytes, f0 is the signature.
             */

            int16_t pgwpossh = 0, pgwpossh2 = 0, numzeros = 37,
              sh_num = 0, cn_maxlen = 0, l_maxlen = 0,
              rowsonpg = 0;
            int32_t pgidx = 0;
            int64_t pgsize = 0, pgc = 0, rcmix = 0, pgwsh = 0, pgwsh2 = 0;

            // #nocov start
            if (debug)
              Rcpp::Rcout << "-------- case 1 "<< sas.tellg() << std::endl;
            // #nocov end

            if (u64 == 4) {

              // f1: 240 uncompressed, 305 compressed (larger in files written on Windows)
              // f2: update cycle, close to the number of subheaders. The index has the same one
              // f3: unknown
              // f4: flags. 0x223011 uncompressed, 0x22301A compressed, bit 0x20 is set if
              //     there is an observation index. 32 bit files need bit 0x04000000 too,
              //     without it SAS cannot access rows by number
              // f5 to f7: row length, rows, deleted rows
              unk64 = readbin(unk64, sas, swapit);
              if (debug) Rcpp::Rcout << unk64 << std::endl;
              update_cycle = readbin(update_cycle, sas, swapit);
              if (debug) Rcpp::Rcout << update_cycle << std::endl;
              unk64 = readbin(unk64, sas, swapit);
              if (debug) Rcpp::Rcout << unk64 << std::endl;
              unk64 = readbin(unk64, sas, swapit);
              if (debug) Rcpp::Rcout << unk64 << std::endl;

              rowlength = readbin(rowlength, sas, swapit);
              if (debug) Rcpp::Rcout << "rowlength " << rowlength << std::endl;
              n = readbin(n, sas, swapit);
              if (debug) Rcpp::Rcout << "n " << n << std::endl;
              delobs = readbin(delobs, sas, swapit);
              if (debug) Rcpp::Rcout << "delobs " << delobs << std::endl;
              // f8: page number of the observation index root, 0 without index
              // f9, f10: number of format subheaders on their first and second page
              unk64 = readbin(unk64, sas, swapit);
              if (debug) Rcpp::Rcout << unk64 << std::endl;

              colf_p1 = readbin(colf_p1, sas, swapit);
              if (debug) Rcpp::Rcout << colf_p1 << std::endl;
              colf_p2 = readbin(colf_p2, sas, swapit);
              if (debug) Rcpp::Rcout << colf_p2 << std::endl;
              // f11: unknown, f12: sum of the column name lengths, f13: page size
              unk64 = readbin(unk64, sas, swapit);
              if (debug) Rcpp::Rcout << unk64 << std::endl;
              unk64 = readbin(unk64, sas, swapit);
              if (debug) Rcpp::Rcout << unk64 << std::endl;
              pgsize = readbin(pgsize, sas, swapit);
              if (debug) Rcpp::Rcout << "pgsize " << pgsize << std::endl;
              unk64 = readbin(unk64, sas, swapit);
              // f14: unknown, f15: row capacity of the mix page. Never zero in files written
              //      by SAS, access by row number fails if it is
              // f16, f17: -1
              rcmix =  readbin(rcmix, sas, swapit);
              // #nocov start
              if (debug)
                Rcpp::Rcout << "rcmix " << rcmix << std::endl;
              // #nocov end

              unk64 = readbin(unk64, sas, swapit);
              if (debug) Rcpp::Rcout << unk64 << std::endl;
              unk64 = readbin(unk64, sas, swapit);
              if (debug) Rcpp::Rcout << unk64 << std::endl;

              for (int z = 0; z < numzeros; ++z) {
                unk64 = readbin(unk64, sas, swapit);
                // #nocov start
                if (debug && unk64 != 0)
                  Rcpp::warning("val is %d. expected a zero", unk64);
                // #nocov end
              }

              // zeros up to 440 / 220: page signature of the first page (mask ^ 1)
              pgidx = readbin(pgidx, sas, swapit);

              for (int z = 0; z < 8; ++z) {
                unk64 = readbin(unk64, sas, swapit);
                // #nocov start
                if (debug && unk64 != 0)
                  Rcpp::warning("val0 is %d. expected a zero", unk64);
                // #nocov end
              }
              unk32 = readbin(unk32, sas, swapit);

              unk64 = readbin(unk64, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);

              unk16 = readbin(unk16, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);

              // from 512 / 264: ten integers, pairs of page and position on the page for
              // the second subheader (preceding), the last metadata subheader, the first
              // row, the last row and the first format subheader (+65536 if compressed)
              pgwsh = readbin(pgwsh, sas, swapit);
              pgwpossh = readbin(pgwpossh, sas, swapit);

              unk16 = readbin(unk16, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);

              pgwsh2 = readbin(pgwsh2, sas, swapit);
              pgwpossh2 = readbin(pgwpossh2, sas, swapit);

              unk16 = readbin(unk16, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);

              pgc = readbin(pgc, sas, swapit);
              if (debug) Rcpp::Rcout << "pgc: " << pgc << std::endl;

              unk16 = readbin(unk16, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);

              unk64 = readbin(unk64, sas, swapit);

              addtextoff = readbin(addtextoff, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);

              for (int z = 0; z < 10; ++z) {
                unk64 = readbin(unk64, sas, swapit);
                // #nocov start
                if (debug && unk64 != 0)
                  Rcpp::warning("val1 is %d. expected a zero", unk64);
                // #nocov end
              }

              if (debug) Rcpp::Rcout << "###############" << std::endl;

              // six text references {u16 text block, u16 offset, u16 length} from 672 / 344:
              //  1. offset 8, length 4: three zeros and the file encoding
              //  2. data set label (todata is its offset, swlen its length)
              //  3. 8 blanks
              //  4. compression name (comprlen)
              //  5. 8 blanks
              //  6. creating procedure (textoff is its offset, proclen its length)
              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;
              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;
              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;
              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;
              todata = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << todata << std::endl;

              if (todata == 12)
                hasproc = false;

              if (debug) Rcpp::Rcout << "###############" << std::endl;

              swlen = readbin(swlen, sas, swapit);
              if (debug) Rcpp::Rcout << swlen << std::endl;
              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;
              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;
              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;

              if (debug) Rcpp::Rcout << "###############" << std::endl;

              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;
              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;
              comprlen = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << comprlen << std::endl;
              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;

              if (debug) Rcpp::Rcout << "###############" << std::endl;

              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;
              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;
              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;
              textoff = readbin(textoff, sas, swapit);
              if (debug) Rcpp::Rcout << textoff << std::endl;
              proclen = readbin(proclen, sas, swapit);
              if (debug) Rcpp::Rcout << "proclen " << proclen << std::endl;

              if (debug) Rcpp::Rcout << "###############" << std::endl;

              for (int z = 0; z < 9; ++z)
                unk32 = readbin(unk32, sas, swapit);

              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;
              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;

              // after the constants 4 and 1: number of column text blocks, longest column
              // name and longest label
              sh_num = readbin(sh_num, sas, swapit);
              if (debug) Rcpp::Rcout << sh_num << std::endl;
              cn_maxlen = readbin(cn_maxlen, sas, swapit);
              if (debug) Rcpp::Rcout << cn_maxlen << std::endl;
              l_maxlen = readbin(l_maxlen, sas, swapit);
              if (debug) Rcpp::Rcout << l_maxlen << std::endl;

              unk32 = readbin(unk32, sas, swapit);
              unk32 = readbin(unk32, sas, swapit);
              unk32 = readbin(unk32, sas, swapit);

              // 766 / 438: rows per data page, 0 if compressed
              rowsonpg = readbin(rowsonpg, sas, swapit);

              unk16 = readbin(unk16, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);
              unk32 = readbin(unk32, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);
              unk32 = readbin(unk32, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);
              // 794 / 466: 0, 8 in some files of 64 bit Windows servers. 795 / 467: 1 + n,
              // n padding bytes in front of the rows of the mix page
              unk8 = readbin(unk8, sas, swapit);
              mixpad = readbin(mixpad, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);

            } else {
              // f1: 240 uncompressed, 305 compressed (larger in files written on Windows)
              // f2: update cycle, close to the number of subheaders. The index has the same one
              // f3: unknown
              // f4: flags. 0x223011 uncompressed, 0x22301A compressed, bit 0x20 is set if
              //     there is an observation index. 32 bit files need bit 0x04000000 too,
              //     without it SAS cannot access rows by number
              // f5 to f7: row length, rows, deleted rows
              unk32 = readbin(unk32, sas, swapit);
              if (debug) Rcpp::Rcout << unk32 << std::endl;
              update_cycle = readbin(static_cast<uint32_t>(update_cycle), sas, swapit);
              if (debug) Rcpp::Rcout << update_cycle << std::endl;
              unk32 = readbin(unk32, sas, swapit);
              if (debug) Rcpp::Rcout << unk32 << std::endl;
              unk32 = readbin(unk32, sas, swapit);
              if (debug) Rcpp::Rcout << unk32 << std::endl;

              rowlength = readbin(static_cast<uint32_t>(rowlength), sas, swapit);
              if (debug) Rcpp::Rcout << "rowlength " << rowlength << std::endl;
              n = readbin((int32_t)n, sas, swapit);
              if (debug) Rcpp::Rcout << "rowcount " << n << std::endl;
              delobs = readbin(static_cast<uint32_t>(delobs), sas, swapit);
              if (debug) Rcpp::Rcout << "delobs " << delobs << std::endl;
              // f8: page number of the observation index root, 0 without index
              // f9, f10: number of format subheaders on their first and second page
              unk32 = readbin(unk32, sas, swapit);
              if (debug) Rcpp::Rcout << unk32 << std::endl;
              colf_p1 = readbin((int32_t)colf_p1, sas, swapit);
              if (debug) Rcpp::Rcout << "colfp1 " << colf_p1 << std::endl;
              colf_p2 = readbin((int32_t)colf_p2, sas, swapit);
              if (debug) Rcpp::Rcout << "colfp2 " << colf_p2 << std::endl;
              // f11: unknown, f12: sum of the column name lengths, f13: page size
              unk32 = readbin(unk32, sas, swapit);
              if (debug) Rcpp::Rcout << unk32 << std::endl;
              unk32 = readbin(unk32, sas, swapit);
              if (debug) Rcpp::Rcout << unk32 << std::endl;
              pgsize = readbin((int32_t)pgsize, sas, swapit);
              if (debug) Rcpp::Rcout << "pgsize " << pgsize << std::endl;
              unk32 = readbin(unk32, sas, swapit);
              if (debug) Rcpp::Rcout << unk32 << std::endl;
              // f14: unknown, f15: row capacity of the mix page. Never zero in files written
              //      by SAS, access by row number fails if it is
              // f16, f17: -1
              rcmix =  readbin((int32_t)rcmix, sas, swapit);
              // #nocov start
              if (debug)
                Rcpp::Rcout << "rcmix " << rcmix << std::endl;
              // #nocov end
              uunk32 = readbin(uunk32, sas, swapit);
              if (debug) Rcpp::Rcout << uunk32 << std::endl;
              uunk32 = readbin(uunk32, sas, swapit);
              if (debug) Rcpp::Rcout << uunk32 << std::endl;

              for (int z = 0; z < numzeros; ++z) {
                unk64 = readbin((int32_t)unk64, sas, swapit);
                // #nocov start
                if (debug && unk64 != 0)
                  Rcpp::warning("val1 is %d. expected a zero", unk64);
                // #nocov end
              }

              // zeros up to 440 / 220: page signature of the first page (mask ^ 1)
              pgidx = readbin(pgidx, sas, swapit);

              for (int z = 0; z < 8; ++z) {
                unk64 = readbin((int32_t)unk64, sas, swapit);
                if (debug) Rcpp::Rcout << unk64 << std::endl;
              }

              unk32 = readbin(unk32, sas, swapit);
              if (debug) Rcpp::Rcout << unk32 << std::endl;
              unk32 = readbin(unk32, sas, swapit);
              if (debug) Rcpp::Rcout << unk32 << std::endl;

              unk32 = readbin(unk32, sas, swapit);
              if (debug) Rcpp::Rcout << unk32 << std::endl;
              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;

              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;

              // from 512 / 264: ten integers, pairs of page and position on the page for
              // the second subheader (preceding), the last metadata subheader, the first
              // row, the last row and the first format subheader (+65536 if compressed)
              pgwsh = readbin((int32_t)pgwsh, sas, swapit);
              if (debug) Rcpp::Rcout << "pgwsh " << pgwsh << std::endl;
              pgwpossh = readbin(pgwpossh, sas, swapit);
              if (debug) Rcpp::Rcout << "pgwpossh " << pgwpossh << std::endl;

              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;

              pgwsh2 = readbin((int32_t)pgwsh2, sas, swapit);
              if (debug) Rcpp::Rcout << "pgwsh2 " << pgwsh2 << std::endl;
              pgwpossh2 = readbin(pgwpossh2, sas, swapit);
              if (debug) Rcpp::Rcout << "pgwpossh2 " << pgwpossh2 << std::endl;

              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;

              pgc = readbin((int32_t)pgc, sas, swapit);
              if (debug) Rcpp::Rcout << "pgc " << pgc << std::endl;

              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;
              unk16 = readbin(unk16, sas, swapit);

              unk64 = readbin((int32_t)unk64, sas, swapit);
              if (debug) Rcpp::Rcout << unk64 << std::endl;

              addtextoff = readbin(addtextoff, sas, swapit);
              if (debug) Rcpp::Rcout << addtextoff << std::endl;
              unk16 = readbin(unk16, sas, swapit);

              for (int z = 0; z < 10; ++z) {
                unk64 = readbin((int32_t)unk64, sas, swapit);
                // #nocov start
                if (debug && unk64 != 0)
                  Rcpp::warning("val2 is %d. expected a zero", unk64);
                // #nocov end
              }

              if (debug) Rcpp::Rcout << "###############" << std::endl;

              // six text references {u16 text block, u16 offset, u16 length} from 672 / 344:
              //  1. offset 8, length 4: three zeros and the file encoding
              //  2. data set label (todata is its offset, swlen its length)
              //  3. 8 blanks
              //  4. compression name (comprlen)
              //  5. 8 blanks
              //  6. creating procedure (textoff is its offset, proclen its length)
              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;
              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;
              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;
              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;
              todata = readbin(todata, sas, swapit);
              if (debug) Rcpp::Rcout << todata << std::endl;

              if (todata == 12)
                hasproc = false;

              if (debug) Rcpp::Rcout << "###############" << std::endl;

              swlen = readbin(swlen, sas, swapit);
              if (debug) Rcpp::Rcout << "swlen " << swlen << std::endl;
              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;
              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;
              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;

              if (debug) Rcpp::Rcout << "###############" << std::endl;

              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;
              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;
              comprlen = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << comprlen << std::endl;
              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;

              if (debug) Rcpp::Rcout << "###############" << std::endl;

              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;
              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;
              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;
              textoff = readbin(textoff, sas, swapit);
              if (debug) Rcpp::Rcout << textoff << std::endl;
              proclen = readbin(proclen, sas, swapit);
              if (debug) Rcpp::Rcout << "proclen " << proclen << std::endl;

              if (debug) Rcpp::Rcout << "###############" << std::endl;

              for (int z = 0; z < 9; ++z)
                unk32 = readbin(unk32, sas, swapit);

              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;
              unk16 = readbin(unk16, sas, swapit);
              if (debug) Rcpp::Rcout << unk16 << std::endl;

              // after the constants 4 and 1: number of column text blocks, longest column
              // name and longest label
              sh_num = readbin(sh_num, sas, swapit);
              if (debug) Rcpp::Rcout << sh_num << std::endl;
              cn_maxlen = readbin(cn_maxlen, sas, swapit);
              if (debug) Rcpp::Rcout << cn_maxlen << std::endl;
              l_maxlen = readbin(l_maxlen, sas, swapit);
              if (debug) Rcpp::Rcout << l_maxlen << std::endl;

              for (int z = 0; z < 3; ++z) {
                unk32 = readbin(unk32, sas, swapit);
              }

              // 766 / 438: rows per data page, 0 if compressed
              rowsonpg = readbin(rowsonpg, sas, swapit);

              unk16 = readbin(unk16, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);
              unk32 = readbin(unk32, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);
              unk64 = readbin((int32_t)unk64, sas, swapit);
              if (debug) Rcpp::Rcout << "delobs "<< unk64 << std::endl;
              unk16 = readbin(unk16, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);
              // 794 / 466: 0, 8 in some files of 64 bit Windows servers. 795 / 467: 1 + n,
              // n padding bytes in front of the rows of the mix page
              unk8 = readbin(unk8, sas, swapit);
              mixpad = readbin(mixpad, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);
            }

            // #nocov start
            if (debug)
              Rprintf("swlen = %d, todata %d, textoff %d\n",
                      swlen, todata, textoff);
            // #nocov end

            break;
          }

        case 2:
          {
            /* Column counts: page and position of the first and last subheader
             of each variable length kind (-4 attributes, -3 text, -1 names,
             -2 column list) */

            // #nocov start
            if (debug)
              Rcpp::Rcout << "-------- case 2 "<< sas.tellg() << std::endl;
            // #nocov end

            int64_t off = 0;

            if (u64 == 4) {
              off = readbin(off, sas, swapit);
              unk64 = readbin(unk64, sas, swapit);
            } else {
              off = readbin((int32_t)off, sas, swapit);
              unk32 = readbin(unk32, sas, swapit);
            }

            int16_t num_nonzero = 0;
            num_nonzero = readbin(num_nonzero, sas, swapit);

            int8_t unklen = 94;
            if (u64 != 4) unklen = 50;
            for (int jj = 0; jj < unklen/2; ++jj) {
              unk16 = readbin(unk16, sas, swapit);
              // 4th from the end is 1804 meaning is unknown
            }

            std::vector<SCV> scv(12);

            for (size_t i = 0; i < scv.size(); ++i) {

              if (u64 == 4) {
                scv[i].SIG = readbin(scv[i].SIG, sas, swapit);
                scv[i].FIRST = readbin(scv[i].FIRST, sas, swapit);
                scv[i].F_POS = readbin(scv[i].F_POS, sas, swapit);

                // #nocov start
                if (debug && i == 0 && scv[i].SIG != -4)
                  Rcpp::warning("debug: first SIG is not -4");
                // #nocov end

                unk16 = readbin(unk16, sas, swapit);
                unk16 = readbin(unk16, sas, swapit);
                unk16 = readbin(unk16, sas, swapit);

                scv[i].LAST = readbin(scv[i].LAST, sas, swapit);
                scv[i].L_POS = readbin(scv[i].L_POS, sas, swapit);

                unk16 = readbin(unk16, sas, swapit);
                unk16 = readbin(unk16, sas, swapit);
                unk16 = readbin(unk16, sas, swapit);

              } else {
                scv[i].SIG = readbin((int32_t)scv[i].SIG, sas, swapit);
                scv[i].FIRST = readbin((int32_t)scv[i].FIRST, sas, swapit);
                scv[i].F_POS = readbin(scv[i].F_POS, sas, swapit);

                unk16 = readbin(unk16, sas, swapit);

                scv[i].LAST = readbin((int32_t)scv[i].LAST, sas, swapit);
                scv[i].L_POS = readbin(scv[i].L_POS, sas, swapit);

                unk16 = readbin(unk16, sas, swapit);
              }

              // #nocov start
              if (debug)
                Rcpp::Rcout << "Sig: " << scv[i].SIG
                            << "FIRST " << scv[i].FIRST
                            << "F_POS " << scv[i].F_POS
                            << "LAST " << scv[i].LAST
                            << "L_POS " << scv[i].L_POS
                            << std::endl;
              // #nocov end

            }

            break;
          }

        case 3:
          {
            /* Format and label: widths, decimals and text references */

            // #nocov start
            if (debug)
              Rcpp::Rcout << "-------- case 3 "<< sas.tellg() << std::endl;
            // #nocov end

            hasattributes = 1;

            unk16 = readbin(unk16, sas, swapit);           // 1
            unk16 = readbin(unk16, sas, swapit);           // 2
            unk16 = readbin(unk16, sas, swapit);           // 3
            unk16 = readbin(unk16, sas, swapit);           // 4
            if (u64 == 4) {
              unk16 = readbin(unk16, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);
              unk16 = readbin(unk16, sas, swapit);
            }

            fmt32 = readbin(fmt32, sas, swapit);           // 5
            fmt322 = readbin(fmt322, sas, swapit);         // 6
            ifmt32 = readbin(ifmt32, sas, swapit);         // 7
            ifmt322 = readbin(ifmt322, sas, swapit);       // 8
            unk16 = readbin(unk16, sas, swapit);           // 9
            unk16 = readbin(unk16, sas, swapit);           // 10
            unk16 = readbin(unk16, sas, swapit);           // 11
            unk16 = readbin(unk16, sas, swapit);           // 12

            fmt_width.push_back(fmt32);
            fmt_decim.push_back(fmt322);
            ifmt_width.push_back(ifmt32);
            ifmt_decim.push_back(ifmt322);

            idxofflen ifmts, fmts, lbls, unks;

            ifmts.IDX = readbin(ifmts.IDX, sas, swapit);
            ifmts.OFF = readbin(ifmts.OFF, sas, swapit);
            ifmts.LEN = readbin(ifmts.LEN, sas, swapit);
            ifmt.push_back(ifmts);

            fmts.IDX = readbin(fmts.IDX, sas, swapit);
            fmts.OFF = readbin(fmts.OFF, sas, swapit);
            fmts.LEN = readbin(fmts.LEN, sas, swapit);

            // #nocov start
            if (debug)
              Rcpp::Rcout << fmts.IDX << ", " << fmts.OFF <<
                ", " << fmts.LEN << std::endl;
            // #nocov end

            fmt.push_back(fmts);

            lbls.IDX = readbin(lbls.IDX, sas, swapit);
            lbls.OFF = readbin(lbls.OFF, sas, swapit);
            lbls.LEN = readbin(lbls.LEN, sas, swapit);

            // #nocov start
            if (debug)
              Rcpp::Rcout << lbls.IDX << ", " << lbls.OFF <<
                ", " << lbls.LEN << std::endl;
            // #nocov end

            lbl.push_back(lbls);

            unks.IDX = readbin(unks.IDX, sas, swapit);
            unks.OFF = readbin(unks.OFF, sas, swapit);
            unks.LEN = readbin(unks.LEN, sas, swapit);

            unk.push_back(unks);

            // #nocov start
            if (debug && (unks.IDX != 0 || unks.OFF != 0 || unks.LEN != 0))
              Rcpp::warning("case3: unk is not 0 as expected, but %d %d %d",
                      unks.IDX, unks.OFF, unks.LEN);
            // #nocov end

            break;
          }

        case 4:
          {
            /* Column Size */

            // #nocov start
            if (debug)
              Rcpp::Rcout << "-------- case 4 "<< sas.tellg() << std::endl;
            // #nocov end

            uint64_t uunk64 = 0;

            if (u64 == 4) {
              k = readbin(k, sas, swapit);
              uunk64 = readbin(uunk64, sas, swapit);
            } else {
              k = readbin((int32_t)k, sas, swapit);
              uunk64 = readbin(static_cast<uint32_t>(uunk64), sas, swapit);
            }

            // #nocov start
            if (debug)
              Rcpp::Rcout << "k " << k << "; uunk64 " << uunk64 << std::endl;
            // #nocov end

            break;
          }

        case 5:
          {
            /* Column Text */

            // #nocov start
            if (debug)
              Rcpp::Rcout << "-------- case 5 "<< sas.tellg() << std::endl;
            // #nocov end

            int16_t len = 0;

            varname_pos.push_back( static_cast<uint64_t>(sas.tellg()) );

            len = readbin(len, sas, swapit);
            unk16 = readbin(unk16, sas, swapit); // 0
            unk16 = readbin(unk16, sas, swapit); // 0
            unk16 = readbin(unk16, sas, swapit); // 0

            if ((PAGE_TYPE != 1024) && (c5first == 0)) {
              unk16 = readbin(unk16, sas, swapit); // 0 |     0 | 27977
              unk16 = readbin(unk16, sas, swapit); // 0 | 15872 | 30064
            }

            if (varname_pos.size() == 1) {

              std::streampos const pos_beg = sas.tellg();
              int8_t tmp = 16; // length of the blank field before the procedure name, 0 without a procedure
              if (!hasproc) tmp = 0;

              // #nocov start
              if (debug)
                Rcpp::Rcout << comprlen << ", "
                            << tmp << ", "
                            << proclen << ", "
                            << swlen << "; "
                            << varname_pos[0]
                            << std::endl;
              // #nocov end

              uint64_t txtpos = varname_pos[0] + 12;

              sas.seekg(static_cast<std::streamoff>(txtpos), sas.beg);

              // compression
              if (comprlen > 0) {
                compression.resize(static_cast<size_t>(comprlen), '\0');
                compression = readstring(compression, sas);

                if (compression.compare("SASYZCRL") == 0)
                  compr = 1;

                if (compression.compare("SASYZCR2") == 0)
                  compr = 2;
              }

              // 16 whitespaces
              std::string empty (static_cast<size_t>(tmp), '\0');
              if (tmp > 0) {
                empty = readstring(empty, sas);
                // #nocov start
                if (debug && empty != "                ")
                  Rcpp::warning("non empty 'empty' string found %s", empty);
                // #nocov end
              }

              // proc that created the file
              if (proclen > 0) {
                proc.resize(static_cast<size_t>(proclen), '\0');
                proc = readstring(proc, sas);
              }

              // data set label
              if (swlen > 0 && todata > 0) {
                sas.seekg(static_cast<std::streamoff>(varname_pos[0] + static_cast<uint64_t>(todata)), sas.beg);
                sw.resize(static_cast<size_t>(swlen), '\0');
                sw = readstring(sw, sas);
              }

              // #nocov start
              if (debug)
                Rcpp::Rcout << "here we go!\n" <<
                  compression << "\n" <<
                    empty << "\n" <<
                      proc << "\n" <<
                        sw << std::endl;
              // #nocov end

              sas.seekg(pos_beg, sas.beg);
            }

            // #nocov start
            if (debug)
              Rcpp::Rcout << "SH_LEN " << potabs[sc].SH_LEN
                          << "; len " << len << std::endl;
            // #nocov end

            break;
          }

        case 6:
          {
            /* Column Name: a text reference and two zero bytes per column */

            // #nocov start
            if (debug)
              Rcpp::Rcout << "-------- case 6 "<< sas.tellg() << std::endl;
            // #nocov end

            int16_t lenremain = 0;

            lenremain = readbin(lenremain, sas, swapit);
            if (debug) Rprintf("lenremain %d \n", lenremain);

            int8_t div = 8;
            lenremain -= 8;

            int32_t cmax = lenremain / div;

            unk16 = readbin(unk16, sas, swapit); // 0
            unk16 = readbin(unk16, sas, swapit); // 0
            unk16 = readbin(unk16, sas, swapit); // 0

            /* Column Name Pointers */
            CN_Poi cnpoi;

            for (int32_t cn = 0; cn < cmax; ++cn) {

              cnpoi.CN_IDX    = readbin(cnpoi.CN_IDX, sas, swapit);
              cnpoi.CN_OFF    = readbin(cnpoi.CN_OFF, sas, swapit);
              cnpoi.CN_LEN    = readbin(cnpoi.CN_LEN, sas, swapit);
              cnpoi.zeros     = readbin(cnpoi.zeros,  sas, swapit);

              cnpois.push_back( cnpoi );

              cnidx.push_back( cnpoi.CN_IDX );
              cnoff.push_back( cnpoi.CN_OFF );
              cnlen.push_back( cnpoi.CN_LEN );
              cnzer.push_back( cnpoi.zeros );

              if (debug) {
                // #nocov start
                Rcpp::Rcout << "CN_IDX " << cnpoi.CN_IDX
                            << "; CN_OFF " << cnpoi.CN_OFF
                            << "; CN_LEN " << cnpoi.CN_LEN
                            << "; zeros " << cnpoi.zeros
                            << "; len " << cn
                            << std::endl;
                // #nocov end
              }

            }

            break;
          }

        case 7:
          {
            /* Column Attributes */

            // #nocov start
            if (debug)
              Rcpp::Rcout << "-------- case 7 "<< sas.tellg()  << std::endl;
            // #nocov end

            int16_t lenremain = 0;
            lenremain = readbin(lenremain, sas, swapit);
            if (debug) Rprintf("lenremain %d \n", lenremain);

            // three 16 bit values, not used
            unk16 = readbin(unk16, sas, swapit); // 0
            unk16 = readbin(unk16, sas, swapit); // 0
            unk16 = readbin(unk16, sas, swapit); // 0

            int8_t divs = 16;
            if (u64 != 4) divs = 12;

            lenremain -= 8;

            int32_t cmax = lenremain / divs;

            /* offset in the row, width, name flag, type (1 numeric, 2 character) */
            std::vector<CN_Att> capois(static_cast<size_t>(std::max(cmax, 0)));

            for (size_t i = 0; i < capois.size(); ++i) {

              if (u64 == 4) {
                capois[i].CN_OFF     = readbin(capois[i].CN_OFF, sas, swapit);
              } else {
                capois[i].CN_OFF     = readbin((int32_t)capois[i].CN_OFF,
                                               sas, swapit);
              }
              capois[i].CN_WID     = readbin(capois[i].CN_WID, sas, swapit);
              capois[i].NM_FLAG    = readbin(capois[i].NM_FLAG, sas, swapit);
              capois[i].CN_TYP     = readbin(capois[i].CN_TYP, sas, swapit);
              capois[i].UNK8       = readbin(capois[i].UNK8, sas, swapit);

              if ((capois[i].CN_TYP >= 1) && (capois[i].CN_TYP <= 2) &&
                  (capois[i].CN_WID >= 0) && // widths are not negative
                  ((uint32_t)capois[i].CN_WID <= std::max(pagesize, 32767U))) {
                // #nocov start
                if (debug)
                  Rcpp::Rcout << "OFF " << capois[i].CN_OFF
                              << "; WID: " << capois[i].CN_WID
                              << "; FLAG " << capois[i].NM_FLAG
                              << "; TYP " << capois[i].CN_TYP
                              << "; UNK8 " << capois[i].UNK8
                              << std::endl;
                // #nocov end

                coloffset.push_back( capois[i].CN_OFF );
                colwidth.push_back( capois[i].CN_WID );
                vartyps.push_back( capois[i].CN_TYP );
              }

            }

            break;
          }

        case 8:
          {

            /* Column List: hash table of the names. Its size is at 2 * il + 10, the
             * entries are at 2 * il + 22, il being the integer length */

            // #nocov start
            if (debug)
              Rcpp::Rcout << "-------- case 8 "<< sas.tellg() << std::endl;
            // #nocov end

            uint64_t const head = u64 == 4 ? 16 : 8;
            uint64_t const len = potabs[sc].SH_LEN;
            int16_t slots = 0;
            if (len >= head + 22) {
              sas.seekg(static_cast<std::streamoff>(pagepos + head + 10), sas.beg);
              slots = readbin(slots, sas, swapit);
            }
            if (slots > 0 && head + 22 + 2 * static_cast<uint64_t>(slots) <= len) {
              sas.seekg(static_cast<std::streamoff>(pagepos + head + 22), sas.beg);
              hash_table.assign(static_cast<size_t>(slots), 0);
              for (int16_t &entry : hash_table)
                entry = readbin(entry, sas, swapit);
            }

            break;
          }

        case 11:
          {

            // #nocov start
            if (debug)
              Rcpp::Rcout << "-------- case 11 "<< sas.tellg() << std::endl;
            // #nocov end

            // declaration of an index: number and columns, 1 based
            uint64_t const word = alignval;
            uint64_t const colspos = 2 * word + 12;
            if (potabs[sc].SH_LEN < colspos + 2)
              break;

            int32_t number = 0;
            number = readbin(number, sas, swapit);

            idxofflen name;
            sas.seekg(static_cast<std::streamoff>(pagepos + 2 * word), sas.beg);
            name.IDX = readbin(name.IDX, sas, swapit);
            name.OFF = readbin(name.OFF, sas, swapit);
            name.LEN = readbin(name.LEN, sas, swapit);
            sas.seekg(static_cast<std::streamoff>(pagepos + colspos), sas.beg);

            uint16_t ncols = 0;
            ncols = readbin(ncols, sas, swapit);
            if (potabs[sc].SH_LEN < colspos + 2 + 2 * static_cast<uint64_t>(ncols))
              break;

            Rcpp::IntegerVector declared(1 + ncols);
            declared[0] = number;
            for (uint16_t i = 0; i < ncols; ++i) {
              uint16_t col = 0;
              col = readbin(col, sas, swapit);
              declared[1 + i] = col;
            }
            indexes.push_back(declared);
            index_ref.push_back(name);

            break;
          }

          // not implemented ----------------------------------------------
        default:
          {

            if (debug) {
              // #nocov start
            Rcpp::Rcout << "---- unimplemented "<< sas.tellg() << std::endl;
            Rcpp::Rcout << "SAS HEX STRING: "  << sas_hex << std::endl;
            Rcpp::Rcout << "rowlength is " << rowlength << std::endl;

            Rcpp::Rcout << "SH_OFF: " << potabs[sc].SH_OFF
                        << "; SH_LEN: " << potabs[sc].SH_LEN
                        << "; COMPR.: " << (int32_t)potabs[sc].COMPRESSION
                        << "; SH_TYPE: " << (int32_t)potabs[sc].SH_TYPE
                        << std::endl;

              // #nocov end
          }

            break;
          }

        }
      }

      // check for deleted rows
      if (PAGE_TYPE == 384 || PAGE_TYPE == 640 || PAGE_TYPE == 1024) {

        std::streampos const start_pos = sas.tellg();

        // bitmap of deleted rows: after page header, subheader pointers, padding to 8 bytes, rows and free bytes
        int64_t const header_bytes = PAGE_BIT_OFFSET + 8;
        int64_t const pointer_bytes = static_cast<int64_t>(SUBHEADER_COUNT) * SUBHEADER_POINTER_LENGTH;
        int64_t const padding = (header_bytes + SUBHEADER_POINTERS_OFFSET + pointer_bytes) % 8;
        int64_t const row_bytes = rowsperpage[pg] * static_cast<int64_t>(rowlength);
        int64_t const bitmap_at = static_cast<int64_t>(pagenumx) + header_bytes + free_bytes +
          padding + pointer_bytes + row_bytes;

        if (debug) {
          // #nocov start
          Rcpp::Rcout << "SUBHEADER_COUNT " << SUBHEADER_COUNT << std::endl;
          Rcpp::Rcout << "rowlength " << rowlength << std::endl;
          Rcpp::Rcout << "read from: " << bitmap_at << std::endl;
          // #nocov end
        }

        sas.seekg(static_cast<std::streamoff>(bitmap_at), sas.beg);

        // one bit per row, the first row is the most significant bit of the first byte
        std::string bitmap(static_cast<size_t>(std::max<int64_t>(0, (rowsperpage[pg] + 7) / 8)), '\0');
        if (!sas.read(&bitmap[0], static_cast<std::streamsize>(bitmap.size())))
          Rcpp::stop("the file ends unexpectedly");

        pagedelmarker[pg] = bitmap;

        sas.seekg(start_pos);

      }

    }

    if (header_only && columns_complete())
      break;
  }

  // in uncompressed files the records follow the subheader pointers of a page
  if (compr == 0) {
    for (R_xlen_t r = 0; r < rids.size(); ++r) {
      // the page number of a damaged index can exceed any integer
      double const page_number = std::floor(rids[r] / 65536.0);
      if (!(page_number >= 1 && page_number <= static_cast<double>(npages)))
        continue;
      size_t const p = static_cast<size_t>(page_number) - 1;
      int64_t const rec = static_cast<int64_t>(rids[r] - page_number * 65536.0);
      int64_t const on_page = rec - page_sc[p];
      if (on_page >= 1 && on_page <= static_cast<int64_t>(rowsperpage[p]))
        ridrows[r] = static_cast<double>(static_cast<int64_t>(totalrowsvec[p]) - static_cast<int64_t>(rowsperpage[p]) + on_page);
    }
  }

  // #nocov start
  if (debug)
    Rcpp::Rcout << "varnames ----------------------------" << std::endl;
  // #nocov end

  // check if vars are selected
  bool selectvars = selectcols_.isNotNull();

  // select vars: either select every var or only matched cases. This will
  // return index positions of the selected variables. If non are selected the
  // index position is cvec

  std::vector<std::string> select_cols;
  if (selectvars) {
    Rcpp::CharacterVector selectcols(selectcols_);
    select_cols = Rcpp::as<std::vector<std::string>>(selectcols);
  }
  std::unordered_set<std::string> const wanted_cols(select_cols.begin(), select_cols.end());

  // every column needs a name and attributes
  if (k < 0 || static_cast<size_t>(k) > cnpois.size() || cnpois.size() > vartyps.size())
    Rcpp::stop("inconsistent column metadata");

  // every row takes at least a byte of the file, row names are 32 bit integers
  if (n < 0 || static_cast<uint64_t>(n) > filesize)
    Rcpp::stop("the number of rows does not match the file size");
  if (n > INT32_MAX)
    Rcpp::stop("data sets with more than %d rows are not supported", INT32_MAX);
  // a row is stored on a single page, also before it is compressed
  if (!sequential && rowlength > pagesize)
    Rcpp::stop("the row length exceeds the page size");

  std::vector<int64_t> cvec, select;

  int64_t selected = 0;
  // look up every name in the hash table the way it is searched: a negative entry
  // was passed by another name. NA without a table or with names it cannot check
  int name_hash_ok = hash_table.empty() ? NA_LOGICAL : 1;

  for (size_t i = 0; i < cnpois.size(); ++i) {

    // #nocov start
    if (debug)
      Rcpp::Rcout << "CN_IDX " << cnpois[i].CN_IDX
                  << "; CN_OFF " << cnpois[i].CN_OFF
                  << "; CN_LEN " << cnpois[i].CN_LEN
                  << "; zeros " << cnpois[i].zeros
                  << std::endl;
    // #nocov end

    if (cnpois[i].CN_LEN < 0)
      Rcpp::stop("inconsistent column metadata");

    uint64_t vpos = 0;
    std::string varname(static_cast<size_t>(cnpois[i].CN_LEN), '\0');
    if (sequential) {
      varname = seq_names[i];
    } else {
      if (cnpois[i].CN_IDX < 0 || static_cast<size_t>(cnpois[i].CN_IDX) >= varname_pos.size())
        Rcpp::stop("invalid text reference in the column metadata");
      vpos = varname_pos[static_cast<size_t>(cnpois[i].CN_IDX)] + static_cast<uint64_t>(cnpois[i].CN_OFF);
      sas.seekg(static_cast<std::streamoff>(vpos), sas.beg);
      varname = readstring(varname, sas);
    }

    uint32_t hash = 0;
    if (name_hash_ok == 1 && !name_hash(varname, encoding == 20, ENDIANNESS == 0, hash))
      name_hash_ok = NA_LOGICAL;

    if (name_hash_ok == 1) {
      uint32_t const slots = static_cast<uint32_t>(hash_table.size());
      uint32_t pos = hash % slots;
      uint32_t const step = std::max((hash / slots) % slots, 1U);
      bool found = false;
      for (uint32_t probe = 0; probe < slots && !found; ++probe) {
        int32_t const entry = hash_table[pos];
        found = static_cast<size_t>(std::abs(entry)) == i + 1;
        if (entry >= 0) break;
        pos = (pos + step) % slots;
      }
      if (!found) name_hash_ok = 0;
    }

    bool keepc = true;

    if(selectvars)  {
      if (wanted_cols.count(varname) > 0) {
        keepc = true;
        cvec.push_back(selected);
        select.push_back(static_cast<int64_t>(i));
        ++selected;
      } else {
        keepc = false;
        cvec.push_back(-1);
      }
    } else {
      keepc = true;
      cvec.push_back(static_cast<int64_t>(i));
      select.push_back(static_cast<int64_t>(i));
    }

    if (keepc && (int16_t)varname.size() == cnpois[i].CN_LEN)
      varnames.push_back(varname);

    // #nocov start
    if (debug)
      Rcpp::Rcout << keepc << " : " << i << " : " << vpos << " : " << varname << std::endl;
    // #nocov end

  }

  // --- begin select rows or cols -----------------------------------

  int64_t nmin = 0, nmax = 0;
  uint64_t nn   = 0;

  // if  selectrows is c(0,0) use full data
  Rcpp::IntegerVector rvec;
  if (selectrows_.isNull()) {
    nmin = 0;
    nmax = n -1;
    // sequences of column and row
    if (nmax >= nmin) {
      rvec = Rcpp::IntegerVector(static_cast<R_xlen_t>(nmax - nmin + 1));
      std::iota(rvec.begin(), rvec.end(), static_cast<int32_t>(nmin));
    }
  } else {
    Rcpp::IntegerVector selectrows(selectrows_);

    // all rows must be available, the selection is sorted
    if (selectrows.size() > 0 && selectrows[selectrows.size() - 1] >= n)
      Rcpp::warning("row > %d selected. Reducing select.rows", n);

    if (!any_keepr(selectrows, -1)) {
      int32_t const nrows = static_cast<int32_t>(n);
      std::vector<int32_t> kept;
      for (R_xlen_t si = 0; si < selectrows.size(); ++si)
        if (selectrows[si] < nrows) kept.push_back(selectrows[si]);
      rvec = Rcpp::IntegerVector(kept.begin(), kept.end());
      if (rvec.size() > 0) {
        nmin = *std::min_element(kept.begin(), kept.end());
        nmax = *std::max_element(kept.begin(), kept.end());
      } else {
        nmin = -1;
        nmax = -1;
      }
    } else {
      nmin = -1;
      nmax = -1;
    }
  }

  // make sure that n is not greater than nmax or nmin
  if (n < nmax)
    nmax = n;
  if (n < nmin)
    nmin = n;

  // otherwise if n == 0 nn would be 1
  if (rvec.size() > 0) nn = static_cast<uint64_t>(rvec.size());

  // #nocov start
  if (debug)
    Rcpp::Rcout << "reading n/nn/nmin/nmax: " << n << "/" << nn << "/" << nmin << "/" << nmax << std::endl;
  // #nocov end

  uint32_t kk = static_cast<uint32_t>(select.size());

  // shrink variables to selected size

  std::vector<int32_t> vartyps_kk, colwidth_kk;

  if (selectcols_.isNotNull()) {
    // reduce to selected
    // keep both vartyps and vartyps_kk
    for(std::size_t i = 0; i < cvec.size(); ++i) {
      if(cvec[i] >= 0) {
        vartyps_kk.push_back(vartyps[i]);
        colwidth_kk.push_back(colwidth[i]);
      }
    }

  } else {
    vartyps_kk = vartyps;
    colwidth_kk = colwidth;
  }

  // --- end select rows or cols -------------------------------------

  std::vector<std::string> informats;
  std::vector<int32_t> fmt_width_kk, fmt_decim_kk, ifmt_width_kk, ifmt_decim_kk;

  if (hasattributes) {

    for (size_t i = 0; i < static_cast<size_t>(k); ++i) {

      if (cvec.at(i) >= 0) {

        /* read formats and labels */
        std::string format = "";
        if (sequential) {
          format = seq_formats[i];
        } else if (i < fmt.size() && fmt[i].LEN > 0) {
          if (fmt[i].IDX < 0 || static_cast<size_t>(fmt[i].IDX) >= varname_pos.size())
            Rcpp::stop("invalid text reference in the column metadata");
          uint64_t fpos = varname_pos[static_cast<size_t>(fmt[i].IDX)] + static_cast<uint64_t>(fmt[i].OFF);
          sas.seekg(static_cast<std::streamoff>(fpos), sas.beg);
          format.resize(static_cast<size_t>(fmt[i].LEN), '\0');
          format = readstring(format, sas);
        }

        std:: string label = "";
        if (sequential) {
          label = seq_labels[i];
        } else if (i < lbl.size() && lbl[i].LEN > 0) {
          if (lbl[i].IDX < 0 || static_cast<size_t>(lbl[i].IDX) >= varname_pos.size())
            Rcpp::stop("invalid text reference in the column metadata");
          uint64_t lpos = varname_pos[static_cast<size_t>(lbl[i].IDX)] + static_cast<uint64_t>(lbl[i].OFF);
          sas.seekg(static_cast<std::streamoff>(lpos), sas.beg);
          label.resize(static_cast<size_t>(lbl[i].LEN), '\0');
          label = readstring(label, sas);
        }

        // #nocov start
        if (debug)
          Rcpp::Rcout << format << " : " << label << std::endl;
        // #nocov end

        std::string informat = "";
        if (sequential) {
          informat = seq_informats[i];
        } else if (i < ifmt.size() && ifmt[i].LEN > 0) {
          if (ifmt[i].IDX < 0 || static_cast<size_t>(ifmt[i].IDX) >= varname_pos.size())
            Rcpp::stop("invalid text reference in the column metadata");
          uint64_t ipos = varname_pos[static_cast<size_t>(ifmt[i].IDX)] + static_cast<uint64_t>(ifmt[i].OFF);
          sas.seekg(static_cast<std::streamoff>(ipos), sas.beg);
          informat.resize(static_cast<size_t>(ifmt[i].LEN), '\0');
          informat = readstring(informat, sas);
        }

        formats.push_back( format );
        informats.push_back( informat );
        labels.push_back( label );
        bool const found = i < fmt_width.size();
        fmt_width_kk.push_back(found ? fmt_width[i] : 0);
        fmt_decim_kk.push_back(found ? fmt_decim[i] : 0);
        ifmt_width_kk.push_back(found ? ifmt_width[i] : 0);
        ifmt_decim_kk.push_back(found ? ifmt_decim[i] : 0);
      }
    }
  }

  // names of composite indexes
  Rcpp::CharacterVector indexnames(static_cast<R_xlen_t>(index_ref.size()));
  for (size_t i = 0; i < index_ref.size(); ++i) {
    idxofflen const &ref = index_ref[i];
    if (ref.LEN <= 0 || ref.OFF < 0 || ref.IDX < 0 || static_cast<size_t>(ref.IDX) >= varname_pos.size())
      continue;
    std::string name(static_cast<size_t>(ref.LEN), '\0');
    uint64_t const at = varname_pos[static_cast<size_t>(ref.IDX)] + static_cast<uint64_t>(ref.OFF);
    sas.seekg(static_cast<std::streamoff>(at), sas.beg);
    indexnames[static_cast<R_xlen_t>(i)] = readstring(name, sas);
  }
  for (size_t i = 0; i < seq_indexnames.size(); ++i)
    indexnames[static_cast<R_xlen_t>(i)] = seq_indexnames[i];

  // 2. fill it with data

  // 1. Create Rcpp::List
  Rcpp::List df(kk);
  for (uint32_t i = 0; i < kk; ++i)
  {
    int32_t const type = vartyps_kk[i];

    switch(type)
    {
    case 1:
      SET_VECTOR_ELT(df, static_cast<R_xlen_t>(i), Rcpp::NumericVector(Rcpp::no_init(static_cast<R_xlen_t>(nn))));
      // numbers wider than a double are not read
      if (colwidth_kk[i] > 8)
        std::fill_n(REAL(VECTOR_ELT(df, static_cast<R_xlen_t>(i))), nn, NA_REAL);
      break;

    default:
      SET_VECTOR_ELT(df, static_cast<R_xlen_t>(i), Rcpp::CharacterVector(Rcpp::no_init(static_cast<R_xlen_t>(nn))));
    break;
    }
  }

  if (debug)
  {
    // #nocov start
    Rcpp::Rcout << "vartyps " << std::endl;
    Rf_PrintValue(Rcpp::wrap(vartyps));
    Rcpp::Rcout << "vartyps_kk " << std::endl;
    Rf_PrintValue(Rcpp::wrap(vartyps_kk));
    Rcpp::Rcout << "coloffset " << std::endl;
    Rf_PrintValue(Rcpp::wrap(coloffset));
    Rcpp::Rcout << "cvec " << std::endl;
    Rf_PrintValue(Rcpp::wrap(cvec));
    // #nocov end
  }

  uint64_t rowwidth = 0, readwidth = 0;
  for (size_t j = 0; j < cvec.size(); ++j) {
    uint64_t const len = column_bytes(colwidth.at(j), vartyps.at(j));
    if (len == 0) continue;

    uint64_t const end = static_cast<uint64_t>(coloffset.at(j)) + len;
    if (coloffset.at(j) < 0 || end > static_cast<uint64_t>(rowlength))
      Rcpp::stop("column exceeds the row length");

    rowwidth = std::max(rowwidth, end);
    if (cvec[j] >= 0) readwidth = std::max(readwidth, end);
  }

  // looked up once instead of for every value
  std::vector<Target> targets;
  Rcpp::List mtype(kk);
  std::vector<int> non_ascii(kk, 0);
  Recoder const rec = recode ? make_recoder(enc) : Recoder();
  std::string converted;
  R_xlen_t replaced = 0;
  for (size_t ord = 0; ord < cvec.size(); ++ord) {
    int32_t const wid = colwidth.at(ord);
    int32_t const typ = vartyps.at(ord);
    if (cvec[ord] < 0 || !((typ == 1 && wid <= 8) || (typ == 2 && wid > 0)))
      continue;

    Target target;
    target.windows = PLATFORM == 50;
    target.col = static_cast<R_xlen_t>(cvec[ord]);
    target.len = static_cast<size_t>(column_bytes(wid, typ));
    target.pos = target.len > 0 ? static_cast<size_t>(coloffset.at(ord)) : 0;
    if (typ == 1) {
      target.numbers = REAL(VECTOR_ELT(df, target.col));
      if (keep_missing) {
        SET_VECTOR_ELT(mtype, target.col, Rcpp::IntegerVector(static_cast<R_xlen_t>(nn), NA_INTEGER));
        target.missing = INTEGER(VECTOR_ELT(mtype, target.col));
      }
    } else {
      target.strings = VECTOR_ELT(df, target.col);
    }
    targets.push_back(target);

    // #nocov start
    if (debug)
      Rcpp::Rcout << "ord/col/wid/typ: " << ord << " : " << target.col << " : " << wid << " : " << typ << std::endl;
    // #nocov end
  }

  std::vector<bool> deleted(static_cast<size_t>(n));
  std::vector<bool> valid(static_cast<size_t>(n));

  // sas provides two modes, compressed and uncompressed data. compressed
  // data has to be uncompressed and consists of always single rows. un-
  // compressed data is unordered aka might have gaps. So we have to be more
  // careful and handle certain offsets.
  // uncompressed data marks deleted rows in a bitmap of the page, compressed
  // data in the compression flag of the subheader pointers.
  if (compr == 0 && !sequential) {

    // #nocov start
    if (debug)
      Rcpp::Rcout << "no compression" << std::endl;
    // #nocov end

    size_t page = 0;
    if (nn == 0) readwidth = 0;
    if (readwidth > static_cast<uint64_t>(sas_size))
      Rcpp::stop("the rows are longer than the file");

    // the rows are read below, like the rows of compressed files
    if (npages > 0 && data_pos.at(0) > static_cast<uint64_t>(sas_size))
      Rcpp::stop("the rows lie outside of the file");

    int64_t i = -1;  // counter output data frame
    uint64_t ii = 0;  // row on the selected page
    for (int64_t iii = 0; iii < n; ++iii) {

      /* nmin is not a c vector starting at 0. i is initialized at -1 so will
       * be 0 once its bigger than nmin. This allows to import only the
       * selected rows. Once nmax is reached, the loop is left.
       */

      bool keepr = false;
      if (!selecting || any_keepr(rvec, iii)) {
        keepr = true;
        ++i;
      }

      if (iii > nmax) break;

      // #nocov start
      if (debug && i == 0)
        Rcpp::Rcout << "row i / ii / iii / keepr: " << i << " " << ii << " " << iii <<" " << keepr << std::endl;
      // #nocov end

      if (pagecount > 0) {

        while (totalrowsvec[page] == 0) {
          ++page;
          ii = 0;

          if (page == npages)
            break;
        }

        if (page >= npages)
          Rcpp::stop("file has fewer rows than expected");

        // the first row of a page, pages without rows are skipped. Its deletion
        // marker is the one of the new page.
        while (page + 1 < npages && totalrowsvec[page] == iii) {
          ++page;
          ii = 0;
        }

        // #nocov start
        if (debug && i == 0)
          Rcpp::Rcout << "page: " << page << std::endl;
        // #nocov end

        // beg handle delmarker
        std::string const& bitmap = pagedelmarker[page];
        deleted[static_cast<size_t>(iii)] = ii / 8 < bitmap.size() &&
          ((static_cast<uint8_t>(bitmap[static_cast<size_t>(ii / 8)]) >> (7 - ii % 8)) & 1) == 1;

        valid[static_cast<size_t>(iii)] = true;
        // end handle delmarker
      }

      // further rows would be read from the free space of the last page
      if (page >= npages || (pagecount > 0 && iii >= totalrows))
        Rcpp::stop("file has fewer rows than expected");

      uint64_t pp = data_pos[page];
      uint64_t pos = pp + rowlength * ii;

      // padding in front of the rows of a mix page
      if (page_type[page] == 512 || page_type[page] == 640) {
        if (mixpad < 1 || mixpad > 8)
          Rcpp::stop("unexpected padding of the rows of the mix page: %d", mixpad);
        pos += static_cast<uint64_t>(mixpad - 1);
      }

      if (keepr && readwidth > 0) {
        // row i of the data frame is the i-th reference
        RowRef ref;
        ref.off = pos;
        ref.len = static_cast<uint32_t>(readwidth);
        ref.compressed = false;
        rowrefs.push_back(ref);
      }

      // check if eof is reached sas.eof() did not work
      if (pos + rowwidth == static_cast<uint64_t>(sas_size)) {
        break;
      }

      ++ii;
    }
  }

  // close file. compressed rows are read from the references found above
  sas.close();

  // like the rows of compressed files, the rows of sequential files are located first
  if ((compr == 1) || (compr == 2) || sequential) {

    // #nocov start
    if (debug)
      Rcpp::Rcout << "compression" << std::endl;
    // #nocov end

    uint64_t const stored = static_cast<uint64_t>(rowrefs.size()) * rowlength;

    // nothing is stored if all selected rows are deleted ones
    if (nn == 0 || (selecting && stored == 0)) readwidth = 0;
    if (readwidth > stored)
      Rcpp::stop("the rows are shorter than their columns");

    // row i of the data frame is the row of the i-th reference. The rows below
    // parsed are read from their references afterwards
    int64_t parsed = 0;

    int64_t i = -1;
    for (int64_t iii = 0; iii < n; ++iii) {

      /* nmin is not a c vector starting at 0. i is initialized at -1 so will
       * be 0 once its bigger than nmin. This allows to import only the
       * selected rows. Once nmax is reached, the loop is left.
       */

      bool keepr = false;
      if (!selecting || any_keepr(rvec, iii)) {
        keepr = true;
        ++i;
      }

      if (iii > nmax) break;

      // only the selected rows are referenced
      if (selecting && !keepr) continue;

      // rows may be padded beyond the last column
      uint64_t const pos = static_cast<uint64_t>(selecting ? static_cast<int64_t>(i) : iii) * rowlength;

      // deleted rows are not stored, the remaining ones stay invalid and missing
      if (rowlength > 0 && pos >= stored) {
        if (keepr) {
          for (uint32_t col = 0; col < kk; ++col) {
            if (TYPEOF(VECTOR_ELT(df, static_cast<R_xlen_t>(col))) == REALSXP)
              REAL(VECTOR_ELT(df, static_cast<R_xlen_t>(col)))[i] = NA_REAL;
          }
        }
        continue;
      }

      // for completeness
      valid[static_cast<size_t>(iii)] = true;
      deleted[static_cast<size_t>(iii)] = false;

      if (keepr && readwidth > 0)
        parsed = static_cast<int64_t>(i) + 1;
    }

    rowrefs.resize(static_cast<size_t>(parsed));
  }

  {
    /* The rows are read in blocks. Once the rows of a block are read, its numeric
     * columns are filled one after another, the values of a column are adjacent.
     * Row i of the data frame is the row of the i-th reference.
     */
    std::vector<Target> num_targets, str_targets;
    for (Target const& target : targets) {
      if (target.numbers != nullptr)
        num_targets.push_back(target);
      else
        str_targets.push_back(target);
    }

    size_t const nrows = rowrefs.size();
    size_t const width = static_cast<size_t>(readwidth);
    size_t const block = 64;
    uint64_t const file_end = static_cast<uint64_t>(static_cast<std::streamoff>(sas_size));

    std::vector<char> rows(nrows > 0 ? block * width : 0);

    std::ifstream file(filePath, std::ios::in | std::ios::binary);
    if (nrows > 0 && !file)
      Rcpp::stop("could not open the file");

    std::string pagebuf;
    uint64_t cached = UINT64_MAX;
    std::string single;
    std::string unc;
    // compressed rows which do not expand to the row length
    int64_t incomplete = 0;

    for (size_t block_start = 0; block_start < nrows; block_start += block) {

      size_t const block_end = std::min(nrows, block_start + block);

      for (size_t r = block_start; r < block_end; ++r) {

        RowRef const& ref = rowrefs[r];
        uint64_t const end = ref.off + ref.len;
        if (ref.off < headersize || end > file_end ||
            (!ref.compressed && ref.len < readwidth))
          Rcpp::stop("a row lies outside of the file");

        // rows are read from a copy of their page
        uint64_t const page = (ref.off - headersize) / pagesize;
        uint64_t const page_start = headersize + page * pagesize;
        const char* src = nullptr;
        if (end <= page_start + pagesize) {
          if (page != cached) {
            uint64_t const page_len = std::min(static_cast<uint64_t>(pagesize), file_end - page_start);
            pagebuf.resize(static_cast<size_t>(page_len));
            file.seekg(static_cast<std::streamoff>(page_start), file.beg);
            if (!file.read(&pagebuf[0], static_cast<std::streamsize>(page_len)))
              Rcpp::stop("the file ends unexpectedly");
            cached = page;
          }
          src = pagebuf.data() + (ref.off - page_start);
        } else {
          single.resize(ref.len);
          file.seekg(static_cast<std::streamoff>(ref.off), file.beg);
          if (!file.read(&single[0], static_cast<std::streamsize>(ref.len)))
            Rcpp::stop("the file ends unexpectedly");
          src = single.data();
        }

        if (ref.compressed) {
          bool const complete = compr == 1 ? SASYZCRL(src, ref.len, rowlength, unc) :
            SASYZCR2(src, ref.len, rowlength, unc);
          if (!complete) ++incomplete;
          src = unc.data();
        }

        std::memcpy(&rows[(r - block_start) * width], src, width);
      }

      for (Target const& target : num_targets)
        parse_numbers(rows.data(), width, block_end - block_start, target,
                      static_cast<R_xlen_t>(block_start), swapit, convert, debug);

      if (!str_targets.empty()) {
        for (size_t r = block_start; r < block_end; ++r)
          parse_row(&rows[(r - block_start) * width], str_targets, static_cast<R_xlen_t>(r), non_ascii,
                    empty_to_na, debug, rec, converted, replaced);
      }

      if ((block_start / block) % 1024 == 0)
        Rcpp::checkUserInterrupt();
    }

    if (incomplete > 0)
      Rcpp::warning("%d compressed rows do not expand to the row length", static_cast<int>(std::min<int64_t>(incomplete, INT32_MAX)));
  }

  if (debug) {
    // #nocov start
    Rcpp::Rcout << nn << " " << kk << std::endl;
    // #nocov end
  }

  // 3. Create a data.frame
  if (nn > 0)
    df.attr("row.names") = rvec;

  if (varnames.size() == kk)
    df.attr("names") = varnames;

  df.attr("class") = "data.frame";

  if (keep_missing) df.attr("mtype") = mtype;

  df.attr("labels") = labels;
  df.attr("formats") = formats;
  df.attr("informats") = informats;
  df.attr("fmt_width") = fmt_width_kk;
  df.attr("fmt_decim") = fmt_decim_kk;
  df.attr("ifmt_width") = ifmt_width_kk;
  df.attr("ifmt_decim") = ifmt_decim_kk;
  df.attr("created") = created;
  df.attr("created2") = created2;
  df.attr("modified") = modified;
  df.attr("modified2") = modified2;
  df.attr("thrdts") = thrdts;

  df.attr("sasfile") = sasfile;
  df.attr("dataset") = dataset;
  df.attr("filetype") = filetype;
  df.attr("compression") = compression;
  df.attr("proc") = proc;
  df.attr("dataset_label") = sw;
  df.attr("bit32") = u64 != 4;
  df.attr("endian") = ENDIANNESS == 0 ? "big" : "little";
  df.attr("name_hash") = Rcpp::LogicalVector::create(name_hash_ok);
  df.attr("sasrel") = sasrel;
  df.attr("sasserv") = sasserv;
  df.attr("osver") = osver;
  df.attr("osmaker") = osmaker;
  df.attr("osname") = osname;
  df.attr("encoding") = enc;

  df.attr("rowcount") = nn;
  df.attr("rowlength") = rowlength;
  df.attr("deleted_rows") = delobs;
  df.attr("colwidth") = colwidth_kk;
  df.attr("vartyps") = vartyps_kk;

  df.attr("headersize") = headersize;
  df.attr("pagesize") = pagesize;
  df.attr("sequential") = sequential;

  df.attr("cvec") = cvec;
  df.attr("rvec") = rvec;
  df.attr("ridrows") = ridrows;
  df.attr("indexes") = indexes;
  df.attr("indexnames") = indexnames;
  df.attr("obs") = static_cast<double>(n);
  df.attr("update_cycle") = static_cast<double>(update_cycle);
  df.attr("deleted") = deleted;
  df.attr("valid") = valid;
  df.attr("non_ascii") = Rcpp::LogicalVector(non_ascii.begin(), non_ascii.end());
  df.attr("recoded") = rec.active();
  df.attr("replaced") = static_cast<double>(replaced);

  if (debug) {
    // #nocov start
    df.attr("cnidx") = cnidx;
    df.attr("cnoff") = cnoff;
    df.attr("cnlen") = cnlen;
    df.attr("cnzer") = cnzer;
    // #nocov end
  }

  return(df);

}
