#include <Rcpp.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>

#include "recode.h"

/* SAS transport files (XPORT), version 5 (TS-140) and 8.
 *
 * Records of 80 bytes. A library header of 3 records, followed by the data sets
 * (members): 5 records of headers, the description of the variables (NAMESTR,
 * 140 bytes each), in version 8 optionally long labels and format names, the
 * observation header and the rows. Every section is padded with blanks to the
 * next record. Integers are big endian, numbers IBM floating point: a sign bit,
 * 7 bits of exponent to the base 16 (excess 64) and 56 bits of fraction.
 * Missing values are ".", "_" or "A" to "Z" followed by zeros.
 */

static const char xpt_magic[] = "HEADER RECORD*******";
static const char xpt_missing[] = ".ABCDEFGHIJKLMNOPQRSTUVWXYZ_";

static std::string xpt_record(const std::string &name) {
  std::string out = xpt_magic;
  out += name;
  out.resize(28, ' ');
  out += "HEADER RECORD!!!!!!!";
  return out;
}

static std::string read_at(std::ifstream &file, int64_t at, int64_t len) {
  std::string out(static_cast<size_t>(len), '\0');
  file.clear();
  file.seekg(at);
  if (len > 0 && !file.read(&out[0], len))
    Rcpp::stop("the file is truncated");
  return out;
}

static uint32_t get_be16(const std::string &buf, size_t at) {
  return (static_cast<uint32_t>(static_cast<uint8_t>(buf[at])) << 8) |
         static_cast<uint32_t>(static_cast<uint8_t>(buf[at + 1]));
}

// text without NUL bytes and trailing blanks
static std::string xpt_text(const std::string &buf, size_t at, size_t len) {
  std::string out;
  for (size_t i = at; i < at + len && i < buf.size(); ++i)
    if (buf[i] != '\0') out += buf[i];
  out.erase(out.find_last_not_of(' ') + 1);
  return out;
}

// the digits of a header field, -1 if there are none
static int64_t xpt_number(const std::string &buf, size_t at, size_t len) {
  int64_t out = -1;
  for (size_t i = at; i < at + len; ++i) {
    if (buf[i] == ' ' || buf[i] == '\0') continue;
    if (buf[i] < '0' || buf[i] > '9' || out > INT64_MAX / 100) return -1;
    out = (out < 0 ? 0 : out) * 10 + (buf[i] - '0');
  }
  return out;
}

// a string as stored, marked as UTF-8 if it is valid, utf8 is unset otherwise
static SEXP xpt_char(const char *s, size_t len, bool &utf8) {
  const unsigned char *const bytes = reinterpret_cast<const unsigned char *>(s);
  size_t i = 0;
  bool valid = true;
  while (i < len && valid) {
    uint32_t cp = 0;
    size_t skip = 1;
    size_t const used = utf8_sequence(bytes + i, len - i, cp, skip);
    valid = used > 0;
    i += used;
  }
  if (!valid) utf8 = false;
  return Rf_mkCharLenCE(s, static_cast<int>(len), valid ? CE_UTF8 : CE_NATIVE);
}

static Rcpp::CharacterVector xpt_strings(const std::vector<std::string> &x, bool &utf8) {
  Rcpp::CharacterVector out(static_cast<R_xlen_t>(x.size()));
  for (size_t i = 0; i < x.size(); ++i)
    SET_STRING_ELT(out, static_cast<R_xlen_t>(i), xpt_char(x[i].data(), x[i].size(), utf8));
  return out;
}

static std::string upper_ascii(std::string x) {
  for (char &c : x)
    if (c >= 'a' && c <= 'z') c = static_cast<char>(c - 'a' + 'A');
  return x;
}

// the member given by its number (1, 2, ...) or, with number 0, by its name.
// rows and cols are NULL or increasing positions starting at 1
// [[Rcpp::export]]
Rcpp::List readxpt(std::string filePath, int number, std::string name, bool convert, SEXP rows_in, SEXP cols_in) {

  std::ifstream file(filePath, std::ios::binary);
  if (!file) Rcpp::stop("could not open the file");
  file.seekg(0, std::ios::end);
  int64_t const size = static_cast<int64_t>(file.tellg());

  std::string const header = size >= 240 ? read_at(file, 0, 80) : std::string();
  int version = 0;
  if (header.compare(0, 48, xpt_record("LIBRARY")) == 0) version = 5;
  if (header.compare(0, 48, xpt_record("LIBV8")) == 0) version = 8;
  if (header.compare(0, 14, "**COMPRESSED**") == 0)
    Rcpp::stop("this is a CPORT file, not a SAS transport (XPORT) file");
  if (version == 0) Rcpp::stop("not a SAS transport (XPORT) file");

  // members start with their own header record, they end at the next one or
  // where another transport file has been appended
  std::string const member5 = xpt_record("MEMBER"), member8 = xpt_record("MEMBV8");
  std::string const library5 = xpt_record("LIBRARY"), library8 = xpt_record("LIBV8");
  std::vector<int64_t> starts, ends;
  std::vector<int> versions;
  std::string chunk;
  for (int64_t at = 0; at + 80 <= size; at += static_cast<int64_t>(chunk.size())) {
    chunk = read_at(file, at, std::min<int64_t>(size - at, 80 * 16384) / 80 * 80);
    for (size_t i = 0; i < chunk.size(); i += 80) {
      if (std::memcmp(&chunk[i], xpt_magic, 20) != 0) continue;
      bool const v5 = std::memcmp(&chunk[i], member5.data(), 48) == 0;
      bool const v8 = std::memcmp(&chunk[i], member8.data(), 48) == 0;
      if (!v5 && !v8 && std::memcmp(&chunk[i], library5.data(), 48) != 0 &&
          std::memcmp(&chunk[i], library8.data(), 48) != 0)
        continue;
      if (ends.size() < starts.size()) ends.push_back(at + static_cast<int64_t>(i));
      if (v5 || v8) {
        starts.push_back(at + static_cast<int64_t>(i));
        versions.push_back(v8 ? 8 : 5);
      }
    }
    Rcpp::checkUserInterrupt();
  }
  if (starts.empty()) Rcpp::stop("the file contains no data set");
  if (ends.size() < starts.size()) ends.push_back(size);

  std::vector<std::string> members;
  for (size_t i = 0; i < starts.size(); ++i)
    members.push_back(starts[i] + 240 <= ends[i] ?
      xpt_text(read_at(file, starts[i] + 160, 80), 8, versions[i] == 8 ? 32 : 8) : std::string());

  size_t pos = members.size();
  if (number > 0) {
    pos = static_cast<size_t>(number) - 1;
  } else {
    for (size_t i = 0; i < members.size() && pos == members.size(); ++i)
      if (upper_ascii(members[i]) == upper_ascii(name)) pos = i;
  }
  if (pos >= members.size()) {
    if (number > 0) Rcpp::stop("there is no member %d in the file", number);
    Rcpp::stop("there is no member %s in the file", name);
  }

  int64_t const start = starts[pos];
  int64_t const end = ends[pos];
  version = versions[pos];
  if (end - start < 400) Rcpp::stop("the file is truncated");

  std::string const head = read_at(file, start, 400);
  int64_t const namestr_size = xpt_number(head, 74, 4);
  int64_t const k = xpt_number(head, 320 + 48, 10);
  if ((namestr_size != 136 && namestr_size != 140) || k < 0 || k > (end - start - 400) / namestr_size)
    Rcpp::stop("invalid header of the member");

  int64_t at = start + 400;
  std::string const namestrs = read_at(file, at, k * namestr_size);
  size_t const nvar = static_cast<size_t>(k);

  std::vector<std::string> names(nvar), labels(nvar), format(nvar), informat(nvar);
  std::vector<int> type(nvar), width(nvar), fwidth(nvar), fdecimals(nvar), iwidth(nvar), idecimals(nvar), justify(nvar);
  std::vector<int64_t> offset(nvar);
  int64_t total = 0;

  for (size_t j = 0; j < nvar; ++j) {
    size_t const s = j * static_cast<size_t>(namestr_size);
    type[j] = static_cast<int>(get_be16(namestrs, s));
    width[j] = static_cast<int>(get_be16(namestrs, s + 4));
    names[j] = xpt_text(namestrs, s + 8, 8);
    labels[j] = xpt_text(namestrs, s + 16, 40);
    format[j] = xpt_text(namestrs, s + 56, 8);
    fwidth[j] = static_cast<int>(get_be16(namestrs, s + 64));
    fdecimals[j] = static_cast<int>(get_be16(namestrs, s + 66));
    justify[j] = static_cast<int>(get_be16(namestrs, s + 68));
    informat[j] = xpt_text(namestrs, s + 72, 8);
    iwidth[j] = static_cast<int>(get_be16(namestrs, s + 80));
    idecimals[j] = static_cast<int>(get_be16(namestrs, s + 82));
    // the values follow each other in the order of the variables. The position
    // stored in bytes 84 to 87 does not match this in every file
    offset[j] = total;
    // some writers of version 5 files keep a long name here, too
    std::string const long_name = xpt_text(namestrs, s + 88, 32);
    if (!long_name.empty() && (version == 8 || upper_ascii(long_name.substr(0, 8)) == upper_ascii(names[j])))
      names[j] = long_name;
    if ((type[j] != 1 && type[j] != 2) || width[j] < 1 || (type[j] == 1 && width[j] > 8))
      Rcpp::stop("invalid variable description");
    total += width[j];
  }

  at += (k * namestr_size + 79) / 80 * 80;

  // version 8 stores long labels and format names in a section of their own
  std::string record = at + 80 <= end ? read_at(file, at, 80) : std::string(80, '\0');
  bool const v9 = record.compare(0, 48, xpt_record("LABELV9")) == 0;
  if (v9 || record.compare(0, 48, xpt_record("LABELV8")) == 0) {
    // only the first number counts, some writers add another one
    size_t const first = record.find_first_not_of(' ', 48);
    int64_t const entries = first == std::string::npos ? -1 :
      xpt_number(record, first, std::min<size_t>(record.find(' ', first), 80) - first);
    if (entries < 0) Rcpp::stop("invalid label section");
    at += 80;
    int64_t const section = at;
    for (int64_t i = 0; i < entries; ++i) {
      size_t fields = v9 ? 5 : 3;
      if (at + static_cast<int64_t>(2 * fields) > end) Rcpp::stop("invalid label section");
      std::string const lengths = read_at(file, at, static_cast<int64_t>(2 * fields));
      uint32_t const var = get_be16(lengths, 0);
      if (var < 1 || var > nvar) Rcpp::stop("invalid label section");

      // some writers leave out the format lengths for variables with only a long label
      int64_t const name_length = static_cast<int64_t>(names[var - 1].size());
      if (v9 && at + 10 + name_length <= end && read_at(file, at + 10, name_length) != names[var - 1] &&
          read_at(file, at + 6, name_length) == names[var - 1])
        fields = 3;
      at += static_cast<int64_t>(2 * fields);

      std::string strings[4];
      for (size_t f = 0; f + 1 < fields; ++f) {
        int64_t const len = get_be16(lengths, 2 * f + 2);
        if (at + len > end) Rcpp::stop("invalid label section");
        strings[f] = xpt_text(read_at(file, at, len), 0, static_cast<size_t>(len));
        at += len;
      }
      names[var - 1] = strings[0];
      if (!strings[1].empty()) labels[var - 1] = strings[1];
      // given as in SAS, e.g. MYFORMAT8.2, width and decimals are in the description
      for (size_t f = 2; f < 4; ++f) {
        if (strings[f].empty()) continue;
        std::string full = strings[f];
        size_t const dot = full.rfind('.');
        if (dot != std::string::npos) {
          full.erase(dot);
          full.erase(full.find_last_not_of("0123456789") + 1);
        }
        if (!full.empty()) (f == 2 ? format : informat)[var - 1] = full;
      }
    }
    at = section + (at - section + 79) / 80 * 80;
    record = at + 80 <= end ? read_at(file, at, 80) : std::string(80, '\0');
  }

  if (record.compare(0, 48, xpt_record(version == 8 ? "OBSV8" : "OBS")) != 0)
    Rcpp::stop("the observation header is missing");
  int64_t const stored = version == 8 ? xpt_number(record, 48, 15) : -1;
  at += 80;

  int64_t const row_length = total;
  int64_t const available = end - at;
  int64_t n = row_length > 0 ? available / row_length : 0;

  // SAS counts deleted rows, which are not stored, so the count can be too large.
  // Blank rows in the last record are the padding without a count, and also with
  // one if there are numbers, which are never blank
  if (stored > 0 && stored < n) n = stored;
  bool const numbers_present = std::find(type.begin(), type.end(), 1) != type.end();
  if (stored <= 0 || numbers_present) {
    while (n > 0 && (n - 1) * row_length > available - 80 &&
           read_at(file, at + (n - 1) * row_length, row_length).find_first_not_of(' ') == std::string::npos)
      --n;
  }
  if (stored > n)
    Rcpp::warning("the header counts %d rows, the file holds %d. SAS counts deleted rows there, "
                  "otherwise the file is truncated", stored, n);
  if (n > INT32_MAX) Rcpp::stop("data sets with more than %d rows are not supported", INT32_MAX);

  // anything but padding behind the rows means that something is wrong
  if (size % 80 != 0)
    Rcpp::warning("the file does not consist of complete records, it may be truncated");
  int64_t const rest = available - n * row_length;
  if (rest > 0 && read_at(file, at + n * row_length, rest).find_first_not_of(std::string(" \0", 2)) != std::string::npos)
    Rcpp::warning("the file contains data behind the last row which is not read");

  // the selected rows and columns, rows which do not exist are ignored
  bool const all_rows = rows_in == R_NilValue;
  std::vector<int64_t> wanted;
  if (!all_rows) {
    Rcpp::NumericVector const given(rows_in);
    if (given.size() > 0 && given[given.size() - 1] > static_cast<double>(n))
      Rcpp::warning("row > %d selected. Reducing select_rows", static_cast<int>(n));
    for (double const row : given)
      if (row >= 1 && row <= static_cast<double>(n)) wanted.push_back(static_cast<int64_t>(row) - 1);
  }
  std::vector<size_t> cols;
  if (cols_in == R_NilValue) {
    for (size_t j = 0; j < nvar; ++j) cols.push_back(j);
  } else {
    Rcpp::IntegerVector const given(cols_in);
    for (int const col : given)
      if (col >= 1 && static_cast<size_t>(col) <= nvar) cols.push_back(static_cast<size_t>(col) - 1);
  }
  int64_t const selected = all_rows ? n : static_cast<int64_t>(wanted.size());

  R_xlen_t const rows = static_cast<R_xlen_t>(selected);
  Rcpp::List data(static_cast<R_xlen_t>(cols.size())), kinds(static_cast<R_xlen_t>(cols.size()));
  std::vector<double *> numbers(nvar, nullptr);
  std::vector<int *> missing(nvar, nullptr);
  for (size_t pick = 0; pick < cols.size(); ++pick) {
    size_t const j = cols[pick];
    R_xlen_t const col = static_cast<R_xlen_t>(pick);
    if (type[j] == 1) {
      Rcpp::NumericVector value = Rcpp::no_init(rows);
      Rcpp::IntegerVector kind(rows, NA_INTEGER);
      numbers[j] = value.begin();
      missing[j] = kind.begin();
      data[col] = value;
      kinds[col] = kind;
    } else {
      data[col] = Rcpp::CharacterVector(rows);
    }
  }

  bool utf8 = true;
  bool unknown = false;
  int64_t const per_chunk = row_length > 0 ? std::max<int64_t>(1, 1048576 / row_length) : 1;
  std::string value;

  // out and last are positions in the result
  for (int64_t out = 0, last = 0; out < selected; out = last) {
    int64_t const first_row = all_rows ? out : wanted[static_cast<size_t>(out)];
    int64_t const count = std::min(per_chunk, n - first_row);
    if (all_rows) {
      last = out + count;
    } else {
      last = out;
      while (last < selected && wanted[static_cast<size_t>(last)] < first_row + count) ++last;
    }
    chunk = read_at(file, at + first_row * row_length, count * row_length);

    for (size_t pick = 0; pick < cols.size(); ++pick) {
      size_t const j = cols[pick];
      size_t const w = static_cast<size_t>(width[j]);
      SEXP const column = data[static_cast<R_xlen_t>(pick)];

      for (int64_t i = out; i < last; ++i) {
        R_xlen_t const row = static_cast<R_xlen_t>(i);
        int64_t const source = all_rows ? i : wanted[static_cast<size_t>(i)];
        const char *const field = chunk.data() + (source - first_row) * row_length + offset[j];

        if (type[j] == 1) {
          uint8_t const first = static_cast<uint8_t>(field[0]);
          uint64_t fraction = 0;
          for (size_t b = 1; b < 8; ++b)
            fraction = (fraction << 8) | (b < w ? static_cast<uint8_t>(field[b]) : 0u);

          if (fraction == 0 && (first & 0x7F) != 0) {
            const char *const code = std::strchr(xpt_missing, first);
            double result = NA_REAL;
            if (code == nullptr) {
              unknown = true;
            } else {
              int const kind = static_cast<int>(code - xpt_missing);
              // .I and .M
              if (convert && kind == 9) result = R_PosInf;
              else if (convert && kind == 13) result = R_NegInf;
              else missing[j][row] = kind;
            }
            numbers[j][row] = result;
          } else {
            double const x = std::ldexp(static_cast<double>(fraction), 4 * ((first & 0x7F) - 64) - 56);
            numbers[j][row] = (first & 0x80) ? -x : x;
          }

        } else {
          size_t len = w;
          while (len > 0 && (field[len - 1] == ' ' || field[len - 1] == '\0')) --len;
          if (std::memchr(field, '\0', len) == nullptr) {
            SET_STRING_ELT(column, row, xpt_char(field, len, utf8));
          } else {
            value.assign(field, len);
            for (char &c : value)
              if (c == '\0') c = ' ';
            SET_STRING_ELT(column, row, xpt_char(value.data(), len, utf8));
          }
        }
      }
    }
    Rcpp::checkUserInterrupt();
  }

  if (unknown) Rcpp::warning("the file contains unknown kinds of missing values, they are read as NA");

  std::string const first_record = read_at(file, start + 160, 80);
  std::string const second = read_at(file, start + 240, 80);
  std::string const library = read_at(file, 80, 80);
  // behind the name of the data set follow "SASDATA ", release and system
  size_t const software = version == 8 ? 48 : 24;

  // metadata of the selected variables only
  std::vector<std::string> sel_names, sel_labels, sel_format, sel_informat;
  std::vector<int> sel_type, sel_width, sel_fwidth, sel_fdecimals, sel_iwidth, sel_idecimals, sel_justify;
  for (size_t const j : cols) {
    sel_names.push_back(names[j]);
    sel_labels.push_back(labels[j]);
    sel_format.push_back(format[j]);
    sel_informat.push_back(informat[j]);
    sel_type.push_back(type[j]);
    sel_width.push_back(width[j]);
    sel_fwidth.push_back(fwidth[j]);
    sel_fdecimals.push_back(fdecimals[j]);
    sel_iwidth.push_back(iwidth[j]);
    sel_idecimals.push_back(idecimals[j]);
    sel_justify.push_back(justify[j]);
  }

  Rcpp::CharacterVector const out_names = xpt_strings(sel_names, utf8);
  Rcpp::CharacterVector const out_labels = xpt_strings(sel_labels, utf8);
  Rcpp::CharacterVector const out_format = xpt_strings(sel_format, utf8);
  Rcpp::CharacterVector const out_informat = xpt_strings(sel_informat, utf8);
  Rcpp::CharacterVector const out_members = xpt_strings(members, utf8);
  Rcpp::CharacterVector const out_label = xpt_strings({xpt_text(second, 32, 40)}, utf8);

  Rcpp::List out = Rcpp::List::create(
    Rcpp::Named("data") = data,
    Rcpp::Named("missing") = kinds,
    Rcpp::Named("names") = out_names,
    Rcpp::Named("labels") = out_labels,
    Rcpp::Named("format") = out_format,
    Rcpp::Named("format_width") = sel_fwidth,
    Rcpp::Named("format_decimals") = sel_fdecimals,
    Rcpp::Named("informat") = out_informat,
    Rcpp::Named("informat_width") = sel_iwidth,
    Rcpp::Named("informat_decimals") = sel_idecimals,
    Rcpp::Named("type") = sel_type,
    Rcpp::Named("width") = sel_width,
    Rcpp::Named("rows") = static_cast<int>(selected),
    Rcpp::Named("members") = out_members,
    Rcpp::Named("member") = static_cast<int>(pos) + 1,
    Rcpp::Named("dataset_label") = out_label,
    Rcpp::Named("created") = xpt_text(head, 224, 16),
    Rcpp::Named("modified") = xpt_text(second, 0, 16),
    Rcpp::Named("version") = version,
    Rcpp::Named("utf8") = utf8
  );
  // a list holds at most 20 elements in create()
  out["sasfile"] = xpt_text(library, 16, 8);
  out["sasrel"] = xpt_text(first_record, software, 8);
  out["osname"] = xpt_text(first_record, software + 8, 8);
  out["filetype"] = xpt_text(second, 72, 8);
  out["rowlength"] = static_cast<double>(row_length);
  out["justify"] = sel_justify;
  return out;
}

// the IBM floating point bytes of x, returns -1 if x is too large for the format
// and 1 if it is too close to zero
static int to_ibm(double x, int kind, uint8_t *out) {
  std::memset(out, 0, 8);
  if (std::isnan(x)) {
    out[0] = static_cast<uint8_t>(xpt_missing[kind >= 0 && kind <= 27 ? kind : 0]);
    return 0;
  }
  if (std::isinf(x)) {
    out[0] = x > 0 ? 'I' : 'M';
    return 0;
  }
  if (x == 0) return 0;

  int binary = 0;
  double const mantissa = std::frexp(std::fabs(x), &binary);
  // the exponent to the base 16, rounded up
  int const exponent = binary > 0 ? (binary + 3) / 4 : -(-binary / 4);
  if (exponent > 63) {
    out[0] = '.';
    return -1;
  }
  if (exponent < -64) return 1;

  uint64_t const fraction = static_cast<uint64_t>(std::ldexp(mantissa, 56)) >> (4 * exponent - binary);
  out[0] = static_cast<uint8_t>((x < 0 ? 128 : 0) + exponent + 64);
  for (int b = 1; b < 8; ++b)
    out[b] = static_cast<uint8_t>(fraction >> (8 * (7 - b)));
  return 0;
}

static void put_be16(std::string &buf, size_t at, uint32_t value) {
  buf[at] = static_cast<char>((value >> 8) & 0xFF);
  buf[at + 1] = static_cast<char>(value & 0xFF);
}

// at most len bytes of value at position at
static void put_text(std::string &buf, size_t at, size_t len, const std::string &value) {
  buf.replace(at, std::min(len, value.size()), value, 0, std::min(len, value.size()));
}

static void write_padded(std::ofstream &file, std::string section) {
  section.resize((section.size() + 79) / 80 * 80, ' ');
  file.write(section.data(), static_cast<std::streamsize>(section.size()));
}

// members: one list per data set, prepared by write_xpt()
// [[Rcpp::export]]
void writexpt(std::string filePath, int version, std::string stamp, Rcpp::List members) {

  std::ofstream file(filePath, std::ios::binary | std::ios::trunc);
  if (!file) Rcpp::stop("could not open the file for writing");

  std::string const zeros(30, '0');
  std::string const host = "9.4     Linux   ";

  write_padded(file, xpt_record(version == 8 ? "LIBV8" : "LIBRARY") + zeros);
  write_padded(file, "SAS     SAS     SASLIB  " + host + std::string(24, ' ') + stamp);
  write_padded(file, stamp);

  for (R_xlen_t m = 0; m < members.size(); ++m) {
    Rcpp::List const member(static_cast<SEXP>(members[m]));
    std::string const name = Rcpp::as<std::string>(member["name"]);
    std::string const label = Rcpp::as<std::string>(member["label"]);
    int64_t const n = Rcpp::as<int>(member["rows"]);
    Rcpp::List const data = member["data"];
    Rcpp::List const kinds = member["missing"];
    Rcpp::CharacterVector const names = member["names"], labels = member["labels"];
    Rcpp::CharacterVector const format = member["format"], format_full = member["format_full"];
    Rcpp::CharacterVector const informat = member["informat"], informat_full = member["informat_full"];
    Rcpp::IntegerVector const fwidth = member["format_width"], fdecimals = member["format_decimals"];
    Rcpp::IntegerVector const iwidth = member["informat_width"], idecimals = member["informat_decimals"];
    Rcpp::IntegerVector const colwidth = member["colwidth"], justify = member["justify"];
    std::string const type = Rcpp::as<std::string>(member["type"]);

    size_t const nvar = static_cast<size_t>(data.size());
    std::vector<size_t> width(nvar), offset(nvar);
    std::vector<const double *> numbers(nvar, nullptr);
    std::vector<const int *> missing(nvar, nullptr);
    std::vector<SEXP> strings(nvar, R_NilValue);
    uint8_t ibm[8];
    size_t row_length = 0;

    for (size_t j = 0; j < nvar; ++j) {
      R_xlen_t const col = static_cast<R_xlen_t>(j);
      SEXP const x = data[col];
      if (TYPEOF(x) == STRSXP) {
        strings[j] = x;
        width[j] = static_cast<size_t>(colwidth[col]);
      } else {
        numbers[j] = REAL(x);
        SEXP const kind = kinds[col];
        if (TYPEOF(kind) == INTSXP) missing[j] = INTEGER(kind);
        width[j] = 8;
        // shorter numbers drop the last bytes, only if nothing is lost
        if (colwidth[col] >= 2 && colwidth[col] < 8) {
          size_t const wanted = static_cast<size_t>(colwidth[col]);
          bool fits = true;
          for (int64_t i = 0; i < n && fits; ++i) {
            to_ibm(numbers[j][i], missing[j] ? missing[j][i] : 0, ibm);
            for (size_t b = wanted; b < 8; ++b)
              if (ibm[b] != 0) fits = false;
          }
          if (fits) width[j] = wanted;
        }
      }
      offset[j] = row_length;
      row_length += width[j];
    }

    write_padded(file, xpt_record(version == 8 ? "MEMBV8" : "MEMBER") + "000000000000000001600000000140");
    write_padded(file, xpt_record(version == 8 ? "DSCPTV8" : "DSCRPTR") + zeros);

    std::string descriptor(80, ' ');
    put_text(descriptor, 0, 8, "SAS     ");
    if (version == 8) {
      put_text(descriptor, 8, 32, name);
      put_text(descriptor, 40, 40, "SASDATA " + host + stamp);
    } else {
      put_text(descriptor, 8, 8, name);
      put_text(descriptor, 16, 24, "SASDATA " + host);
      put_text(descriptor, 64, 16, stamp);
    }
    write_padded(file, descriptor);

    std::string second(80, ' ');
    put_text(second, 0, 16, stamp);
    put_text(second, 32, 40, label);
    put_text(second, 72, 8, type);
    write_padded(file, second);

    std::string count = std::to_string(nvar);
    count.insert(0, 10 - std::min<size_t>(count.size(), 10), '0');
    write_padded(file, xpt_record(version == 8 ? "NAMSTV8" : "NAMESTR") + count + std::string(20, '0'));

    std::string namestrs;
    std::string section;
    int64_t listed = 0;
    bool long_format = false;
    for (R_xlen_t j = 0; j < static_cast<R_xlen_t>(nvar); ++j)
      if (Rf_length(STRING_ELT(format, j)) > 8 || Rf_length(STRING_ELT(informat, j)) > 8) long_format = true;

    for (size_t j = 0; j < nvar; ++j) {
      R_xlen_t const col = static_cast<R_xlen_t>(j);
      std::string const var_name = CHAR(STRING_ELT(names, col));
      std::string const var_label = CHAR(STRING_ELT(labels, col));
      std::string const var_format = CHAR(STRING_ELT(format, col));
      std::string const var_informat = CHAR(STRING_ELT(informat, col));

      std::string namestr(140, '\0');
      put_be16(namestr, 0, strings[j] == R_NilValue ? 1 : 2);
      put_be16(namestr, 4, static_cast<uint32_t>(width[j]));
      put_be16(namestr, 6, static_cast<uint32_t>(j + 1));
      namestr.replace(8, 8, 8, ' ');
      namestr.replace(16, 40, 40, ' ');
      namestr.replace(56, 8, 8, ' ');
      namestr.replace(72, 8, 8, ' ');
      put_text(namestr, 8, 8, var_name);
      put_text(namestr, 16, 40, var_label);
      put_text(namestr, 56, 8, var_format);
      put_be16(namestr, 64, static_cast<uint32_t>(fwidth[col]));
      put_be16(namestr, 66, static_cast<uint32_t>(fdecimals[col]));
      put_be16(namestr, 68, static_cast<uint32_t>(justify[col]));
      put_text(namestr, 72, 8, var_informat);
      put_be16(namestr, 80, static_cast<uint32_t>(iwidth[col]));
      put_be16(namestr, 82, static_cast<uint32_t>(idecimals[col]));
      put_be16(namestr, 84, static_cast<uint32_t>(offset[j] >> 16));
      put_be16(namestr, 86, static_cast<uint32_t>(offset[j] & 0xFFFF));
      if (version == 8) {
        namestr.replace(88, 32, 32, ' ');
        put_text(namestr, 88, 32, var_name);
        // lengths of label, format and informat names, SAS counts 1 for none
        put_be16(namestr, 120, static_cast<uint32_t>(std::max<size_t>(1, var_label.size())));
        put_be16(namestr, 122, static_cast<uint32_t>(std::max<size_t>(1, var_format.size())));
        put_be16(namestr, 124, static_cast<uint32_t>(std::max<size_t>(1, var_informat.size())));
      }
      namestrs += namestr;

      if (version == 8 && (var_label.size() > 40 || var_format.size() > 8 || var_informat.size() > 8)) {
        std::vector<std::string> values = {var_name, var_label};
        if (long_format) {
          // as SAS does, "." stands for none
          std::string const full = CHAR(STRING_ELT(format_full, col));
          std::string const ifull = CHAR(STRING_ELT(informat_full, col));
          values.push_back(full.empty() ? "." : full);
          values.push_back(ifull.empty() ? "." : ifull);
        }
        std::string entry(2 + 2 * values.size(), '\0');
        put_be16(entry, 0, static_cast<uint32_t>(j + 1));
        for (size_t f = 0; f < values.size(); ++f)
          put_be16(entry, 2 + 2 * f, static_cast<uint32_t>(values[f].size()));
        for (std::string const &value : values) entry += value;
        section += entry;
        ++listed;
      }
    }
    write_padded(file, namestrs);

    if (listed > 0) {
      write_padded(file, xpt_record(long_format ? "LABELV9" : "LABELV8") + std::to_string(listed));
      write_padded(file, section);
    }

    std::string obs = zeros;
    if (version == 8 && n > 0) {
      obs = std::to_string(n);
      obs.insert(0, 15 - std::min<size_t>(obs.size(), 15), ' ');
    }
    write_padded(file, xpt_record(version == 8 ? "OBSV8" : "OBS") + obs);

    std::vector<bool> too_large(nvar, false), too_small(nvar, false);
    int64_t const per_chunk = row_length > 0 ? std::max<int64_t>(1, 1048576 / static_cast<int64_t>(row_length)) : 1;
    std::string chunk;
    bool blank = false;

    for (int64_t done = 0; done < n && row_length > 0; done += per_chunk) {
      int64_t const rows = std::min(per_chunk, n - done);
      chunk.assign(static_cast<size_t>(rows) * row_length, ' ');

      for (size_t j = 0; j < nvar; ++j) {
        char *field = &chunk[offset[j]];
        for (int64_t i = 0; i < rows; ++i, field += row_length) {
          R_xlen_t const row = static_cast<R_xlen_t>(done + i);
          if (strings[j] == R_NilValue) {
            int const res = to_ibm(numbers[j][row], missing[j] ? missing[j][row] : 0, ibm);
            if (res < 0) too_large[j] = true;
            if (res > 0) too_small[j] = true;
            std::memcpy(field, ibm, width[j]);
          } else {
            SEXP const value = STRING_ELT(strings[j], row);
            if (value != NA_STRING)
              std::memcpy(field, CHAR(value), std::min(width[j], static_cast<size_t>(Rf_length(value))));
          }
        }
      }
      blank = chunk.find_first_not_of(' ', chunk.size() - row_length) == std::string::npos;
      file.write(chunk.data(), static_cast<std::streamsize>(chunk.size()));
      Rcpp::checkUserInterrupt();
    }

    int64_t const bytes = n * static_cast<int64_t>(row_length);
    int64_t const padding = (80 - bytes % 80) % 80;
    file.write(std::string(static_cast<size_t>(padding), ' ').data(), static_cast<std::streamsize>(padding));

    for (size_t j = 0; j < nvar; ++j) {
      const char *const column = CHAR(STRING_ELT(names, static_cast<R_xlen_t>(j)));
      if (too_large[j]) Rcpp::warning("%s: numbers too large for the format are written as missing", column);
      if (too_small[j]) Rcpp::warning("%s: numbers too close to zero for the format are written as 0", column);
    }
    // version 5 has no row count, a blank row at the end cannot be told from the padding
    if (version == 5 && blank && (n - 1) * static_cast<int64_t>(row_length) > bytes + padding - 80)
      Rcpp::warning("blank rows at the end of %s are lost in version 5", name);
  }

  file.flush();
  if (!file) Rcpp::stop("could not write the file");
}
