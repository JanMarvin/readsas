#ifndef TRANSPORT_H
#define TRANSPORT_H

// shared by the XPORT and CPORT code

#include <Rcpp.h>

#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>

#include "recode.h"

static const char xpt_missing[] = ".ABCDEFGHIJKLMNOPQRSTUVWXYZ_";

// a string as stored, marked as UTF-8 if it is valid, utf8 is unset otherwise
inline SEXP xpt_char(const char *s, size_t len, bool &utf8) {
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

inline Rcpp::CharacterVector xpt_strings(const std::vector<std::string> &x, bool &utf8) {
  Rcpp::CharacterVector out(static_cast<R_xlen_t>(x.size()));
  for (size_t i = 0; i < x.size(); ++i)
    SET_STRING_ELT(out, static_cast<R_xlen_t>(i), xpt_char(x[i].data(), x[i].size(), utf8));
  return out;
}

// a character value without padding, NUL bytes become blanks
inline SEXP field_char(const char *field, size_t len, bool &utf8, std::string &buffer) {
  while (len > 0 && (field[len - 1] == ' ' || field[len - 1] == '\0')) --len;
  if (std::memchr(field, '\0', len) == nullptr) return xpt_char(field, len, utf8);
  buffer.assign(field, len);
  for (char &c : buffer)
    if (c == '\0') c = ' ';
  return xpt_char(buffer.data(), len, utf8);
}

// an IBM floating point number of w bytes
inline void from_ibm(const char *field, size_t w, bool convert, double &number, int &missing, bool &unknown) {
  uint8_t const first = static_cast<uint8_t>(field[0]);
  uint64_t fraction = 0;
  for (size_t b = 1; b < 8; ++b)
    fraction = (fraction << 8) | (b < w ? static_cast<uint8_t>(field[b]) : 0u);

  if (fraction == 0 && (first & 0x7F) != 0) {
    const char *const code = std::strchr(xpt_missing, first);
    number = NA_REAL;
    if (code == nullptr) {
      unknown = true;
      return;
    }
    int const kind = static_cast<int>(code - xpt_missing);
    // .I and .M
    if (convert && kind == 9) number = R_PosInf;
    else if (convert && kind == 13) number = R_NegInf;
    else missing = kind;
    return;
  }
  double const x = std::ldexp(static_cast<double>(fraction), 4 * ((first & 0x7F) - 64) - 56);
  number = (first & 0x80) ? -x : x;
}

// the IBM floating point bytes of x, returns -1 if x is too large for the format
// and 1 if it is too close to zero
inline int to_ibm(double x, int kind, uint8_t *out) {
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
  // reading rounds the largest numbers of the format up to 16^63
  if (std::fabs(x) == std::ldexp(1.0, 252)) {
    std::memset(out, 0xFF, 8);
    out[0] = x < 0 ? 0xFF : 0x7F;
    return 0;
  }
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

#endif
