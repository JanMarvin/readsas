/*
 * Copyright (C) 2020-2021, 2023-2026 Jan Marvin Garbuszus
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

#include <algorithm>
#include <cmath>
#include <cstring>
#include <stdint.h>
#include <string>
#include <fstream>
#include <vector>

#include "sas.h"

// numbers of big endian files are swapped when they are put into a buffer, set at the
// start of each file
static bool put_swapped = false;

template <typename T>
static void put(std::string &buffer, size_t offset, T value) {
  if (put_swapped) value = swap_endian(value);
  std::memcpy(&buffer[offset], &value, sizeof(T));
}

// Observation index of compressed files: a page per leaf, with a root page in
// front if there are several leaves. A leaf holds {last observation, page,
// pointer} for every page with rows, the root {last observation, leaf page}.
// Observation numbers are big endian. Entries are stored back to front.
static std::vector<std::string> obs_index(const std::vector<uint64_t> &last_obs, const std::vector<uint32_t> &obs_page,
                                          const std::vector<uint16_t> &obs_pos, uint32_t root_at, uint32_t first_leaf,
                                          uint32_t pages, uint32_t page_size, uint32_t il, uint32_t page_mask) {
  uint32_t const page_header = il == 4 ? 24 : 40;
  uint32_t const po = page_header - 8;
  size_t const reserved = il == 4 ? 28 : 48;
  size_t const end = std::min<uint32_t>(page_size, 32767);
  size_t const leaf_size = 8 + il + 2, root_size = 8 + il;
  size_t const per_leaf = (end - reserved) / leaf_size - 1;
  size_t const count = last_obs.size();
  size_t const leaves = (count + per_leaf - 1) / per_leaf;

  // deeper trees are not written
  if (leaves > (end - reserved) / (root_size + 2))
    return std::vector<std::string>();

  size_t const first = leaves > 1 ? 1 : 0;
  std::vector<std::string> out(leaves + first, std::string(page_size, '\0'));

  auto put_key = [](std::string &buf, size_t at, uint64_t value) {
    for (uint32_t b = 0; b < 8; ++b)
      buf[at + b] = static_cast<char>((value >> (56 - 8 * b)) & 0xFF);
  };
  auto put_page = [il](std::string &buf, size_t at, uint32_t value) {
    if (il == 4)
      put<uint32_t>(buf, at, value);
    else
      put<uint64_t>(buf, at, value);
  };
  auto put_header = [&](std::string &buf, uint32_t number, uint16_t type, size_t entries, size_t used, uint32_t next) {
    put<uint32_t>(buf, 0, page_mask ^ number);
    put_page(buf, po - 2 * il, next);
    put_page(buf, po - il, 1);
    put<uint16_t>(buf, po, type);
    put<uint16_t>(buf, po + 2, static_cast<uint16_t>(std::min<uint32_t>(pages, 65535)));
    put<uint16_t>(buf, po + 4, static_cast<uint16_t>(entries));
    put<uint16_t>(buf, po + 6, static_cast<uint16_t>(end - reserved - used));
  };

  for (size_t leaf = 0; leaf < leaves; ++leaf) {
    std::string &buf = out[first + leaf];
    size_t const from = leaf * per_leaf;
    size_t const entries = std::min<size_t>(per_leaf, count - from);
    bool const last = leaf + 1 == leaves;
    uint32_t const number = leaves > 1 ? first_leaf + static_cast<uint32_t>(leaf) : root_at;
    put_header(buf, number, last ? 0x9000 : 0x8000, entries, entries * leaf_size, last ? 0 : number + 1);
    for (size_t i = 0; i < entries; ++i) {
      size_t const at = end - (i + 1) * leaf_size;
      put_key(buf, at, last_obs[from + i]);
      put_page(buf, at + 8, obs_page[from + i]);
      put<uint16_t>(buf, at + 8 + il, obs_pos[from + i]);
    }
  }

  if (leaves > 1) {
    std::string &root = out[0];
    put_header(root, root_at, 0x9000, leaves, leaves * (root_size + 2), 0);
    put<uint32_t>(root, po + 8, 1); // tree depth
    for (size_t leaf = 0; leaf < leaves; ++leaf) {
      size_t const at = end - (leaf + 1) * root_size;
      bool const last = leaf + 1 == leaves;
      put_key(root, at, last ? UINT64_MAX : last_obs[(leaf + 1) * per_leaf - 1]);
      put_page(root, at + 8, first_leaf + static_cast<uint32_t>(leaf));
      put<uint16_t>(root, reserved + 2 * leaf, static_cast<uint16_t>(at));
    }
  }

  return out;
}

// Ross data compression as used by SASYZCR2 compressed files. A 16 bit mask
// announces for each of the following 16 items if it is a byte or a command.
static std::string compress_rdc(const std::string &row) {
  std::string out;
  size_t const len = row.size();
  // last position of a 3 byte sequence, offset by one
  std::vector<size_t> seen(4096, 0);
  size_t i = 0, mask_at = 0;
  int64_t ahead = 0;
  uint32_t bits = 0, mask = 0;

  while (i < len) {
    if (mask == 0) {
      mask_at = out.size();
      out.append(2, '\0');
      bits = 0;
      mask = 0x8000;
    }

    size_t run = 1;
    while (i + run < len && row[i + run] == row[i] && run < 4114)
      ++run;

    size_t match = 0, offset = 0;
    if (run < 3 && i + 3 <= len) {
      uint32_t const hash = ((static_cast<uint32_t>(static_cast<unsigned char>(row[i])) << 8) ^
                             (static_cast<uint32_t>(static_cast<unsigned char>(row[i + 1])) << 4) ^
                             static_cast<uint32_t>(static_cast<unsigned char>(row[i + 2]))) & 0xFFFU;
      if (seen[hash] > 0) {
        offset = i - (seen[hash] - 1);
        if (offset >= 3 && offset <= 4098) {
          // source and target of a copy do not overlap
          size_t const longest = std::min<size_t>(std::min<size_t>(271, offset), len - i);
          while (match < longest && row[i - offset + match] == row[i + match])
            ++match;
        }
      }
      seen[hash] = i + 1;
    }

    if (run >= 3) {
      bits |= mask;
      if (run <= 18) {
        out += static_cast<char>(run - 3);
      } else {
        out += static_cast<char>(0x10U | ((run - 19) & 0x0F));
        out += static_cast<char>((run - 19) >> 4);
      }
      out += row[i];
      i += run;
    } else if (match >= 3) {
      bits |= mask;
      uint32_t const low = static_cast<uint32_t>((offset - 3) & 0x0F);
      out += static_cast<char>((match <= 15 ? static_cast<uint32_t>(match << 4) : 0x20U) | low);
      out += static_cast<char>((offset - 3) >> 4);
      if (match > 15)
        out += static_cast<char>(match - 16);
      i += match;
    } else {
      out += row[i];
      ++i;
    }

    mask >>= 1;
    out[mask_at] = static_cast<char>(bits >> 8);
    out[mask_at + 1] = static_cast<char>(bits & 0xFF);
    ahead = std::max(ahead, static_cast<int64_t>(i) - static_cast<int64_t>(out.size()));
  }

  // SAS expands a row in place. The output must not overtake the unread input
  return ahead > static_cast<int64_t>(len) - static_cast<int64_t>(out.size()) + 2 ? row : out;
}

// run length encoding as used by SASYZCRL compressed files
static std::string compress_rle(const std::string &row) {
  std::string out;
  size_t const len = row.size();
  size_t literal = 0, i = 0;
  int64_t ahead = 0;

  while (i <= len) {
    size_t run = 0;
    if (i < len) {
      run = 1;
      while (i + run < len && row[i + run] == row[i] && run < 4112)
        ++run;
    }

    if (i < len && run < 3) {
      i += run;
      continue;
    }

    // copy the bytes since the last run
    while (literal < i) {
      size_t const count = std::min<size_t>(i - literal, 4159);
      if (count <= 64) {
        out += static_cast<char>(0x7F + count);
      } else {
        out += static_cast<char>((count - 64) >> 8);
        out += static_cast<char>((count - 64) & 0xFF);
      }
      out.append(row, literal, count);
      literal += count;
    }

    if (i == len)
      break;

    unsigned char const byte = static_cast<unsigned char>(row[i]);
    unsigned int const filler = byte == 0x00 ? 0xF0U : byte == ' ' ? 0xE0U : byte == '@' ? 0xD0U : 0U;

    if (filler != 0 && run <= 17) {
      out += static_cast<char>(filler | (run - 2));
    } else if ((byte == 0x00 || byte == ' ') && run >= 17) {
      out += static_cast<char>((byte == ' ' ? 0x60U : 0x70U) | ((run - 17) >> 8));
      out += static_cast<char>((run - 17) & 0xFF);
    } else if (run <= 18) {
      out += static_cast<char>(0xC0U | (run - 3));
      out += row[i];
    } else {
      out += static_cast<char>(0x40U | ((run - 18) >> 8));
      out += static_cast<char>((run - 18) & 0xFF);
      out += row[i];
    }

    i += run;
    literal = i;
    ahead = std::max(ahead, static_cast<int64_t>(i) - static_cast<int64_t>(out.size()));
  }

  // see compress_rdc()
  return ahead > static_cast<int64_t>(len) - static_cast<int64_t>(out.size()) + 2 ? row : out;
}

// The password is converted to upper case EBCDIC and padded with blanks to 8 bytes.
// Both halves are read as signed big endian integers and multiplied by a constant, the
// halves of the products are XORed. The result is stored big endian, XORed with "LNoe".
// pw must be empty or contain up to 8 of A-Z, 0-9 and _
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
uint32_t password_hash(const std::string& pw) {

  uint32_t const nopass = 0x656F4E4CU; // "LNoe"
  if (pw.empty()) return nopass;

  uint8_t ebcdic[8];
  for (size_t i = 0; i < 8; ++i) {
    char const c = i < pw.size() ? pw[i] : ' ';
    int32_t code = 0x40; // blank
    if (c >= 'A' && c <= 'I') code = 0xC1 + (c - 'A');
    if (c >= 'J' && c <= 'R') code = 0xD1 + (c - 'J');
    if (c >= 'S' && c <= 'Z') code = 0xE2 + (c - 'S');
    if (c >= '0' && c <= '9') code = 0xF0 + (c - '0');
    if (c == '_') code = 0x6D;
    ebcdic[i] = static_cast<uint8_t>(code);
  }

  int64_t const multiplier[2] = {66343, 58333};
  uint32_t hash = 0;
  for (size_t half = 0; half < 2; ++half) {
    int64_t word = 0;
    for (size_t i = 0; i < 4; ++i)
      word = word * 256 + ebcdic[4 * half + i];
    if (word > INT32_MAX) word -= INT64_C(0x100000000);

    uint64_t const product = static_cast<uint64_t>(word * multiplier[half]);
    hash ^= static_cast<uint32_t>(product ^ (product >> 32));
  }

  uint32_t const big_endian = (hash >> 24) | ((hash >> 8) & 0xFF00U) |
    ((hash << 8) & 0xFF0000U) | (hash << 24);
  return big_endian ^ nopass;
}

//' Writes the binary SAS file
//'
//' @param filePath The full systempath to the sas7bdat file you want to export.
//' @param dat an R-Object of class data.frame.
//' @param compress the file
//' @param debug print debug information
//' @param bit32 write smaller 32 bit file
//' @param headersize,pagesize size parameters 512 / 1024 times x
//' @param dateval timestamp
//' @param indexes list of 0 based column numbers, one entry per index
//' @param indexnames names of the indexes
//' @param indexflags 2 unique, 4 nomiss for every index, for declarations of
//' sequential files
//' @param indexpath index file to write, if there are indexes
//' @param sequential write a sequential file
//' @param windows write a file of 64 bit Windows, or of 32 bit Windows with
//' bit32
//' @param big_endian write a big endian file
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
void writesas(const char * filePath, Rcpp::List dat, uint8_t compress,
              bool debug, bool bit32, int32_t headersize, int32_t pagesize,
              double dateval, int32_t encoding32, Rcpp::CharacterVector passwords,
              Rcpp::List indexes, Rcpp::CharacterVector indexnames, Rcpp::IntegerVector indexflags,
              const char * indexpath,
              bool sequential, bool windows, bool big_endian, Rcpp::IntegerVector sortkeys) {

  put_swapped = big_endian;
  // the rows of a sequential file are compressed one by one behind their length
  // words, nothing else of the file depends on it
  uint8_t const seq_compress = sequential ? compress : 0;
  if (sequential) compress = 0;
  uint8_t const encoding = static_cast<uint8_t>(encoding32);
  // the header of 64 bit files is aligned to 8 bytes, as is the one of 32 bit big endian
  // files. Data sets of 64 bit Windows have the 4 byte integers of 32 bit files nonetheless
  bool const align4 = bit32;
  bool const header_align4 = bit32 && !big_endian;
  if (windows && !sequential) bit32 = true;
  uint32_t const k = static_cast<uint32_t>(dat.size());
  if (sortkeys.size() != static_cast<R_xlen_t>(k))
    Rcpp::stop("one sort position per column is needed");
  if (k == 0 || k > 32767)
    Rcpp::stop("number of columns must be between 1 and 32767");
  // the columns of a data frame have the same length
  uint32_t const n = static_cast<uint32_t>(Rf_xlength(dat[0]));
  Rcpp::CharacterVector nvarnames = Rcpp::as<Rcpp::CharacterVector>(dat.attr("names"));
  Rcpp::CharacterVector nformats = Rcpp::as<Rcpp::CharacterVector>(dat.attr("formats"));
  Rcpp::IntegerVector width = Rcpp::as<Rcpp::IntegerVector>(dat.attr("width"));
  Rcpp::IntegerVector decim = Rcpp::as<Rcpp::IntegerVector>(dat.attr("decim"));
  Rcpp::CharacterVector ninformats = Rcpp::as<Rcpp::CharacterVector>(dat.attr("informats"));
  Rcpp::IntegerVector iwidth = Rcpp::as<Rcpp::IntegerVector>(dat.attr("iwidth"));
  Rcpp::IntegerVector idecim = Rcpp::as<Rcpp::IntegerVector>(dat.attr("idecim"));
  Rcpp::IntegerVector vartypes = Rcpp::as<Rcpp::IntegerVector>(dat.attr("vartypes"));
  Rcpp::IntegerVector colwidth = Rcpp::as<Rcpp::IntegerVector>(dat.attr("colwidth"));
  Rcpp::CharacterVector nvarlabels = Rcpp::as<Rcpp::CharacterVector>(dat.attr("varlabels"));
  std::string dataset = Rcpp::as<std::string>(dat.attr("dataset_name"));
  std::string const dataset_label = Rcpp::as<std::string>(dat.attr("dataset_label"));

  if (pagesize < 1024 || pagesize > 65536 * 16)
    Rcpp::stop("pagesize must be between 1024 and 1048576");

  uint32_t const il = bit32 ? 4 : 8;
  // an integer of il bytes. In little endian files a 32 bit value in its lower half
  // is the same, not in big endian ones
  auto put_il = [&](std::string &buf, size_t at, uint64_t value) {
    if (il == 4)
      put<uint32_t>(buf, at, static_cast<uint32_t>(value));
    else
      put<uint64_t>(buf, at, value);
  };
  uint32_t const page_header = bit32 ? 24 : 40;
  uint32_t const pointer_size = 3 * il;
  uint32_t const trail = bit32 ? 8 : 12;
  // rows hold the numeric columns first and are padded to 8 bytes
  uint64_t rowlength = 0;
  std::vector<uint64_t> col_offset(k);
  bool any_numeric = false;
  for (uint32_t pass = 0; pass < 2; ++pass) {
    for (uint32_t i = 0; i < k; ++i) {
      bool const numeric = vartypes[static_cast<R_xlen_t>(i)] == 1;
      if (numeric != (pass == 0))
        continue;
      any_numeric = any_numeric || numeric;
      col_offset[i] = rowlength;
      rowlength += static_cast<uint64_t>(colwidth[static_cast<R_xlen_t>(i)]);
    }
  }
  if (any_numeric)
    rowlength = (rowlength + 7) / 8 * 8;

  // rows of sequential files hold the columns in their order, without padding
  if (sequential) {
    rowlength = 0;
    for (uint32_t i = 0; i < k; ++i) {
      col_offset[i] = rowlength;
      rowlength += static_cast<uint64_t>(colwidth[static_cast<R_xlen_t>(i)]);
    }
  }

  // a page has to hold at least one row
  uint64_t const min_page_size = page_header + 2 * pointer_size + rowlength;
  if (min_page_size > 65536 * 16)
    Rcpp::stop("row is wider than a page");
  uint32_t const page_size = static_cast<uint32_t>(
    std::max(static_cast<uint64_t>(pagesize), (min_page_size + 1023) / 1024 * 1024));
  // text offsets are signed 16 bit integers
  uint32_t const max_subheader = std::min<uint32_t>(32676, page_size - page_header - 2 * pointer_size);

  std::vector<Rcpp::NumericVector> numbers(k);
  std::vector<Rcpp::CharacterVector> strings(k);
  for (uint32_t j = 0; j < k; ++j) {
    if (vartypes[static_cast<R_xlen_t>(j)] == 1)
      numbers[j] = Rcpp::as<Rcpp::NumericVector>(dat[static_cast<R_xlen_t>(j)]);
    else
      strings[j] = Rcpp::as<Rcpp::CharacterVector>(dat[static_cast<R_xlen_t>(j)]);
  }

  // SAS missing values: . for NA and NaN, .I for Inf and .M for -Inf. Linux numbers
  // the tags, Windows stores the complement of the character
  uint64_t const missing = windows ? UINT64_C(0xFFFFD10000000000) : UINT64_C(0xFFFFFE0000000000);
  uint64_t const pos_inf = windows ? UINT64_C(0xFFFFB60000000000) : UINT64_C(0xFFFFF50000000000);
  uint64_t const neg_inf = windows ? UINT64_C(0xFFFFB20000000000) : UINT64_C(0xFFFFF10000000000);

  auto put_row = [&](std::string &buf, size_t data_at, uint64_t row) {
    for (uint32_t j = 0; j < k; ++j) {
      size_t const wid = static_cast<size_t>(colwidth[static_cast<R_xlen_t>(j)]);
      size_t const at = data_at + static_cast<size_t>(col_offset[j]);
      if (vartypes[static_cast<R_xlen_t>(j)] == 1) {
        double const val = numbers[j][static_cast<R_xlen_t>(row)];
        uint64_t bits = 0;
        std::memcpy(&bits, &val, sizeof(bits));
        // doubles with the bit pattern of a SAS special missing value are written as they are,
        // the reader returns plain NA for them. For Windows, the tags of Linux are translated:
        // . 0xfe to 0xd1, ._ 0xff to 0xd2, .A to .Z 0xfd to 0xe4 to 0xbe to 0xa5
        if (std::isnan(val)) {
          if ((bits & UINT64_C(0xFFFF00FFFFFFFFFF)) != UINT64_C(0xFFFF000000000000)) {
            bits = missing;
          } else if (windows) {
            uint64_t const tag = (bits >> 40) & 0xFF;
            if (tag == 0xFE) bits = missing;
            else if (tag == 0xFF) bits = UINT64_C(0xFFFFD20000000000);
            else if (tag >= 0xE4) bits = UINT64_C(0xFFFF000000000000) | ((tag - 0x3F) << 40);
          }
        } else if (std::isinf(val))
          bits = val > 0 ? pos_inf : neg_inf;
        // shorter numbers keep the most significant bytes
        if (wid == 8)
          put<uint64_t>(buf, at, bits);
        else if (big_endian)
          for (size_t b = 0; b < wid; ++b)
            buf[at + b] = static_cast<char>((bits >> (8 * (7 - b))) & 0xFF);
        else
          for (size_t b = 0; b < wid; ++b)
            buf[at + b] = static_cast<char>((bits >> (8 * (8 - wid + b))) & 0xFF);
      } else {
        // copy from the R string, a std::string per value is slow
        SEXP const val = STRING_ELT(strings[j], static_cast<R_xlen_t>(row));
        size_t const len = val == NA_STRING ? 0 : std::min(static_cast<size_t>(LENGTH(val)), wid);
        std::memcpy(&buf[at], CHAR(val), len);
        std::memset(&buf[at] + len, ' ', wid - len);
      }
    }
  };

  // SAS disables compression if a row cannot shrink by the size of its pointer
  if (compress && n > 0 && rowlength <= pointer_size) {
    Rcpp::warning("compression disabled, rows are too short to benefit from it");
    compress = 0;
  }

  std::vector<std::string> packed;
  std::vector<uint8_t> packed_comp;
  for (uint32_t r = 0; r < n && compress; ++r) {
    if (r % 10000 == 0)
      Rcpp::checkUserInterrupt();
    std::string row(static_cast<size_t>(rowlength), '\0');
    put_row(row, 0, r);
    std::string const shorter = compress == 2 ? compress_rdc(row) : compress_rle(row);
    bool const smaller = shorter.size() < row.size();

    if (!smaller) {
      // rows stored as they are must not start like a metadata subheader
      uint64_t head = 0;
      std::memcpy(&head, row.data(), il);
      if (big_endian)
        head = il == 8 ? swap_endian(head) : swap_endian(static_cast<uint32_t>(head));
      uint32_t const low = static_cast<uint32_t>(head), high = static_cast<uint32_t>(head >> 32);
      bool const marker = low >= 0xFFFFFFFAU || low == 0xFFFFFC00U || low == 0xFFFFFBFEU ||
        low == 0xF7F7F7F7U || low == 0xF6F6F6F6U;
      if ((marker && (high == 0 || high == 0xFFFFFFFFU)) ||
          ((high == 0xF7F7F7F7U || high == 0xF6F6F6F6U) && (low == 0 || low == 0xFFFFFBFEU))) {
        Rcpp::warning("compression disabled, a row could be mistaken for metadata");
        compress = 0;
        packed.clear();
        break;
      }
    }

    packed.push_back(smaller ? shorter : row);
    packed_comp.push_back(smaller ? 4 : 0);
  }

  // column text: names, labels and formats, split over as many blocks as needed
  std::vector<std::string> text(1);
  // starts with three zeros and the file encoding, followed by the compression
  // name, blanks and the creating procedure, see the text references below
  text[0].assign(4, '\0');
  text[0][3] = static_cast<char>(encoding);
  if (compress)
    text[0] += compress == 2 ? "SASYZCR2" : "SASYZCRL";
  text[0] += std::string(16, ' ') + "DATASTEP";
  uint16_t const dataset_label_offset = static_cast<uint16_t>(8 + text[0].size());
  text[0] += dataset_label;
  text[0].resize((text[0].size() + 3) / 4 * 4, '\0');

  std::vector<uint16_t> name_ref(3 * k, 0), label_ref(3 * k, 0), format_ref(3 * k, 0), informat_ref(3 * k, 0);

  uint32_t name_len_sum = 0;
  uint16_t max_name_len = 0, max_label_len = 0;

  for (uint32_t i = 0; i < k; ++i) {
    std::string name = Rcpp::as<std::string>(nvarnames[static_cast<R_xlen_t>(i)]);
    std::string label = Rcpp::as<std::string>(nvarlabels[static_cast<R_xlen_t>(i)]);
    std::string format = Rcpp::as<std::string>(nformats[static_cast<R_xlen_t>(i)]);

    name_len_sum += static_cast<uint32_t>(name.size());
    max_name_len = std::max(max_name_len, static_cast<uint16_t>(name.size()));
    max_label_len = std::max(max_label_len, static_cast<uint16_t>(label.size()));

    std::string const informat = Rcpp::as<std::string>(ninformats[static_cast<R_xlen_t>(i)]);
    std::string const parts[4] = {name, label, format, informat};
    std::vector<uint16_t> *refs[4] = {&name_ref, &label_ref, &format_ref, &informat_ref};

    for (uint32_t s = 0; s < 4; ++s) {
      if (parts[s].empty())
        continue;
      std::string padded = parts[s];
      padded.resize((padded.size() + 3) / 4 * 4, '\0');

      if (il + 8 + text.back().size() + padded.size() + trail > max_subheader)
        text.emplace_back();

      (*refs[s])[3 * i] = static_cast<uint16_t>(text.size() - 1);
      (*refs[s])[3 * i + 1] = static_cast<uint16_t>(8 + text.back().size());
      (*refs[s])[3 * i + 2] = static_cast<uint16_t>(parts[s].size());
      text.back() += padded;
    }
  }

  // 1 part of a simple index, 2 part of a composite index
  std::vector<uint16_t> indexed_flag(k, 0);
  std::vector<std::vector<uint32_t>> index_columns(static_cast<size_t>(indexes.size()));
  for (size_t i = 0; i < index_columns.size(); ++i) {
    index_columns[i] = Rcpp::as<std::vector<uint32_t>>(indexes[static_cast<R_xlen_t>(i)]);
    for (uint32_t col : index_columns[i])
      indexed_flag.at(col) = static_cast<uint16_t>(indexed_flag.at(col) | (index_columns[i].size() > 1 ? 2 : 1));
  }

  // subheaders in the order of their pointers
  std::vector<std::string> sh;
  std::vector<uint8_t> sh_type;

  uint32_t const rowsize_len = bit32 ? 480 : 808;
  uint32_t const counts_len = bit32 ? 304 : 600;

  sh.emplace_back(rowsize_len, '\0');
  sh_type.push_back(0);

  // column size
  sh.emplace_back(3 * il, '\0');
  sh_type.push_back(0);
  // the first four bytes, also in big endian files
  put<uint32_t>(sh.back(), 0, 0xF6F6F6F6U);
  put_il(sh.back(), il, k);
  put_il(sh.back(), 2 * il, index_columns.size());

  sh.emplace_back(counts_len, '\0');
  sh_type.push_back(0);

  size_t const first_text = sh.size();
  uint16_t max_block = 0;
  for (size_t b = 0; b < text.size(); ++b) {
    std::string block(il + 8 + text[b].size() + trail, '\0');
    put_il(block, 0, bit32 ? 0xFFFFFFFDU : UINT64_C(0xFFFFFFFFFFFFFFFD));
    uint16_t const block_len = static_cast<uint16_t>(text[b].size() + 8);
    max_block = std::max(max_block, block_len);
    put<uint16_t>(block, il, block_len);
    block.replace(il + 8, text[b].size(), text[b]);
    sh.push_back(block);
    sh_type.push_back(1);
  }

  // column names: a text reference, the position in the sort order (+ 128 if
  // descending, 0 if not a key) and a zero byte per column
  size_t const first_name = sh.size();
  uint32_t const names_per_block = (max_subheader - il - 8 - trail) / 8;
  for (uint32_t from = 0; from < k; from += names_per_block) {
    uint32_t const count = std::min(names_per_block, k - from);
    std::string block(il + 8 + 8 * count + trail, '\0');
    put_il(block, 0, bit32 ? 0xFFFFFFFFU : UINT64_C(0xFFFFFFFFFFFFFFFF));
    put<uint16_t>(block, il, static_cast<uint16_t>(8 * count + 8));
    for (uint32_t i = 0; i < count; ++i) {
      for (uint32_t z = 0; z < 3; ++z)
        put<uint16_t>(block, il + 8 + 8 * i + 2 * z, name_ref[3 * (from + i) + z]);
      block[il + 8 + 8 * i + 6] = static_cast<char>(sortkeys[static_cast<R_xlen_t>(from + i)]);
    }
    sh.push_back(block);
    sh_type.push_back(1);
  }

  // column attributes: offset in the row, width, name flag, type
  size_t const first_attr = sh.size();
  uint32_t const attr_size = il + 8;
  uint32_t const attrs_per_block = (max_subheader - il - 8 - trail) / attr_size;
  for (uint32_t from = 0; from < k; from += attrs_per_block) {
    uint32_t const count = std::min(attrs_per_block, k - from);
    std::string block(il + 8 + attr_size * count + trail, '\0');
    put_il(block, 0, bit32 ? 0xFFFFFFFCU : UINT64_C(0xFFFFFFFFFFFFFFFC));
    put<uint16_t>(block, il, static_cast<uint16_t>(attr_size * count + 8));
    for (uint32_t i = 0; i < count; ++i) {
      size_t const at = il + 8 + attr_size * i;
      if (bit32)
        put<uint32_t>(block, at, static_cast<uint32_t>(col_offset[from + i]));
      else
        put<uint64_t>(block, at, col_offset[from + i]);
      put<int32_t>(block, at + il, colwidth[static_cast<R_xlen_t>(from + i)]);
      // name flag: 1 simple index, 2 part of a composite index, 8 unique index,
      // 1024 name of up to 8 bytes, 2048 longer name
      uint16_t const name_flag = name_ref[3 * (from + i) + 2] > 8 ? 2048 : 1024;
      put<uint16_t>(block, at + il + 4, static_cast<uint16_t>(name_flag | indexed_flag[from + i]));
      put<uint8_t>(block, at + il + 6, static_cast<uint8_t>(vartypes[static_cast<R_xlen_t>(from + i)]));
    }
    sh.push_back(block);
    sh_type.push_back(1);
  }

  // column list: a hash table of the names to look up variables, only used with more
  // than one column. Its size is a prime, a negative entry was passed by another name.
  // It is left out if it cannot be built for a name, a wrong one would hide columns.
  // A list longer than a subheader continues in further subheaders, as SAS writes
  // them in little endian files. Big endian files leave such a list out, none has
  // been seen
  size_t const first_list = sh.size();
  uint32_t slots = std::max(k * 13 / 10, 2U);
  for (uint32_t d = 2; d * d <= slots; ++d) {
    if (slots % d == 0) {
      ++slots;
      d = 1;
    }
  }
  // the first subheader has 2 il + 22 bytes before the entries, a continuation il + 8,
  // both have il + 4 bytes after them
  size_t const list_head = 2 * il + 22, cont_head = il + 8, list_tail = il + 4;
  size_t const list_len = list_head + 2 * static_cast<size_t>(slots) + list_tail;
  bool const list_split = list_len > max_subheader;
  // length of the entries, repeated in the row size subheader
  uint32_t list_used = 0;
  if (k > 1 && (!list_split || !big_endian)) {
    uint16_t const cols = static_cast<uint16_t>(k);
    std::vector<int16_t> table(slots, 0);
    bool hashed = true;
    for (uint16_t i = 0; i < cols && hashed; ++i) {
      std::string const name = Rcpp::as<std::string>(nvarnames[i]);
      uint32_t hash = 0;
      hashed = name_hash(name, encoding == 20, big_endian, hash);
      uint32_t pos = hash % slots;
      uint32_t const step = std::max((hash / slots) % slots, 1U);
      while (table[pos] != 0) {
        table[pos] = static_cast<int16_t>(-std::abs(table[pos]));
        pos = (pos + step) % slots;
      }
      table[pos] = static_cast<int16_t>(i + 1);
    }

    for (uint32_t done = 0; hashed && done < slots;) {
      size_t const head = done == 0 ? list_head : cont_head;
      uint32_t const count = std::min<uint32_t>(slots - done,
                                                static_cast<uint32_t>((max_subheader - head - list_tail) / 2));
      std::string block(head + 2 * static_cast<size_t>(count) + list_tail, '\0');
      put_il(block, 0, bit32 ? 0xFFFFFFFEU : UINT64_C(0xFFFFFFFFFFFFFFFE));
      put<uint16_t>(block, il, static_cast<uint16_t>(block.size() - 4 - 2 * il));
      if (done == 0) {
        put_il(block, il + 8, list_len - 12 - 2 * il);
        put<uint16_t>(block, 2 * il + 8, cols);
        put<uint16_t>(block, 2 * il + 10, static_cast<uint16_t>(slots));
        put<uint16_t>(block, 2 * il + 12, 1);
        put<uint16_t>(block, 2 * il + 14, cols);
      }
      for (uint32_t i = 0; i < count; ++i)
        put<int16_t>(block, head + 2 * static_cast<size_t>(i), table[done + i]);
      sh.push_back(block);
      sh_type.push_back(1);
      done += count;
    }
    if (hashed)
      list_used = 2 * slots + (bit32 ? 18 : 22);
  }
  size_t const lists = list_used > 0 ? sh.size() - first_list : 0;
  if (lists == 0)
    sh.resize(first_list);
  sh_type.resize(sh.size());

  // format and label: widths, decimals and text references
  size_t const first_format = sh.size();
  for (uint32_t i = 0; i < k; ++i) {
    std::string block(bit32 ? 52 : 64, '\0');
    put_il(block, 0, bit32 ? 0xFFFFFBFEU : UINT64_C(0xFFFFFFFFFFFFFBFE));
    put<uint16_t>(block, 3 * il, static_cast<uint16_t>(width[static_cast<R_xlen_t>(i)]));
    put<uint16_t>(block, 3 * il + 2, static_cast<uint16_t>(decim[static_cast<R_xlen_t>(i)]));
    put<uint16_t>(block, 3 * il + 4, static_cast<uint16_t>(iwidth[static_cast<R_xlen_t>(i)]));
    put<uint16_t>(block, 3 * il + 6, static_cast<uint16_t>(idecim[static_cast<R_xlen_t>(i)]));
    for (uint32_t z = 0; z < 3; ++z) {
      put<uint16_t>(block, block.size() - 24 + 2 * z, informat_ref[3 * i + z]);
      put<uint16_t>(block, block.size() - 18 + 2 * z, format_ref[3 * i + z]);
      put<uint16_t>(block, block.size() - 12 + 2 * z, label_ref[3 * i + z]);
    }
    sh.push_back(block);
    sh_type.push_back(0);
  }

  // in compressed files every row is a subheader following the metadata
  size_t const meta_end = sh.size();
  std::vector<uint8_t> sh_comp(meta_end, 0);
  size_t meta_bytes = 0;
  for (size_t i = 0; i < meta_end; ++i)
    meta_bytes += sh[i].size();

  if (compress) {
    std::fill(sh_type.begin(), sh_type.end(), 1);
    for (size_t r = 0; r < packed.size(); ++r) {
      sh.push_back(std::move(packed[r]));
      sh_type.push_back(1);
      sh_comp.push_back(packed_comp[r]);
    }
  }

  // distribute the subheaders over pages. each page ends with an empty pointer
  std::vector<size_t> page_first(1, 0);
  std::vector<uint32_t> sh_page(sh.size()), sh_pos(sh.size());
  uint64_t used = page_header + pointer_size;
  for (size_t i = 0; i < sh.size(); ++i) {
    uint64_t const need = pointer_size + sh[i].size();
    if (used + need > page_size || i - page_first.back() >= 65534) {
      if (i == page_first.back())
        Rcpp::stop("pagesize is too small");
      page_first.push_back(i);
      used = page_header + pointer_size;
    }
    used += need;
    sh_page[i] = static_cast<uint32_t>(page_first.size());
    sh_pos[i] = static_cast<uint32_t>(i - page_first.back() + 1);
  }

  // column list: free space of its page before each part is added, capped, less a
  // fixed part
  for (size_t l = first_list; l < first_list + lists; ++l) {
    uint64_t room = page_size - page_header - sh_pos[l] * pointer_size;
    for (size_t i = l + 1 - sh_pos[l]; i < l; ++i)
      room -= sh[i].size();
    room = std::min<uint64_t>(room, 32764) - (bit32 ? 32 : 52);
    put<uint16_t>(sh[l], il + 2, static_cast<uint16_t>(room));
  }

  // the first word of every page is mask ^ page number
  uint32_t const page_mask = 2139483040;

  // the observation index follows the metadata, further leaves end the file
  std::vector<std::string> index;
  uint32_t root_at = 0;
  if (compress && n > 0) {
    root_at = sh_page[meta_end - 1] + 1;
    std::vector<uint64_t> last_obs;
    std::vector<uint32_t> obs_page;
    std::vector<uint16_t> obs_pos;
    for (size_t i = meta_end; i < sh.size(); ++i) {
      if (i + 1 < sh.size() && sh_page[i + 1] == sh_page[i])
        continue;
      last_obs.push_back(i - meta_end + 1);
      obs_page.push_back(sh_page[i] + (sh_page[i] >= root_at ? 1 : 0));
      obs_pos.push_back(static_cast<uint16_t>(sh_pos[i]));
    }

    uint32_t const data_total = static_cast<uint32_t>(page_first.size());
    index = obs_index(last_obs, obs_page, obs_pos, root_at, data_total + 2, data_total + 1,
                      page_size, il, page_mask);
    if (!index.empty()) {
      for (size_t i = 0; i < sh.size(); ++i)
        if (sh_page[i] >= root_at)
          ++sh_page[i];
    }
  }

  // indexes are declared on a page of their own at the end of the file. The
  // names of composite indexes are in a further text block, which is a heap:
  // {length, free bytes, used bytes, 0} (16 bit each), the names, {1, free bytes} (32
  // bit each, as in big endian files of SAS)
  std::vector<std::string> amd;
  std::vector<uint16_t> index_ref(3 * index_columns.size(), 0);
  std::string index_text(8, '\0');
  for (size_t i = 0; i < index_columns.size(); ++i) {
    if (index_columns[i].size() == 1)
      continue;
    std::string name = Rcpp::as<std::string>(indexnames[static_cast<R_xlen_t>(i)]);
    index_ref[3 * i] = static_cast<uint16_t>(text.size());
    index_ref[3 * i + 1] = static_cast<uint16_t>(index_text.size());
    index_ref[3 * i + 2] = static_cast<uint16_t>(name.size());
    name.resize((name.size() + 3) / 4 * 4, '\0');
    index_text += name;
  }
  if (index_text.size() > 8) {
    size_t const used_text = index_text.size();
    // SAS allocates 916 bytes, less is used on small pages
    size_t length = std::max<size_t>(916, used_text + 8);
    uint64_t others = page_header + 2 * pointer_size + il + trail;
    for (std::vector<uint32_t> const &cols : index_columns)
      others += pointer_size + 3 * il + 18 + 2 * cols.size();
    if (others + length > page_size)
      length = used_text + 8;
    index_text.resize(length, '\0');
    put<uint16_t>(index_text, 0, static_cast<uint16_t>(length));
    put<uint16_t>(index_text, 2, static_cast<uint16_t>(length - used_text));
    put<uint16_t>(index_text, 4, static_cast<uint16_t>(used_text));
    put<uint32_t>(index_text, used_text, 1);
    put<uint32_t>(index_text, used_text + 4, static_cast<uint32_t>(length - used_text));
    std::string block(il + length + trail, '\0');
    put_il(block, 0, bit32 ? 0xFFFFFFFDU : UINT64_C(0xFFFFFFFFFFFFFFFD));
    block.replace(il, length, index_text);
    max_block = std::max(max_block, static_cast<uint16_t>(length));
    amd.push_back(block);
  }
  size_t const amd_texts = amd.size();
  // {number, name, flags, 0, 5, number of columns, columns}, last index first
  for (size_t i = index_columns.size(); i > 0; --i) {
    std::vector<uint32_t> const &cols = index_columns[i - 1];
    std::string block(3 * il + 18 + 2 * cols.size(), '\0');
    put_il(block, 0, bit32 ? 0xFFFFFFFAU : UINT64_C(0xFFFFFFFFFFFFFFFA));
    put_il(block, il, i);
    for (uint32_t z = 0; z < 3; ++z)
      put<uint16_t>(block, 2 * il + 2 * z, index_ref[3 * (i - 1) + z]);
    put<uint16_t>(block, 2 * il + 6, 16);
    put<uint16_t>(block, 2 * il + 10, 5);
    put<uint16_t>(block, 2 * il + 12, static_cast<uint16_t>(cols.size()));
    for (size_t c = 0; c < cols.size(); ++c)
      put<uint16_t>(block, 2 * il + 14 + 2 * c, static_cast<uint16_t>(cols[c] + 1));
    amd.push_back(block);
  }
  uint64_t amd_used = page_header + (amd.size() + 1) * pointer_size;
  for (size_t i = 0; i < amd.size(); ++i)
    amd_used += amd[i].size();
  if (!amd.empty() && amd_used > page_size)
    Rcpp::stop("pagesize is too small for the indexes");

  // the last metadata page is filled up with rows
  uint32_t const meta_pages = static_cast<uint32_t>(page_first.size());
  uint32_t const mix_pointers = static_cast<uint32_t>(sh.size() - page_first.back() + 1);
  uint64_t const pointer_end = page_header + mix_pointers * pointer_size;
  // rows on the mix page start at an 8 byte boundary
  uint64_t mix_pad = (8 - pointer_end % 8) % 8;
  uint64_t const subheader_start = page_size - (used - page_header - mix_pointers * pointer_size);

  uint64_t rows_on_mix = 0;
  if (subheader_start > pointer_end + mix_pad)
    rows_on_mix = 8 * (subheader_start - pointer_end - mix_pad) / (8 * rowlength + 1);
  // block counts are 16 bit integers
  rows_on_mix = std::min<uint64_t>(rows_on_mix, mix_pointers < 65535 ? 65535 - mix_pointers : 0);
  uint64_t mix_capacity = rows_on_mix;
  uint64_t const plain_rows = compress ? 0 : n;
  rows_on_mix = std::min<uint64_t>(rows_on_mix, plain_rows);
  if (rows_on_mix == 0)
    mix_pad = 0;

  uint64_t const rows_per_page = std::min<uint64_t>(
    8 * static_cast<uint64_t>(page_size - page_header) / (8 * rowlength + 1), 65535);
  uint64_t data_pages = 0, rows_on_last = 0;
  if (rows_on_mix < plain_rows) {
    data_pages = (n - rows_on_mix + rows_per_page - 1) / rows_per_page;
    rows_on_last = n - rows_on_mix - (data_pages - 1) * rows_per_page;
  }
  uint64_t const pagecount = meta_pages + data_pages;
  uint64_t const amd_page = pagecount + index.size() + 1;
  uint64_t const total_pages = pagecount + index.size() + (amd.empty() ? 0 : 1);

  if (compress) {
    uint64_t const meta_used = page_header + (meta_end + 1) * pointer_size + meta_bytes;
    mix_capacity = meta_used < page_size ? 8 * (page_size - meta_used) / (8 * rowlength + 1) : 0;
  }
  // SAS never writes zero here, random access fails otherwise
  mix_capacity = std::max<uint64_t>(mix_capacity, 1);

  // column counts: first and last position of the variable length subheaders
  std::string &counts = sh[2];
  put_il(counts, 0, bit32 ? 0xFFFFFC00U : UINT64_C(0xFFFFFFFFFFFFFC00));
  put_il(counts, il, max_block);
  // number of text, name, attribute and list subheaders
  put_il(counts, 2 * il, first_format - first_text);
  put<uint16_t>(counts, 3 * il, 7);
  if (!amd.empty()) {
    // appended pages: their number, the last one and its free bytes
    put_il(counts, 2 * il, first_format - first_text + amd.size());
    put<uint16_t>(counts, 3 * il + 2, 1);
    put_il(counts, 6 * il, amd_page);
    put_il(counts, 10 * il, page_size - amd_used);
  }
  // bytes: slots of the directory below and the number of slots in use
  counts[bit32 ? 56 : 112] = 12;
  counts[bit32 ? 57 : 113] = 7;

  int32_t const signatures[7] = {-4, -3, -1, -2, -5, -6, -7};
  size_t const begin[4] = {first_attr, first_text, first_name, first_list};
  size_t const end[4] = {first_list, first_name, first_attr, first_format};
  size_t const entry_size = 5 * il;

  for (uint32_t e = 0; e < 7; ++e) {
    size_t const at = counts_len - 12 * entry_size + e * entry_size;
    if (bit32)
      put<int32_t>(counts, at, signatures[e]);
    else
      put<int64_t>(counts, at, signatures[e]);

    if (e >= 4 || begin[e] == end[e])
      continue;

    put_il(counts, at + il, sh_page[begin[e]]);
    put<uint16_t>(counts, at + 2 * il, static_cast<uint16_t>(sh_pos[begin[e]]));
    put_il(counts, at + 3 * il, sh_page[end[e] - 1]);
    put<uint16_t>(counts, at + 4 * il, static_cast<uint16_t>(sh_pos[end[e] - 1]));
  }

  if (!amd.empty()) {
    size_t const directory = counts_len - 12 * entry_size;
    // the text blocks end there
    if (amd_texts > 0) {
      put_il(counts, directory + entry_size + 3 * il, amd_page);
      put<uint16_t>(counts, directory + entry_size + 4 * il, 1);
    }
    size_t const at = directory + 5 * entry_size;
    put_il(counts, at + il, amd_page);
    put<uint16_t>(counts, at + 2 * il, static_cast<uint16_t>(amd_texts + 1));
    put_il(counts, at + 3 * il, amd_page);
    put<uint16_t>(counts, at + 4 * il, static_cast<uint16_t>(amd.size()));
  }

  // row size
  std::string &rowsize = sh[0];
  put<uint32_t>(rowsize, 0, 0xF7F7F7F7U);

  uint32_t first_data_page = rows_on_mix > 0 || data_pages == 0 ? meta_pages : meta_pages + 1;
  uint32_t first_data_pos = first_data_page == meta_pages ? mix_pointers + 1 : 1;
  uint64_t last_blocks = data_pages > 0 ? rows_on_last : mix_pointers + rows_on_mix;
  if (compress && n > 0) {
    first_data_page = sh_page[meta_end];
    first_data_pos = sh_pos[meta_end];
    last_blocks = sh_pos.back();
  }

  uint64_t const positions[10] = {
    sh_page[1], sh_pos[1],
    sh_page[meta_end - 1], sh_pos[meta_end - 1],
    first_data_page, first_data_pos,
    compress && n > 0 ? sh_page.back() : pagecount, last_blocks,
    sh_page[first_format], sh_pos[first_format] + (compress ? 65536U : 0U)
  };

  uint32_t formats_first = 0, formats_second = 0;
  for (size_t i = first_format; i < meta_end; ++i) {
    if (sh_page[i] == sh_page[first_format])
      ++formats_first;
    else if (sh_page[i] == sh_page[first_format] + 1)
      ++formats_second;
  }

  // {64 bit offset, 32 bit offset, value}. From 672 / 344 five of six text
  // references {block, offset, length}: encoding word (block 0, offset 8, length 4),
  // data set label (set below), blanks, compression name, blanks, procedure.
  // Block numbers are zero. The compression name moves the following text by
  // 8 bytes. The constants 4 and 1 in front of the text block count are unknown
  uint16_t const shift = compress ? 8 : 0;
  uint16_t const constants[12][3] = {
    {674, 346, 8}, {676, 348, 4},
    {686, 358, static_cast<uint16_t>(20 + shift)}, {688, 360, 8},
    {692, 364, static_cast<uint16_t>(compress ? 12 : 0)}, {694, 366, shift},
    {698, 370, static_cast<uint16_t>(12 + shift)}, {700, 372, 8},
    {704, 376, static_cast<uint16_t>(28 + shift)}, {706, 378, 8},
    {744, 416, 4}, {746, 418, 1}
  };
  for (uint32_t c = 0; c < 12; ++c)
    put<uint16_t>(rowsize, constants[c][bit32 ? 1 : 0], constants[c][2]);

  if (!dataset_label.empty()) {
    put<uint16_t>(rowsize, rowsize_len - 128, dataset_label_offset);
    put<uint16_t>(rowsize, rowsize_len - 126, static_cast<uint16_t>(dataset_label.size()));
  }

  // {index in units of the integer length, value}
  //  1: minimum feature level SAS needs to open the file: 240 uncompressed,
  //     305 compressed, 651 extendobscounter, 685 extended attributes
  //  2: update cycle, subheader count + 2 in new files, grows when SAS updates a
  //     file. The index file has to have the same one
  //  4: flag bits
  //      0        uncompressed
  //      1, 3     compressed
  //      4, 17    pointobs, access of rows by number
  //      5        observation index of a compressed file
  //      8        reuse
  //     26        extendobscounter, 32 bit files need it to access rows by number
  //  5: row length   6: rows   8: root page of the observation index
  //  9, 10: format subheaders on their first and second page
  // 11: length of the column list, 0 without one
  // 12: sum of the name lengths   13: page size
  // 15: row capacity of the mix page, zero breaks access by row number
  uint32_t const indexed = bit32 ? 69349434U : 2240570U;
  uint64_t const update_cycle = static_cast<uint64_t>(sh.size() + amd.size() - amd_texts) + (compress ? 0 : meta_pages) + 2;
  uint64_t const fields[14][2] = {
    {1, compress ? 305U : 240U}, {2, update_cycle},
    {4, index.empty() ? (compress ? 2240538U : 2240529U) : indexed}, {5, rowlength}, {6, n},
    {8, index.empty() ? 0 : root_at},
    {9, formats_first}, {10, formats_second}, {11, list_used}, {12, name_len_sum}, {13, page_size}, {15, mix_capacity},
    {16, UINT64_MAX}, {17, UINT64_MAX}
  };
  for (uint32_t f = 0; f < 14; ++f) {
    if (bit32)
      put<uint32_t>(rowsize, static_cast<size_t>(fields[f][0]) * il, static_cast<uint32_t>(fields[f][1]));
    else
      put<uint64_t>(rowsize, static_cast<size_t>(fields[f][0]) * il, fields[f][1]);
  }
  // positions: page and position on the page of the second subheader, the last
  // metadata subheader, the first row, the last row and the first format. A position
  // is 16 bits, followed by a byte which is 1 for the format of a compressed file
  for (uint32_t z = 0; z < 10; ++z) {
    size_t const at = bit32 ? 264 + 4 * z : 512 + 8 * z;
    if (z % 2 == 0) {
      put_il(rowsize, at, positions[z]);
    } else {
      put<uint16_t>(rowsize, at, static_cast<uint16_t>(positions[z]));
      rowsize[at + 2] = static_cast<char>(positions[z] >> 16);
    }
  }
  // number of rows, 8 bytes with 4 byte integers as well
  put<uint64_t>(rowsize, bit32 ? 448 : 776, n);

  // number of text blocks, longest name and label, rows per data page,
  // signature of the first page and a byte with 1 + padding of the mix page
  put<uint16_t>(rowsize, rowsize_len - 60, static_cast<uint16_t>(text.size() + amd_texts));
  put<uint16_t>(rowsize, rowsize_len - 58, max_name_len);
  put<uint16_t>(rowsize, rowsize_len - 56, max_label_len);
  if (!compress)
    put<uint16_t>(rowsize, rowsize_len - 42, static_cast<uint16_t>(rows_per_page));
  put<uint32_t>(rowsize, bit32 ? 220 : 440, page_mask ^ 1U);
  rowsize[rowsize_len - 13] = static_cast<char>(1 + mix_pad);

  // sort information: kind 2, flags 1 (the order is asserted, as with SORTEDBY=),
  // the number of key columns, and the update cycle at the time of the sort
  uint16_t sort_keys = 0;
  for (R_xlen_t j = 0; j < sortkeys.size(); ++j)
    if (sortkeys[j] != 0) ++sort_keys;
  if (sort_keys > 0) {
    put<uint16_t>(rowsize, rowsize_len - 52, 2);
    put<uint16_t>(rowsize, rowsize_len - 50, 1);
    put<uint16_t>(rowsize, rowsize_len - 48, sort_keys);
    put_il(rowsize, 14 * il, update_cycle);
  }

  if (debug) {
    // #nocov start
    Rcpp::Rcout << "pages: " << pagecount << " metadata pages: " << meta_pages << " rows on mix page: " << rows_on_mix << std::endl;
    // #nocov end
  }

  /* Sequential (tape) files have no pages. After the header follows a stream cut
   * into blocks, see the reader: items of a length word and as many bytes, a length
   * word never spans two blocks. The metadata is built here, the rows follow it.
   * Words have 8 bytes, 4 in files of 32 bit SAS and of 64 bit Windows. The
   * structures of 32 bit SAS are aligned to 4 bytes, the others to 8.
   */
  uint64_t const seq_block = 131072;
  size_t const ws = bit32 || windows ? 4 : 8;
  size_t const al = bit32 ? 4 : 8;
  std::string seq_meta;
  uint64_t seq_blocks = 0;
  // the stored length of every row of a compressed sequential file
  std::vector<uint32_t> seq_stored;

  // a word of the stream into a structure
  auto put_word = [&](std::string &out, size_t offset, int64_t value) {
    if (ws == 8)
      put<int64_t>(out, offset, value);
    else
      put<int32_t>(out, offset, static_cast<int32_t>(value));
  };
  auto seq_word = [&](std::string &out, uint64_t start, int64_t value) {
    uint64_t const pos = start + out.size();
    if (seq_block - pos % seq_block < ws)
      out.append(static_cast<size_t>(seq_block - pos % seq_block), '\0');
    std::string bytes(ws, '\0');
    put_word(bytes, 0, value);
    out += bytes;
  };
  auto seq_item = [&](std::string &out, const std::string &bytes) {
    seq_word(out, 0, static_cast<int64_t>(bytes.size()));
    out += bytes;
  };

  if (sequential) {
    std::vector<std::string> names(k), labels(k), fmts(k), ifmts(k);
    bool long_formats = false, long_informats = false, any_label = false;
    for (uint32_t i = 0; i < k; ++i) {
      names[i] = Rcpp::as<std::string>(nvarnames[static_cast<R_xlen_t>(i)]);
      labels[i] = Rcpp::as<std::string>(nvarlabels[static_cast<R_xlen_t>(i)]);
      fmts[i] = Rcpp::as<std::string>(nformats[static_cast<R_xlen_t>(i)]);
      ifmts[i] = Rcpp::as<std::string>(ninformats[static_cast<R_xlen_t>(i)]);
      long_formats = long_formats || fmts[i].size() > 8;
      long_informats = long_informats || ifmts[i].size() > 8;
      any_label = any_label || !labels[i].empty();
    }

    std::vector<std::string> declarations;
    /* index declarations: "#IDX    ", name (32 bytes, nul padded), 40 5, 42 length
     * of the name, 44 2 unique, 4 nomiss, 46 number of columns, 48 the
     * columns from 1, then zeros up to a multiple of 4 bytes
     */
    for (size_t i = 0; i < index_columns.size(); ++i) {
      std::string name = Rcpp::as<std::string>(indexnames[static_cast<R_xlen_t>(i)]);
      if (index_columns[i].size() == 1)
        name = names[index_columns[i][0]];
      std::string decl((48 + 2 * index_columns[i].size() + 3) / 4 * 4, '\0');
      decl.replace(0, 8, "#IDX    ");
      decl.replace(8, std::min<size_t>(name.size(), 32), name.substr(0, 32));
      put<uint16_t>(decl, 40, 5);
      put<uint16_t>(decl, 42, static_cast<uint16_t>(name.size()));
      put<uint16_t>(decl, 44, static_cast<uint16_t>(indexflags.at(static_cast<R_xlen_t>(i))));
      put<uint16_t>(decl, 46, static_cast<uint16_t>(index_columns[i].size()));
      for (size_t c = 0; c < index_columns[i].size(); ++c)
        put<uint16_t>(decl, 48 + 2 * c, static_cast<uint16_t>(index_columns[i][c] + 1));
      declarations.push_back(decl);
    }

    /* member header (with 4 byte words): 40 (36) variables, 48 (40) row length, 56
     * (44) 361 (329), 24 (20) compression of the rows, 64 (48) version (301 with
     * long format names), 72 (52) number
     * of index declarations and 80 (56) length of the longest one, 92 (64) length
     * of the data set label, 94 (66) label. Its size is 352 (324), the check value
     * is its last word
     */
    size_t const member_size = ws == 8 ? 352 : 324;
    std::string member(member_size, '\0');
    put_word(member, 0, static_cast<int64_t>(member_size));
    member.replace(ws, 16, "XOEA            ");
    if (seq_compress)
      member.replace(ws + 16, 8, seq_compress == 2 ? "BINARY  " : "CHAR    ");
    put_word(member, ws + 32, k);
    put_word(member, ws + 32 + ws, static_cast<int64_t>(rowlength));
    put_word(member, ws + 32 + 2 * ws, ws == 8 ? 361 : 329);
    put_word(member, ws + 32 + 3 * ws, long_formats || long_informats ? 301 : 201);
    uint64_t declared = 0;
    for (const std::string &decl : declarations)
      declared = std::max<uint64_t>(declared, decl.size());
    put_word(member, ws + 32 + 4 * ws, static_cast<int64_t>(declarations.size()));
    put_word(member, ws + 32 + 5 * ws, static_cast<int64_t>(declared));
    std::string const dslabel = dataset_label.substr(0, 256);
    size_t const dslabel_at = ws == 8 ? 94 : 66;
    put<uint16_t>(member, dslabel_at - 2, static_cast<uint16_t>(dslabel.size()));
    member.replace(dslabel_at, dslabel.size(), dslabel);
    // sort information as in data sets: 88 (60) number of key columns, 90 (62)
    // flags, the kind before the check value
    if (sort_keys > 0) {
      put<uint16_t>(member, ws == 8 ? 88 : 60, sort_keys);
      put<uint16_t>(member, ws == 8 ? 90 : 62, 1);
      put<uint16_t>(member, member_size - 2, 2);
    }
    seq_meta = member;
    // check value: the creation time XOR the words of the member header after the
    // first, SAS rejects the file if it does not match the header. With 4 byte
    // words both halves of the creation time are used
    uint64_t created = 0;
    std::memcpy(&created, &dateval, sizeof(created));
    std::string check_bytes(ws, '\0');
    if (ws == 8) {
      uint64_t check = created;
      for (size_t at = ws; at < member.size(); at += ws) {
        uint64_t word = 0;
        std::memcpy(&word, member.data() + at, sizeof(word));
        check ^= big_endian ? swap_endian(word) : word;
      }
      put<uint64_t>(check_bytes, 0, check);
    } else {
      uint32_t check = static_cast<uint32_t>(created) ^ static_cast<uint32_t>(created >> 32);
      for (size_t at = ws; at < member.size(); at += ws) {
        uint32_t word = 0;
        std::memcpy(&word, member.data() + at, sizeof(word));
        check ^= big_endian ? swap_endian(word) : word;
      }
      put<uint32_t>(check_bytes, 0, check);
    }
    seq_meta += check_bytes;

    /* strings of a kind are stored in heaps of 1024 bytes: 8 unused bytes (4 if
     * aligned to 4), the number of strings (a word), the strings padded with nul
     * bytes to the word size. The offset tables refer to the strings in order, -1
     * for none
     */
    std::vector<std::string> const *kinds[4] = {&names, &labels, &fmts, &ifmts};
    std::vector<std::vector<std::string>> heaps(4);
    std::vector<std::vector<int64_t>> string_counts(4);
    std::vector<std::string> tables(4);
    for (size_t kind = 0; kind < 4; ++kind) {
      std::vector<std::string> const &kind_strings = *kinds[kind];
      for (uint32_t i = 0; i < k; ++i) {
        std::string const &str = kind_strings[i];
        bool const stored = kind == 0 || (kind == 1 && !str.empty()) || (kind > 1 && str.size() > 8);
        std::string entry(ws, '\0');
        if (!stored) {
          // labels have entries only for the variables with one
          if (kind != 1) {
            put_word(entry, 0, -1);
            tables[kind] += entry;
          }
          continue;
        }
        std::string padded = str;
        padded.resize((padded.size() + ws - 1) / ws * ws, '\0');
        if (heaps[kind].empty() || heaps[kind].back().size() + padded.size() > 1024) {
          heaps[kind].emplace_back(al + ws, '\0');
          string_counts[kind].push_back(0);
        }
        std::string &heap = heaps[kind].back();
        put_word(entry, 0, static_cast<int64_t>(heap.size()));
        tables[kind] += entry;
        heap += padded;
        ++string_counts[kind].back();
      }
      for (size_t h = 0; h < heaps[kind].size(); ++h)
        put_word(heaps[kind][h], al, string_counts[kind][h]);
    }
    if (!long_formats) tables[2].clear();
    if (!long_informats) tables[3].clear();

    // column list as in data sets, without the subheader header and its tail. Files
    // with 4 byte words are written without it, as SAS does when it converts them
    std::string list;
    if (ws == 8) {
      uint32_t list_slots = std::max(k * 13 / 10, 2U);
      for (uint32_t d = 2; d * d <= list_slots; ++d) {
        if (list_slots % d == 0) {
          ++list_slots;
          d = 1;
        }
      }
      std::vector<int16_t> table(list_slots, 0);
      bool hashed = true;
      for (uint32_t i = 0; i < k && hashed; ++i) {
        uint32_t hash = 0;
        hashed = name_hash(names[i], encoding == 20, big_endian, hash);
        uint32_t pos = hash % list_slots;
        uint32_t const step = std::max((hash / list_slots) % list_slots, 1U);
        while (table[pos] != 0) {
          table[pos] = static_cast<int16_t>(-std::abs(table[pos]));
          pos = (pos + step) % list_slots;
        }
        table[pos] = static_cast<int16_t>(i + 1);
      }
      if (hashed) {
        list.assign(22 + 2 * static_cast<size_t>(list_slots), '\0');
        put<uint64_t>(list, 0, list.size());
        put<uint16_t>(list, 8, static_cast<uint16_t>(k));
        put<uint16_t>(list, 10, static_cast<uint16_t>(list_slots));
        put<uint16_t>(list, 12, 1);
        put<uint16_t>(list, 14, static_cast<uint16_t>(k));
        for (uint32_t i = 0; i < list_slots; ++i)
          put<int16_t>(list, 22 + 2 * static_cast<size_t>(i), table[i]);
      }
    }

    // directory: heaps of names and labels, labels, list length, longest name and
    // label, sum of the name lengths
    std::string dir(7 * ws, '\0');
    int64_t nlabels = 0;
    for (uint32_t i = 0; i < k; ++i)
      if (!labels[i].empty()) ++nlabels;
    put_word(dir, 0, static_cast<int64_t>(heaps[0].size()));
    put_word(dir, ws, static_cast<int64_t>(heaps[1].size()));
    put_word(dir, 2 * ws, nlabels);
    put_word(dir, 3 * ws, static_cast<int64_t>(list.size()));
    put_word(dir, 4 * ws, static_cast<int64_t>(max_name_len));
    put_word(dir, 5 * ws, static_cast<int64_t>(max_label_len));
    put_word(dir, 6 * ws, static_cast<int64_t>(name_len_sum));
    seq_item(seq_meta, dir);

    if (long_formats || long_informats) {
      std::string heap_counts(8 * ws, '\0');
      put_word(heap_counts, 0, long_formats ? static_cast<int64_t>(heaps[2].size()) : 0);
      put_word(heap_counts, ws, long_informats ? static_cast<int64_t>(heaps[3].size()) : 0);
      seq_item(seq_meta, heap_counts);
    }
    for (size_t kind = 0; kind < 4; ++kind)
      if (!heaps[kind].empty() && !tables[kind].empty())
        seq_item(seq_meta, tables[kind]);
    for (size_t kind = 0; kind < 4; ++kind) {
      if (tables[kind].empty())
        continue;
      for (std::string heap : heaps[kind]) {
        heap.resize(1024, '\0');
        seq_item(seq_meta, heap);
      }
    }
    if (!list.empty())
      seq_item(seq_meta, list);

    /* one record per variable: 0 "NAME", 8 / 16 length of a long format / informat
     * name (words), 24 widths and decimals, 40 0x1c0 (0x180 for longer names, a
     * word), 48 offset,
     * 56 and 60 width, 64 length of name and label, 68 format, 76 informat (blank
     * padded, nul for long names), 84 type, 85 position in the sort order (+ 128 if
     * descending), 86 index flag, 136 number of the variable.
     * With 4 byte words the record has 104 bytes, 120 if aligned to 8, and the
     * fields up to the type are at 4, 8, 12, 28, 32, 36, 40, 44, 48, 56 and 64, the
     * number at 92 (104)
     */
    size_t const record_shift = ws == 8 ? 0 : 20;
    size_t const record_size = ws == 8 ? 160 : (al == 8 ? 120 : 104);
    for (uint32_t i = 0; i < k; ++i) {
      std::string rec(record_size, '\0');
      rec.replace(0, 4, "NAME");
      if (fmts[i].size() > 8) put_word(rec, ws, static_cast<int64_t>(fmts[i].size()));
      if (ifmts[i].size() > 8) put_word(rec, 2 * ws, static_cast<int64_t>(ifmts[i].size()));
      put<uint16_t>(rec, 3 * ws, static_cast<uint16_t>(width[static_cast<R_xlen_t>(i)]));
      put<uint16_t>(rec, 3 * ws + 2, static_cast<uint16_t>(decim[static_cast<R_xlen_t>(i)]));
      put<uint16_t>(rec, 3 * ws + 4, static_cast<uint16_t>(iwidth[static_cast<R_xlen_t>(i)]));
      put<uint16_t>(rec, 3 * ws + 6, static_cast<uint16_t>(idecim[static_cast<R_xlen_t>(i)]));
      put_word(rec, ws == 8 ? 40 : 28, names[i].size() > 8 ? 0x180 : 0x1c0);
      put_word(rec, ws == 8 ? 48 : 32, static_cast<int64_t>(col_offset[i]));
      put<int32_t>(rec, 56 - record_shift, colwidth[static_cast<R_xlen_t>(i)]);
      put<int32_t>(rec, 60 - record_shift, colwidth[static_cast<R_xlen_t>(i)]);
      put<uint16_t>(rec, 64 - record_shift, static_cast<uint16_t>(names[i].size()));
      put<uint16_t>(rec, 66 - record_shift, static_cast<uint16_t>(labels[i].size()));
      if (fmts[i].size() <= 8) rec.replace(68 - record_shift, 8, fmts[i] + std::string(8 - fmts[i].size(), ' '));
      if (ifmts[i].size() <= 8) rec.replace(76 - record_shift, 8, ifmts[i] + std::string(8 - ifmts[i].size(), ' '));
      put<uint8_t>(rec, 84 - record_shift, static_cast<uint8_t>(vartypes[static_cast<R_xlen_t>(i)]));
      put<uint8_t>(rec, 85 - record_shift, static_cast<uint8_t>(sortkeys[static_cast<R_xlen_t>(i)]));
      put<uint8_t>(rec, 86 - record_shift, static_cast<uint8_t>(indexed_flag[i]));
      put<uint16_t>(rec, ws == 8 ? 136 : (al == 8 ? 104 : 92), static_cast<uint16_t>(i + 1));
      seq_item(seq_meta, rec);
    }

    for (const std::string &decl : declarations)
      seq_item(seq_meta, decl);

    seq_word(seq_meta, 0, -2);

    // the rows follow, then -1. The last block is filled up. A row is stored
    // compressed only if that makes it shorter
    uint64_t stream_end = seq_meta.size();
    std::string row_bytes(static_cast<size_t>(rowlength), '\0');
    for (uint32_t r = 0; r <= n; ++r) {
      if (seq_block - stream_end % seq_block < ws)
        stream_end += seq_block - stream_end % seq_block;
      uint64_t stored = r < n ? rowlength : 0;
      if (seq_compress && r < n) {
        if (r % 10000 == 0)
          Rcpp::checkUserInterrupt();
        put_row(row_bytes, 0, r);
        std::string const shorter = seq_compress == 2 ? compress_rdc(row_bytes) : compress_rle(row_bytes);
        stored = std::min<uint64_t>(stored, shorter.size());
        seq_stored.push_back(static_cast<uint32_t>(stored));
      }
      stream_end += ws + stored;
    }
    seq_blocks = (stream_end + seq_block - 1) / seq_block;
  }

  std::fstream sas (filePath, std::ios::out | std::ios::binary);
  if (!sas.is_open())
    Rcpp::stop("could not open file for writing");

  bool const swapit = big_endian;
  int8_t ALIGN_2_VALUE = 0;
  int8_t pkt1 = 0, pkt2 = 0, pkt3 = 0, pkt4 = 0;
  int8_t unk8 = 0;
  int32_t unk32 = 0;
  double unkdub = 0;
  double created = dateval, created2 = 0;
  double modified = dateval, modified2 = 0;
  double thrdts = dateval;
  // sequential files have no pages, SAS writes a page mask of 0
  uint32_t pageseqnum32 = sequential ? 0 : page_mask;

  int32_t
  mn1 = 0, mn2 = 0, mn3 = 0, mn4 = 1619126978, mn5 = -820964173,
    mn6 = 561853, mn7 = -1942894839, mn8 = 286269208;
  // byte 15 is 0x70 in sequential files
  if (sequential) mn4 = 1887562434;

  // magic number
  writebin(mn1, sas, 0);
  writebin(mn2, sas, 0);
  writebin(mn3, sas, 0);
  writebin(mn4, sas, 0);
  writebin(mn5, sas, 0);
  writebin(mn6, sas, 0);
  writebin(mn7, sas, 0);
  writebin(mn8, sas, 0);

  // sequential files of 64 bit Windows have 4 byte words, but 8 byte alignment
  int8_t U64_CHECKER = 51;
  if (bit32 == 1 || windows) U64_CHECKER = 34;
  int8_t ALIGN_CHECKER = 51;
  if (header_align4) ALIGN_CHECKER = 50;
  if (ALIGN_CHECKER == 51) ALIGN_2_VALUE = 4;

  pkt2 = 34, pkt3 = 0;

  // '3' marks 8 byte integers (byte 32) and 4 byte padding of the header (byte 35)
  writebin(U64_CHECKER, sas, swapit);
  writebin(pkt2, sas, swapit);
  writebin(pkt3, sas, swapit);
  writebin(ALIGN_CHECKER, sas, swapit);

  // byte 37 endianness (1 little), byte 39 platform ('1' unix, '2' windows)
  int8_t ENDIANNESS = big_endian ? 0 : 1;
  uint8_t PLATFORM = windows ? 50 : 49;

  pkt1 = 51, pkt3 = 2;
  if (align4) pkt1 = 34;
  writebin(pkt1, sas, swapit);
  writebin(ENDIANNESS, sas, swapit);
  writebin(pkt3, sas, swapit);
  writebin(PLATFORM, sas, swapit);

  // byte 40 and its copy at 64: 1 Unix, 4 Windows
  int8_t const os_family = windows ? 4 : 1;
  pkt2 = 0, pkt3 = 0, pkt4 = 0;
  writebin(os_family, sas, swapit);
  writebin(pkt2, sas, swapit);
  writebin(pkt3, sas, swapit);
  writebin(pkt4, sas, swapit);

  // byte 47 and its copy at 71: a class of multibyte encoding, 20 for UTF-8
  int8_t const multibyte_class = 20;
  pkt1 = 0, pkt2 = 0, pkt3 = 0;
  writebin(pkt1, sas, swapit);
  writebin(pkt2, sas, swapit);
  writebin(pkt3, sas, swapit);
  writebin(multibyte_class, sas, swapit);

  // byte 50 and its copy at 74: 3, 2 in files of 32 bit Linux, apparently the
  // alignment of a double. Byte 51 is 1, unknown
  int8_t const double_align = bit32 && !windows && !big_endian ? 2 : 3;
  pkt1 = 0, pkt2 = 0, pkt4 = 1;
  writebin(pkt1, sas, swapit);
  writebin(pkt2, sas, swapit);
  writebin(double_align, sas, swapit);
  writebin(pkt4, sas, swapit);

  // bytes 28 to 31 of the magic number again
  pkt1 = 24, pkt2 = 31, pkt3 = 16, pkt4 = 17;
  writebin(pkt1, sas, swapit);
  writebin(pkt2, sas, swapit);
  writebin(pkt3, sas, swapit);
  writebin(pkt4, sas, swapit);

  int8_t ALIGN_CHECKER2 = 51;
  if (header_align4) ALIGN_CHECKER2 = 50;

  pkt1 = 0, pkt2 = 34, pkt3 = 0, pkt4 = 0;

  writebin(U64_CHECKER, sas, swapit);
  writebin(pkt2, sas, swapit);
  writebin(pkt3, sas, swapit);
  writebin(ALIGN_CHECKER2, sas, swapit);

  pkt1 = 51, pkt2 = 0, pkt3 = 2, pkt4 = 0;
  if (align4) pkt1 = 34;
  writebin(pkt1, sas, swapit);
  writebin(ENDIANNESS, sas, swapit);
  writebin(pkt3, sas, swapit);
  writebin(PLATFORM, sas, swapit);

  // byte 65 is byte 35 again, 66 and 67 are unknown
  pkt2 = 51, pkt3 = 1, pkt4 = 35;
  if (header_align4) pkt2 = 50, pkt4 = 34;
  writebin(os_family, sas, swapit);
  writebin(pkt2, sas, swapit);
  writebin(pkt3, sas, swapit);
  writebin(pkt4, sas, swapit);

  pkt1 = 51, pkt2 = 0, pkt3 = 0;
  if (align4) pkt1 = 34;
  // byte 70: file encoding
  writebin(pkt1, sas, swapit);
  writebin(unk8, sas, swapit);
  writebin(encoding, sas, swapit);
  writebin(multibyte_class, sas, swapit);

  // byte 73: 16 on Windows, 0 in 32 bit big endian files, unknown
  pkt1 = 0, pkt2 = windows ? 16 : (big_endian && bit32 ? 0 : 32);
  pkt4 = 1;
  writebin(pkt1, sas, swapit);
  writebin(pkt2, sas, swapit);
  writebin(double_align, sas, swapit);
  writebin(pkt4, sas, swapit);

  writebin(unk32, sas, swapit);
  writebin(unk32, sas, swapit);

  std::string sasfile = "SAS FILE";
  writestr(sasfile, static_cast<int32_t>(sasfile.size()), sas);

  // sequential files have no data set name: 32 blanks, then zeros
  if (sequential) dataset = std::string(32, ' ') + std::string(32, '\0');
  dataset.resize(64, ' ');
  writestr(dataset, 64, sas);

  std::string filetype = "DATA";
  writestr(filetype, 8, sas);

  // byte 84 "SAS FILE", 92 data set name, 156 file type, then four timestamps,
  // header size, page size and page count
  if (ALIGN_2_VALUE == 4) {
    writebin(unk32, sas, swapit);
  }

  writebin(created, sas, swapit);
  writebin(modified, sas, swapit);
  writebin(created2, sas, swapit);
  writebin(modified2, sas, swapit);

  if (sequential) {
    headersize = static_cast<int32_t>(seq_block);
    writebin(headersize, sas, swapit);
    writebin(static_cast<int32_t>(seq_block), sas, swapit);
    if (ws == 8)
      writebin(static_cast<int64_t>(seq_blocks), sas, swapit);
    else
      writebin(static_cast<int32_t>(seq_blocks), sas, swapit);
  } else {
    writebin(headersize, sas, swapit);
    writebin(static_cast<int32_t>(page_size), sas, swapit);

    if (bit32)
      writebin(static_cast<int32_t>(total_pages), sas, swapit);
    else
      writebin(static_cast<int64_t>(total_pages), sas, swapit);
  }

  // 1 if a file was written through CEDA, for another platform or encoding
  int32_t const ceda = 0;
  writebin(ceda, sas, swapit);
  writebin(unk32, sas, swapit);

  std::string sasrel = "9.0401M7";
  sasrel.resize(8);

  std::string sasserv = windows ? (align4 ? "W32_7PRO" : "X64_10PRO") : "Linux";
  sasserv.resize(16);

  std::string osver = "";
  osver.resize(16);

  std::string osmaker = "";
  osmaker.resize(16);

  std::string osname = windows ? "" : "x86_64";
  osname.resize(16);

  writestr(sasrel, 8, sas);
  writestr(sasserv, 16, sas);
  writestr(osver, 16, sas);
  writestr(osmaker, 16, sas);
  writestr(osname, 16, sas);

  // passwords: low 32 bits of the creation time, followed by the same value XORed
  // with the hash of the read, write and alter password ("LNoe" if there is none).
  // They are little endian in big endian files as well
  uint64_t created_bits = 0;
  std::memcpy(&created_bits, &created, sizeof(created_bits));
  uint32_t salt = static_cast<uint32_t>(created_bits);
  writebin(salt, sas, false);
  for (R_xlen_t i = 0; i < 3; ++i) {
    uint32_t const stored = salt ^ password_hash(Rcpp::as<std::string>(passwords[i]));
    writebin(stored, sas, false);
  }

  // 1 in files written by SAS Explorer
  int32_t const sas_explorer = 0;
  writebin(unk32, sas, swapit);
  writebin(sas_explorer, sas, swapit);
  writebin(unkdub, sas, swapit);

  // page mask at 320 | 328
  writebin(pageseqnum32, sas, swapit);
  // 1 in files with integrity constraints
  int32_t const has_constraints = 0;
  writebin(has_constraints, sas, swapit);

  writebin(thrdts, sas, swapit);

  if (headersize < static_cast<int32_t>(sas.tellg()))
    Rcpp::stop("headersize too small");

  uint64_t const num_zeros = static_cast<uint64_t>(headersize - sas.tellg());

  std::string const zeros(static_cast<size_t>(num_zeros), '\0');
  sas.write(zeros.data(), static_cast<std::streamsize>(zeros.size()));

  // end of header -------------------------------------------------------- //

  if (sequential) {
    std::string out = seq_meta;
    uint64_t written = 0;
    std::string row_bytes(static_cast<size_t>(rowlength), '\0');
    for (uint32_t r = 0; r < n; ++r) {
      if (r % 10000 == 0)
        Rcpp::checkUserInterrupt();
      put_row(row_bytes, 0, r);
      if (seq_compress && seq_stored[r] < rowlength) {
        std::string const shorter = seq_compress == 2 ? compress_rdc(row_bytes) : compress_rle(row_bytes);
        seq_word(out, written, static_cast<int64_t>(shorter.size()));
        out += shorter;
      } else {
        seq_word(out, written, static_cast<int64_t>(rowlength));
        out += row_bytes;
      }
      if (out.size() > 1048576) {
        sas.write(out.data(), static_cast<std::streamsize>(out.size()));
        written += out.size();
        out.clear();
      }
    }
    seq_word(out, written, -1);
    out.resize(static_cast<size_t>(seq_blocks * seq_block - written), '\0');
    sas.write(out.data(), static_cast<std::streamsize>(out.size()));
    sas.close();
    if (!sas)
      Rcpp::stop("could not write file");
    return;
  }

  uint64_t row = 0;

  for (uint64_t pg = 0; pg < pagecount; ++pg) {
    Rcpp::checkUserInterrupt();

    std::string page(page_size, '\0');
    uint64_t const number = pg + 1 + (!index.empty() && pg + 1 >= root_at ? 1 : 0);
    put<uint32_t>(page, 0, page_mask ^ static_cast<uint32_t>(number));

    bool const is_meta = pg < meta_pages;
    bool const is_mix = pg + 1 == meta_pages && rows_on_mix > 0;

    uint16_t page_type = 256, blocks = 0, pointers = 0;
    uint64_t rows = 0, data_at = page_header;

    if (is_meta) {
      size_t const from = page_first[static_cast<size_t>(pg)];
      size_t const to = pg + 1 < meta_pages ? page_first[static_cast<size_t>(pg) + 1] : sh.size();
      page_type = is_mix ? 512 : 0;
      // page header: mask ^ page, at 2 * il the observation number of the first
      // row (zero if it is the first one), at 3 * il the free bytes
      if (from > meta_end)
        put_il(page, 2 * il, from - meta_end + 1);
      pointers = static_cast<uint16_t>(to - from + 1);

      uint64_t at = page_size;
      for (size_t i = from; i <= to; ++i) {
        size_t const ptr = page_header + (i - from) * pointer_size;
        bool const last = i == to;
        uint64_t const len = last ? 0 : sh[i].size();
        at -= len;
        if (!last)
          page.replace(static_cast<size_t>(at), static_cast<size_t>(len), sh[i]);
        if (bit32) {
          put<uint32_t>(page, ptr, static_cast<uint32_t>(at));
          put<uint32_t>(page, ptr + 4, static_cast<uint32_t>(len));
        } else {
          put<uint64_t>(page, ptr, at);
          put<uint64_t>(page, ptr + 8, len);
        }
        // pointer: offset, length, compression (4 compressed row, 1 closing
        // pointer), type (1 column metadata and rows of compressed files)
        put<uint8_t>(page, ptr + 2 * il, last ? 1 : sh_comp[i]);
        put<uint8_t>(page, ptr + 2 * il + 1, last ? 0 : sh_type[i]);
      }

      if (is_mix) {
        rows = rows_on_mix;
        data_at = pointer_end + mix_pad;
      }
      blocks = static_cast<uint16_t>(pointers + rows);
    } else {
      rows = std::min<uint64_t>(rows_per_page, n - row);
      blocks = static_cast<uint16_t>(rows);
    }

    // like SAS: the bitmap is sized for the capacity of the page, not for its rows
    uint64_t const capacity = rows == 0 ? 0 : is_meta ? mix_capacity : rows_per_page;
    uint64_t used_bytes = page_header + pointers * pointer_size + rows * rowlength + (capacity + 7) / 8;
    if (rows > 0 && is_meta) used_bytes += mix_pad;
    if (is_meta) {
      size_t const to = pg + 1 < meta_pages ? page_first[static_cast<size_t>(pg) + 1] : sh.size();
      for (size_t i = page_first[static_cast<size_t>(pg)]; i < to; ++i)
        used_bytes += sh[i].size();
    }
    put_il(page, 3 * il, page_size > used_bytes ? page_size - used_bytes : 0);
    put<uint16_t>(page, page_header - 8, page_type);
    put<uint16_t>(page, page_header - 6, blocks);
    put<uint16_t>(page, page_header - 4, pointers);

    for (uint64_t r = 0; r < rows; ++r, ++row) {
      put_row(page, static_cast<size_t>(data_at), row);
      data_at += rowlength;
    }

    sas.write(page.data(), static_cast<std::streamsize>(page.size()));
    if (!index.empty() && pg + 2 == root_at)
      sas.write(index[0].data(), static_cast<std::streamsize>(page_size));
  }

  for (size_t i = 1; i < index.size(); ++i)
    sas.write(index[i].data(), static_cast<std::streamsize>(page_size));

  if (!amd.empty()) {
    std::string page(page_size, '\0');
    put<uint32_t>(page, 0, page_mask ^ static_cast<uint32_t>(amd_page));
    put_il(page, 3 * il, page_size - amd_used);
    uint16_t const pointers = static_cast<uint16_t>(amd.size() + 1);
    put<uint16_t>(page, page_header - 8, 1024);
    put<uint16_t>(page, page_header - 6, pointers);
    put<uint16_t>(page, page_header - 4, pointers);

    uint64_t at = page_size;
    for (size_t i = 0; i <= amd.size(); ++i) {
      bool const last = i == amd.size();
      size_t const ptr = page_header + i * pointer_size;
      // the closing pointer spans the free space
      uint64_t const len = last ? page_size - amd_used : amd[i].size();
      uint64_t const start = last ? page_header + pointers * pointer_size : at - len;
      if (!last) {
        at = start;
        page.replace(static_cast<size_t>(at), static_cast<size_t>(len), amd[i]);
      }
      if (bit32) {
        put<uint32_t>(page, ptr, static_cast<uint32_t>(start));
        put<uint32_t>(page, ptr + 4, static_cast<uint32_t>(len));
      } else {
        put<uint64_t>(page, ptr, start);
        put<uint64_t>(page, ptr + 8, len);
      }
      put<uint8_t>(page, ptr + 2 * il, last ? 1 : 0);
      put<uint8_t>(page, ptr + 2 * il + 1, 1);
    }
    sas.write(page.data(), static_cast<std::streamsize>(page.size()));
  }

  // closing flushes the buffer, which can fail as well
  sas.close();
  if (!sas)
    Rcpp::stop("could not write file");

  if (index_columns.empty())
    return;

  // only the indexed columns of the rows are kept
  std::vector<uint64_t> key_offset(k, 0);
  size_t key_rowlength = 0;
  for (uint32_t j = 0; j < k; ++j) {
    if (!indexed_flag[j])
      continue;
    key_offset[j] = key_rowlength;
    key_rowlength += static_cast<size_t>(colwidth[static_cast<R_xlen_t>(j)]);
  }

  std::string key_rows(static_cast<size_t>(n) * key_rowlength, '\0');
  std::string one(static_cast<size_t>(rowlength), '\0');
  std::vector<uint32_t> row_page(n), row_record(n);
  for (uint32_t r = 0; r < n; ++r) {
    if (r % 10000 == 0)
      Rcpp::checkUserInterrupt();
    put_row(one, 0, r);
    for (uint32_t j = 0; j < k; ++j)
      if (indexed_flag[j])
        key_rows.replace(r * key_rowlength + static_cast<size_t>(key_offset[j]), static_cast<size_t>(colwidth[static_cast<R_xlen_t>(j)]),
                         one, static_cast<size_t>(col_offset[j]), static_cast<size_t>(colwidth[static_cast<R_xlen_t>(j)]));

    // rows are located by page and record, both counted from 1
    if (compress) {
      row_page[r] = sh_page[meta_end + r];
      row_record[r] = sh_pos[meta_end + r];
    } else if (r < rows_on_mix) {
      row_page[r] = meta_pages;
      row_record[r] = mix_pointers + r + 1;
    } else {
      uint64_t const rest = r - rows_on_mix;
      row_page[r] = static_cast<uint32_t>(meta_pages + 1 + rest / rows_per_page);
      row_record[r] = static_cast<uint32_t>(rest % rows_per_page + 1);
    }
  }

  std::string header(512, '\0');
  std::ifstream written(filePath, std::ios::in | std::ios::binary);
  if (!written.read(&header[0], static_cast<std::streamsize>(header.size())))
    Rcpp::stop("could not read the written file");

  writesasndx(indexpath, header, key_rows, key_rowlength, index_columns, key_offset, colwidth, vartypes,
              row_page, row_record, page_mask, update_cycle, windows);
}
