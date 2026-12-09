/*
 * Copyright (C) 2026 Jan Marvin Garbuszus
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

#include <stdint.h>
#include <map>
#include <set>

#include "sas.h"

// little endian unsigned integer of n bytes, never reads outside of buf
static uint64_t cat_uint(const std::string& buf, uint64_t pos, uint64_t n) {
  if (pos > buf.size() || n > buf.size() - pos)
    Rcpp::stop("invalid catalog file");
  uint64_t value = 0;
  for (uint64_t i = n; i > 0; --i)
    value = (value << 8) | static_cast<uint8_t>(buf[static_cast<size_t>(pos + i - 1)]);
  return value;
}

static std::string cat_bytes(const std::string& buf, uint64_t pos, uint64_t n) {
  if (pos > buf.size() || n > buf.size() - pos)
    Rcpp::stop("invalid catalog file");
  return buf.substr(static_cast<size_t>(pos), static_cast<size_t>(n));
}

static std::string drop_nul(std::string s) {
  s.erase(std::remove(s.begin(), s.end(), '\0'), s.end());
  return s;
}

// a string ends at the first nul, as the strings of data sets
static SEXP cat_string(const std::string& s) {
  size_t const len = std::min(s.find('\0'), s.size());
  return Rf_mkCharLenCE(s.data(), static_cast<int>(len), CE_NATIVE);
}

// character values are padded with blanks or nul
static SEXP cat_key(const std::string& key) {
  size_t len = key.size();
  while (len > 0 && (key[len - 1] == ' ' || key[len - 1] == '\0')) --len;
  return cat_string(key.substr(0, len));
}

struct CatEntry {
  std::string name;
  bool informat = false;
  uint64_t page = 0;
  uint64_t off = 0;
  // the records of an entry of a sequential catalog
  std::string records;
};

struct CatRecord {
  uint64_t start = 0;
  uint64_t len = 0;
};

// [[Rcpp::export]]
Rcpp::List readsas7bcat(const std::string filePath, const bool debug) {

  std::ifstream file(filePath.c_str(), std::ios::in | std::ios::binary);
  if (!file) Rcpp::stop("could not open file");
  std::ostringstream content;
  content << file.rdbuf();
  std::string const cat = content.str();

  if (cat.size() < 1024 || cat.compare(156, 7, "CATALOG") != 0)
    Rcpp::stop("not a SAS catalog file");
  if (cat[37] != 1)
    Rcpp::stop("big endian catalog files are not supported");

  bool const u64 = cat[32] == '3';
  uint64_t const align = cat[35] == '3' ? 4 : 0;
  uint64_t const ptr = u64 ? 8 : 4;
  // 32 bit catalogs do not align to 8 bytes
  bool const win32 = !u64 && align == 0;
  uint64_t const gap = win32 ? 0 : 4;

  uint64_t const header_size = cat_uint(cat, 196 + align, 4);
  uint64_t const page_size = cat_uint(cat, 200 + align, 4);
  if (page_size == 0 || header_size > cat.size())
    Rcpp::stop("invalid catalog directory");
  uint64_t const page_count = (cat.size() - header_size) / page_size;

  // byte 15 of the magic number is 0x73 in catalogs of the sequential (tape) engine
  bool const sequential = static_cast<uint8_t>(cat[15]) == 0x73;

  // #nocov start
  if (debug) {
    uint8_t const encoding = static_cast<uint8_t>(cat[70]);
    std::string const enc = SASEncoding(encoding);
    double created = 0, modified = 0;
    uint64_t bits = cat_uint(cat, 164 + align, 8);
    std::memcpy(&created, &bits, sizeof(created));
    bits = cat_uint(cat, 172 + align, 8);
    std::memcpy(&modified, &bits, sizeof(modified));
    std::string const name = drop_nul(cat_bytes(cat, 92, 64));
    Rcpp::Rcout << tfm::format("%s, %d bytes\nheader\n", filePath, cat.size());
    Rcpp::Rcout << tfm::format("  %-24s %s\n", "magic number (12-31)", hex_bytes(cat_bytes(cat, 12, 20)));
    Rcpp::Rcout << tfm::format("  %-24s %s\n", "kind (byte 15)", sequential ? "sequential catalog" : "catalog");
    Rcpp::Rcout << tfm::format("  %-24s %d bytes (byte 32 = 0x%02x)\n", "integers", ptr,
                               static_cast<uint32_t>(static_cast<uint8_t>(cat[32])));
    Rcpp::Rcout << tfm::format("  %-24s %d bytes (byte 35 = 0x%02x)\n", "header alignment", align,
                               static_cast<uint32_t>(static_cast<uint8_t>(cat[35])));
    Rcpp::Rcout << tfm::format("  %-24s %d %s (byte 70)\n", "encoding", encoding, enc.empty() ? "unknown" : enc);
    Rcpp::Rcout << tfm::format("  %-24s \"%s\"\n", "catalog name",
                               printable(name.substr(0, name.find_last_not_of(' ') + 1)));
    Rcpp::Rcout << tfm::format("  %-24s %s\n", "created", sas_datetime(created));
    Rcpp::Rcout << tfm::format("  %-24s %s\n", "modified", sas_datetime(modified));
    Rcpp::Rcout << tfm::format("  %-24s %d\n", "header size", header_size);
    Rcpp::Rcout << tfm::format("  %-24s %d\n", sequential ? "block size" : "page size", page_size);
    Rcpp::Rcout << tfm::format("  %-24s %d%s\n", sequential ? "blocks" : "pages", page_count,
                               (cat.size() - header_size) % page_size ? ", the last one incomplete" : "");
  }
  // #nocov end

  // The directory is a tree of pages starting at the first one
  uint64_t const page_header = u64 ? 32 : 16;
  uint64_t const record_size = 48 + ptr;
  std::vector<uint64_t> todo(1, 1);
  std::set<uint64_t> visited_pages;
  std::vector<CatEntry> entries;
  std::map<std::string, size_t> entry_index;
  // entries which are neither formats nor informats
  std::vector<std::string> other_types, other_names;

  /* A sequential catalog is a stream after the header, cut into blocks of the
   * page size, like a sequential data set: items of a length word and as many
   * bytes, a length word starts in the next block if fewer than 8 bytes are
   * left. First the library item (XLES), then for each entry an XLEOBJS item:
   * 8 type, 44 length of the name (16 bit), 46 name. The records of the entry
   * follow as pairs of items: {length, type} (8 bytes each) and the data. -2
   * ends an entry, -1 the catalog.
   */
  if (sequential) {
    todo.clear();
    uint64_t const stream_size = cat.size() - header_size;
    uint64_t at = 0;

    auto word = [&](uint64_t& pos) {
      if (page_size - pos % page_size < 8)
        pos += page_size - pos % page_size;
      uint64_t const value = cat_uint(cat, header_size + pos, 8);
      pos += 8;
      return static_cast<int64_t>(value);
    };
    auto item = [&](uint64_t& pos) {
      int64_t const len = word(pos);
      if (len < 0 || static_cast<uint64_t>(len) > stream_size - std::min(pos, stream_size))
        Rcpp::stop("invalid sequential catalog");
      std::string bytes = cat_bytes(cat, header_size + pos, static_cast<uint64_t>(len));
      pos += static_cast<uint64_t>(len);
      return bytes;
    };

    std::string const library = item(at);
    if (library.compare(0, 4, "XLES") != 0)
      Rcpp::stop("invalid sequential catalog");

    // #nocov start
    if (debug)
      Rcpp::Rcout << tfm::format("stream after the header, %d byte blocks, 8 byte length words\n"
                                 "  library item, %d bytes\n", page_size, library.size());
    // #nocov end

    for (;;) {
      uint64_t next = at;
      if (word(next) == -1)
        break;
      std::string const object = item(at);
      if (object.size() < 82 || object.compare(0, 8, "XLEOBJS ") != 0)
        Rcpp::stop("invalid sequential catalog");

      std::string const type = drop_nul(object.substr(8, 8));
      uint64_t const name_len = std::min(cat_uint(object, 44, 2), static_cast<uint64_t>(32));
      std::string const entry_name = object.substr(46, static_cast<size_t>(name_len));

      std::string records;
      for (;;) {
        next = at;
        if (word(next) == -2) {
          at = next;
          break;
        }
        std::string const info = item(at);
        uint64_t const len = cat_uint(info, 0, 8);
        uint64_t const rtype = cat_uint(info, 8, 8);
        std::string const data = item(at);
        if (len != data.size() || rtype > 0xffff || len > 0xffffffff)
          Rcpp::stop("invalid sequential catalog");
        // records of {uint16 type, uint32 length, data}, as in catalogs on disk
        for (uint64_t b = 0; b < 2; ++b)
          records.push_back(static_cast<char>((rtype >> (8 * b)) & 0xff));
        for (uint64_t b = 0; b < 4; ++b)
          records.push_back(static_cast<char>((len >> (8 * b)) & 0xff));
        records.append(data);
      }

      // #nocov start
      if (debug)
        Rcpp::Rcout << tfm::format("  entry at %d: %-8s \"%s\", %d bytes of records\n", header_size + at,
                                   type, printable(entry_name), records.size());
      // #nocov end

      bool const informat = type == "INFMT   " || type == "INFMTC  ";
      if (!informat && type != "FORMAT  " && type != "FORMATC ") {
        other_types.push_back(type);
        other_names.push_back(entry_name);
        continue;
      }
      CatEntry entry;
      entry.name = entry_name;
      entry.informat = informat;
      if (type == "FORMATC " || type == "INFMTC  ") entry.name = "$" + entry.name;
      entry.records = records;
      std::string const key = (informat ? "i" : "f") + entry.name;
      std::map<std::string, size_t>::iterator const found = entry_index.find(key);
      if (found == entry_index.end()) {
        entry_index[key] = entries.size();
        entries.push_back(entry);
      } else {
        entries[found->second] = entry;
      }
    }
  }

  while (!todo.empty()) {
    uint64_t const page = todo.back();
    todo.pop_back();
    if (page < 1 || page > page_count || !visited_pages.insert(page).second)
      Rcpp::stop("invalid catalog directory");
    std::string const pg = cat_bytes(cat, header_size + (page - 1) * page_size, page_size);

    uint64_t const count = cat_uint(pg, page_header + 4, 2);
    uint64_t const level = cat_uint(pg, page_header + 8, 4);

    // #nocov start
    if (debug) {
      if (visited_pages.size() == 1)
        Rcpp::Rcout << "directory, a tree of pages\n";
      Rcpp::Rcout << tfm::format("  page %d at %d: %s, level %d, %d records\n", page,
                                 header_size + (page - 1) * page_size, level > 0 ? "inner" : "leaf", level, count);
    }
    // #nocov end

    if (level > 0) {
      // each record ends with the page number of a child
      uint64_t const first = page_header + (u64 ? 16 : 12);
      std::vector<uint64_t> ends;
      for (uint64_t i = 0; i < count; ++i)
        ends.push_back(cat_uint(pg, first + 2 * i, 2));
      std::sort(ends.begin(), ends.end());
      if (!ends.empty()) ends.erase(ends.begin());
      ends.push_back(page_size);
      // the stack is processed from the back, the highest record comes first
      for (size_t i = 0; i < ends.size(); ++i)
        todo.push_back(cat_uint(pg, ends[i] - ptr, ptr));
    } else {
      // fixed size records at the end of the page
      for (uint64_t i = 1; i <= count; ++i) {
        if (i * record_size > page_size) Rcpp::stop("invalid catalog directory");
        uint64_t const pos = page_size - i * record_size;

        std::string const type = drop_nul(cat_bytes(pg, pos, 8));
        bool const informat = type == "INFMT   " || type == "INFMTC  ";
        std::string const entry_name = drop_nul(cat_bytes(pg, pos + 8, 32));

        // #nocov start
        if (debug)
          Rcpp::Rcout << tfm::format("    %-8s \"%s\", page %d, offset %d\n", type, printable(entry_name),
                                     cat_uint(pg, pos + 40, ptr), cat_uint(pg, pos + 40 + ptr, 2));
        // #nocov end
        if (!informat && type != "FORMAT  " && type != "FORMATC ") {
          // SYSRESR is the internal bitmap of the catalog
          if (type != "SYSRESR ") {
            other_types.push_back(type);
            other_names.push_back(entry_name);
          }
          continue;
        }

        CatEntry entry;
        entry.name = entry_name;
        entry.informat = informat;
        if (type == "FORMATC " || type == "INFMTC  ") entry.name = "$" + entry.name;
        entry.page = cat_uint(pg, pos + 40, ptr);
        entry.off = cat_uint(pg, pos + 40 + ptr, 2);

        // a format and an informat can share their name
        std::string const key = (informat ? "i" : "f") + entry.name;
        std::map<std::string, size_t>::iterator const found = entry_index.find(key);
        if (found == entry_index.end()) {
          entry_index[key] = entries.size();
          entries.push_back(entry);
        } else {
          entries[found->second] = entry;
        }
      }
    }
  }

  std::vector<Rcpp::List> formats;
  std::vector<std::string> format_names;

  for (size_t e = 0; e < entries.size(); ++e) {

    Rcpp::checkUserInterrupt();

    std::string const name = entries[e].name;
    const char * const cname = name.c_str();

    std::string block;
    if (sequential) {
      block = entries[e].records;
    } else {
      // the directory points to a XLSR record, which points to the first block
      if (entries[e].page < 1 || entries[e].page > page_count)
        Rcpp::stop("invalid catalog entry: %s", cname);
      uint64_t const xlsr = header_size + (entries[e].page - 1) * page_size + entries[e].off;
      if (xlsr + 3 * ptr > cat.size() || cat.compare(static_cast<size_t>(xlsr), 4, "XLSR") != 0)
        Rcpp::stop("invalid catalog entry: %s", cname);

      uint64_t page = cat_uint(cat, xlsr + ptr, ptr);
      uint64_t off = cat_uint(cat, xlsr + 2 * ptr, 2);

      uint64_t const block_header = u64 ? 32 : 16;
      std::set<uint64_t> visited_blocks;

      // #nocov start
      if (debug)
        Rcpp::Rcout << tfm::format("entry \"%s\" (%s), XLSR record at %d\n", printable(name),
                                   entries[e].informat ? "informat" : "format", xlsr);
      // #nocov end

      while (page > 0) {
        if (page > page_count)
          Rcpp::stop("invalid catalog entry: %s", cname);
        uint64_t const pos = header_size + (page - 1) * page_size + off;
        if (pos + block_header > cat.size() || !visited_blocks.insert(pos).second)
          Rcpp::stop("invalid catalog entry: %s", cname);

        uint64_t const len = cat_uint(cat, pos + ptr + 2, 2);
        if (pos + block_header + len > cat.size())
          Rcpp::stop("invalid catalog entry: %s", cname);

        block.append(cat, static_cast<size_t>(pos + block_header), static_cast<size_t>(len));

        // #nocov start
        if (debug)
          Rcpp::Rcout << tfm::format("  block at %d (page %d, offset %d), %d bytes\n", pos, page, off, len);
        // #nocov end
        page = cat_uint(cat, pos, ptr);
        off = cat_uint(cat, pos + ptr, 2);
      }
    }

    // records of {uint16 type, uint32 length, data}
    std::vector<CatRecord> headers, ranges, labels;
    uint64_t next = 0;
    while (next + 6 <= block.size()) {
      uint64_t const type = cat_uint(block, next, 2);
      CatRecord record;
      record.len = cat_uint(block, next + 2, 4);
      record.start = next + 6;
      next = record.start + record.len;
      if (type == 3) headers.push_back(record);
      if (type == 4) ranges.push_back(record);
      if (type == 5) labels.push_back(record);
    }
    // #nocov start
    if (debug) {
      if (sequential)
        Rcpp::Rcout << tfm::format("entry \"%s\" (%s)\n", printable(name), entries[e].informat ? "informat" : "format");
      Rcpp::Rcout << tfm::format("  records: %d bytes, %d headers (type 3), %d ranges (type 4), %d labels (type 5)%s\n",
                                 block.size(), headers.size(), ranges.size(), labels.size(),
                                 next == block.size() ? "" : ", the last record is incomplete");
    }
    // #nocov end

    if (next > block.size() || headers.empty())
      Rcpp::stop("invalid catalog entry: %s", cname);

    // the first byte of a label record is its kind: 5 value of a numeric informat,
    // 6 text, 7 value of a character informat, 9 nested format, 12 picture
    bool picture = false, numeric_values = false;
    for (size_t i = 0; i < labels.size(); ++i) {
      uint64_t const kind = cat_uint(block, labels[i].start, 1);
      if (kind == 12) picture = true;
      if (kind == 5) numeric_values = true;
    }
    bool const informat = entries[e].informat;

    R_xlen_t const nlabels = static_cast<R_xlen_t>(labels.size());
    Rcpp::CharacterVector label(nlabels, NA_STRING), nested(nlabels, NA_STRING);
    // only used by informats
    Rcpp::NumericVector value(nlabels, NA_REAL);
    Rcpp::CharacterVector special(nlabels, NA_STRING);
    // only used by picture formats
    Rcpp::CharacterVector prefix(nlabels, NA_STRING), fill(nlabels, NA_STRING), decsep(nlabels, NA_STRING);
    Rcpp::CharacterVector dig3sep(nlabels, NA_STRING), datatype(nlabels, NA_STRING);
    Rcpp::NumericVector mult(nlabels, NA_REAL);

    for (R_xlen_t i = 0; i < nlabels; ++i) {
      uint64_t const pos = labels[static_cast<size_t>(i)].start;
      uint64_t const kind = cat_uint(block, pos, 1);
      uint64_t const flag = cat_uint(block, pos + 1, 1);

      if (kind == 9) {
        // the second byte holds the decimals, 255 if none were given
        std::string target = drop_nul(cat_bytes(block, pos + 8, 32));
        size_t const first = target.find_first_not_of(" \t\r\n");
        size_t const last = target.find_last_not_of(" \t\r\n");
        target = first == std::string::npos ? "" : target.substr(first, last - first + 1);
        target += std::to_string(cat_uint(block, pos + 2, 2)) + ".";
        if (flag != 255) target += std::to_string(flag);
        SET_STRING_ELT(nested, i, cat_string(target));
      } else if (informat && (flag == 1 || flag == 2)) {
        SET_STRING_ELT(special, i, Rf_mkChar(flag == 1 ? "_same_" : "_error_"));
      } else if (kind == 5) {
        uint64_t const bits = cat_uint(block, pos + 2, 8);
        double number = 0;
        std::memcpy(&number, &bits, sizeof(double));
        uint64_t const tag = (bits >> 40) & 0xff;
        if (std::isnan(number) && tag >= 0xe4) {
          // missing values: 255 is ._, 254 is ., 253 and below are .A to .Z
          std::string text = tag == 255 ? "._" : ".";
          if (tag < 254) text += static_cast<char>('A' + (253 - tag));
          SET_STRING_ELT(special, i, cat_string(text));
        } else {
          value[i] = number;
        }
      } else if (kind == 12) {
        // the flag is the date type, the prefix is stored behind the template
        if (flag >= 1 && flag <= 3)
          SET_STRING_ELT(datatype, i, Rf_mkChar(flag == 1 ? "date" : flag == 2 ? "time" : "datetime"));
        SET_STRING_ELT(fill, i, cat_string(cat_bytes(block, pos + 2, 1)));
        SET_STRING_ELT(decsep, i, cat_string(cat_bytes(block, pos + 3, 1)));
        SET_STRING_ELT(dig3sep, i, cat_string(cat_bytes(block, pos + 4, 1)));
        uint64_t const bits = cat_uint(block, pos + 20, 8);
        std::memcpy(&mult[i], &bits, sizeof(double));
        SET_STRING_ELT(prefix, i, cat_string(cat_bytes(block, pos + 29 + cat_uint(block, pos + 6, 2), cat_uint(block, pos + 8, 2))));
        SET_STRING_ELT(label, i, cat_string(cat_bytes(block, pos + 29, cat_uint(block, pos + 12, 2))));
      } else {
        SET_STRING_ELT(label, i, cat_string(cat_bytes(block, pos + 4, cat_uint(block, pos + 2, 2))));
      }
    }

    R_xlen_t const n = static_cast<R_xlen_t>(ranges.size());
    std::vector<R_xlen_t> index;
    std::vector<uint64_t> flags;
    std::vector<bool> used(labels.size(), false);

    for (size_t i = 0; i < ranges.size(); ++i) {
      uint64_t const idx = cat_uint(block, ranges[i].start + 4 + gap, 4);
      if (idx >= labels.size())
        Rcpp::stop("invalid catalog entry: %s", cname);
      used[static_cast<size_t>(idx)] = true;
      index.push_back(static_cast<R_xlen_t>(idx));
      flags.push_back(cat_uint(block, ranges[i].start + 1, 1));
    }

    // informats read text, unless all of their ranges are numeric
    bool is_chr = !name.empty() && name[0] == '$';
    if (informat) {
      is_chr = false;
      for (size_t i = 0; i < ranges.size(); ++i)
        if (cat_uint(block, ranges[i].start, 1) != 1) is_chr = true;
    }

    // the layout of character ranges is unknown for 32 bit catalogs
    if (is_chr && win32) {
      bool supported = true;
      for (size_t i = 0; i < ranges.size(); ++i) {
        uint64_t const kind = cat_uint(block, ranges[i].start, 1);
        if (kind != 3 && kind != 10) supported = false;
      }
      if (!supported) {
        // #nocov start
        if (debug)
          Rcpp::Rcout << "  skipped, the layout of character ranges of 32 bit catalogs is unknown\n";
        // #nocov end
        Rcpp::warning("skipping %s: character ranges of 32 bit catalogs are not supported", cname);
        continue;
      }
    }

    // the label of other is the one no range refers to
    for (size_t i = 0; i < used.size(); ++i) {
      if (!used[i]) index.push_back(static_cast<R_xlen_t>(i));
    }
    R_xlen_t const nrow = static_cast<R_xlen_t>(index.size());

    Rcpp::CharacterVector label_col(nrow), nested_col(nrow), missing(nrow);
    Rcpp::LogicalVector start_excl(nrow), end_excl(nrow), other(nrow);
    Rcpp::NumericVector value_col(nrow);
    Rcpp::CharacterVector special_col(nrow), prefix_col(nrow), fill_col(nrow), decsep_col(nrow), dig3sep_col(nrow), datatype_col(nrow);
    Rcpp::NumericVector mult_col(nrow);

    for (R_xlen_t i = 0; i < nrow; ++i) {
      R_xlen_t const idx = index[static_cast<size_t>(i)];
      SET_STRING_ELT(label_col, i, STRING_ELT(label, idx));
      SET_STRING_ELT(nested_col, i, STRING_ELT(nested, idx));
      SET_STRING_ELT(missing, i, NA_STRING);
      value_col[i] = value[idx];
      SET_STRING_ELT(special_col, i, STRING_ELT(special, idx));
      SET_STRING_ELT(prefix_col, i, STRING_ELT(prefix, idx));
      SET_STRING_ELT(fill_col, i, STRING_ELT(fill, idx));
      SET_STRING_ELT(decsep_col, i, STRING_ELT(decsep, idx));
      SET_STRING_ELT(dig3sep_col, i, STRING_ELT(dig3sep, idx));
      SET_STRING_ELT(datatype_col, i, STRING_ELT(datatype, idx));
      mult_col[i] = mult[idx];
      other[i] = i >= n;
      if (i < n) {
        start_excl[i] = (flags[static_cast<size_t>(i)] & 4) != 0;
        end_excl[i] = (flags[static_cast<size_t>(i)] & 8) != 0;
      }
    }

    Rcpp::RObject start_col, end_col;

    if (is_chr) {

      Rcpp::CharacterVector start(nrow, NA_STRING), end(nrow, NA_STRING);

      for (R_xlen_t i = 0; i < n; ++i) {
        CatRecord const record = ranges[static_cast<size_t>(i)];
        uint64_t const pos = record.start;
        uint64_t const kind = cat_uint(block, pos, 1);
        std::string lo, hi;

        if (kind & 8) {
          // keys padded to 16 bytes
          lo = cat_bytes(block, pos + 8 + 2 * gap, 16);
          hi = record.len >= 48 ? cat_bytes(block, pos + 32, 16) : lo;
        } else if (kind & 2) {
          lo = cat_bytes(block, pos + 9 + 2 * gap, cat_uint(block, pos + 2, 2));
          hi = lo;
        } else {
          uint64_t const lo_len = cat_uint(block, pos + 2, 2);
          lo = cat_bytes(block, pos + 16, lo_len);
          hi = cat_bytes(block, pos + 16 + lo_len, cat_uint(block, pos + 4, 4));
        }

        if (!(flags[static_cast<size_t>(i)] & 1)) SET_STRING_ELT(start, i, cat_key(lo));
        if (!(flags[static_cast<size_t>(i)] & 2)) SET_STRING_ELT(end, i, cat_key(hi));
      }

      start_col = start;
      end_col = end;

    } else {

      Rcpp::NumericVector start(nrow, NA_REAL), end(nrow, NA_REAL);

      for (R_xlen_t i = 0; i < n; ++i) {
        std::string const key = cat_bytes(block, ranges[static_cast<size_t>(i)].start + 8 + 2 * gap, 16);
        double bound[2] = {NA_REAL, NA_REAL};
        std::string tag[2];

        for (size_t j = 0; j < 2; ++j) {
          uint8_t b[8];
          for (size_t k = 0; k < 8; ++k) b[k] = static_cast<uint8_t>(key[8 * j + k]);

          // missing values are 00 00 tag ff ff ff ff ff, the tag is either
          // 0 to 27 or the ASCII character
          int32_t nff = 0;
          for (size_t k = 3; k < 8; ++k) nff += b[k] == 0xff;

          if (b[0] == 0 && b[1] == 0 && nff == 5) {
            uint8_t const t = b[2];
            if (t == 0 || t == '_') {
              tag[j] = "._";
            } else if (t == 1 || t == '.') {
              tag[j] = ".";
            } else if (t < 28) {
              tag[j] = std::string(".") + static_cast<char>('A' + t - 2);
            } else if (t >= 'A' && t <= 'Z') {
              tag[j] = std::string(".") + static_cast<char>(t);
            }
          } else {
            // stored big endian and sortable: the sign bit of positive values
            // is set, negative values are inverted
            bool const positive = b[0] >= 0x80;
            uint64_t bits = 0;
            for (size_t k = 0; k < 8; ++k) bits = (bits << 8) | b[k];
            bits = positive ? bits ^ 0x8000000000000000u : ~bits;
            std::memcpy(&bound[j], &bits, sizeof(double));
          }
        }

        start[i] = (flags[static_cast<size_t>(i)] & 1) ? R_NegInf : bound[0];
        end[i] = (flags[static_cast<size_t>(i)] & 2) ? R_PosInf : bound[1];

        if (!tag[0].empty()) {
          std::string const text = !tag[1].empty() && tag[0] != tag[1] ? tag[0] + "-" + tag[1] : tag[0];
          SET_STRING_ELT(missing, i, cat_string(text));
        }
      }

      start_col = start;
      end_col = end;
    }

    uint64_t const header = headers[0].start;

    // tolerance used to match numeric values
    double fuzz = NA_REAL;
    if (!is_chr && !informat) {
      uint64_t const bits = cat_uint(block, header + (u64 ? 56 : win32 ? 40 : 48), 8);
      std::memcpy(&fuzz, &bits, sizeof(double));
    }
    // flag 16 keeps the ranges in their order, the byte at 138 marks multilabel formats
    uint64_t const options = cat_uint(block, header + (u64 ? 128 : win32 ? 88 : 104), 1);
    bool const multilabel = cat_uint(block, header + (u64 ? 138 : win32 ? 98 : 114), 1) != 0;
    bool const notsorted = (options & 16) != 0 && !multilabel;

    // #nocov start
    if (debug) {
      Rcpp::Rcout << tfm::format("  %s %s, %d labels without a range (other)\n", is_chr ? "character" : "numeric",
                                 informat ? "informat" : picture ? "picture" : "format", nrow - n);
      Rcpp::Rcout << tfm::format("  fuzz %g, options 0x%02x, multilabel %s, notsorted %s\n", fuzz,
                                 options, multilabel ? "yes" : "no", notsorted ? "yes" : "no");
    }
    // #nocov end

    Rcpp::List columns = Rcpp::List::create(
      Rcpp::Named("start") = start_col,
      Rcpp::Named("end") = end_col,
      Rcpp::Named("label") = label_col,
      Rcpp::Named("start_excl") = start_excl,
      Rcpp::Named("end_excl") = end_excl,
      Rcpp::Named("other") = other,
      Rcpp::Named("missing") = missing,
      Rcpp::Named("nested") = nested_col
    );
    if (informat) {
      if (numeric_values) columns["label"] = value_col;
      columns["special"] = special_col;
    }
    if (picture) {
      columns["prefix"] = prefix_col;
      columns["fill"] = fill_col;
      columns["mult"] = mult_col;
      columns["decsep"] = decsep_col;
      columns["dig3sep"] = dig3sep_col;
      columns["datatype"] = datatype_col;
    }

    format_names.push_back(name);
    formats.push_back(Rcpp::List::create(
      Rcpp::Named("data") = columns,
      Rcpp::Named("fuzz") = fuzz,
      Rcpp::Named("multilabel") = multilabel,
      Rcpp::Named("notsorted") = notsorted,
      Rcpp::Named("kind") = informat ? "informat" : picture ? "picture" : "format",
      Rcpp::Named("numeric") = !is_chr,
      Rcpp::Named("round") = picture && (options & 1) != 0
    ));
  }

  Rcpp::List res(static_cast<R_xlen_t>(formats.size()));
  Rcpp::CharacterVector res_names(static_cast<R_xlen_t>(formats.size()));
  for (size_t i = 0; i < formats.size(); ++i) {
    res[static_cast<R_xlen_t>(i)] = formats[i];
    SET_STRING_ELT(res_names, static_cast<R_xlen_t>(i), cat_string(format_names[i]));
  }
  res.attr("names") = res_names;
  Rcpp::CharacterVector types_out(static_cast<R_xlen_t>(other_types.size())), names_out(static_cast<R_xlen_t>(other_types.size()));
  for (size_t i = 0; i < other_types.size(); ++i) {
    SET_STRING_ELT(types_out, static_cast<R_xlen_t>(i), cat_string(other_types[i].substr(0, other_types[i].find_last_not_of(' ') + 1)));
    SET_STRING_ELT(names_out, static_cast<R_xlen_t>(i), cat_string(other_names[i]));
  }
  res.attr("other_types") = types_out;
  res.attr("other_names") = names_out;
  res.attr("encoding") = static_cast<int>(static_cast<uint8_t>(cat[70]));

  return res;
}
