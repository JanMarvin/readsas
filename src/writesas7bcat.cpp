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

#include <cfloat>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "sas.h"

// append value as little endian unsigned integer of n bytes
static void add_uint(std::string& buf, uint64_t value, size_t n) {
  for (size_t i = 0; i < n; ++i)
    buf.push_back(static_cast<char>(i < 8 ? (value >> (8 * i)) & 0xff : 0));
}

// overwrite the bytes at pos, never writes outside of buf
static void put_bytes(std::string& buf, size_t pos, const std::string& bytes) {
  if (pos > buf.size() || bytes.size() > buf.size() - pos)
    Rcpp::stop("could not create catalog");
  buf.replace(pos, bytes.size(), bytes);
}

static void put_uint(std::string& buf, size_t pos, uint64_t value, size_t n) {
  std::string bytes;
  add_uint(bytes, value, n);
  put_bytes(buf, pos, bytes);
}

static std::string padded(std::string s, size_t n, char fill = ' ') {
  s.resize(n, fill);
  return s;
}

static uint64_t double_bits(double value) {
  uint64_t bits = 0;
  memcpy(&bits, &value, sizeof(bits));
  return bits;
}

struct CatBlock {
  size_t page;
  size_t pos;
  size_t size;
  size_t from;
  size_t to;
};

struct CatSlot {
  size_t page;
  size_t pos;
  size_t size;
};

// positions of the fields in the header of a format
struct CatHeaderPos {
  size_t size, n, nlab, fuzz, low, other, labsum, ransum, keys, width, kind, flags, multi;
};

// positions of the fields in an index record
struct CatIndexPos {
  size_t page, pos, time, bitmap, count, size, max, psize, widths, last, flag, blocks, tail;
};

struct CatFormat {
  std::string name;
  bool is_chr = false;
  std::string payload;
  std::vector<size_t> starts;
  size_t count = 0;
  size_t size = 0;
  size_t max_size = 0;
  uint64_t widths[3] = {0, 0, 0};
  CatBlock first = {0, 0, 0, 0, 0};
  CatBlock last = {0, 0, 0, 0, 0};
  size_t blocks = 0;
  size_t xlsr_page = 0;
  size_t xlsr_pos = 0;
};

// formats are validated and sorted, ranges are in the order they are stored
// [[Rcpp::export]]
Rcpp::RawVector writesas7bcat(const Rcpp::List formats, const std::string platform, const double created,
                              bool sequential, const std::string member) {

  // 64 bit Linux uses 8 byte pointers, Windows 4 byte pointers
  bool const u64 = platform == "linux";
  bool const win64 = platform == "windows";
  // only 32 bit Windows does not align to 8 bytes
  bool const win32 = platform == "windows32";
  size_t const ptr = u64 ? 8 : 4;
  size_t const gap = win32 ? 0 : 4;
  size_t const page_size = 4096;
  size_t const header_size = u64 ? 8192 : 1024;
  // first position on a page used for blocks and index records
  size_t const data_start = u64 ? 32 : 16;

  std::string stamp;
  add_uint(stamp, double_bits(created), 8);
  uint64_t page_mask = 0;
  for (size_t i = 4; i > 0; --i)
    page_mask = (page_mask << 8) | static_cast<uint8_t>(stamp[i - 1]);

  CatHeaderPos const hd =
    u64   ? CatHeaderPos{152, 40, 48, 56, 64, 72, 80, 88, 112, 116, 121, 128, 138} :
    win64 ? CatHeaderPos{120, 36, 40, 48, 56, 64, 68, 72, 92, 96, 101, 104, 114} :
            CatHeaderPos{100, 32, 36, 40, 48, 56, 60, 64, 76, 80, 85, 88, 98};

  size_t const nformats = static_cast<size_t>(formats.size());
  std::vector<CatFormat> entries(nformats);

  for (size_t e = 0; e < nformats; ++e) {

    Rcpp::List const fmt(static_cast<SEXP>(formats[static_cast<R_xlen_t>(e)]));
    CatFormat& entry = entries[e];

    std::string const name = Rcpp::as<std::string>(fmt["name"]);
    bool const is_chr = name[0] == '$';
    entry.name = is_chr ? name.substr(1) : name;
    entry.is_chr = is_chr;

    // value labels and nested formats
    Rcpp::CharacterVector const label = fmt["label"];
    Rcpp::LogicalVector const nested = fmt["nested"];
    Rcpp::IntegerVector const width = fmt["width"];
    Rcpp::IntegerVector const decimals = fmt["decimals"];

    std::vector<std::string> label_records;
    int default_width = 1;
    bool has_nested = false;

    for (R_xlen_t i = 0; i < label.size(); ++i) {
      std::string const text = Rcpp::as<std::string>(label[i]);
      std::string record;
      if (nested[i]) {
        has_nested = true;
        add_uint(record, 9 + 256 * static_cast<uint64_t>(decimals[i]), 2);
        add_uint(record, static_cast<uint64_t>(width[i]), 2);
        add_uint(record, 0, 4);
        record += padded(text, 32);
      } else {
        add_uint(record, 6, 2);
        add_uint(record, text.size(), 2);
        record += text;
        record.push_back('\0');
      }
      label_records.push_back(record);
      default_width = std::max(default_width, width[i]);
    }

    // ranges
    Rcpp::IntegerVector const index = fmt["index"];
    Rcpp::IntegerVector const flags = fmt["flags"];
    size_t const m = static_cast<size_t>(index.size());
    bool const other = Rcpp::as<bool>(fmt["other"]);
    bool const multilabel = Rcpp::as<bool>(fmt["multilabel"]);
    bool const notsorted = Rcpp::as<bool>(fmt["notsorted"]);
    double const fuzz = Rcpp::as<double>(fmt["fuzz"]);

    std::vector<std::string> ranges(m);
    size_t key_len[2] = {16, 16};
    int kind = 2;
    bool variable = false, has_low = false, has_high = false;

    if (is_chr) {

      Rcpp::CharacterVector const lo = fmt["lo"];
      Rcpp::CharacterVector const hi = fmt["hi"];

      std::vector<std::string> lo_key(m), hi_key(m);
      std::vector<bool> single(m);
      bool all_single = true;
      // SAS counts other with the length of **OTHER**
      key_len[0] = key_len[1] = other ? 9 : 1;

      for (size_t i = 0; i < m; ++i) {
        R_xlen_t const k = static_cast<R_xlen_t>(i);
        bool const low = Rcpp::CharacterVector::is_na(lo[k]);
        bool const high = Rcpp::CharacterVector::is_na(hi[k]);
        has_low = has_low || low;
        has_high = has_high || high;

        // blank keys are stored as a single blank, low as nul and high as 0xff
        lo_key[i] = low ? std::string(1, '\0') : Rcpp::as<std::string>(lo[k]);
        hi_key[i] = high ? std::string(1, '\xff') : Rcpp::as<std::string>(hi[k]);
        if (lo_key[i].empty()) lo_key[i] = " ";
        if (hi_key[i].empty()) hi_key[i] = " ";

        key_len[0] = std::max(key_len[0], lo_key[i].size());
        key_len[1] = std::max(key_len[1], hi_key[i].size());

        // 4 and 8 mark excluded start and end
        single[i] = !low && !high && Rcpp::as<std::string>(lo[k]) == Rcpp::as<std::string>(hi[k]) && !(flags[k] & 12);
        all_single = all_single && single[i];
      }

      variable = std::max(key_len[0], key_len[1]) > 16;
      kind = all_single ? 1 : (variable ? 3 : 2);

      for (size_t i = 0; i < m; ++i) {
        R_xlen_t const k = static_cast<R_xlen_t>(i);
        uint64_t const idx = static_cast<uint64_t>(index[k]);
        uint64_t const flag = static_cast<uint64_t>(flags[k]);
        std::string& record = ranges[i];

        if (!variable && kind == 1) {
          add_uint(record, 0x0a, 2);
          add_uint(record, 0, 2 + gap);
          add_uint(record, idx, 4);
          add_uint(record, 0, gap);
          record += padded(lo_key[i], 16);
        } else if (!variable) {
          add_uint(record, 0x0b, 1);
          add_uint(record, flag, 1);
          add_uint(record, 0, 2);
          add_uint(record, 0x80000000, 4);
          add_uint(record, idx, 4);
          add_uint(record, 0, 4);
          record += padded(lo_key[i], 16) + padded(hi_key[i], 16);
        } else if (single[i]) {
          add_uint(record, 0x03, 1);
          add_uint(record, flag, 1);
          add_uint(record, lo_key[i].size(), 2);
          add_uint(record, 0, gap);
          add_uint(record, idx, 4);
          add_uint(record, 0, gap);
          add_uint(record, 0, 1);
          record += lo_key[i];
          add_uint(record, 0, 2 + gap);
        } else {
          add_uint(record, 0x04, 1);
          add_uint(record, flag, 1);
          add_uint(record, lo_key[i].size(), 2);
          add_uint(record, hi_key[i].size(), 4);
          add_uint(record, idx, 4);
          add_uint(record, 0, 4);
          record += lo_key[i] + hi_key[i];
          add_uint(record, 0, 7);
        }
      }

    } else {

      Rcpp::NumericVector const lo = fmt["lo"];
      Rcpp::NumericVector const hi = fmt["hi"];
      Rcpp::IntegerVector const lo_tag = fmt["lo_tag"];
      Rcpp::IntegerVector const hi_tag = fmt["hi_tag"];
      // SAS on Linux numbers the special missing values, on Windows it uses characters
      std::string const windows_tags = "_.ABCDEFGHIJKLMNOPQRSTUVWXYZ";

      for (size_t i = 0; i < m; ++i) {
        R_xlen_t const k = static_cast<R_xlen_t>(i);
        std::string& record = ranges[i];
        add_uint(record, 0x01, 1);
        add_uint(record, static_cast<uint64_t>(flags[k]), 1);
        add_uint(record, 0, 2 + gap);
        add_uint(record, static_cast<uint64_t>(index[k]), 4);
        add_uint(record, 0, gap);

        if (lo_tag[k] != NA_INTEGER) {
          std::string values;
          for (int tag : {lo_tag[k], hi_tag[k]}) {
            add_uint(values, 0, 2);
            values.push_back(u64 ? static_cast<char>(tag) : windows_tags.at(static_cast<size_t>(tag)));
            values.append(5, '\xff');
          }
          record += values + values;
        } else {
          // start, end and both widened by the fuzz, as sortable big endian
          for (double v : {lo[k], hi[k], lo[k] - fuzz, hi[k] + fuzz}) {
            if (v == R_NegInf) v = -DBL_MAX;
            if (v == R_PosInf) v = DBL_MAX;
            v += 0.0;  // -0 is written as 0
            uint64_t bits = double_bits(v);
            bits = v >= 0 ? bits | (static_cast<uint64_t>(1) << 63) : ~bits;
            for (int shift = 56; shift >= 0; shift -= 8)
              record.push_back(static_cast<char>((bits >> shift) & 0xff));
          }
        }
      }
    }

    bool const long_name = name.size() > 8;
    // 64 bit Windows stores the name of variable length formats a second time as well
    bool const extended = long_name || (win64 && variable);

    uint64_t labsum = 0, ransum = 0;
    for (const std::string& record : label_records) labsum += (record.size() + 7) / 8 * 8;
    for (const std::string& record : ranges) ransum += (record.size() + 7) / 8 * 8;

    std::string header(hd.size + (extended ? 32 : 0), '\0');
    // 32 bit Windows stores the leading fields 4 bytes earlier
    size_t const at = win32 ? 12 : 16;
    put_bytes(header, 2, padded(name, 8));
    put_bytes(header, at, stamp);
    put_uint(header, at + 8, is_chr ? 0x0b : 0x01, 2);
    put_uint(header, at + 10, 1, 2);
    put_uint(header, at + 12, static_cast<uint64_t>(std::max(40, default_width)), 2);
    put_uint(header, at + 14, static_cast<uint64_t>(default_width), 2);
    put_uint(header, at + 16, static_cast<uint64_t>(default_width), 4);
    put_uint(header, hd.n, m, ptr);
    put_uint(header, hd.nlab, label_records.size(), ptr);
    put_uint(header, hd.fuzz, double_bits(fuzz), 8);
    put_uint(header, hd.low, has_low, 1);
    put_uint(header, hd.low + 1, has_high, 1);
    put_uint(header, hd.low + 2, long_name ? 6 : 4, 1);
    if (other) put_uint(header, hd.other, label_records.size(), ptr);
    put_uint(header, hd.labsum, labsum, ptr);
    put_uint(header, hd.ransum, ransum, ptr);
    put_uint(header, hd.keys, key_len[0], 2);
    put_uint(header, hd.keys + 2, key_len[1], 2);
    put_uint(header, hd.width, static_cast<uint64_t>(default_width), 2);
    // 1 if the ranges are sorted
    put_uint(header, hd.width + 2, !multilabel && !notsorted, 2);
    put_uint(header, hd.kind, static_cast<uint64_t>(kind), 1);
    put_uint(header, hd.kind + 1, variable, 1);
    put_uint(header, hd.flags, static_cast<uint64_t>((multilabel || notsorted) * 16 + has_nested * 8 +
                                                     (!win64 && variable) * 4 + (default_width > 40) * 2), 1);
    put_uint(header, hd.multi, multilabel, 1);
    if (long_name)
      put_bytes(header, hd.size, padded(name, 32));
    else if (extended)
      put_bytes(header, hd.size, padded(name, 8));

    // records of type 3 (header), 4 (range) and 5 (label)
    std::vector<std::string> data = {header};
    data.insert(data.end(), ranges.begin(), ranges.end());
    data.insert(data.end(), label_records.begin(), label_records.end());

    for (size_t i = 0; i < data.size(); ++i) {
      entry.starts.push_back(entry.payload.size());
      add_uint(entry.payload, i == 0 ? 3 : (i <= m ? 4 : 5), 2);
      add_uint(entry.payload, data[i].size(), 4);
      entry.payload += data[i];
      entry.size += data[i].size();
      entry.max_size = std::max(entry.max_size, data[i].size());
    }
    entry.starts.push_back(entry.payload.size());
    entry.count = data.size();
    entry.widths[0] = key_len[0];
    entry.widths[1] = key_len[1];
    entry.widths[2] = static_cast<uint64_t>(default_width);
  }

  // pages 1 to 3: directory, index records and bitmap
  std::string const empty_page(page_size, '\0');
  std::vector<std::string> pages(3, empty_page);

  // blocks are placed in slots which halve the size of a page
  size_t const slot_max = (u64 ? 254 : 255) * 16;
  size_t const slot_min = slot_max / 16;
  size_t const block_header = u64 ? 32 : 16;
  std::vector<CatSlot> free_slots;

  for (CatFormat& entry : entries) {

    std::vector<CatBlock> blocks;
    size_t done = 0;

    while (done < entry.payload.size()) {
      size_t cut = std::min(entry.payload.size(), done + slot_max - block_header);
      // the six bytes introducing a record are not split
      size_t const first = *(std::upper_bound(entry.starts.begin(), entry.starts.end(), cut) - 1);
      if (cut < entry.payload.size() && cut - first < 6 && first > done) cut = first;

      size_t size = slot_max;
      while (size / 2 >= std::max(slot_min, cut - done + block_header)) size /= 2;

      // the first of the smallest slots which are large enough
      size_t best = free_slots.size();
      for (size_t i = 0; i < free_slots.size(); ++i) {
        if (free_slots[i].size >= size && (best == free_slots.size() || free_slots[i].size < free_slots[best].size))
          best = i;
      }
      if (best == free_slots.size()) {
        pages.push_back(empty_page);
        free_slots.push_back({pages.size(), data_start, slot_max});
      }
      CatSlot slot = free_slots[best];
      free_slots.erase(free_slots.begin() + static_cast<std::ptrdiff_t>(best));

      // keep the unused halves
      while (slot.size > size) {
        slot.size /= 2;
        free_slots.push_back({slot.page, slot.pos + slot.size, slot.size});
      }

      blocks.push_back({slot.page, slot.pos, size, done, cut});
      done = cut;
    }

    for (size_t b = 0; b < blocks.size(); ++b) {
      CatBlock const block = blocks[b];
      CatBlock const next = b + 1 < blocks.size() ? blocks[b + 1] : CatBlock{0, 0, 0, 0, 0};
      size_t const len = block.to - block.from;
      std::string bytes;
      add_uint(bytes, next.page, ptr);
      add_uint(bytes, next.pos, 2);
      add_uint(bytes, len, 2);
      add_uint(bytes, 0, u64 ? 4 : 0);
      add_uint(bytes, block.page, ptr);
      add_uint(bytes, block.pos, 2);
      add_uint(bytes, block.size, 2);
      add_uint(bytes, 0, u64 ? 4 : 0);
      bytes += entry.payload.substr(block.from, len);
      put_bytes(pages[block.page - 1], block.pos, bytes);
    }

    entry.first = blocks.front();
    entry.last = blocks.back();
    entry.blocks = blocks.size();
  }

  // the bitmap on page 3
  std::string bitmap;
  add_uint(bitmap, 0, ptr + 2);
  add_uint(bitmap, 262, 2);
  add_uint(bitmap, 0, u64 ? 4 : 0);
  add_uint(bitmap, 3, ptr);
  add_uint(bitmap, data_start, 2);
  add_uint(bitmap, slot_max, 2);
  add_uint(bitmap, 0, u64 ? 4 : 0);
  add_uint(bitmap, 0x6a, 2);
  add_uint(bitmap, 256, 4);
  put_bytes(pages[2], data_start, bitmap);

  // XLSR records, the first one belongs to the bitmap
  size_t const xlsr_size = u64 ? 288 : (win32 ? 212 : 216);
  size_t const xlsr_first = u64 ? 1008 : (win32 ? 856 : 864);
  size_t xlsr_page = 2;
  size_t xlsr_pos = xlsr_first;

  CatIndexPos const xl =
    u64   ? CatIndexPos{8, 16, 24, 40, 48, 56, 64, 72, 78, 104, 171, 184, 244} :
    win64 ? CatIndexPos{4, 8, 16, 32, 36, 40, 44, 48, 54, 76, 115, 124, 176} :
            CatIndexPos{4, 8, 12, 28, 32, 36, 40, 44, 50, 72, 111, 120, 172};

  CatFormat bitmap_entry;
  bitmap_entry.first = bitmap_entry.last = {3, data_start, 0, 0, 0};
  bitmap_entry.count = bitmap_entry.blocks = 1;
  bitmap_entry.size = bitmap_entry.max_size = 256;

  for (size_t e = 0; e <= nformats; ++e) {

    if (xlsr_pos + xlsr_size > page_size) {
      pages.push_back(empty_page);
      xlsr_page = pages.size();
      xlsr_pos = data_start;
    }

    CatFormat& entry = e == 0 ? bitmap_entry : entries[e - 1];

    std::string record(xlsr_size, '\0');
    put_bytes(record, 0, "XLSR");
    put_uint(record, xl.page, entry.first.page, ptr);
    put_uint(record, xl.pos, entry.first.pos, 2);
    put_bytes(record, xl.time, stamp + stamp);
    put_uint(record, xl.count, entry.count, ptr);
    put_uint(record, xl.size, entry.size, ptr);
    put_uint(record, xl.max, entry.max_size, ptr);
    put_uint(record, xl.psize, page_size, 4);
    put_bytes(record, xl.widths, std::string(18, ' '));
    put_uint(record, xl.last, entry.last.page, ptr);
    put_uint(record, xl.last + ptr, entry.last.pos, 2);
    put_bytes(record, xl.flag + 1, std::string(8, ' '));
    put_uint(record, xl.blocks, entry.blocks, ptr);
    put_uint(record, xl.blocks + ptr, entry.blocks, ptr);

    if (e == 0) {
      put_uint(record, xl.bitmap, 20, ptr);
    } else {
      char widths[18];
      snprintf(widths, sizeof(widths), "O%04X%04X%04X0000",
               static_cast<unsigned int>(entry.widths[0] & 0xffff),
               static_cast<unsigned int>(entry.widths[1] & 0xffff),
               static_cast<unsigned int>(entry.widths[2] & 0xffff));
      put_bytes(record, xl.widths, widths);
      // long names include the $ of character formats
      put_bytes(record, xl.flag, entry.name.size() + entry.is_chr > 8 ? "Z" : "F");
      put_bytes(record, xl.tail, std::string(xlsr_size - xl.tail, ' '));
      entry.xlsr_page = xlsr_page;
      entry.xlsr_pos = xlsr_pos;
    }

    put_bytes(pages[xlsr_page - 1], xlsr_pos, record);
    xlsr_pos += xlsr_size;
  }

  // directory, sorted ascending from the end of the page
  std::vector<std::string> directory;
  for (const CatFormat& entry : entries) {
    std::string record = entry.is_chr ? "FORMATC " : "FORMAT  ";
    record += padded(entry.name, 32, '\0');
    add_uint(record, entry.xlsr_page, ptr);
    add_uint(record, entry.xlsr_pos, 2);
    add_uint(record, 0, 1);
    add_uint(record, entry.name.size(), 1);
    add_uint(record, 0, 4);
    directory.push_back(record);
  }
  std::string reserved = "SYSRESR PGBITMAP";
  add_uint(reserved, 0, 24);
  add_uint(reserved, 2, ptr);
  add_uint(reserved, xlsr_first, 2);
  add_uint(reserved, 0x0810, 2);
  add_uint(reserved, 0, 4);
  directory.push_back(reserved);

  size_t const total = directory.size();
  size_t const entry_size = 48 + ptr;
  size_t const page_header = u64 ? 48 : 28;
  size_t const per_leaf = (page_size - page_header) / entry_size;
  size_t const nleaves = (total + per_leaf - 1) / per_leaf;
  if (nleaves > 80) Rcpp::stop("too many formats");

  std::vector<size_t> leaf_pages = {1};
  if (nleaves > 1) {
    leaf_pages.clear();
    for (size_t l = 0; l < nleaves; ++l) {
      pages.push_back(empty_page);
      leaf_pages.push_back(pages.size());
    }
  }

  for (size_t l = 0; l < nleaves; ++l) {
    std::string& page = pages[leaf_pages[l] - 1];
    size_t const count = std::min(per_leaf, total - l * per_leaf);
    if (l + 1 < nleaves) put_uint(page, 2 * ptr, leaf_pages[l + 1], ptr);
    put_uint(page, 3 * ptr, 1, ptr);
    // only the last page of a level carries the page size
    put_uint(page, 4 * ptr, l + 1 == nleaves ? page_size : 0, 2);
    put_uint(page, 4 * ptr + 2, count + 1, 2);
    put_uint(page, 4 * ptr + 4, count, 2);
    put_uint(page, 4 * ptr + 6, page_size - page_header - count * entry_size, 2);
    for (size_t i = 0; i < count; ++i)
      put_bytes(page, page_size - (i + 1) * entry_size, directory[l * per_leaf + i]);
  }

  if (nleaves > 1) {
    // The root points to the leaves. A key is the first name of the next leaf, shortened
    // to what is needed to tell the two leaves apart. With 8 byte pointers in full words.
    size_t const word = u64 ? 8 : 1;
    size_t end = page_size;
    for (size_t l = 0; l < nleaves; ++l) {
      std::string record(40, '\xff');
      if (l + 1 < nleaves) {
        std::string const last = directory[(l + 1) * per_leaf - 1].substr(0, 40);
        std::string const key = directory[(l + 1) * per_leaf].substr(0, 40);
        size_t differ = 0;
        while (differ < 39 && key[differ] == last[differ]) ++differ;
        record = key.substr(0, (differ / word + 1) * word);
      }
      add_uint(record, leaf_pages[l], ptr);
      end -= record.size();
      put_bytes(pages[0], end, record);
      put_uint(pages[0], page_header + 2 * l, end, 2);
    }
    put_uint(pages[0], 3 * ptr, 1, ptr);
    put_uint(pages[0], 4 * ptr, page_size, 2);
    put_uint(pages[0], 4 * ptr + 2, total + 1, 2);
    put_uint(pages[0], 4 * ptr + 4, nleaves, 2);
    put_uint(pages[0], 4 * ptr + 6, end - page_header - 2 * nleaves, 2);
    put_uint(pages[0], 4 * ptr + 8, 1, 4);
  }

  // catalog control record
  put_bytes(pages[1], data_start, "XLCH");
  put_uint(pages[1], u64 ? 300 : 284, data_start, 4);
  size_t const ch_pages = u64 ? 312 : 292;
  put_uint(pages[1], ch_pages, page_size, ptr);
  put_uint(pages[1], ch_pages + ptr, pages.size(), ptr);
  size_t const ch_xlsr = u64 ? 336 : 304;
  put_uint(pages[1], ch_xlsr, 1, ptr);
  put_uint(pages[1], ch_xlsr + ptr, xlsr_page, ptr);
  put_uint(pages[1], ch_xlsr + 2 * ptr, xlsr_pos, ptr);
  size_t const ch_flag = u64 ? 376 : 324;
  put_uint(pages[1], ch_flag, 1, ptr);
  put_uint(pages[1], ch_flag + ptr, 0x00280000, 4);
  size_t const ch_count = u64 ? 392 : 332;
  put_uint(pages[1], ch_count, nformats, ptr);
  put_uint(pages[1], ch_count + ptr, nformats, ptr);

  // pages start with their number XORed with the mask
  for (size_t i = 0; i < pages.size(); ++i)
    put_uint(pages[i], 0, page_mask ^ (i + 1), 4);

  /* Sequential (tape) catalogs have no pages. After the header follows a stream
   * cut into blocks of 65536 bytes: items of a length word and as many bytes, a
   * length word never spans two blocks. The library item (XLES), then for every
   * entry an XLEOBJS item and its records as pairs of items {length, type} and the
   * data, -2 after each entry and -1 at the end.
   */
  size_t const seq_block = 65536;
  std::string stream;
  auto seq_word = [&](int64_t value) {
    if (seq_block - stream.size() % seq_block < 8)
      stream.append(seq_block - stream.size() % seq_block, '\0');
    add_uint(stream, static_cast<uint64_t>(value), 8);
  };
  if (sequential) {
    // 8 name length, 10 name (32 bytes), 42 "CATALOG ", 52 272 blanks, 328 202
    std::string library(376, '\0');
    put_bytes(library, 0, "XLES    ");
    put_uint(library, 8, member.size(), 2);
    put_bytes(library, 10, member);
    put_bytes(library, 42, "CATALOG ");
    put_bytes(library, 52, std::string(272, ' '));
    put_uint(library, 328, 202, 8);
    seq_word(static_cast<int64_t>(library.size()));
    stream += library;

    for (const CatFormat& entry : entries) {
      // 8 type, 16 and 24 creation and modification time, 32 4096, 36 length of
      // the header record, 44 name length, 46 name (32 bytes), 80 44 blanks, 336 key
      // widths as in the XLSR records of disk catalogs, 356 8 blanks
      std::string object(392, '\0');
      put_bytes(object, 0, "XLEOBJS ");
      put_bytes(object, 8, entry.is_chr ? "FORMATC " : "FORMAT  ");
      put_bytes(object, 16, stamp + stamp);
      put_uint(object, 32, 4096, 4);
      put_uint(object, 36, entry.starts.size() > 1 ? entry.starts[1] - entry.starts[0] - 6 : 0, 4);
      put_uint(object, 44, entry.name.size(), 2);
      put_bytes(object, 46, entry.name);
      put_bytes(object, 80, std::string(44, ' '));
      char widths[18];
      snprintf(widths, sizeof(widths), "O%04X%04X%04X0000",
               static_cast<unsigned int>(entry.widths[0] & 0xffff),
               static_cast<unsigned int>(entry.widths[1] & 0xffff),
               static_cast<unsigned int>(entry.widths[2] & 0xffff));
      put_bytes(object, 336, std::string(18, ' '));
      put_bytes(object, 336, widths);
      put_bytes(object, 356, std::string(8, ' '));
      seq_word(static_cast<int64_t>(object.size()));
      stream += object;

      for (size_t i = 0; i + 1 < entry.starts.size(); ++i) {
        size_t const at = entry.starts[i];
        uint64_t const type = static_cast<uint8_t>(entry.payload[at]) | static_cast<uint64_t>(static_cast<uint8_t>(entry.payload[at + 1])) << 8;
        size_t const len = entry.starts[i + 1] - at - 6;
        seq_word(16);
        add_uint(stream, len, 8);
        add_uint(stream, type, 8);
        seq_word(static_cast<int64_t>(len));
        stream += entry.payload.substr(at + 6, len);
      }
      seq_word(-2);
    }
    seq_word(-1);
    stream.resize((stream.size() + seq_block - 1) / seq_block * seq_block, '\0');
  }

  std::string header(header_size, '\0');
  // byte 15 is 0x73 in sequential catalogs
  put_bytes(header, 12, std::string(
    sequential ? "\xc2\xea\x81\x73\xb3\x14\x11\xcf\xbd\x92\x08\x00\x09\xc7\x31\x8c\x18\x1f\x10\x11" :
    "\xc2\xea\x81\x63\xb3\x14\x11\xcf\xbd\x92\x08\x00\x09\xc7\x31\x8c\x18\x1f\x10\x11", 20));
  // integer size, byte order and operating system
  std::string const platform_bytes(
    win32 ? "\x22\x22\x00\x32\x22\x01\x02\x32\x04\x00\x00\x00" :
    u64   ? "\x33\x22\x00\x33\x33\x01\x02\x31\x01\x00\x00\x00" :
            "\x22\x22\x00\x33\x33\x01\x02\x32\x04\x00\x00\x00", 12);
  put_bytes(header, 32, platform_bytes);
  put_bytes(header, 48, std::string("\x00\x00\x03\x01\x18\x1f\x10\x11", 8));
  put_bytes(header, 56, platform_bytes.substr(0, 9));
  put_bytes(header, 65, std::string(win32 ? "\x32\x01\x22\x22" : "\x33\x01\x23\x33", 4));
  put_uint(header, 73, u64 ? 0x20 : 0x10, 1);
  put_uint(header, 74, 0x0103, 2);
  put_bytes(header, 84, "SAS FILE");
  put_bytes(header, 92, std::string(32, ' '));
  put_bytes(header, 156, "CATALOG ");
  // without alignment the following fields start 4 bytes earlier
  size_t const shift = win32 ? 4 : 0;
  put_bytes(header, 168 - shift, stamp + stamp);
  put_uint(header, 200 - shift, header_size, 4);
  put_uint(header, 204 - shift, sequential ? seq_block : page_size, 4);
  put_uint(header, 208 - shift, sequential ? stream.size() / seq_block : pages.size(), ptr);
  // and are moved by the longer page count with 8 byte pointers
  size_t const a = u64 ? 224 : 220 - shift;
  // release and host
  put_bytes(header, a, u64 ? "9.0401M7Linux" : (win64 ? "9.0401M7X64_10PRO" : "9.0401M7W32_7PRO"));
  if (u64) {
    put_bytes(header, 280, "x86_64");
  }
  // no password: part of the creation time and the same XORed with "LNoe"
  std::string const seed = stamp.substr(0, 4);
  std::string nopass = seed;
  for (size_t i = 0; i < 4; ++i)
    nopass[i] = static_cast<char>(static_cast<uint8_t>(nopass[i]) ^ static_cast<uint8_t>("LNoe"[i]));
  put_bytes(header, a + 72, seed + nopass + nopass + nopass);
  put_uint(header, a + 104, page_mask, 4);
  put_bytes(header, a + 112, stamp);

  if (sequential) {
    Rcpp::RawVector seq(static_cast<R_xlen_t>(header_size + stream.size()));
    Rcpp::RawVector::iterator it = std::copy(header.begin(), header.end(), seq.begin());
    std::copy(stream.begin(), stream.end(), it);
    return seq;
  }

  Rcpp::RawVector out(static_cast<R_xlen_t>(header_size + pages.size() * page_size));
  Rcpp::RawVector::iterator it = std::copy(header.begin(), header.end(), out.begin());
  for (const std::string& page : pages)
    it = std::copy(page.begin(), page.end(), it);

  return out;
}
