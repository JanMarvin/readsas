/*
 * Copyright (C) 2020-2021, 2023 Jan Marvin Garbuszus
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
using namespace Rcpp;

template <typename T>
static void put(std::string &buffer, size_t offset, T value) {
  std::memcpy(&buffer[offset], &value, sizeof(T));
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
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
void writesas(const char * filePath, Rcpp::DataFrame dat, uint8_t compress,
              bool debug, bool bit32, int32_t headersize, int32_t pagesize,
              double dateval, int32_t encoding32) {

  int8_t const encoding = static_cast<int8_t>(encoding32);
  uint32_t const k = static_cast<uint32_t>(dat.size());
  uint32_t const n = static_cast<uint32_t>(dat.nrows());
  CharacterVector nvarnames = as<CharacterVector>(dat.attr("names"));
  CharacterVector nformats = as<CharacterVector>(dat.attr("formats"));
  IntegerVector width = as<IntegerVector>(dat.attr("width"));
  IntegerVector decim = as<IntegerVector>(dat.attr("decim"));
  IntegerVector vartypes = as<IntegerVector>(dat.attr("vartypes"));
  IntegerVector colwidth = as<IntegerVector>(dat.attr("colwidth"));
  CharacterVector nvarlabels = as<CharacterVector>(dat.attr("varlabels"));

  if (k == 0 || k > 32767)
    stop("number of columns must be between 1 and 32767");
  if (compress != 0)
    warning("compression is not supported, writing an uncompressed file");

  if (pagesize < 1024 || pagesize > 65536 * 16)
    stop("pagesize must be between 1024 and 1048576");

  uint32_t const il = bit32 ? 4 : 8;
  uint32_t const page_header = bit32 ? 24 : 40;
  uint32_t const pointer_size = 3 * il;
  uint32_t const trail = bit32 ? 8 : 12;
  uint32_t const page_size = static_cast<uint32_t>(pagesize);
  // text offsets are signed 16 bit integers
  uint32_t const max_subheader = std::min<uint32_t>(32676, page_size - page_header - 2 * pointer_size);

  // 32 bit rows hold the numeric columns first and are padded to 8 bytes
  uint64_t rowlength = 0;
  std::vector<uint64_t> col_offset(k);
  bool any_numeric = false;
  for (uint32_t pass = 0; pass < 2; ++pass) {
    for (uint32_t i = 0; i < k; ++i) {
      bool const numeric = vartypes[i] == 1;
      if (bit32 ? numeric != (pass == 0) : pass == 1)
        continue;
      any_numeric = any_numeric || numeric;
      col_offset[i] = rowlength;
      rowlength += static_cast<uint64_t>(colwidth[i]);
    }
  }
  if (bit32 && any_numeric)
    rowlength = (rowlength + 7) / 8 * 8;

  // column text: names, labels and formats, split over as many blocks as needed
  std::vector<std::string> text(1);
  uint16_t const text_flag = 5120;
  text[0].assign(4, '\0');
  put<uint16_t>(text[0], 2, text_flag);
  text[0] += std::string(16, ' ') + "DATASTEP";

  std::vector<uint16_t> name_ref(3 * k, 0), label_ref(3 * k, 0), format_ref(3 * k, 0);

  uint32_t name_len_sum = 0;
  uint16_t max_name_len = 0, max_label_len = 0;

  for (uint32_t i = 0; i < k; ++i) {
    std::string name = as<std::string>(nvarnames[i]);
    std::string label = as<std::string>(nvarlabels[i]);
    std::string format = as<std::string>(nformats[i]);

    if (name.size() > 32) {
      warning("varname was shortened to 32 bytes");
      size_t len = 32;
      // do not split a UTF-8 character
      while (encoding == 20 && len > 0 && (static_cast<unsigned char>(name[len]) & 0xC0U) == 0x80U)
        --len;
      name.resize(len);
    }
    if (label.size() > 256) {
      warning("varlabel was shortened to 256 bytes");
      size_t len = 256;
      while (encoding == 20 && len > 0 && (static_cast<unsigned char>(label[len]) & 0xC0U) == 0x80U)
        --len;
      label.resize(len);
    }
    if (format.size() > 8)
      format.resize(8);

    name_len_sum += static_cast<uint32_t>(name.size());
    max_name_len = std::max(max_name_len, static_cast<uint16_t>(name.size()));
    max_label_len = std::max(max_label_len, static_cast<uint16_t>(label.size()));

    std::string const strings[3] = {name, label, format};
    std::vector<uint16_t> *refs[3] = {&name_ref, &label_ref, &format_ref};

    for (uint32_t s = 0; s < 3; ++s) {
      if (strings[s].empty())
        continue;
      std::string padded = strings[s];
      padded.resize((padded.size() + 3) / 4 * 4, '\0');

      if (il + 8 + text.back().size() + padded.size() + trail > max_subheader)
        text.emplace_back();

      (*refs[s])[3 * i] = static_cast<uint16_t>(text.size() - 1);
      (*refs[s])[3 * i + 1] = static_cast<uint16_t>(8 + text.back().size());
      (*refs[s])[3 * i + 2] = static_cast<uint16_t>(strings[s].size());
      text.back() += padded;
    }
  }

  // subheaders in the order of their pointers
  std::vector<std::string> sh;
  std::vector<uint8_t> sh_type;

  uint32_t const rowsize_len = bit32 ? 480 : 808;
  uint32_t const counts_len = bit32 ? 304 : 600;

  sh.emplace_back(rowsize_len, '\0');
  sh_type.push_back(0);

  sh.emplace_back(3 * il, '\0');
  sh_type.push_back(0);
  put<uint32_t>(sh.back(), 0, 0xF6F6F6F6U);
  put<uint32_t>(sh.back(), il, k);

  sh.emplace_back(counts_len, '\0');
  sh_type.push_back(0);

  size_t const first_text = sh.size();
  uint16_t max_block = 0;
  for (size_t b = 0; b < text.size(); ++b) {
    std::string block(il + 8 + text[b].size() + trail, '\0');
    put<uint32_t>(block, 0, 0xFFFFFFFDU);
    if (!bit32) put<uint32_t>(block, 4, 0xFFFFFFFFU);
    uint16_t const block_len = static_cast<uint16_t>(text[b].size() + 8);
    max_block = std::max(max_block, block_len);
    put<uint16_t>(block, il, block_len);
    block.replace(il + 8, text[b].size(), text[b]);
    sh.push_back(block);
    sh_type.push_back(1);
  }

  size_t const first_name = sh.size();
  uint32_t const names_per_block = (max_subheader - il - 8 - trail) / 8;
  for (uint32_t from = 0; from < k; from += names_per_block) {
    uint32_t const count = std::min(names_per_block, k - from);
    std::string block(il + 8 + 8 * count + trail, '\0');
    put<uint32_t>(block, 0, 0xFFFFFFFFU);
    if (!bit32) put<uint32_t>(block, 4, 0xFFFFFFFFU);
    put<uint16_t>(block, il, static_cast<uint16_t>(8 * count + 8));
    for (uint32_t i = 0; i < count; ++i)
      for (uint32_t z = 0; z < 3; ++z)
        put<uint16_t>(block, il + 8 + 8 * i + 2 * z, name_ref[3 * (from + i) + z]);
    sh.push_back(block);
    sh_type.push_back(1);
  }

  size_t const first_attr = sh.size();
  uint32_t const attr_size = il + 8;
  uint32_t const attrs_per_block = (max_subheader - il - 8 - trail) / attr_size;
  for (uint32_t from = 0; from < k; from += attrs_per_block) {
    uint32_t const count = std::min(attrs_per_block, k - from);
    std::string block(il + 8 + attr_size * count + trail, '\0');
    put<uint32_t>(block, 0, 0xFFFFFFFCU);
    if (!bit32) put<uint32_t>(block, 4, 0xFFFFFFFFU);
    put<uint16_t>(block, il, static_cast<uint16_t>(attr_size * count + 8));
    for (uint32_t i = 0; i < count; ++i) {
      size_t const at = il + 8 + attr_size * i;
      if (bit32)
        put<uint32_t>(block, at, static_cast<uint32_t>(col_offset[from + i]));
      else
        put<uint64_t>(block, at, col_offset[from + i]);
      put<int32_t>(block, at + il, colwidth[from + i]);
      put<uint16_t>(block, at + il + 4, 1024);
      put<uint8_t>(block, at + il + 6, static_cast<uint8_t>(vartypes[from + i]));
    }
    sh.push_back(block);
    sh_type.push_back(1);
  }

  // column list, only used with more than one column
  size_t const first_list = sh.size();
  size_t const list32_len = (38 + 2 * static_cast<size_t>(k) + 3) / 4 * 4;
  if (bit32 && k > 1 && list32_len <= max_subheader) {
    std::string block(list32_len, '\0');
    uint16_t const cols = static_cast<uint16_t>(k);
    put<uint32_t>(block, 0, 0xFFFFFFFEU);
    put<uint16_t>(block, 4, static_cast<uint16_t>(list32_len - 12));
    put<uint16_t>(block, 12, static_cast<uint16_t>(list32_len - 20));
    put<uint16_t>(block, 16, cols);
    put<uint16_t>(block, 18, cols);
    put<uint16_t>(block, 20, 1);
    put<uint16_t>(block, 22, cols);
    for (uint16_t i = 0; i < cols; ++i)
      put<uint16_t>(block, 30 + 2 * static_cast<size_t>(i), static_cast<uint16_t>(i + 1));
    sh.push_back(block);
    sh_type.push_back(1);
  } else if (!bit32 && k > 1) {
    std::string block(56, '\0');
    put<uint32_t>(block, 0, 0xFFFFFFFEU);
    put<uint32_t>(block, 4, 0xFFFFFFFFU);
    put<int32_t>(block, 8, 2143813666);
    put<uint32_t>(block, 16, 2 * k + 34);
    uint16_t const cols = static_cast<uint16_t>(k);
    put<uint16_t>(block, 24, cols);
    put<uint16_t>(block, 26, cols);
    put<uint16_t>(block, 28, 1);
    put<uint16_t>(block, 30, cols);
    put<int16_t>(block, 38, -1);
    put<uint16_t>(block, 40, cols);
    sh.push_back(block);
    sh_type.push_back(1);
  }

  size_t const first_format = sh.size();
  for (uint32_t i = 0; i < k; ++i) {
    std::string block(bit32 ? 52 : 64, '\0');
    put<uint32_t>(block, 0, 0xFFFFFBFEU);
    if (!bit32) put<uint32_t>(block, 4, 0xFFFFFFFFU);
    if (vartypes[i] == 1) {
      put<uint16_t>(block, il + 8, static_cast<uint16_t>(width[i]));
      put<uint16_t>(block, il + 10, static_cast<uint16_t>(decim[i]));
    } else {
      put<uint16_t>(block, il + 16, static_cast<uint16_t>(width[i]));
    }
    for (uint32_t z = 0; z < 3; ++z) {
      put<uint16_t>(block, block.size() - 18 + 2 * z, format_ref[3 * i + z]);
      put<uint16_t>(block, block.size() - 12 + 2 * z, label_ref[3 * i + z]);
    }
    sh.push_back(block);
    sh_type.push_back(0);
  }

  // distribute the subheaders over pages. each page ends with an empty pointer
  std::vector<size_t> page_first(1, 0);
  std::vector<uint32_t> sh_page(sh.size()), sh_pos(sh.size());
  uint64_t used = page_header + pointer_size;
  for (size_t i = 0; i < sh.size(); ++i) {
    uint64_t const need = pointer_size + sh[i].size();
    if (used + need > page_size) {
      if (i == page_first.back())
        stop("pagesize is too small");
      page_first.push_back(i);
      used = page_header + pointer_size;
    }
    used += need;
    sh_page[i] = static_cast<uint32_t>(page_first.size());
    sh_pos[i] = static_cast<uint32_t>(i - page_first.back() + 1);
  }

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
  uint64_t const mix_capacity = rows_on_mix;
  rows_on_mix = std::min<uint64_t>(rows_on_mix, n);
  if (rows_on_mix == 0)
    mix_pad = 0;

  uint64_t const rows_per_page = 8 * static_cast<uint64_t>(page_size - page_header) / (8 * rowlength + 1);
  if (rows_on_mix < n && rows_per_page == 0)
    stop("row is wider than a page");

  uint64_t data_pages = 0, rows_on_last = 0;
  if (rows_on_mix < n) {
    data_pages = (n - rows_on_mix + rows_per_page - 1) / rows_per_page;
    rows_on_last = n - rows_on_mix - (data_pages - 1) * rows_per_page;
  }
  uint64_t const pagecount = meta_pages + data_pages;

  // block counts are 16 bit integers
  if (std::max(rows_per_page, mix_pointers + rows_on_mix) > 65535 && (data_pages > 0 || rows_on_mix > 0))
    stop("pagesize is too large for this row width");

  // column counts: first and last position of the variable length subheaders
  std::string &counts = sh[2];
  put<uint32_t>(counts, 0, 0xFFFFFC00U);
  if (!bit32) put<uint32_t>(counts, 4, 0xFFFFFFFFU);
  put<uint32_t>(counts, il, max_block);
  put<uint32_t>(counts, 2 * il, k > 1 ? 4 : 3);
  put<uint16_t>(counts, 3 * il, 7);
  if (bit32) put<uint32_t>(counts, 56, 1804);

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

    put<uint32_t>(counts, at + il, sh_page[begin[e]]);
    put<uint16_t>(counts, at + 2 * il, static_cast<uint16_t>(sh_pos[begin[e]]));
    put<uint32_t>(counts, at + 3 * il, sh_page[end[e] - 1]);
    put<uint16_t>(counts, at + 4 * il, static_cast<uint16_t>(sh_pos[end[e] - 1]));
  }

  // row size
  std::string &rowsize = sh[0];
  put<uint32_t>(rowsize, 0, 0xF7F7F7F7U);

  uint32_t const first_data_page = rows_on_mix > 0 || data_pages == 0 ? meta_pages : meta_pages + 1;
  uint32_t const first_data_pos = first_data_page == meta_pages ? mix_pointers + 1 : 1;
  uint64_t const last_blocks = data_pages > 0 ? rows_on_last : mix_pointers + rows_on_mix;

  uint64_t const positions[10] = {
    sh_page[1], sh_pos[1],
    sh_page.back(), sh_pos.back(),
    first_data_page, first_data_pos,
    pagecount, last_blocks,
    sh_page[first_format], sh_pos[first_format]
  };

  uint32_t const page_mask = 2139483040;

  uint32_t formats_first = 0, formats_second = 0;
  for (size_t i = first_format; i < sh.size(); ++i) {
    if (sh_page[i] == sh_page[first_format])
      ++formats_first;
    else if (sh_page[i] == sh_page[first_format] + 1)
      ++formats_second;
  }

  // offsets of the 16 bit constants: {64 bit, 32 bit, value}
  uint16_t const constants[10][3] = {
    {674, 346, 8}, {676, 348, 4}, {686, 358, 20}, {688, 360, 8}, {698, 370, 12}, {700, 372, 8},
    {704, 376, 28}, {706, 378, 8}, {744, 416, 4}, {746, 418, 1}
  };
  for (uint32_t c = 0; c < 10; ++c)
    put<uint16_t>(rowsize, constants[c][bit32 ? 1 : 0], constants[c][2]);

  // {index in units of the integer length, value}
  uint64_t const fields[12][2] = {
    {1, 240}, {2, static_cast<uint64_t>(sh.size()) + meta_pages + 2}, {4, 2240529}, {5, rowlength}, {6, n},
    {9, formats_first}, {10, formats_second}, {12, name_len_sum}, {13, page_size}, {15, bit32 ? mix_capacity : rows_on_mix},
    {16, UINT64_MAX}, {17, UINT64_MAX}
  };
  for (uint32_t f = 0; f < 12; ++f) {
    if (bit32)
      put<uint32_t>(rowsize, fields[f][0] * il, static_cast<uint32_t>(fields[f][1]));
    else
      put<uint64_t>(rowsize, fields[f][0] * il, fields[f][1]);
  }
  for (uint32_t z = 0; z < 10; ++z) {
    if (bit32)
      put<uint32_t>(rowsize, 264 + 4 * z, static_cast<uint32_t>(positions[z]));
    else
      put<uint64_t>(rowsize, 512 + 8 * z, positions[z]);
  }
  put<uint32_t>(rowsize, bit32 ? 448 : 776, static_cast<uint32_t>(n));

  put<uint16_t>(rowsize, rowsize_len - 60, static_cast<uint16_t>(text.size()));
  put<uint16_t>(rowsize, rowsize_len - 58, max_name_len);
  put<uint16_t>(rowsize, rowsize_len - 56, max_label_len);
  put<uint16_t>(rowsize, rowsize_len - 42, static_cast<uint16_t>(std::min<uint64_t>(rows_per_page, 65535)));
  put<uint32_t>(rowsize, bit32 ? 220 : 440, page_mask ^ 1U);
  put<uint16_t>(rowsize, rowsize_len - 14, static_cast<uint16_t>((1 + mix_pad) * 256));

  std::vector<NumericVector> numbers(k);
  std::vector<CharacterVector> strings(k);
  for (uint32_t j = 0; j < k; ++j) {
    if (vartypes[j] == 1)
      numbers[j] = as<NumericVector>(dat[j]);
    else
      strings[j] = as<CharacterVector>(dat[j]);
  }

  if (debug) {
    // #nocov start
    Rcout << "pages: " << pagecount << " metadata pages: " << meta_pages << " rows on mix page: " << rows_on_mix << std::endl;
    // #nocov end
  }

  std::fstream sas (filePath, std::ios::out | std::ios::binary);
  if (!sas.is_open())
    stop("could not open file for writing");

  bool const swapit = 0;
  int8_t const zero8 = 0;
  int8_t ALIGN_2_VALUE = 0;
  int8_t pkt1 = 0, pkt2 = 0, pkt3 = 0, pkt4 = 0;
  int8_t unk8 = 0;
  int32_t unk32 = 0;
  double unkdub = 0;
  double created = dateval, created2 = 0;
  double modified = dateval, modified2 = 0;
  double thrdts = dateval;
  uint32_t pageseqnum32 = page_mask;

    int32_t
    mn1 = 0, mn2 = 0, mn3 = 0, mn4 = 1619126978, mn5 = -820964173,
      mn6 = 561853, mn7 = -1942894839, mn8 = 286269208;

    writebin(mn1, sas, 0);
    writebin(mn2, sas, 0);
    writebin(mn3, sas, 0);
    writebin(mn4, sas, 0);
    writebin(mn5, sas, 0);
    writebin(mn6, sas, 0);
    writebin(mn7, sas, 0);
    writebin(mn8, sas, 0);

    int8_t ALIGN_1_CHECKER_VALUE = 51;
    if (bit32 == 1) ALIGN_1_CHECKER_VALUE = 34;
    int8_t U64_BYTE_CHECKER_VALUE = 51;
    if (bit32 == 1) U64_BYTE_CHECKER_VALUE = 50;
    if (U64_BYTE_CHECKER_VALUE == 51) ALIGN_2_VALUE = 4;

    pkt2 = 34, pkt3 = 0;

    writebin(ALIGN_1_CHECKER_VALUE, sas, swapit);
    writebin(pkt2, sas, swapit);
    writebin(pkt3, sas, swapit);
    writebin(U64_BYTE_CHECKER_VALUE, sas, swapit);

    int8_t ENDIANNESS = 1;
    uint8_t PLATFORM = 49;

    pkt1 = 51, pkt3 = 2;
    if (bit32 == 1) pkt1 = 34;
    writebin(pkt1, sas, swapit);
    writebin(ENDIANNESS, sas, swapit);
    writebin(pkt3, sas, swapit);
    writebin(PLATFORM, sas, swapit);

    pkt1 = bit32 ? 4 : 1, pkt2 = 0, pkt3 = 0, pkt4 = 0;
    writebin(pkt1, sas, swapit);
    writebin(pkt2, sas, swapit);
    writebin(pkt3, sas, swapit);
    writebin(pkt4, sas, swapit);

    pkt1 = 0, pkt2 = 0, pkt3 = 0, pkt4 = 20;
    writebin(pkt1, sas, swapit);
    writebin(pkt2, sas, swapit);
    writebin(pkt3, sas, swapit);
    writebin(pkt4, sas, swapit);

    pkt1 = 0, pkt2 = 0, pkt3 = 3, pkt4 = 1;
    writebin(pkt1, sas, swapit);
    writebin(pkt2, sas, swapit);
    writebin(pkt3, sas, swapit);
    writebin(pkt4, sas, swapit);

    pkt1 = 24, pkt2 = 31, pkt3 = 16, pkt4 = 17;
    writebin(pkt1, sas, swapit);
    writebin(pkt2, sas, swapit);
    writebin(pkt3, sas, swapit);
    writebin(pkt4, sas, swapit);

    int8_t U64_BYTE_CHECKER_VALUE2 = 51;
    if (bit32 == 1) U64_BYTE_CHECKER_VALUE2 = 50;

    pkt1 = 0, pkt2 = 34, pkt3 = 0, pkt4 = 0;

    writebin(ALIGN_1_CHECKER_VALUE, sas, swapit);
    writebin(pkt2, sas, swapit);
    writebin(pkt3, sas, swapit);
    writebin(U64_BYTE_CHECKER_VALUE2, sas, swapit);

    pkt1 = 51, pkt2 = 0, pkt3 = 2, pkt4 = 0;
    if (bit32 == 1) pkt1 = 34;
    writebin(pkt1, sas, swapit);
    writebin(ENDIANNESS, sas, swapit);
    writebin(pkt3, sas, swapit);
    writebin(PLATFORM, sas, swapit);

    pkt1 = 1, pkt2 = 51, pkt3 = 1, pkt4 = 35;
    if (bit32 == 1) pkt1 = 4, pkt2 = 50, pkt4 = 34;
    writebin(pkt1, sas, swapit);
    writebin(pkt2, sas, swapit);
    writebin(pkt3, sas, swapit);
    writebin(pkt4, sas, swapit);

    pkt1 = 51, pkt2 = 0, pkt3 = 0, pkt4 = 20;
    if (bit32 == 1) pkt1 = 34;
    writebin(pkt1, sas, swapit);
    writebin(unk8, sas, swapit);
    writebin(encoding, sas, swapit);
    writebin(pkt4, sas, swapit);

    pkt1 = 0, pkt2 = bit32 ? 16 : 32, pkt3 = 3, pkt4 = 1;
    writebin(pkt1, sas, swapit);
    writebin(pkt2, sas, swapit);
    writebin(pkt3, sas, swapit);
    writebin(pkt4, sas, swapit);

    writebin(unk32, sas, swapit);
    writebin(unk32, sas, swapit);

    std::string sasfile = "SAS FILE";
    writestr(sasfile, static_cast<int32_t>(sasfile.size()), sas);

    std::string dataset = "TEST";
    writestr(dataset, 64, sas);

    std::string filetype = "DATA";
    writestr(filetype, 8, sas);

    if (ALIGN_2_VALUE == 4) {
      writebin(unk32, sas, swapit);
    }

    writebin(created, sas, swapit);
    writebin(modified, sas, swapit);
    writebin(created2, sas, swapit);
    writebin(modified2, sas, swapit);

    writebin(headersize, sas, swapit);
    writebin(pagesize, sas, swapit);

    if (bit32)
      writebin(static_cast<int32_t>(pagecount), sas, swapit);
    else
      writebin(static_cast<int64_t>(pagecount), sas, swapit);

    writebin(unkdub, sas, swapit);

    std::string sasrel = "9.0401M7";
    sasrel.resize(8);
    sasrel[sasrel.size()] = '\0';

    std::string sasserv = "Linux";
    sasserv.resize(16);
    sasserv[sasserv.size()] = '\0';

    std::string osver = "5.6.15-arch1-1";
    osver.resize(16);
    osver[osver.size()] = '\0';

    std::string osmaker = "";
    osmaker.resize(16);
    osmaker[osmaker.size()] = '\0';

    std::string osname = "x86_64";
    osname.resize(16);
    osname[osname.size()] = '\0';

    writestr(sasrel, 8, sas);
    writestr(sasserv, 16, sas);
    writestr(osver, 16, sas);
    writestr(osmaker, 16, sas);
    writestr(osname, 16, sas);

    // password checksum: low 32 bits of the creation time, followed by the same
    // value XORed with "LNoe" for each of the read, write and alter passwords
    uint64_t created_bits = 0;
    std::memcpy(&created_bits, &created, sizeof(created_bits));
    uint32_t salt = static_cast<uint32_t>(created_bits);
    uint32_t nopass = salt ^ 0x656F4E4CU;
    writebin(salt, sas, swapit);
    writebin(nopass, sas, swapit);
    writebin(nopass, sas, swapit);
    writebin(nopass, sas, swapit);

    writebin(unkdub, sas, swapit);
    writebin(unkdub, sas, swapit);

    writebin(pageseqnum32, sas, swapit);
    writebin(unk32, sas, swapit);

    writebin(thrdts, sas, swapit);

    if (headersize < static_cast<int32_t>(sas.tellg()))
      stop("headersize to small");

    uint64_t const num_zeros = static_cast<uint64_t>(headersize - sas.tellg());

    for (uint64_t i = 0; i < num_zeros; ++i) {
      writebin(zero8, sas, swapit);
    }

    // end of header -------------------------------------------------------- //

  // SAS missing values: . for NA and NaN, .I for Inf and .M for -Inf
  uint64_t const missing = UINT64_C(0xFFFFFE0000000000);
  uint64_t const pos_inf = UINT64_C(0xFFFFF50000000000), neg_inf = UINT64_C(0xFFFFF10000000000);
  uint64_t row = 0;

  for (uint64_t pg = 0; pg < pagecount; ++pg) {
    checkUserInterrupt();

    std::string page(page_size, '\0');
    put<uint32_t>(page, 0, page_mask ^ static_cast<uint32_t>(pg + 1));

    bool const is_meta = pg < meta_pages;
    bool const is_mix = pg + 1 == meta_pages && rows_on_mix > 0;

    uint16_t page_type = 256, blocks = 0, pointers = 0;
    uint64_t rows = 0, data_at = page_header;

    if (is_meta) {
      size_t const from = page_first[pg];
      size_t const to = pg + 1 < meta_pages ? page_first[pg + 1] : sh.size();
      page_type = is_mix ? 512 : 0;
      pointers = static_cast<uint16_t>(to - from + 1);

      uint64_t at = page_size;
      for (size_t i = from; i <= to; ++i) {
        size_t const ptr = page_header + (i - from) * pointer_size;
        bool const last = i == to;
        uint64_t const len = last ? 0 : sh[i].size();
        at -= len;
        if (!last)
          page.replace(at, len, sh[i]);
        if (bit32) {
          put<uint32_t>(page, ptr, static_cast<uint32_t>(at));
          put<uint32_t>(page, ptr + 4, static_cast<uint32_t>(len));
        } else {
          put<uint64_t>(page, ptr, at);
          put<uint64_t>(page, ptr + 8, len);
        }
        put<uint8_t>(page, ptr + 2 * il, last ? 1 : 0);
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

    uint64_t used_bytes = page_header + pointers * pointer_size + rows * rowlength + (rows + 7) / 8;
    if (is_meta) {
      size_t const to = pg + 1 < meta_pages ? page_first[pg + 1] : sh.size();
      for (size_t i = page_first[pg]; i < to; ++i)
        used_bytes += sh[i].size();
    }
    put<uint32_t>(page, bit32 ? 12 : 24, static_cast<uint32_t>(page_size > used_bytes ? page_size - used_bytes : 0));
    put<uint16_t>(page, page_header - 8, page_type);
    put<uint16_t>(page, page_header - 6, blocks);
    put<uint16_t>(page, page_header - 4, pointers);

    for (uint64_t r = 0; r < rows; ++r, ++row) {
      for (uint32_t j = 0; j < k; ++j) {
        size_t const wid = static_cast<size_t>(colwidth[j]);
        size_t const at = data_at + col_offset[j];
        if (vartypes[j] == 1) {
          double const val = numbers[j][static_cast<R_xlen_t>(row)];
          if (std::isfinite(val)) {
            put<double>(page, at, val);
          } else {
            put<uint64_t>(page, at, std::isnan(val) ? missing : (val > 0 ? pos_inf : neg_inf));
          }
        } else {
          std::string val;
          if (strings[j][static_cast<R_xlen_t>(row)] != NA_STRING)
            val = as<std::string>(strings[j][static_cast<R_xlen_t>(row)]);
          val.resize(wid, ' ');
          page.replace(at, wid, val);
        }
      }
      data_at += rowlength;
    }

    sas.write(page.data(), static_cast<std::streamsize>(page.size()));
  }

  if (!sas)
    stop("could not write file");
}
