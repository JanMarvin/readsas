#include <cmath>
#include <cstdint>
#include <numeric>

#include "sas.h"

// sas7bndx. The pages are built bottom up from the
// sorted keys: leaves, then the levels above them

static const size_t ndx_headersize = 8192, ndx_pagesize = 31744, ndx_entries = 48;

template <typename T>
static void store(std::string &buf, size_t at, T value) {
  std::memcpy(&buf[at], &value, sizeof(T));
}

static void store_be(std::string &buf, uint64_t value, size_t len) {
  for (size_t b = len; b > 0; --b)
    buf.push_back(static_cast<char>((value >> (8 * (b - 1))) & 0xFF));
}

// entries are stored back to front, their offsets follow the page header
struct NdxPage {
  std::vector<std::string> entries;
  std::vector<uint8_t> list;
  size_t used = ndx_entries;
  uint16_t flags = 0;

  bool fits(size_t len) const {
    return used + len + 2 <= ndx_pagesize;
  }

  void add(std::string const &entry, bool is_list) {
    entries.push_back(entry);
    list.push_back(is_list);
    used += entry.size() + 2;
  }

  std::string bytes(uint32_t mask, uint64_t number, uint64_t next, uint64_t index, uint64_t level) const {
    std::string buf(ndx_pagesize, '\0');
    store<uint32_t>(buf, 0, mask ^ static_cast<uint32_t>(number));
    store<uint64_t>(buf, 16, next);
    store<uint64_t>(buf, 24, index);
    store<uint16_t>(buf, 32, flags);
    store<uint16_t>(buf, 34, 2);
    store<uint16_t>(buf, 36, static_cast<uint16_t>(entries.size()));
    store<uint16_t>(buf, 38, static_cast<uint16_t>(ndx_pagesize - used));
    store<uint64_t>(buf, 40, level);
    size_t at = ndx_pagesize;
    for (size_t e = 0; e < entries.size(); ++e) {
      at -= entries[e].size();
      buf.replace(at, entries[e].size(), entries[e]);
      store<uint16_t>(buf, ndx_entries + 2 * e, static_cast<uint16_t>(at | (list[e] ? 0x8000U : 0U)));
    }
    return buf;
  }
};

/* keys holds a key of keylen bytes per row, page and record locate the rows.
 * Returns the pages of one index, numbered from first, and fills in its tree
 * depth, root page, number of distinct keys and centiles.
 */
static std::vector<std::string> index_tree(std::string const &keys, size_t keylen, std::vector<uint32_t> const &page,
                                           std::vector<uint32_t> const &record, uint32_t mask, uint64_t index,
                                           uint64_t first, uint64_t &depth, uint64_t &root, uint64_t &distinct,
                                           std::string &centiles) {
  size_t const n = page.size();
  std::vector<uint32_t> order(n);
  std::iota(order.begin(), order.end(), 0U);
  const char *const key = keys.data();
  std::stable_sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
    return std::memcmp(key + a * keylen, key + b * keylen, keylen) < 0;
  });
  auto key_of = [&](size_t i) {
    return keys.substr(order[i] * keylen, keylen);
  };

  for (uint32_t c = 0; c <= 20; ++c) {
    int64_t const pos = static_cast<int64_t>(std::nearbyint(static_cast<double>(c) * static_cast<double>(n) / 20.0)) - 1;
    centiles += key_of(static_cast<size_t>(std::max<int64_t>(pos, 0)));
  }

  // leaves. A child of the level above is a leaf not continuing a list
  struct Child {
    size_t leaf;
    std::string first_key, last_key;
    bool long_list;
  };
  std::vector<NdxPage> leaves(1);
  std::vector<Child> children;
  size_t const max_refs = (ndx_pagesize - ndx_entries - 2 - keylen - 2) / 12;
  distinct = 0;

  for (size_t from = 0, to = 0; from < n; from = to) {
    Rcpp::checkUserInterrupt();
    std::string const value = key_of(from);
    for (to = from + 1; to < n && std::memcmp(key + order[to] * keylen, value.data(), keylen) == 0; ++to) {}
    ++distinct;

    bool const long_list = to - from > max_refs;
    for (size_t chunk = from; chunk < to; chunk += max_refs) {
      size_t const refs = std::min(max_refs, to - chunk);
      std::string entry = value;
      if (refs > 1) {
        uint16_t const count = static_cast<uint16_t>(refs);
        entry.append(2, '\0');
        store<uint16_t>(entry, keylen, count);
      }
      for (size_t r = chunk; r < chunk + refs; ++r) {
        store_be(entry, page[order[r]], 8);
        store_be(entry, record[order[r]], 2);
        entry.append(2, '\0');
      }

      // a long list has pages of its own
      if (!leaves.back().entries.empty() && (long_list || !leaves.back().fits(entry.size())))
        leaves.emplace_back();
      if (leaves.back().entries.empty() && chunk == from)
        children.push_back({leaves.size() - 1, value, value, long_list});
      leaves.back().add(entry, refs > 1);
      children.back().last_key = value;
      if (long_list)
        leaves.back().flags = chunk + refs < to ? 0x4000 : 0x2000;
    }
    if (long_list && to < n)
      leaves.emplace_back();
  }

  // separator of a child: the shortest start of the next key which is larger
  // than its keys. A long list keeps its key, the rightmost child only 0xFF
  struct Node {
    uint64_t number;
    std::string separator;
  };
  std::vector<Node> level;
  for (size_t c = 0; c < children.size(); ++c) {
    std::string separator(keylen, '\xFF');
    if (c + 1 < children.size()) {
      std::string const &last = children[c].last_key, &next = children[c + 1].first_key;
      size_t same = 0;
      while (same + 1 < keylen && last[same] == next[same])
        ++same;
      separator = children[c].long_list ? last : next.substr(0, same + 1);
    }
    level.push_back({first + children[c].leaf, separator});
  }

  std::vector<std::string> out;
  std::vector<NdxPage> pages;
  pages.swap(leaves);
  depth = 0;
  uint64_t number = first;
  while (true) {
    pages.back().flags |= 0x1000;
    for (size_t p = 0; p < pages.size(); ++p, ++number)
      out.push_back(pages[p].bytes(mask, number, p + 1 < pages.size() ? number + 1 : 0, index, depth));
    if (pages.size() == 1)
      break;

    std::vector<Node> above;
    pages.assign(1, NdxPage());
    for (size_t c = 0; c < level.size(); ++c) {
      std::string entry = level[c].separator;
      entry.append(8, '\0');
      store<uint64_t>(entry, entry.size() - 8, level[c].number);
      if (!pages.back().fits(entry.size())) {
        above.push_back({number + pages.size() - 1, level[c - 1].separator});
        pages.emplace_back();
      }
      pages.back().add(entry, false);
    }
    above.push_back({number + pages.size() - 1, level.back().separator});
    level.swap(above);
    ++depth;
  }
  root = number - 1;
  return out;
}

/* rows: the rows as stored in the data set, rowlength bytes each. columns: the
 * 0 based columns of every index. header: start of the header of the data set.
 */
void writesasndx(const char *filePath, std::string header, std::string const &rows, size_t rowlength,
                 std::vector<std::vector<uint32_t>> const &columns, std::vector<uint64_t> const &offsets,
                 Rcpp::IntegerVector widths, Rcpp::IntegerVector types, std::vector<uint32_t> const &page,
                 std::vector<uint32_t> const &record, uint32_t mask, uint64_t update_cycle) {

  size_t const n = page.size(), count = columns.size();
  std::string directory(ndx_pagesize, '\0');
  size_t at = 184;
  std::vector<std::string> pages;

  for (size_t i = 0; i < count; ++i) {
    size_t keylen = 0;
    for (uint32_t col : columns[i])
      keylen += static_cast<size_t>(widths[static_cast<R_xlen_t>(col)]);
    // at least two entries have to fit on a page of the tree
    size_t const length = 120 + 8 * columns[i].size() + 21 * keylen;
    if (at + length > ndx_pagesize)
      Rcpp::stop("too many indexes or their keys are too long");

    std::string keys;
    keys.reserve(n * keylen);
    uint64_t missing = 0;
    for (size_t row = 0; row < n; ++row) {
      bool all_missing = true;
      for (uint32_t col : columns[i]) {
        size_t const from = row * rowlength + static_cast<size_t>(offsets[col]);
        size_t const width = static_cast<size_t>(widths[static_cast<R_xlen_t>(col)]);
        if (types[static_cast<R_xlen_t>(col)] == 1) {
          // big endian, ordered as the numbers are. Missing values come first
          uint64_t bits = 0;
          std::memcpy(&bits, &rows[from], sizeof(bits));
          all_missing = all_missing && (bits & UINT64_C(0x7FFFFFFFFFFFFFFF)) > UINT64_C(0x7FF0000000000000);
          if (bits == UINT64_C(0x8000000000000000))
            bits = 0;
          bits = (bits >> 63) ? ~bits : bits | (UINT64_C(1) << 63);
          store_be(keys, bits, 8);
        } else {
          if (all_missing) {
            for (size_t b = from; b < from + width; ++b) {
              if (rows[b] != ' ') {
                all_missing = false;
                break;
              }
            }
          }
          keys.append(rows, from, width);
        }
      }
      if (all_missing)
        ++missing;
    }

    uint64_t depth = 0, root = 0, distinct = 0;
    std::string centiles;
    std::vector<std::string> const tree = index_tree(keys, keylen, page, record, mask, i + 1, pages.size() + 2,
                                                     depth, root, distinct, centiles);
    pages.insert(pages.end(), tree.begin(), tree.end());

    store<uint64_t>(directory, at, distinct);
    store<uint64_t>(directory, at + 8, missing);
    store<uint64_t>(directory, at + 32, UINT64_C(0x0010002800500000));
    store<uint64_t>(directory, at + 40, centiles.size());
    store<uint64_t>(directory, at + 56, depth);
    store<uint64_t>(directory, at + 64, i + 1);
    store<uint64_t>(directory, at + 72, root);
    uint16_t const type = columns[i].size() > 1 ? 3 : static_cast<uint16_t>(types[static_cast<R_xlen_t>(columns[i][0])]);
    uint16_t const info[7] = {
      5, type, 0, static_cast<uint16_t>(keylen), 12, static_cast<uint16_t>(columns[i].size()), 21
    };
    std::memcpy(&directory[at + 96], info, sizeof(info));
    for (size_t v = 0; v < columns[i].size(); ++v) {
      uint32_t const col = columns[i][v];
      store<uint16_t>(directory, at + 120 + 8 * v, static_cast<uint16_t>(col + 1));
      store<uint16_t>(directory, at + 122 + 8 * v, static_cast<uint16_t>(widths[static_cast<R_xlen_t>(col)]));
      store<uint32_t>(directory, at + 124 + 8 * v, static_cast<uint32_t>(types[static_cast<R_xlen_t>(col)]));
    }
    directory.replace(at + 120 + 8 * columns[i].size(), centiles.size(), centiles);
    at += length;
  }

  store<uint32_t>(directory, 0, mask ^ 1U);
  store<uint64_t>(directory, 8, 1);
  store<uint64_t>(directory, 24, ndx_pagesize - at);
  store<uint64_t>(directory, 32, at);
  store<uint64_t>(directory, 56, count);
  store<uint64_t>(directory, 72, ndx_pagesize);
  store<uint64_t>(directory, 80, ndx_pagesize);
  store<uint64_t>(directory, 88, update_cycle);
  store<uint64_t>(directory, 96, count);
  store<uint64_t>(directory, 112, ndx_pagesize);
  store<uint16_t>(directory, 176, static_cast<uint16_t>(count));
  store<uint16_t>(directory, 178, 1);
  store<uint32_t>(directory, 180, 230);

  // the header of the data set with another file type and its own sizes
  header.resize(ndx_headersize, '\0');
  header[15] = '\x65';
  header.replace(156, 8, "INDEX   ");
  store<uint32_t>(header, 200, static_cast<uint32_t>(ndx_headersize));
  store<uint32_t>(header, 204, static_cast<uint32_t>(ndx_pagesize));
  store<uint64_t>(header, 208, pages.size() + 1);

  std::ofstream ndx(filePath, std::ios::out | std::ios::binary);
  ndx.write(header.data(), static_cast<std::streamsize>(header.size()));
  ndx.write(directory.data(), static_cast<std::streamsize>(directory.size()));
  for (std::string const &one : pages)
    ndx.write(one.data(), static_cast<std::streamsize>(one.size()));
  ndx.close();
  if (!ndx)
    Rcpp::stop("could not write the index file");
}
