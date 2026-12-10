#include <cstdint>
#include <cstring>
#include <fstream>
#include <set>
#include <string>
#include <vector>

#include "sas.h"

/* sas7bndx, the index file of a data set, as written by SAS on 64 bit Linux. Files of
 * 64 bit Windows have integers of 4 bytes and other offsets, see sas_formats.md.
 *
 * Header (its size at 200, the page size at 204, the number of pages at 208),
 * followed by the pages, numbered from 1. Page 1 lists the indexes: their number
 * at 56, the update cycle of the data set at 88, from 184 on a description of
 * each. It contains the variables (number, width and type 1 numeric, 2
 * character), the tree depth and the root page. 21 keys follow (centiles), after
 * them the next description.
 *
 * Tree pages: next leaf at 16, index number at 24, entry count at 36, free
 * bytes at 38, entry offsets at 48. Leaves with unique keys of one length have
 * no offsets, their entries are stored back to front. An inner entry is a
 * shortened key and a child page of 8 bytes. A leaf entry is a key and a record
 * reference of 12 bytes: page of the data set (8 bytes), record (2 bytes),
 * both big endian, and 2 bytes of flags. If the bit 0x8000 of the offset is
 * set, the key is followed by a count (2 bytes) and that many references. Long
 * lists continue under the same key on the next leaf.
 *
 * A key is the concatenation of the values. Characters are padded with spaces,
 * numbers are big endian doubles with the sign bit flipped if positive and all
 * bits flipped if negative.
 */

static uint64_t get_le(const std::string &buf, size_t at, size_t len) {
  if (at + len > buf.size())
    Rcpp::stop("index file is damaged or has an unknown layout");
  uint64_t value = 0;
  for (size_t b = len; b > 0; --b)
    value = (value << 8) | static_cast<uint8_t>(buf[at + b - 1]);
  return value;
}

static uint64_t get_be(const std::string &buf, size_t at, size_t len) {
  if (at + len > buf.size())
    Rcpp::stop("index file is damaged or has an unknown layout");
  uint64_t value = 0;
  for (size_t b = 0; b < len; ++b)
    value = (value << 8) | static_cast<uint8_t>(buf[at + b]);
  return value;
}

struct NdxFile {
  std::ifstream file;
  uint64_t headersize = 0, pagesize = 0, pages = 0;
  size_t il = 8; // bytes of an integer, 4 in files of Windows
  double created = 0, modified = 0; // SAS datetimes

  NdxFile(const char *path, bool debug) : file(path, std::ios::in | std::ios::binary) {
    std::string header(512, '\0');
    if (!file || !file.read(&header[0], static_cast<std::streamsize>(header.size())))
      Rcpp::stop("could not read the index file");
    if (header.compare(12, 4, "\xc2\xea\x81\x65") != 0 || header.compare(156, 5, "INDEX") != 0)
      Rcpp::stop("not a SAS index file");
    // little endian: 64 bit Unix or 64 bit Windows
    bool const unix64 = header[32] == '3' && header[39] == '1';
    bool const windows64 = header[32] != '3' && header[35] == '3' && header[39] == '2';
    if (header[37] != 1 || (!unix64 && !windows64))
      Rcpp::stop("only index files written by SAS on 64 bit Linux, Unix or Windows are supported");
    il = unix64 ? 8 : 4;
    headersize = get_le(header, 200, 4);
    pagesize = get_le(header, 204, 4);
    pages = get_le(header, 208, 4);
    uint64_t bits = get_le(header, 168, 8);
    std::memcpy(&created, &bits, sizeof(created));
    bits = get_le(header, 176, 8);
    std::memcpy(&modified, &bits, sizeof(modified));

    // #nocov start
    if (debug) {
      Rcpp::Rcout << tfm::format("%s\nheader\n", path);
      Rcpp::Rcout << tfm::format("  %-24s %s\n", "magic number (12-31)", hex_bytes(header.substr(12, 20)));
      std::string const name = header.substr(92, 64);
      Rcpp::Rcout << tfm::format("  %-24s \"%s\"\n", "data set name",
                                 printable(name.substr(0, name.find_last_not_of(' ') + 1)));
      Rcpp::Rcout << tfm::format("  %-24s %s\n", "created", sas_datetime(created));
      Rcpp::Rcout << tfm::format("  %-24s %s\n", "modified", sas_datetime(modified));
      Rcpp::Rcout << tfm::format("  %-24s %d\n", "header size", headersize);
      Rcpp::Rcout << tfm::format("  %-24s %d\n", "page size", pagesize);
      Rcpp::Rcout << tfm::format("  %-24s %d\n", "pages", pages);
    }
    // #nocov end

    if (headersize < 512 || pagesize < 512 || pagesize > 32767)
      Rcpp::stop("index file is damaged or has an unknown layout");
  }

  std::string page(uint64_t number) {
    if (number < 1 || number > pages)
      Rcpp::stop("index file is damaged or has an unknown layout");
    std::string buf(static_cast<size_t>(pagesize), '\0');
    file.seekg(static_cast<std::streamoff>(headersize + (number - 1) * pagesize), file.beg);
    if (!file.read(&buf[0], static_cast<std::streamsize>(buf.size())))
      Rcpp::stop("index file is truncated");
    return buf;
  }
};

// [[Rcpp::export]]
Rcpp::List readsasndx(const char * filePath, const bool debug) {

  NdxFile ndx(filePath, debug);
  std::string const dir = ndx.page(1);
  bool const wide = ndx.il == 8;

  uint64_t const count = get_le(dir, wide ? 56 : 28, ndx.il);

  // #nocov start
  if (debug)
    Rcpp::Rcout << tfm::format("directory on page 1: %d indexes, update cycle %d\n", count, get_le(dir, wide ? 88 : 44, ndx.il));
  // #nocov end
  // descriptions of very long keys do not fit on the page
  if (count == 0 || count > dir.size() / 80)
    Rcpp::stop("index file has an unsupported layout (very long keys)");

  Rcpp::List out(static_cast<R_xlen_t>(count));
  size_t at = wide ? 184 : 96;
  size_t const descriptor = wide ? 120 : 72;
  for (uint64_t i = 0; i < count; ++i) {
    uint64_t const centiles = get_le(dir, at + (wide ? 40 : 24), 2);
    uint64_t const depth = get_le(dir, at + (wide ? 56 : 32), ndx.il);
    uint64_t const id = get_le(dir, at + (wide ? 64 : 36), ndx.il);
    uint64_t const root = get_le(dir, at + (wide ? 72 : 40), ndx.il);
    size_t const info = at + (wide ? 102 : 58);
    uint64_t const keylen = get_le(dir, info, 2);
    uint64_t const ridlen = get_le(dir, info + 2, 2);
    uint64_t const nvars = get_le(dir, info + 4, 2);

    if (ridlen != ndx.il + 4 || nvars == 0 || nvars > dir.size() / 8 || depth > 64 || root > ndx.pages)
      Rcpp::stop("index file is damaged or has an unknown layout");

    Rcpp::IntegerVector variables(static_cast<R_xlen_t>(nvars)), widths(variables.size()), types(variables.size());
    uint64_t total = 0;
    for (uint64_t v = 0; v < nvars; ++v) {
      size_t const col = at + descriptor + static_cast<size_t>(v) * 8;
      R_xlen_t const j = static_cast<R_xlen_t>(v);
      variables[j] = static_cast<int32_t>(get_le(dir, col, 2));
      widths[j] = static_cast<int32_t>(get_le(dir, col + 2, 2));
      types[j] = static_cast<int32_t>(get_le(dir, col + 4, 4));
      total += get_le(dir, col + 2, 2);
    }
    // #nocov start
    if (debug) {
      std::string columns;
      for (R_xlen_t j = 0; j < variables.size(); ++j)
        columns += tfm::format("%s%d (%s, %d bytes)", j ? ", " : "", variables[j],
                               types[j] == 1 ? "num" : types[j] == 2 ? "char" : "?", widths[j]);
      Rcpp::Rcout << tfm::format("  index %d at %d: number %d, root page %d, depth %d, key length %d, "
                                 "%d bytes of centiles\n    columns %s\n",
                                 i + 1, at, id, root, depth, keylen, centiles, columns);
    }
    // #nocov end

    if (total != keylen)
      Rcpp::stop("index file is damaged or has an unknown layout");

    out[static_cast<R_xlen_t>(i)] = Rcpp::List::create(
      Rcpp::Named("variables") = variables,
      Rcpp::Named("widths") = widths,
      Rcpp::Named("types") = types,
      Rcpp::Named("tree") = Rcpp::NumericVector::create(static_cast<double>(root), static_cast<double>(depth), static_cast<double>(id)));

    at += descriptor + static_cast<size_t>(nvars) * 8 + static_cast<size_t>(centiles);
  }

  return out;
}

static std::string numeric_key(double value) {
  std::string key(8, '\0');
  // all missing values are treated alike
  if (ISNAN(value))
    return key;
  value += 0.0; // -0 is 0
  uint64_t bits = 0;
  std::memcpy(&bits, &value, sizeof(bits));
  bits = (bits >> 63) ? ~bits : bits | (uint64_t(1) << 63);
  for (size_t b = 0; b < 8; ++b)
    key[b] = static_cast<char>((bits >> (56 - 8 * b)) & 0xFF);
  return key;
}

/* Record references (page * 65536 + record) of the entries matching the values.
 * All leaves are read, the order of the keys is not relied on. values has a
 * vector per compared variable: numeric, or a list of raw vectors.
 */
// [[Rcpp::export]]
Rcpp::NumericVector readsasndx_rids(const char * filePath, Rcpp::NumericVector tree, int keylen,
                                    Rcpp::IntegerVector offsets, Rcpp::IntegerVector widths,
                                    Rcpp::IntegerVector types, Rcpp::List values, const bool debug) {

  // the header was shown by readsasndx()
  NdxFile ndx(filePath, false);

  size_t const nvars = static_cast<size_t>(values.size());
  R_xlen_t const nkeys = nvars ? Rf_xlength(values[0]) : 0;

  std::set<std::string> wanted;
  for (R_xlen_t i = 0; i < nkeys; ++i) {
    std::string key;
    bool possible = true;
    for (size_t v = 0; v < nvars; ++v) {
      R_xlen_t const j = static_cast<R_xlen_t>(v);
      if (types[j] == 1) {
        Rcpp::NumericVector const column(static_cast<SEXP>(values[j]));
        key += numeric_key(column[i]);
      } else {
        SEXP const column = static_cast<SEXP>(values[j]);
        Rcpp::RawVector const bytes(VECTOR_ELT(column, i));
        std::string text(bytes.begin(), bytes.end());
        size_t const width = static_cast<size_t>(widths[j]);
        if (text.size() > width)
          possible = false;
        text.resize(width, ' ');
        key += text;
      }
    }
    if (possible)
      wanted.insert(key);
  }

  uint64_t const root = static_cast<uint64_t>(tree[0]), depth = static_cast<uint64_t>(tree[1]);
  uint64_t const id = static_cast<uint64_t>(tree[2]);
  size_t const length = static_cast<size_t>(keylen);
  bool const wide = ndx.il == 8;
  // page header: flags, 2, entries, free bytes, then the entry offsets
  size_t const at_count = wide ? 36 : 20, at_offsets = wide ? 48 : 28;
  size_t const ridlen = ndx.il + 4;

  std::vector<double> rids;
  double entries = 0;
  uint64_t number = root, level = 0, visited = 0;

  // #nocov start
  // leaves are summed up, a single one is shown if it is not of the usual kind
  uint64_t leaves = 0, leaf_entries = 0, first_leaf = 0, fixed_leaves = 0;
  if (debug)
    Rcpp::Rcout << tfm::format("lookup in index number %d: %d keys, %d of them fit the widths\n", id, nkeys,
                               wanted.size());
  // #nocov end

  while (number != 0) {
    Rcpp::checkUserInterrupt();
    if (++visited > ndx.pages)
      Rcpp::stop("index file is damaged or has an unknown layout");

    std::string const page = ndx.page(number);
    size_t const count = static_cast<size_t>(get_le(page, at_count, 2));
    size_t const free = static_cast<size_t>(get_le(page, at_count + 2, 2));
    if (get_le(page, wide ? 24 : 12, ndx.il) != id)
      Rcpp::stop("index file is damaged or has an unknown layout");

    bool const fixed = level == depth && at_offsets + count * (length + ridlen) + free == page.size();

    // #nocov start
    if (debug) {
      if (level < depth) {
        Rcpp::Rcout << tfm::format("  page %d: inner page of level %d, %d entries, %d bytes free\n", number, level,
                                   count, free);
      } else {
        if (leaves == 0) first_leaf = number;
        ++leaves;
        leaf_entries += count;
        if (fixed) ++fixed_leaves;
      }
    }
    // #nocov end

    if (level < depth) {
      // descend to the first leaf: the child ends where the next entry starts
      size_t const first = static_cast<size_t>(get_le(page, at_offsets, 2) & 0x7FFF);
      size_t end = page.size();
      for (size_t e = 1; e < count; ++e) {
        size_t const other = static_cast<size_t>(get_le(page, at_offsets + 2 * e, 2) & 0x7FFF);
        if (other > first && other < end)
          end = other;
      }
      if (count == 0 || end < first + ndx.il + 1)
        Rcpp::stop("index file is damaged or has an unknown layout");
      number = get_le(page, end - ndx.il, ndx.il);
      ++level;
      continue;
    }

    for (size_t e = 0; e < count; ++e) {
      size_t at = 0, refs = 1;
      bool list = false;
      if (fixed) {
        at = page.size() - (e + 1) * (length + ridlen);
      } else {
        uint64_t const offset = get_le(page, at_offsets + 2 * e, 2);
        at = static_cast<size_t>(offset & 0x7FFF);
        list = (offset & 0x8000) != 0;
      }
      if (at + length > page.size())
        Rcpp::stop("index file is damaged or has an unknown layout");
      size_t ref = at + length;
      if (list) {
        refs = static_cast<size_t>(get_le(page, ref, 2));
        ref += 2;
      }
      entries += static_cast<double>(refs);

      std::string key;
      for (R_xlen_t j = 0; j < offsets.size(); ++j) {
        std::string part = page.substr(at + static_cast<size_t>(offsets[j]), static_cast<size_t>(widths[j]));
        if (types[j] == 1) {
          uint64_t bits = get_be(part, 0, 8);
          bits = (bits >> 63) ? bits & ~(uint64_t(1) << 63) : ~bits;
          double value = 0;
          std::memcpy(&value, &bits, sizeof(value));
          if (ISNAN(value))
            part.assign(8, '\0');
        }
        key += part;
      }

      if (wanted.count(key) == 0)
        continue;
      for (size_t r = 0; r < refs; ++r) {
        uint64_t const data_page = get_be(page, ref + ridlen * r, ndx.il);
        uint64_t const record = get_be(page, ref + ridlen * r + ndx.il, 2);
        rids.push_back(static_cast<double>(data_page) * 65536.0 + static_cast<double>(record));
      }
    }

    number = get_le(page, wide ? 16 : 8, ndx.il);
  }

  // #nocov start
  if (debug) {
    Rcpp::Rcout << tfm::format("  %d leaves from page %d on, %d of them of keys of one length without offsets\n",
                               leaves, first_leaf, fixed_leaves);
    Rcpp::Rcout << tfm::format("  %d entries with %g references to rows, %d references match\n", leaf_entries,
                               entries, rids.size());
  }
  // #nocov end

  std::sort(rids.begin(), rids.end());
  Rcpp::NumericVector out = Rcpp::wrap(rids);
  out.attr("entries") = entries;
  out.attr("created") = ndx.created;
  out.attr("modified") = ndx.modified;
  out.attr("update_cycle") = static_cast<double>(get_le(ndx.page(1), wide ? 88 : 44, ndx.il));
  return out;
}
