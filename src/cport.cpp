#include <Rcpp.h>

#include <algorithm>
#include <cctype>
#include <cstdint>
#include <fstream>
#include <string>
#include <vector>

#include "transport.h"

/* SAS transport files of PROC CPORT. The format is not published, this follows
 * what is found in files.
 *
 * Records of 80 bytes: "LIB CONTROL" with system and release, then for each
 * data set a header of 4 records and its label, followed by spans and the
 * record "End of Data". A span is a record "SPAN CONTROL" with the type and the
 * length of the content, followed by the content padded to complete records:
 * -7 (40 bytes, zero without a password), -1 one per variable, -2 one per index,
 * -3 the sort order, 0 one per row and -8 integrity constraints. Integers are big endian, numbers IBM floating point as in
 * XPORT files.
 *
 * A catalog is a record starting with "C" followed by its entries: "OBJECT
 * CONTROL" with name and type, 2 records, spans and "End of Object". The spans of
 * formats and informats are the records of a sas7bcat entry: 3 the header, 4 the
 * ranges, 5 the labels.
 *
 * Compressed files start with a record of "**COMPRESSED**". In the rest 0xBC
 * followed by a byte n is a run: of n + 2 blanks if the high bit of n is set
 * (not counting it), else of n + 2 zero bytes. 0xBC 0x00 is the byte 0xBC.
 */

static const char cport_banner[] =
  "**COMPRESSED** **COMPRESSED** **COMPRESSED** **COMPRESSED** **COMPRESSED********";
static const uint8_t cport_escape = 0xBC;

// the records of a file, expanded if it is compressed
class CportStream {
public:
  explicit CportStream(const std::string &path) : file(path, std::ios::binary), compressed(false), used(0) {
    if (!file) Rcpp::stop("could not open the file");
    file.seekg(0, std::ios::end);
    size = static_cast<int64_t>(file.tellg());
    file.seekg(0);
    std::string head(80, '\0');
    if (size >= 80) file.read(&head[0], 80);
    compressed = head.compare(0, 14, cport_banner, 14) == 0;
    if (!compressed) {
      file.clear();
      file.seekg(0);
    }
  }

  // false if fewer than len bytes are left
  bool read(std::string &out, size_t len) {
    while (pending.size() - used < len) {
      if (!fill()) return false;
    }
    out.assign(pending, used, len);
    used += len;
    return true;
  }

  // the number of bytes the file cannot expand beyond
  int64_t limit() const { return compressed ? size * 65 : size; }

private:
  bool next(uint8_t &byte) {
    if (at == chunk.size()) {
      chunk.resize(1048576);
      file.read(&chunk[0], static_cast<std::streamsize>(chunk.size()));
      chunk.resize(static_cast<size_t>(file.gcount()));
      at = 0;
      if (chunk.empty()) return false;
    }
    byte = static_cast<uint8_t>(chunk[at++]);
    return true;
  }

  bool fill() {
    pending.erase(0, used);
    used = 0;
    size_t const before = pending.size();
    uint8_t byte = 0;
    while (pending.size() < before + 65536 && next(byte)) {
      if (!compressed || byte != cport_escape) {
        pending += static_cast<char>(byte);
        continue;
      }
      uint8_t count = 0;
      if (!next(count)) Rcpp::stop("the file is truncated");
      if (count == 0) pending += static_cast<char>(cport_escape);
      else pending.append((count & 0x7Fu) + 2u, (count & 0x80u) ? ' ' : '\0');
    }
    return pending.size() > before;
  }

  std::ifstream file;
  bool compressed;
  int64_t size = 0;
  std::string chunk, pending;
  size_t at = 0, used;
};

static uint32_t cport_uint(const std::string &buf, size_t pos, size_t len) {
  if (pos > buf.size() || len > buf.size() - pos) Rcpp::stop("invalid record in the file");
  uint32_t value = 0;
  for (size_t i = 0; i < len; ++i)
    value = (value << 8) | static_cast<uint8_t>(buf[pos + i]);
  return value;
}

static std::string cport_text(const std::string &buf, size_t pos, size_t len) {
  if (pos > buf.size() || len > buf.size() - pos) Rcpp::stop("invalid record in the file");
  std::string out = buf.substr(pos, len);
  out.erase(std::remove(out.begin(), out.end(), '\0'), out.end());
  out.erase(out.find_last_not_of(' ') + 1);
  return out;
}

static std::string cport_bytes(const std::string &buf, size_t pos, size_t len) {
  if (pos > buf.size() || len > buf.size() - pos) Rcpp::stop("invalid record in the file");
  return buf.substr(pos, len);
}

// the number at the start of a field of a header record
static int64_t cport_number(const std::string &buf, size_t pos, size_t len) {
  int64_t value = -1;
  for (size_t i = pos; i < pos + len && i < buf.size() && buf[i] >= '0' && buf[i] <= '9'; ++i)
    value = (value < 0 ? 0 : value) * 10 + (buf[i] - '0');
  return value;
}

// the content of a span, its type is the number in the record
static bool cport_span(CportStream &stream, const std::string &record, int &type, std::string &content) {
  if (record.compare(0, 13, "SPAN CONTROL ") != 0) return false;
  bool const negative = record[13] == '-';
  int64_t const value = cport_number(record, negative ? 14 : 13, 4);
  int64_t const len = cport_number(record, 19, 9);
  if (value < 0 || len < 0 || len > stream.limit()) Rcpp::stop("invalid record in the file");
  type = static_cast<int>(negative ? -value : value);
  std::string padding;
  size_t const bytes = static_cast<size_t>(len);
  if (!stream.read(content, bytes) || !stream.read(padding, (80 - bytes % 80) % 80))
    Rcpp::stop("the file is truncated");
  return true;
}

struct CportVariable {
  std::string name, label, format, informat;
  int type = 0, width = 0, fwidth = 0, fdecimals = 0, iwidth = 0, idecimals = 0, sort = 0;
  uint32_t number = 0;
  size_t offset = 0;
};

struct CportConstraint {
  std::string name, message, key, references;
  uint32_t type = 0, flags = 0, on_delete = 0, on_update = 0;
  std::vector<uint32_t> variables;
};

// one data set, header is its first record: D901, or T904 if the data set has
// extended attributes. Then a record follows in place of the first blank one
static Rcpp::List cport_data(CportStream &stream, const std::string &header, bool convert) {

  std::string const member = cport_text(header, 12, 32);
  int64_t const k = cport_number(header, 46, 5);
  int64_t const n = cport_number(header, 53, 12);
  int64_t const row_length = cport_number(header, 67, 12);
  std::string second, blank;
  if (!stream.read(second, 80) || !stream.read(blank, 160)) Rcpp::stop("the file is truncated");

  int64_t const label_length = cport_number(second, 17, 3);
  if (header.compare(44, 2, "VC") != 0 || k < 0 || n < 0 || row_length < 0 || label_length < 0 ||
      row_length > stream.limit())
    Rcpp::stop("invalid header of the data set %s", member);
  if (k > stream.limit() / 80 || (row_length > 0 && n > stream.limit() / row_length))
    Rcpp::stop("the file is truncated");
  if (n > INT32_MAX) Rcpp::stop("data sets with more than %d rows are not supported", INT32_MAX);

  std::string label;
  if (label_length > 0 && !stream.read(label, static_cast<size_t>(label_length + 79) / 80 * 80))
    Rcpp::stop("the file is truncated");
  label = cport_text(label, 0, static_cast<size_t>(label_length));

  size_t const nvar = static_cast<size_t>(k);
  std::vector<CportVariable> vars;
  R_xlen_t const rows = static_cast<R_xlen_t>(n);

  Rcpp::List data(static_cast<R_xlen_t>(nvar)), kinds(static_cast<R_xlen_t>(nvar));
  std::vector<double *> numbers(nvar, nullptr);
  std::vector<int *> missing(nvar, nullptr);
  bool allocated = false, utf8 = true, unknown = false, unknown_span = false, unknown_sort = false;
  bool unknown_constraint = false, nodupkey = false, noduprecs = false, unknown_attribute = false;
  std::vector<CportConstraint> constraints;
  // the extended attributes and the variables they belong to, "" for the data set
  std::vector<std::string> attribute_names, attribute_values, attribute_variables;
  int64_t done = 0;
  std::string record, content, buffer, sortseq;
  // the indexes: their names and the numbers of their variables
  std::vector<std::string> index_names;
  std::vector<std::vector<uint32_t>> index_numbers;
  // 2 unique, 4 nomiss
  std::vector<int32_t> index_flags;

  for (;;) {
    if (!stream.read(record, 80)) Rcpp::stop("the file is truncated");
    if (record.compare(0, 11, "End of Data") == 0) break;
    int type = 0;
    if (!cport_span(stream, record, type, content)) Rcpp::stop("unexpected record in the data set %s", member);

    if (type == -1) {
      if (vars.size() >= nvar || content.compare(0, 4, "NAME") != 0) Rcpp::stop("invalid variable description");
      CportVariable v;
      v.fwidth = static_cast<int>(cport_uint(content, 20, 2));
      v.fdecimals = static_cast<int>(cport_uint(content, 22, 2));
      v.iwidth = static_cast<int>(cport_uint(content, 24, 2));
      v.idecimals = static_cast<int>(cport_uint(content, 26, 2));
      v.offset = cport_uint(content, 40, 4);
      uint32_t const width = cport_uint(content, 44, 4);
      size_t const name_length = cport_uint(content, 52, 2);
      size_t const label_bytes = cport_uint(content, 54, 2);
      v.type = static_cast<int>(cport_uint(content, 56, 1));
      uint32_t const sort = cport_uint(content, 57, 1);
      v.sort = static_cast<int>(sort & 0x7F) * ((sort & 0x80) ? -1 : 1);
      v.name = cport_text(content, 72, name_length);
      v.label = cport_text(content, 72 + name_length, label_bytes);
      v.number = cport_uint(content, 72 + name_length + label_bytes, 4);
      // behind the number of the variable, its width and its type follow
      size_t pos = 72 + name_length + label_bytes + 32;
      size_t const format_length = cport_uint(content, pos, 2);
      v.format = cport_text(content, pos + 2, format_length);
      pos += 2 + format_length;
      v.informat = cport_text(content, pos + 2, cport_uint(content, pos, 2));
      if ((v.type != 1 && v.type != 2) || width < 1 || width > 32767 || (v.type == 1 && width > 8) ||
          static_cast<int64_t>(v.offset) + width > row_length)
        Rcpp::stop("invalid variable description");
      v.width = static_cast<int>(width);
      vars.push_back(v);

    } else if (type == 0) {
      if (vars.size() != nvar || done >= n || static_cast<int64_t>(content.size()) != row_length)
        Rcpp::stop("the rows of %s do not match its header", member);
      if (!allocated) {
        for (size_t j = 0; j < nvar; ++j) {
          R_xlen_t const col = static_cast<R_xlen_t>(j);
          if (vars[j].type == 1) {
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
        allocated = true;
      }
      R_xlen_t const row = static_cast<R_xlen_t>(done);
      for (size_t j = 0; j < nvar; ++j) {
        const char *const field = content.data() + vars[j].offset;
        size_t const w = static_cast<size_t>(vars[j].width);
        if (vars[j].type == 1)
          from_ibm(field, w, convert, numbers[j][row], missing[j][row], unknown);
        else
          SET_STRING_ELT(static_cast<SEXP>(data[static_cast<R_xlen_t>(j)]), row, field_char(field, w, utf8, buffer));
      }
      if (++done % 10000 == 0) Rcpp::checkUserInterrupt();

    } else if (type == -3) {
      // blanks or the collating sequence, flags and the sort keys, 0x80 is nodupkey, 0x40 noduprecs
      if (content.size() >= 24) {
        sortseq = cport_text(content, 0, 8);
        uint32_t const flags = cport_uint(content, 8, 4);
        nodupkey = (flags & 0x80) != 0;
        noduprecs = (flags & 0x40) != 0;
        if ((flags & ~0xC0u) != 0x00020002) unknown_sort = true;
      }
    } else if (type == -2) {
      // an index: length of the name (2), name (32), flags (2), number of variables
      // (4), 5 (2), the numbers of the variables (4 each)
      size_t const name_length = cport_uint(content, 0, 2);
      uint32_t const count = cport_uint(content, 36, 4);
      if (name_length > 32 || count > nvar) Rcpp::stop("invalid index of the data set %s", member);
      std::vector<uint32_t> variables;
      for (uint32_t c = 0; c < count; ++c)
        variables.push_back(cport_uint(content, 42 + 4 * static_cast<size_t>(c), 4));
      index_names.push_back(cport_text(content, 2, name_length));
      index_numbers.push_back(variables);
      uint32_t const flags = cport_uint(content, 34, 2);
      if (flags & ~0x16u)
        Rcpp::warning("unknown flags %d of an index of the data set %s", static_cast<int>(flags), member);
      index_flags.push_back(static_cast<int32_t>(flags & 0x6u));
    } else if (type == -6) {
      // an extended attribute: 0x0940 of the data set or 0x0540 of a variable, 2 zero
      // bytes, lengths of name and value (4 each), name, value and for a variable the
      // length of its name (4) and the name. Only character values were seen
      uint32_t const flags = cport_uint(content, 0, 4);
      if (flags != 0x09400000u && flags != 0x05400000u) {
        unknown_attribute = true;
        continue;
      }
      size_t const name_length = cport_uint(content, 4, 4);
      size_t const value_length = cport_uint(content, 8, 4);
      std::string const name = cport_bytes(content, 12, name_length);
      std::string const value = cport_bytes(content, 12 + name_length, value_length);
      std::string variable;
      if (flags == 0x05400000u) {
        size_t const pos = 12 + name_length + value_length;
        variable = cport_bytes(content, pos + 4, cport_uint(content, pos, 4));
        if (variable.empty()) Rcpp::stop("invalid extended attribute of the data set %s", member);
      }
      attribute_names.push_back(name);
      attribute_values.push_back(value);
      attribute_variables.push_back(variable);
    } else if (type == -8) {
      // an integrity constraint: type (4), length of the name (2), name, number of
      // variables (4), flags (4), the numbers of the variables (4 each). A check has
      // a compiled where clause behind its length (4). A foreign key has on delete
      // and on update (4 each), 2 bytes, length (2) and name (32) of the primary key,
      // the libref (8), length (2) and name (32) of the data set referred to and its
      // type (8). A message follows 0xDEADBEEF and its length (4)
      CportConstraint ic;
      ic.type = cport_uint(content, 0, 4);
      size_t const name_length = cport_uint(content, 4, 2);
      ic.name = cport_text(content, 6, name_length);
      size_t pos = 6 + name_length;
      uint32_t const count = cport_uint(content, pos, 4);
      if (count > nvar) Rcpp::stop("invalid integrity constraint of the data set %s", member);
      // 0x81 unique, 0x02 check, 0x04 not null, 0x88 primary key, 0xb0 foreign key,
      // 0x1000 is added for MSGTYPE=USER
      ic.flags = cport_uint(content, pos + 4, 4);
      if (ic.flags & ~0x10BFu)
        Rcpp::warning("unknown flags %d of the integrity constraint %s", static_cast<int>(ic.flags), ic.name);
      pos += 8;
      for (uint32_t c = 0; c < count; ++c)
        ic.variables.push_back(cport_uint(content, pos + 4 * static_cast<size_t>(c), 4));
      pos += 4 * static_cast<size_t>(count);
      if (ic.type == 2) {
        pos += 4 + static_cast<size_t>(cport_uint(content, pos, 4));
      } else if (ic.type == 16) {
        ic.on_delete = cport_uint(content, pos, 4);
        ic.on_update = cport_uint(content, pos + 4, 4);
        ic.key = cport_text(content, pos + 12, cport_uint(content, pos + 10, 2));
        ic.references = cport_text(content, pos + 44, 8) + "." +
          cport_text(content, pos + 54, cport_uint(content, pos + 52, 2));
        pos += 94;
      }
      if (pos + 8 <= content.size() && cport_uint(content, pos, 4) == 0xDEADBEEF)
        ic.message = cport_text(content, pos + 8, cport_uint(content, pos + 4, 4));
      if (ic.type == 1 || ic.type == 2 || ic.type == 4 || ic.type == 8 || ic.type == 16)
        constraints.push_back(ic);
      else
        unknown_constraint = true;
    } else if (type != -7) {
      unknown_span = true;
    }
  }

  if (vars.size() != nvar || done != n) Rcpp::stop("the data set %s is incomplete", member);
  if (!allocated) {
    for (size_t j = 0; j < nvar; ++j) {
      R_xlen_t const col = static_cast<R_xlen_t>(j);
      if (vars[j].type == 1) {
        data[col] = Rcpp::NumericVector(0);
        kinds[col] = Rcpp::IntegerVector(0);
      } else {
        data[col] = Rcpp::CharacterVector(0);
      }
    }
  }
  if (unknown) Rcpp::warning("the file contains unknown kinds of missing values, they are read as NA");
  if (unknown_span) Rcpp::warning("%s contains unknown parts, which are not read", member);
  if (unknown_sort) Rcpp::warning("%s has an unknown kind of sort order", member);
  if (unknown_constraint) Rcpp::warning("%s has an unknown kind of integrity constraint, it is not read", member);
  if (unknown_attribute)
    Rcpp::warning("%s has an unknown kind of extended attribute, it is not read", member);

  // the variables of indexes and constraints by their position, 0 if a number is unknown
  auto positions = [&](const std::vector<uint32_t> &wanted) {
    Rcpp::IntegerVector columns(static_cast<R_xlen_t>(wanted.size()));
    for (size_t c = 0; c < wanted.size(); ++c) {
      for (size_t j = 0; j < vars.size(); ++j) {
        if (vars[j].number == wanted[c]) columns[static_cast<R_xlen_t>(c)] = static_cast<int>(j) + 1;
      }
    }
    return columns;
  };

  // 0 for the data set, NA if there is no such variable. Names ignore the case
  Rcpp::IntegerVector attribute_columns(static_cast<R_xlen_t>(attribute_variables.size()));
  for (size_t i = 0; i < attribute_variables.size(); ++i) {
    std::string const &wanted = attribute_variables[i];
    if (wanted.empty()) continue;
    attribute_columns[static_cast<R_xlen_t>(i)] = NA_INTEGER;
    for (size_t j = 0; j < vars.size(); ++j) {
      if (vars[j].name.size() == wanted.size() &&
          std::equal(wanted.begin(), wanted.end(), vars[j].name.begin(), [](char a, char b) {
            return std::toupper(static_cast<unsigned char>(a)) == std::toupper(static_cast<unsigned char>(b));
          }))
        attribute_columns[static_cast<R_xlen_t>(i)] = static_cast<int>(j) + 1;
    }
  }

  Rcpp::List index_columns(static_cast<R_xlen_t>(index_numbers.size()));
  for (size_t i = 0; i < index_numbers.size(); ++i)
    index_columns[static_cast<R_xlen_t>(i)] = positions(index_numbers[i]);

  std::vector<std::string> names, labels, format, informat;
  std::vector<int> type, width, fwidth, fdecimals, iwidth, idecimals, sort;
  for (CportVariable const &v : vars) {
    names.push_back(v.name);
    labels.push_back(v.label);
    format.push_back(v.format);
    informat.push_back(v.informat);
    type.push_back(v.type);
    width.push_back(v.width);
    fwidth.push_back(v.fwidth);
    fdecimals.push_back(v.fdecimals);
    iwidth.push_back(v.iwidth);
    idecimals.push_back(v.idecimals);
    sort.push_back(v.sort);
  }

  Rcpp::CharacterVector const out_names = xpt_strings(names, utf8);
  Rcpp::CharacterVector const out_labels = xpt_strings(labels, utf8);
  Rcpp::CharacterVector const out_format = xpt_strings(format, utf8);
  Rcpp::CharacterVector const out_informat = xpt_strings(informat, utf8);
  Rcpp::CharacterVector const out_member = xpt_strings({member}, utf8);
  Rcpp::CharacterVector const out_label = xpt_strings({label}, utf8);

  Rcpp::List out = Rcpp::List::create(
    Rcpp::Named("data") = data,
    Rcpp::Named("missing") = kinds,
    Rcpp::Named("names") = out_names,
    Rcpp::Named("labels") = out_labels,
    Rcpp::Named("format") = out_format,
    Rcpp::Named("format_width") = fwidth,
    Rcpp::Named("format_decimals") = fdecimals,
    Rcpp::Named("informat") = out_informat,
    Rcpp::Named("informat_width") = iwidth,
    Rcpp::Named("informat_decimals") = idecimals,
    Rcpp::Named("type") = type,
    Rcpp::Named("width") = width,
    Rcpp::Named("rows") = static_cast<int>(n),
    Rcpp::Named("member") = out_member,
    Rcpp::Named("dataset_label") = out_label,
    Rcpp::Named("filetype") = cport_text(second, 0, 8),
    Rcpp::Named("compression") = cport_text(second, 20, 8),
    // an X follows the encoding of a data set with extended attributes
    Rcpp::Named("encoding") = cport_text(second, 64, header.compare(0, 4, "T904") == 0 ? 4 : 8),
    Rcpp::Named("rowlength") = static_cast<double>(row_length),
    Rcpp::Named("utf8") = utf8
  );
  // a list holds at most 20 elements in create()
  out["sort"] = sort;
  out["nodupkey"] = nodupkey;
  out["noduprecs"] = noduprecs;
  out["sortseq"] = xpt_strings({sortseq}, utf8);
  out["index_names"] = xpt_strings(index_names, utf8);
  out["index_columns"] = index_columns;
  out["attribute_names"] = xpt_strings(attribute_names, utf8);
  out["attribute_values"] = xpt_strings(attribute_values, utf8);
  out["attribute_columns"] = attribute_columns;
  out["index_flags"] = index_flags;

  // the actions of a foreign key: 1 restrict, 2 cascade, 4 set null
  std::vector<std::string> const actions = {"", "restrict", "cascade", "", "set null"};
  Rcpp::List integrity(static_cast<R_xlen_t>(constraints.size()));
  for (size_t i = 0; i < constraints.size(); ++i) {
    CportConstraint const &ic = constraints[i];
    std::string const kind = ic.type == 1 ? "unique" : ic.type == 2 ? "check" : ic.type == 4 ? "not null" :
      ic.type == 8 ? "primary key" : "foreign key";
    Rcpp::List con = Rcpp::List::create(Rcpp::Named("name") = xpt_strings({ic.name}, utf8),
                                        Rcpp::Named("type") = kind,
                                        Rcpp::Named("columns") = positions(ic.variables),
                                        Rcpp::Named("message") = xpt_strings({ic.message}, utf8));
    if (ic.flags & 0x1000) con["msgtype"] = "user";
    if (ic.type == 16) {
      con["key"] = xpt_strings({ic.key}, utf8);
      con["references"] = xpt_strings({ic.references}, utf8);
      uint32_t const codes[2] = {ic.on_delete, ic.on_update};
      const char *const fields[2] = {"on_delete", "on_update"};
      for (size_t a = 0; a < 2; ++a) {
        if (codes[a] < actions.size() && !actions[codes[a]].empty()) {
          con[fields[a]] = actions[codes[a]];
        } else {
          Rcpp::warning("unknown action %d of the integrity constraint %s", static_cast<int>(codes[a]), ic.name);
          con[fields[a]] = Rcpp::CharacterVector::create(NA_STRING);
        }
      }
    }
    integrity[static_cast<R_xlen_t>(i)] = con;
  }
  out["constraints"] = integrity;
  return out;
}

// ._ . .A to .Z
static std::string cport_tag(int kind) {
  if (kind == 27) return "._";
  return kind == 0 ? std::string(".") : std::string(".") + static_cast<char>('A' + kind - 1);
}

static SEXP cport_string(const std::string &s) {
  return Rf_mkCharLenCE(s.data(), static_cast<int>(std::min(s.find('\0'), s.size())), CE_NATIVE);
}

struct CportRange {
  uint32_t flags = 0, index = 0;
  bool numeric = false;
  std::string lo, hi;
};

// a format or informat, as readsas7bcat() returns them
static Rcpp::List cport_format(const std::string &name, bool informat, const std::string &header,
                               const std::vector<std::string> &ranges, const std::vector<std::string> &records,
                               bool &unknown) {

  std::vector<CportRange> keys;
  bool is_chr = !name.empty() && name[0] == '$';
  if (informat) is_chr = false;

  for (std::string const &record : ranges) {
    CportRange r;
    uint32_t const kind = cport_uint(record, 0, 2);
    if (kind == 1) {
      r.numeric = true;
      r.flags = cport_uint(record, 2, 2);
      r.index = cport_uint(record, 4, 4);
      r.lo = cport_bytes(record, 8, 8);
      r.hi = cport_bytes(record, 16, 8);
    } else if (kind == 10) {
      r.index = cport_uint(record, 2, 4);
      r.lo = r.hi = cport_bytes(record, 6, 16);
    } else if (kind == 11) {
      r.flags = cport_uint(record, 2, 2);
      r.index = cport_uint(record, 4, 4);
      r.lo = cport_bytes(record, 8, 16);
      r.hi = cport_bytes(record, 24, 16);
    } else if (kind == 3) {
      r.index = cport_uint(record, 4, 4);
      r.lo = r.hi = cport_bytes(record, 10, cport_uint(record, 2, 2));
    } else if (kind == 4) {
      r.flags = cport_uint(record, 2, 2);
      size_t const lo_length = cport_uint(record, 4, 2);
      r.index = cport_uint(record, 8, 4);
      r.lo = cport_bytes(record, 12, lo_length);
      r.hi = cport_bytes(record, 12 + lo_length, cport_uint(record, 6, 2));
    } else {
      unknown = true;
      return Rcpp::List();
    }
    if (informat && !r.numeric) is_chr = true;
    if (r.index >= records.size()) Rcpp::stop("invalid catalog entry: %s", name);
    keys.push_back(r);
  }
  for (CportRange const &r : keys)
    if (r.numeric == is_chr) Rcpp::stop("invalid catalog entry: %s", name);

  bool picture = false, numeric_values = false;
  for (std::string const &record : records) {
    uint32_t const kind = cport_uint(record, 0, 2);
    if (kind == 12) picture = true;
    else if (kind == 5) numeric_values = true;
    else if (kind != 6 && kind != 7 && kind != 9) {
      unknown = true;
      return Rcpp::List();
    }
  }

  // the labels no range refers to belong to other
  std::vector<uint32_t> index;
  std::vector<bool> used(records.size(), false);
  for (CportRange const &r : keys) {
    index.push_back(r.index);
    used[r.index] = true;
  }
  for (size_t i = 0; i < used.size(); ++i)
    if (!used[i]) index.push_back(static_cast<uint32_t>(i));

  R_xlen_t const n = static_cast<R_xlen_t>(keys.size()), nrow = static_cast<R_xlen_t>(index.size());
  Rcpp::CharacterVector label(nrow, NA_STRING), nested(nrow, NA_STRING), missing(nrow, NA_STRING);
  Rcpp::CharacterVector special(nrow, NA_STRING), prefix(nrow, NA_STRING), fill(nrow, NA_STRING);
  Rcpp::CharacterVector decsep(nrow, NA_STRING), dig3sep(nrow, NA_STRING), datatype(nrow, NA_STRING);
  Rcpp::NumericVector value(nrow, NA_REAL), mult(nrow, NA_REAL);
  Rcpp::LogicalVector start_excl(nrow), end_excl(nrow), other(nrow);

  for (R_xlen_t i = 0; i < nrow; ++i) {
    std::string const &record = records[index[static_cast<size_t>(i)]];
    uint32_t const kind = cport_uint(record, 0, 2);
    other[i] = i >= n;

    if (kind == 9) {
      uint32_t const decimals = cport_uint(record, 2, 2);
      std::string target = cport_text(record, 6, 32) + std::to_string(cport_uint(record, 4, 2)) + ".";
      if (decimals != 255) target += std::to_string(decimals);
      SET_STRING_ELT(nested, i, cport_string(target));
    } else if (kind == 5 || kind == 7) {
      uint32_t const flag = cport_uint(record, 2, 2);
      if (flag == 1 || flag == 2) {
        SET_STRING_ELT(special, i, Rf_mkChar(flag == 1 ? "_same_" : "_error_"));
      } else if (kind == 7) {
        SET_STRING_ELT(label, i, cport_string(cport_bytes(record, 6, cport_uint(record, 4, 2))));
      } else {
        std::string const bytes = cport_bytes(record, 4, 8);
        double number = 0;
        int code = NA_INTEGER;
        from_ibm(bytes.data(), 8, false, number, code, unknown);
        if (code != NA_INTEGER) SET_STRING_ELT(special, i, cport_string(cport_tag(code)));
        else value[i] = number;
      }
    } else if (kind == 12) {
      uint32_t const type = cport_uint(record, 2, 1);
      if (type >= 1 && type <= 3)
        SET_STRING_ELT(datatype, i, Rf_mkChar(type == 1 ? "date" : type == 2 ? "time" : "datetime"));
      SET_STRING_ELT(fill, i, cport_string(cport_bytes(record, 3, 1)));
      SET_STRING_ELT(decsep, i, cport_string(cport_bytes(record, 4, 1)));
      SET_STRING_ELT(dig3sep, i, cport_string(cport_bytes(record, 5, 1)));
      std::string const bytes = cport_bytes(record, 20, 8);
      double number = 0;
      int code = NA_INTEGER;
      from_ibm(bytes.data(), 8, false, number, code, unknown);
      mult[i] = number;
      SET_STRING_ELT(prefix, i, cport_string(cport_bytes(record, 30 + cport_uint(record, 6, 2), cport_uint(record, 8, 2))));
      SET_STRING_ELT(label, i, cport_string(cport_bytes(record, 30, cport_uint(record, 12, 2))));
    } else {
      SET_STRING_ELT(label, i, cport_string(cport_bytes(record, 4, cport_uint(record, 2, 2))));
    }
  }

  Rcpp::RObject start_col, end_col;
  // do any two ranges share a value
  bool overlap = false;

  if (is_chr) {
    Rcpp::CharacterVector start(nrow, NA_STRING), end(nrow, NA_STRING);
    std::vector<std::string> lo(keys.size()), hi(keys.size());
    for (size_t i = 0; i < keys.size(); ++i) {
      R_xlen_t const row = static_cast<R_xlen_t>(i);
      // values are padded with blanks or nul
      lo[i] = keys[i].lo.substr(0, keys[i].lo.find_last_not_of(std::string(" \0", 2)) + 1);
      hi[i] = keys[i].hi.substr(0, keys[i].hi.find_last_not_of(std::string(" \0", 2)) + 1);
      if (!(keys[i].flags & 1)) SET_STRING_ELT(start, row, cport_string(lo[i]));
      if (!(keys[i].flags & 2)) SET_STRING_ELT(end, row, cport_string(hi[i]));
    }
    for (size_t i = 0; i < keys.size() && !overlap; ++i) {
      for (size_t j = 0; j < keys.size() && !overlap; ++j) {
        if (i == j) continue;
        bool const below = (keys[i].flags & 1) || (keys[j].flags & 2) || lo[i] < hi[j] ||
          (lo[i] == hi[j] && !(keys[i].flags & 4) && !(keys[j].flags & 8));
        bool const above = (keys[j].flags & 1) || (keys[i].flags & 2) || lo[j] < hi[i] ||
          (lo[j] == hi[i] && !(keys[j].flags & 4) && !(keys[i].flags & 8));
        overlap = below && above;
      }
      if (i % 256 == 255) Rcpp::checkUserInterrupt();
    }
    start_col = start;
    end_col = end;
  } else {
    Rcpp::NumericVector start(nrow, NA_REAL), end(nrow, NA_REAL);
    std::vector<bool> is_missing(keys.size(), false);
    for (size_t i = 0; i < keys.size(); ++i) {
      R_xlen_t const row = static_cast<R_xlen_t>(i);
      double bound[2] = {NA_REAL, NA_REAL};
      int code[2] = {NA_INTEGER, NA_INTEGER};
      if (!(keys[i].flags & 1)) from_ibm(keys[i].lo.data(), 8, false, bound[0], code[0], unknown);
      if (!(keys[i].flags & 2)) from_ibm(keys[i].hi.data(), 8, false, bound[1], code[1], unknown);
      start[row] = (keys[i].flags & 1) ? R_NegInf : bound[0];
      end[row] = (keys[i].flags & 2) ? R_PosInf : bound[1];
      if (code[0] != NA_INTEGER) {
        is_missing[i] = true;
        std::string text = cport_tag(code[0]);
        if (code[1] != NA_INTEGER && code[1] != code[0]) text += "-" + cport_tag(code[1]);
        SET_STRING_ELT(missing, row, cport_string(text));
      }
    }
    for (size_t i = 0; i < keys.size() && !overlap; ++i) {
      R_xlen_t const a = static_cast<R_xlen_t>(i);
      for (size_t j = 0; j < keys.size() && !overlap; ++j) {
        R_xlen_t const b = static_cast<R_xlen_t>(j);
        if (i == j || is_missing[i] || is_missing[j]) continue;
        bool const below = start[a] < end[b] || (start[a] == end[b] && !(keys[i].flags & 4) && !(keys[j].flags & 8));
        bool const above = start[b] < end[a] || (start[b] == end[a] && !(keys[j].flags & 4) && !(keys[i].flags & 8));
        overlap = below && above;
      }
      if (i % 256 == 255) Rcpp::checkUserInterrupt();
    }
    start_col = start;
    end_col = end;
  }

  for (R_xlen_t i = 0; i < n; ++i) {
    start_excl[i] = (keys[static_cast<size_t>(i)].flags & 4) != 0;
    end_excl[i] = (keys[static_cast<size_t>(i)].flags & 8) != 0;
  }

  double fuzz = NA_REAL;
  if (!is_chr && !informat) {
    std::string const bytes = cport_bytes(header, 42, 8);
    int code = NA_INTEGER;
    from_ibm(bytes.data(), 8, false, fuzz, code, unknown);
  }
  // formats which are not sorted are multilabel if ranges overlap
  bool const sorted = cport_uint(header, 70, 2) != 0;

  Rcpp::List columns = Rcpp::List::create(
    Rcpp::Named("start") = start_col,
    Rcpp::Named("end") = end_col,
    Rcpp::Named("label") = label,
    Rcpp::Named("start_excl") = start_excl,
    Rcpp::Named("end_excl") = end_excl,
    Rcpp::Named("other") = other,
    Rcpp::Named("missing") = missing,
    Rcpp::Named("nested") = nested
  );
  if (informat) {
    if (numeric_values) columns["label"] = value;
    columns["special"] = special;
  }
  if (picture) {
    columns["prefix"] = prefix;
    columns["fill"] = fill;
    columns["mult"] = mult;
    columns["decsep"] = decsep;
    columns["dig3sep"] = dig3sep;
    columns["datatype"] = datatype;
  }

  return Rcpp::List::create(
    Rcpp::Named("data") = columns,
    Rcpp::Named("fuzz") = fuzz,
    Rcpp::Named("multilabel") = !sorted && overlap,
    Rcpp::Named("notsorted") = !sorted && !overlap,
    Rcpp::Named("kind") = informat ? "informat" : picture ? "picture" : "format",
    Rcpp::Named("numeric") = !is_chr,
    Rcpp::Named("round") = picture && (cport_uint(header, 72, 2) & 1) != 0
  );
}

struct CportCatalog {
  std::string name;
  std::vector<std::string> names, other_names, other_types;
  std::vector<Rcpp::List> formats;
};

// one entry of a catalog, first is its first record
static void cport_object(CportStream &stream, const std::string &first, CportCatalog &catalog) {

  std::string name = cport_text(first, 15, 32);
  std::string const type = cport_text(first, 48, 8);
  bool const informat = type == "INFMT" || type == "INFMTC";
  bool const format = informat || type == "FORMAT" || type == "FORMATC";
  if (type == "FORMATC" || type == "INFMTC") name = "$" + name;

  std::string record, content, header;
  std::vector<std::string> ranges, labels;
  if (!stream.read(record, 160)) Rcpp::stop("the file is truncated");
  for (;;) {
    if (!stream.read(record, 80)) Rcpp::stop("the file is truncated");
    if (record.compare(0, 13, "End of Object") == 0) break;
    int span = 0;
    // other entries are skipped, their content is not known
    if (!format) continue;
    if (!cport_span(stream, record, span, content)) Rcpp::stop("unexpected record in the entry %s", name);
    if (span == 3) header = content;
    if (span == 4) ranges.push_back(content);
    if (span == 5) labels.push_back(content);
  }

  if (!format) {
    catalog.other_names.push_back(name);
    catalog.other_types.push_back(type);
    return;
  }
  if (header.empty()) Rcpp::stop("invalid catalog entry: %s", name);
  bool unknown = false;
  Rcpp::List const entry = cport_format(name, informat, header, ranges, labels, unknown);
  if (unknown) {
    Rcpp::warning("skipping %s: it contains unknown records", name);
    return;
  }
  catalog.names.push_back(name);
  catalog.formats.push_back(entry);
}

// the list readsas7bcat() returns
static Rcpp::List cport_catalog(const CportCatalog &catalog) {
  bool utf8 = true;
  Rcpp::List out(static_cast<R_xlen_t>(catalog.formats.size()));
  Rcpp::CharacterVector names(static_cast<R_xlen_t>(catalog.formats.size()));
  for (size_t i = 0; i < catalog.formats.size(); ++i) {
    out[static_cast<R_xlen_t>(i)] = catalog.formats[i];
    SET_STRING_ELT(names, static_cast<R_xlen_t>(i), cport_string(catalog.names[i]));
  }
  out.attr("names") = names;
  out.attr("other_names") = xpt_strings(catalog.other_names, utf8);
  out.attr("other_types") = xpt_strings(catalog.other_types, utf8);
  return out;
}

// [[Rcpp::export]]
Rcpp::List readcport(std::string filePath, bool convert) {

  CportStream stream(filePath);
  std::string record;
  if (!stream.read(record, 80) || record.compare(0, 12, "LIB CONTROL ") != 0)
    Rcpp::stop("not a CPORT file");
  std::string const library = record;

  std::vector<Rcpp::List> sets;
  std::vector<CportCatalog> catalogs;
  // the members of the file in their order, true for catalogs
  std::vector<bool> is_catalog;
  bool catalog = false;

  while (stream.read(record, 80)) {
    if (record.compare(0, 4, "D901") == 0 || record.compare(0, 4, "T904") == 0) {
      sets.push_back(cport_data(stream, record, convert));
      is_catalog.push_back(false);
      catalog = false;
    } else if (record[0] == 'C' && record.compare(44, 2, "OC") == 0) {
      CportCatalog next;
      next.name = cport_text(record, 12, 32);
      catalogs.push_back(next);
      is_catalog.push_back(true);
      catalog = true;
    } else if (catalog && record.compare(0, 15, "OBJECT CONTROL ") == 0) {
      cport_object(stream, record, catalogs.back());
    } else if (record.find_first_not_of(' ') != std::string::npos) {
      Rcpp::stop("unknown content in the file");
    }
    Rcpp::checkUserInterrupt();
  }

  Rcpp::List data(static_cast<R_xlen_t>(sets.size())), formats(static_cast<R_xlen_t>(catalogs.size()));
  for (size_t i = 0; i < sets.size(); ++i) data[static_cast<R_xlen_t>(i)] = sets[i];
  std::vector<std::string> catalog_names;
  for (size_t i = 0; i < catalogs.size(); ++i) {
    formats[static_cast<R_xlen_t>(i)] = cport_catalog(catalogs[i]);
    catalog_names.push_back(catalogs[i].name);
  }
  bool utf8 = true;
  return Rcpp::List::create(
    Rcpp::Named("sets") = data,
    Rcpp::Named("catalogs") = formats,
    Rcpp::Named("catalog_names") = xpt_strings(catalog_names, utf8),
    Rcpp::Named("is_catalog") = is_catalog,
    Rcpp::Named("osname") = cport_text(library, 12, 8),
    Rcpp::Named("sasrel") = cport_text(library, 32, 3)
  );
}

// the compressed form of one record
static void cport_compress(const std::string &record, std::string &out) {
  for (size_t i = 0; i < record.size();) {
    char const c = record[i];
    size_t run = 1;
    if (c == ' ' || c == '\0')
      while (i + run < record.size() && record[i + run] == c) ++run;
    if (run > 2) {
      out += static_cast<char>(cport_escape);
      out += static_cast<char>((c == ' ' ? 0x80u : 0u) | (run - 2));
    } else if (static_cast<uint8_t>(c) == cport_escape) {
      out += c;
      out += '\0';
    } else {
      out.append(run, c);
    }
    i += run;
  }
}

class CportWriter {
public:
  CportWriter(const std::string &path, bool compress_) : file(path, std::ios::binary | std::ios::trunc),
                                                         compress(compress_), written(0) {
    if (!file) Rcpp::stop("could not open the file for writing");
    if (compress) put(cport_banner);
  }

  // content padded with blanks to complete records
  void records(std::string content) {
    content.resize((content.size() + 79) / 80 * 80, ' ');
    if (!compress) {
      put(content);
      return;
    }
    std::string out;
    for (size_t i = 0; i < content.size(); i += 80)
      cport_compress(content.substr(i, 80), out);
    put(out);
  }

  void span(int type, const std::string &content) {
    std::string head(80, ' ');
    std::string const len = std::to_string(content.size());
    size_t const count = (content.size() + 79) / 80;
    auto field = [&](size_t at, const std::string &value) { head.replace(at, value.size(), value); };
    field(0, "SPAN CONTROL ");
    field(13, std::to_string(type));
    field(19, len);
    field(28, std::to_string(count));
    field(37, std::to_string(count > 0 ? content.size() - 80 * (count - 1) : 0));
    field(51, "L");
    field(64 - len.size(), len);
    records(head);
    records(content);
  }

  void finish() {
    if (compress) put(std::string((80 - written % 80) % 80, ' '));
    file.flush();
    if (!file) Rcpp::stop("could not write the file");
  }

private:
  void put(const std::string &bytes) {
    file.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
    written += bytes.size();
  }

  std::ofstream file;
  bool compress;
  size_t written;
};

static void cport_be(std::string &buf, uint64_t value, size_t len) {
  for (size_t i = len; i > 0; --i)
    buf += static_cast<char>((value >> (8 * (i - 1))) & 0xFF);
}

static void cport_ibm(std::string &buf, double value, int kind = 0) {
  uint8_t ibm[8];
  to_ibm(value, kind, ibm);
  buf.append(reinterpret_cast<const char *>(ibm), 8);
}

static std::string cport_padded(std::string s, size_t len) {
  s.resize(len, ' ');
  return s;
}

// a catalog of value formats, prepared as for write_cat()
static void cport_write_catalog(CportWriter &file, const Rcpp::List &member, double created,
                                const std::string &stamp) {

  std::string const catalog = Rcpp::as<std::string>(member["name"]);
  Rcpp::List const formats = member["formats"];

  struct Entry {
    std::string name, header;
    bool is_chr = false;
    size_t lo = 16, hi = 16;
    int width = 1;
    std::vector<std::string> ranges, labels;
  };
  std::vector<Entry> entries;
  // the largest record as SAS keeps it in memory
  size_t largest = 0;

  for (R_xlen_t e = 0; e < formats.size(); ++e) {
    Rcpp::List const fmt(static_cast<SEXP>(formats[e]));
    Entry entry;
    entry.name = Rcpp::as<std::string>(fmt["name"]);
    entry.is_chr = entry.name[0] == '$';

    Rcpp::CharacterVector const label = fmt["label"];
    Rcpp::LogicalVector const nested = fmt["nested"];
    Rcpp::IntegerVector const width = fmt["width"], decimals = fmt["decimals"];
    // sizes of the records in memory, rounded to 8 bytes
    size_t labsum = 0, ransum = 0;
    for (R_xlen_t i = 0; i < label.size(); ++i) {
      std::string const text = Rcpp::as<std::string>(label[i]);
      std::string record;
      if (nested[i]) {
        cport_be(record, 9, 2);
        cport_be(record, static_cast<uint32_t>(decimals[i]), 2);
        cport_be(record, static_cast<uint32_t>(width[i]), 2);
        record += cport_padded(text, 32);
        labsum += 40;
        largest = std::max<size_t>(largest, 40);
      } else {
        cport_be(record, 6, 2);
        cport_be(record, text.size(), 2);
        record += text;
        labsum += (text.size() + 12) / 8 * 8;
        largest = std::max(largest, text.size() + 5);
      }
      entry.labels.push_back(record);
      entry.width = std::max(entry.width, width[i]);
    }

    Rcpp::IntegerVector const index = fmt["index"], flags = fmt["flags"];
    size_t const m = static_cast<size_t>(index.size());
    bool const other = Rcpp::as<bool>(fmt["other"]);
    bool const sorted = !Rcpp::as<bool>(fmt["multilabel"]) && !Rcpp::as<bool>(fmt["notsorted"]);
    double const fuzz = Rcpp::as<double>(fmt["fuzz"]);
    uint32_t code = 4;

    if (entry.is_chr) {
      Rcpp::CharacterVector const lo = fmt["lo"], hi = fmt["hi"];
      std::vector<std::string> lo_key(m), hi_key(m);
      std::vector<bool> single(m);
      bool all_single = true;
      entry.lo = entry.hi = other ? 9 : 1;
      for (size_t i = 0; i < m; ++i) {
        R_xlen_t const k = static_cast<R_xlen_t>(i);
        bool const low = Rcpp::CharacterVector::is_na(lo[k]);
        bool const high = Rcpp::CharacterVector::is_na(hi[k]);
        // blank keys are stored as a single blank, low as nul and high as 0xff
        lo_key[i] = low ? std::string(1, '\0') : Rcpp::as<std::string>(lo[k]);
        hi_key[i] = high ? std::string(1, '\xff') : Rcpp::as<std::string>(hi[k]);
        if (lo_key[i].empty()) lo_key[i] = " ";
        if (hi_key[i].empty()) hi_key[i] = " ";
        entry.lo = std::max(entry.lo, lo_key[i].size());
        entry.hi = std::max(entry.hi, hi_key[i].size());
        single[i] = !low && !high && lo_key[i] == hi_key[i] && !(flags[k] & 12);
        all_single = all_single && single[i];
      }
      bool const long_keys = std::max(entry.lo, entry.hi) > 16;
      bool const variable = long_keys || !sorted;
      code = long_keys ? 14 : all_single ? 2 : 4;

      for (size_t i = 0; i < m; ++i) {
        R_xlen_t const k = static_cast<R_xlen_t>(i);
        uint32_t const idx = static_cast<uint32_t>(index[k]);
        std::string record;
        if (!variable && all_single) {
          cport_be(record, 10, 2);
          cport_be(record, idx, 4);
          record += cport_padded(lo_key[i], 16);
          ransum += 32;
        } else if (!variable) {
          cport_be(record, 11, 2);
          cport_be(record, static_cast<uint32_t>(flags[k]), 2);
          cport_be(record, idx, 4);
          record += cport_padded(lo_key[i], 16) + cport_padded(hi_key[i], 16);
          ransum += 48;
        } else if (single[i]) {
          cport_be(record, 3, 2);
          cport_be(record, lo_key[i].size(), 2);
          cport_be(record, idx, 4);
          cport_be(record, 0, 2);
          record += lo_key[i];
          ransum += (lo_key[i].size() + 30) / 8 * 8;
        } else {
          cport_be(record, 4, 2);
          cport_be(record, static_cast<uint32_t>(flags[k]), 2);
          cport_be(record, lo_key[i].size(), 2);
          cport_be(record, hi_key[i].size(), 2);
          cport_be(record, idx, 4);
          record += lo_key[i] + hi_key[i];
          ransum += (lo_key[i].size() + hi_key[i].size() + 30) / 8 * 8;
        }
        entry.ranges.push_back(record);
      }
    } else {
      Rcpp::NumericVector const lo = fmt["lo"], hi = fmt["hi"];
      Rcpp::IntegerVector const lo_tag = fmt["lo_tag"], hi_tag = fmt["hi_tag"];
      for (size_t i = 0; i < m; ++i) {
        R_xlen_t const k = static_cast<R_xlen_t>(i);
        std::string record;
        cport_be(record, 1, 2);
        cport_be(record, static_cast<uint32_t>(flags[k]), 2);
        cport_be(record, static_cast<uint32_t>(index[k]), 4);
        if (lo_tag[k] != NA_INTEGER) {
          // tags count ._ . .A, the codes of the number format . .A ._
          for (int const tag : {lo_tag[k], hi_tag[k]})
            cport_ibm(record, NA_REAL, tag == 0 ? 27 : tag - 1);
        } else {
          if (flags[k] & 1) record.append(8, '\xff');
          else cport_ibm(record, lo[k]);
          if (flags[k] & 2) record += '\x7f' + std::string(7, '\xff');
          else if (flags[k] & 1 && hi[k] == 0) record.append(8, '\0');
          else cport_ibm(record, hi[k]);
        }
        entry.ranges.push_back(record);
        ransum += 48;
      }
    }

    bool const long_name = entry.name.size() > 8;
    std::string &header = entry.header;
    header = cport_padded(entry.name, 8);
    cport_ibm(header, created);
    cport_be(header, entry.is_chr ? 11 : 1, 2);
    cport_be(header, 1, 2);
    cport_be(header, static_cast<uint32_t>(std::max(40, entry.width)), 2);
    cport_be(header, static_cast<uint32_t>(entry.width), 2);
    cport_be(header, static_cast<uint32_t>(entry.width), 2);
    cport_be(header, m, 4);
    cport_be(header, entry.labels.size(), 4);
    cport_be(header, labsum, 4);
    cport_be(header, ransum, 4);
    if (entry.is_chr) header.append(8, '\0');
    else cport_ibm(header, fuzz);
    cport_be(header, long_name ? 6 : 4, 2);
    header.append(4, '\0');
    cport_be(header, other ? entry.labels.size() : 0, 4);
    header.append(4, '\0');
    cport_be(header, entry.lo, 2);
    cport_be(header, entry.hi, 2);
    cport_be(header, static_cast<uint32_t>(entry.width), 2);
    cport_be(header, sorted, 2);
    cport_be(header, code, 4);
    header += 'A';
    header.resize(113, '\0');
    if (long_name) header += cport_padded(entry.name, 32);
    largest = std::max<size_t>(largest, long_name ? 184 : 152);
    entries.push_back(entry);
  }

  auto field = [](std::string &buf, size_t at, const std::string &value) { buf.replace(at, value.size(), value); };
  std::string head(80, ' ');
  field(head, 0, "C701WORK");
  field(head, 12, catalog);
  field(head, 44, "OC0");
  field(head, 49, std::to_string(entries.size()));
  field(head, 59, "MAX LRECL =" + std::to_string(largest));
  file.records(head);

  auto hex4 = [](size_t value) {
    std::string out;
    for (int shift = 12; shift >= 0; shift -= 4) out += "0123456789ABCDEF"[(value >> shift) & 15];
    return out;
  };

  for (Entry const &entry : entries) {
    std::string first(80, ' ');
    field(first, 0, "OBJECT CONTROL ");
    field(first, 15, entry.is_chr ? entry.name.substr(1) : entry.name);
    field(first, 48, entry.is_chr ? "FORMATC" : "FORMAT");
    first[79] = '1';
    file.records(first);
    std::string second(80, ' ');
    second[0] = '0';
    second[79] = '1';
    file.records(second);
    std::string third(80, ' ');
    third[0] = '0';
    field(third, 13, "4096");
    field(third, 26, "O" + hex4(entry.lo) + hex4(entry.hi) + hex4(static_cast<size_t>(entry.width)) + "0000");
    field(third, 46, stamp);
    field(third, 64, stamp);
    file.records(third);
    file.span(3, entry.header);
    for (std::string const &record : entry.ranges) file.span(4, record);
    for (std::string const &record : entry.labels) file.span(5, record);
    file.records("End of Object");
    Rcpp::checkUserInterrupt();
  }
}

// members: one list per data set or catalog, prepared as for XPORT files
// [[Rcpp::export]]
void writecport(std::string filePath, std::string encoding, bool compress, Rcpp::List members,
                double created, std::string stamp) {

  CportWriter file(filePath, compress);
  std::string library = "LIB CONTROL Linux";
  library.append(3, '\0');
  library += "5.14.0-7 SAS9.4     I";
  file.records(library);

  for (R_xlen_t m = 0; m < members.size(); ++m) {
    Rcpp::List const member(static_cast<SEXP>(members[m]));
    if (member.containsElementNamed("formats")) {
      cport_write_catalog(file, member, created, stamp);
      continue;
    }
    std::string const name = Rcpp::as<std::string>(member["name"]);
    std::string const label = Rcpp::as<std::string>(member["label"]);
    std::string const set_type = Rcpp::as<std::string>(member["type"]);
    int64_t const n = Rcpp::as<int>(member["rows"]);
    Rcpp::List const data = member["data"];
    Rcpp::List const kinds = member["missing"];
    Rcpp::CharacterVector const names = member["names"], labels = member["labels"];
    Rcpp::CharacterVector const format = member["format"], informat = member["informat"];
    Rcpp::IntegerVector const fwidth = member["format_width"], fdecimals = member["format_decimals"];
    Rcpp::IntegerVector const iwidth = member["informat_width"], idecimals = member["informat_decimals"];
    Rcpp::IntegerVector const colwidth = member["colwidth"], sort = member["sort"];

    size_t const nvar = static_cast<size_t>(data.size());
    std::vector<size_t> width(nvar), offset(nvar);
    std::vector<const double *> numbers(nvar, nullptr);
    std::vector<const int *> missing(nvar, nullptr);
    std::vector<SEXP> strings(nvar, R_NilValue);
    uint8_t ibm[8];

    for (size_t j = 0; j < nvar; ++j) {
      R_xlen_t const col = static_cast<R_xlen_t>(j);
      SEXP const x = data[col];
      if (TYPEOF(x) == STRSXP) {
        strings[j] = x;
        width[j] = static_cast<size_t>(colwidth[col]);
        continue;
      }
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

    // as SAS does, numbers come first in the row
    size_t row_length = 0;
    bool has_number = false;
    for (int pass = 0; pass < 2; ++pass) {
      for (size_t j = 0; j < nvar; ++j) {
        if ((strings[j] != R_NilValue) != (pass == 1)) continue;
        offset[j] = row_length;
        row_length += width[j];
        if (pass == 0) has_number = true;
      }
    }
    if (has_number) row_length = (row_length + 7) / 8 * 8;

    std::string header(80, ' ');
    auto field = [](std::string &buf, size_t at, size_t len, const std::string &value) {
      buf.replace(at, std::min(len, value.size()), value, 0, std::min(len, value.size()));
    };
    field(header, 0, 12, "D901WORK");
    field(header, 12, 32, name);
    field(header, 44, 7, "VC" + std::to_string(nvar));
    field(header, 51, 14, "RC" + std::to_string(n));
    field(header, 65, 14, "RL" + std::to_string(row_length));
    header[79] = '1';
    file.records(header);

    std::string second(80, ' ');
    field(second, 0, 8, set_type);
    field(second, 9, 10, "S 0  0  " );
    if (Rcpp::as<bool>(member["has_indexes"])) second[8] = 'I';
    if (Rcpp::as<bool>(member["has_constraints"])) second[10] = 'C';
    field(second, 17, 3, std::to_string(label.size()));
    field(second, 20, 8, "NO");
    second[28] = '0';
    second[40] = '1';
    field(second, 64, 8, encoding);
    second.replace(72, 4, 4, '\0');
    file.records(second);
    file.records(std::string(160, ' '));
    if (!label.empty()) file.records(label);

    file.span(-7, std::string(40, '\0'));

    // length of the name (2), name (32), flags (2), number of variables (4), 5 (2),
    // the numbers of the variables (4 each)
    Rcpp::List const index_columns = member["index_columns"];
    Rcpp::CharacterVector const index_names = member["index_names"];
    Rcpp::IntegerVector const index_flags = member["index_flags"];
    for (R_xlen_t i = 0; i < index_columns.size(); ++i) {
      Rcpp::IntegerVector const columns(static_cast<SEXP>(index_columns[i]));
      std::string index_name = CHAR(STRING_ELT(index_names, i));
      std::string index;
      cport_be(index, index_name.size(), 2);
      index_name.resize(32, '\0');
      index += index_name;
      cport_be(index, static_cast<uint32_t>(index_flags[i]), 2);
      cport_be(index, static_cast<uint64_t>(columns.size()), 4);
      cport_be(index, 5, 2);
      for (int const column : columns) cport_be(index, static_cast<uint32_t>(column), 4);
      file.span(-2, index);
    }
    Rcpp::IntegerVector const indexed = member["indexed"], variable_flags = member["variable_flags"];

    std::vector<int32_t> keys;
    for (size_t j = 0; j < nvar; ++j) {
      R_xlen_t const col = static_cast<R_xlen_t>(j);
      std::string const var_name = CHAR(STRING_ELT(names, col));
      std::string const var_label = CHAR(STRING_ELT(labels, col));
      std::string const var_format = CHAR(STRING_ELT(format, col));
      std::string const var_informat = CHAR(STRING_ELT(informat, col));
      uint32_t const type = strings[j] == R_NilValue ? 1 : 2;
      int const position = std::abs(sort[col]);

      std::string v = "NAME";
      v.append(16, '\0');
      cport_be(v, static_cast<uint32_t>(fwidth[col]), 2);
      cport_be(v, static_cast<uint32_t>(fdecimals[col]), 2);
      cport_be(v, static_cast<uint32_t>(iwidth[col]), 2);
      cport_be(v, static_cast<uint32_t>(idecimals[col]), 2);
      v.append(10, '\0');
      // 0x40 marks names of up to 8 bytes, 0x02 a unique index, 0x01 no missing values
      cport_be(v, (var_name.size() > 8 ? 0x0180u : 0x01C0u) | static_cast<uint32_t>(variable_flags[col]), 2);
      cport_be(v, offset[j], 4);
      cport_be(v, width[j], 4);
      cport_be(v, width[j], 4);
      cport_be(v, var_name.size(), 2);
      cport_be(v, var_label.size(), 2);
      cport_be(v, type, 1);
      cport_be(v, static_cast<uint32_t>(position) | (sort[col] < 0 ? 0x80u : 0u), 1);
      cport_be(v, static_cast<uint32_t>(indexed[col]), 1);
      v.append(12, '\0');
      v += '\x02';
      v += var_name;
      v += var_label;
      cport_be(v, j + 1, 4);
      cport_be(v, fwidth[col] > 0 || type == 1 ? static_cast<uint32_t>(fwidth[col]) : width[j], 2);
      v.append(24, '\0');
      cport_be(v, type, 2);
      cport_be(v, var_format.size(), 2);
      v += var_format;
      cport_be(v, var_informat.size(), 2);
      v += var_informat;
      v.append(6, '\0');
      file.span(-1, v);

      if (position > 0) {
        if (static_cast<size_t>(position) > keys.size()) keys.resize(static_cast<size_t>(position));
        keys[static_cast<size_t>(position) - 1] = static_cast<int32_t>(sort[col] < 0 ? -(col + 1) : col + 1);
      }
    }

    if (keys.empty()) {
      file.span(-3, std::string(20, '\0'));
    } else {
      std::string order(8, ' ');
      uint32_t flags = 0x00020002;
      if (Rcpp::as<bool>(member["nodupkey"])) flags |= 0x80;
      if (Rcpp::as<bool>(member["noduprecs"])) flags |= 0x40;
      cport_be(order, flags, 4);
      cport_be(order, keys.size(), 4);
      for (int32_t const key : keys) cport_be(order, static_cast<uint32_t>(key), 4);
      order.append(4, '\0');
      file.span(-3, order);
    }

    std::vector<bool> too_large(nvar, false), too_small(nvar, false);
    std::string row;
    for (int64_t i = 0; i < n; ++i) {
      R_xlen_t const at = static_cast<R_xlen_t>(i);
      row.assign(row_length, '\0');
      for (size_t j = 0; j < nvar; ++j) {
        if (strings[j] == R_NilValue) {
          int const res = to_ibm(numbers[j][at], missing[j] ? missing[j][at] : 0, ibm);
          if (res < 0) too_large[j] = true;
          if (res > 0) too_small[j] = true;
          std::memcpy(&row[offset[j]], ibm, width[j]);
        } else {
          std::memset(&row[offset[j]], ' ', width[j]);
          SEXP const value = STRING_ELT(strings[j], at);
          if (value != NA_STRING)
            std::memcpy(&row[offset[j]], CHAR(value), std::min(width[j], static_cast<size_t>(Rf_length(value))));
        }
      }
      file.span(0, row);
      if (i % 10000 == 9999) Rcpp::checkUserInterrupt();
    }

    // as in the reader above. A message is stored with a blank behind it. The bytes
    // at the end have no meaning, their number is that of files of SAS
    Rcpp::List const constraints = member["constraints"];
    for (R_xlen_t i = 0; i < constraints.size(); ++i) {
      Rcpp::List const con(static_cast<SEXP>(constraints[i]));
      uint32_t const type = static_cast<uint32_t>(Rcpp::as<int>(con["type"]));
      std::string const con_name = Rcpp::as<std::string>(con["name"]);
      std::string message = Rcpp::as<std::string>(con["message"]);
      Rcpp::IntegerVector const columns = con["columns"];
      std::string span;
      cport_be(span, type, 4);
      cport_be(span, con_name.size(), 2);
      span += con_name;
      cport_be(span, static_cast<uint64_t>(columns.size()), 4);
      cport_be(span, static_cast<uint32_t>(Rcpp::as<int>(con["flags"])), 4);
      for (int const column : columns) cport_be(span, static_cast<uint32_t>(column), 4);
      if (type == 16) {
        std::string key = Rcpp::as<std::string>(con["key"]);
        std::string references = Rcpp::as<std::string>(con["member"]);
        cport_be(span, static_cast<uint32_t>(Rcpp::as<int>(con["on_delete"])), 4);
        cport_be(span, static_cast<uint32_t>(Rcpp::as<int>(con["on_update"])), 4);
        cport_be(span, 0, 2);
        cport_be(span, key.size(), 2);
        key.resize(32, '\0');
        span += key + cport_padded(Rcpp::as<std::string>(con["libref"]), 8);
        cport_be(span, references.size(), 2);
        references.resize(32, '\0');
        span += references + "DATA    ";
      }
      if (!message.empty()) {
        message += ' ';
        cport_be(span, 0xDEADBEEF, 4);
        cport_be(span, message.size(), 4);
        span += message;
      }
      span.append(type == 16 ? 24 : 32, '\0');
      file.span(-8, span);
    }
    file.records("End of Data");

    for (size_t j = 0; j < nvar; ++j) {
      const char *const column = CHAR(STRING_ELT(names, static_cast<R_xlen_t>(j)));
      if (too_large[j]) Rcpp::warning("%s: numbers too large for the format are written as missing", column);
      if (too_small[j]) Rcpp::warning("%s: numbers too close to zero for the format are written as 0", column);
    }
  }

  file.finish();
}
