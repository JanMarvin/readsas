---
title: SAS file formats
header-includes: |
  <style>
  body { max-width: 50em; }
  table { width: 100%; margin: 1em 0; }
  th, td { text-align: left; vertical-align: top; padding: 0.1em 0.6em; border-bottom: 1px solid #ddd; }
  </style>
---

The formats are not published. Everything here was derived from files and is what the
readers and writers of readsas implement. Statements about files written by SAS were
checked on about 1200 data sets written by SAS 9.4 and 57 catalogs, if not said
otherwise. Older releases and other writers deviate in places.


# sas7bdat data sets {#sas7bdat}




## Conventions {#bdat_conventions}


A file is a header followed by pages of equal size. Integers and doubles use the
byte order of the creating platform. Two properties of the header change the
layout:

| Symbol | Meaning                                                                       |
|--------|-------------------------------------------------------------------------------|
| `il`   | integer length: 8 if byte 32 is `'3'` (0x33), else 4                          |
| `a`    | header alignment: 4 if byte 35 is `'3'`, else 0                               |

All offsets are in bytes, start at 0 and are decimal. `x | y` means the offset in
files with `il` = 8 and `il` = 4. Pages and positions on a page count from 1.


## Header {#bdat_header}


Unlisted bytes are 0.

| Offset        | Size | Content                                                               |
|---------------|------|-----------------------------------------------------------------------|
| 12            | 20   | `c2 ea 81 60 b3 14 11 cf bd 92 08 00 09 c7 31 8c 18 1f 10 11`         |
| 32            | 1    | `0x33` if `il` = 8, else `0x22`                                       |
| 33            | 1    | `0x22`, `0x20` for VAX, unknown                                       |
| 35            | 1    | `0x33` if `a` = 4, else `0x32`                                        |
| 36            | 1    | `0x33` or `0x22`, apparently `0x33` for a 64 bit creating machine     |
| 37            | 1    | byte order, 1 little endian, 0 big endian                             |
| 38            | 1    | floating point format: 2 IEEE, 1 IBM mainframe, 4 VAX                 |
| 39            | 1    | platform, `'1'` Unix and others, `'2'` Windows, `'!'` 31 bit z/OS     |
| 40            | 1    | 1 Unix and VMS, 2 z/OS, 4 Windows                                     |
| 50            | 1    | 3, 2 for 32 bit x86 Linux, 0 for VAX                                  |
| 51            | 1    | `0x01` on all platforms, unknown                                      |
| 56            | 20   | since SAS 9 a partial second copy of the platform bytes, see below    |
| 70            | 1    | encoding of names and character data, see SASEncoding() in sas.h      |
| 84            | 8    | `SAS FILE`                                                            |
| 92            | 64   | data set name, blank padded                                           |
| 156           | 8    | `DATA` or `CATALOG`, blank padded                                     |
| 164 + a       | 8    | creation time, double, seconds since 1960-01-01                       |
| 172 + a       | 8    | modification time                                                     |
| 180 + a       | 16   | two values subtracted from the two times above                        |
| 196 + a       | 4    | header size                                                           |
| 200 + a       | 4    | page size                                                             |
| 204 + a       | il   | number of pages                                                       |
| r             | 8    | SAS release, e.g. `9.0401M7`. r = a + (220 \| 216)                    |
| r + 8         | 16   | host                                                                  |
| r + 24        | 16   | operating system version                                              |
| r + 40        | 16   | operating system maker                                                |
| r + 56        | 16   | operating system name                                                 |
| r + 72        | 16   | passwords, see [Passwords](#bdat_password)                                     |
| r + 104       | 4    | page mask                                                             |
| r + 112       | 8    | third time stamp                                                      |


### Second copy of the platform bytes {#bdat_platform}


SAS 8 leaves these bytes 0.

| Byte | Equals                                |
|------|---------------------------------------|
| 57   | byte 33                               |
| 62   | byte 38                               |
| 64   | byte 40                               |
| 65   | byte 35                               |
| 66   | `0x01`, 0 for VAX, unknown            |
| 67   | `0x23` if byte 35 is `0x33`, else `0x22` |
| 68   | byte 36                               |
| 73   | usually `0x20` Unix, `0x10` Windows   |
| 74   | byte 50                               |
| 75   | byte 51                               |

z/OS files store the strings of the header and the data in EBCDIC.


### Passwords {#bdat_password}


Four 32 bit integers. The first is the low half of the creation time. The others
are the first XORed with the hash of the read, write and alter password. The hash
of an empty password is `0x656F4E4C`. Otherwise the password is converted to
upper case EBCDIC and padded with blanks to 8 bytes. Both halves are read as
signed big endian integers and multiplied by 66343 and 58333. The two 32 bit
halves of both products are XORed, the result is byte swapped and XORed with
`0x656F4E4C`. The data is not encrypted.


## Pages {#bdat_page}


| Offset (il 8 \| 4) | Size | Content                                                          |
|--------------------|------|------------------------------------------------------------------|
| 0                  | 4    | page mask XOR page number                                        |
| 16 \| 8            | il   | compressed: number of the first row on the page, 0 for row 1     |
| 24 \| 12           | 4    | free bytes (holds for most data pages, not for all)              |
| 32 \| 16           | 2    | page type                                                        |
| 34 \| 18           | 2    | block count: subheader pointers plus rows                        |
| 36 \| 20           | 2    | number of subheader pointers                                     |
| 40 \| 24           |      | subheader pointers                                               |

| Page type      | Content                                       |
|----------------|-----------------------------------------------|
| 0, 16384       | metadata                                      |
| 128            | compressed metadata                           |
| 256            | data                                          |
| 384            | data with deleted rows                        |
| 512            | mix: metadata followed by rows                |
| 640            | mix with deleted rows                         |
| 1024           | amended metadata                              |
| 0x8000, 0x9000 | observation index, see [Observation index](#bdat_obsindex)     |

Subheaders are stored from the end of the page backwards, pointers from the front.
Rows of a mix page follow the pointers, those written by the writer start at an 8
byte boundary. Rows of a data page start where the pointers would.

On pages with deleted rows a bitmap follows the last row, one bit per row, most
significant bit first.


### Subheader pointers {#bdat_pointer}


| Offset     | Size | Content                                           |
|------------|------|---------------------------------------------------|
| 0          | il   | offset of the subheader on the page               |
| il         | il   | length, 0 if unused                               |
| 2 il       | 1    | compression                                       |
| 2 il + 1   | 1    | type: 1 for variable length metadata and rows of compressed files, else 0 |

The pointer has 3 `il` bytes. The last one of a page is empty with compression 1.

| Compression | Meaning                                                              |
|-------------|----------------------------------------------------------------------|
| 0           | stored as it is                                                      |
| 1           | truncated or closing pointer, to be skipped                          |
| 4           | compressed row                                                       |
| 3           | row updated in place and moved: offset is a page, length a pointer   |
| 2, 6        | moved row (uncompressed, compressed), read through its reference     |
| 5, 9, 13    | deleted rows                                                         |


## Subheaders {#bdat_subheaders}


A subheader starts with a signature of `il` bytes.

| Signature (32 bit) | Subheader                        |
|--------------------|----------------------------------|
| `F7F7F7F7`         | [Row size](#bdat_rowsize)                |
| `F6F6F6F6`         | [Column size](#bdat_colsize)                |
| `FFFFFC00`         | [Column counts](#bdat_counts)                 |
| `FFFFFFFD`         | [Column text](#bdat_text)                   |
| `FFFFFFFF`         | [Column names](#bdat_names)                  |
| `FFFFFFFC`         | [Column attributes](#bdat_attributes)             |
| `FFFFFFFE`         | [Column list](#bdat_list)                   |
| `FFFFFBFE`         | [Format and label](#bdat_format)                 |
| `FFFFFFFA`         | [Index declaration](#bdat_indexdecl)              |

A text reference is three 16 bit integers {text block, offset, length}. Blocks
count from 0, the offset is relative to byte `il` of the text subheader.


## Row size {#bdat_rowsize}


808 \| 480 bytes. First, integers of `il` bytes, here by index (offset = index * il):

| Index  | Content                                                                          |
|--------|----------------------------------------------------------------------------------|
| 1      | minimum feature level needed to open the file, see below                         |
| 2      | update cycle, subheaders + 2 in new files; the same in the index file            |
| 4      | flag bits, see below                                                             |
| 5      | row length                                                                       |
| 6      | number of rows                                                                   |
| 7      | number of deleted rows                                                           |
| 8      | page of the root of the observation index, 0 without                             |
| 9, 10  | number of format subheaders on their first and second page                       |
| 11     | used length of the column list, 2 slots + (22 \| 18), 0 without list             |
| 12     | sum of the column name lengths                                                   |
| 13     | page size                                                                        |
| 15     | row capacity of the mix page, never 0 (access by row number fails)               |
| 16, 17 | -1                                                                               |

Feature level: 205 and 230 (older releases and SAS 8), 240 uncompressed, 305
compressed, 410 format or informat name longer than 8 characters, 651 extended
observation counter, 685 extended attributes. If several apply, the highest is
stored (651 and 685 both over 410; 651 with 685 was not tested). SAS 9.4 refuses
files with 0, 1 or 100.

| Flag bit  | Meaning                                                   |
|-----------|-----------------------------------------------------------|
| 0         | uncompressed                                              |
| 1, 3      | compressed                                                |
| 4, 17     | access of rows by number (`pointobs`)                     |
| 5         | observation index of a compressed file                    |
| 8         | reuse of free space                                       |
| 12, 13    | set in every file, unknown                                |
| 14        | rows were moved by an update                              |
| 20        | rare, unknown                                             |
| 21        | set since SAS 9.1, unknown                                |
| 26        | extended observation counter                              |

Then at fixed offsets:

| Offset (il 8 \| 4) | Size    | Content                                                      |
|--------------------|---------|--------------------------------------------------------------|
| 440 \| 220         | 4       | page mask XOR 1                                              |
| 512 \| 264         | 10 il   | five pairs {page, position}, see below                       |
| 672 \| 344         | 6       | text reference: three zeros and the encoding {0, 8, 4}       |
| 678 \| 350         | 6       | text reference: data set label       |
| 684 \| 356         | 6       | text reference: 8 blanks                                     |
| 690 \| 362         | 6       | text reference: compression name, `SASYZCRL` or `SASYZCR2`   |
| 696 \| 368         | 6       | text reference: 8 blanks                                     |
| 702 \| 374         | 6       | text reference: creating procedure                           |
| 744 \| 416         | 2       | 4, unknown                                                   |
| 746 \| 418         | 2       | 1, unknown. SAS 9.4 aborts on 0                              |
| 776 \| 448         | 4       | number of rows, 0 before SAS 9.3                             |

The pairs are: second subheader, last metadata subheader, first row, last row,
first format subheader (position + 65536 if compressed).

The last fields are relative to the end of the subheader (length L):

| Offset | Size | Content                                                                   |
|--------|------|---------------------------------------------------------------------------|
| L - 60 | 2    | number of text subheaders                                                 |
| L - 58 | 2    | longest column name                                                       |
| L - 56 | 2    | longest label                                                             |
| L - 42 | 2    | rows per data page, 0 if compressed. Other values without data pages      |
| L - 14 | 2    | (1 + n) * 256, n bytes of padding before the rows of the mix page         |

Rows per data page are min(65535, 8 (page size - (40 \| 24)) / (8 row length + 1)).


## Column size {#bdat_colsize}


3 `il` bytes: signature, number of columns, number of indexes.


## Column counts {#bdat_counts}


600 \| 304 bytes.

| Offset | Size | Content                                                             |
|--------|------|---------------------------------------------------------------------|
| il     | 4    | largest length field of the text subheaders                         |
| 2 il   | 4    | number of text, name, attribute and list subheaders                 |
| 3 il   | 2    | 7                                                                   |
| 14 il  | 1    | 12, slots of the directory                                          |
| 14 il + 1 | 1 | 7, slots in use (6 in one file)                                     |
| 14 il + 8 | 60 il | directory                                                       |

A slot is 5 integers of `il` bytes: signature (-4, -3, -1, -2, -5, -6, -7), page
and position (2 bytes used) of the first subheader of this kind, page and position
of the last one.

Pages appended to an existing file, e.g. by creating an index, are of type 0x400:
3 il + 2 holds their number, 6 il the page of the last one and 10 il its free
bytes. The closing pointer of such a page spans the free space.


## Column text {#bdat_text}


| Offset  | Size | Content                                                 |
|---------|------|---------------------------------------------------------|
| il      | 2    | subheader length - il - (12 \| 8)                       |
| il + 8  |      | strings, padded to 4 bytes                              |

The first block starts with three zeros and the encoding, followed by the
compression name (if compressed), 16 blanks, the procedure (`DATASTEP`) and the
data set label. Names, labels, formats and informats follow. The subheader ends
with 12 \| 8 bytes of padding, as do names, attributes and list.


## Column names {#bdat_names}


| Offset  | Size  | Content                                                |
|---------|-------|--------------------------------------------------------|
| il      | 2     | 8 n + 8                                                |
| il + 8  | 8 n   | per column a text reference and 2 zero bytes           |


## Column attributes {#bdat_attributes}


| Offset  | Size        | Content                                           |
|---------|-------------|---------------------------------------------------|
| il      | 2           | n (il + 8) + 8                                    |
| il + 8  | n (il + 8)  | one entry per column                              |

| Entry offset | Size | Content                                                    |
|--------------|------|------------------------------------------------------------|
| 0            | il   | offset in the row                                          |
| il           | 4    | width in bytes                                             |
| il + 4       | 2    | flags                                                      |
| il + 6       | 1    | type, 1 numeric, 2 character                               |

Flags: 1 simple index, 2 part of a composite index, 8 unique index, 1024 name of
up to 8 bytes, 2048 longer name.


## Column list {#bdat_list}


A hash table of the column names. It is absent with a single column. SAS uses it
to look up variables, a wrong table hides columns.

| Offset      | Size    | Content                                                    |
|-------------|---------|------------------------------------------------------------|
| il          | 2       | length - 4 - 2 il                                          |
| il + 2      | 2       | min(free bytes of the page before this subheader, 32764) - (52 \| 32) |
| il + 8      | 2       | length - 12 - 2 il                                         |
| 2 il + 8    | 2       | number of columns                                          |
| 2 il + 10   | 2       | slots, the first prime >= max(columns * 13 / 10, 2)        |
| 2 il + 12   | 2       | 1, unknown                                                 |
| 2 il + 14   | 2       | number of columns                                          |
| 2 il + 22   | 2 slots | signed 16 bit entries: column number, 0 empty              |

The hash is the XOR of the upper case name read as little endian 4 byte words.
With hash h the search starts at h mod slots and advances by
max((h / slots) mod slots, 1). An entry is negative if another name was passed on
to a later slot. The free bytes are page size - page header - position * pointer
size - length of the earlier subheaders of the page.


## Format and label {#bdat_format}


64 \| 52 bytes, one per column.

| Offset                | Size | Content                              |
|-----------------------|------|--------------------------------------|
| 3 il                  | 2    | format width                         |
| 3 il + 2              | 2    | format decimals                      |
| 3 il + 4              | 2    | informat width                       |
| 3 il + 6              | 2    | informat decimals                    |
| L - 24                | 6    | text reference: informat name        |
| L - 18                | 6    | text reference: format name          |
| L - 12                | 6    | text reference: label                |


## Rows {#bdat_rows}


A row holds every column at the offset of its attribute entry. The writer, like
SAS in nearly all files, stores numeric columns first and pads the row to 8 bytes
if there is one.

- Numbers are IEEE doubles. Widths below 8 keep the most significant bytes.
- Missing values are NaNs. In the most significant three bytes: `FFFFFE` is `.`,
  `FFFFF5` is `.I`, `FFFFF1` is `.M`, the other bytes are 0.
- Character values are padded with blanks, a blank value is missing.
- Dates are days since 1960-01-01, datetimes and times seconds. Only the format
  of the column tells them apart from other numbers.

The reader returns `NA` for every missing value, apart from `.I` and `.M` with
`convert`. The writer keeps special missing values if the double still carries
them, which is not the case for data returned by the reader.


## Compressed rows {#bdat_compression}


Every row is a subheader of type 1: compression 4 if it was compressed, else 0 and
the row length. SAS expands a row in place, so the output must not overtake the
unread input.


### SASYZCRL, run length encoding {#bdat_rle}


The upper nibble c of a control byte is the command, the lower one l a parameter.
x is the next byte.

| c    | Output                                                 |
|------|--------------------------------------------------------|
| 0-3  | copy the next 256 ctl + x + 64 bytes, ctl control byte |
| 4    | next byte after x, 256 l + x + 18 times                |
| 6    | blank, 256 l + x + 17 times                            |
| 7    | zero, 256 l + x + 17 times                             |
| 8-B  | copy the next control byte - 127 bytes                 |
| C    | next byte, l + 3 times                                 |
| D    | `@`, l + 2 times                                       |
| E    | blank, l + 2 times                                     |
| F    | zero, l + 2 times                                      |


### SASYZCR2, Ross data compression {#bdat_rdc}


A big endian 16 bit mask precedes 16 items, most significant bit first. A clear
bit is a literal byte, a set bit a command with upper nibble c and lower nibble l.
x and y are the following bytes.

| c    | Output                                                            |
|------|-------------------------------------------------------------------|
| 0    | x, l + 3 times                                                    |
| 1    | y, l + 16 x + 19 times                                            |
| 2    | copy y + 16 bytes from l + 3 + 16 x bytes back                    |
| 3-F  | copy c bytes from l + 3 + 16 x bytes back                         |


## Observation index {#bdat_obsindex}


SAS needs it to access rows of compressed files by number. Reading does not use
it. A leaf page holds entries of 8 + `il` + 2 bytes {last row number (8 bytes, big
endian), page, pointer position} for every page with rows, stored backwards from
min(page size, 32767). With more than one leaf a root page precedes them with
entries {last row number, leaf page}, the last number being all ones, and 16 bit
entry offsets at 48 \| 28. Leaf type is 0x9000 for the last leaf, else 0x8000, and
the leaf stores the number of the next one at 16 \| 8.

Page header of index pages, with p = (32 \| 16): p - 2 il next leaf, p - il 1,
p type, p + 2 pages in the file, p + 4 entries, p + 6 free bytes, p + 8 tree depth
(root only). obs_index() in writesas.cpp is the complete description.


## Index declaration {#bdat_indexdecl}


One per index of the [index file](#sas7bndx), the last index first.

| Offset          | Size       | Content                                          |
|-----------------|------------|--------------------------------------------------|
| il              | 4          | number of the index, from 1                      |
| 2 il            | 6          | text reference of the name, zeros if simple      |
| 2 il + 6        | 2          | flags: 0x10, 0x12 unique                         |
| 2 il + 10       | 2          | 5 (0 in two files)                               |
| 2 il + 12       | 2          | number of columns                                |
| 2 il + 14       | 2 each     | columns, from 1, followed by `il` + 4 zeros      |

Names of composite indexes are in a further text block, in which SAS manages the
space: {length, free bytes, used bytes, 0}, the names padded to 4 bytes and the
free area {1, 0, free bytes}.


## Unknown {#bdat_unknown}


Constant in all files checked, so the meaning could not be derived: header bytes
33, 51 and 66 (only 32 bit VAX differs, at 33 and 66), row size 744 \| 416 and
746 \| 418, column list 2 il + 12. Row size flags 12, 13, 20 and 21 and integer 2
are only partly understood. SAS leaves stray memory in unused bytes, e.g. in text subheaders, so
two files with equal content differ.

# sas7bcat catalogs {#sas7bcat}




## File {#bcat_file}


A catalog has the [header of a data set](#bdat_header) with three differences:
byte 15 is `0x63` instead of `0x60`, byte 70 is 0 (the encoding is not recorded)
and the file type at 156 is `CATALOG`. The pages that follow are not those of a
data set: a catalog is a container of named entries with a directory tree. Every
page starts with the page mask XOR the page number.

Catalogs of 32 bit Windows (`il` = 4, `a` = 0), 64 bit Windows (`il` = 4, `a` = 4)
and 64 bit Linux (`il` = 8) are known. The reader rejects big endian ones, none
was available. Below `p` is the pointer size `il`.

| Page | Content in files of the writer     |
|------|------------------------------------|
| 1    | root of the directory              |
| 2    | control record and entry records   |
| 3    | page bitmap                        |


## Directory {#bcat_directory}


Page header (32 \| 16 bytes): at +4 (16 bit) the number of records, at +8 the tree
level.

On a leaf (level 0) records of 48 + p bytes are stored backwards from the end of
the page:

| Offset     | Size | Content                                  |
|------------|------|------------------------------------------|
| 0          | 8    | entry type                               |
| 8          | 32   | name, without `$`                        |
| 40         | p    | page of the XLSR record                  |
| 40 + p     | 2    | offset of the XLSR record                |

Above level 0 the page holds 16 bit offsets of records ending in the page number
of a child.

Value and picture formats have the types `FORMAT` and `FORMATC`, informats
`INFMT` and `INFMTC`. The `C` marks names which start with `$`. `SYSRESR` is
internal. Other types (e.g. `SCL`, `SLIST`, `MACRO`, `FRAME`) are only listed by
the reader.


## XLSR and XLCH records {#bcat_xlsr}


An XLSR record belongs to one entry: `XLSR`, at `p` the page and at 2 `p` the
offset of the first data block. Further fields hold time stamps, number and size
of the records and the key widths as text `O<start><end><label>0000`.

The XLCH record on page 2 holds page size, page count, the position of the next
free XLSR record and the number of entries.


## Data blocks {#bcat_blocks}


An entry is a chain of blocks. A block header of 32 \| 16 bytes holds next page
(p bytes), next offset (2), data length (2), and, aligned, the same for the block
itself with its size. Page 0 ends the chain. The writer places blocks in slots of
a half, quarter and so on of 4064 \| 4080 bytes.


## Records of a format {#bcat_records}


The concatenated blocks are records {16 bit type, 32 bit length, data}.

| Type | Content                       |
|------|-------------------------------|
| 3    | header of the format          |
| 4    | one range                     |
| 5    | one label                     |


### Header record {#bcat_header}


Offsets for 64 bit Linux / 64 bit Windows / 32 bit Windows:

| Content                              | Offset            |
|--------------------------------------|-------------------|
| number of ranges                     | 40 / 36 / 32      |
| number of labels                     | 48 / 40 / 36      |
| fuzz, double                         | 56 / 48 / 40      |
| has `low`, has `high`, name kind     | 64 / 56 / 48      |
| index of the label of `other`        | 72 / 64 / 56      |
| summed length of the label records   | 80 / 68 / 60      |
| summed length of the range records   | 88 / 72 / 64      |
| key widths of start and end          | 112 / 92 / 76     |
| default width, not multilabel        | 116 / 96 / 80     |
| range kind, variable length          | 121 / 101 / 85    |
| flags, 16 multilabel, 8 nested, 1 round | 128 / 104 / 88 |


### Label records {#bcat_labels}


The first byte is the kind of the record:

| Kind | Record                                                                          |
|------|---------------------------------------------------------------------------------|
| 5    | value of a numeric informat: flag byte, double                                  |
| 6    | text: 0, length (16 bit), text and a zero byte                                  |
| 7    | value of a character informat: flag byte, length (16 bit), text and a zero byte |
| 9    | nested format: decimals (`0xff` none), width (16 bit), 4 zeros, 32 byte name    |
| 12   | picture                                                                         |

The flag byte of informat values is 1 for `_same_` and 2 for `_error_`. Missing
values are NaN, where byte 5 of the double is `0xff` for `._`, `0xfe` for `.` and
`0xfd` downwards for `.A` to `.Z`.

A picture record has a flag byte (0, 1 date, 2 time, 3 datetime) and:

| Offset | Size | Content                                  |
|--------|------|------------------------------------------|
| 2      | 1    | fill character                           |
| 3      | 1    | decimal separator                        |
| 4      | 1    | digit group separator                    |
| 6      | 2    | start of the prefix in the text          |
| 8      | 2    | length of the prefix                     |
| 10     | 2    | length of the text                       |
| 12     | 2    | length of the template                   |
| 14     | 2    | digit selectors                          |
| 20     | 8    | multiplier, double                       |
| 28     | 1    | 1 for `noedit` and date directives       |
| 29     |      | template, followed by the prefix         |


### Range records {#bcat_ranges}


Byte 0 is the kind, byte 1 holds flags: 1 start is `low`, 2 end is `high`, 4 start
excluded, 8 end excluded. g is 0 for 32 bit Windows, else 4.

Numeric ranges: label index at 4 + g, then at 8 + 2 g start and end, each 8 bytes.
They are stored big endian in a sortable form: the sign bit of non negative values
is set, negative values are inverted. Two further values widen the range by the
fuzz. Missing values are `00 00 tag ff ff ff ff ff`, where tag is 0 to 27 (Linux)
or the character `_`, `.`, `A` to `Z` (Windows).

Character ranges:

| Kind bits | Layout                                                              |
|-----------|---------------------------------------------------------------------|
| 8 set     | 16 byte keys at 8 + 2 g and 32                                      |
| 2 set     | one key, length at 2, key at 9 + 2 g                                |
| else      | start length at 2, end length at 4, keys from 16                    |

For 32 bit Windows only kinds 3 and 10 are read. Labels no range refers to belong
to `other`. Informats use the same records, their keys are the input: numeric for
kind 1, else character, even if the name has no `$`.

# sas7bndx index files {#sas7bndx}


As written by SAS on 64 bit Linux, other layouts are not understood. The indexes
are declared in the data set, see [Index declaration](#bdat_indexdecl). Integers are little endian
unless noted.


## Header {#ndx_header}


8192 bytes, laid out like the [Header](#bdat_header) of the data set: byte 15 of the
magic number is 0x65, the file type `INDEX`, followed by the own header size, page
size (31744) and number of pages. Times, password hashes and page mask are present
as well.

Pages are numbered from 1 and start with page mask ^ number.


## Directory (page 1) {#ndx_directory}


| Offset | Size | Content                                              |
|--------|------|------------------------------------------------------|
| 8      | 8    | 1                                                    |
| 24     | 8    | free bytes                                           |
| 32     | 8    | used bytes                                           |
| 56     | 8    | number of descriptors                                |
| 72, 80, 112 | 8 | page size                                          |
| 88     | 8    | update cycle of the data set, SAS rejects others     |
| 96     | 8    | number of indexes                                    |
| 176    | 8    | {number of indexes (2), 1 (2), 230 (4)}              |

From 184 a descriptor per index:

| Offset | Size         | Content                                              |
|--------|--------------|------------------------------------------------------|
| 0      | 8            | number of distinct keys                              |
| 8      | 8            | rows with only missing values                        |
| 32     | 8            | 16 bit integers 0, 0x50, 0x28, 0x10                  |
| 40     | 8            | bytes of the centiles                                |
| 56     | 8            | depth of the tree, 0 if the root is a leaf           |
| 64     | 8            | number of the index                                  |
| 72     | 8            | root page                                            |
| 96     | 14           | 16 bit integers 5, type (1 numeric, 2 character, 3 composite), 2 if unique, key length, 12, columns, 21 |
| 120    | 8 per column | column from 1 (2), width (2), type (4)               |
| then   | 21 keys      | centiles                                             |

Centile c = 0, ..., 20 is the key of entry max(round(c n / 20) - 1, 0) of n sorted
entries, halves rounded to even.


## Keys {#ndx_keys}


The values of the columns one after another. Characters are padded with spaces.
Numbers are big endian doubles with the sign bit flipped if positive and all bits
flipped if negative, so that keys compare as bytes. Missing values sort first.


## Tree pages {#ndx_pages}


| Offset | Size    | Content                                                   |
|--------|---------|-----------------------------------------------------------|
| 16     | 8       | next page of the same level, 0 for the last               |
| 24     | 8       | number of the index                                       |
| 32     | 2       | 0x1000 last page, 0x4000 list continues, 0x2000 its end   |
| 34     | 2       | 2 in new files                                            |
| 36     | 2       | entries                                                   |
| 38     | 2       | free bytes                                                |
| 40     | 8       | level, 0 for leaves                                       |
| 48     | 2 each  | offsets of the entries in key order                       |

Entries are stored back to front from the end of the page. A leaf entry is the
key and a record reference of 12 bytes: page of the data set (8 bytes, big
endian), record (2 bytes, big endian), 2 bytes of flags. With several references
the bit 0x8000 of the offset is set and their number (2 bytes) follows the key.
Leaves of unique indexes have no offsets. The record is the position of the
pointer for compressed rows, else the number of pointers of the page plus the
position of the row.

A list too long for a page has pages of its own, each with the key. Only the
first one is referred to by the level above.

An inner entry is a separator and the child page (8 bytes). The separator is the
shortest start of the first key of the following page which is larger than the
keys of the child, the whole key for a long list and 0xFF bytes for the last
child. The entry of an inner page in the level above is its last separator.


## Not covered {#ndx_unknown}


Directories larger than a page (keys of several thousand bytes), layouts of
Windows and 32 bit files.
