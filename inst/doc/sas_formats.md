---
title: SAS file formats
header-includes: |
  <style>
  body { max-width: 50em; }
  table { width: 100%; margin: 1em 0; }
  th, td { text-align: left; vertical-align: top; padding: 0.1em 0.6em; border-bottom: 1px solid #ddd; }
  </style>
---

Except for [XPORT transport files](#xpt) the formats are not published. Everything on
them was derived from files and is what the
readers and writers of readsas implement. Statements about files written by SAS were
checked on about 1200 data sets written by SAS 9.4 and 57 catalogs, if not said
otherwise. Older releases and other writers deviate in places.

The description is meant to be complete: a reader and a writer can be built from it
alone. Where SAS files vary or the meaning of a value is unknown, "the writer writes"
gives the value used by readsas. Current SAS releases read files written this way, some
older releases do not.


# sas7bdat data sets {#sas7bdat}




## Conventions {#bdat_conventions}


A file is a header followed by pages of equal size. Integers and doubles use the
byte order of the creating platform, given by byte 37 of the header, except for the
passwords of the header. Hex values such as `FFFFFFFD` are values, byte sequences are
written with spaces, `c2 ea 81 60`. Two properties of the header change the layout:

| Symbol | Meaning                                                                       |
|--------|-------------------------------------------------------------------------------|
| `il`   | integer length: 8 if byte 32 is `'3'` (0x33), else 4                          |
| `a`    | header alignment: 4 if byte 35 is `'3'`, else 0                               |

All offsets are in bytes, start at 0 and are decimal. `x | y` means the offset in
files with `il` = 8 and `il` = 4. Pages and positions on a page count from 1.

A size of `il` means an integer of `il` bytes. Sizes matter in big endian files: in a
little endian file a small value reads the same from a field of 2, 4 or 8 bytes, in a
big endian file it sits in the last bytes of the field. Numeric values shorter than
8 bytes keep the most significant bytes of the double: the first bytes in a big
endian file, in a little endian file the ones that come last in an 8 byte double.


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
| 47            | 1    | a class of multibyte encoding, see below                              |
| 50            | 1    | 3, 2 for 32 bit x86 Linux, 0 for VAX                                  |
| 51            | 1    | `0x01` on all platforms, unknown                                      |
| 56            | 20   | since SAS 9 a partial second copy of the platform bytes, see below    |
| 70            | 1    | encoding of names and character data, see [Encodings](#bdat_encodings) |
| 71            | 1    | the value of byte 47                                                  |
| 84            | 8    | `SAS FILE`                                                            |
| 92            | 64   | data set name, blank padded                                           |
| 156           | 8    | `DATA` or `CATALOG`, blank padded                                     |
| 164 + a       | 8    | creation time, local time, double, seconds since 1960-01-01           |
| 172 + a       | 8    | modification time, local time                                         |
| 180 + a       | 16   | two doubles, the offsets of the two times from UTC in seconds         |
| 196 + a       | 4    | header size, the offset of page 1                                     |
| 200 + a       | 4    | page size                                                             |
| 204 + a       | il   | number of pages                                                       |
| 204 + a + il  | 4    | 1 if written through CEDA (other representation or encoding), else 0  |
| r             | 8    | SAS release, e.g. `9.0401M7`. r = a + (220 \| 216)                    |
| r + 8         | 16   | host                                                                  |
| r + 24        | 16   | operating system version                                              |
| r + 40        | 16   | operating system maker                                                |
| r + 56        | 16   | operating system name                                                 |
| r + 72        | 16   | passwords, see [Passwords](#bdat_password)                                     |
| r + 92        | 4    | 1 in files written by SAS Explorer, else 0                            |
| r + 104       | 4    | page mask, see [Pages](#bdat_page)                                    |
| r + 108       | 4    | 1 in files with integrity constraints, else 0                         |
| r + 112       | 8    | creation time, local time                                             |

Page `p` starts at header size + (p - 1) page size. The strings of the header (release,
host, operating system) are padded with zeros. The writer writes header size 65536 and
page size 65536 for `il` = 8 and for 64 bit Windows, 1024 and 8192 for other files
with `il` = 4. Page sizes from 1024 to
1048576 bytes are accepted; a page has to hold at least one row and two pointers, for
longer rows the writer takes the next multiple of 1024 that does. The
writer writes release `9.0401M7`, host `Linux`, an empty version and maker and the
name `x86_64`; for Windows the host `X64_10PRO` or `W32_7PRO` and an empty name.

Bytes 12 to 27 have the layout of a time based UUID (version 1, RFC 4122): read as
`c2ea8160-b314-11cf-bd92-080009c7318c`, the version digit is 1 and the variant bits
are those of RFC 4122. If it is one, it was created on 1996-05-21 at 14:26:36 UTC
(60-bit count of 100 ns since 1582-10-15) on a machine whose network address starts
with `08 00 09`, a range assigned to Hewlett Packard. The last byte of the time
differs by the kind of file: `0x60` data set, `0x63` catalog, `0x65` index, `0x70`
sequential data set, `0x73` sequential catalog. These are 0.3 to 1.9 microseconds
apart, as if the numbers were created one after another. The 16 bytes are the same
in big and little endian files. Bytes 0 to 11 are 0, bytes 28 to 31 are
`18 1f 10 11`. Some files have zeros instead of bytes 12 to 27, so the reader does not
require them. Some other writers leave byte 38 0, only 1 and 4 stand for another
floating point format.

Byte 47 has the same value as byte 71 in all files seen, and is non-zero only in
files of SAS 9.4 and later. Its values group the multibyte encodings: 7 IBM1381 and
IBM949, 10 EUC-TW and EUC-JP, 12 ISO-2022, 16 the PC and Windows encodings of
Chinese, Japanese and Korean, EUC-CN and EUC-KR, 20 UTF-8 and GB18030. Single byte
encodings have 0, or 20 in files written through CEDA, presumably from a UTF-8
session. Whether it describes the session or the data is not known, the reader
ignores it.

Bytes 32 to 51 read as a description of the writing machine, with sizes and
alignments as log2 in nibbles (2 for 4 bytes, 3 for 8 bytes). This is consistent with
all files seen, but not confirmed: byte 32 the size of a C `long` (4 bytes on 64 bit
Windows, which is why its files have `il` = 4), 33 the sizes of `int` and `float`, 35
the alignment, 36 the size of a pointer, 50 the alignment of a `double` in a struct
(2 for 32 bit x86 Linux, 3 for 32 bit Windows, 0 for VAX), 51 the size of a `short`.

Bytes 32 to 83 as the writer writes them, the second value for `il` = 4:

| Bytes   | Values                                                    |
|---------|-----------------------------------------------------------|
| 32 - 39 | `33 22 00 33 33 01 02 31` \| `22 22 00 32 22 01 02 31`    |
| 40 - 47 | `01 00 00 00 00 00 00 14`, also for other encodings       |
| 48 - 55 | `00 00 03 01 18 1f 10 11` \| `00 00 02 01 18 1f 10 11`    |
| 56 - 63 | the values of 32 - 39                                     |
| 64 - 71 | `01 33 01 23 33 00 e 14` \| `01 32 01 22 22 00 e 14`, e the encoding |
| 72 - 75 | `00 20 03 01` \| `00 20 02 01`                            |
| 76 - 83 | 0                                                         |

Subtracting the offsets from the times gives UTC. Sessions in UTC write offsets of 0,
others for example 7200 (Central European summer time) or -14400 (US Eastern summer
time). The writer writes the times in UTC with offsets of 0.

Data sets of 64 bit Windows have `il` = 4 but `a` = 4: bytes 32 - 39 are
`22 22 00 33 33 01 02 32`, 64 - 68 `04 33 01 23 33`. Their pages are the same as those
of 32 bit files. For Windows, 32 bit and 64 bit, the writer also writes 4 at bytes 40
and 64, 16 at byte 73, `'2'` at bytes 39 and 63 and 3 at bytes 50 and 74, as SAS writes
them with `OUTREP=`.

Big endian files have 0 at bytes 37 and 61. Like SAS, the writer aligns the header
of 32 bit big endian files to 8 bytes (`a` = 4): bytes 32 - 39 are
`22 22 00 33 22 00 02 31`, 64 - 68 `01 33 01 23 22`, 73 is 0, 50 and 74 are 3.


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
| 73   | `0x20` Unix, `0x10` Windows, see below |
| 74   | byte 50                               |
| 75   | byte 51                               |

Byte 73 is `0x21` in the files seen of SAS 9.1 on 64 bit SunOS (`sun4u`). Files of
SAS 9.1 on 32 bit Linux and files of later releases on SunOS (`sun4v`) have `0x20`.

z/OS files store the strings of the header and the data in EBCDIC.


### Passwords {#bdat_password}


16 bytes: the salt, followed by the read, write and alter password, 4 bytes each.
A password is stored as the salt XORed byte by byte with its hash, a 32 bit integer
stored little endian in every file. The salt is the low half of the creation time.
In little endian files these are the first four bytes of the double. In big endian
files they are the last four, written as they are by SAS on big endian platforms and
reversed by SAS with `OUTREP=` and by the writer. SAS accepts both.

No password has the hash `0x656F4E4C` (the bytes `4c 4e 6f 65`, `LNoe`). A password
has 1 to 8 characters of `A`-`Z`, `0`-`9` and `_`. It is converted to upper case
EBCDIC (`A`-`I` `C1`-`C9`, `J`-`R` `D1`-`D9`, `S`-`Z` `E2`-`E9`, `0`-`9` `F0`-`F9`,
`_` `6D`) and padded with blanks (`40`) to 8 bytes. Bytes 0-3 and 4-7 are read as
signed big endian 32 bit integers and multiplied, as 64 bit integers, by 66343 and
58333. The low and the high 32 bits of both products are XORed into one 32 bit
value, its four bytes are reversed and the result is XORed with `0x656F4E4C`. The
data is not encrypted.


## Pages {#bdat_page}


| Offset (il 8 \| 4) | Size | Content                                                          |
|--------------------|------|------------------------------------------------------------------|
| 0                  | 4    | page mask XOR page number                                        |
| 16 \| 8            | il   | compressed: number of the first row on the page, 0 for row 1     |
| 24 \| 12           | il   | free bytes (holds for most data pages, not for all)              |
| 32 \| 16           | 2    | page type                                                        |
| 34 \| 18           | 2    | block count: subheader pointers plus rows                        |
| 36 \| 20           | 2    | number of subheader pointers                                     |
| 40 \| 24           |      | subheader pointers                                               |

The other bytes of the page header are 0. The page mask is the value at r + 104 of the
header. Readers do not need it. The writer uses `0x7F85EBA0` in every data set.

The free bytes of a page are the page size less the page header, the pointers, the
padding before the rows of a mix page, the rows, ceil(capacity / 8) bytes for the bitmap
if the page holds rows, and the subheaders of the page. The capacity is the number of
rows a data page holds (row size L - 42), on a mix page the one of the mix page (row
size index 15).

| Page type      | Content                                       |
|----------------|-----------------------------------------------|
| 0              | metadata                                      |
| 16384          | metadata, seen in files with reuse of free space |
| 128            | compressed metadata with deleted rows         |
| 256            | data                                          |
| 384            | data with deleted rows                        |
| 512            | mix: metadata followed by rows                |
| 640            | mix with deleted rows                         |
| 1024           | amended metadata                              |
| 0x8000, 0x9000 | observation index, see [Observation index](#bdat_obsindex)     |

128 is added to the type of a page with deleted rows (128, 384, 640).

Pointers are stored from the front, the subheaders from the end of the page backwards:
the subheader of the first pointer ends at the end of the page, the next one ends
where it starts, and so on.

Rows of an uncompressed file are stored after the pointers of a page. On data pages
(no pointers) they start at 40 \| 24. On a mix page they follow the pointers after a
padding of n bytes, given by the row size subheader at L - 13 as 1 + n; the
writer pads to the next multiple of 8 of the page offset, n being 0 if no rows are on
the page, which then has type 0. The number of rows on a
page is block count - number of pointers. Rows are numbered from 1 through the pages
in file order.

A data page holds min(65535, floor(8 (page size - (40 \| 24)) / (8 row length + 1)))
rows; one bit per row is kept free for the bitmap of deleted rows. The mix page of the
writer holds as many rows as fit the same way between the padded end of the pointers
and the start of the subheaders, at most 65535 - pointers.

On pages of type 384 and 640 the bitmap of deleted rows has ceil(rows / 8) bytes,
one bit per row, the first row in the most significant bit of the first byte. A set
bit marks a deleted row. The bitmap starts at

    page start + (40 | 24) + value at 24 | 12 + pad + pointers * 3 il + rows * row length

with pad = ((40 \| 24) + 8 + pointers * 3 il) mod 8.

Pages of other types hold no rows or metadata for a reader and are skipped.

In compressed files every row is a subheader, see [Compressed rows](#bdat_compression),
and the pointers of all page types listed above, other than the observation index, are
read. Compressed files have no bitmap, deleted rows are marked by the compression of
their pointer, also on pages of type 128 and 640. The writer writes no data pages: the
rows follow the metadata on the same page and fill further pages of type 0.

The writer writes the pages in this order: metadata pages (subheaders in the order row
size, column size, column counts, text, names, attributes, list, format and label, in
compressed files followed by the rows), the last one being a mix page if rows fit, data
pages, the [observation index](#bdat_obsindex) of compressed files, and the amended page
with the [index declarations](#bdat_indexdecl). A page holds at most 65534 subheaders.
The writer puts subheaders on a page in their order as long as the page header, one
pointer each, one closing pointer and the subheaders fit; in compressed files all these
pages have type 0. A subheader is at most min(32676, page size - page header - 2
pointers) bytes long.


### Subheader pointers {#bdat_pointer}


| Offset     | Size | Content                                           |
|------------|------|---------------------------------------------------|
| 0          | il   | offset of the subheader on the page               |
| il         | il   | length, 0 if unused                               |
| 2 il       | 1    | compression                                       |
| 2 il + 1   | 1    | type: 1 for variable length metadata and rows of compressed files, else 0 |

The pointer has 3 `il` bytes, the bytes after the type are 0. Every metadata page of
the writer ends with a closing pointer: offset where the last subheader starts,
length 0, compression 1, type 0. The writer writes type 1 for text, names,
attributes and list, 0 for the other metadata, and 1 for every subheader of a
compressed file.

| Compression | Meaning                                                              |
|-------------|----------------------------------------------------------------------|
| 0           | stored as it is                                                      |
| 1           | truncated or closing pointer, to be skipped                          |
| 4           | compressed row                                                       |
| 3           | row updated in place and moved: offset is a page, length a pointer   |
| 2, 6        | moved row (uncompressed, compressed), read through its reference     |
| 5, 9, 13    | deleted rows                                                         |

In a compressed file a subheader is a row if its compression is 4, or if its
compression is 0, its type 1, its length the row length and its first `il` bytes are
no known signature. Rows are read in the order of the pointers.

A pointer with compression 3 refers to a row stored elsewhere: its offset is the
number of a page, its length the number (from 1) of a pointer on that page. That
pointer has compression 2 (the row as it is, length = row length) or 6 (compressed),
its offset is relative to its page. Pointers with compression 2 and 6 are only read
through such a reference, at their own place they are skipped like deleted rows.


## Subheaders {#bdat_subheaders}


A subheader starts with a signature of `il` bytes. Subheaders with other signatures
are skipped.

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
| `FFFFFFFB`         | [Integrity constraint](#bdat_ic)                       |

With `il` = 8 the signatures starting with `FFFF` are 64 bit integers with the high
half `FFFFFFFF`. Row size and column size are the bytes `f7 f7 f7 f7` and
`f6 f6 f6 f6` in either byte order. With `il` = 8 four bytes follow, 0 or in big endian
files of SAS also `ff ff fb fe`; the writer writes 0. The reader accepts the
signature in either half of the 64 bit integer: in the low half with a high half of 0
or `FFFFFFFF`, in the high half with a low half of 0 or `FFFFFBFE`.

A text reference is three 16 bit integers {text block, offset, length}. Blocks
count from 0 in the order of the text subheaders, the offset is relative to byte `il`
of the text subheader. A length of 0 means no text.


## Row size {#bdat_rowsize}


808 \| 480 bytes. First, integers of `il` bytes, here by index (offset = index * il):

| Index  | Content                                                                          |
|--------|----------------------------------------------------------------------------------|
| 1      | minimum feature level needed to open the file, see below                         |
| 2      | update cycle, see below; the same in the index file                              |
| 4      | flag bits, see below                                                             |
| 5      | row length                                                                       |
| 6      | number of rows                                                                   |
| 7      | number of deleted rows                                                           |
| 8      | page of the root of the observation index, 0 without                             |
| 9, 10  | number of format subheaders on their first and second page                       |
| 11     | used length of the column list, 2 slots + (22 \| 18), 0 without list             |
| 12     | sum of the column name lengths in bytes                                          |
| 13     | page size                                                                        |
| 15     | row capacity of the mix page, never 0 (access by row number fails)               |
| 16, 17 | -1, other values in one file with reuse of free space                            |

Index 3 is 0. Index 14 is 0, in sorted data sets the update cycle.

Feature level: 205 and 230 (older releases and SAS 8), 240 uncompressed, 305
compressed, 410 format or informat name longer than 8 characters, 625 in a file with a
check constraint (not with unique, not null or key constraints alone, and 240 again
once the check constraint is deleted), 651 extended observation counter, 685 extended
attributes. If several apply, the highest is
stored (651 and 685 both over 410; 651 with 685 was not tested). SAS 9.4 refuses
files with 0, 1 or 100. The writer writes 240 or 305. SAS writes 32 bit files with
`OUTREP=` with 651 and flag bit 26, but accepts them without.

| Flag bit  | Meaning                                                   |
|-----------|-----------------------------------------------------------|
| 0         | uncompressed                                              |
| 1, 3      | compressed                                                |
| 4, 17     | access of rows by number (`pointobs`)                     |
| 5         | observation index of a compressed file                    |
| 8         | reuse of free space                                       |
| 12, 13    | set in every file, unknown                                |
| 14        | rows were moved by an update                              |
| 20        | seen once, in a file written by PROC MIGRATE              |
| 21        | set since SAS 9.1, unknown                                |
| 26        | extended observation counter                              |
| 27        | seen once, in a file with the release `5.1TK`             |

The writer writes the flags `0x00223011` uncompressed, `0x0022301A` compressed and
`0x0022303A` (`0x0422303A` with `il` = 4) compressed with an observation index.

The update cycle of a new file, as the writer writes it, is the number of subheaders
(in compressed files including the rows) plus the number of index declarations, plus
the number of metadata pages in uncompressed files, plus 2. SAS increases it when it
updates a file.

The writer writes as row capacity of the mix page the number of rows which fit on it
(see [Pages](#bdat_page)), even if fewer are stored; in compressed files
floor(8 (page size - u) / (8 row length + 1)), u being the page header, the pointers of
all metadata subheaders plus one and the lengths of the metadata subheaders; at
least 1.

Then at fixed offsets:

| Offset (il 8 \| 4) | Size    | Content                                                      |
|--------------------|---------|--------------------------------------------------------------|
| 440 \| 220         | 4       | page mask XOR 1                                              |
| 472                | il      | page of the sixth pair, see below. Seen with `il` = 8 only   |
| 480                | il      | free bytes of that page, see below                           |
| 512 \| 264         | 12 il   | six pairs {page, position}, see below                        |
| 672 \| 344         | 6       | text reference: three zeros and the encoding {0, 8, 4}       |
| 678 \| 350         | 6       | text reference: data set label       |
| 684 \| 356         | 6       | text reference: presumably the data set type (`TYPE=`), e.g. `LOGISMOD`, 8 blanks by default |
| 690 \| 362         | 6       | text reference: compression name, `SASYZCRL` or `SASYZCR2`   |
| 696 \| 368         | 6       | text reference: collating sequence of a sort (`EBCDIC`, `DANISH`, `_UCA_` for linguistic), 8 blanks by default |
| 702 \| 374         | 6       | text reference: creating procedure                           |
| 744 \| 416         | 2       | 4, unknown                                                   |
| 746 \| 418         | 2       | 1, unknown. SAS 9.4 aborts on 0                              |
| 776 \| 448         | 8       | number of rows, 0 before SAS 9.3                             |

The pairs are: second subheader, last metadata subheader, first row, last row,
first format subheader. A page has `il` bytes, a position 16 bits, followed by a byte
which is 1 for the first format subheader of a compressed file. Positions are pointer
numbers on the page, for rows of uncompressed files block numbers (the rows of a
page follow its pointers). In uncompressed files the writer writes as last row the
last page and its block count. Without rows, compressed or not, the first row is the
block after the pointers of the last metadata page, and the last row as just given.

The sixth pair is 0 in most files. `PROC APPEND` sets it: the pair then holds the page
and position of the last row the file had before the latest append, and 472 and 480
hold the same page and the free bytes this page had at that time. Rows inserted with
`PROC SQL` leave it 0. It was seen in files of 64 bit Linux only: SAS does not append
to a file of another data representation (`OUTREP=`), so only a native 32 bit or big
endian session could set it there. The writer writes 0.

The text references point into the first text block (see [Column text](#bdat_text)),
with s = 8 if compressed, else 0: {0, 8, 4}, the label {0, 28 + s + p, length} or
zeros without a label, {0, 20 + s, 8}, {0, 12, 8} if compressed else zeros, {0, 12 + s,
8} and the procedure {0, 28 + s, n}, p being its length n rounded up to 4 (8 for
`DATASTEP`). Files of SAS 7 differ.

The last fields are relative to the end of the subheader (length L):

| Offset | Size | Content                                                                   |
|--------|------|---------------------------------------------------------------------------|
| L - 60 | 2    | number of text subheaders, including the one with index names             |
| L - 58 | 2    | longest column name in bytes                                              |
| L - 56 | 2    | longest label in bytes                                                    |
| L - 52 | 6    | sort information, 16 bit each, 0 if not sorted: kind (2, 5 in older files), flags, number of key columns |
| L - 42 | 2    | rows per data page, unsigned, 0 if compressed. Other values without data pages |
| L - 24 | 8    | number of deleted rows, a second copy                                     |
| L - 14 | 1    | [integrity constraints](#bdat_ic) of the data set, bits, 0 without        |
| L - 13 | 1    | 1 + n, n bytes of padding before the rows of the mix page, 1 without such rows (5 in a compressed 32 bit file of SAS) |

The sort flags are 2 if SAS sorted the data (`PROC SORT`, `ORDER BY` of `PROC SQL`)
and 1 if the order was only asserted with the data set option `SORTEDBY=`, + 128 with
`NODUPKEY`, + 64 with `NODUPRECS`. The key columns are marked in the
[column names](#bdat_names). The writer writes kind 2 and flags 1, with the update
cycle at index 14, if the rows are in the order given. Big endian files store the
same fields.

`PROC SORT` with `SORTSEQ=` stores the collating sequence in the first text block,
`TAGSORT` and `PRESORTED` give the same sort information as a plain sort. Appending a
row out of order with `PROC APPEND` and the data set option `SORTEDBY=_NULL_` set all
three fields to 0, `MODIFY` with `SORTEDBY=` gives flags 1.

Rows per data page are min(65535, 8 (page size - (40 \| 24)) / (8 row length + 1)).
All other bytes are 0 in files of the writer.


## Column size {#bdat_colsize}


3 `il` bytes: signature, number of columns, number of indexes. Big endian files with
`il` = 8 which SAS wrote through CEDA (`OUTREP=`) have no index, but hold the update
cycle - 1 there (19, 108 and 117 in the files seen). Files of big endian hosts have 0.


## Column counts {#bdat_counts}


600 \| 304 bytes.

| Offset | Size | Content                                                             |
|--------|------|---------------------------------------------------------------------|
| il     | il   | usually the largest length field (at `il`) of the text subheaders   |
| 2 il   | il   | number of text, name, attribute and list subheaders, plus the subheaders of an amended page |
| 3 il   | 2    | 7                                                                   |
| 3 il + 2 | 2  | number of amended pages                                             |
| 6 il   | il   | page of the last amended page                                       |
| 10 il  | il   | free bytes of that page                                             |
| 14 il  | 1    | 12, slots of the directory                                          |
| 14 il + 1 | 1 | 7, slots in use (6 in one file)                                     |
| 14 il + 8 | 60 il | directory                                                       |

A slot is 5 integers of `il` bytes: signature, page and position (2 bytes used) of
the first subheader of this kind, page and position of the last one. The slots in use
have the signatures -4 (attributes), -3 (text), -1 (names), -2 (list), -5, -6 (index
declarations) and -7, in this order; the writer leaves pages and positions 0 for
kinds it does not write. The other five slots are 0. With an amended page, the
declarations of its slot -6 reach from the position after the text block (1 without one)
to the number of subheaders of that page.

Pages appended to an existing file, e.g. by creating an index, are amended pages of
type 1024, see [Index declaration](#bdat_indexdecl). The closing pointer of such a
page spans the free space.


## Column text {#bdat_text}


| Offset  | Size | Content                                                 |
|---------|------|---------------------------------------------------------|
| il      | 2    | subheader length - il - (12 \| 8)                       |
| il + 8  |      | strings, padded to 4 bytes                              |

The first block starts with three zeros and the encoding, followed by the
compression name (if compressed), the collating sequence of a sort and the data set
type (8 bytes each, blank by default), the procedure (`DATASTEP`) and the data set
label. Names, labels, formats and informats follow. The subheader ends
with 12 \| 8 bytes of padding, as do names, attributes and list.

Strings are stored in the encoding of the file, without terminator, each padded with
zeros to a multiple of 4 bytes. The writer stores per column the name, the label, the
format name and the informat name, empty strings are left out. A numeric column
without a format gets `BEST` with width 32. Format names are stored in upper case.
A character column of the writer is as wide as its longest value in bytes, at least 1,
a numeric one 8. A string which does
not fit into a subheader of the maximum length (see [Pages](#bdat_page)) starts a
new text subheader.


## Column names {#bdat_names}


| Offset  | Size  | Content                                                |
|---------|-------|--------------------------------------------------------|
| il      | 2     | 8 n + 8                                                |
| il + 8  | 8 n   | per column a text reference, the position in the sort order and a zero byte |

The position in the sort order is 1 for the first key column, + 128 if it is sorted
in descending order, and 0 for columns which are not keys. Columns are numbered in
the order of the name subheaders and their entries. A
subheader holds as many columns as fit the maximum length; further columns are in
the next subheader of the same kind. The same holds for attributes.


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

Flags: 1 simple index, 2 part of a composite index, 4 in files of SAS 7, 8 unique
index, 16 not null or part of the primary key, 512 set by some procedures on numeric
columns of width 8 (see [Unknown](#bdat_unknown)), 1024 name of up to 8 bytes, 2048
longer name.


## Column list {#bdat_list}


A hash table of the column names. It is absent with a single column. SAS uses it
to look up variables, a wrong table hides columns.

| Offset      | Size    | Content                                                    |
|-------------|---------|------------------------------------------------------------|
| il          | 2       | length - 4 - 2 il                                          |
| il + 2      | 2       | min(free bytes of the page before this subheader, 32764) - (52 \| 32) |
| il + 8      | il      | length - 12 - 2 il                                         |
| 2 il + 8    | 2       | number of columns                                          |
| 2 il + 10   | 2       | slots, unsigned; usually the first prime >= max(columns * 13 / 10, 2); 3 and 5 also for 2 and 3 columns |
| 2 il + 12   | 2       | 1, unknown                                                 |
| 2 il + 14   | 2       | number of columns                                          |
| 2 il + 22   | 2 slots | signed 16 bit entries: column number, 0 empty              |

The length of the subheader is 50 + 2 slots with `il` = 8 and 38 + 2 slots with
`il` = 4 (columns * 13 / 10 in integer division).

A list longer than a subheader continues in further list subheaders, seen in files of
64 bit Linux and of 64 bit Windows, which have `il` = 4. The first one has the layout
above and (length - 3 il - 26) / 2 entries. A continuation has the length - 4 - 2 il at
`il` (16 bit), the free bytes at `il` + 2 (16 bit), 4 zero bytes, the entries from
`il` + 8 and `il` + 4 zero bytes at the end. Joined, they are the slots of the first
one. The free bytes of each are counted as for the first one, the length in the first
one and in the row size is that of the whole list. Files SAS writes for other hosts with
`OUTREP=` have no column list.
The writer continues a list in little endian files and leaves it out of big endian
files if it does not fit one subheader.

The hash is the XOR of the upper case name read as 4 byte words in the byte order of
the file, the last one filled with zeros. Upper case means `a`-`z` to `A`-`Z`, and in
UTF-8 files U+00E0 to U+00FE (except U+00F7) to U+00C0 to U+00DE and U+00FF to U+0178.
The writer leaves the list out if a name has other non ASCII characters. Columns are
inserted in their order. With hash h the search starts at h mod slots and advances by
max((h / slots) mod slots, 1) (integer division). An entry is negative if another name
was passed on to a later slot. The free bytes are page size - page header - position *
pointer size - length of the earlier subheaders of the page.


## Format and label {#bdat_format}


64 \| 52 bytes, one per column, in the order of the columns.

| Offset                | Size | Content                              |
|-----------------------|------|--------------------------------------|
| 3 il                  | 2    | format width                         |
| 3 il + 2              | 2    | format decimals                      |
| 3 il + 4              | 2    | informat width                       |
| 3 il + 6              | 2    | informat decimals                    |
| L - 24                | 6    | text reference: informat name        |
| L - 18                | 6    | text reference: format name          |
| L - 12                | 6    | text reference: label                |

Format names are stored without width and decimals: `DATE` with width 9 is `DATE9.`,
`$` with width 10 `$10.`, an empty name with width 8 and decimals 2 `8.2`. Width 0
means the default width of the format.


## Rows {#bdat_rows}


A row holds every column at the offset of its attribute entry. The writer, like
SAS in nearly all files, stores numeric columns first and pads the row to 8 bytes
if there is one. A row does not span pages, the reader rejects a row length above
the page size. It also rejects a number of rows larger than the file size in bytes.

- Numbers are IEEE doubles. Widths below 8 (3 to 7) keep the most significant bytes.
- Missing values are NaNs. A NaN whose two most significant bytes are `FFFF` is a
  SAS missing value, the third byte from the top is its tag: `FF` is `._`, `FE` is
  `.`, `FD` to `E4` are `.A` to `.Z` (so `F5` is `.I` and `F1` is `.M`). The lower
  bytes are 0. Files of Windows (byte 39 of the header `'2'`) store the complement of
  the character instead: `D1` is `.`, `D2` is `._`, `BE` to `A5` are `.A` to `.Z`
  (`B6` is `.I`, `B2` is `.M`). The writer writes `.` for NaN, `.I` for +Inf and `.M`
  for -Inf.
- Character values are padded with blanks, a blank value is missing.
- Dates are days since 1960-01-01, datetimes and times seconds. Only the format
  of the column tells them apart from other numbers.

The SAS calendar has no 29 February in the years 4000 and 8000. Day 745154 is
4000-03-01 and day 2206123 is 8000-03-01: from these days on a date is one and two
days later than in the proleptic Gregorian calendar, which a reader adds and a
writer subtracts (datetimes alike, in seconds).

The reader returns `NA` for every missing value, apart from `.I` and `.M` with
`convert`. The writer keeps special missing values if the double still carries
them, which is not the case for data returned by the reader.


## Compressed rows {#bdat_compression}


The compression name in the [text](#bdat_text) and the [row size](#bdat_rowsize)
reference marks a compressed file. Every row is a subheader of type 1: compression 4
if it was compressed, else 0 and the row length. A compressed row expands to exactly
the row length. SAS expands a row in place, so the output must not overtake the
unread input. The reader warns if rows do not expand to the row length.

The writer compresses a row only if the result is shorter and if, with d the
largest excess of expanded bytes over compressed bytes after any command,
d <= row length - compressed length + 2. Otherwise the row is
stored as it is. Such a row must not begin like a signature (see
[Subheaders](#bdat_subheaders)), the writer does not compress a file then. It does
not compress files whose rows are not longer than a pointer (3 `il`).


### SASYZCRL, run length encoding {#bdat_rle}


The upper nibble c of a control byte is the command, the lower one l a parameter.
x is the next byte.

| c    | Output                                                 |
|------|--------------------------------------------------------|
| 0-3  | copy the next 256 ctl + x + 64 bytes, ctl control byte |
| 4    | next byte after x, 256 l + x + 18 times                |
| 5    | `@`, 256 l + x + 17 times                              |
| 6    | blank, 256 l + x + 17 times                            |
| 7    | zero, 256 l + x + 17 times                             |
| 8-B  | copy the next control byte - 127 bytes                 |
| C    | next byte, l + 3 times                                 |
| D    | `@`, l + 2 times                                       |
| E    | blank, l + 2 times                                     |
| F    | zero, l + 2 times                                      |

"Copy" takes bytes from the compressed row, after the control bytes.

The writer encodes 3 or more equal bytes (at most 4112) as a run and copies all other
bytes, at most 4159 at once, with 8-B up to 64 and 0-3 beyond. Runs of zeros, blanks
and `@` up to 17 bytes use F, E and D, longer ones of zeros and blanks 7 and 6. Other
runs, and `@` from 18 bytes on, use C up to 18 and 4 beyond.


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

"Back" counts from the current end of the output. The last mask may announce more
items than follow, its unused bits are 0.

At each position the writer takes 3 or more equal bytes (at most 4114) as a run, with
command 0 up to 18 and 1 beyond. Else, if 3 bytes remain, it looks up the last position
stored for the hash ((b0 << 8) XOR (b1 << 4) XOR b2) AND `0xFFF` of these bytes and
stores the current one; the table is empty at the start of a row. 3 or more matching
bytes from 3 to 4098 bytes back are copied, at most min(271, distance) of them, so
source and target do not overlap; the command is the length up to 15, else 2. Anything
else is a literal.


## Observation index {#bdat_obsindex}


SAS needs it to access rows of compressed files by number, reading does not use it.
The writer writes it for compressed files with rows, and only with a single level
of leaves; if the leaves do not fit on one root page it writes none.

The index has an entry for every page with rows: {number of the last row on the page,
counted from 1 through the file (8 bytes, big endian), page (`il`), pointer position
of that row (2)}. These entries of 8 + `il` + 2 bytes are distributed over leaf
pages in their order, floor((e - (48 \| 28)) / (8 + `il` + 2)) - 1 per leaf, with
e = min(page size, 32767). On a leaf they are stored backwards from e: entry i
(from 0) at e - (i + 1)(8 + `il` + 2).

With a single leaf, the leaf is the root. Otherwise a root page holds an entry
{number of the last row of the leaf (8 bytes, big endian; all bits set for the last
leaf), leaf page (`il`)} per leaf, stored backwards from e, and the 16 bit offsets of
these entries in the page at 48 \| 28, in the order of the leaves.

Page header of index pages, with p = 32 \| 16:

| Offset  | Size | Content                                                         |
|---------|------|-----------------------------------------------------------------|
| 0       | 4    | page mask XOR page number                                       |
| p - 2 il | il  | next leaf, 0 for the last one and the root                      |
| p - il  | il   | 1                                                               |
| p       | 2    | type, 0x9000 for the root and the last leaf, else 0x8000        |
| p + 2   | 2    | number of pages before the further leaves, at most 65535        |
| p + 4   | 2    | number of entries                                               |
| p + 6   | 2    | free bytes: e - (48 \| 28) - used bytes (entries, on the root plus 2 per offset) |
| p + 8   | 4    | 1, the depth of the tree (root of several leaves only)          |

The row size subheader has the page of the root at index 8 and flag bit 5. The
writer places the root after the page with the last metadata subheader; the pages
with rows that follow move up by one. Further leaves follow the last page with
rows, before the amended page. The page numbers in the entries and in the row size
subheader are those after this placement.


## Index declaration {#bdat_indexdecl}


One per index of the [index file](#sas7bndx), the last index first, 3 `il` + 18 + 2
columns bytes long.

| Offset          | Size       | Content                                          |
|-----------------|------------|--------------------------------------------------|
| il              | 4          | number of the index, from 1                      |
| 2 il            | 6          | text reference of the name, zeros if simple      |
| 2 il + 6        | 2          | flags: 0x10 index, + 2 unique, + 4 `NOMISS`; constraints, see below |
| 2 il + 10       | 2          | 5 (0 in two files)                               |
| 2 il + 12       | 2          | number of columns                                |
| 2 il + 14       | 2 each     | columns, from 1, followed by `il` + 4 zeros      |

The writer writes indexes only into little endian data sets of 64 bit Linux and 64
bit Windows with rows. No big endian file with an index was seen.

The writer writes 0x10. Indexes of integrity constraints have 0x4002 (primary key
and unique) or 0x4000 (foreign key).

A simple index has one column and its name is the name of the column. Names of
composite indexes are in a further text block, in which SAS manages the space:
{length, free bytes, used bytes, 0} (16 bit each), the names padded to 4 bytes and
the free area {1, free bytes} (32 bit each, as a big endian file of SAS shows). The
writer makes it 916 bytes long, or just long enough if the amended page would not
hold that. It is a text subheader
(signature `FFFFFFFD`) of `il` + length + (12 \| 8) bytes with this block at `il`; its
block number is the one after the regular text blocks, the offsets of the names count
from `il` like in other text blocks.

The writer puts the text block and the declarations on an amended page (type 1024)
at the end of the file: text block first, then the declarations, then a closing
pointer whose offset is the end of the pointers and whose length is the free space.
All its pointers have type 1, compression 0 (1 for the closing one). The page header
has the free bytes at 24 \| 12 and block count = number of pointers. The column
counts subheader refers to it (see [Column counts](#bdat_counts)): page and position
1 as the last text subheader if there is a text block, and the declarations in the
slot with signature -6.


## Integrity constraint {#bdat_ic}


One per constraint, seen in little endian files of SAS 9.4 only: 64 bit, and a primary
key in three files of 64 bit Windows with `il` = 4. The text references point to a
further text block, like the names of [composite indexes](#bdat_indexdecl).

| Offset    | Size | Content                                                               |
|-----------|------|-----------------------------------------------------------------------|
| il        | il   | number of columns of the index, 0 for not null and check              |
| 2 il      | 6    | text reference of the name                                            |
| 2 il + 6  | 6    | text reference of the message, zeros without one                      |
| 2 il + 12 | 2    | type: 8 primary key, 1 unique, 4 not null, 2 check, 0x110 foreign key; + 0x400 if the message replaces that of SAS (`MSGTYPE=USER`) |
| 2 il + 14 | 2    | length of the data (not the size of the data of a foreign key)        |
| 3 il + 16 |      | data                                                                  |

Offsets inside the data of a foreign key are given for `il` = 8. The data has no
integers of `il` bytes, so the reader takes the same offsets from the start of the data
with `il` = 4; no such file with a foreign key was seen.

The data of a primary key or unique constraint are its columns (16 bit, from 1), the
number of foreign keys of other data sets referring to it (16 bit) and one entry of 36 +
2 n bytes for each: on delete, on update, n (16 bit each), text references of the name,
library, member and path of the library of the other data set, 6 bytes
(`00 01 00 00 00 00`), n columns. Not null has its column, check a compiled `WHERE`
clause (232 bytes for `y > 0`) not decoded. A foreign key has on delete and on update at
40, text references of the primary key, library, member and path of the library of the
data set referred to at 44, then 6 zeros and the columns at 74. The actions are 1
restrict, 2 cascade and 4 set null.

The byte at L - 14 of the row size has a bit per kind of constraint present: 1
unique, 2 check, 4 not null, 8 primary key, 16 foreign key, and 32 if a foreign key
is involved, in the data set referring and in the one referred to. The columns of the
primary key and of not null have flag 16 in the
[column attributes](#bdat_attributes). Every constraint but check and not null also
has an index in the index file.


## Unknown {#bdat_unknown}


Constant in all files checked, so the meaning could not be derived: header byte 66
and, per platform, 73, row size 744 \| 416 and 746 \| 418, column list 2 il + 12, row
size flags 12 and 13. Column attribute flag 512 is set only on numeric columns of
width 8. SAS sets it on the numeric columns of an XLSX import, on the columns
`PROC RANK` and `PROC FREQ` take over from their input and on the mean and standard
deviation, but not the count, of a `PROC MEANS` or `PROC SUMMARY` output. A data step
or `PROC SQL` reading such a column keeps the flag. Formats, informats and labels set
in a data step, `PROC SQL` or `PROC DATASETS` do not set it. What it stands for was
not found. Three big endian files written through CEDA have the bytes
`04 00 01 00` or `04 00 02 00` after some positions of the row size subheader. The
column list bytes from 2 `il` + 16 to 2 `il` + 21 are not 0 in a good part of the
files, with varying values; the writer writes 0.

Bytes that are 0 in most files may hold leftover memory: SAS leaves stray memory in
unused bytes, e.g. in text subheaders, page headers and the bytes after the type of
a pointer, so two files with equal content differ.

Some files come from other programs. A group of them (host `WIN`, release `9.0000M0`
or `8.0000M0`, page mask `0x2d57496a`, unusual page sizes) differs from files of SAS
in several fields, e.g. the mix pages have no padding. The findings above are from
files of SAS; the reader reads these files as well.

## Encodings {#bdat_encodings}


Byte 70 of the header and the fourth byte of the first text block hold the encoding
of names, labels and character data. Codes not listed were not found. Codes of the
same encoding are interchangeable for reading; the writer writes the first one.

| Code | Encoding |
|------|----------|
| 0 | not recorded |
| 20 | UTF-8 |
| 28 | US-ASCII |
| 29 | ISO-8859-1 |
| 30 | ISO-8859-2 |
| 31 | ISO-8859-3 |
| 32 | ISO-8859-4 |
| 33 | ISO-8859-5 |
| 34 | ISO-8859-6 |
| 35 | ISO-8859-7 |
| 36 | ISO-8859-8 |
| 37 | ISO-8859-9 |
| 39 | x-iso-8859-11 |
| 40 | ISO-8859-15 |
| 43 | IBM437 |
| 44 | IBM850 |
| 45 | IBM852 |
| 46 | IBM00858 |
| 47 | IBM862 |
| 51 | IBM866 |
| 58 | IBM857 |
| 60 | windows-1250 |
| 61 | windows-1251 |
| 62 | windows-1252 |
| 63 | windows-1253 |
| 64 | windows-1254 |
| 65 | windows-1255 |
| 66 | windows-1256 |
| 67 | windows-1257 |
| 68 | windows-1258 |
| 69 | x-MacRoman |
| 70 | x-MacArabic |
| 71 | x-MacHebrew |
| 72 | x-MacGreek |
| 73 | x-MacThai |
| 75 | x-MacTurkish |
| 76 | x-MacUkraine |
| 78, 173 | IBM037 |
| 87, 102 | IBM424 |
| 88 | IBM500 |
| 89, 103 | IBM-Thai |
| 90, 104 | IBM870 |
| 91, 105 | x-IBM875 |
| 95, 108 | x-IBM1025 |
| 98, 111 | x-IBM1112 |
| 99, 112 | x-IBM1122 |
| 109 | IBM1026 |
| 110 | IBM1047 |
| 117, 237 | x-IBM937 |
| 118 | x-windows-950 |
| 119 | x-EUC-TW |
| 123 | Big5 |
| 124, 236 | x-IBM935 |
| 125 | GBK |
| 126 | windows-936 |
| 128 | x-IBM1381 |
| 129, 238 | x-IBM939 |
| 130, 234 | x-IBM930 |
| 134 | EUC-JP |
| 136 | x-windows-iso2022jp |
| 137 | x-IBM942 |
| 138, 248 | Shift_JIS |
| 139, 235 | x-IBM933 |
| 140 | EUC-KR |
| 141 | x-windows-949 |
| 142 | x-IBM949 |
| 163 | x-MacIceland |
| 167 | ISO-2022-JP |
| 168 | ISO-2022-KR |
| 169 | x-ISO2022-CN-GB |
| 172 | x-ISO2022-CN-CNS |
| 183, 192 | IBM01140 |
| 184, 193 | IBM01141 |
| 185, 194 | IBM01142 |
| 186, 195 | IBM01143 |
| 187, 196 | IBM01144 |
| 188, 197 | IBM01145 |
| 189, 198 | IBM01146 |
| 190, 199 | IBM01147 |
| 191, 200 | IBM01148 |
| 205 | GB18030 |
| 207, 208 | x-IBM1097 |
| 211, 212 | IBM01149 |
| 242 | ISO-8859-13 |
| 245 | x-MacCroatian |
| 246 | x-MacCyrillic |
| 247 | x-MacRomania |


# sas7sdat sequential files {#sas7sdat}


SAS writes these files with its sequential (tape) engines, for example `V9TAPE`. On
Unix a library of this engine is a directory, its members have the extension
`.sas7sdat`.




## File {#sdat_file}


The file starts with the [header of a data set](#bdat_header), with two differences:
byte 15 is `0x70` instead of `0x60` and the page mask is 0. The data set name is
either blank or the member name. Files of SAS 9.4 have a header and pages of 131072
bytes, files of SAS 9.3 a header of 8192 and pages of 65536 bytes. Other sizes
occur, and the page count can be 0 if the header could not be updated once the file
was written.

There are no pages. Everything after the header is a single stream, cut into blocks
of the page size. Offsets below count from the start of the stream. Integers and
doubles use the byte order of the header. A word has 8 bytes if byte 32 of the
header is `'3'`, else 4; integers have the size of a word unless noted. Byte 36 of
the header is `'3'` if the structures are aligned to 8 bytes, else to 4. Of the files
seen, 64 bit Windows uses 4 byte words aligned to 8 and the 32 bit platforms 4 byte
words aligned to 4.

The stream is a sequence of items. Most items are a length word followed by as many
bytes. A length word never spans two blocks: if fewer bytes than a word are left in
a block, they are filler and the word starts at the beginning of the next block. All
other bytes continue from one block into the next, including those of rows. After
the end marker the rest of the last block is filler. Filler is not always zero, SAS
can leave bytes of earlier blocks there.

| Item                       | Content                                                    |
|----------------------------|------------------------------------------------------------|
| member header              | 352 bytes, 324 with 4 byte words, no length word           |
| check value                | a word, no length word, see below                          |
| directory                  | length word and 7 words                                    |
| heap counts                | only in version 301: length word and 8 words               |
| offset tables              | one for each kind of strings with heaps                    |
| string heaps               | the heaps of each kind, in the order of the tables         |
| column list                | length word and as many bytes, see below                   |
| variable records           | one per variable, length word and 160 bytes, see below     |
| index declarations         | one per index, see below                                   |
| -2                         | start of the rows, a word                                  |
| rows                       | length word with the stored length, then the row           |
| -1                         | end of the rows, a word                                    |

The column list is missing, with its length word, if its length in the directory is 0.
Its bytes, as many as that length, are those of the [data set list](#bdat_list) from
offset `il` + 8 on without the zeros at the end, `il` being the word size: the length
once more (a word), then the numbers of columns and slots and the entries.

The number of rows is not stored; the rows are read up to the end marker. In an
uncompressed file all rows have the same length, so their positions follow from the
row length and the block rule, and the end marker is in the last block: the number of
rows can be found by reading the last block only. In a compressed file the length
word of every row has to be read.

The writer writes a header and blocks of 131072 bytes with the page count, the data
set name as 32 blanks followed by zeros, the columns of a row in their order without
padding, as SAS does, and the column list in every file with 8 byte words, also for a
single column. It leaves the list out (length 0) if a name cannot be hashed, see
[Column list](#bdat_list), and in files with 4 byte words. SAS leaves it out in every
file it writes with `OUTREP=`, also in big endian ones with 8 byte words. Files of
Windows get the platform `'2'` at byte 39, 4 at bytes 40 and 64 and 16 at byte 73, as
SAS writes them.


## Member header {#sdat_member}


| Offset | 4 byte words | Size | Content                                                 |
|--------|--------------|------|---------------------------------------------------------|
| 0      | 0            | word | 352 or 324, the size of the member header               |
| 8      | 4            | 8    | `XOEA` and 4 blanks                                     |
| 16     | 12           | 8    | data set type (`TYPE=`), e.g. `CORR`, 8 blanks by default |
| 24     | 20           | 8    | compression of the rows: `CHAR`, `YES` or `BINARY`, blank padded; zeros without |
| 40     | 36           | word | number of variables                                     |
| 48     | 40           | word | row length                                              |
| 56     | 44           | word | position of the directory in the stream, from 1: 361 or 329 |
| 64     | 48           | word | version: 301 if the heap counts follow the directory, else 201 |
| 72     | 52           | word | number of index declarations                            |
| 80     | 56           | word | length of the longest index declaration, without its length word |
| 88     | 60           | 2    | number of key columns of the sort order                 |
| 90     | 62           | 2    | sort flags                                              |
| 92     | 64           | 2    | length of the data set label                            |
| 94     | 66           |      | data set label                                          |
| 350    | 322          | 2    | sort kind                                               |

The other bytes are 0. The check value after the member header is the creation time of
the header (the 8 bytes of the double) XORed with the 43 words of 8 bytes of the member
header from offset 8, in the byte order of the file. With 4 byte words it is the two 4
byte halves of the creation time XORed with the 80 words of 4 bytes from offset 4. SAS
reports an invalid header if it does not match. With 4 byte words, the offset of the
data set type follows from the layout; the others are those of files which SAS wrote
with `OUTREP=`, with indexes, a data set label, a sort and compression.
The sort fields are those of [data sets](#bdat_rowsize), the position of a key column
is in its variable record. A linguistic sort (`SORTSEQ=LINGUISTIC`) is not recorded.

SAS writes version 301 if a format or informat name is longer than 8 bytes. Long
labels, names of 32 bytes or with blanks, `TYPE=`, `TRANSCODE=NO`, compression and a
password do not lead to it. The engine does not store extended attributes and integrity
constraints.


## Directory {#sdat_directory}


The 7 words after the length word:

| Word | Content                                                                    |
|------|----------------------------------------------------------------------------|
| 0    | number of heaps of the names                                               |
| 1    | number of heaps of the labels                                              |
| 2    | number of labels                                                           |
| 3    | length of the column list, 0 if there is none                              |
| 4    | length of the longest name                                                 |
| 5    | length of the longest label                                                |
| 6    | sum of the lengths of the names                                            |

The heap counts of version 301 are 8 words: the number of heaps of the format names
longer than 8 bytes, of such informat names, and 6 words which were 0.

The kinds of strings are, in this order: names, labels, long format names, long
informat names and the 6 unknown kinds. Every kind with at least one heap has an
offset table, all tables come before the first heap. An offset table is a length word
and one word per entry, the offset. The tables of the names, formats and informats have
an entry for every variable, -1 for a variable without such a string. The table of
the labels has an entry for every label, in the order of the variables having one.

A heap is a length word, 1024, and as many bytes:

| Offset | Size | Content                                                               |
|--------|------|-----------------------------------------------------------------------|
| 0      | 8    | unused, any value                                                     |
| 8      | word | number of strings in the heap                                         |
| 16     |      | the strings, each padded with nul bytes to a multiple of 8            |

With 4 byte words, the number is at 8 if the structures are aligned to 8, else at 4.
The strings follow it and are padded to a multiple of 4.

The entries of a table which are not -1 refer to the strings of the heaps of their
kind in order: the first entries to the strings of the first heap, as many as it
holds, the next ones to the second heap, and so on. An offset counts from the start
of its heap after the length word. A string that does not fit into a heap starts the
next one. The strings are not terminated, their lengths are in the variable records.


## Variable records {#sdat_variables}


The 160 bytes after the length word; with 4 byte words 104 bytes, or 120 if the
structures are aligned to 8. Unlisted bytes are 0.

| Offset | 4 byte words | Size | Content                                                 |
|--------|--------------|------|---------------------------------------------------------|
| 0      | 0            | 4    | `NAME`                                                  |
| 8      | 4            | word | length of a format name longer than 8 bytes, else 0     |
| 16     | 8            | word | length of an informat name longer than 8 bytes, else 0  |
| 24     | 12           | 2    | format width                                            |
| 26     | 14           | 2    | format decimals                                         |
| 28     | 16           | 2    | informat width                                          |
| 30     | 18           | 2    | informat decimals                                       |
| 40     | 28           | word | `0x1c0` if the name has at most 8 bytes, else `0x180`; + `0x800` with `TRANSCODE=NO` |
| 48     | 32           | word | offset in the row                                       |
| 56     | 36           | 4    | width                                                   |
| 60     | 40           | 4    | width                                                   |
| 64     | 44           | 2    | length of the name                                      |
| 66     | 46           | 2    | length of the label                                     |
| 68     | 48           | 8    | format name, padded with blanks, nul bytes for a longer name |
| 76     | 56           | 8    | informat name, padded with blanks, nul bytes for a longer name |
| 84     | 64           | 1    | type: 1 numeric, 2 character                            |
| 85     | 65           | 1    | position in the sort order, + 128 if descending, else 0 |
| 86     | 66           | 1    | index flag, see [Index declarations](#sdat_index)       |
| 136    | 92 or 104    | 2    | number of the variable, counting from 1; 104 if aligned to 8 |
| 138    | 94 or 106    | 2    | length of a character variable in files written by a procedure, else 0 |

With 4 byte words the offsets are those of files which SAS wrote with `OUTREP=`, with
long format and informat names and indexes. `PROC COPY` and `PROC SORT` write the
length of a character variable at 138 \| 94; a data step writes 0 there, as the
writer does.

Rows are stored as in [uncompressed data sets](#bdat_rows), without deleted rows. In
a compressed file a row is stored [compressed](#bdat_compression) if that makes it
shorter, with run length encoding for `CHAR` and `YES` and with Ross data compression
for `BINARY`. Its length word has the stored length; a record of the full row length
holds the row as it is. In the `BINARY` files seen, with rows of 33 to 56 bytes, SAS
kept every row as it is whose compressed form needs more than one control mask. The
writer stores `CHAR` or `BINARY` and compresses every row that gets shorter.


## Index declarations {#sdat_index}


A sequential file has no index, but it keeps the declarations of the indexes of the
data set it was copied from. SAS creates the indexes again when the data set is
copied to a disk library. A declaration is a length word and as many bytes, a multiple
of 4: 52 for one or two columns, 56 for three:

| Offset | Size   | Content                                                         |
|--------|--------|-----------------------------------------------------------------|
| 0      | 8      | `#IDX` and 4 blanks                                             |
| 8      | 32     | name of the index, nul padded                                   |
| 40     | 2      | 5                                                               |
| 42     | 2      | length of the name                                              |
| 44     | 2      | 2 unique, 4 `NOMISS`, else 0                                    |
| 46     | 2      | number of columns                                               |
| 48     | 2 each | columns, from 1, followed by zeros up to a multiple of 4 bytes  |

The declarations are in the order of the indexes, the name of a simple index is that of
its column. The flag at 86 of the variable records is that of the
[column attributes](#bdat_attributes) of data sets: 1 for a simple index, 2 for a part
of a composite one. SAS 9.4 creates simple and composite indexes from such declarations
when it copies the data set to a disk library. `PROC COPY` writes the declarations; a
data step with `INDEX=` into a tape library writes none. The writer writes unique and
`NOMISS` at 44 as given with the indexes, it does not check the values.


## Catalogs {#scat_file}


Sequential catalogs (`.sas7scat`) have the [header of a catalog](#bcat_file) with byte
15 `0x73`, a header of 8192 bytes and blocks of 65536 bytes. The stream follows the
rules of [sequential data sets](#sdat_file). Checked on one catalog written by SAS 9.4
on 64 bit Linux, with value and picture formats, informats, and their options.

| Item                     | Content                                                     |
|--------------------------|-------------------------------------------------------------|
| library                  | `XLES` item, once                                           |
| entry                    | `XLEOBJS` item, then the records of the entry, then -2      |
| -1                       | end of the catalog, a word                                  |

The `XLES` item has 376 bytes: `XLES` and 4 blanks, at 8 the length of the member name
(16 bit), at 10 the name (32 bytes, nul padded), at 42 `CATALOG `, 272 blanks from 52
and 202 at 328 (8 bytes, unknown).

The `XLEOBJS` item has 392 bytes:

| Offset | Size | Content                                                               |
|--------|------|-----------------------------------------------------------------------|
| 0      | 8    | `XLEOBJS` and a blank                                                 |
| 8      | 8    | entry type, e.g. `FORMAT  ` or `INFMT   `                             |
| 16     | 8    | creation time                                                         |
| 24     | 8    | modification time                                                     |
| 32     | 4    | 4096, presumably the page size of catalogs on disk                    |
| 36     | 4    | length of the header record                                           |
| 44     | 2    | length of the name                                                    |
| 46     | 32   | name, nul padded                                                      |
| 80     | 44   | blanks                                                                |
| 336    | 18   | key widths as in the [XLSR records](#bcat_xlsr), with a blank          |
| 356    | 8    | blanks                                                                |

The records of an entry are those of [catalogs](#bcat_records), each as two items: 16
bytes with the length and the type of the record (8 bytes each), then the data.


# sas7bcat catalogs {#sas7bcat}




## File {#bcat_file}


A catalog has the [header of a data set](#bdat_header) with three differences:
byte 15 is `0x63` instead of `0x60`, byte 70 is 0 (the encoding is not recorded)
and the file type at 156 is `CATALOG`. The pages that follow are not those of a
data set: a catalog is a container of named entries with a directory tree. Every
page starts with the page mask XOR the page number. Integers are little endian.
Strings are in the encoding of the SAS session that wrote the catalog.

Catalogs of 32 bit Windows (`il` = 4, `a` = 0), 64 bit Windows (`il` = 4, `a` = 4)
and 64 bit Linux (`il` = 8) are known. The reader rejects big endian ones, none
was available. Below `p` is the pointer size `il` and d = 32 \| 16 the first byte of
a page after its header. Offsets given as x / y / z are for 64 bit Linux / 64 bit
Windows / 32 bit Windows.

The header as the writer writes it:

| Offset        | Content                                                               |
|---------------|-----------------------------------------------------------------------|
| 12            | `c2 ea 81 63 b3 14 11 cf bd 92 08 00 09 c7 31 8c 18 1f 10 11`         |
| 32 - 43       | `33 22 00 33 33 01 02 31 01 00 00 00` / `22 22 00 33 33 01 02 32 04 00 00 00` / `22 22 00 32 22 01 02 32 04 00 00 00` |
| 48 - 55       | `00 00 03 01 18 1f 10 11`                                             |
| 56 - 64       | the values of 32 - 40                                                 |
| 65 - 68       | `33 01 23 33` / `33 01 23 33` / `32 01 22 22`                         |
| 73 - 75       | `20 03 01` / `10 03 01` / `10 03 01`                                  |
| 84            | `SAS FILE`, then at 92 32 blanks and at 156 `CATALOG `                |
| 164 + a       | creation time twice                                                   |
| 196 + a       | header size: 8192 / 1024 / 1024                                       |
| 200 + a       | page size: 4096                                                       |
| 204 + a       | number of pages (p bytes)                                             |
| r             | `9.0401M7` and host `Linux` / `X64_10PRO` / `W32_7PRO`; r + 56 `x86_64` on Linux |
| r + 72        | the salt (first four bytes of the creation time) and three times the salt XORed with `LNoe`: no passwords |
| r + 104       | page mask: the salt as a little endian integer                        |
| r + 112       | creation time                                                         |

Other bytes are 0. In files of the writer, page 1 is the root of the directory,
page 2 holds the control record and the entry records, page 3 the page bitmap, the
data blocks follow from page 4. Further pages with entry records and then, if the
directory has several leaves, its leaves are appended.


## Directory {#bcat_directory}


A leaf (level 0) holds as many records of 48 + p bytes as fit after the page header,
stored backwards from the end of the page in ascending order of type and name (the first
record ends at the end of the page):

| Offset     | Size | Content                                  |
|------------|------|------------------------------------------|
| 0          | 8    | entry type, blank padded                 |
| 8          | 32   | name, without `$`, padded with zeros     |
| 40         | p    | page of the XLSR record                  |
| 40 + p     | 2    | offset of the XLSR record                |
| 42 + p     | 1    | 0                                        |
| 43 + p     | 1    | length of the name                       |
| 44 + p     | 4    | 0                                        |

Value and picture formats have the types `FORMAT` and `FORMATC`, informats
`INFMT` and `INFMTC`. The `C` marks names which start with `$`. `SYSRESR` is
internal: the writer writes one record of type `SYSRESR` and name `PGBITMAP` for the
page bitmap, with page 2, the offset of the first XLSR record and the bytes
`10 08` at 42 + p. Other types (e.g. `SCL`, `SLIST`, `MACRO`, `FRAME`) are only
listed by the reader.

Page header of the directory (48 \| 28 bytes):

| Offset  | Size | Content                                                    |
|---------|------|------------------------------------------------------------|
| 2 p     | p    | next page of the same level, 0 for the last                |
| 3 p     | p    | 1                                                          |
| 4 p     | 2    | page size on the last page of a level, else 0              |
| 4 p + 2 | 2    | records + 1 (on the root: records of all leaves + 1)       |
| 4 p + 4 | 2    | number of records on this page                             |
| 4 p + 6 | 2    | free bytes                                                 |
| 4 p + 8 | 4    | level, 0 for leaves                                        |

A page above level 0 holds 16 bit offsets of its records, from 48 \| 28 on. The records
fill the end of the page, each one ends where the one with the next higher offset
starts, the highest at the end of the page. The writer places the record of the first
child there. A record is a key followed by the page of a child (p bytes): the start of
the type and name (40 bytes) of the first record of the next child, as far as needed to
tell it from the last record of this child (with p = 8 in whole 8 byte words), and 40
bytes `0xff` for the last child. The writer writes a single root above at most 80
leaves. Free bytes are the bytes between the header (and offsets) and the records.


## XLSR and XLCH records {#bcat_xlsr}


An XLSR record describes one entry. The writer writes the first for the page
bitmap, then one per format, back to back on page 2 from 1008 / 864 / 856; a record
which does not fit starts a new page at d. A record is 288 / 216 / 212 bytes long,
unlisted bytes are 0:

| Content                                             | Offset          | Size |
|-----------------------------------------------------|-----------------|------|
| `XLSR`                                              | 0               | 4    |
| page of the first data block                        | 8 / 4 / 4       | p    |
| offset of the first data block                      | 16 / 8 / 8      | 2    |
| creation time, twice                                | 24 / 16 / 12    | 16   |
| 20, page bitmap only                                | 40 / 32 / 28    | p    |
| number of records                                   | 48 / 36 / 32    | p    |
| summed length of the records, without type and length fields | 56 / 40 / 36 | p |
| length of the longest record                        | 64 / 44 / 40    | p    |
| page size                                           | 72 / 48 / 44    | 4    |
| key widths: `O`, start, end and label width as 4 upper case hex digits each, `0000`; 18 blanks for the bitmap | 78 / 54 / 50 | 18 |
| page and offset (2) of the last data block          | 104 / 76 / 72   | p + 2 |
| `F`, or `Z` if the name with `$` is longer than 8 bytes; not for the bitmap | 171 / 115 / 111 | 1 |
| 8 blanks                                            | 172 / 116 / 112 | 8    |
| number of data blocks, twice                        | 184 / 124 / 120 | 2 p  |
| blanks up to the end of the record, not for the bitmap | 244 / 176 / 172 | |

For the bitmap the number of records and of blocks is 1, the lengths are 256 and
first and last block are page 3 at d.

The XLCH control record on page 2 at d:

| Content                                       | Offset      | Size |
|-----------------------------------------------|-------------|------|
| `XLCH`                                        | d           | 4    |
| d                                             | 300 / 284 / 284 | 4 |
| page size                                     | 312 / 292 / 292 | p |
| number of pages                               | 320 / 296 / 296 | p |
| 1                                             | 336 / 304 / 304 | p |
| page and offset where the next XLSR record would go | 344 / 308 / 308 | 2 p |
| 1                                             | 376 / 324 / 324 | p |
| `0x00280000`                                  | 384 / 328 / 328 | 4 |
| number of entries, twice                      | 392 / 332 / 332 | 2 p |


## Data blocks {#bcat_blocks}


An entry is a chain of blocks. A block header of 32 \| 16 bytes holds next page
(p bytes), next offset (2), data length (2), and, aligned, the same for the block
itself with its size: own page (p), own offset (2), size of its slot (2); with p = 8
each half is followed by 4 zero bytes. The data follows. Page 0 ends the chain.

The writer places blocks in slots of 4064 / 4080 / 4080 bytes at d, or of a half, a
quarter and so on down to a sixteenth of that. A block holds up to the largest slot
minus the header; the 6 bytes of type and length of a record are not split. It takes
the smallest slot size that holds it, from the first free slot of the smallest
suitable size; if there is none, a new page provides a slot of the largest size at d.
The unused halves of a split slot stay free.

The page bitmap on page 3 is a block (largest slot size, data length 262) holding a
record of type `0x6a` and length 256 with 256 zero bytes.


## Records of a format {#bcat_records}


The concatenated blocks are records {16 bit type, 32 bit length, data}, the length
counting the data only.

| Type | Content                       |
|------|-------------------------------|
| 3    | header of the format          |
| 4    | one range                     |
| 5    | one label                     |

The header comes first, then the ranges, then the labels. Ranges which share a
label (the same text, or the same nested format) share its record. The writer stores
the labels in the order in which they first appear in the definition. The label of
`other` is the last one.


### Header record {#bcat_header}


Data of the header record, with t = 16 / 16 / 12:

| Content                                                 | Offset            | Size |
|---------------------------------------------------------|-------------------|------|
| name, with `$`, blank padded or cut                     | 2                 | 8    |
| creation time                                           | t                 | 8    |
| `0x0b` character, `0x01` numeric                        | t + 8             | 2    |
| 1                                                       | t + 10            | 2    |
| max(40, default width)                                  | t + 12            | 2    |
| default width                                           | t + 14            | 2    |
| default width                                           | t + 16            | 4    |
| number of ranges                                        | 40 / 36 / 32      | p    |
| number of labels                                        | 48 / 40 / 36      | p    |
| fuzz, double                                            | 56 / 48 / 40      | 8    |
| has `low`, has `high`, name kind (4, 6 for names longer than 8 bytes) | 64 / 56 / 48 | 1 each |
| number of labels if there is `other`, else 0            | 72 / 64 / 56      | p    |
| summed length of the label records, each rounded up to 8 | 80 / 68 / 60     | p    |
| summed length of the range records, each rounded up to 8 | 88 / 72 / 64     | p    |
| key widths of start and end                             | 112 / 92 / 76     | 2 each |
| default width; 1 if the ranges are sorted              | 116 / 96 / 80     | 2 each |
| range kind, variable length keys                        | 121 / 101 / 85    | 1 each |
| flags, 16 ranges in the order of definition (multilabel or `notsorted`), 8 nested, 4 variable length keys (not on 64 bit Windows), 2 default width over 40, 1 round | 128 / 104 / 88 | 1 |
| multilabel                                              | 138 / 114 / 98    | 1    |

The record is 152 / 120 / 100 bytes long. Names longer than 8 bytes follow in full
(32 bytes with `$`, blank padded). 64 bit Windows also extends the record by 32 bytes
for variable length keys of a shorter name: the 8 byte name and 24 zeros.

The default width is the longest label in bytes or nested width, at least 1. Key
widths are 16 for numeric formats; for character formats the longest start and end
key, at least 1, at least 9 with `other`. Keys are variable if a width exceeds 16.
The range kind is 2 for numeric formats; for character formats 1 if every range is
a single value, else 2, or 3 with variable keys. The writer uses a fuzz of 1e-12 for
numeric formats and 0 for character formats.


### Label records {#bcat_labels}


Byte 0 is the kind of the record, byte 1 a flag:

| Kind | Record                                                                          |
|------|---------------------------------------------------------------------------------|
| 5    | value of a numeric informat: flag at 1, double at 2                             |
| 6    | text: 0 at 1, length (16 bit) at 2, text at 4 and a zero byte                   |
| 7    | value of a character informat: flag at 1, length (16 bit) at 2, text at 4 and a zero byte |
| 9    | nested format: decimals at 1 (`0xff` none), width (16 bit) at 2, 4 zeros, 32 byte blank padded name at 8 |
| 12   | picture                                                                         |

A nested format is written `name` width `.` decimals, e.g. `DOLLAR12.2`. The writer
stores the names of formats, nested ones included, in upper case. The flag byte of
informat values is 1 for `_same_` and 2 for `_error_`. Missing values are NaN, where
byte 5 of the double is `0xff` for `._`, `0xfe` for `.` and `0xfd` downwards for `.A` to
`.Z`. The writer writes kinds 6 and 9.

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
excluded, 8 end excluded. g is 0 for 32 bit Windows, else 4. The label index (32
bit, from 0) is at 4 + g.

Numeric ranges (kind 1): at 8 + 2 g start and end, each 8 bytes, followed by start
and end widened by the fuzz (start - fuzz, end + fuzz). They are stored big endian
in a sortable form: the sign bit of non negative values is set, negative values are
inverted. `low` and `high` are stored as the largest negative and positive double,
-0 as 0. Missing values are `00 00 tag ff ff ff ff ff`, where tag is 0 to 27 (Linux:
0 `._`, 1 `.`, 2 to 27 `.A` to `.Z`) or the character `_`, `.`, `A` to `Z`
(Windows); a missing value is stored as start and end, both twice.

Character ranges:

| Kind bits | Layout                                                              |
|-----------|---------------------------------------------------------------------|
| 8 set     | 16 byte keys at 8 + 2 g and 32                                      |
| 2 set     | one key, length at 2, key at 9 + 2 g                                |
| else      | start length at 2, end length at 4, keys from 16                    |

The writer writes these character records:

| Kind   | Used for                         | Layout                                                          |
|--------|----------------------------------|-----------------------------------------------------------------|
| `0x0a` | all ranges single values, keys up to 16 bytes | kind (2 bytes), 0 (2 + g), label index (4), 0 (g), key (16) |
| `0x0b` | ranges, keys up to 16 bytes      | kind, flags, 0 (2), `0x80000000` (4), label index (4), 0 (4), start (16), end (16) |
| `0x03` | single value, longer keys        | kind, flags, key length (2), 0 (g), label index (4), 0 (g), 0 (1), key, 0 (2 + g) |
| `0x04` | range, longer keys               | kind, flags, start length (2), end length (4), label index (4), 0 (4), start, end, 0 (7) |

Fixed keys are padded with blanks to 16 bytes. `low` is stored as a zero byte, `high` as
`0xff`, an empty key as a blank. A range with an excluded start or end is never written
as a single value. Ranges are stored in the order of their start: missing values (by
tag) and `low` first, character keys compared as bytes; the writer keeps the order of
definition only for `notsorted` formats. Ranges overlap only in multilabel formats.

For 32 bit Windows only kinds 3 and 10 are read; the layouts of the other kinds are
not known for it. Labels no range refers to belong to `other`. Informats use the same
records, their keys are the input: numeric for kind 1, else character, even if the
name has no `$`.

# sas7bndx index files {#sas7bndx}


As written by SAS on 64 bit Linux, other layouts are not understood. The index file has
the name of the data set with the extension `.sas7bndx`. The indexes are declared in the
data set, see [Index declaration](#bdat_indexdecl). Integers are little endian unless
noted.


## Header {#ndx_header}


8192 bytes, laid out like the [Header](#bdat_header) of the data set: byte 15 of the
magic number is 0x65, the file type `INDEX`, followed by the own header size, page
size (31744) and number of pages. Times, password hashes and page mask are present
as well: the writer copies the header of the data set and changes only these fields
(type `INDEX   `, 8192 at 200, 31744 at 204, pages (8 bytes) at 208).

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

Used bytes are the offset behind the last descriptor, free bytes the rest of the page.
From 184 a descriptor per index:

| Offset | Size         | Content                                              |
|--------|--------------|------------------------------------------------------|
| 0      | 8            | number of distinct keys                              |
| 8      | 8            | rows in which all columns of the index are missing (numbers) or blank |
| 32     | 8            | 16 bit integers 0, 0x50, 0x28, 0x10                  |
| 40     | 8            | bytes of the centiles                                |
| 56     | 8            | depth of the tree, 0 if the root is a leaf           |
| 64     | 8            | number of the index                                  |
| 72     | 8            | root page                                            |
| 96     | 14           | 16 bit integers 5, type (1 numeric, 2 character, 3 composite), 2 if unique, key length, 12, columns, 21 |
| 120    | 8 per column | column from 1 (2), width (2), type (4)               |
| then   | 21 keys      | centiles                                             |

Centile c = 0, ..., 20 is the key of entry max(round(c n / 20) - 1, 0) of n sorted
entries, halves rounded to even. A descriptor is 120 + 8 columns + 21 key length
bytes long, the descriptors follow each other. The writer writes 0 as "2 if unique"
and numbers the pages of the trees from 2 on, index by index, each tree with its
leaves first and its root last.


## Keys {#ndx_keys}


The values of the columns one after another. Characters are padded with spaces.
Numbers are big endian doubles with the sign bit flipped if positive and all bits
flipped if negative, so that keys compare as bytes; -0 is stored as 0. Missing values
sort first. A key is as long as the sum of the widths of its columns.


## Tree pages {#ndx_pages}


| Offset | Size    | Content                                                   |
|--------|---------|-----------------------------------------------------------|
| 16     | 8       | next page of the same level, 0 for the last               |
| 24     | 8       | number of the index                                       |
| 32     | 2       | bits: 0x1000 last page, 0x4000 list continues, 0x2000 its end |
| 34     | 2       | 2 in new files                                            |
| 36     | 2       | entries                                                   |
| 38     | 2       | free bytes                                                |
| 40     | 8       | level, 0 for leaves                                       |
| 48     | 2 each  | offsets of the entries in key order                       |

Entries are stored back to front from the end of the page: the first entry in key
order ends at the end of the page, each further one ends where the previous one
starts, which gives the length of an entry. Free bytes are page size - 48 - the
entries and their offsets. The last page of every level has the flag 0x1000. A leaf
entry is the key and a record reference of 12 bytes: page of the data set (8 bytes, big
endian), record (2 bytes, big endian), 2 bytes of flags. With several references
the bit 0x8000 of the offset is set and their number (2 bytes) follows the key.
Leaves of unique indexes have no offsets. The record is the position of the
pointer for compressed rows, else the number of pointers of the page plus the
position of the row.

Every distinct key has one entry, its references in the order of the rows. An entry
holds at most (page size - 52 - key length) / 12 references (integer division); a key
with more forms a list too long for a page. Such a list has pages of its own, each with
the key and as many references as fit; a single remaining reference is stored like that
of any other key. Only the first one is referred to by the level above, the others are
reached through the next page: a reader follows it as long as the flag 0x4000 is set.
The writer fills the leaves in key order and starts a new leaf when an entry does not
fit.

An inner entry is a separator and the child page (8 bytes). The separator is the
shortest start of the first key of the following page which is larger than the
keys of the child, the whole key for a long list and 0xFF bytes for the last
child. The entry of an inner page in the level above is its last separator.


## Files of Windows {#ndx_windows}


Written by SAS on 64 bit Windows (seen in 7 files): byte 32 of the header is not `'3'`,
the header has 1024 bytes, a page 4096. The writer uses a multiple of 4096, up to 28672,
if the directory needs it; the number of pages (4 bytes) is at 208. Most integers of 8
bytes have 4 and the offsets differ. Keys, centiles, lists and separators are as above.

| Directory offset | Size | Content                                |
|------------------|------|----------------------------------------|
| 4                | 4    | 1                                      |
| 12, 16           | 4    | free bytes, used bytes                 |
| 28, 48           | 4    | number of descriptors, of indexes      |
| 36, 40, 56       | 4    | page size                              |
| 44               | 4    | update cycle of the data set           |
| 88               | 8    | {number of indexes (2), 1 (2), 230 (4)} |

From 96 a descriptor per index, 72 + 8 columns + the bytes of the centiles long:

| Offset | Size         | Content                                              |
|--------|--------------|------------------------------------------------------|
| 0, 4   | 4            | distinct keys, rows with all columns missing         |
| 16     | 8            | 16 bit integers 0, 0x50, 0x28, 0x10                  |
| 24     | 4            | bytes of the centiles, 21 keys rounded up to 4       |
| 32     | 4            | depth of the tree                                    |
| 36     | 4            | number of the index                                  |
| 40     | 4            | root page                                            |
| 52     | 14           | 16 bit integers 5 (0 for the two compressed data sets), type, 2 if unique, key length, 8, columns, 21 |
| 72     | 8 per column | column from 1 (2), width (2), type (4)               |
| then   |              | centiles                                             |

Tree pages have the next page at 8, the number of the index at 12, flags at 16, 2 at
18, entries at 20, free bytes at 22, the level at 24 and the offsets from 28. A record
reference has 8 bytes: page of the data set (4, big endian), record (2, big endian),
2 bytes of flags, 1 for the two compressed data sets. A child page has 4 bytes.

Centiles at a half are rounded up in these files (50 rows).


## Not covered {#ndx_unknown}


Directories larger than a page (keys of several thousand bytes), files of 32 bit SAS.


# XPORT transport files {#xpt}


SAS publishes this format:
[version 5](https://support.sas.com/content/dam/SAS/support/en/technical-papers/record-layout-of-a-sas-version-5-or-6-data-set-in-sas-transport-xport-format.pdf)
(TS-140) and
[version 8](https://support.sas.com/content/dam/SAS/support/en/technical-papers/record-layout-of-a-sas-version-8-or-9-data-set-in-sas-transport-format.pdf).
Files usually have the extension `.xpt`. `PROC CPORT` files are a different format.
This section is complete on its own. What goes beyond the papers is listed under
[Beyond the papers](#xpt_beyond).


## Conventions {#xpt_conventions}


A file is a sequence of records of 80 bytes. A section which does not fill its last
record is padded with blanks (`0x20`). Integers are big endian, offsets start at 0.
Text fields are padded with blanks, the reader removes trailing blanks and NUL bytes.
A writer fills every byte not described here with a blank, in header records and
text, or with zero, in variable descriptions.

Strings are bytes in the encoding of the writing session, according to the papers the
Windows encoding compatible with it. The file does not name it. All lengths and
limits count bytes. readsas takes strings which are valid UTF-8 as such, otherwise
as windows-1252.

A header record is `HEADER RECORD*******` (20 bytes), a name padded with blanks to 8,
`HEADER RECORD!!!!!!!` (20), then 30 digits and 2 blanks unless said otherwise. A
reader recognizes it by the first 48 bytes.

| Header       | Version 5 | Version 8                     | Digits                           |
|--------------|-----------|-------------------------------|----------------------------------|
| library      | `LIBRARY` | `LIBV8`                       | zeros                            |
| member       | `MEMBER`  | `MEMBV8`                      | `000000000000000001600000000140` |
| descriptor   | `DSCRPTR` | `DSCPTV8`                     | zeros                            |
| variables    | `NAMESTR` | `NAMSTV8`                     | the number of variables, below   |
| labels       | none      | `LABELV8`, `LABELV9`, optional | see [labels](#xpt_labels)       |
| observations | `OBS`     | `OBSV8`                       | see [rows](#xpt_rows)            |

A file is, each item starting a new record:

1. library header, 2 records of the [library](#xpt_library)
2. for each data set: member header, descriptor header, 2 records of the
   [member](#xpt_member), variables header, the [variables](#xpt_variables), in
   version 8 optionally the label section, observation header, [rows](#xpt_rows)

There is nothing which marks the end of the file.


## Library {#xpt_library}


| Record | Offset | Size | Content                                              |
|--------|--------|------|------------------------------------------------------|
| 1      | 0      | 24   | `SAS`, `SAS`, `SASLIB`, 8 bytes each                 |
| 1      | 24     | 8    | release, e.g. `9.4`                                  |
| 1      | 32     | 8    | operating system                                     |
| 1      | 64     | 16   | created, `ddMMMyy:hh:mm:ss` with English month names |
| 2      | 0      | 16   | modified                                             |

Years have 2 digits. readsas takes those below 60 as 20xx, others as 19xx.


## Member {#xpt_member}


A data set starts at a record which is a member header. It ends where the next member
header or another library header (an appended file) starts at a record boundary, or
at the end of the file.

The last 4 digits of the member header are the size of a variable description, 140,
or 136 in files of VAX/VMS. The 2 records behind the descriptor header:

| Record | Offset (5 / 8) | Size (5 / 8) | Content                                    |
|--------|----------------|--------------|--------------------------------------------|
| 1      | 0              | 8            | `SAS`                                      |
| 1      | 8              | 8 / 32       | name of the data set                       |
| 1      | 16 / 40        | 8            | `SASDATA`                                  |
| 1      | 24 / 48        | 8            | release                                    |
| 1      | 32 / 56        | 8            | operating system                           |
| 1      | 64             | 16           | created                                    |
| 2      | 0              | 16           | modified                                   |
| 2      | 32             | 40           | label of the data set, longer ones are cut |
| 2      | 72             | 8            | type of the data set, usually blank        |

The variables header holds the number of variables as 6 digits at offsets 52 to 57 of
the record: its digits are `000000000200000000000000000000` for 2 variables.


## Variables {#xpt_variables}


One description per variable, in their order, follows without gaps, only the section
as a whole is padded to a record.

| Offset | Size | Content                                                     |
|--------|------|-------------------------------------------------------------|
| 0      | 2    | type, 1 numeric, 2 character                                |
| 2      | 2    | 0                                                           |
| 4      | 2    | length of the value in a row, numbers 2 to 8                |
| 6      | 2    | number of the variable, from 1                              |
| 8      | 8    | name, the first 8 bytes in version 8                        |
| 16     | 40   | label, the first 40 bytes                                   |
| 56     | 8    | format name, the first 8 bytes                              |
| 64     | 2    | format width, 0 if none                                     |
| 66     | 2    | format decimals                                             |
| 68     | 2    | justification, 0 left, 1 right                              |
| 70     | 2    | 0                                                           |
| 72     | 8    | informat name, the first 8 bytes                            |
| 80     | 2    | informat width                                              |
| 82     | 2    | informat decimals                                           |
| 84     | 4    | position of the value in a row, see [below](#xpt_beyond)    |
| 88     |      | version 5: zeros up to the size of the description          |
| 88     | 32   | version 8: name, padded with blanks                         |
| 120    | 2    | version 8: length of the label                              |
| 122    | 2    | version 8: length of the format name                        |
| 124    | 2    | version 8: length of the informat name                      |

Zeros follow up to the size of the description. A reader takes the name of version 8
from offset 88.

Format names are stored without width, decimals and dot, those of character formats
with `$`. `DATE9.` is the name `DATE` with width 9, `$CHAR10.` is `$CHAR` with 10.

Version 5 allows names of 8 bytes, labels of 40 and character values of 200. Version
8 allows names of 32 bytes, labels of 256 and character values of 32767. Names
consist of letters, digits and underscores and do not start with a digit, unless SAS
runs with `validvarname=any`.


## Long labels and format names {#xpt_labels}


Version 8 only, between the variable descriptions and the observation header. The
section is needed if a label exceeds 40 bytes or a format or informat name 8. The
header is `LABELV8`, or `LABELV9` if any format or informat name is longer than 8
bytes. Instead of the 30 digits it has the number of entries, left aligned, then
blanks.

The entries follow without gaps, the section is padded to a record. All numbers and
lengths are 2 byte integers.

| `LABELV8`              | `LABELV9`                            |
|------------------------|--------------------------------------|
| number of the variable | number of the variable               |
| length of the name     | length of the name                   |
| length of the label    | length of the label                  |
|                        | length of the format                 |
|                        | length of the informat               |
| name                   | name                                 |
| label                  | label                                |
|                        | format as in SAS, e.g. `MYFORMAT8.2` |
|                        | informat                             |

A variable has an entry if its label or one of these names is too long for the
description. The format text is the name, the width if it is not 0, a dot and the
decimals if they are not 0. A reader gets the name by removing everything from the
last dot on and then the trailing digits; width and decimals are those of the
variable description.

A writer must not use a length of 0 in `LABELV9`: for no label, format or informat it
writes one blank. SAS does so for formats and informats, and `%XPT2LOC` assigns wrong
values otherwise. A reader treats a blank value as none and keeps what the
description holds.


## Rows {#xpt_rows}


The observation header is followed by the rows, without gaps, each holding the values
in the order of the variables, the position of a value being the sum of the lengths
before it. The last record is padded with blanks. A data set without variables has no
rows.

In version 8 the digits of the observation header are the number of rows, right
aligned in the 15 bytes at offset 48, followed by blanks. In version 5 they are zeros.

A reader finds the number of rows `n` as follows. `size` is the number of bytes
between the observation header and the end of the member, `length` that of a row.

1. `n` is `size / length`, rounded down.
2. If version 8 gives a count above 0 which is smaller than `n`, `n` is that count.
3. Without a count, or if there is a numeric variable, remove the last row while it
   starts after byte `size - 80` and consists of blanks only. Such a row is padding.
4. A count larger than `n` means that SAS counted deleted rows, which are not stored,
   or that the file is truncated.

So blank rows at the end of a data set of only character variables without a count
cannot be told from padding and are lost.


## Numbers {#xpt_numbers}


IBM mainframe floating point, big endian: 1 bit sign, 7 bits exponent `e`, 56 bits
fraction `f`. The value is `f / 2^56 * 16^(e - 64)`. `f` has more bits than the
mantissa of an IEEE double, so use integer arithmetic of 64 bits or split it. A number
of length below 8 holds the first bytes, the others are zero.

Reading, with `b` the first byte:

1. If all bytes after the first are zero and `b & 0x7F` is not 0, it is a missing
   value, see the table. Other values of `b` are unknown.
2. Otherwise the value is as above, negative if `b & 0x80`. All zeros is 0.

| Byte           | Missing value |
|----------------|---------------|
| `.` (`0x2E`)   | `.`           |
| `A` to `Z`     | `.A` to `.Z`  |
| `_` (`0x5F`)   | `._`          |

Writing a number other than 0: find the integer `E` with `1/16 <= |x| / 16^E < 1`.
`f` is `|x| / 16^E * 2^56`, an integer for every double, and the first byte is
`E + 64`, plus `0x80` if `x` is negative. If `E` is above 63 the number is too large,
below -64 too small. Reading rounds the largest numbers
of the format to `16^63`; write that value as `7F FF FF FF FF FF FF FF` (negative
`FF ...`), so that they survive a round trip. The magnitude ranges from about 5.4e-79 to 7.2e75. For example 1
is `41 10 00 00 00 00 00 00` and -2.5 is `C1 28 00 00 00 00 00 00`.

readsas writes `Inf` as `.I` and `-Inf` as `.M`, larger numbers as `.` and smaller
ones as 0. It writes a number with fewer than 8 bytes only if nothing is lost.


## Character values, dates and times {#xpt_values}


Character values are padded with blanks to their length. A reader removes trailing
blanks; readsas also turns NUL bytes into blanks. An empty value is all blanks.

Dates are numbers of days since 1960-01-01, datetimes seconds since 1960-01-01
00:00:00 and times seconds, all without a time zone. Only the format tells them
apart from other numbers, e.g. `DATE`, `DDMMYY`, `MMDDYY` or `YYMMDD` for dates,
`DATETIME` for datetimes and `TIME` or `HHMM` for times.


## Beyond the papers {#xpt_beyond}


Observed in files, and in part also in the `%XPT2LOC` macro of SAS:

- The position of a value at offset 84 need not be its position in the row. A version
  8 file of SAS 9.1 has the numbers first there, while the rows have the values in the
  order of the variables. `%XPT2LOC` adds up the lengths as well, so does readsas. The
  writer stores the position in the row.
- The version 8 paper shows the number of variables as 6 digits after 6 zeros, the
  version 5 paper as 4 digits. SAS files, the sample in the version 8 paper and 10001
  variables written by SAS 9.4 have the 6 digits at offsets 52 to 57.
- Both papers list `0x5F` as `.`; it is `._`.
- SAS writes 1 as the length of an empty label, format name or informat name at
  offsets 120 to 125.
- The number of rows of version 8 appears in the sample output of the paper and in
  SAS files. Files of some other writers have zeros there.
- The short example of the `LABELV9` section in the paper has lengths of 1 byte. Its
  sample output, `%XPT2LOC` and SAS 9.4 have 2.
- Some writers have the entry count of `LABELV8` right aligned and followed by a
  second number; only the first counts.
- Some writers leave out the format and informat lengths of `LABELV9` entries which
  only have a long label. If the name of the variable is not found after 5 numbers
  but after 3, the entry has 3.
- Some writers keep a long name at offset 88 of version 5 files. readsas takes it if
  it starts with the name at offset 8.
- The writer records release 9.4 and `Linux`.


# CPORT transport files {#cport}

`PROC CPORT` files are not published. This describes data sets as found in files
of SAS 9.1 to 9.4, and catalogs as written by SAS 9.4. Integers are big
endian, numbers and missing values are stored as in [XPORT files](#xpt_numbers).

## Records and compression {#cport_records}

A file is a sequence of 80 byte records. A compressed file starts with the
record `**COMPRESSED** **COMPRESSED** ...`. In everything after it, the byte
`0xBC` starts an escape: followed by 0 it stands for the byte `0xBC`, followed
by another byte `n` for a run of `(n & 0x7F) + 2` bytes, blanks if `n & 0x80` is
set and zero bytes otherwise. SAS compresses each record of 80 bytes on its own.

## Data sets {#cport_data}

The file starts with one record: `LIB CONTROL `, the system (8 bytes), its
release (8) and at byte 29 the SAS release. For each data set follow

| Bytes | First record |
|---|---|
| 0-3 | `D901`, `T904` if the data set has extended attributes |
| 4-11 | libref |
| 12-43 | name |
| 44-50 | `VC` and the number of variables |
| 51-64 | `RC`, in compressed data sets `CC`, and the number of rows |
| 65-78 | `RL` and the length of a row |

and a second record with the data set type (bytes 0-7), `I` at byte 8 if there
are indexes, `S` at byte 9, `C` at byte 10 if there are integrity constraints, the
length of the label (17-19), `NO` or the compression of the data set (20-27) and
the name of the encoding (64-67), e.g. `utf8`, `wlt1` or `zeuc`, followed by `X`
in a data set with extended attributes. Two blank records follow, the first of
them holds three numbers in a data set with extended attributes. Then come the
label, if there is one, and spans up to the record `End of Data`. A data set in
another encoding than that of the session was stored in the encoding of the
session.

## Spans {#cport_spans}

A span is a record `SPAN CONTROL ` with the type (byte 13), the length of the
content (19), the number of records of the content (28), the bytes used in the
last one (37), `L` (51) and the length again, right aligned up to byte 63. The
content follows, padded with blanks.

| Type | Content |
|---|---|
| -7 | 40 bytes, zero unless the data set has a password |
| -1 | one variable |
| -2 | one index |
| -3 | sort order |
| 0 | one row |
| -6 | one extended attribute |
| -8 | one integrity constraint |

A variable starts with `NAME`:

| Offset | Bytes | Content |
|---|---|---|
| 20 | 2 + 2 | format width and decimals |
| 24 | 2 + 2 | informat width and decimals |
| 38 | 2 | `0x01C0`, `0x0180` for names longer than 8 bytes; `0x0001` added without missing values, `0x0002` with a unique index |
| 40 | 4 | position in the row |
| 44 | 4 + 4 | length, twice |
| 52 | 2 + 2 | length of name and label |
| 56 | 1 | 1 numeric, 2 character |
| 57 | 1 | position in the sort order, `0x80` added if descending |
| 58 | 1 | 1 simple index, 2 part of a composite index |
| 71 | 1 | 2 |
| 72 | | name and label |

Behind the label are the number of the variable (4 bytes), a width (2), 24 zero
bytes, 2 bytes with the type or 0, the format name and the informat name, each
after its length (2), and 6 bytes of no meaning. Format names of character
variables start with `$`.

`0x0001` is set for the variables of not null and primary key constraints and of a
simple `NOMISS` index, `0x0002` for a variable which alone has a unique index or
constraint. Byte 58 counts the indexes of constraints as well, as the
[column attributes](#bdat_attributes) do. The variables of a composite `NOMISS`
index have neither.

The sort order is 20 zero bytes (18 in some files) if the data set is not
sorted. Otherwise it holds the collating sequence (8 bytes, blank by default),
`0x00020002` (`0x80` added for `nodupkey`, `0x40` for `noduprecs`), the number of
keys (4), for each key the number of the variable, negative if descending (4), and
4 zero bytes. After a linguistic sort the collating sequence is `_UCA_` and a
length (4) and as many bytes with the collation rules follow.

An index is the length of its name (2), the name (32 bytes, the bytes behind the
name have no meaning), flags (2: `0x10`, + 2 unique, + 4 `NOMISS`), the
number of variables (4), 5 (2) and the numbers of the variables (4 each). A simple
index has the name of its variable. Indexes which belong to integrity constraints
have no span.

An extended attribute is `0x0940` for one of the data set or `0x0540` for one of
a variable, 2 zero bytes, the lengths of its name and value (4 each), name and
value, and for a variable the length of its name (4) and the name, which may
differ in case from that of the variable. Only character values were seen.

An integrity constraint starts with its type (4: 1 unique, 2 check, 4 not null, 8
primary key, 16 foreign key), the length of its name (2) and the name, followed
by the number of variables (4), flags (4: `0x81` unique, `0x02` check, `0x04` not
null, `0x88` primary key, `0xb0` foreign key, `0x1000` added for `MSGTYPE=USER`)
and the numbers of the variables (4 each). A check has no variables: the length
of a compiled `WHERE` clause (4) and the clause follow. A foreign key continues
with on delete and on update (4 each: 1 restrict, 2 cascade, 4 set null), 2 zero
bytes, the length (2) and name (32) of the primary key, the libref (8), the
length (2) and name (32) of the data set referred to and `DATA` with 4 blanks.
SAS imports a foreign key into the library of the import, whatever the libref. A
message follows as `DE AD BE EF`, its length (4) and the text with a blank behind
it; a constraint without a message has none of them. 32 bytes of no meaning end
the span, 24 that of a foreign key. A foreign key is only part of a file of a whole
library, and a primary key does not name the foreign keys which refer to it. The
second record of the data set has `I` and `C` also if the foreign key is left out.

SAS puts numeric variables first in a row and pads rows with numbers to a
multiple of 8 bytes.

## Catalogs {#cport_catalogs}

A catalog starts with a record of `C701`, the libref (bytes 4-11), the name
(12-43), `OC0` (44), the number of entries (49) and `MAX LRECL =` (59). For each
entry follow a record `OBJECT CONTROL ` with the name (15-46) and the type
(48-55), a record without content, a record with the widths and the dates, spans
and the record `End of Object`.

The spans of formats and informats are those of a
[catalog](#bcat_records): type 3 the header, 4 a range, 5 a label.

| Offset | Bytes | Header |
|---|---|---|
| 0 | 8 | name, `$` first for character formats, `@` for informats |
| 8 | 8 | created |
| 16 | 2 | 1 numeric, 3 picture, 11 character format, 20 and 30 numeric and character informat |
| 18 | 2 + 2 + 2 + 2 | minimum, maximum, default width and length |
| 26 | 4 + 4 | number of ranges and labels |
| 34 | 4 + 4 | size of the labels and ranges in memory |
| 42 | 8 | fuzz of numeric formats |
| 50 | 2 | 4, 6 for names longer than 8 bytes |
| 52 | 2 | 1 for informats with `upcase` |
| 56 | 4 | number of labels if there is `other`, else 0 |
| 64 | 2 + 2 + 2 | length of the keys (start, end) and width |
| 70 | 2 | 1 if sorted, 0 for `notsorted` and `multilabel` |
| 72 | 2 | 1 for pictures with `round` |
| 74 | 2 | 4; for character formats 2 single values, 4 ranges, 14 keys longer than 16 bytes |
| 76 | 1 | `A` |

The header has no further flag for `notsorted` and `multilabel`. Observed with
SAS 9.4M9: `PROC CIMPORT` keeps the order of such ranges, the imported catalog
does not have the flags, also for files of `PROC CPORT`. The reader derives them from the order and from
overlapping ranges.

| Kind (2) | Range |
|---|---|
| 1 | numeric: flags (2), label (4), start (8), end (8) |
| 10 | single value of up to 16 bytes: label (4), value (16) |
| 11 | flags (2), label (4), start (16), end (16) |
| 3 | single value: length (2), label (4), 2 zero bytes, value |
| 4 | flags (2), length of start and end (2 + 2), label (4), start, end |

The label is the number of its record, starting at 0. The flags are 1 low, 2
high, 4 start excluded and 8 end excluded. Labels which no range refers to belong
to `other`.

| Kind (2) | Label |
|---|---|
| 6 | length (2), text |
| 9 | nested format: decimals or 255 (2), width (2), name (32) |
| 5 | numeric informat: 1 `_same_`, 2 `_error_` (2), value (8) |
| 7 | character informat: 1 `_same_`, 2 `_error_` (2), length (2), text |
| 12 | picture: date type, fill, decimal and thousands separator (1 each), position and length of the prefix (2 + 2), at 12 the length of the template (2), at 20 the multiplier (8), at 30 the template and the prefix |
