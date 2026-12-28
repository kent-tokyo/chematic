# chemilva-mhlw

Generate, convert, validate and render SDS documents in the Japanese MHLW data
exchange format. Ported from [`sdsforge-core`](https://github.com/kent-tokyo/sdsforge)
0.6.0 (commit `8c4d441`). It does not decide legal compliance or a product
classification; review every generated or extracted document.

This is a different document model from `chemilva-sds`: `SdsRoot` here follows
the MHLW item definitions, and the two validators are independent.

Needs Rust 1.89 (the rest of Chemilva and chematic need 1.88).

## File formats

| Direction | Formats |
|---|---|
| Read | PDF; DOCX, DOCM, ODT, RTF, PPTX; XLSX, XLS, XLSM, XLSB, ODS, CSV, TSV; TXT, Markdown, HTML, URL; PNG, JPEG, TIFF |
| Write | MHLW JSON, DOCX, HTML, PDF, Markdown, plain text, XLSX |

Text, CSV and HTML files may use UTF-8, UTF-16 with a byte order mark,
Shift_JIS, EUC-JP, ISO-2022-JP, GBK, Big5 or EUC-KR. The encoding is guessed
when the file is not UTF-8. Images and scanned PDFs need the `tesseract`
command with the `jpn` and `eng` data. RTF text is decoded with the document's
code page; per-font character sets are not read. PPTX speaker notes and legacy
`.doc` files are not read.

## What uses the network

| Function | Sends |
|---|---|
| LLM conversion and `assist` | the source document's content to the chosen LLM provider |
| URL input | a request to that URL |
| CAS enrichment | CAS numbers only, to PubChem |

Validation, generation without enrichment, rendering and text extraction from
local files run offline.

## Differences from sdsforge-core

- The `chematic-normalization` feature and `ChematicNormalizer` are not ported.
  `ChemicalNormalizer` and `UnavailableNormalizer` remain.
- PDF rendering needs a system CJK font with TrueType outlines (Arial Unicode
  on macOS, Meiryo on Windows, IPA Gothic on Linux). `harumi` cannot embed CFF
  fonts such as Hiragino or Noto Sans CJK. The PDF lists each field as a
  `key: value` line; `sdsforge` drew them in tables.
## Source

`SdsRoot` and the related types were generated from the item-definition workbook
of the Japanese Ministry of Health, Labour and Welfare's SDS data exchange
format, and then edited. 出典：厚生労働省ホームページ (<https://www.mhlw.go.jp/>),
used under the [Public Data License 1.0](https://www.mhlw.go.jp/chosakuken/index.html).
This library is not made or endorsed by the Ministry.
