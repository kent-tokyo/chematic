# chemilva-mhlw

Generate, convert, validate and render SDS documents in the Japanese MHLW data
exchange format. Ported from [`sdsforge-core`](https://github.com/kent-tokyo/sdsforge)
0.6.0 (commit `8c4d441`). It does not decide legal compliance or a product
classification; review every generated or extracted document.

This is a different document model from `chemilva-sds`: `SdsRoot` here follows
the MHLW item definitions, and the two validators are independent.

## What uses the network

| Function | Sends |
|---|---|
| LLM conversion and `assist` | the source document's content to the chosen LLM provider |
| URL input | a request to that URL |
| CAS enrichment | CAS numbers only, to PubChem |

Validation, generation without enrichment, HTML/DOCX/PDF rendering and text
extraction from local files run offline.

## Differences from sdsforge-core

- The `chematic-normalization` feature and `ChematicNormalizer` are not ported.
  `ChemicalNormalizer` and `UnavailableNormalizer` remain.
- PDF rendering needs a system CJK font, and uses `harumi` 0.4: `harumi` 1.x
  could not subset the CFF
  font tried (Hiragino). Other CFF fonts, such as Noto Sans CJK, were not tested.
