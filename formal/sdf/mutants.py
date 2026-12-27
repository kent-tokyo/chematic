"""Wrong steps put into the SDF splitters; `sdf-check` must report each one.

Usage: mutants.py count | file INDEX | apply INDEX FILE | expect INDEX
"""

import sys
from pathlib import Path

VALIDATE = "crates/chematic-mol/src/sdf_validate.rs"
SDF = "crates/chematic-mol/src/sdf.rs"
DATASET = "crates/chematic-mol/src/sdf/dataset.rs"

MUTANTS = [
    (
        "a terminator may have trailing spaces",
        'let terminator = content == b"$$$$";',
        'let terminator = content.trim_ascii_end() == b"$$$$";',
        "records-mismatch",
    ),
    (
        "CRLF terminators are missed",
        "let content = content.strip_suffix(b\"\\r\").unwrap_or(content);",
        "let content = content;",
        "records-mismatch",
    ),
    (
        "a blank tail is dropped",
        "Some(held) => held.raw.extend_from_slice(&block.bytes),",
        "Some(_) => {}",
        "records-mismatch",
    ),
    (
        "the checkpoint skips the held record",
        "byte_offset: held.byte_offset,",
        "byte_offset: self.offset,",
        "checkpoint-mismatch",
    ),
    (
        "a resumed run restarts its numbering",
        "next_index: checkpoint.next_index,",
        "next_index: 0,",
        "resume-mismatch",
    ),
    (
        "the stream reader takes a padded terminator",
        "            if trimmed == b\"$$$$\" {",
        "            if trimmed.trim_ascii_end() == b\"$$$$\" {",
        "reader-mismatch",
        SDF,
    ),
    (
        "the indexed dataset takes an indented terminator",
        "        if content == b\"$$$$\" {",
        "        if content.trim_ascii_start() == b\"$$$$\" {",
        "reader-mismatch",
        DATASET,
    ),
]


def main() -> None:
    command = sys.argv[1]
    if command == "count":
        print(len(MUTANTS))
        return
    name, old, new, expect, *file = MUTANTS[int(sys.argv[2])]
    if command == "file":
        print(file[0] if file else VALIDATE)
        return
    if command == "expect":
        print(expect)
        return
    path = Path(sys.argv[3])
    source = path.read_text()
    if source.count(old) != 1:
        sys.exit(f"mutant {name!r}: expected one match, found {source.count(old)}")
    path.write_text(source.replace(old, new))
    print(name)


if __name__ == "__main__":
    main()
