"""Wrong steps put into sdf_validate.rs; `sdf-check` must report each one.

Usage: mutants.py count | apply INDEX FILE | expect INDEX
"""

import sys
from pathlib import Path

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
]


def main() -> None:
    command = sys.argv[1]
    if command == "count":
        print(len(MUTANTS))
        return
    name, old, new, expect = MUTANTS[int(sys.argv[2])]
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
