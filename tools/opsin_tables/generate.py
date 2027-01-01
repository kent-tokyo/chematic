#!/usr/bin/env python3
"""Turn OPSIN's grammar and token lists into the tables the Rust port reads.

    generate.py RESOURCES_DIR OUT_DIR

RESOURCES_DIR is uk/ac/cam/ch/wwmm/opsin/resources from the OPSIN 2.10.0 jar
(MIT, Copyright Daniel Lowe). The output must not be edited by hand.
"""

from __future__ import annotations

import re
import struct
import sys
import xml.etree.ElementTree as ElementTree
from pathlib import Path

ASCII = 128
NAME_REF = re.compile("%.*?%")


# ---------------------------------------------------------------- regex -> NFA


class Nfa:
    def __init__(self) -> None:
        self.eps: list[list[int]] = []
        self.edges: list[list[tuple[frozenset[int], int]]] = []

    def state(self) -> int:
        self.eps.append([])
        self.edges.append([])
        return len(self.eps) - 1


class Parser:
    """The subset of regular expression syntax that OPSIN's resources use."""

    def __init__(self, text: str, nfa: Nfa, alphabet: int) -> None:
        self.text, self.pos, self.nfa, self.alphabet = text, 0, nfa, alphabet

    def peek(self) -> str:
        return self.text[self.pos] if self.pos < len(self.text) else ""

    def take(self) -> str:
        char = self.peek()
        self.pos += 1
        return char

    def parse(self) -> tuple[int, int]:
        fragment = self.alternation()
        if self.pos != len(self.text):
            raise ValueError(f"trailing text at {self.pos} in {self.text}")
        return fragment

    def alternation(self) -> tuple[int, int]:
        branches = [self.sequence()]
        while self.peek() == "|":
            self.take()
            branches.append(self.sequence())
        if len(branches) == 1:
            return branches[0]
        start, end = self.nfa.state(), self.nfa.state()
        for first, last in branches:
            self.nfa.eps[start].append(first)
            self.nfa.eps[last].append(end)
        return start, end

    def sequence(self) -> tuple[int, int]:
        start = end = self.nfa.state()
        while self.peek() not in ("", "|", ")"):
            first, last = self.repeat()
            self.nfa.eps[end].append(first)
            end = last
        return start, end

    def repeat(self) -> tuple[int, int]:
        begin = self.pos
        first, last = self.atom()
        while self.peek() in ("*", "+", "?", "{"):
            op = self.take()
            if op == "{":
                close = self.text.index("}", self.pos)
                body = self.text[self.pos : close]
                self.pos = close + 1
                low, _, high = body.partition(",")
                low_n = int(low)
                high_n = low_n if "," not in body else (int(high) if high else None)
                atom_text = self.text[begin : self.text.rindex("{", begin, close)]
                first, last = self.counted(atom_text, low_n, high_n)
                continue
            start, end = self.nfa.state(), self.nfa.state()
            self.nfa.eps[start].append(first)
            self.nfa.eps[last].append(end)
            if op in "*?":
                self.nfa.eps[start].append(end)
            if op in "*+":
                self.nfa.eps[last].append(first)
            first, last = start, end
        return first, last

    def counted(self, atom: str, low: int, high: int | None) -> tuple[int, int]:
        text = atom * low
        text += f"({atom})*" if high is None else f"({atom})?" * (high - low)
        sub = Parser(text, self.nfa, self.alphabet)
        return sub.parse()

    def atom(self) -> tuple[int, int]:
        char = self.take()
        if char == "(":
            if self.peek() == "?":
                raise ValueError(f"group extension in {self.text}")
            fragment = self.alternation()
            if self.take() != ")":
                raise ValueError(f"unbalanced group in {self.text}")
            return fragment
        if char == "[":
            return self.chars(self.character_class())
        if char == ".":
            return self.chars(set(range(self.alphabet)))
        if char == "\\":
            return self.chars({ord(self.take())})
        return self.chars({ord(char)})

    def character_class(self) -> set[int]:
        negate = self.peek() == "^"
        if negate:
            self.take()
        chosen: set[int] = set()
        while self.peek() != "]":
            char = self.take()
            if char == "\\":
                char = self.take()
            low = ord(char)
            if self.peek() == "-" and self.text[self.pos + 1] != "]":
                self.take()
                char = self.take()
                if char == "\\":
                    char = self.take()
                chosen.update(range(low, ord(char) + 1))
            else:
                chosen.add(low)
        self.take()
        return set(range(self.alphabet)) - chosen if negate else chosen

    def chars(self, codes: set[int]) -> tuple[int, int]:
        start, end = self.nfa.state(), self.nfa.state()
        self.nfa.edges[start].append((frozenset(codes), end))
        return start, end


# ---------------------------------------------------------------- NFA -> DFA


def closure(nfa: Nfa, states: set[int], cache: dict[int, frozenset[int]]) -> frozenset[int]:
    result: set[int] = set()
    for state in states:
        if state not in cache:
            seen = {state}
            stack = [state]
            while stack:
                for nxt in nfa.eps[stack.pop()]:
                    if nxt not in seen:
                        seen.add(nxt)
                        stack.append(nxt)
            cache[state] = frozenset(seen)
        result |= cache[state]
    return frozenset(result)


def determinise(nfa: Nfa, start: int, accept: int) -> tuple[list[dict[int, int]], list[bool]]:
    cache: dict[int, frozenset[int]] = {}
    first = closure(nfa, {start}, cache)
    index = {first: 0}
    queue = [first]
    table: list[dict[int, int]] = []
    accepting: list[bool] = []
    while len(table) < len(queue):
        current = queue[len(table)]
        moves: dict[int, set[int]] = {}
        for state in current:
            for codes, target in nfa.edges[state]:
                for code in codes:
                    moves.setdefault(code, set()).add(target)
        row: dict[int, int] = {}
        grouped: dict[frozenset[int], int] = {}
        for code, targets in moves.items():
            key = frozenset(targets)
            if key not in grouped:
                merged = closure(nfa, targets, cache)
                if merged not in index:
                    index[merged] = len(queue)
                    queue.append(merged)
                grouped[key] = index[merged]
            row[code] = grouped[key]
        table.append(row)
        accepting.append(accept in current)
    return table, accepting


def minimise(table: list[dict[int, int]], accepting: list[bool]) -> tuple[list[dict[int, int]], list[bool]]:
    """Drop states that cannot reach acceptance, then merge equivalent ones."""
    live = {i for i, a in enumerate(accepting) if a}
    changed = True
    while changed:
        changed = False
        for i, row in enumerate(table):
            if i not in live and any(t in live for t in row.values()):
                live.add(i)
                changed = True
    table = [{c: t for c, t in row.items() if t in live} for row in table]
    block = [1 if a else 0 for a in accepting]
    count = 0
    while True:
        signatures: dict[tuple, int] = {}
        next_block = []
        for i, row in enumerate(table):
            sig = (block[i], tuple(sorted((c, block[t]) for c, t in row.items())))
            next_block.append(signatures.setdefault(sig, len(signatures)))
        block = next_block
        if len(signatures) == count:
            break
        count = len(signatures)
    # Renumber with the start state first, reachable states only.
    order = {block[0]: 0}
    member = {}
    for i in range(len(table)):
        member.setdefault(block[i], i)
    queue = [block[0]]
    out_table: list[dict[int, int]] = []
    out_accept: list[bool] = []
    while len(out_table) < len(queue):
        source = member[queue[len(out_table)]]
        row = {}
        for code, target in sorted(table[source].items()):
            b = block[target]
            if b not in order:
                order[b] = len(queue)
                queue.append(b)
            row[code] = order[b]
        out_table.append(row)
        out_accept.append(accepting[source])
    return out_table, out_accept


def compile_regex(text: str, alphabet: int = ASCII) -> tuple[list[dict[int, int]], list[bool]]:
    nfa = Nfa()
    start, end = Parser(text, nfa, alphabet).parse()
    return minimise(*determinise(nfa, start, end))


# ---------------------------------------------------------------- resources


def expand(value: str, known: dict[str, str], source: str) -> str:
    def replace(match: re.Match) -> str:
        if match.group() not in known:
            raise ValueError(f"{match.group()} missing in {source}")
        return known[match.group()]

    return NAME_REF.sub(replace, value)


def grammar(resources: Path) -> str:
    known: dict[str, str] = {}
    for node in ElementTree.parse(resources / "regexes.xml").getroot().iter("regex"):
        known[node.get("name")] = expand(node.get("value"), known, "regexes.xml")
    return known["%chemical%"]


class Elements:
    """The distinct (tag name, attributes) pairs that tokens stand for."""

    def __init__(self) -> None:
        self.index: dict[tuple, int] = {}
        self.list: list[tuple] = []

    def add(self, tag: str, attributes: list[tuple[str, str]]) -> int:
        key = (tag, tuple(attributes))
        if key not in self.index:
            self.index[key] = len(self.list)
            self.list.append(key)
        return self.index[key]


IGNORED = 0xFFFF


def split_tokens(text: str) -> list[str]:
    parts, current, i = [], [], 0
    while i < len(text):
        char = text[i]
        if char == "\\":
            i += 1
            char = text[i]
        elif char == "|":
            parts.append("".join(current))
            current = []
            i += 1
            continue
        current.append(char)
        i += 1
    parts.append("".join(current))
    return parts


def token_lists(resources: Path, elements: Elements) -> dict[str, dict[str, int]]:
    """symbol -> token text -> element (or IGNORED)."""
    symbols: dict[str, dict[str, int]] = {}
    index = ElementTree.parse(resources / "index.xml").getroot()
    for name in index.iter("tokenFile"):
        root = ElementTree.parse(resources / name.text).getroot()
        # Backport the glycidic acid numbering from OPSIN 0e46f0f.
        # The carboxyl carbon is 1, the oxirane carbons are 2 and 3.
        if name.text == "carboxylicAcids.xml":
            for token in root.iter("token"):
                if token.text == "glycid" and token.get("value") == "CC1CO1":
                    token.attrib.setdefault("labels", "1/2/3/")
        lists = [root] if root.tag == "tokenList" else root.iter("tokenList")
        for token_list in lists:
            attributes = dict(token_list.attrib)
            tag = attributes.pop("tagname")
            symbol = attributes.pop("symbol")[0]
            ignored = attributes.pop("ignoreWhenWritingXML", "no") == "yes"
            base = [(k, attributes[k]) for k in ("type", "subType") if k in attributes]
            if set(attributes) - {"type", "subType"}:
                raise ValueError(f"unexpected token list attribute in {name.text}")
            for token in token_list.iter("token"):
                element = IGNORED
                if not ignored:
                    element = elements.add(tag, base + list(token.attrib.items()))
                for text in split_tokens("".join(token.itertext())):
                    symbols.setdefault(symbol, {})[text] = element
    return symbols


def regex_tokens(resources: Path, elements: Elements) -> dict[str, tuple[int, str | None]]:
    """symbol -> (element or IGNORED, regex, or None for the two lookarounds)."""
    known: dict[str, str] = {}
    symbols: dict[str, tuple[int, str | None]] = {}
    for node in ElementTree.parse(resources / "regexTokens.xml").getroot():
        if node.tag not in ("regex", "regexToken"):
            continue
        value = expand(node.get("regex"), known, "regexTokens.xml")
        if node.tag == "regex":
            known[node.get("name")] = value
            continue
        symbol = node.get("symbol")[0]
        element = IGNORED
        if node.get("ignoreWhenWritingXML") != "yes":
            attributes = [
                (k, node.get(k)) for k in ("type", "subType", "value") if node.get(k) is not None
            ]
            element = elements.add(node.get("tagname"), attributes)
        if symbol in symbols:
            raise ValueError(f"two regexes for {symbol}")
        symbols[symbol] = (element, value if node.get("determinise") == "yes" else None)
    return symbols


# ---------------------------------------------------------------- encoding


class Writer:
    def __init__(self) -> None:
        self.data = bytearray()

    def u8(self, value: int) -> None:
        self.data += struct.pack("<B", value)

    def u16(self, value: int) -> None:
        self.data += struct.pack("<H", value)

    def u32(self, value: int) -> None:
        self.data += struct.pack("<I", value)

    def text(self, value: str) -> None:
        raw = value.encode()
        self.u16(len(raw))
        self.data += raw

    def dfa(self, table: list[dict[int, int]], accepting: list[bool]) -> None:
        """Per state: accept flag, then runs of (first code, last code, target)."""
        self.u16(len(table))
        for row, accept in zip(table, accepting):
            self.u8(int(accept))
            runs: list[list[int]] = []
            for code, target in sorted(row.items()):
                if runs and runs[-1][1] + 1 == code and runs[-1][2] == target:
                    runs[-1][1] = code
                else:
                    runs.append([code, code, target])
            self.u16(len(runs))
            for low, high, target in runs:
                self.u16(low)
                self.u16(high)
                self.u16(target)


def lexicon(resources: Path) -> bytes:
    elements = Elements()
    lists = token_lists(resources, elements)
    regexes = regex_tokens(resources, elements)
    table, accepting = compile_regex(grammar(resources), alphabet=0x110000)
    # Symbols in code order, which is the order OPSIN tries them in.
    symbols = sorted({chr(c) for row in table for c in row})
    missing = [s for s in set(lists) | set(regexes) if s not in symbols]
    if missing:
        raise ValueError(f"symbols not in the grammar: {missing}")
    number = {ord(s): i for i, s in enumerate(symbols)}

    out = Writer()
    out.u16(len(elements.list))
    for tag, attributes in elements.list:
        out.text(tag)
        out.u8(len(attributes))
        for key, value in attributes:
            out.text(key)
            out.text(value)
    out.u16(len(symbols))
    for symbol in symbols:
        out.u32(ord(symbol))
        tokens = lists.get(symbol, {})
        out.u32(len(tokens))
        for text, element in sorted(tokens.items()):
            out.text(text)
            out.u16(element)
        element, regex = regexes.get(symbol, (IGNORED, None))
        kind = 0 if symbol not in regexes else (1 if regex is not None else 2)
        out.u8(kind)
        out.u16(element)
        if kind == 1:
            out.dfa(*compile_regex(regex))
    out.dfa([{number[c]: t for c, t in row.items()} for row in table], accepting)
    return bytes(out.data)


# ---------------------------------------------------------------- word rules

# The `endsWithRegex` values of wordRules.xml, spelled out.
BRACKETS = r"[\]\)\}]*"


def endings(*suffixes: str) -> str:
    quoted = ", ".join(f'"{s}"' for s in suffixes)
    return f"Pattern::Endings(&[{quoted}])"


PATTERNS = {
    "(triyl|tetrayl|pentayl|hexayl|heptayl|octayl|nonayl|decayl)" + BRACKETS: endings(
        "triyl", "tetrayl", "pentayl", "hexayl", "heptayl", "octayl", "nonayl", "decayl"
    ),
    "(diyl|triyl|tetrayl|pentayl|hexayl|heptayl|octayl|nonayl|decayl)" + BRACKETS: endings(
        "diyl", "triyl", "tetrayl", "pentayl", "hexayl", "heptayl", "octayl", "nonayl", "decayl"
    ),
    "amid[e]?" + BRACKETS: endings("amid", "amide"),
    "(diyl|ylen[e]?)" + BRACKETS: endings("diyl", "ylen", "ylene"),
    "ol" + BRACKETS: endings("ol"),
    "(?<!ic|ous)": "Pattern::NotIcOrOus",
    "^(N,N-)?diacet(ic[ ]?acid|at[e]?)": "Pattern::Diacetic",
}


def camel(name: str) -> str:
    return name[0].upper() + name[1:]


def word_rules(resources: Path) -> str:
    out = [
        "//! wordRules.xml of OPSIN 2.10.0 (MIT, Copyright Daniel Lowe).",
        "//! Generated by `tools/opsin_tables/generate.py`; do not edit.",
        "",
        "use super::word_rules::{EndsWith, Pattern, Rule, WordDescription};",
        "use super::words::WordType;",
        "",
        "#[rustfmt::skip]",
        "pub(super) const WORD_RULES: &[Rule] = &[",
    ]
    fields = {
        "value": "value",
        "functionalGroupType": "functional_type",
        "functionalGroupSubType": "functional_subtype",
        "endsWithGroupType": "group_type",
        "endsWithGroupSubType": "group_subtype",
    }
    for rule in ElementTree.parse(resources / "wordRules.xml").getroot().iter("wordRule"):
        out.append(f'    Rule {{ name: "{rule.get("name")}", kind: "{rule.get("type")}", words: &[')
        for word in rule.iter("word"):
            attributes = dict(word.attrib)
            parts = [f"kind: WordType::{camel(attributes.pop('type'))}"]
            for key, field in fields.items():
                if key in attributes:
                    parts.append(f'{field}: Some("{attributes.pop(key)}")')
            if "endsWith" in attributes:
                parts.append(f"ends_with: Some(EndsWith::{camel(attributes.pop('endsWith'))})")
            if "endsWithRegex" in attributes:
                parts.append(f"pattern: Some({PATTERNS[attributes.pop('endsWithRegex')]})")
            if attributes:
                raise ValueError(f"unexpected word attribute {attributes}")
            out.append(f"        WordDescription {{ {', '.join(parts)}, ..WordDescription::ANY }},")
        out.append("    ] },")
    out += ["];", ""]
    return "\n".join(out)


def suffix_rules(resources: Path) -> str:
    rules = {}
    for rule in ElementTree.parse(resources / "suffixRules.xml").getroot().iter("rule"):
        tags = []
        for tag in rule:
            attributes = ", ".join(f'("{k}", "{v}")' for k, v in tag.attrib.items())
            tags.append(f'("{tag.tag}", &[{attributes}])')
        rules[rule.get("value")] = ", ".join(tags)
    names = list(rules)
    out = [
        "//! Generated by tools/opsin_tables/generate.py from OPSIN's suffixRules.xml",
        "//! and suffixApplicability.xml. Do not edit.",
        "",
        "use super::suffix_rules::{Applicable, Tag};",
        "",
        "#[rustfmt::skip]",
        "pub(super) const RULES: &[&[Tag]] = &[",
    ]
    out += [f"    &[{rules[name]}]," for name in names]
    out += ["];", "", "#[rustfmt::skip]", "pub(super) const APPLICABILITY: &[(&str, &[Applicable])] = &["]
    for group in ElementTree.parse(resources / "suffixApplicability.xml").getroot().iter("groupType"):
        out.append(f'    ("{group.get("type")}", &[')
        for suffix in group.iter("suffix"):
            subtype = suffix.get("subType")
            subtype = f'Some("{subtype}")' if subtype else "None"
            out.append(f'        ("{suffix.get("value")}", {subtype}, {names.index(suffix.text)}),')
        out.append("    ]),")
    out += ["];", ""]
    return "\n".join(out)


def main() -> None:
    resources, out_dir = Path(sys.argv[1]), Path(sys.argv[2])
    (out_dir / "word_rule_table.rs").write_text(word_rules(resources))
    (out_dir / "suffix_table.rs").write_text(suffix_rules(resources))
    blob = lexicon(resources)
    (out_dir / "lexicon.bin").write_bytes(blob)
    print(f"lexicon.bin {len(blob)} bytes")


if __name__ == "__main__":
    main()
