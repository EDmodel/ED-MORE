# SPDX-License-Identifier: Apache-2.0
"""The post-hoc adjustments and their table in docs/science/numerical_scheme.md name the same entries.

Every post-hoc adjustment the fast step makes is recorded through one list in
src/share/ed_numerics_diagnostics.f90, one ADJ_* entry each; the table in the numerical scheme's
section on the adjustments gives each entry's trigger, where its amount goes, the ledger term
that carries it, and the entry itself. The two drift apart unnoticed, as the adjustments did
before there was one list, unless something compares them. So this check does: every ADJ_* entry
has a row in the table, every row of the table names one ADJ_* entry, and that entry exists.
"""
import re

from lintlib import Problem, fortran_statements

ENTRIES = "src/share/ed_numerics_diagnostics.f90"
DOC = "docs/science/numerical_scheme.md"
SECTION = re.compile(r"^#+\s.*\bpost-hoc adjustments\b", re.I)
HEADING = re.compile(r"^(#+)\s")
ENTRY = re.compile(r"\b(ADJ_[A-Z0-9_]+)\s*=", re.I)
NAMED = re.compile(r"\bADJ_[A-Z0-9_]+\b")
SEPARATOR = re.compile(r"^\|?\s*:?-{3,}")


def entries(repo) -> dict:
    """The ADJ_* entries, with each one's line."""
    out = {}
    for no, code, _ in fortran_statements(repo.lines(ENTRIES)):
        if re.search(r"\bparameter\b", code, re.I):
            for m in ENTRY.finditer(code):
                out.setdefault(m.group(1).upper(), no)
    return out


def table_rows(repo):
    """(line, text) of each body row of the first table in the adjustments' section of the doc."""
    lines = repo.lines(DOC)
    level, in_table, rows = None, False, []
    for no, line in enumerate(lines, start=1):
        heading = HEADING.match(line)
        if level is None:
            if heading and SECTION.match(line):
                level = len(heading.group(1))
            continue
        if heading and len(heading.group(1)) <= level:
            break
        if line.startswith("|"):
            in_table = True
            rows.append((no, line))
        elif in_table:
            break
    return rows[2:] if len(rows) >= 2 and SEPARATOR.match(rows[1][1]) else rows


def check(repo):
    if not (repo.exists(ENTRIES) and repo.exists(DOC)):
        return
    known = entries(repo)
    rows = table_rows(repo)
    if not rows:
        yield Problem(DOC, 0, "no table of the post-hoc adjustments: a section headed '... post-hoc adjustments' "
                              f"with one row per ADJ_* entry of {ENTRIES}")
        return
    in_table = set()
    for no, row in rows:
        named = set(NAMED.findall(row))
        if len(named) != 1:
            yield Problem(DOC, no, "a row of the adjustments' table names no ADJ_* entry, or more than one")
        for name in named:
            in_table.add(name)
            if name not in known:
                yield Problem(DOC, no, f"{name} is not an entry of {ENTRIES}")
    for name, no in sorted(known.items(), key=lambda item: item[1]):
        if name not in in_table:
            yield Problem(ENTRIES, no, f"{name} has no row in the adjustments' table in {DOC}")
