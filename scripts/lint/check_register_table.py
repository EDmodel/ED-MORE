# SPDX-License-Identifier: Apache-2.0
"""The numerics register and its table in docs/science/numerical_scheme.md name the same entries.

Every post-hoc correction the fast step makes reports through one register,
src/share/ed_correction_register.f90, one FIX_* entry each; the table in the numerical scheme's
section on the register gives each entry's trigger, where its amount goes, the ledger term that
carries it, and the entry itself. The two drift apart unnoticed, as the corrections did before
there was one list, unless something compares them. So this check does: every FIX_* entry has a
row in the table, every row of the table names one FIX_* entry, and that entry exists.
"""
import re

from lintlib import Problem, fortran_statements

REGISTER = "src/share/ed_correction_register.f90"
DOC = "docs/science/numerical_scheme.md"
SECTION = re.compile(r"^#+\s.*\bnumerics register\b", re.I)
HEADING = re.compile(r"^(#+)\s")
ENTRY = re.compile(r"\b(FIX_[A-Z0-9_]+)\s*=", re.I)
NAMED = re.compile(r"\bFIX_[A-Z0-9_]+\b")
SEPARATOR = re.compile(r"^\|?\s*:?-{3,}")


def entries(repo) -> dict:
    """The register's FIX_* entries, with each one's line."""
    out = {}
    for no, code, _ in fortran_statements(repo.lines(REGISTER)):
        if re.search(r"\bparameter\b", code, re.I):
            for m in ENTRY.finditer(code):
                out.setdefault(m.group(1).upper(), no)
    return out


def table_rows(repo):
    """(line, text) of each body row of the first table in the register's section of the doc."""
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
    if not (repo.exists(REGISTER) and repo.exists(DOC)):
        return
    known = entries(repo)
    rows = table_rows(repo)
    if not rows:
        yield Problem(DOC, 0, "no table of the numerics register: a section headed '... numerics register' "
                              f"with one row per FIX_* entry of {REGISTER}")
        return
    in_table = set()
    for no, row in rows:
        named = set(NAMED.findall(row))
        if len(named) != 1:
            yield Problem(DOC, no, "a row of the register's table names no FIX_* entry, or more than one")
        for name in named:
            in_table.add(name)
            if name not in known:
                yield Problem(DOC, no, f"{name} is not an entry of {REGISTER}")
    for name, no in sorted(known.items(), key=lambda item: item[1]):
        if name not in in_table:
            yield Problem(REGISTER, no, f"{name} has no row in the register's table in {DOC}")
