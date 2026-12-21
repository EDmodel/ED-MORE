# SPDX-License-Identifier: Apache-2.0
"""The fast step allocates only where it says why: in an ensure_ routine, or in a listed routine.

The fast step runs every 15 minutes in every patch, and an allocation inside it costs a heap call,
and under OpenMP a lock, each time. Its code (src/fast_dynamics/integrator and
src/fast_dynamics/processes) allocates in a routine named ensure_*, which allocates only when an
array is missing or the wrong size and so reuses it from step to step; any other routine with an
`allocate` statement is listed in scripts/lint/fast_step_allocations.txt, one "path routine" per
line with the reason after '#'. A new allocation in the fast step must join the list or move into
an ensure_ routine, and a listed routine that no longer allocates must leave the list, so the list
is always the fast step's allocations.
"""
import re

from lintlib import FORTRAN, Problem, fortran_statements

FAST_DIRS = ("src/fast_dynamics/integrator/", "src/fast_dynamics/processes/")
ALLOWLIST = "scripts/lint/fast_step_allocations.txt"
REUSE_PREFIX = "ensure_"
PREFIXES = r"(?:(?:pure|elemental|impure|recursive|module)\s+)*"
TYPED = r"(?:(?:real|integer|logical|complex|character|type|class)\b[^!]*?\s+)?"
START = re.compile(rf"^{PREFIXES}{TYPED}(?:subroutine|function)\s+(\w+)", re.I)
END = re.compile(r"^end\s*(?:subroutine|function)\b", re.I)
ALLOCATE = re.compile(r"(?<![\w%])allocate\s*\(", re.I)


def listed(repo) -> dict:
    """The (path, routine) pairs the list names, with each one's line in it."""
    out = {}
    if not repo.exists(ALLOWLIST):
        return out
    for no, line in enumerate(repo.text(ALLOWLIST).splitlines(), start=1):
        fields = line.split("#", 1)[0].split()
        if len(fields) == 2:
            out[(fields[0], fields[1].lower())] = no
    return out


def allocating_routines(repo):
    """Each (path, routine, line) with an allocate statement in the fast step's code."""
    for path in repo.text_files(FORTRAN):
        if not path.startswith(FAST_DIRS):
            continue
        stack = []
        for no, code, _ in fortran_statements(repo.lines(path)):
            if END.match(code):
                if stack:
                    stack.pop()
                continue
            start = START.match(code)
            if start:
                stack.append(start.group(1).lower())
                continue
            if ALLOCATE.search(code) and stack:
                yield path, stack[-1], no


def check(repo):
    allowed = listed(repo)
    seen = set()
    for path, routine, no in allocating_routines(repo):
        seen.add((path, routine))
        if routine.startswith(REUSE_PREFIX) or (path, routine) in allowed:
            continue
        yield Problem(path, no, f"{routine} allocates inside the fast step: allocate in an {REUSE_PREFIX}* "
                                f"routine that reuses its arrays, or list '{path} {routine}' in {ALLOWLIST} "
                                "with the reason")
    for (path, routine), no in sorted(allowed.items(), key=lambda item: item[1]):
        if (path, routine) not in seen:
            yield Problem(ALLOWLIST, no, f"{path} {routine} no longer allocates: take it off the list")
