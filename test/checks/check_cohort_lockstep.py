# SPDX-License-Identifier: Apache-2.0
"""Every per-cohort array of cohort_block is in each lockstep routine that moves a cohort's slot.

A field added to cohort_block but missing from one of the allocate, free, grow, move, reorder or copy
routines is silently left at its old slot, or at its old size, when cohorts are sorted, fused or grown.
The routines are written from src/state/state_fields.toml (scripts/lint/check_state_fields.py), so a
field in the table is in all of them; this check catches a field declared in the type outside the
table. It reads src/state/ed_cohort_state_vars.f90, lists the allocatable components of the type, and
names each one a routine does not mention. A field a routine leaves alone on purpose is in EXEMPT, with
the reason.

usage: check_cohort_lockstep.py <repository root>
"""
import re
import sys
from pathlib import Path

SOURCE = "src/state/ed_cohort_state_vars.f90"
ROUTINES = ["alloc_cohort_block", "free_cohort_block", "copy_cohort_prefix", "move_cohort_block",
            "permute_cohort_fields", "copy_cohort_fields"]
#  routine -> {field: why that routine does not name it}
EXEMPT = {}


def strip(text):
    return "\n".join(line.split("!")[0] for line in text.splitlines())


def block_fields(text):
    """The allocatable components of type cohort_block."""
    m = re.search(r"type\s*::\s*cohort_block\b(.*?)end\s+type\s+cohort_block", text, re.S | re.I)
    body = strip(m.group(1))
    fields = []
    for line in body.splitlines():
        if "allocatable" not in line.lower() or "::" not in line:
            continue
        decl = line.split("::", 1)[1]
        fields += re.findall(r"([A-Za-z_]\w*)\s*\(", decl)
    return fields


def routine_body(text, name):
    m = re.search(r"\n\s*(?:pure\s+|elemental\s+)*subroutine\s+%s\b(.*?)end\s+subroutine\s+%s\b" % (name, name),
                  text, re.S | re.I)
    return strip(m.group(1)) if m else None


def main(root):
    text = (Path(root) / SOURCE).read_text()
    fields = block_fields(text)
    problems = []
    if len(fields) < 50:
        problems.append("found only %d allocatable components in cohort_block: the parser is out of date" % len(fields))
    for name in ROUTINES:
        body = routine_body(text, name)
        if body is None:
            problems.append("routine %s is not in %s" % (name, SOURCE))
            continue
        for f in fields:
            if f in EXEMPT.get(name, {}):
                continue
            if not re.search(r"%%%s\b" % re.escape(f), body):
                problems.append("%s does not mention cohort_block%%%s" % (name, f))
    for p in problems:
        print(p)
    if problems:
        print("%d problem(s). Add the field to the routine, or to EXEMPT with the reason." % len(problems))
        return 1
    print("cohort_block: %d per-cohort arrays in each of %d lockstep routines" % (len(fields), len(ROUTINES)))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
