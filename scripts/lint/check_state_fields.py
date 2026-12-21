#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""The state blocks' field lists are written from src/state/state_fields.toml and agree with it.

A cohort or a patch is a slot in a block of arrays, one per field, and every structural change --
a sort, a fusion, a compaction, a grow -- moves all of them, so the routines that do it list every
field: the type, allocate, free, grow, move, permute, copy, and the cohorts' part of the state file.
A field missing from one list is silently wrong, the next time a block grows or is sorted. These
lists are written from one table, between GENERATED markers, so a new field is one entry in the
table; this check writes them again and fails where the code differs, a hand edit between the
markers or a table edit not yet written out. After editing the table, write the code with

    python3 scripts/lint/check_state_fields.py --write
"""
import argparse
import re
import sys
import tomllib
from dataclasses import dataclass, field
from pathlib import Path

from lintlib import Problem

TABLE = "src/state/state_fields.toml"
COHORT_F90 = "src/state/ed_cohort_state_vars.f90"
PATCH_F90 = "src/state/ed_patch_state_vars.f90"
RESTART_F90 = "src/io/init/ed_init_restart.f90"

WRITER = "scripts/lint/check_state_fields.py --write"
AMP_COLUMN = 113          # continuation ampersands line up here, as in the hand-written code
LIMIT = 132               # the free-form line limit (check_line_length)

FIELD_KEYS = {"type", "lead", "comment", "note", "unset", "permute", "restart", "name", "long_name", "units"}
SECTION_KEYS = {"title", "detail", "note", "fields"}
RESTART_KINDS = ("state", "derived", "by_hand")
#--- The state file's dimension for a leading size.
FILE_DIM = {"nwin": "d%growth_window"}


class TableError(ValueError):
    """The table is malformed: a key or a value the generator does not know."""


@dataclass
class Field:
    name: str
    type: str = "real"
    lead: str = ""
    comment: str = ""
    note: str = ""
    unset: str = ""
    permute: bool = True
    restart: str = ""
    file_name: str = ""
    long_name: str = ""
    units: str = ""

    @property
    def intrinsic(self) -> bool:
        return self.type in ("real", "integer")

    @property
    def decl(self) -> str:
        return {"real": "real(wp)", "integer": "integer(ik)"}.get(self.type, f"type({self.type})")

    @property
    def unset_value(self) -> str:
        if self.unset or not self.intrinsic:
            return self.unset
        return "0_ik" if self.type == "integer" else "0.0_wp"

    def at(self, slots: str) -> str:
        """The field at the given slots: name(slots), or name(:, slots) with a leading size."""
        return f"{self.name}(:, {slots})" if self.lead else f"{self.name}({slots})"


@dataclass
class Section:
    number: int
    title: str
    detail: str = ""
    note: str = ""
    fields: list = field(default_factory=list)


@dataclass
class Block:
    key: str            # the table's name for it, and the variable the routines name it by
    type_name: str      # its derived type
    guard: str          # the field whose allocation says the block is allocated
    sections: list

    @property
    def fields(self) -> list:
        return [f for s in self.sections for f in s.fields]

    @property
    def leads(self) -> list:
        out = []
        for f in self.fields:
            if f.lead and f.lead not in out:
                out.append(f.lead)
        return out


BLOCKS = {"cohort": ("cohort_block", "nplant"), "patch": ("patch_block", "area")}
PLURAL = {"cohort": "cohorts", "patch": "patches"}


def load(text: str) -> dict:
    """The blocks the table describes, by name."""
    data = tomllib.loads(text)
    unknown = set(data) - set(BLOCKS)
    if unknown:
        raise TableError(f"unknown blocks {sorted(unknown)}; the table holds {sorted(BLOCKS)}")
    blocks = {}
    for key, (type_name, guard) in BLOCKS.items():
        sections = []
        for number, raw in enumerate(data.get(key, []), start=1):
            bad = set(raw) - SECTION_KEYS
            if bad or "title" not in raw:
                raise TableError(f"{key} section {number}: needs a title; unknown keys {sorted(bad)}")
            sec = Section(number, raw["title"], raw.get("detail", ""), raw.get("note", "").strip())
            for name, spec in raw.get("fields", {}).items():
                sec.fields.append(make_field(key, name, spec))
            sections.append(sec)
        blocks[key] = Block(key, type_name, guard, sections)
        names = [f.name for f in blocks[key].fields]
        if names and guard not in names:
            raise TableError(f"{key}: the field {guard}, which says the block is allocated, is missing")
    return blocks


def make_field(key: str, name: str, spec: dict) -> Field:
    bad = set(spec) - FIELD_KEYS
    if bad:
        raise TableError(f"{key}.{name}: unknown keys {sorted(bad)}")
    if not re.fullmatch(r"[a-z][a-z0-9_]*", name):
        raise TableError(f"{key}.{name}: not a Fortran name")
    f = Field(name, type=spec.get("type", "real"), lead=spec.get("lead", ""), comment=spec.get("comment", ""),
              note=spec.get("note", "").strip(), unset=spec.get("unset", ""), permute=spec.get("permute", True),
              restart=spec.get("restart", ""), file_name=spec.get("name", ""), long_name=spec.get("long_name", ""),
              units=spec.get("units", ""))
    if not (f.intrinsic or re.fullmatch(r"[a-z][a-z0-9_]*_t", f.type)):
        raise TableError(f"{key}.{name}: type is real, integer or a derived type's name (ending _t)")
    if f.restart:
        if key != "cohort":
            raise TableError(f"{key}.{name}: only cohort fields are written to the state file from the table")
        if f.restart not in RESTART_KINDS:
            raise TableError(f"{key}.{name}: restart is one of {RESTART_KINDS}")
        if not f.long_name:
            raise TableError(f"{key}.{name}: a field in the state file needs a long_name")
        if f.lead and f.lead not in FILE_DIM:
            raise TableError(f"{key}.{name}: the state file has no dimension for {f.lead}")
        if f.lead and (f.restart == "state" or f.type == "integer"):
            raise TableError(f"{key}.{name}: a field with a leading size is real and read by hand")
        f.file_name = f.file_name or f"{name}_co"
    elif f.file_name or f.long_name or f.units:
        raise TableError(f"{key}.{name}: name, long_name and units need restart")
    return f


#--- FORTRAN TEXT

def continued(lines: list) -> list:
    """Lines of one statement, each but the last ended by an ampersand at AMP_COLUMN."""
    out = []
    for i, line in enumerate(lines):
        if i < len(lines) - 1:
            line = line.ljust(AMP_COLUMN - 1) + " &" if len(line) < AMP_COLUMN - 1 else line + " &"
        out.append(line)
    return out


def call_list(indent: str, head: str, items: list, tail: str = ")") -> list:
    """head + the items, comma-separated, wrapped under the first item, + tail."""
    pad = indent + " " * len(head)
    lines, line = [], indent + head
    for i, item in enumerate(items):
        piece = item + (", " if i < len(items) - 1 else tail)
        if line.strip() and line != indent + head and len(line + piece.rstrip()) > AMP_COLUMN - 2:
            lines.append(line.rstrip())
            line = pad
        line += piece
    lines.append(line.rstrip())
    return continued(lines)


def comment_block(indent: str, text: str) -> list:
    rows = text.split("\n")
    return [f"{indent}!---~---", f"{indent}!   {rows[0]}"] + [f"{indent}! {r}" for r in rows[1:]] + [f"{indent}!---~---"]


def aligned(indent: str, pairs: list) -> list:
    """`left = right` lines with the equals signs lined up."""
    width = max(len(left) for left, _ in pairs)
    return [f"{indent}{left.ljust(width)} = {right}" for left, right in pairs]


def section_head(indent: str, sec: Section) -> str:
    return f"{indent}!--- {sec.number}. {sec.title}"


#--- THE TYPE

def render_type(block: Block) -> list:
    ind = " " * 6
    out = []
    intrinsic = max((len(f.decl) + 1 for f in block.fields if f.intrinsic), default=0)
    for sec in block.sections:
        head = f"{ind}!--- {sec.number}. {sec.title.upper()}"
        if sec.detail:
            head += (" " if sec.detail.startswith("(") else ": ") + sec.detail
        out.append(head)
        if sec.note:
            out += comment_block(ind, sec.note)
        kinds = max([intrinsic] + [len(f.decl) + 1 for f in sec.fields])
        names = max(len(f.name) + (5 if f.lead else 3) for f in sec.fields)
        for f in sec.fields:
            if f.note:
                out += comment_block(ind, f.note)
            dims = "(:,:)" if f.lead else "(:)"
            line = f"{ind}{(f.decl + ',').ljust(kinds)} allocatable :: {(f.name + dims).ljust(names)}"
            out.append(f"{line}  ! {f.comment}" if f.comment else line.rstrip())
    return out


#--- THE LOCKSTEP ROUTINES

def render_lockstep(block: Block) -> list:
    b, t = block.key, block.type_name
    ind, body = " " * 3, " " * 6
    tdecl = f"type({t}),"
    width = max(len(tdecl), len("integer(ik),"))
    out = []

    #--- allocate
    leads = block.leads
    derived = ", a derived type's at its own defaults" if any(not f.intrinsic for f in block.fields) else ""
    out.append(f"{ind}!--- Allocate a block of `cap` {PLURAL[b]}, every slot at its unset value{derived}.")
    out.append(f"{ind}subroutine alloc_{b}_block({', '.join([b, 'cap'] + leads)})")
    out.append(f"{body}{tdecl.ljust(width)} intent(inout) :: {b}")
    out.append(f"{body}{'integer(ik),'.ljust(width)} intent(in)    :: {', '.join(['cap'] + leads)}")
    out.append(f"{body}{b}%cap = cap")
    out.append(f"{body}{b}%n = 0_ik")
    for sec in block.sections:
        out.append(section_head(body, sec))
        items = [f"{b}%{f.name}({f.lead + ', ' if f.lead else ''}cap)" for f in sec.fields]
        out += call_list(body, "allocate(", items)
        sets = [(f"{b}%{f.name}", f.unset_value) for f in sec.fields if f.unset_value]
        if sets:
            out += aligned(body, sets)
    out.append(f"{ind}end subroutine alloc_{b}_block")
    out.append("")

    #--- free
    out.append(f"{ind}!--- Free every per-{b} array.")
    out.append(f"{ind}subroutine free_{b}_block({b})")
    out.append(f"{body}type({t}), intent(inout) :: {b}")
    out.append(f"{body}{b}%n = 0_ik")
    out.append(f"{body}{b}%cap = 0_ik")
    out.append(f"{body}if (.not. allocated({b}%{block.guard})) return")
    out += call_list(body, "deallocate(", [f"{b}%{f.name}" for f in block.fields])
    out.append(f"{ind}end subroutine free_{b}_block")
    out.append("")

    #--- move
    out.append(f"{ind}!--- Move every per-{b} array from src into dst, with the counts; src's are left unallocated.")
    out.append(f"{ind}subroutine move_{b}_block(src, dst)")
    out.append(f"{body}type({t}), intent(inout) :: src, dst")
    out.append(f"{body}dst%n = src%n")
    out.append(f"{body}dst%cap = src%cap")
    for sec in block.sections:
        out.append(section_head(body, sec))
        out += [f"{body}call move_alloc(src%{f.name}, dst%{f.name})" for f in sec.fields]
    out.append(f"{ind}end subroutine move_{b}_block")
    out.append("")

    #--- copy a prefix
    out.append(f"{ind}!--- Copy slots 1:m of every per-{b} field from src to dst (a block that grows).")
    out.append(f"{ind}subroutine copy_{b}_prefix(dst, src, m)")
    out.append(f"{body}{tdecl.ljust(width)} intent(inout) :: dst")
    out.append(f"{body}{tdecl.ljust(width)} intent(in)    :: src")
    out.append(f"{body}{'integer(ik),'.ljust(width)} intent(in)    :: m")
    for sec in block.sections:
        out.append(section_head(body, sec))
        out += aligned(body, [(f"dst%{f.at('1:m')}", f"src%{f.at('1:m')}") for f in sec.fields])
    out.append(f"{ind}end subroutine copy_{b}_prefix")
    out.append("")

    #--- permute a window
    out += [f"{ind}!---~---",
            f"{ind}!   Put old slot perm(k) at slot k, for k = lo..hi, in every per-{b} field that moves with its",
            f"{ind}! slot. A vector subscript on the right is evaluated first, so the permutation is safe in place.",
            f"{ind}!---~---"]
    out.append(f"{ind}subroutine permute_{b}_fields({b}, perm, lo, hi)")
    out.append(f"{body}{tdecl.ljust(width)} intent(inout) :: {b}")
    out.append(f"{body}{'integer(ik),'.ljust(width)} intent(in)    :: perm(:), lo, hi")
    for sec in block.sections:
        moved = [f for f in sec.fields if f.permute]
        if not moved:
            continue
        out.append(section_head(body, sec))
        out += aligned(body, [(f"{b}%{f.at('lo:hi')}", f"{b}%{f.at('perm(lo:hi)')}") for f in moved])
    out.append(f"{ind}end subroutine permute_{b}_fields")

    #--- copy a slot (the cohorts: a split)
    if b == "cohort":
        out.append("")
        out.append(f"{ind}!--- Copy every per-{b} field of slot src to slot dst.")
        out.append(f"{ind}subroutine copy_{b}_fields({b}, dst, src)")
        out.append(f"{body}{tdecl.ljust(width)} intent(inout) :: {b}")
        out.append(f"{body}{'integer(ik),'.ljust(width)} intent(in)    :: dst, src")
        for sec in block.sections:
            out.append(section_head(body, sec))
            out += aligned(body, [(f"{b}%{f.at('dst')}", f"{b}%{f.at('src')}") for f in sec.fields])
        out.append(f"{ind}end subroutine copy_{b}_fields")
    return out


#--- THE STATE FILE (the cohorts)

def render_restart(block: Block) -> list:
    ind, body, inner = " " * 3, " " * 6, " " * 9
    out = []
    kept = [s for s in block.sections if any(f.restart for f in s.fields)]

    #--- define
    out.append(f"{ind}!--- Define every cohort variable the file holds, in section order.")
    out.append(f"{ind}subroutine define_cohort_vars(d)")
    out.append(f"{body}type(file_dims_t), intent(in) :: d")
    for sec in kept:
        out.append(section_head(body, sec))
        fs = [f for f in sec.fields if f.restart]
        w = max(len(f.file_name) for f in fs) + 3
        for f in fs:
            xtype = "NC_INT," if f.type == "integer" else "NC_DOUBLE,"
            dims = f"[d%cohort, {FILE_DIM[f.lead]}]" if f.lead else "[d%cohort]"
            head = f"{body}call def_var(d, {(repr_f(f.file_name) + ',').ljust(w)} {xtype.ljust(10)} {dims}, "
            tail = repr_f(f.long_name) + (f", units={f.units})" if f.units else ")")
            if len(head + tail) <= LIMIT:
                out.append(head + tail)
            elif f.units and len(head + repr_f(f.long_name) + ",") <= LIMIT:
                out += continued([head + repr_f(f.long_name) + ",", f"{body}{' ' * 12}units={f.units})"])
            else:
                out += continued([head.rstrip(), f"{body}{' ' * 12}{tail}"])
    out.append(f"{ind}end subroutine define_cohort_vars")
    out.append("")

    #--- write
    ranked = [f for f in block.fields if f.restart and f.lead]
    out.append(f"{ind}!--- Write every cohort variable the file holds; a field with a leading size one cohort at a time.")
    out.append(f"{ind}subroutine put_cohort_vars(r, poly)")
    out.append(f"{body}type(file_row_t), intent(in) :: r")
    out.append(f"{body}type(polygon_t),  intent(in) :: poly")
    out.append(f"{body}integer(ik) :: ncoh" + (", ic" if ranked else ""))
    out.append(f"{body}ncoh = poly%cohort%n")
    out.append(f"{body}associate (c => poly%cohort)")
    for sec in kept:
        out.append(section_head(inner, sec))
        fs = [f for f in sec.fields if f.restart]
        w = max(len(f.file_name) for f in fs) + 3
        for f in fs:
            if f.lead:
                out += [f"{inner}if (size(c%{f.name}, 1) > 0) then",
                        f"{inner}   do ic = 1_ik, ncoh",
                        f"{inner}      call put_dbl(r, {repr_f(f.file_name)}, c%{f.name}(:, ic), item=ic)",
                        f"{inner}   end do",
                        f"{inner}end if"]
            else:
                put = "put_int" if f.type == "integer" else "put_dbl"
                out.append(f"{inner}call {put}(r, {(repr_f(f.file_name) + ',').ljust(w)} c%{f.name}(1:ncoh))")
    out.append(f"{body}end associate")
    out.append(f"{ind}end subroutine put_cohort_vars")
    out.append("")

    #--- read what is read whatever the file
    out += [f"{ind}!---~---",
            f"{ind}!   Read the cohorts' state that every file holds alike; get_cohort_vars reads the rest by",
            f"{ind}! what the file holds, and derive_after_read derives the size.",
            f"{ind}!---~---"]
    out.append(f"{ind}subroutine get_cohort_state_vars(r, c)")
    out.append(f"{body}type(file_row_t),   intent(in)    :: r")
    out.append(f"{body}type(cohort_block), intent(inout) :: c")
    out.append(f"{body}integer(ik) :: ncoh")
    out.append(f"{body}ncoh = c%n")
    for sec in block.sections:
        fs = [f for f in sec.fields if f.restart == "state"]
        if not fs:
            continue
        out.append(section_head(body, sec))
        w = max(len(f.file_name) for f in fs) + 3
        for f in fs:
            get = "get_int" if f.type == "integer" else "get_dbl"
            out.append(f"{body}call {get}(r, {(repr_f(f.file_name) + ',').ljust(w)} c%{f.name}(1:ncoh))")
    out.append(f"{ind}end subroutine get_cohort_state_vars")
    return out


def repr_f(s: str) -> str:
    """A Fortran character literal."""
    return "'" + s.replace("'", "''") + "'"


#--- THE REGIONS

def regions(blocks: dict) -> list:
    """Each (path, region name, generated lines)."""
    out = [(COHORT_F90, "cohort fields", render_type(blocks["cohort"])),
           (COHORT_F90, "cohort lockstep", render_lockstep(blocks["cohort"])),
           (PATCH_F90, "patch fields", render_type(blocks["patch"])),
           (PATCH_F90, "patch lockstep", render_lockstep(blocks["patch"])),
           (RESTART_F90, "cohort state file", render_restart(blocks["cohort"]))]
    for path, name, lines in out:
        for line in lines:
            if len(line) > LIMIT:
                raise TableError(f"the {name} of {path} would have a line over {LIMIT} characters: "
                                 f"shorten a comment or a long_name ({line.strip()[:60]}...)")
    return out


def find(lines: list, name: str) -> tuple:
    """The indices of the region's begin and end markers; ValueError when there is not one pair."""
    begins = [i for i, line in enumerate(lines) if line.strip().startswith(f"!--- GENERATED {name}:")]
    ends = [i for i, line in enumerate(lines) if line.strip() == f"!--- END GENERATED {name}"]
    if len(begins) != 1 or len(ends) != 1 or ends[0] < begins[0]:
        raise ValueError(f"needs one '!--- GENERATED {name}: ...' line and one '!--- END GENERATED {name}' after it")
    return begins[0], ends[0]


def check(repo):
    if not repo.exists(TABLE):
        return
    try:
        expected = regions(load(repo.text(TABLE)))
    except (tomllib.TOMLDecodeError, TableError) as error:
        yield Problem(TABLE, 0, str(error))
        return
    for path, name, want in expected:
        if not repo.exists(path):
            yield Problem(path, 0, f"missing: it holds the {name} written from {TABLE}")
            continue
        lines = repo.lines(path)
        try:
            begin, end = find(lines, name)
        except ValueError as error:
            yield Problem(path, 0, str(error))
            continue
        have = lines[begin + 1:end]
        if have == want:
            continue
        k = next((i for i, (a, b) in enumerate(zip(have, want)) if a != b), min(len(have), len(want)))
        yield Problem(path, begin + 2 + k, f"the {name} differ from {TABLE}; run {WRITER}")


def write(root: Path) -> list:
    """Write every region from the table; the files changed."""
    root = Path(root)
    changed = []
    by_path = {}
    for path, name, lines in regions(load((root / TABLE).read_text())):
        by_path.setdefault(path, []).append((name, lines))
    for path, parts in by_path.items():
        text = (root / path).read_text()
        lines = text.split("\n")
        for name, want in parts:
            begin, end = find(lines, name)
            lines = lines[:begin + 1] + want + lines[end:]
        new = "\n".join(lines)
        if new != text:
            (root / path).write_text(new)
            changed.append(path)
    return changed


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--write", action="store_true", help="write the generated code from the table")
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parent.parent.parent)
    args = parser.parse_args(argv)
    if not args.write:
        parser.error("run_checks.py runs the check; --write writes the code")
    for path in write(args.root):
        print(f"wrote {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
