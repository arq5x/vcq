"""Consistency checks on a PED file, before any genotype is read.

Genotypes check a pedigree's relationships (:func:`vcq.scan.sketch.
relatedness_check`); this module checks the file itself. Its issues are
reported as red flags, so a malformed pedigree is named instead of
surfacing as a wall of contradicted pairs (docs/decisions/0030).

Two results feed the kinship computation (:func:`vcq.scan.kinship.
pedigree_relations`): :func:`linked_families` groups people by parent links
rather than by family ID, so a parent filed under another family ID is
still a parent; and :func:`loop_links` names the parent links that would
make someone their own ancestor, which the kinship recursion drops.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass

#: Examples named in an issue's text before the rest are counted.
EXAMPLES = 3
#: PED codes for an unknown parent.
UNKNOWN_PARENT = ("0", "-9", "")


@dataclass(frozen=True)
class PedRow:
    """One PED line: family, sample, father, mother (``None`` when unknown), sex code."""

    family: str
    sample: str
    father: str | None
    mother: str | None
    sex: str


def read_rows(path: str) -> list[PedRow]:
    """Every row of a PED file, in file order; blank and ``#`` lines skipped.

    A header line whose second column is ``IID`` is skipped too.
    """
    rows = []
    with open(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split()
            if len(fields) < 5 or fields[1] == "IID":
                continue
            fam, sid, father, mother, sex = fields[:5]
            rows.append(
                PedRow(
                    fam,
                    sid,
                    None if father in UNKNOWN_PARENT else father,
                    None if mother in UNKNOWN_PARENT else mother,
                    sex,
                )
            )
    return rows


def linked_families(rows: list[PedRow]) -> dict[str, int]:
    """Each person's pedigree: connected through parent links, whatever the family IDs.

    Returns
    -------
    dict
        Person (sample or named parent) to a component number.
    """
    parent: dict[str, str] = {}

    def find(x: str) -> str:
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for row in rows:
        find(row.sample)
        for p in (row.father, row.mother):
            if p is not None:
                parent[find(p)] = find(row.sample)
    roots: dict[str, int] = {}
    return {x: roots.setdefault(find(x), len(roots)) for x in list(parent)}


def loop_links(rows: list[PedRow]) -> set[tuple[str, str]]:
    """``(child, parent)`` links that make someone their own ancestor.

    A depth-first walk up the parent links; a link back to a person still
    on the walk closes a loop and is returned. Dropping these links leaves
    an acyclic pedigree.
    """
    parents: dict[str, tuple[str, ...]] = {}
    for row in rows:
        parents[row.sample] = tuple(p for p in (row.father, row.mother) if p is not None)
    state: dict[str, int] = {}  # 1 on the walk, 2 finished
    loops: set[tuple[str, str]] = set()
    for start in parents:
        if state.get(start):
            continue
        stack = [(start, iter(parents.get(start, ())))]
        state[start] = 1
        while stack:
            person, todo = stack[-1]
            nxt = next(todo, None)
            if nxt is None:
                state[person] = 2
                stack.pop()
            elif state.get(nxt) == 1:
                loops.add((person, nxt))
            elif not state.get(nxt):
                state[nxt] = 1
                stack.append((nxt, iter(parents.get(nxt, ()))))
    return loops


def _examples(items: list[str]) -> str:
    shown = ", ".join(items[:EXAMPLES])
    return shown + (f" and {len(items) - EXAMPLES} more" if len(items) > EXAMPLES else "")


def _plural(n: int, one: str, many: str | None = None) -> str:
    return f"{n} {one if n == 1 else (many or one + 's')}"


def ped_issues(path: str, samples: list[str] | tuple[str, ...]) -> list[dict]:
    """Inconsistencies in a PED file, each ``{"key", "count", "examples", "text"}``.

    Keys, in order:

    - ``cross_family``: a parent filed under a different family ID from the
      child. vcq follows the link (the families count as one pedigree).
    - ``parent_sex``: a father coded female (2) or a mother coded male (1).
    - ``duplicate_id``: a sample ID on more than one row (the last row is used).
    - ``loop``: a parent link that makes someone their own ancestor
      (dropped from the expected relatedness).
    - ``parent_no_row``: a parent named but without a row of their own.
    - ``not_in_ped``: VCF samples the PED does not list (they are founders).

    Parameters
    ----------
    path
        PED file.
    samples
        VCF sample names.
    """
    rows = read_rows(path)
    family = {row.sample: row.family for row in rows}
    sex = {row.sample: row.sex for row in rows}
    issues: list[dict] = []

    def add(key: str, examples: list[str], text: str) -> None:
        if examples:
            issues.append({"key": key, "count": len(examples), "examples": examples[:EXAMPLES], "text": text})

    cross = [
        f"{row.sample} ({row.family}) to {role} {p} ({family[p]})"
        for row in rows
        for role, p in (("father", row.father), ("mother", row.mother))
        if p is not None and p in family and family[p] != row.family
    ]
    add(
        "cross_family",
        cross,
        f"{_plural(len(cross), 'parent link crosses', 'parent links cross')} family IDs in the PED "
        f"(families joined): {_examples(cross)}",
    )
    wrong = sorted(
        {f"{row.father} (father, coded female)" for row in rows if row.father and sex.get(row.father) == "2"}
        | {f"{row.mother} (mother, coded male)" for row in rows if row.mother and sex.get(row.mother) == "1"}
    )
    add(
        "parent_sex",
        wrong,
        f"{_plural(len(wrong), 'parent')} with a sex that contradicts their role in the PED: {_examples(wrong)}",
    )
    dups = sorted(sid for sid, k in Counter(row.sample for row in rows).items() if k > 1)
    add(
        "duplicate_id",
        dups,
        f"{_plural(len(dups), 'sample ID')} on more than one PED row (the last is used): {_examples(dups)}",
    )
    loops = sorted(f"{child} to {p}" for child, p in loop_links(rows))
    add(
        "loop",
        loops,
        f"{_plural(len(loops), 'parent link that makes', 'parent links that make')} someone their own ancestor "
        "in the PED "
        f"(ignored): {_examples(loops)}",
    )
    no_row = sorted({p for row in rows for p in (row.father, row.mother) if p is not None and p not in family})
    add(
        "parent_no_row",
        no_row,
        f"{_plural(len(no_row), 'parent')} named in the PED without a row of their own: {_examples(no_row)}",
    )
    missing = [s for s in samples if s not in family]
    add(
        "not_in_ped",
        missing,
        f"{_plural(len(missing), 'VCF sample')} not in the PED (taken as founders): {_examples(missing)}",
    )
    return issues
