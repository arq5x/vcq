"""A run reports problems in the PED file as red flags and in the JSON."""

from __future__ import annotations

import vcq


def test_a_cross_family_parent_link_is_reported(tiny, tiny_kwargs, tmp_path):
    lines = open(tiny["ped"]).read().splitlines()
    # File every child under a family ID of its own: each parent link now crosses family IDs.
    moved = []
    for line in lines:
        fam, sid, father, mother, *rest = line.split()
        if father != "0":
            fam = f"{fam}_{sid}"
        moved.append(" ".join([fam, sid, father, mother, *rest]))
    ped = tmp_path / "moved.ped"
    ped.write_text("\n".join(moved) + "\n")
    result = vcq.run(tiny["modes"]["balanced"]["vcf"], **(tiny_kwargs | {"pedigree": str(ped)}))
    issues = {i["key"]: i for i in result.to_dict()["pedigree_check"]["ped_issues"]}
    assert issues["cross_family"]["count"] > 0
    assert any(f["key"] == "ped_cross_family" for f in result.headline["red_flags"])
    assert "parent link" in result.summary()
