"""Write gnomAD bundles in the version 2-9 layout, which vcq still loads but no longer writes.

Version 10 bundles are folders (docs/decisions/0031); tests that check older
bundles still load, or still run with a warning, write them with this helper.
"""

from __future__ import annotations

import json

import numpy as np

from vcq.expectations.gnomad import FILTERED_SUFFIX, OCCUPANCY_BIN, OCCUPANCY_SUFFIX, VARIANTS_SUFFIX, GnomadProvider
from vcq.expectations.known import KnownVariants

#: Metadata only version 10 writes.
_V10_ONLY = ("files", "sites_dir", "n_margin_variants", "n_variants", "n_filtered_variants")


def save_legacy(
    provider: GnomadProvider,
    path: str,
    version: int = 9,
    known: list[tuple] | None = None,
    filtered: list[tuple] | None = None,
    occupancy: list[tuple] | None = None,
) -> str:
    """Write ``provider`` as a version ``version`` JSON bundle at ``path``.

    Parameters
    ----------
    known, filtered
        ``(chrom, pos, ref, alt)`` of the variants to record as known (version
        4+) and as filtered (version 6+), as hashed key files beside the JSON.
    occupancy
        ``(chrom, pos)`` of the records whose 10 bp bins are occupied (version 9).
    """
    meta = {k: v for k, v in provider.meta.items() if k not in _V10_ONLY}
    meta["bundle_version"] = version
    data = {
        "meta": meta,
        "groups": list(provider.groups),
        "sums": {k: np.asarray(v).tolist() for k, v in provider.sums.items()},
        "cells_per_mb": provider.cells_per_mb.tolist(),
        "q": provider.q.tolist(),
    }
    if version >= 9 and provider.cells_ti_per_mb is not None:
        data["cells_ti_per_mb"] = provider.cells_ti_per_mb.tolist()
        data["cells_tv_per_mb"] = provider.cells_tv_per_mb.tolist()
    if known is not None and version >= 4:
        keys = KnownVariants.from_variants(known)
        keys.save(path + VARIANTS_SUFFIX)
        meta.update(variants_file=path.rsplit("/", 1)[-1] + VARIANTS_SUFFIX, n_variants=len(keys))
        if version >= 6:
            bad = KnownVariants.from_variants(filtered or [])
            bad.save(path + FILTERED_SUFFIX)
            meta.update(filtered_file=path.rsplit("/", 1)[-1] + FILTERED_SUFFIX, n_filtered_variants=len(bad))
    if occupancy is not None and version >= 9:
        bins: dict[str, set] = {}
        for chrom, pos in occupancy:
            bins.setdefault(chrom.removeprefix("chr"), set()).add((pos - 1) // OCCUPANCY_BIN)
        arrays = {c: np.array(sorted(b), dtype=np.uint32) for c, b in bins.items()}
        with open(path + OCCUPANCY_SUFFIX, "wb") as handle:
            np.savez_compressed(handle, **arrays)
        meta.update(
            occupancy_file=path.rsplit("/", 1)[-1] + OCCUPANCY_SUFFIX,
            n_occupied_bins=sum(len(b) for b in arrays.values()),
        )
    with open(path, "w") as out:
        json.dump(data, out)
    return path


def variants_of(sites) -> tuple[list[tuple], list[tuple]]:
    """``(known, filtered)`` variant lists of a site list, as a version 4-9 build kept them."""
    known = [s["variant"] for s in sites if "variant" in s]
    filtered = [s["variant"] for s in sites if "variant" in s and s.get("filtered")]
    return known, filtered
