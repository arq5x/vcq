"""The difficult-regions table: each region's calls beside the main slice's.

Difficult regions (segmental duplications, centromeres, named loci, ...) are
set aside from every estimate; this table shows what was set aside. One row
for the main slice, then one per category and named locus, each with its
calls per person per Mb against an expectation, its Ti/Tv, het/hom and the
median allele fraction of its hets; then each region's intervals ranked by
excess, its calls along its span in bins, and each sample's ratio.

Pure functions over the scan's counters and tallies: no estimator runs on
the difficult slice. The expectation is gnomAD's, per person over the same
bases, when the bundle stores per-region sums (bundle version 8);
otherwise each region is read against the main slice's own rate.
"""

from __future__ import annotations

import numpy as np

from vcq.config import core_name
from vcq.expectations.gnomad import LABEL_TO_GROUP
from vcq.scan.ancestry import AncestryResult
from vcq.scan.counters import Counters
from vcq.scan.difficult import DifficultRegions
from vcq.scan.tallies import RegionTallies, bin_width, bundle_bin_key, interval_spans
from vcq.scan.territory import Territory

#: The page documenting every region; rows link to their entry on it.
DOC_PAGE = "docs/difficult-regions.md"
#: Builds the page documents under another name.
_PAGE_BUILD = {"b37": "GRCh37"}
GNOMAD, MAIN_SLICE = "gnomAD", "main slice"


def doc_anchor(build: str, key: str) -> str:
    """Link to ``key``'s entry on :data:`DOC_PAGE`, e.g. ``...#grch38-locus-17q21-31``."""
    anchor = f"{_PAGE_BUILD.get(build, build)}-{key}".lower().replace(":", "-").replace(".", "-")
    return f"{DOC_PAGE}#{anchor}"


def median_het_ab(hist: np.ndarray) -> float | None:
    """Median allele fraction of hets from a histogram, at bin centres.

    Parameters
    ----------
    hist
        Het counts per allele-fraction bin, shape ``(ab_bins,)``; bin ``i``
        holds fractions in ``[i / ab_bins, (i + 1) / ab_bins)``.

    Returns
    -------
    float or None
        Centre of the bin holding the (lower) median; ``None`` with no hets.
    """
    total = int(hist.sum())
    if total == 0:
        return None
    i = int(np.searchsorted(np.cumsum(hist), total / 2, side="left"))
    return (i + 0.5) / len(hist)


def _div(a: float, b: float) -> float | None:
    return a / b if b > 0 else None


def _r(x: float | None, digits: int = 3) -> float | None:
    return None if x is None else round(float(x), digits)


def _g(x: float | None) -> float | None:
    """Four significant figures, as the window table writes per-person counts."""
    return None if x is None else float(f"{x:.4g}")


def _tallied(territory: Territory) -> Territory:
    """``territory`` less the non-PAR X, which the region tallies leave out."""
    genome = territory.genome
    whole_x = Territory.from_regions([(genome.x_chrom, 1, 2**40)], genome)
    par = Territory.from_regions([(genome.x_chrom, s, e) for s, e in genome.par], genome)
    return territory.subtract(whole_x.subtract(par))


def _sum_by_key(cells: dict, run_cores: dict[str, set[str]]) -> dict[str, float]:
    """Bundle bin expectations summed per region key over the run's contigs.

    A ``--chroms`` run covers some contigs only, so the region's whole-genome
    sum would overstate its expectation; its bins on those contigs do not.
    """
    out = dict.fromkeys(run_cores, 0.0)
    for (key, core, _), value in cells.items():
        if key in run_cores and core in run_cores[key]:
            out[key] += value
    return out


def difficult_table(
    main: Counters,
    tallies: RegionTallies,
    regions: DifficultRegions,
    territory: Territory,
    samples: list[str],
    provider,
    ancestry: AncestryResult | None,
    *,
    full: DifficultRegions | None = None,
    sampled: bool = False,
) -> dict:
    """Each difficult region's calls against expectation, beside the main slice's.

    Parameters
    ----------
    main
        The main slice's counters.
    tallies
        Per-region tallies from the same scan (:class:`RegionTallies`).
    regions
        The regions the scan used (restricted to a ``--chroms`` run's contigs).
    territory
        The run's whole territory, before the difficult regions were taken
        out of it (whole contigs, exome targets, or sampled windows).
    samples
        Sample names in VCF order.
    provider
        Expectations bundle or ``None``. A gnomAD bundle with per-region sums
        (``nonref_by_region``) gives the ``gnomAD`` reference; with its
        filtered variants (``provider.variant_lookup().has_filtered``) the table also gives the
        shares of calls at gnomAD-filtered and absent variants and
        ``ratio_pass``.
    ancestry
        Predicted labels; a sample whose label maps to a gnomAD group the
        bundle holds is compared with that group, others with the run's mix.
    full
        The unrestricted regions a bundle's interval indexes refer to
        (``regions`` before :meth:`DifficultRegions.restricted`); defaults to
        ``regions``.
    sampled
        The run scanned sampled windows: gnomAD's whole-region expectation
        does not apply, so regions are read against the main slice.

    Returns
    -------
    dict
        ``status`` (``"on"``), ``fingerprint``, ``sources``, ``reference``
        (``"gnomAD"`` or ``"main slice"``), and:

        ``rows``
            The main slice (``key`` ``"main"``) then one per region: ``mb`` in
            the territory (autosomes and PAR; the main row: autosomes),
            ``calls_per_person_per_mb``, ``expected_per_person_per_mb``
            (``None`` against the main slice), ``ratio`` (observed over
            expected per person over the same bases; against the main slice,
            the region's calls per person per Mb over the main slice's),
            ``ratio_pass`` (the same leaving out calls at variants gnomAD
            filtered or lacks; ``None`` without gnomAD's filtered variants),
            ``filtered`` and ``absent`` (shares of the calls), ``titv``,
            ``het_hom``, ``median_het_ab``, ``reference`` and ``doc``.
        ``intervals``
            Region key to its intervals in the territory, ranked by
            ``ratio`` (highest first, ``None`` last): ``chrom``, ``start``,
            ``end`` (BED-style, 0-based start and exclusive end, as window
            rows), ``calls_per_person``, ``expected_per_person``, ``ratio``,
            ``filtered``, ``absent``. Cohort totals.
        ``bins``
            Region key to the same fields per bin along its span (10 kb for a
            named locus, 100 kb for a category), in genome order.
        ``samples``
            Region key to per-sample ``calls_per_mb`` and ``ratio`` (against
            the sample's own expectation; against the main slice, the
            sample's region rate over its own main-slice rate), in VCF order.
    """
    genome = regions.genome
    n = len(samples)
    full = full or regions
    tallied = _tallied(territory)
    run_regions = [r.intervals.intersect(tallied) for r in regions.regions]
    run_cores = {r.key: {c for c, iv in t.intervals.items() if len(iv)} for r, t in zip(regions.regions, run_regions)}
    region_mb = [t.total_bp() / 1e6 for t in run_regions]
    main_mb = territory.subtract(regions.union()).autosome_mb

    mix = None
    if not sampled and n > 0 and hasattr(provider, "nonref_by_region"):
        mix = provider.nonref_by_region()
    reference = GNOMAD if mix is not None else MAIN_SLICE
    lookup = provider.variant_lookup() if hasattr(provider, "variant_lookup") else None
    status = lookup is not None and lookup.has_filtered
    expected_mix = _sum_by_key(mix["bins"], run_cores) if mix is not None else {}

    # The main slice. Its PAR calls (none when the PAR is a difficult category)
    # have no per-contig filtered count apart from X's, so X is left out of it.
    calls = main.het + main.homalt
    filtered = sum((v for k, v in main.chrom_gnomad_filtered.items() if not genome.is_x(k)), np.zeros(n))
    passed = calls - filtered - main.novel
    main_rate = _div(float(calls.mean()), main_mb) if n else None
    main_pass_rate = _div(float(passed.mean()), main_mb) if n else None
    main_expected = provider.nonref_per_mb() if mix is not None else None
    if mix is not None:
        main_ratio, main_ratio_pass = _div(main_rate or 0.0, main_expected), _div(main_pass_rate or 0.0, main_expected)
    else:
        # Read against itself: one by definition.
        main_ratio, main_ratio_pass = (1.0 if main_rate else None), (1.0 if main_pass_rate else None)
    main_row = {
        "key": "main",
        "category": "main",
        "label": "Main slice",
        "mb": round(main_mb, 6),
        "calls_per_person_per_mb": _g(main_rate),
        "expected_per_person_per_mb": _g(main_expected),
        "ratio": _r(main_ratio),
        "ratio_pass": _r(main_ratio_pass) if status else None,
        **_shares(int(calls.sum()), int(filtered.sum()), int(main.novel.sum()), status),
        "titv": _r(_div(*tallies.main_ti_tv.tolist())),
        "het_hom": _r(_div(float(main.het.sum()), float(main.homalt.sum()))),
        "median_het_ab": _r(median_het_ab(tallies.main_het_ab)),
        "reference": reference,
        "doc": None,
    }

    rows = [main_row]
    for r, region in enumerate(regions.regions):
        mb, key = region_mb[r], region.key
        per_person = float(tallies.nonref[r].mean()) if n else 0.0
        pass_pp = float((tallies.nonref[r] - tallies.filtered[r] - tallies.absent[r]).mean()) if n else 0.0
        rate = _div(per_person, mb)
        if mix is not None:
            expected = expected_mix[key]
            ratio, ratio_pass = _div(per_person, expected), _div(pass_pp, expected)
        else:
            expected = None
            ratio = _div(rate, main_rate) if rate is not None and main_rate else None
            pass_rate = _div(pass_pp, mb)
            ratio_pass = _div(pass_rate, main_pass_rate) if pass_rate is not None and main_pass_rate else None
        rows.append(
            {
                "key": key,
                "category": region.category,
                "label": region.label,
                "mb": round(mb, 6),
                "calls_per_person_per_mb": _g(rate),
                "expected_per_person_per_mb": _g(_div(expected, mb)) if expected is not None else None,
                "ratio": _r(ratio),
                "ratio_pass": _r(ratio_pass) if status else None,
                **_shares(
                    int(tallies.nonref[r].sum()), int(tallies.filtered[r].sum()), int(tallies.absent[r].sum()), status
                ),
                "titv": _r(_div(*tallies.ti_tv[r].tolist())),
                "het_hom": _r(_div(float(tallies.het[r].sum()), float(tallies.homalt[r].sum()))),
                "median_het_ab": _r(median_het_ab(tallies.het_ab[r])),
                "reference": reference,
                "doc": doc_anchor(genome.name, key),
            }
        )

    names = _vcf_names(main, tallies, genome.x_chrom)
    bundle_index = _bundle_index(regions, full)
    intervals, bins = {}, {}
    for r, region in enumerate(regions.regions):
        cells = _interval_cells(r, region, run_regions[r], tallies, mix, bundle_index[r])
        intervals[region.key] = sorted(
            (_cell(names, cell, n, main_rate, status) for cell in cells),
            key=lambda row: (row["ratio"] is None, -(row["ratio"] or 0.0)),
        )
        bins[region.key] = [
            _cell(names, cell, n, main_rate, status)
            for cell in _bin_cells(r, regions.regions, run_regions[r], tallies, mix)
        ]

    return {
        "status": "on",
        "fingerprint": regions.fingerprint(),
        "sources": list(regions.sources),
        "reference": reference,
        "rows": rows,
        "intervals": intervals,
        "bins": bins,
        "samples": _per_sample(tallies, regions, region_mb, calls, main_mb, provider, mix, run_cores, ancestry),
    }


def _shares(calls: int, filtered: int, absent: int, status: bool) -> dict:
    """Shares of ``calls`` at gnomAD-filtered and absent variants; ``None`` without them."""
    ok = status and calls > 0
    return {"filtered": round(filtered / calls, 4) if ok else None, "absent": round(absent / calls, 4) if ok else None}


def _vcf_names(main: Counters, tallies: RegionTallies, x_chrom: str):
    """Core contig name to the contig name the VCF uses."""
    seen = {core_name(k): k for k in main.chrom_nonref} | {core_name(k[1]): k[1] for k in tallies.bins}
    prefix = any(k.startswith("chr") for k in seen.values()) if seen else x_chrom.startswith("chr")
    return lambda core: seen.get(core, f"chr{core}" if prefix else core)


def _bundle_index(regions: DifficultRegions, full: DifficultRegions) -> list[dict[int, int]]:
    """Per region, scan interval index to the bundle's (unrestricted) one.

    Restricting regions to a ``--chroms`` run's contigs keeps each interval
    whole but renumbers them; coordinates map one numbering onto the other.
    """
    by_key = {r.key: {span: i for i, span in enumerate(interval_spans(r))} for r in full.regions}
    out = []
    for region in regions.regions:
        lookup = by_key.get(region.key, {})
        out.append({j: lookup.get(span, j) for j, span in enumerate(interval_spans(region))})
    return out


#: One interval or bin: (core contig, 1-based start, end, bases in the territory,
#: [sites, calls, filtered, absent], expected non-reference genotypes per person or None).
_Cell = tuple[str, int, int, int, np.ndarray, float | None]


def _interval_cells(r, region, run_region: Territory, tallies, mix, index: dict[int, int]) -> list[_Cell]:
    empty = np.zeros(4, dtype=np.int64)
    cells = []
    for j, (core, start, end) in enumerate(interval_spans(region)):
        bases = run_region.bases(core, start, end)
        if bases == 0:
            continue
        expected = mix["intervals"].get((region.key, index[j]), 0.0) if mix is not None else None
        cells.append((core, start, end, bases, tallies.intervals.get((r, j), empty), expected))
    return cells


def _bin_cells(r, scan_regions, run_region: Territory, tallies, mix) -> list[_Cell]:
    region = scan_regions[r]
    width = bin_width(region)
    observed = {bundle_bin_key(scan_regions, k)[1:]: v for k, v in tallies.bins.items() if k[0] == r}
    keys = set(observed)
    for core, iv in run_region.intervals.items():
        for start, end in iv:
            keys.update((core, b) for b in range((int(start) - 1) // width, (int(end) - 1) // width + 1))
    empty = np.zeros(4, dtype=np.int64)
    cells = []
    for core, b in sorted(keys, key=lambda k: (_contig_order(k[0]), k[1])):
        start, end = b * width + 1, (b + 1) * width
        expected = mix["bins"].get((region.key, core, b), 0.0) if mix is not None else None
        cells.append((core, start, end, run_region.bases(core, start, end), observed.get((core, b), empty), expected))
    return cells


def _contig_order(core: str) -> tuple[int, str]:
    return (int(core), "") if core.isdigit() else (1000, core)


def _cell(names, cell: _Cell, n: int, main_rate: float | None, status: bool) -> dict:
    core, start, end, bases, counts, expected = cell
    calls = int(counts[1])
    per_person = calls / n if n else 0.0
    if expected is not None:
        ratio = _div(per_person, expected)
    else:
        rate = _div(per_person, bases / 1e6)
        ratio = _div(rate, main_rate) if rate is not None and main_rate else None
    return {
        "chrom": names(core),
        "start": start - 1,
        "end": end,
        "calls_per_person": _g(per_person),
        "expected_per_person": _g(expected),
        "ratio": _r(ratio),
        **_shares(calls, int(counts[2]), int(counts[3]), status),
    }


def _per_sample(tallies, regions, region_mb, main_calls, main_mb, provider, mix, run_cores, ancestry) -> dict:
    """Region key to each sample's calls per Mb and ratio to its own expectation."""
    n = tallies.n_samples
    if mix is not None:
        # Per region and sample: expected non-reference genotypes per person.
        totals = _sum_by_key(mix["bins"], run_cores)
        expected = np.array([[totals[r.key]] * n for r in regions.regions], dtype=float)
        if ancestry is not None and ancestry.status == "ok":
            labels = np.array(ancestry.label)
            for label in sorted(set(labels.tolist())):
                group = LABEL_TO_GROUP.get(label)
                if group not in provider.groups:
                    continue  # admixed or not in the bundle: the run's mix stands
                own = _sum_by_key(provider.nonref_by_region(group)["bins"], run_cores)
                expected[:, labels == label] = np.array([own[r.key] for r in regions.regions])[:, None]
    else:
        # Each sample against its own main-slice rate, so a sample high everywhere does not stand out.
        own_main = main_calls / main_mb if main_mb > 0 else np.zeros(n)
    out = {}
    for r, region in enumerate(regions.regions):
        mb = region_mb[r]
        calls = tallies.nonref[r].astype(float)
        rate = calls / mb if mb > 0 else np.full(n, np.nan)
        if mix is not None:
            ratio = np.divide(calls, expected[r], out=np.full(n, np.nan), where=expected[r] > 0)
        else:
            ratio = np.divide(rate, own_main, out=np.full(n, np.nan), where=(own_main > 0) & ~np.isnan(rate))
        out[region.key] = {
            "calls_per_mb": [None if np.isnan(x) else _g(x) for x in rate.tolist()],
            "ratio": [None if np.isnan(x) else round(x, 3) for x in ratio.tolist()],
        }
    return out
