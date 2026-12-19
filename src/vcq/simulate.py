"""Simulated cohorts with known error rates.

This is the shared test and validation tooling: the test suite, the
benchmarks, and ``vcq simulate`` all call :func:`simulate`. It produces

* a cohort of unrelated people plus two-generation families, with a
  hemizygous X in males,
* the same cohort "called" in several modes, each with a known
  false-positive rate and miss rate,
* an error-free reference panel drawn from the same population, used to
  build an expectations bundle,
* a pedigree file, positive controls, and a truth file per mode,
* optionally, each mode again as if merged from single-sample calls
  (``merged="missing"``: non-carriers ``./.``, as ``bcftools merge``
  writes them; ``merged="ref"``: non-carriers ``0/0`` with no depth, as
  ``bcftools merge --missing-to-ref`` does). The calls, and so the truth,
  are identical; only what a non-carrier looks like changes.

Requires the ``simulate`` extra (msprime and pysam).
"""

from __future__ import annotations

import json
import os
from dataclasses import dataclass

import numpy as np

from vcq.config import SIMULATED, UsageError, core_name
from vcq.scan.territory import Territory

#: Chromosome length for ``vcq simulate --assay exome`` (the CLI default); an
#: exome needs longer chromosomes than a genome for the same number of targets.
EXOME_CHROM_LENGTH = 20_000_000
#: Off-target records as a share of on-target ones, for true variants and for
#: errors alike (a real exome has a few percent of records off target).
OFF_TARGET_SHARE = 0.03
#: Offset of the exome-only random generator from the cohort seed.
_EXOME_SEED_OFFSET = 104_729
#: Where ``simulate(difficult_errors=...)`` puts each autosome's difficult
#: window: it starts at this fraction of the chromosome and covers
#: :data:`DIFFICULT_WINDOW_SHARE` of it. 4% keeps the main territory at 96% of
#: the autosomes, so main estimates lose little precision, while a window of
#: tens of kb still holds many planted errors. The start clears the chr3
#: dropout anomaly (35-50% of the chromosome).
DIFFICULT_WINDOW_START = 0.70
DIFFICULT_WINDOW_SHARE = 0.04
#: Offset of the difficult-window random generator from the cohort seed.
_DIFFICULT_SEED_OFFSET = 7_919

#: Calling modes: false-positive genotype calls per sample per Mb, and the
#: probability that a true heterozygous genotype is missed.
MODES: dict[str, dict[str, float]] = {
    "strict": {"fp_per_mb": 2.0, "fn": 0.15},
    "balanced": {"fp_per_mb": 8.0, "fn": 0.05},
    "unfiltered": {"fp_per_mb": 60.0, "fn": 0.02},
}

_TRANSITION = {"A": "G", "G": "A", "C": "T", "T": "C"}
_TRANSVERSIONS = {"A": "CT", "G": "CT", "C": "AG", "T": "AG"}
MU, RHO = 1.25e-8, 1e-8


@dataclass
class _Chrom:
    """True genotypes for one chromosome."""

    name: str
    length: int
    pos: np.ndarray      # (sites,) 1-based positions, sorted, unique
    ref: np.ndarray      # (sites,) single-letter strings
    alt: np.ndarray
    cohort: np.ndarray   # (sites, cohort samples) genotypes 0, 1, 2
    panel: np.ndarray    # (sites, panel samples)
    is_x: bool


def _demography(scale: float = 1.0):
    """A human-like history: 10,000 ancestral, recent exponential growth."""
    import msprime

    demography = msprime.Demography()
    demography.add_population(initial_size=100_000 * scale, growth_rate=0.01)
    demography.add_population_parameters_change(
        time=230, growth_rate=0, initial_size=10_000 * scale
    )
    return demography


def _haplotypes(n_diploid: int, length: int, seed: int, is_x: bool):
    """Simulate founder haplotypes. Returns positions and a 0/1 matrix."""
    import msprime

    ts = msprime.sim_ancestry(
        samples=n_diploid,
        demography=_demography(0.75 if is_x else 1.0),
        sequence_length=length,
        recombination_rate=RHO,
        random_seed=seed,
    )
    ts = msprime.sim_mutations(
        ts, rate=MU, model=msprime.BinaryMutationModel(), random_seed=seed + 1
    )
    pos = np.floor(ts.tables.sites.position).astype(np.int64) + 1
    hap = ts.genotype_matrix().astype(np.int8)
    keep = np.concatenate(([True], np.diff(pos) > 0))  # unique positions
    return pos[keep], np.minimum(hap[keep], 1)


def _gamete(h1, h2, pos, length, rng):
    """One recombinant gamete from a parent's two haplotypes."""
    start = rng.integers(2)
    n_cross = rng.poisson(length * RHO)
    if n_cross == 0:
        return (h1, h2)[start]
    breaks = np.sort(rng.integers(1, length, size=n_cross))
    pick = (start + np.searchsorted(breaks, pos)) % 2
    return np.where(pick == 0, h1, h2)


def _alleles(n: int, rng, ti_fraction: float):
    """Random ref and alt bases with a chosen transition fraction."""
    ref = rng.choice(list("ACGT"), size=n)
    is_ti = rng.random(n) < ti_fraction
    coin = rng.integers(2, size=n)
    alt = np.array(
        [_TRANSITION[r] if t else _TRANSVERSIONS[r][c] for r, t, c in zip(ref, is_ti, coin)]
    )
    return ref, alt


def _true_chrom(name, length, seed, is_x, n_panel, founders_sex, families, kid_sex, rng):
    """Build true genotypes for panel and cohort (founders then children)."""
    n_cf = len(founders_sex)
    pos, hap = _haplotypes(n_panel + n_cf, length, seed, is_x)

    def pair(i):  # the two founder haplotypes of individual i (panel first)
        return hap[:, 2 * i], hap[:, 2 * i + 1]

    def geno(a, b, male):
        return 2 * a if (is_x and male) else a + b

    panel = np.stack([sum(pair(i)) for i in range(n_panel)], axis=1).astype(np.int8)
    columns = []
    cohort_haps = []
    for j, sex in enumerate(founders_sex):
        a, b = pair(n_panel + j)
        cohort_haps.append((a, b))
        columns.append(geno(a, b, sex == 1))
    for (father, mother), sexes in zip(families, kid_sex):
        fa, fb = cohort_haps[father]
        ma, mb = cohort_haps[mother]
        for sex in sexes:
            from_mother = _gamete(ma, mb, pos, length, rng)
            if is_x:
                from_father = fa  # a father passes his single X to daughters
                columns.append(2 * from_mother if sex == 1 else from_father + from_mother)
            else:
                columns.append(_gamete(fa, fb, pos, length, rng) + from_mother)
    cohort = np.stack(columns, axis=1).astype(np.int8)
    ref, alt = _alleles(len(pos), rng, ti_fraction=0.68)
    return _Chrom(name, length, pos, ref, alt, cohort, panel, is_x)


def _write_vcf(path, samples, contigs, rows, with_ad: bool, merged: str | None = None):
    """Write rows to a bgzipped, tabix-indexed VCF.

    ``merged`` writes hom-ref genotypes as a merge of single-sample calls
    would: ``"missing"`` as ``./.`` and ``"ref"`` as ``0/0``, both with no
    AD or DP, since no single-sample record exists for them.
    """
    import pysam

    gt_text = np.array(["./." if merged == "missing" else "0/0", "0/1", "1/1"])
    plain = path[:-3]
    with open(plain, "w") as out:
        out.write("##fileformat=VCFv4.2\n")
        for name, length in contigs.items():
            out.write(f"##contig=<ID={name},length={length}>\n")
        out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        if with_ad:
            out.write('##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">\n')
            out.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n')
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n")
        for chrom, pos, ref, alt, g, ad_ref, ad_alt in rows:
            head = f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\t"
            if with_ad:
                fields = [
                    f"{t}:.:." if merged and gi == 0 else f"{t}:{r},{a}:{r + a}"
                    for t, gi, r, a in zip(gt_text[g], g.tolist(), ad_ref.tolist(), ad_alt.tolist())
                ]
                out.write(head + "GT:AD:DP\t" + "\t".join(fields) + "\n")
            else:
                out.write(head + "GT\t" + "\t".join(gt_text[g]) + "\n")
    pysam.tabix_compress(plain, path, force=True)
    pysam.tabix_index(path, preset="vcf", force=True)
    os.remove(plain)


def _depths(g, is_fp_row, half_depth, rng, mean_depth=30):
    """Read depths for one site given called genotypes."""
    depth = rng.poisson(np.where(half_depth, mean_depth / 2, mean_depth))
    depth = np.maximum(depth, 4)
    if is_fp_row:  # error hets: skewed, low allele fraction
        p = np.where(g == 1, rng.beta(2.5, 7.0, size=len(g)), 0.003)
        alt = rng.binomial(depth, p)
        alt = np.where(g == 1, np.maximum(alt, 2), alt)
    else:
        p_het = np.clip(rng.normal(0.48, 0.04, size=len(g)), 0.2, 0.8)
        p = np.where(g == 1, p_het, np.where(g == 2, 0.995, 0.003))
        alt = rng.binomial(depth, p)
    return depth - alt, alt


def _targets(length: int, fraction: float, rng, padding: int = 0) -> np.ndarray:
    """Exon-like capture targets for one chromosome.

    Genes start at uniform positions and have 4-12 exons of 100-300 bp
    separated by 1,000-8,000 bp introns; genes are added until the exons
    cover ``fraction * length`` bp, then overlapping spans are merged. Every
    target lies at least ``padding`` bp from both chromosome ends, so the
    padded territory never runs past the chromosome.

    Returns
    -------
    numpy.ndarray
        Shape ``(k, 2)`` of 1-based inclusive ``(start, end)``, sorted.
    """
    lo, hi = padding + 1, length - padding
    spans: list[tuple[int, int]] = []
    exon_bp = 0
    while exon_bp < fraction * length:
        pos = int(rng.integers(lo, hi))
        for _ in range(int(rng.integers(4, 13))):
            size = int(rng.integers(100, 301))
            end = min(pos + size - 1, hi)
            if pos > hi:
                break
            spans.append((pos, end))
            exon_bp += end - pos + 1
            pos = end + int(rng.integers(1000, 8001)) + 1
    spans.sort()
    merged = [list(spans[0])]
    for start, end in spans[1:]:
        if start <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return np.array(merged, dtype=np.int64)


def _on_territory(iv: np.ndarray, rng, size: int) -> np.ndarray:
    """Positions drawn uniformly over the bases of ``(k, 2)`` intervals."""
    widths = iv[:, 1] - iv[:, 0] + 1
    ends = np.cumsum(widths)
    offset = rng.integers(0, ends[-1], size=size)
    idx = np.searchsorted(ends, offset, side="right")
    return iv[idx, 0] + offset - (ends[idx] - widths[idx])


def _call_mode(
    chrom: _Chrom,
    mode,
    male,
    rng,
    anomalies: bool,
    territory: Territory | None = None,
    xrng=None,
    difficult_window: tuple[int, int] | None = None,
    difficult_errors: float = 0.0,
    drng=None,
):
    """Apply one calling mode's errors to a chromosome.

    Returns VCF rows and truth tallies (true, retained, and false-positive
    non-reference genotypes per sample).

    With a ``difficult_window`` (1-based inclusive ``(start, end)``),
    ``difficult_errors`` extra false calls per sample per Mb are planted in it, drawn as the
    mode's own errors are (a tenth at recurrent sites, the same genotype and
    allele-depth model) but from ``drng``, so ``rng`` is consumed as without
    them and every other record is unchanged. Then ``fp`` counts errors
    outside the window and ``fp_difficult`` the mode's and the planted
    errors inside it.

    With a ``territory`` (exome), every new draw comes from ``xrng`` so the
    cohort generator ``rng`` is consumed as for a genome: true variants
    outside the territory are kept so that they number ``OFF_TARGET_SHARE``
    of the on-target ones;
    false positives are placed uniformly over the territory's bases, plus
    off-target errors number ``OFF_TARGET_SHARE`` of each sample's expected
    on-target errors.
    The tallies count on-target sites only.
    """
    g_true = chrom.cohort
    n_sites, n = g_true.shape
    u = rng.random(g_true.shape)
    dropped = ((g_true == 1) & (u < mode["fn"])) | ((g_true == 2) & (u < mode["fn"] / 5))
    if anomalies and not chrom.is_x:
        if chrom.name == "chr2":  # one sample loses most of a chromosome
            dropped[:, 5] |= (g_true[:, 5] > 0) & (rng.random(n_sites) < 0.6)
        if chrom.name == "chr3":  # a dropout region shared by everyone
            lo, hi = int(chrom.length * 0.35), int(chrom.length * 0.5)
            window = (chrom.pos >= lo) & (chrom.pos < hi)
            dropped[window] |= (g_true[window] > 0) & (rng.random((window.sum(), n)) < 0.9)
    g_called = np.where(dropped, 0, g_true).astype(np.int8)

    if territory is not None:
        return _call_exome(chrom, mode, male, rng, xrng, territory, g_true, g_called, dropped)

    # False positives: mostly unique positions, a tenth at recurrent sites.
    mb = chrom.length / 1e6
    pool = rng.integers(1, chrom.length, size=max(1, int(50 * mb)))
    taken = set(chrom.pos.tolist())
    fp_sites: dict[int, list[int]] = {}
    for s in range(n):
        k = rng.poisson(mode["fp_per_mb"] * mb)
        systematic = rng.random(k) < 0.1
        positions = np.where(systematic, rng.choice(pool, size=k), rng.integers(1, chrom.length, size=k))
        for p in set(positions.tolist()) - taken:
            fp_sites.setdefault(p, []).append(s)
    fp_pos = np.array(sorted(fp_sites), dtype=np.int64)
    fp_ref, fp_alt = _alleles(len(fp_pos), rng, ti_fraction=1 / 3)

    half = male if chrom.is_x else np.zeros(n, dtype=bool)
    rows = []
    for i in np.flatnonzero(g_called.any(axis=1)):
        ad_ref, ad_alt = _depths(g_called[i], False, half, rng)
        rows.append((chrom.name, int(chrom.pos[i]), chrom.ref[i], chrom.alt[i], g_called[i], ad_ref, ad_alt))
    fp_count = np.zeros(n, dtype=np.int64)
    in_window = np.zeros(n, dtype=np.int64)
    for p, r, a in zip(fp_pos, fp_ref, fp_alt):
        g = np.zeros(n, dtype=np.int8)
        g[fp_sites[int(p)]] = 1
        if difficult_window is not None and difficult_window[0] <= p <= difficult_window[1]:
            in_window += g
        else:
            fp_count += g
        ad_ref, ad_alt = _depths(g, True, half, rng)
        rows.append((chrom.name, int(p), r, a, g, ad_ref, ad_alt))
    if difficult_window is not None:
        planted = _plant_window(difficult_window, difficult_errors, n, taken | set(fp_sites), drng)
        pos = np.array(sorted(planted), dtype=np.int64)
        ref, alt = _alleles(len(pos), drng, ti_fraction=1 / 3)
        for p, r, a in zip(pos, ref, alt):
            g = np.zeros(n, dtype=np.int8)
            g[planted[int(p)]] = 1
            in_window += g
            ad_ref, ad_alt = _depths(g, True, half, drng)
            rows.append((chrom.name, int(p), r, a, g, ad_ref, ad_alt))
    rows.sort(key=lambda row: row[1])
    tallies = {
        "true": (g_true > 0).sum(axis=0),
        "retained": ((g_true > 0) & ~dropped).sum(axis=0),
        "fp": fp_count,
    }
    if difficult_window is not None:
        tallies["fp_difficult"] = in_window
    return rows, tallies


def _plant_window(window: tuple[int, int], rate: float, n: int, taken: set[int], drng) -> dict[int, list[int]]:
    """False calls planted in one window, as the calling modes plant theirs.

    Parameters
    ----------
    window
        1-based inclusive ``(start, end)``.
    rate
        False calls per sample per Mb of the window.
    n
        Number of samples.
    taken
        Positions already used (true sites and the mode's errors); planted
        calls skip them, so a window record is either the mode's or planted.

    Returns
    -------
    dict
        Position to the samples called non-reference there.
    """
    lo, hi = window
    mb = (hi - lo + 1) / 1e6
    pool = drng.integers(lo, hi + 1, size=max(1, int(50 * mb)))
    sites: dict[int, list[int]] = {}
    for s in range(n):
        k = drng.poisson(rate * mb)
        systematic = drng.random(k) < 0.1
        positions = np.where(systematic, drng.choice(pool, size=k), drng.integers(lo, hi + 1, size=k))
        for p in set(positions.tolist()) - taken:
            sites.setdefault(p, []).append(s)
    return sites


def _call_exome(chrom, mode, male, rng, xrng, territory, g_true, g_called, dropped):
    """Exome half of :func:`_call_mode`; see there."""
    n = g_true.shape[1]
    iv = territory.intervals[core_name(chrom.name)]
    on = territory.contains_many(chrom.name, chrom.pos)
    n_off = int((~on).sum())
    p_keep = min(1.0, OFF_TARGET_SHARE * int(on.sum()) / max(n_off, 1))
    keep = on | (xrng.random(len(chrom.pos)) < p_keep)
    terr_bp = int((iv[:, 1] - iv[:, 0] + 1).sum())
    terr_mb = terr_bp / 1e6

    pool = _on_territory(iv, xrng, max(1, int(50 * terr_mb)))
    taken = set(chrom.pos.tolist())
    fp_sites: dict[int, list[int]] = {}
    off_sites: dict[int, list[int]] = {}
    for s in range(n):
        k = xrng.poisson(mode["fp_per_mb"] * terr_mb)
        systematic = xrng.random(k) < 0.1
        positions = np.where(systematic, xrng.choice(pool, size=k), _on_territory(iv, xrng, k))
        for p in set(positions.tolist()) - taken:
            fp_sites.setdefault(p, []).append(s)
        k_off = xrng.poisson(OFF_TARGET_SHARE * mode["fp_per_mb"] * terr_mb)
        stray = xrng.integers(1, chrom.length, size=k_off)
        stray = stray[~territory.contains_many(chrom.name, stray)]
        for p in set(stray.tolist()) - taken:
            off_sites.setdefault(p, []).append(s)

    half = male if chrom.is_x else np.zeros(n, dtype=bool)
    rows = []
    for i in np.flatnonzero(g_called.any(axis=1) & keep):
        ad_ref, ad_alt = _depths(g_called[i], False, half, rng)
        rows.append((chrom.name, int(chrom.pos[i]), chrom.ref[i], chrom.alt[i], g_called[i], ad_ref, ad_alt))
    fp_count = np.zeros(n, dtype=np.int64)
    for sites, counted in ((fp_sites, True), (off_sites, False)):
        pos = np.array(sorted(sites), dtype=np.int64)
        ref, alt = _alleles(len(pos), xrng, ti_fraction=1 / 3)
        for p, r, a in zip(pos, ref, alt):
            g = np.zeros(n, dtype=np.int8)
            g[sites[int(p)]] = 1
            if counted:
                fp_count += g
            ad_ref, ad_alt = _depths(g, True, half, rng)
            rows.append((chrom.name, int(p), r, a, g, ad_ref, ad_alt))
    rows.sort(key=lambda row: row[1])
    tallies = {
        "true": (g_true[on] > 0).sum(axis=0),
        "retained": ((g_true[on] > 0) & ~dropped[on]).sum(axis=0),
        "fp": fp_count,
        "n_off_errors": len(off_sites),
        "n_fp_sites": len(fp_sites),
        "n_on_true_rows": int((g_called.any(axis=1) & on).sum()),
        "n_off_true_rows": int((g_called.any(axis=1) & keep & ~on).sum()),
    }
    return rows, tallies


def simulate(
    out_dir: str,
    n_unrelated: int = 80,
    n_families: int = 20,
    kids_per_family: int = 2,
    n_panel: int = 300,
    n_autosomes: int = 3,
    chrom_length: int = 3_000_000,
    n_controls: int = 200,
    seed: int = 1,
    modes: dict[str, dict[str, float]] | None = None,
    anomalies: bool = True,
    merged: str | None = None,
    assay: str = "genome",
    target_fraction: float = 0.02,
    padding: int = 50,
    difficult_errors: float = 0.0,
) -> dict:
    """Simulate a cohort, call it in several modes, and write everything.

    Files written to ``out_dir``: ``<mode>.vcf.gz`` and ``<mode>.truth.json``
    for each mode, ``panel.vcf.gz`` (error-free reference panel),
    ``cohort.ped``, and ``controls.tsv``. With ``merged`` (``"missing"`` or
    ``"ref"``), also ``<mode>.merged.vcf.gz``: the same calls written as a
    merge of single-sample VCFs, recorded as ``merged_vcf`` in the manifest.

    ``assay="exome"`` also writes ``targets.bed`` (0-based, exon-like
    intervals covering about ``target_fraction`` of every chromosome, X
    included). True variants are called on target (an ``OFF_TARGET_SHARE``
    share of off-target ones too), errors are planted over the target bases
    padded by ``padding`` bp, plus a few off-target errors, and the truth
    (``fp_per_mb``, sensitivity) counts on-target sites per
    target Mb. ``panel.vcf.gz`` holds on-target sites only, so an exome
    bundle built from it matches. The cohort generator is consumed exactly
    as for a genome; every exome-only draw uses a second generator seeded
    ``seed + 104729``. The manifest gains ``assay``, ``targets``,
    ``padding`` and ``target_autosome_mb``.

    ``difficult_errors`` (genome only) plants that many extra false calls
    per sample per Mb in one window per autosome, starting at
    ``DIFFICULT_WINDOW_START`` of the chromosome and covering
    ``DIFFICULT_WINDOW_SHARE`` of it (4%, so the main territory stays 96% of
    the autosomes), and writes the windows to ``difficult.bed`` (0-based,
    category ``user``, so ``vcq run --difficult difficult.bed`` sets them
    aside as region ``user``). The truth's ``fp_per_mb`` then counts errors
    outside the windows per Mb outside them (``main_autosome_mb``), as a run
    with the windows set aside measures; ``difficult_fp_per_mb`` is the rate
    inside them and ``whole_fp_per_mb`` the rate over all autosomes, as a
    run with ``--no-difficult`` sees. Sensitivity is unaffected (planted
    calls are false) and stays over all autosomes. The planted calls use a
    generator seeded ``seed + 7919``, so the cohort generator is consumed as
    without them; the default 0 writes exactly what it wrote before.

    Returns a manifest dict with the file paths and the true rates.
    """
    if difficult_errors < 0:
        raise UsageError(f"difficult_errors must be at least 0, got {difficult_errors}")
    if difficult_errors > 0 and assay != "genome":
        raise UsageError("difficult_errors is for genome simulations only")
    if assay == "exome" and not 0 < target_fraction < 1:
        raise UsageError(f"target_fraction must be between 0 and 1, got {target_fraction}")
    if assay not in ("genome", "exome"):
        raise ValueError(f"assay must be 'genome' or 'exome', not {assay!r}")
    if merged not in (None, "missing", "ref"):
        raise ValueError(f"merged must be None, 'missing', or 'ref', not {merged!r}")
    modes = MODES if modes is None else modes
    os.makedirs(out_dir, exist_ok=True)
    rng = np.random.default_rng(seed)

    # Cohort layout: unrelated founders, then family founders, then children.
    founders_sex = [1 + (i % 2) for i in range(n_unrelated)]
    families = []
    for f in range(n_families):
        families.append((n_unrelated + 2 * f, n_unrelated + 2 * f + 1))
        founders_sex += [1, 2]
    kid_sex = [[int(rng.integers(1, 3)) for _ in range(kids_per_family)] for _ in families]
    names = [f"U{i:03d}" for i in range(n_unrelated)]
    ped = [(name, name, "0", "0", s) for name, s in zip(names, founders_sex)]
    sex = list(founders_sex)
    for f in range(n_families):
        names += [f"F{f:02d}_dad", f"F{f:02d}_mom"]
        ped += [(f"F{f:02d}", names[-2], "0", "0", 1), (f"F{f:02d}", names[-1], "0", "0", 2)]
    for f, sexes in enumerate(kid_sex):
        for k, s in enumerate(sexes):
            names.append(f"F{f:02d}_kid{k + 1}")
            ped.append((f"F{f:02d}", names[-1], f"F{f:02d}_dad", f"F{f:02d}_mom", s))
            sex.append(s)
    male = np.array(sex) == 1
    with open(os.path.join(out_dir, "cohort.ped"), "w") as out:
        for fam, sid, dad, mom, s in ped:
            out.write(f"{fam}\t{sid}\t{dad}\t{mom}\t{s}\t-9\n")

    chrom_names = [f"chr{i + 1}" for i in range(n_autosomes)] + ["chrX"]
    contigs = dict.fromkeys(chrom_names, chrom_length)
    chroms = [
        _true_chrom(name, chrom_length, seed * 1000 + 17 * i, name == "chrX",
                    n_panel, founders_sex, families, kid_sex, rng)
        for i, name in enumerate(chrom_names)
    ]

    territory = xrng = targets_path = None
    if assay == "exome":
        xrng = np.random.default_rng(seed + _EXOME_SEED_OFFSET)
        targets_path = os.path.join(out_dir, "targets.bed")
        with open(targets_path, "w") as out:
            for name in chrom_names:
                for start, end in _targets(chrom_length, target_fraction, xrng, padding):
                    out.write(f"{name}\t{start - 1}\t{end}\n")
        territory = Territory.from_bed(targets_path, padding, SIMULATED)

    panel_rows = []
    for c in chroms:
        panel_keep = c.panel.any(axis=1)
        if territory is not None:
            panel_keep &= territory.contains_many(c.name, c.pos)
        for i in np.flatnonzero(panel_keep):
            panel_rows.append((c.name, int(c.pos[i]), c.ref[i], c.alt[i], c.panel[i], None, None))
    panel_path = os.path.join(out_dir, "panel.vcf.gz")
    _write_vcf(panel_path, [f"P{i:03d}" for i in range(n_panel)], contigs, panel_rows, with_ad=False)

    # Positive controls: true non-reference genotypes on the autosomes.
    picks = []
    autosomes = [c for c in chroms if not c.is_x]
    if territory is not None:
        # Exome: 90% of controls on the padded targets (from xrng, so the
        # genome stream is untouched); the rest anywhere, which keeps the
        # "outside targets" status exercised.
        cand = [(c, i, s) for c in autosomes
                for i, s in zip(*np.nonzero((c.cohort > 0) & territory.contains_many(c.name, c.pos)[:, None]))]
        for k in xrng.choice(len(cand), size=min(round(0.9 * n_controls), len(cand)), replace=False):
            c, i, s = cand[int(k)]
            picks.append((names[s], c.name, int(c.pos[i]), c.ref[i], c.alt[i],
                          "0/1" if c.cohort[i, s] == 1 else "1/1"))
    while len(picks) < n_controls:
        c = autosomes[int(rng.integers(len(autosomes)))]
        i, s = int(rng.integers(len(c.pos))), int(rng.integers(len(names)))
        if c.cohort[i, s] > 0:
            picks.append((names[s], c.name, int(c.pos[i]), c.ref[i], c.alt[i],
                          "0/1" if c.cohort[i, s] == 1 else "1/1"))
    controls_path = os.path.join(out_dir, "controls.tsv")
    with open(controls_path, "w") as out:
        out.write("sample\tchrom\tpos\tref\talt\tgenotype\tsource\n")
        for row in picks:
            out.write("\t".join(map(str, row)) + "\tsimulated truth\n")

    manifest = {
        "ped": os.path.join(out_dir, "cohort.ped"),
        "panel": panel_path,
        "controls": controls_path,
        "samples": names,
        "modes": {},
    }
    autosome_mb = territory.autosome_mb if territory is not None else n_autosomes * chrom_length / 1e6
    if territory is not None:
        manifest.update(assay="exome", targets=targets_path, padding=padding,
                        target_autosome_mb=autosome_mb)
    windows: dict[str, tuple[int, int]] = {}
    main_mb = autosome_mb
    if difficult_errors > 0:
        start = int(DIFFICULT_WINDOW_START * chrom_length)
        end = start + int(round(DIFFICULT_WINDOW_SHARE * chrom_length))
        difficult_path = os.path.join(out_dir, "difficult.bed")
        with open(difficult_path, "w") as out:
            for c in autosomes:
                windows[c.name] = (start + 1, end)
                out.write(f"{c.name}\t{start}\t{end}\tuser\n")
        window_mb = (end - start) / 1e6
        main_mb = autosome_mb - n_autosomes * window_mb
        manifest.update(difficult=difficult_path, difficult_errors=difficult_errors)
    drng = np.random.default_rng(seed + _DIFFICULT_SEED_OFFSET) if windows else None
    for label, mode in modes.items():
        rows, total = [], {"true": 0, "retained": 0, "fp": 0}
        fp_difficult = 0
        counts = dict.fromkeys(("n_off_errors", "n_fp_sites", "n_on_true_rows", "n_off_true_rows"), 0)
        for c in chroms:
            chrom_rows, tallies = _call_mode(
                c, mode, male, rng, anomalies, territory, xrng, windows.get(c.name), difficult_errors, drng
            )
            rows += chrom_rows
            fp_difficult = fp_difficult + tallies.get("fp_difficult", 0)
            for key in counts:
                counts[key] += tallies.get(key, 0)
            if not c.is_x:
                for key in total:
                    total[key] = total[key] + tallies[key]
        path = os.path.join(out_dir, f"{label}.vcf.gz")
        _write_vcf(path, names, contigs, rows, with_ad=True)
        merged_path = None
        if merged:
            merged_path = os.path.join(out_dir, f"{label}.merged.vcf.gz")
            _write_vcf(merged_path, names, contigs, rows, with_ad=True, merged=merged)
        fp_per_mb = float(total["fp"].mean() / main_mb)
        sensitivity = float(total["retained"].sum() / total["true"].sum())
        truth = {
            "label": label,
            "fp_per_mb": fp_per_mb,
            "sensitivity": sensitivity,
            "settings": mode,
        }
        if windows:
            truth.update(
                difficult=manifest["difficult"],
                difficult_errors=difficult_errors,
                main_autosome_mb=main_mb,
                difficult_fp_per_mb=float(np.mean(fp_difficult) / (autosome_mb - main_mb)),
                whole_fp_per_mb=float(np.mean(total["fp"] + fp_difficult) / autosome_mb),
            )
        if territory is not None:
            truth.update(assay="exome", targets=targets_path, padding=padding,
                         target_autosome_mb=autosome_mb, n_off_target_errors=counts["n_off_errors"],
                         n_fp_sites=counts["n_fp_sites"], n_on_target_true_rows=counts["n_on_true_rows"],
                         n_off_target_true_rows=counts["n_off_true_rows"])
        truth_path = os.path.join(out_dir, f"{label}.truth.json")
        with open(truth_path, "w") as out:
            json.dump(truth, out, indent=2)
        manifest["modes"][label] = {"vcf": path, "truth": truth_path, **truth}
        if merged_path:
            manifest["modes"][label]["merged_vcf"] = merged_path
    with open(os.path.join(out_dir, "manifest.json"), "w") as out:
        json.dump(manifest, out, indent=2)
    return manifest


# --------------------------------------------------------------------------
# A cohort drawn from the 1000 Genomes reference panel, for the ancestry and
# relatedness views (docs/decisions/0011).
# --------------------------------------------------------------------------


def _child(father: np.ndarray, mother: np.ndarray, rng) -> np.ndarray:
    """Genotypes of a child: one allele from each parent, sites independent.

    Inputs and output use the reference panel's coding (alt-allele count, 3
    for missing); a child is missing wherever a parent is.
    """
    out = rng.binomial(1, np.where(father == 3, 0, father) / 2) + rng.binomial(1, np.where(mother == 3, 0, mother) / 2)
    out[(father == 3) | (mother == 3)] = 3
    return out.astype(np.int8)


def simulate_reference_cohort(out_dir: str, n_per_population: int = 24, seed: int = 0) -> dict:
    """Write a GRCh37 cohort of real 1000 Genomes genotypes with known relatives.

    Founders are drawn from peddy's 1000 Genomes reference panel at its
    ~24,000 GRCh37 sites, ``n_per_population`` from each super-population,
    so the ancestry projection and the relatedness check run for real.
    Because those people are in the ancestry model's training panel, the
    cohort checks wiring and display, not ancestry accuracy.

    Founders keep their real 1000 Genomes IDs (for example ``HG00096``),
    so a name does not give away the ancestry the report should show. The
    samples vcq adds are not real people and are named for what they are:

    * ``trio_child`` and ``trio_sib``: children of two EUR founders (listed
      correctly in the PED),
    * ``<ID>_dup``: an exact copy of the first AFR founder (a duplicate),
    * ``false_child``: a real child of two EAS founders, listed in the PED
      as the child of two unrelated SAS founders (a contradicted trio),
    * ``hidden_child``: a child of two AMR founders, absent from the PED
      (an undeclared parent-child pair).

    The VCF has GT only (no AD or DP), like many public releases.

    Returns
    -------
    dict
        ``vcf``, ``ped``, and ``expected`` (the relationships above).
    """
    import pysam

    from vcq.config import GRCH37_LENGTHS
    from vcq.scan.ancestry import POPULATIONS, load_reference, reference_sample_ids

    reference = load_reference("b37")
    if reference is None:
        raise RuntimeError("peddy's GRCh37 reference panel is not installed")
    os.makedirs(out_dir, exist_ok=True)
    rng = np.random.default_rng(seed)
    ids = reference_sample_ids()
    names: list[str] = []
    columns: list[np.ndarray] = []
    by_pop: dict[str, list[int]] = {}
    for code, pop in enumerate(POPULATIONS):
        members = rng.choice(np.flatnonzero(reference.labels == code), n_per_population, replace=False)
        for row in members:
            names.append(ids[row])
            columns.append(reference.genotypes[row])
        by_pop[pop] = list(range(len(names) - n_per_population, len(names)))

    def add(name, genotypes):
        names.append(name)
        columns.append(genotypes)

    afr, amr, eas, eur, sas = (by_pop[p] for p in POPULATIONS)
    father, mother = columns[eur[0]], columns[eur[1]]
    add("trio_child", _child(father, mother, rng))
    add("trio_sib", _child(father, mother, rng))
    dup = f"{names[afr[0]]}_dup"
    add(dup, columns[afr[0]].copy())
    add("false_child", _child(columns[eas[0]], columns[eas[1]], rng))
    add("hidden_child", _child(columns[amr[0]], columns[amr[1]], rng))
    genotypes = np.stack(columns, axis=1)  # sites x samples

    order = sorted(
        range(len(reference.sites)),
        key=lambda i: (int(reference.sites[i].split(":")[0]), int(reference.sites[i].split(":")[1])),
    )
    contigs = sorted({s.split(":")[0] for s in reference.sites}, key=int)
    text = np.array(["0/0", "0/1", "1/1", "./."])
    plain = os.path.join(out_dir, "reference_cohort.vcf")
    with open(plain, "w") as out:
        out.write("##fileformat=VCFv4.2\n")
        for c in contigs:
            out.write(f"##contig=<ID={c},length={GRCH37_LENGTHS['chr' + c]}>\n")
        out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(names) + "\n")
        for i in order:
            chrom, pos, ref, alt = reference.sites[i].split(":")
            out.write(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t" + "\t".join(text[genotypes[i]]) + "\n")
    vcf = plain + ".gz"
    pysam.tabix_compress(plain, vcf, force=True)
    pysam.tabix_index(vcf, preset="vcf", force=True)
    os.remove(plain)

    listed = {
        "trio_child": (names[eur[0]], names[eur[1]]),
        "trio_sib": (names[eur[0]], names[eur[1]]),
        "false_child": (names[sas[0]], names[sas[1]]),
    }
    parents = {p for pair in listed.values() for p in pair}
    ped = os.path.join(out_dir, "reference_cohort.ped")
    with open(ped, "w") as out:
        for name in names:
            if name in listed:
                fa, mo = listed[name]
                out.write(f"{fa}\t{name}\t{fa}\t{mo}\t0\t-9\n")
            elif name in parents:
                family = next(c for c, pair in listed.items() if name in pair)
                fam = listed[family][0]
                sex = 1 if name == listed[family][0] else 2
                out.write(f"{fam}\t{name}\t0\t0\t{sex}\t-9\n")
            else:
                out.write(f"{name}\t{name}\t0\t0\t0\t-9\n")
    expected = {
        "duplicates": [(names[afr[0]], dup)],
        "parent_child": [
            (names[eur[0]], "trio_child"),
            (names[eur[1]], "trio_child"),
            (names[eur[0]], "trio_sib"),
            (names[eur[1]], "trio_sib"),
            (names[eas[0]], "false_child"),
            (names[eas[1]], "false_child"),
            (names[amr[0]], "hidden_child"),
            (names[amr[1]], "hidden_child"),
        ],
        "siblings": [("trio_child", "trio_sib")],
        "contradicted_trio": ("false_child", names[sas[0]], names[sas[1]]),
        "trio_parents": (names[eur[0]], names[eur[1]]),
        "ancestry": {n: POPULATIONS[c] for c, pop in enumerate(POPULATIONS) for n in (names[i] for i in by_pop[pop])},
    }
    manifest = {"vcf": vcf, "ped": ped, "expected": expected}
    with open(os.path.join(out_dir, "reference_cohort.json"), "w") as fh:
        json.dump(manifest, fh, indent=1)
    return manifest
