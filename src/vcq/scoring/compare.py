"""Comparing two callsets: the paired bootstrap.

When two callsets contain the same samples, much of the sampling noise in
their scores is shared: the same people, the same genome, the same trios and
controls. Treating the two scores as independent overstates the uncertainty
of their difference. The paired bootstrap draws one resample and applies it
to *both* callsets, rebuilds each callset's counters from that draw, reruns
every estimator, and records the difference in score, precision, and
sensitivity. The spread of those differences is the interval.

Resampling works on counters, never on the VCF (rule 1). The scan keeps one
``Counters`` per genomic block; because counters are sums (rule 2), a
replicate's counters are a weighted sum of blocks (weight = how often the
block was drawn), optionally followed by indexing the per-sample and
per-trio axes.

What is resampled (``units``):

* ``"both"`` (the default, as the design specifies): samples and genomic
  blocks together. A replicate's counters are the weighted block sum, then
  the sample axis is resampled (stratified so the founder count is fixed;
  trios follow their child; controls follow their sample and block).
  Independent per-genotype noise is resampled along both axes, so it is
  counted roughly three times over and the interval is conservative (wider
  by up to about the square root of three). On simulated data that margin
  also absorbs the estimators' small biases in the difference; see
  docs/decisions/0010-paired-bootstrap.md.
* ``"blocks"``: genomic blocks of ``block_size`` bp only. Every count varies,
  including site-level ones (frequency-class Ti/Tv, carrier histograms),
  and so does the scanned length; samples stay fixed.
* ``"samples"``: samples only. Site-level counts cannot be recomputed
  without the sites, so they do not vary.

Each replicate pools its estimates with the random-effects weights of the
full-data run, held fixed. At the full data that reproduces the reported
pooled value exactly, so the replicate statistic is the reported score
statistic, and each estimator's own interval need not be recomputed inside
every replicate (``Context.point_only``). Estimators with no pooled estimate
in the full run (``spectrum``; the singleton estimators of a callset flagged
for missing singletons) cannot move the score and are not rerun.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from vcq.config import RunConfig
from vcq.estimators.base import MISSING_AS_UNKNOWN, Context, Estimate, Quantity, Skipped, all_estimators
from vcq.expectations.base import ExpectationProvider
from vcq.scan.counters import UNPLACED, ControlSet, Counters
from vcq.scan.sketch import Pedigree
from vcq.scoring import _f

#: Default number of bootstrap replicates for a comparison.
REPLICATES = 200

#: Fewest successful replicates, as a fraction of those requested, for the
#: paired interval to be reported; otherwise the comparison falls back.
MIN_SUCCESS_FRACTION = 0.5


@dataclass(frozen=True)
class BootstrapInput:
    """What one callset contributes to a comparison bootstrap.

    Kept out of the JSON: it holds counters, not results.

    Attributes
    ----------
    blocks
        Block key ``(contig, index)`` to that block's counters.
    block_mb
        Block key to scanned ``(autosome_mb, x_mb)``.
    block_size
        Block length in base pairs. Two callsets pair only if they agree.
    pedigree
        Cohort structure with sex already inferred.
    config
        The run configuration.
    estimates
        The full-data estimates; they fix the pooling weights.
    expectations, controls
        As passed to the estimators in the full run.
    control_obs
        The full scan's control observations (control number to genotype
        and depths), shared by every replicate.
    context
        Further :class:`~vcq.estimators.base.Context` fields from the full
        run (``spectrum_stratum``, ``pairs``, ``n_pruned``), passed to every
        replicate unchanged; they describe sites and pairs, not the sample
        draw.
    """

    blocks: dict[tuple[str, int], Counters]
    block_mb: dict[tuple[str, int], tuple[float, float]]
    block_size: int
    pedigree: Pedigree
    config: RunConfig
    estimates: list[Estimate]
    expectations: ExpectationProvider | None = None
    controls: ControlSet | None = None
    control_obs: dict = field(default_factory=dict)
    context: dict = field(default_factory=dict)


@dataclass(frozen=True)
class BootstrapResult:
    """Replicate differences ``a - b`` for score, precision, and sensitivity.

    Attributes
    ----------
    score, precision, sensitivity
        Successful replicates' differences, shape ``(n_ok,)``. Score is on
        the 0 to 100 scale; precision and sensitivity are fractions.
    failed
        Replicates where either callset lost a whole component.
    """

    score: np.ndarray
    precision: np.ndarray
    sensitivity: np.ndarray
    failed: int


def pool_weights(estimates: list[Estimate]) -> np.ndarray:
    """Random-effects weights, as :func:`vcq.scoring.pool` computes them.

    ``(weights * values).sum() / weights.sum()`` equals ``pool(estimates).value``
    (a unit test holds the two together).

    Returns
    -------
    numpy.ndarray
        One weight per estimate, shape ``(len(estimates),)``.
    """
    v = np.array([e.value for e in estimates], dtype=float)
    se = np.array([max((e.high - e.low) / 3.92, 0.02 * abs(e.value), 1e-9) for e in estimates])
    if len(v) == 1:
        return np.ones(1)
    w = 1 / se**2
    fixed = (w * v).sum() / w.sum()
    q = (w * (v - fixed) ** 2).sum()
    c = w.sum() - (w**2).sum() / w.sum()
    tau2 = max(0.0, (q - (len(v) - 1)) / c)
    return 1 / (se**2 + tau2)


def draw_samples(founders: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Resample sample indexes with replacement, founders and others apart.

    Stratifying keeps the founder count fixed, so frequency classes and the
    per-founder means keep the same meaning in every replicate.

    Returns
    -------
    numpy.ndarray
        ``int`` indexes, shape ``(n_samples,)``.
    """
    out = []
    for group in (np.flatnonzero(founders), np.flatnonzero(~founders)):
        if len(group):
            out.append(rng.choice(group, size=len(group), replace=True))
    return np.concatenate(out) if out else np.zeros(0, dtype=np.int64)


def _resampled_pedigree(ped: Pedigree, idx: np.ndarray) -> tuple[Pedigree, np.ndarray]:
    """Pedigree of a sample draw, and the trio indexes that follow it.

    A trio is kept once per draw of its child. Parent indexes point at the
    parent's first copy in the draw, or ``-1`` when the parent was not
    drawn; estimators read trios through the per-trio counters, not these.
    """
    child_trio = {int(child): t for t, child in enumerate(ped.trios[:, 0])}
    first = {}
    for j, i in enumerate(idx):
        first.setdefault(int(i), j)
    trio_idx, rows = [], []
    for j, i in enumerate(idx):
        t = child_trio.get(int(i))
        if t is not None:
            _, father, mother = ped.trios[t]
            trio_idx.append(t)
            rows.append((j, first.get(int(father), -1), first.get(int(mother), -1)))
    pedigree = Pedigree(
        samples=tuple(ped.samples[i] for i in idx),
        founders=ped.founders[idx],
        trios=np.array(rows, dtype=np.int64).reshape(-1, 3),
        sex=ped.sex[idx],
    )
    return pedigree, np.array(trio_idx, dtype=np.int64)


def _resampled_controls(
    controls: ControlSet,
    observed: dict,
    ped: Pedigree,
    idx: np.ndarray,
    block_weight: dict,
    block_size: int,
) -> tuple[ControlSet, dict]:
    """Controls of a draw: each control repeated (sample draws x block draws)."""
    copies = np.bincount(idx, minlength=len(ped.samples))
    where = {s: i for i, s in enumerate(ped.samples)}
    rows, obs = [], {}
    for number, row in enumerate(controls.rows):
        s = where.get(row["sample"])
        if s is None:
            continue  # sample absent from the VCF: not usable in any replicate
        key = (row["chrom"], (int(row["pos"]) - 1) // block_size)
        for _ in range(int(copies[s]) * block_weight.get(key, 0)):
            if number in observed:
                obs[len(rows)] = observed[number]
            rows.append(row)
    return ControlSet(rows=rows, index={}), obs


def replicate(
    inp: BootstrapInput, idx: np.ndarray, block_weight: dict[tuple[str, int], int]
) -> tuple[float, float, float] | None:
    """Score, precision, and sensitivity of one bootstrap draw.

    Parameters
    ----------
    inp
        The callset's bootstrap input.
    idx
        Sample indexes drawn (in this callset's sample order).
    block_weight
        Block key to the number of times it was drawn; missing keys are 0.

    Returns
    -------
    (score, precision, sensitivity) or None
        ``None`` when no estimator of one component ran in this draw.
    """
    keys = [k for k in inp.blocks if block_weight.get(k, 0) > 0]
    if not keys:
        return None
    weights = [block_weight[k] for k in keys]
    ped, trio_idx = _resampled_pedigree(inp.pedigree, idx)
    counters = Counters.weighted_sum([inp.blocks[k] for k in keys], weights).take(idx, trio_idx)
    autosome_mb = sum(w * inp.block_mb.get(k, (0.0, 0.0))[0] for k, w in zip(keys, weights))
    x_mb = sum(w * inp.block_mb.get(k, (0.0, 0.0))[1] for k, w in zip(keys, weights))
    if autosome_mb <= 0:
        return None
    controls = None
    if inp.controls is not None:
        controls, counters.control_obs = _resampled_controls(
            inp.controls, inp.control_obs, inp.pedigree, idx, block_weight, inp.block_size
        )
    ctx = Context(
        counters,
        ped,
        inp.config,
        autosome_mb,
        x_mb,
        inp.expectations,
        controls,
        input_type=inp.config.input_type,
        point_only=True,
        **inp.context,
    )
    values: dict[tuple[str, str], float] = {}
    # Only pooled estimates enter the replicate's score (the weights below are
    # the full run's), so an estimator with none is not refitted: spectrum's
    # fit alone is most of a replicate's time.
    pooled_names = {e.estimator for e in inp.estimates if e.pooled}
    for estimator in all_estimators():
        if estimator.name not in pooled_names:
            continue
        outcome = estimator.estimate(ctx)
        if isinstance(outcome, Skipped):
            continue
        for e in outcome:
            # With merged input, compare on the hom-ref reading: it is the
            # reported value, and keeping one reading counts each estimator once.
            if e.missing_as != MISSING_AS_UNKNOWN and np.isfinite(e.value):
                values[(e.estimator, e.quantity.value)] = float(e.value)

    pooled = {}
    for quantity in Quantity:
        full = [e for e in inp.estimates if e.quantity is quantity and e.pooled and e.missing_as != MISSING_AS_UNKNOWN]
        if not full:
            return None
        w = pool_weights(full)
        keep = [
            (wi, values[(e.estimator, quantity.value)])
            for wi, e in zip(w, full)
            if (e.estimator, quantity.value) in values
        ]
        if not keep:
            return None
        pooled[quantity] = sum(wi * v for wi, v in keep) / sum(wi for wi, _ in keep)

    calls_per_mb = float((counters.het + counters.homalt).mean() / autosome_mb)
    if calls_per_mb <= 0:
        return None
    clip = lambda x: float(min(1.0, max(0.0, x)))  # noqa: E731
    precision = clip(1 - pooled[Quantity.FP_PER_MB] / calls_per_mb)
    sensitivity = clip(pooled[Quantity.SENSITIVITY])
    return _f(precision, sensitivity), precision, sensitivity


def _draw_blocks(keys: list, rng: np.random.Generator) -> dict:
    counts = np.bincount(rng.integers(len(keys), size=len(keys)), minlength=len(keys))
    return {k: int(c) for k, c in zip(keys, counts) if c}


def pairing_problem(a: BootstrapInput | None, b: BootstrapInput | None) -> str | None:
    """Why two callsets cannot be compared paired, or ``None`` if they can."""
    if a is None or b is None:
        return "per-block counters were not kept (use vcq.compare)"
    if sorted(a.pedigree.samples) != sorted(b.pedigree.samples):
        return "the callsets do not contain the same samples"
    if len(set(a.pedigree.samples)) != len(a.pedigree.samples):
        return "sample names are not unique"
    if a.block_size != b.block_size:
        return "the callsets were scanned with different block sizes"
    return None


def bootstrap(
    a: BootstrapInput,
    b: BootstrapInput,
    replicates: int = REPLICATES,
    seed: int = 0,
    paired: bool = True,
    units: str = "both",
) -> BootstrapResult:
    """Bootstrap the difference ``a - b``.

    Parameters
    ----------
    a, b
        Bootstrap inputs of the two callsets. With ``paired=True`` they must
        hold the same samples (see :func:`pairing_problem`).
    replicates
        Number of bootstrap draws.
    seed
        Seed for the draws; the same seed gives the same result.
    paired
        ``True`` draws one set of samples and blocks and applies it to both
        callsets. ``False`` draws independently for each, which ignores the
        correlation between them (kept for validation and as a reference).
    units
        What is resampled: ``"both"`` (default), ``"blocks"``, or
        ``"samples"`` (see the module docstring).

    Returns
    -------
    BootstrapResult
    """
    rng = np.random.default_rng(seed)
    keys = sorted((set(a.blocks) | set(b.blocks)) - {UNPLACED})
    keys_a = sorted(set(a.blocks) - {UNPLACED})
    keys_b = sorted(set(b.blocks) - {UNPLACED})
    pos_b = {name: i for i, name in enumerate(b.pedigree.samples)}
    to_b = np.array([pos_b.get(name, -1) for name in a.pedigree.samples], dtype=np.int64)
    by_blocks, by_samples = units in ("blocks", "both"), units in ("samples", "both")
    if not (by_blocks or by_samples):
        raise ValueError(f"units must be 'blocks', 'samples', or 'both', not {units!r}")

    def blocks(k: list) -> dict:
        return _draw_blocks(k, rng) if by_blocks else dict.fromkeys(k, 1)

    def samples(founders: np.ndarray) -> np.ndarray:
        return draw_samples(founders, rng) if by_samples else np.arange(len(founders))

    out: list[tuple[float, float, float]] = []
    failed = 0
    for _ in range(replicates):
        if paired:
            blocks_a = blocks_b = blocks(keys)
            idx_a = samples(a.pedigree.founders)
            idx_b = to_b[idx_a]
        else:
            blocks_a, blocks_b = blocks(keys_a), blocks(keys_b)
            idx_a = samples(a.pedigree.founders)
            idx_b = samples(b.pedigree.founders)
        ra, rb = replicate(a, idx_a, blocks_a), replicate(b, idx_b, blocks_b)
        if ra is None or rb is None:
            failed += 1
            continue
        out.append(tuple(x - y for x, y in zip(ra, rb)))
    diffs = np.array(out, dtype=float).reshape(-1, 3)
    return BootstrapResult(diffs[:, 0], diffs[:, 1], diffs[:, 2], failed)


def interval(values: np.ndarray) -> tuple[float, float]:
    """Percentile 95% interval of replicate values."""
    low, high = np.percentile(values, [2.5, 97.5])
    return float(low), float(high)
