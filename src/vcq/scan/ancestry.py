"""Genetic ancestry by projection onto the 1000 Genomes reference panel.

Heterozygosity, and so the number of variants per person, differs by
ancestry (people of recent African ancestry carry roughly 20% more
heterozygous sites than people of European ancestry). Per-sample outlier
flags therefore compare each sample with others of the same predicted
ancestry (docs/decisions/0011-ancestry-and-relatedness-by-default.md).

The model is peddy's: genotypes at peddy's ~24,000 sites, a whitened
4-component PCA fitted on the 2,504 1000 Genomes samples, and a support
vector classifier on the five super-populations (AFR, AMR, EAS, EUR, SAS),
with ``UNKNOWN`` when the top class probability is below 0.65 (calibrated
with scikit-learn's ``CalibratedClassifierCV``, which replaces the
deprecated ``SVC(probability=True)`` peddy uses). vcq reuses
peddy's shipped site lists and reference genotypes but runs the projection
itself, because peddy 0.4.8 loads the reference with ``np.fromstring``,
which NumPy 2 removed, and because vcq reads genotypes only through
:mod:`vcq.scan.reader` (docs/decisions/0001-single-reader.md).

Everything here is pure: genotype matrices in, labels and coordinates out.
"""

from __future__ import annotations

import gzip
import os
from dataclasses import dataclass
from functools import lru_cache

import numpy as np

#: Builds whose coordinates match peddy's site lists.
SITE_LISTS = {"GRCh38": "GRCH38.sites", "GRCh37": "GRCH37.sites", "b37": "GRCH37.sites"}

#: Super-population labels, in the order of peddy's integer codes.
POPULATIONS = ("AFR", "AMR", "EAS", "EUR", "SAS")
UNKNOWN = "UNKNOWN"

#: Below this top-class probability a sample is ``UNKNOWN`` (peddy's cut-off).
MIN_PROBABILITY = 0.65

#: Fewest reference sites present in the VCF for a projection to be made.
#: peddy's lists hold ~24,000 genome-wide; a single chromosome or a small
#: panel carries a few hundred, too few for stable components.
MIN_SITES = 5000

#: Number of reference samples in peddy's 1000 Genomes genotype matrix.
_N_REFERENCE = 2504


@dataclass(frozen=True)
class Reference:
    """The 1000 Genomes reference panel at peddy's sites.

    Attributes
    ----------
    sites
        ``"chrom:pos:ref:alt"`` strings, shape ``(n_sites,)``.
    genotypes
        ``int8`` alt-allele counts, shape ``(2504, n_sites)``.
    labels
        Super-population code per reference sample (index into
        :data:`POPULATIONS`), shape ``(2504,)``.
    """

    sites: tuple[str, ...]
    genotypes: np.ndarray
    labels: np.ndarray


@lru_cache(maxsize=1)
def reference_sample_ids() -> tuple[str, ...]:
    """1000 Genomes phase 3 sample IDs, in the row order of peddy's reference matrix.

    peddy ships genotypes and population codes but no sample names; the order
    is the phase 3 release order (``vcq/data/1kg_phase3_samples.txt``, checked
    genotype for genotype against the release's chr22 VCF).
    """
    from importlib import resources

    text = resources.files("vcq").joinpath("data/1kg_phase3_samples.txt").read_text(encoding="utf-8")
    ids = tuple(line.strip() for line in text.splitlines() if line.strip() and not line.startswith("#"))
    if len(ids) != _N_REFERENCE:
        raise ValueError(f"expected {_N_REFERENCE} reference sample IDs, found {len(ids)}")
    return ids


@lru_cache(maxsize=2)
def load_reference(build: str) -> Reference | None:
    """peddy's reference panel for ``build``, or ``None`` if there is none.

    Reads the site list and the gzipped genotype matrix that peddy ships,
    and the population labels from peddy's PCA module. Never imports cyvcf2.
    """
    if build not in SITE_LISTS:
        return None
    try:
        import peddy
        from peddy.pca import _str as labels_text
    except ImportError:
        return None
    base = os.path.join(os.path.dirname(peddy.__file__), SITE_LISTS[build])
    if not (os.path.exists(base) and os.path.exists(base + ".bin.gz")):
        return None
    with open(base) as fh:
        sites = tuple(line.strip() for line in fh if line.strip())
    with gzip.open(base + ".bin.gz", "rb") as fh:
        raw = np.frombuffer(fh.read(), dtype=np.uint8)
    genotypes = raw.reshape(-1, _N_REFERENCE).T.astype(np.int8)
    labels = np.array([int(x) for x in labels_text.split("|")], dtype=np.int64)
    return Reference(sites=sites, genotypes=genotypes, labels=labels)


@dataclass(frozen=True)
class AncestryResult:
    """Predicted ancestry for every sample.

    Attributes
    ----------
    status
        ``"ok"`` or ``"skipped"`` (see ``reason``).
    reason
        Why the projection was skipped; empty when it ran.
    samples
        Sample names, in VCF order.
    label
        Super-population per sample, or ``UNKNOWN``, shape ``(n_samples,)``.
    probability
        Top class probability per sample, shape ``(n_samples,)``.
    pcs
        Coordinates on the reference's first four components, shape
        ``(n_samples, 4)``.
    n_sites
        Reference sites found in the VCF and used.
    missing
        Missing genotypes per sample at those sites, shape ``(n_samples,)``.
        Read before the scan, it breaks ties when close relatives are pruned
        from the carrier spectrum (:func:`vcq.scan.sketch.spectrum_set`).
    """

    status: str
    reason: str = ""
    samples: tuple[str, ...] = ()
    label: tuple[str, ...] = ()
    probability: np.ndarray | None = None
    pcs: np.ndarray | None = None
    n_sites: int = 0
    missing: np.ndarray | None = None

    @classmethod
    def skipped(cls, reason: str) -> "AncestryResult":
        return cls(status="skipped", reason=reason)

    def counts(self) -> dict[str, int]:
        """Samples per predicted label."""
        out: dict[str, int] = {}
        for lab in self.label:
            out[lab] = out.get(lab, 0) + 1
        return dict(sorted(out.items()))

    def to_dict(self) -> dict:
        d = {
            "status": self.status,
            "reason": self.reason,
            "n_sites": self.n_sites,
            "method": "peddy reference panel (1000 Genomes), PCA + SVC",
            "counts": self.counts(),
            "samples": [],
        }
        if self.status == "ok":
            d["samples"] = [
                {
                    "sample": s,
                    "ancestry": lab,
                    "probability": round(float(p), 3),
                    **{f"PC{k + 1}": round(float(v), 4) for k, v in enumerate(pc)},
                }
                for s, lab, p, pc in zip(self.samples, self.label, self.probability, self.pcs)
            ]
        return d


def project(samples: list[str], genotypes: np.ndarray, found: np.ndarray, reference: Reference) -> AncestryResult:
    """Predict each sample's super-population from genotypes at reference sites.

    Parameters
    ----------
    samples
        Sample names, shape ``(n_samples,)``.
    genotypes
        Genotypes at the found sites, coded 0/1/2 and 3 for missing (peddy's
        coding, kept so the model sees what peddy's does), shape
        ``(n_samples, found.sum())``.
    found
        Which reference sites the VCF has, bool, shape ``(n_reference_sites,)``.
    reference
        From :func:`load_reference`.

    Returns
    -------
    AncestryResult
        Skipped when fewer than :data:`MIN_SITES` sites were found.
    """
    from sklearn.calibration import CalibratedClassifierCV
    from sklearn.decomposition import PCA
    from sklearn.pipeline import make_pipeline
    from sklearn.svm import SVC

    n_sites = int(found.sum())
    if n_sites < MIN_SITES:
        return AncestryResult.skipped(
            f"only {n_sites} of the {len(reference.sites)} ancestry reference sites are in the VCF "
            f"(need {MIN_SITES}); ancestry needs genome-wide data"
        )
    background = reference.genotypes[:, found].astype(np.int32)
    model = make_pipeline(
        PCA(n_components=4, whiten=True, svd_solver="randomized", random_state=0),
        # peddy uses SVC(probability=True); scikit-learn 1.9 deprecates it in
        # favour of this equivalent sigmoid (Platt) calibration.
        CalibratedClassifierCV(SVC(C=2), method="sigmoid", ensemble=False),
    )
    model.fit(background, reference.labels)
    query = genotypes.astype(np.int32)
    proba = model.predict_proba(query)
    best = proba.argmax(axis=1)
    top = proba.max(axis=1)
    classes = model.classes_
    pca = model.named_steps["pca"]
    label = tuple(POPULATIONS[classes[b]] if p >= MIN_PROBABILITY else UNKNOWN for b, p in zip(best, top))
    pcs = pca.transform(query)
    return AncestryResult(
        status="ok",
        samples=tuple(samples),
        label=label,
        probability=top,
        pcs=pcs,
        n_sites=n_sites,
        missing=(genotypes == 3).sum(axis=1),
    )


def groups(result: AncestryResult | None, n_samples: int, min_size: int) -> tuple[np.ndarray, list[str]]:
    """Comparison group per sample for ancestry-aware outlier flags.

    A sample is compared within its predicted super-population when that
    group has at least ``min_size`` samples. Samples in smaller groups, with
    ``UNKNOWN`` ancestry, or with no ancestry result fall in group 0,
    ``"cohort"``, and are compared with the whole cohort.

    Returns
    -------
    index, names
        ``index``: int group per sample, shape ``(n_samples,)``; ``names``:
        the group names (a super-population or ``"cohort"``).
    """
    if result is None or result.status != "ok":
        return np.zeros(n_samples, dtype=np.int64), ["cohort"]
    labels = np.array(result.label)
    names = ["cohort"]
    index = np.zeros(n_samples, dtype=np.int64)
    for pop in POPULATIONS:
        members = labels == pop
        if members.sum() >= min_size:
            names.append(pop)
            index[members] = len(names) - 1
    return index, names
