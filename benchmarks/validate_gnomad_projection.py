"""Does the gnomAD projection predict an independent cohort, and are injected errors recovered?

Run: python benchmarks/validate_gnomad_projection.py
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from simulate_panel import inject_errors, simulate  # noqa: E402

from vcq.config import SIMULATED  # noqa: E402
from vcq.expectations.gnomad import build_provider  # noqa: E402
from vcq.scan.territory import Territory  # noqa: E402
from vcq.stats.sfs_fit import (  # noqa: E402
    bin_spectrum,
    block_bootstrap,
    compare,
    default_bins,
    fit_errors,
    scale_fit,
    shape_fit,
)

WINDOWS, WINDOW_MB = 24, 1.0


def report(label, panel, cohort, weights, seed):
    n, mb = sum(cohort.values()), WINDOWS * WINDOW_MB
    sites, spectra, (het, hom, novel), carriers = simulate(panel, cohort, WINDOWS, WINDOW_MB, seed)
    exp = build_provider(sites, weights, Territory.from_regions([("chr1", 1, round(mb * 1e6))], SIMULATED))
    bins = default_bins(n)
    expected = exp.carrier_spectrum(n)
    obs = spectra.sum(axis=0)
    print(f"\n== {label}: panel {panel}, cohort {cohort}, {mb:.0f} Mb, max_n {exp.max_n}")
    print("bin        observed   expected   obs/exp")
    for (a, b), o, e in zip(bins, bin_spectrum(obs, bins), bin_spectrum(expected, bins) * mb):
        print(f"{a:>4}-{b:<4} {o:>10.0f} {e:>10.0f} {o / e:>9.3f}")
    kl = block_bootstrap(spectra, lambda s: shape_fit(bin_spectrum(s, bins), bin_spectrum(expected, bins)).kl_bits)
    ratio = block_bootstrap(spectra, lambda s: scale_fit(bin_spectrum(s, bins), bin_spectrum(expected, bins), mb).ratio)
    print(f"shape KL  {kl[0]:.2e} bits/site (95% {kl[1]:.2e} to {kl[2]:.2e})")
    print(f"scale     {ratio[0]:.3f} (95% {ratio[1]:.3f} to {ratio[2]:.3f})")
    g = exp.genotypes
    print(f"het/sample/Mb   observed {het:8.1f}  expected {g['het']:8.1f}  admixed-model {g['het_admixed']:8.1f}")
    print(f"hom/sample/Mb   observed {hom:8.1f}  expected {g['homalt']:8.1f}  Wahlund term {g['wahlund']:.1f}")
    print(f"novel/sample/Mb observed {novel:8.2f}  expected {exp.novel_per_mb:8.2f}")

    print("injected fp/Mb, miss  ->  fitted fp/Mb, miss | KL bits | scale")
    runs = {}
    for fp, miss in ((0, 0), (5, 0), (0, 0.05), (5, 0.05), (20, 0.10)):
        w = inject_errors(carriers, n, WINDOW_MB, fp, miss, seed)
        runs[(fp, miss)] = w
        e, m = fit_errors(w.sum(axis=0), lambda x: exp.carrier_spectrum(n, x), n, mb)
        o = bin_spectrum(w.sum(axis=0), bins)
        x = bin_spectrum(expected, bins)
        kl, scale = shape_fit(o, x).kl_bits, scale_fit(o, x, mb).ratio
        print(f"   {fp:>5.1f}, {miss:.2f}       ->  {e:>6.2f}, {m:.3f}    | {kl:.2e} | {scale:.3f}")
    c = compare(runs[(5, 0.05)], runs[(20, 0.10)], expected, WINDOW_MB)
    print(
        f"compare (5, 0.05) vs (20, 0.10): delta {c.delta:.1f}/Mb "
        f"(95% {c.low:.1f} to {c.high:.1f}), support for A {c.support_a:.2f}"
    )


if __name__ == "__main__":
    report("one group", {"A": 2000}, {"A": 40}, {"A": 1.0}, seed=11)
    report("two groups", {"A": 2000, "B": 2000}, {"A": 20, "B": 20}, {"A": 0.5, "B": 0.5}, seed=501)
