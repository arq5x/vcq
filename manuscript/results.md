# Pilot results (provisional)

NYGC callset, chr22, 3,202 samples, 601 usable trios, 42.2 Mb outside
difficult regions. Run 2026-12-22 at commit e3fe1f0 with `pilot.py`; about
18 minutes a run. gnomAD contains these samples (see README.md).

## Experiment 0: all variants against PASS only

| | all | PASS |
|---|---|---|
| calls per sample per Mb | 1,451 | 1,417 |
| singletons per sample per Mb | 6.66 | 6.23 |
| false calls per Mb, `transmission` | 0.354 (0.287 to 0.421) | 0.306 (0.241 to 0.370) |
| false calls per Mb, `sharing` | 0.116 (0.050 to 0.174) | 0.311 (0.260 to 0.361) |
| false calls per Mb, `allele_fraction` | 0.000 | 0.009 (0.003 to 0.018) |
| false calls per Mb, `titv`, `spectrum` | 0 | 0 |
| recall, `transmission` | 98.2% (97.7 to 98.6) | 98.7% (98.2 to 99.1) |
| recall, `sharing` | 97.3% (96.6 to 98.1) | 100% (at its limit) |
| sites against gnomAD's expectation | 0.90 | 0.84 |

The prediction (false calls fall, recall falls slightly) held only in part.
`transmission` fell within its interval, `sharing` rose, and recall rose:
vcq's recall is measured at sites the callset contains, so removing a site
altogether does not count as a miss. The site count does show it.

## Why the difference is small

`filtered_transmission.py`, 17 Mb of chr22, no vcq estimator. Share of
parents' singletons reaching the child:

| | SNVs | indels |
|---|---|---|
| PASS | 0.464 (n = 131,604) | 0.470 (n = 9,250) |
| failed the filter | 0.359 (n = 2,776) | 0.395 (n = 6,180) |

Relative to PASS, about 23% (SNVs) and 16% (indels) of the failed
singletons look false; the rest are real. All against PASS is therefore a
weak contrast outside difficult regions.

## Open

- `sharing` disagrees with `transmission` on all variants and sits at its
  recall limit on PASS. Suspected, not shown: background sharing within an
  ancestry group in a five-ancestry cohort.
- `transmission` finds about 5% of PASS singletons false; `titv` and
  `allele_fraction` find almost none. The excess that is not inherited has
  a low allele fraction (mostly 0.1 to 0.4) and is 58% transitions, between
  random errors (33%) and inherited singletons (69%). That fits a mix of
  errors and real mutations acquired in the cell lines the DNA came from.
- `allele_fraction` misses that low-fraction excess. It used an assumed
  error shape, because there was no chrX to learn one from.
