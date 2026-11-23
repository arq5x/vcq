# transmission: do parental variants reach the children?

## What it estimates

Both false-positive calls per sample per Mb (`fp_per_mb`) and sensitivity.

## Assumption

When one parent is heterozygous and the other is homozygous reference, a
real variant is inherited with probability one half. An error in the parent
is not inherited.

## Formula

Over informative parent-child pairs:

- `t_common`: share of common parental hets seen in the child. Common
  variants are almost surely real, so `t_common = 0.5 * sensitivity`, and
  `sensitivity = 2 * t_common`.
- `t_singleton`: the same for singletons private to one parent. Then
  `precision of singletons = t_singleton / t_common`, and the error fraction
  is one minus that.

The false-positive estimate is the error fraction times singletons per
founder per Mb. Intervals are a bootstrap over trios.

## When it fails

- No trios: skipped.
- It conditions on the parent's het being called, so dropout shared by
  parent and child (a missing region, a shared batch effect) is invisible.
  In simulation this makes its sensitivity read a few points high.
- A missed het in the "hom-ref" parent lets the child inherit from that
  parent instead, inflating `t_common` slightly.
- Sample swaps or wrong pedigrees destroy it; validate the pedigree first.
- Counts singleton errors only; recurrent artifacts are missed.
