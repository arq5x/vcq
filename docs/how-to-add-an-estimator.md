# How to add an estimator

An estimator is one class in one file. Adding one should not require
reading the rest of the codebase. The steps below take `hemizygous` as the
model; it is the shortest.

## 1. Decide what it measures

Pick one of the two shared units:

- `Quantity.FP_PER_MB`: false-positive non-reference genotype calls per
  sample per megabase of autosome.
- `Quantity.SENSITIVITY`: fraction of true non-reference genotypes detected.

If your method measures an error fraction within a class of calls (say,
singletons), multiply by that class's density to convert.
`Context.singletons_per_mb` does this for singletons.

## 2. Check the counters

Read `Counters` in `src/vcq/scan/counters.py`. If the statistic you need is
there, skip to step 3. If not:

1. Add a field. It must be a sum (an array or dict of counts).
2. Update it in `Accumulator.add`.
3. Add it to `Counters.merge` (the `_PER_SAMPLE` tuples handle arrays
   automatically).
4. Extend `assert_equal` in `tests/property/test_counters.py` so the
   merge-equals-single-pass property covers it.

## 3. Write the estimator

Create `src/vcq/estimators/my_method.py`:

```python
from vcq.estimators.base import (
    Context, Dependence, Estimate, Quantity, Skipped, mean_interval, register,
)


@register
class MyMethod:
    name = "my_method"                 # stable identifier; appears in outputs
    demography = Dependence.NONE       # NONE, LOW, or HIGH

    def estimate(self, ctx: Context) -> list[Estimate] | Skipped:
        if not enough_data(ctx):
            return Skipped(self.name, "why it could not run, in plain words")
        value, low, high = ...
        return [Estimate(
            estimator=self.name, quantity=Quantity.FP_PER_MB,
            value=value, low=low, high=high, n=n_informative,
            demography=self.demography,
            note="One sentence on the main assumption.",
            details={},                # JSON-serializable extras for plots
        )]
```

Then import the module in `src/vcq/estimators/__init__.py` and add an entry
under `[project.entry-points."vcq.estimators"]` in `pyproject.toml`.

Rules:

- Never raise for missing inputs; return `Skipped`.
- Always give an interval. If you cannot compute one, be wide and say so in
  the note.
- Keep the estimator pure: same `Context` in, same result out.
- If computing your interval is expensive (an internal bootstrap or
  jackknife), skip it when `ctx.point_only` is true and return
  `low == high == value`. The comparison bootstrap sets it in every
  replicate, where only the point value is used.
- An estimate is pooled into the score by default. Set `pooled=False` for
  one that should be reported as a check only; that changes the score, so
  it needs a decision record and a `SCORE_VERSION` bump (see
  docs/decisions/0013-spectrum-not-pooled.md).

## 4. Document it

Add `docs/estimators/my_method.md` with these headings (the registry test
checks for them):

```
## What it estimates
## Assumption
## Formula
## When it fails
```

## 5. Test it

Add `"my_method"` to the parametrized lists in
`tests/statistical/test_recovery.py`:

- **Recovery:** within tolerance of the simulated truth.
- **Null:** near zero on error-free calls (false-positive estimators).

Add unit tests for any new pure function to `tests/unit/`. If the simulator
cannot produce the signal your estimator needs, extend `vcq/simulate.py`
first; an estimator that cannot be tested against known truth should not be
merged.

## 6. Run everything

```bash
pytest && pytest -m slow
python benchmarks/validate_simulation.py
```

Update `docs/validation.md` with the new table.
