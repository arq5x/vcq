"""vcq: truth-free quality assessment for multi-sample VCFs.

Only the names imported here are public API. Everything else may change
between releases without notice.

>>> import vcq
>>> result = vcq.run("cohort.vcf.gz", build="GRCh38")   # doctest: +SKIP
>>> print(result.summary())                              # doctest: +SKIP
"""

__version__ = "0.0.1"

from vcq.api import compare, run  # noqa: E402
from vcq.estimators.base import (  # noqa: E402
    Context,
    Dependence,
    Estimate,
    Estimator,
    Quantity,
    Skipped,
    register,
)
from vcq.results import Comparison, RunResult  # noqa: E402
from vcq.scoring import Score  # noqa: E402

__all__ = [
    "run", "compare", "RunResult", "Comparison", "Score",
    "Estimator", "Estimate", "Skipped", "Context", "Quantity", "Dependence", "register",
    "__version__",
]
