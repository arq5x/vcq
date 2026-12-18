import numpy as np
from hypothesis import HealthCheck, given, settings
from hypothesis import strategies as st

from vcq.config import GRCH38
from vcq.scan.territory import Territory

raw = st.lists(
    st.tuples(st.integers(1, 5000), st.integers(1, 300)), min_size=1, max_size=12
)


@settings(max_examples=60, deadline=None, suppress_health_check=[HealthCheck.function_scoped_fixture])
@given(
    raw=raw,
    padding=st.integers(0, 60),
    queries=st.lists(st.integers(1, 6000), min_size=1, max_size=30),
    span=st.tuples(st.integers(1, 6000), st.integers(1, 6000)),
)
def test_membership_and_bases_match_brute_force(tmp_path_factory, raw, padding, queries, span):
    # BED (s, e) with s = start - 1 so the 1-based interval is [start, start + length - 1].
    text = "".join(f"chr1\t{s - 1}\t{s - 1 + n}\n" for s, n in raw)
    path = tmp_path_factory.mktemp("bed") / "t.bed"
    path.write_text(text)
    t = Territory.from_bed(str(path), padding, GRCH38)

    padded = [(max(1, s - padding), s + n - 1 + padding) for s, n in raw]

    def inside(p):
        return any(a <= p <= b for a, b in padded)

    got = t.contains_many("chr1", np.array(queries))
    assert got.tolist() == [inside(q) for q in queries]
    assert [t.contains("1", q) for q in queries] == [inside(q) for q in queries]

    a, b = min(span), max(span)
    assert t.bases("chr1", a, b) == sum(inside(p) for p in range(a, b + 1))


spans = st.lists(
    st.tuples(st.integers(1, 200), st.integers(0, 40)), max_size=8
).map(lambda xs: [("1", s, s + n) for s, n in xs])


@settings(max_examples=100, deadline=None)
@given(a=spans, b=spans)
def test_subtract_and_intersect_partition_the_territory(a, b):
    ta, tb = Territory.from_regions(a, GRCH38), Territory.from_regions(b, GRCH38)
    main, hard = ta.subtract(tb), ta.intersect(tb)
    in_a = {p for _, s, e in a for p in range(s, e + 1)}
    in_b = {p for _, s, e in b for p in range(s, e + 1)}
    for p in range(0, 260):
        assert main.contains("1", p) == (p in in_a - in_b)
        assert hard.contains("1", p) == (p in in_a & in_b)
        assert not (main.contains("1", p) and hard.contains("1", p))
    assert main.total_bp() + hard.total_bp() == ta.total_bp() == len(in_a)
