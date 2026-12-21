"""A run reports its steps, and the scan bar reaches its total, serial or parallel."""

from __future__ import annotations

import io

import pytest

import vcq
from vcq.cli import main
from vcq.progress import Progress


class Recorder(Progress):
    def __init__(self):
        super().__init__(stream=io.StringIO(), interactive=False)
        self.totals, self.updates = [], []

    def start_bar(self, total_mb):
        self.totals.append(total_mb)
        super().start_bar(total_mb)

    def update(self, done_mb, final=False):
        self.updates.append(done_mb)
        super().update(done_mb, final)


@pytest.mark.parametrize("threads", [1, 2])
def test_run_reports_each_step_and_the_scan_reaches_its_total(tiny, tiny_kwargs, threads):
    rec = Recorder()
    vcq.run(tiny["modes"]["balanced"]["vcf"], **tiny_kwargs, threads=threads, progress=rec)
    text = rec.stream.getvalue()
    for name in ("load bundle", "input check", "scan", "estimates"):
        lines = [line for line in text.splitlines() if f"] {name} " in line]
        assert lines[0].endswith("started") and "done" in lines[-1]
    [total] = rec.totals
    assert total > 0 and rec.updates[-1] == pytest.approx(total)
    assert rec.updates == sorted(rec.updates)


def test_the_cli_shows_progress_on_stderr_unless_quiet(tiny, tmp_path, capsys):
    vcf = tiny["modes"]["balanced"]["vcf"]
    main(["run", vcf, "--build", "sim", "--no-peddy", "--out", str(tmp_path / "a")])
    err = capsys.readouterr().err
    assert "] scan" in err and "] write report" in err and "100%" in err
    main(["run", vcf, "--build", "sim", "--no-peddy", "--quiet", "--out", str(tmp_path / "b")])
    assert "] scan" not in capsys.readouterr().err
