"""Progress lines and the scan bar."""

from __future__ import annotations

import io

from vcq.progress import SILENT, Progress, _duration


class Clock:
    def __init__(self):
        self.t = 0.0

    def __call__(self):
        return self.t


def test_durations_read_in_seconds_minutes_and_hours():
    assert _duration(42) == "42 s"
    assert _duration(14 * 60) == "14 min"
    assert _duration(65 * 60) == "1 h 5 min"


def test_steps_are_numbered_with_the_tail_and_timed_in_a_log():
    out, clock = io.StringIO(), Clock()
    p = Progress(stream=out, interactive=False, tail=("write report",), clock=clock)
    p.plan(["input check", "scan"])
    with p.step("input check"):
        clock.t += 4
    lines = out.getvalue().splitlines()
    assert lines[0].startswith("  [1/3] input check") and lines[0].endswith("started")
    assert lines[1].startswith("  [1/3] input check") and lines[1].endswith("done  4 s")


def test_a_log_gets_one_line_per_five_percent():
    out, clock = io.StringIO(), Clock()
    p = Progress(stream=out, interactive=False, clock=clock)
    p.plan(["scan"])
    p.begin("scan")
    p.start_bar(200.0)
    for mb in range(0, 201, 1):
        clock.t += 1
        p.update(float(mb))
    p.update(200.0, final=True)
    marks = [line for line in out.getvalue().splitlines() if "%" in line]
    assert len(marks) == 21  # 0, 5, ..., 100
    assert "  50%  100 of 200 Mb  ~" in marks[10] and "left" in marks[10]
    assert marks[-1].endswith("100%  200 of 200 Mb")


def test_a_terminal_redraws_in_place_and_ends_the_line_when_done():
    out, clock = io.StringIO(), Clock()
    p = Progress(stream=out, interactive=True, clock=clock)
    p.plan(["scan"])
    p.begin("scan")
    p.start_bar(100.0)
    clock.t += 30
    p.update(25.0)
    text = out.getvalue()
    assert "\r" in text and "25%" in text and "25 of 100 Mb" in text and "~2 min left" in text
    assert "\n" not in text
    clock.t += 90
    p.end()
    assert out.getvalue().endswith("done  2 min\x1b[K\n")


def test_silent_writes_nothing():
    SILENT.plan(["scan"])
    with SILENT.step("scan"):
        SILENT.start_bar(10.0)
        SILENT.update(5.0)
