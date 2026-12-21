"""Progress of a run on stderr: one line per step, and a bar for the scan.

A run of a large callset can take an hour with nothing printed until the
end. :class:`Progress` names each step as it starts and its time when it
ends; the scan gets a bar by genome position, fed from the workers
(:func:`vcq.scan.scan`). On a terminal the bar redraws in place; otherwise
(a log file) it prints a plain line at every 5%, so logs stay readable.

The library is silent by default: :func:`vcq.run` uses :data:`SILENT`
unless given a :class:`Progress`. The CLI makes one unless ``--quiet``.
"""

from __future__ import annotations

import sys
import time
from contextlib import contextmanager
from typing import Iterator, TextIO

#: Width of the bar in characters.
BAR_WIDTH = 24
#: Seconds between redraws of the bar on a terminal.
REDRAW_SECONDS = 0.2
#: Percent between plain progress lines when the stream is not a terminal.
LOG_STEP_PERCENT = 5
#: Fraction done before a time left is estimated (earlier guesses swing).
MIN_FRACTION_FOR_ETA = 0.01


def _duration(seconds: float) -> str:
    """``"42 s"``, ``"14 min"`` or ``"1 h 5 min"``."""
    if seconds < 60:
        return f"{seconds:.0f} s"
    minutes = round(seconds / 60)
    if minutes < 60:
        return f"{minutes} min"
    return f"{minutes // 60} h {minutes % 60} min"


class Progress:
    """Step lines and a scan bar, written to ``stream`` (stderr by default).

    Parameters
    ----------
    stream
        Where to write; ``sys.stderr`` when ``None``.
    interactive
        Redraw the bar in place. ``None`` decides from ``stream.isatty()``.
    tail
        Steps the caller runs after :func:`vcq.run` returns (the CLI's
        ``"write report"``), so the numbering counts them too.
    clock
        Time source in seconds; replaceable in tests.
    """

    def __init__(
        self,
        stream: TextIO | None = None,
        interactive: bool | None = None,
        tail: tuple[str, ...] = (),
        clock=time.monotonic,
    ):
        self.stream = stream if stream is not None else sys.stderr
        if interactive is None:
            isatty = getattr(self.stream, "isatty", None)
            interactive = bool(isatty and isatty())
        self.interactive = interactive
        self.tail = tuple(tail)
        self.clock = clock
        self.total_steps = len(self.tail)
        self.done_steps = 0
        self._label = ""
        self._step_start = 0.0
        self._bar_total = 0.0
        self._bar_start = 0.0
        self._last_draw = -1e9
        self._last_logged = -1

    def plan(self, steps: list[str]) -> None:
        """Declare the steps :func:`vcq.run` will take, for ``[k/n]`` numbering."""
        self.total_steps = len(steps) + len(self.tail)
        self.done_steps = 0

    def _write(self, text: str) -> None:
        self.stream.write(text)
        self.stream.flush()

    def begin(self, name: str) -> None:
        """Start step ``name``; :meth:`end` finishes it."""
        self.done_steps += 1
        n = max(self.total_steps, self.done_steps)
        self._label = f"  [{self.done_steps}/{n}] {name:<26}"
        self._step_start = self.clock()
        self._write(f"{self._label}..." if self.interactive else f"{self._label}started\n")

    def end(self) -> None:
        """Finish the current step, with its time."""
        line = f"{self._label}done  {_duration(self.clock() - self._step_start)}"
        self._write(f"\r{line}\x1b[K\n" if self.interactive else f"{line}\n")

    @contextmanager
    def step(self, name: str) -> Iterator[None]:
        """Name a step while it runs; print its time when it ends."""
        self.begin(name)
        yield
        self.end()

    def start_bar(self, total_mb: float) -> None:
        """Begin the bar of the current step, over ``total_mb`` megabases."""
        self._bar_total = max(total_mb, 0.0)
        self._bar_start = self.clock()
        self._last_draw = -1e9
        self._last_logged = -1

    def update(self, done_mb: float, final: bool = False) -> None:
        """Show ``done_mb`` of the bar's total."""
        if self._bar_total <= 0:
            return
        done_mb = min(max(done_mb, 0.0), self._bar_total)
        fraction = done_mb / self._bar_total
        now = self.clock()
        percent = int(fraction * 100)
        if self.interactive:
            if not final and now - self._last_draw < REDRAW_SECONDS:
                return
            self._last_draw = now
            filled = int(fraction * BAR_WIDTH)
            bar = "█" * filled + "░" * (BAR_WIDTH - filled)
            self._write(f"\r{self._label}{bar} {percent:3d}%  {self._detail(done_mb, fraction, now)}\x1b[K")
        else:
            mark = percent // LOG_STEP_PERCENT * LOG_STEP_PERCENT
            if mark <= self._last_logged:
                return
            self._last_logged = mark
            self._write(f"{self._label}{mark:3d}%  {self._detail(done_mb, fraction, now)}\n")

    def _detail(self, done_mb: float, fraction: float, now: float) -> str:
        text = f"{done_mb:,.0f} of {self._bar_total:,.0f} Mb"
        if MIN_FRACTION_FOR_ETA <= fraction < 1:
            elapsed = now - self._bar_start
            text += f"  ~{_duration(elapsed * (1 - fraction) / fraction)} left"
        return text


class _Silent(Progress):
    """A :class:`Progress` that writes nothing: the library default."""

    def __init__(self):
        super().__init__(stream=None, interactive=False)

    def _write(self, text: str) -> None:
        pass


#: The default for :func:`vcq.run`: no output.
SILENT: Progress = _Silent()
