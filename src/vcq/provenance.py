"""What was run: the version, command, inputs and settings behind a result.

A report is often read long after the run, by someone else, so it carries
its own record (docs/decisions/0036-provenance.md). Nothing here affects an
estimate. The user's and the machine's names are not recorded; paths are.
"""

from __future__ import annotations

import hashlib
import inspect
import os
import platform
import subprocess
from collections.abc import Callable
from datetime import datetime
from importlib import metadata

from vcq import __version__

#: Largest file whose SHA-256 is taken, in bytes. Above it (a cohort VCF can
#: be 100 GB) size and modification time identify the file.
MAX_HASHED = 50_000_000
#: Libraries whose version can change a number.
LIBRARIES = ("numpy", "scipy", "cyvcf2", "scikit-learn", "peddy")
#: Arguments of :func:`vcq.run` that name files, with the role each plays.
FILE_ROLES = {
    "vcf": "callset",
    "pedigree": "pedigree",
    "groups": "sample groups",
    "controls": "positive controls",
    "reference": "reference genome",
    "bundle": "expectations bundle",
    "targets": "capture targets",
    "difficult": "extra difficult regions",
    "truth": "simulated truth",
}


def code_version() -> dict:
    """``version``, and for a git checkout ``commit`` and ``modified``.

    ``commit`` is ``None`` for an installed package. ``modified`` says the
    package's tracked files differ from that commit.
    """
    here = os.path.dirname(os.path.abspath(__file__))

    def git(*args: str) -> str | None:
        try:
            done = subprocess.run(["git", "-C", here, *args], capture_output=True, text=True, timeout=10)
        except (OSError, subprocess.SubprocessError):
            return None
        return done.stdout.strip() if done.returncode == 0 else None

    # Installed inside someone else's repository (a virtualenv), the files are not tracked by it.
    commit = git("rev-parse", "HEAD") if git("ls-files", "--error-unmatch", "__init__.py") else None
    changed = git("status", "--porcelain", "--untracked-files=no", "--", ".") if commit else None
    return {"version": __version__, "commit": commit, "modified": bool(changed)}


def describe_file(role: str, path: str) -> dict:
    """Identify one input.

    Returns
    -------
    dict
        ``role``; ``path`` as given; ``absolute``; ``bytes`` (a folder's
        files summed), ``modified`` (ISO 8601, local time) and ``sha256``,
        each ``None`` when unknown. A bundle folder's hash is that of its
        ``bundle.json``, which lists the hash of every other file.
    """
    out = {"role": role, "path": path, "absolute": None, "bytes": None, "modified": None, "sha256": None}
    if not os.path.exists(path):  # a URL
        return out
    out["absolute"] = os.path.abspath(path)
    main = path
    if os.path.isdir(path):
        out["bytes"] = sum(os.path.getsize(os.path.join(d, f)) for d, _, files in os.walk(path) for f in files)
        main = os.path.join(path, "bundle.json")
    else:
        out["bytes"] = os.path.getsize(path)
    if os.path.isfile(main):
        out["modified"] = datetime.fromtimestamp(os.path.getmtime(main)).astimezone().isoformat(timespec="seconds")
        if os.path.getsize(main) <= MAX_HASHED:
            with open(main, "rb") as handle:
                out["sha256"] = hashlib.sha256(handle.read()).hexdigest()
    return out


def record(function: Callable, arguments: dict) -> dict:
    """The provenance of a run that is starting now.

    Parameters
    ----------
    function
        The entry point (:func:`vcq.run`), whose signature gives the defaults.
    arguments
        Its arguments by name.

    Returns
    -------
    dict
        :func:`code_version`, plus ``python``, ``platform``, ``libraries``
        (name to version), ``started`` (ISO 8601, local time with offset),
        ``directory``, ``command`` (``None``: called from Python; the CLI
        fills it in), ``inputs`` (:func:`describe_file` rows) and
        ``settings``: every argument that is not a file, as ``name``,
        ``value`` and ``changed`` (differs from the default).
    """
    versions = {}
    for name in LIBRARIES:
        try:
            versions[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            versions[name] = None
    inputs = []
    for name, role in FILE_ROLES.items():
        value = arguments.get(name)
        paths = value if isinstance(value, (list, tuple)) else [value]
        inputs += [describe_file(role, os.fspath(p)) for p in paths if p]
    settings = [
        {"name": name, "value": arguments[name], "changed": arguments[name] != p.default}
        for name, p in inspect.signature(function).parameters.items()
        if name in arguments and name not in FILE_ROLES and name != "progress"
    ]
    return {
        **code_version(),
        "python": platform.python_version(),
        "platform": f"{platform.system()} {platform.machine()}",
        "libraries": versions,
        "started": datetime.now().astimezone().isoformat(timespec="seconds"),
        "directory": os.getcwd(),
        "command": None,
        "inputs": inputs,
        "settings": settings,
    }
