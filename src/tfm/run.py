"""Run logging and configuration loading, shared by every stage.

Two things every stage needs and must do identically.

**Configuration** is read from ``config/``, never written into a script body.
Materials and Methods quotes the YAML file, so the file is the record of what
was run.

**Logging** appends to ``logs/<date>_<stage>.log``. Every count that reaches the
memoria has to be findable in a dated run, so a stage writes its counts here as
it goes rather than printing them and forgetting them. The log also records the
config file used and its SHA-256, so a rerun with changed parameters is
distinguishable from a rerun without.
"""

from __future__ import annotations

import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import yaml

from tfm import paths


def load_config(name: str) -> dict[str, Any]:
    """Load ``config/<name>.yaml``."""
    path = paths.CONFIG / f"{name}.yaml"
    if not path.exists():
        raise FileNotFoundError(f"no config file at {path}")
    with path.open("r", encoding="utf-8") as fh:
        return yaml.safe_load(fh) or {}


class Run:
    """A single execution of one stage script, logged to ``logs/``.

    Used as a context manager::

        with Run("02_library", "02_standardise", config="library") as run:
            run.say("something worth recording")
            run.count("after salt stripping", 2967)

    Lines go to stdout and to the log file together, so what you watch is what
    is kept.
    """

    def __init__(self, stage: str, script: str, config: str | None = None):
        self.stage = stage
        self.script = script
        self.config_name = config
        self.config: dict[str, Any] = load_config(config) if config else {}
        self.counts: list[tuple[str, int]] = []
        self.started = datetime.now(timezone.utc)

        paths.ensure(paths.LOGS)
        day = self.started.strftime("%Y-%m-%d")
        self.log_path: Path = paths.LOGS / f"{day}_{stage}.log"
        self._fh = self.log_path.open("a", encoding="utf-8")

    # -- output ----------------------------------------------------------

    def say(self, line: str = "") -> None:
        """Write one line to stdout and to the log."""
        print(line)
        self._fh.write(line + "\n")
        self._fh.flush()

    def count(self, label: str, n: int) -> None:
        """Record a count. These are the numbers the memoria may quote."""
        self.counts.append((label, n))
        self.say(f"  {n:>8,}  {label}")

    # -- context manager -------------------------------------------------

    def __enter__(self) -> "Run":
        self.say("")
        self.say("=" * 72)
        self.say(f"{self.stage} / {self.script}")
        self.say(f"started  {self.started.isoformat(timespec='seconds')}")
        if self.config_name:
            cfg = paths.CONFIG / f"{self.config_name}.yaml"
            self.say(f"config   {cfg.name}  sha256 {paths.sha256(cfg)[:16]}")
        self.say("=" * 72)
        return self

    def __exit__(self, exc_type, exc, tb) -> bool:
        elapsed = (datetime.now(timezone.utc) - self.started).total_seconds()
        if exc_type is not None:
            self.say(f"\nFAILED after {elapsed:.1f}s: {exc_type.__name__}: {exc}")
        else:
            if self.counts:
                self.say("\nsummary")
                for label, n in self.counts:
                    self.say(f"  {n:>8,}  {label}")
            self.say(f"\nfinished in {elapsed:.1f}s")
        self._fh.close()
        return False


def fail(message: str) -> None:
    """Stop with a message. Used where continuing would produce a wrong number."""
    print(f"\nERROR: {message}", file=sys.stderr)
    raise SystemExit(1)
