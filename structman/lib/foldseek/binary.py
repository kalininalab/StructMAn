"""Locating and calling the foldseek binary.

LoLalign is only in foldseek master builds: the releases and the bioconda package stop at
10-941cd33 (January 2025), which has no `lolalign` module. The nightly static builds of
https://mmseqs.com/foldseek/ have it, so config.foldseek_path usually points at one of those.
"""

import contextlib
import gc
import os
import shutil
import subprocess
import time


class FoldseekError(RuntimeError):
    pass


class StepTimer:
    """Wall-clock seconds of the consecutive steps of one stage, for a single log line.

    lap(name) closes the step that ran since the previous lap (or the start); a repeated name
    adds up. summary() names what no lap covered as 'rest', so the steps always add up to the
    total and an untimed bottleneck still shows.
    """

    def __init__(self):
        self.start = self.last = time.perf_counter()
        self.seconds: dict[str, float] = {}

    def lap(self, name: str) -> float:
        now = time.perf_counter()
        elapsed = now - self.last
        self.seconds[name] = self.seconds.get(name, 0.0) + elapsed
        self.last = now
        return elapsed

    def total(self) -> float:
        return time.perf_counter() - self.start

    def summary(self) -> str:
        total = self.total()
        parts = [f'{name} {seconds:.1f}s' for name, seconds in self.seconds.items()]
        rest = total - sum(self.seconds.values())
        if rest >= 0.05:
            parts.append(f'rest {rest:.1f}s')
        return f'{total:.1f}s ({", ".join(parts)})'


_frozen_depth = 0


@contextlib.contextmanager
def frozen_heap():
    """Keeps the garbage collector off the objects that exist on entry, until the outermost
    frozen_heap ends.

    The driver holds tens of millions of objects during the alignment; every collection of the
    oldest generation walks all of them, and the loops that build millions of tuples (foldseek
    hits, LoLalign rows) trigger many collections: 3x slower per row on a test heap of 30M
    objects. Garbage among the frozen objects waits until the end.
    """
    global _frozen_depth
    if _frozen_depth == 0:
        gc.freeze()
    _frozen_depth += 1
    try:
        yield
    finally:
        _frozen_depth -= 1
        if _frozen_depth == 0:
            gc.unfreeze()


# Per binary path: (version, has lolalign). A pipeline run asks once per chunk.
_PROBES: dict[str, tuple[str | None, bool]] = {}


def foldseek_binary(config) -> str | None:
    """The foldseek executable of config.foldseek_path (a path, the folder holding it, or a name
    on PATH); None if absent."""
    path = getattr(config, 'foldseek_path', None) or 'foldseek'
    if os.path.isdir(path):
        path = os.path.join(path, 'foldseek')
    if os.path.sep in path:
        return path if os.path.isfile(path) and os.access(path, os.X_OK) else None
    return shutil.which(path)


def _probe(binary: str) -> tuple[str | None, bool]:
    probe = _PROBES.get(binary)
    if probe is not None:
        return probe
    try:
        version = subprocess.run([binary, 'version'], capture_output = True, text = True, timeout = 60).stdout.strip() or None
    except (OSError, subprocess.SubprocessError):
        version = None
    try:
        help_run = subprocess.run([binary, 'lolalign', '-h'], capture_output = True, text = True, timeout = 60)
        has_lolalign = 'foldseek lolalign' in help_run.stdout + help_run.stderr
    except (OSError, subprocess.SubprocessError):
        has_lolalign = False
    probe = (version, has_lolalign)
    _PROBES[binary] = probe
    return probe


def foldseek_version(config) -> str | None:
    binary = foldseek_binary(config)
    return None if binary is None else _probe(binary)[0]


def lolalign_unavailable_reason(config) -> str | None:
    """None if the configured foldseek can run LoLalign, else why not."""
    binary = foldseek_binary(config)
    if binary is None:
        return f'no foldseek binary at foldseek_path={getattr(config, "foldseek_path", None)!r}'
    version, has_lolalign = _probe(binary)
    if not has_lolalign:
        return (f'{binary} (version {version}) has no lolalign module; it needs a foldseek master build, '
                'e.g. the nightly https://mmseqs.com/foldseek/foldseek-linux-avx2.tar.gz')
    return None


def run(config, args: list[str], cwd: str | None = None) -> None:
    """Runs foldseek with args; raises FoldseekError with the tail of its output when it fails."""
    binary = foldseek_binary(config)
    if binary is None:
        raise FoldseekError(lolalign_unavailable_reason(config))
    cmd = [binary] + [str(arg) for arg in args]
    if config.verbosity >= 4:
        config.logger.info(f'foldseek: {" ".join(cmd)}')
    t0 = time.perf_counter()
    completed = subprocess.run(cmd, cwd = cwd, capture_output = True, text = True)
    if completed.returncode != 0:
        tail = '\n'.join((completed.stdout + completed.stderr).splitlines()[-20:])
        raise FoldseekError(f'{" ".join(cmd)} failed with exit code {completed.returncode}:\n{tail}')
    if config.verbosity >= 4:
        config.logger.info(f'foldseek {args[0]} took {time.perf_counter() - t0:.1f}s')
