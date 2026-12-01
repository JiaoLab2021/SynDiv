"""Shared pieces of the SynDiv scripts: program paths, logging, metadata, command runner and input readers."""

import gzip
import logging
import os
import re
import resource
import shutil
import subprocess
import sys
import time

# Directory holding SynDiv.py, SynDiv_c, include/ and src/syndiv_pipeline/ (same in the source tree and in bin/).
CODE_DIR = os.path.dirname(os.path.dirname(os.path.dirname(os.path.realpath(__file__))))
# External commands see only PATH.
ENV = {"PATH": os.environ.get("PATH")}

logger = logging.getLogger("SynDiv")


def get_cpu_time():
    """Return the CPU seconds used by this process and its finished child processes."""
    self_usage = resource.getrusage(resource.RUSAGE_SELF)
    child_usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    return self_usage.ru_utime + self_usage.ru_stime + child_usage.ru_utime + child_usage.ru_stime


START_TIME = time.perf_counter()
START_CPU = get_cpu_time()
START_PID = os.getpid()


def format_number(number, width):
    """Format a number as the C++ logger does: six decimals cut to `width` characters, keeping the integer part."""
    text = f"{number:.6f}"
    return text[:max(width, text.find("."))]


class LogFormatter(logging.Formatter):
    """Format records as "[L::function::wall*cpu] message" like SynDiv_c; stage titles follow a blank line."""

    def format(self, record):
        wall = time.perf_counter() - START_TIME
        cpu = get_cpu_time() - (START_CPU if os.getpid() == START_PID else 0.0)  # forked workers count their CPU from 0
        level = {logging.DEBUG: "D", logging.WARNING: "W", logging.ERROR: "E"}.get(record.levelno, "M")
        prefix = f"[{level}::{record.funcName[:10].ljust(10, '.')}::{format_number(wall, 6)}*" \
                 f"{format_number(cpu / wall if wall > 0 else 0.0, 4)}] "
        return ("\n" if getattr(record, "stage", False) else "") + prefix + record.getMessage()


def log_stage(title):
    """Log a stage title after a blank line."""
    logger.info(title, extra={"stage": True}, stacklevel=2)


def log_progress(done, total):
    """Log "  #  40% (done/total) done" each time another tenth of the work is done."""
    if done * 10 // total > (done - 1) * 10 // total:
        logger.info(f"  # {done * 100 // total:3d}% ({done:,}/{total:,}) done", stacklevel=2)


def read_metadata():
    """Read the program name, version, date, author and contact from include/ProgramMetadata.hpp."""
    with open(os.path.join(CODE_DIR, "include", "ProgramMetadata.hpp")) as f:
        return dict(re.findall(r'inline constexpr const char\* (\w+)\s*=\s*"([^"]*)";', f.read()))


def log_header(metadata):
    """Log the version, start time and command line."""
    logger.info(f"Version: {metadata['version']}", stacklevel=2)
    logger.info(f"Date: {time.strftime('%Y-%m-%d %H:%M:%S')}", stacklevel=2)
    logger.info(f"Command: {' '.join(sys.argv)}", stacklevel=2)


def log_resources():
    """Log the real time, CPU time and peak RSS of the run and its finished child processes after a blank line."""
    peak_rss = max(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
    logger.info(f"Real time: {time.perf_counter() - START_TIME:.3f} sec; CPU: {get_cpu_time():.3f} sec; "
                f"Peak RSS: {peak_rss / 1024 / 1024:.3f} GB", extra={"stage": True}, stacklevel=2)


def run_cmd(cmd, cwd=None, log=None, echo=True):
    """Run a bash command (pipefail) in cwd with only PATH set; raise RuntimeError on a non-zero exit. With log, its stderr goes to that file as it runs and its warnings are repeated here; with echo, the command is logged."""
    if echo:
        logger.info(f"  $ {cmd}", stacklevel=2)
    command = ["/bin/bash", "-c", "set -o pipefail; " + cmd]
    if log:
        with open(log, "wb") as f:
            returncode = subprocess.run(command, cwd=cwd, env=ENV, stdout=subprocess.DEVNULL, stderr=f).returncode
        with open(log, encoding="utf-8", errors="replace") as f:
            messages = f.read().splitlines()
        warnings = [line for line in messages if line.startswith("[W::")]
        for line in warnings[:10]:
            logger.warning(re.sub(r"^\[W::[^]]*\] ", "", line), stacklevel=2)
        if len(warnings) > 10:
            logger.warning(f"... {len(warnings) - 10:,} more warning(s) in {log}", stacklevel=2)
        messages = [line for line in messages if line.startswith("[E::")] or [line for line in messages if line.strip()][-5:]
    else:
        result = subprocess.run(command, cwd=cwd, env=ENV, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
        returncode = result.returncode
        messages = result.stderr.decode("utf-8", errors="replace").strip().splitlines()[-20:]
    if returncode != 0:
        lines = [f"Command failed (exit {returncode}): {cmd}"]
        lines += [re.sub(r"^\[[MWED]::[^]]*\] ", "", line) for line in messages]  # the command's own log prefix
        if log:
            lines.append(f"Log: {log}")
        raise RuntimeError("\n".join(lines))


def make_dir(path):
    """Create a stage directory; an existing one is cleared and recreated."""
    if os.path.isdir(path):
        shutil.rmtree(path)
        logger.info(f"  - Cleared: {path}", stacklevel=2)
    os.makedirs(path)
    return path


def open_text(path):
    """Open a plain or gzip (.gz suffix) text file for reading."""
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def read_config(path, columns):
    """Yield the whitespace-split rows of a plain or gzip config file, skipping blank and '#' lines; raise on a row without `columns` fields."""
    with open_text(path) as f:
        for line in f:
            fields = line.split()
            if not fields or fields[0].startswith("#"):
                continue
            if len(fields) != columns:
                raise ValueError(f"'{path}': expected {columns} columns, found: {line.strip()}")
            yield fields


def write_fasta_lengths(fasta, out):
    """Write "name<TAB>length" (name = first header word) for each sequence of a plain or gzip FASTA in first-seen order (a repeated name keeps its last length)."""
    lengths = {}
    name, length = "", 0
    with open_text(fasta) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if length:
                    lengths[name] = length
                name, length = line[1:].split(maxsplit=1)[0] if len(line) > 1 else "", 0
            else:
                length += len(line)
    lengths[name] = length
    with open(out, "w") as f:
        f.writelines(f"{name}\t{length}\n" for name, length in lengths.items())
