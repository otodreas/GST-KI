import logging
import os
import sys
import time
from pathlib import Path

pkg = __name__.split(".")[0]


class _StdoutHandler(logging.StreamHandler):
    pass


def _project_root() -> Path:
    for start in (Path.cwd(), Path(__file__).resolve().parent):
        for parent in (start, *start.parents):
            if (parent / "pyproject.toml").is_file():
                return parent
    return Path.cwd()


def enable_logging(
    log_file: str | Path | None = None,
    level: str | int = "INFO",
    stream: bool = False,
) -> None:
    pkg_logger = logging.getLogger(pkg)
    pkg_logger.setLevel(level)
    if log_file is None:
        log_file = os.environ.get("OTODREAS_GST_KI_LOG_FILE")

    formatter = logging.Formatter(
        "%(asctime)sZ %(levelname)s %(name)s: %(message)s",
        datefmt="%Y-%m-%dT%H:%M:%S",
    )
    formatter.converter = time.gmtime

    if log_file:
        path = Path(log_file).expanduser()
        if not path.is_absolute():
            path = _project_root() / path
        path = path.resolve()
        already = any(
            isinstance(h, logging.FileHandler) and Path(h.baseFilename) == path
            for h in pkg_logger.handlers
        )
        if not already:
            path.parent.mkdir(parents=True, exist_ok=True)
            fh = logging.FileHandler(path, encoding="utf-8", delay=True)
            fh.setFormatter(formatter)
            pkg_logger.addHandler(fh)

    if stream:
        pkg_logger.propagate = False
        stdout_handler = next(
            (h for h in pkg_logger.handlers if isinstance(h, _StdoutHandler)),
            None,
        )
        if stdout_handler is None:
            stdout_handler = _StdoutHandler(sys.stdout)
            pkg_logger.addHandler(stdout_handler)
        else:
            stdout_handler.setStream(sys.stdout)
        stdout_handler.setFormatter(formatter)
