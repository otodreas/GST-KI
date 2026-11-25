import logging
from pathlib import Path

pkg = __name__.split(".")[0]


def enable_logging(log_file=None, level="INFO") -> None:
    pkg_logger = logging.getLogger(pkg)
    pkg_logger.setLevel(level)
    if log_file:
        path = Path(log_file).resolve()
        already = any(
            isinstance(h, logging.FileHandler) and Path(h.baseFilename) == path
            for h in pkg_logger.handlers
        )
        if not already:
            path.parent.mkdir(parents=True, exist_ok=True)
            fh = logging.FileHandler(path, encoding="utf-8", delay=True)
            fh.setFormatter(
                logging.Formatter("%(asctime)s %(levelname)s %(name)s: %(message)s")
            )
            pkg_logger.addHandler(fh)
