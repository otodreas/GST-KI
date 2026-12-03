import logging
import os
import sys

from ._logging import enable_logging

logging.getLogger(__name__).addHandler(logging.NullHandler())
logger = logging.getLogger(__name__)


def _import_caller() -> str:
    frame = sys._getframe(1)
    while frame is not None:
        module_name = frame.f_globals.get("__name__", "")
        if module_name != __name__ and not module_name.startswith("importlib"):
            return f"{frame.f_code.co_filename}:{frame.f_lineno}"
        frame = frame.f_back
    return "unknown"


if log_file := os.environ.get("OTODREAS_GST_KI_LOG_FILE"):
    enable_logging(log_file=log_file)

logger.info("otodreas_gst_ki package imported from %s", _import_caller())

__all__ = ["enable_logging"]
