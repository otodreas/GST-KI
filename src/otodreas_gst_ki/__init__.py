import logging
import os

from ._logging import enable_logging

logging.getLogger(__name__).addHandler(logging.NullHandler())

if os.environ.get("LOG_FILE"):
    enable_logging(log_file=os.environ.get("LOG_FILE"))

__all__ = ["enable_logging"]
