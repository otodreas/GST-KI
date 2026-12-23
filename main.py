# %% Logging
import os

from otodreas_gst_ki._logging import enable_logging

os.environ["OTODREAS_GST_KI_LOG_FILE"] = "logs/gst_ki.log"
enable_logging(stream=True)

# %% Load config
from otodreas_gst_ki.gnomad.config import load_gnomad_config

config = load_gnomad_config("config/fetch_gnomad.jsonc")

# %% Calculate expected fetch time
from otodreas_gst_ki.gnomad.fetch import DEFAULT_REQUEST_DELAY as delay
from otodreas_gst_ki.utils import estimate_api_fetch_time

estimated_api_fetch_time = estimate_api_fetch_time(config, delay)
