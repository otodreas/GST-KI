import os
import subprocess
import sys
from pathlib import Path


def test_log_path_environment_variable_writes_package_log(tmp_path: Path):
    log_file = tmp_path / "package.log"
    env = os.environ.copy()
    env["OTODREAS_GST_KI_LOG_FILE"] = str(log_file)
    repo_root = Path(__file__).parents[2]

    subprocess.run(
        [sys.executable, "-c", "import otodreas_gst_ki"],
        check=True,
        cwd=repo_root,
        env=env,
    )

    assert "otodreas_gst_ki package imported from" in log_file.read_text(
        encoding="utf-8"
    )
