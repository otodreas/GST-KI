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


def test_enable_logging_stream_is_idempotent_and_logs_to_file(tmp_path: Path):
    log_file = tmp_path / "package.log"
    env = os.environ.copy()
    env["OTODREAS_GST_KI_LOG_FILE"] = str(log_file)
    repo_root = Path(__file__).parents[2]

    result = subprocess.run(
        [
            sys.executable,
            "-c",
            (
                "import logging; "
                "import sys; "
                "from otodreas_gst_ki import enable_logging; "
                "logging.getLogger().addHandler(logging.StreamHandler(sys.stdout)); "
                "enable_logging(stream=True); "
                "enable_logging(stream=True); "
                "logging.getLogger('otodreas_gst_ki.test').info('visible once')"
            ),
        ],
        check=True,
        capture_output=True,
        cwd=repo_root,
        env=env,
        text=True,
    )

    assert result.stdout.count("visible once") == 1
    assert log_file.read_text(encoding="utf-8").count("visible once") == 1


def test_enable_logging_reads_environment_set_after_package_import(tmp_path: Path):
    log_file = tmp_path / "package.log"
    env = os.environ.copy()
    env.pop("OTODREAS_GST_KI_LOG_FILE", None)
    repo_root = Path(__file__).parents[2]

    result = subprocess.run(
        [
            sys.executable,
            "-c",
            (
                "import logging; "
                "import os; "
                "import sys; "
                "from otodreas_gst_ki import enable_logging; "
                "os.environ['OTODREAS_GST_KI_LOG_FILE'] = sys.argv[1]; "
                "enable_logging(stream=True); "
                "logging.getLogger('otodreas_gst_ki.test').info('visible once')"
            ),
            str(log_file),
        ],
        check=True,
        capture_output=True,
        cwd=repo_root,
        env=env,
        text=True,
    )

    assert result.stdout.count("visible once") == 1
    assert log_file.read_text(encoding="utf-8").count("visible once") == 1
