"""Tests for shared filesystem utilities."""

from datetime import datetime
from pathlib import Path

import pytest

from otodreas_gst_ki import utils
from otodreas_gst_ki.gnomad.config import load_gnomad_config
from otodreas_gst_ki.utils import (
    _ensure_latest_symlink_available,
    create_timestamped_directory,
    estimate_api_fetch_time,
    update_latest_symlink,
)

CONFIG_FIXTURE_DIR = Path(__file__).parent / "gnomad" / "fixtures" / "config"


def test_estimate_api_fetch_time_counts_queries_per_gene(tmp_path, monkeypatch):
    query_file = tmp_path / "queries.graphql"
    query_file.write_text(
        "query First { field } query Second { field } mutation Update { field }",
        encoding="utf-8",
    )
    monkeypatch.setattr(utils, "QUERY_FILE", query_file)
    config = load_gnomad_config(CONFIG_FIXTURE_DIR / "fetch_gnomad_test.jsonc")

    estimate = estimate_api_fetch_time(config, delay=0.5)

    assert estimate.total_seconds() == 2


def test_estimate_api_fetch_time_errors_when_query_file_is_missing(
    tmp_path,
    monkeypatch,
):
    monkeypatch.setattr(utils, "QUERY_FILE", tmp_path / "missing.graphql")
    config = load_gnomad_config(CONFIG_FIXTURE_DIR / "fetch_gnomad_test.jsonc")

    with pytest.raises(FileNotFoundError):
        estimate_api_fetch_time(config, delay=1)


def test_create_timestamped_directory_uses_shared_format(tmp_path):
    timestamp = datetime(2030, 1, 2, 3, 4, 5, 6)

    output_path = create_timestamped_directory(tmp_path, timestamp)

    assert output_path == tmp_path / "2030_01_02_03_04_05_000006"
    assert output_path.is_dir()


def test_create_timestamped_directory_refuses_existing_directory(tmp_path):
    timestamp = datetime(2030, 1, 2, 3, 4, 5, 6)
    output_path = tmp_path / "2030_01_02_03_04_05_000006"
    output_path.mkdir()

    with pytest.raises(FileExistsError):
        create_timestamped_directory(tmp_path, timestamp)


def test_ensure_latest_symlink_available_allows_missing_or_symlink(tmp_path):
    _ensure_latest_symlink_available(tmp_path)
    target_path = tmp_path / "target"
    target_path.mkdir()
    (tmp_path / "latest").symlink_to(target_path.name, target_is_directory=True)

    _ensure_latest_symlink_available(tmp_path)


def test__ensure_latest_symlink_available_rejects_regular_file(tmp_path):
    latest_path = tmp_path / "latest"
    latest_path.write_text("existing data", encoding="utf-8")

    with pytest.raises(FileExistsError, match="already exists"):
        _ensure_latest_symlink_available(tmp_path)


def test_update_latest_symlink_creates_and_replaces_relative_link(tmp_path):
    first_target = tmp_path / "first"
    second_target = tmp_path / "second"
    first_target.mkdir()
    second_target.mkdir()

    latest_path = update_latest_symlink(tmp_path, first_target)
    assert latest_path == tmp_path / "latest"
    assert latest_path.is_symlink()
    assert latest_path.readlink() == Path("first")
    assert latest_path.resolve() == first_target

    updated_latest_path = update_latest_symlink(tmp_path, second_target)

    assert updated_latest_path == latest_path
    assert latest_path.is_symlink()
    assert latest_path.readlink() == Path("second")
    assert latest_path.resolve() == second_target
    assert {path.name for path in tmp_path.iterdir()} == {"first", "second", "latest"}


def test_update_latest_symlink_preserves_regular_file(tmp_path):
    latest_path = tmp_path / "latest"
    latest_path.write_text("existing data", encoding="utf-8")
    target_path = tmp_path / "target"
    target_path.mkdir()

    with pytest.raises(FileExistsError, match="already exists"):
        update_latest_symlink(tmp_path, target_path)

    assert latest_path.read_text(encoding="utf-8") == "existing data"
    assert {path.name for path in tmp_path.iterdir()} == {"latest", "target"}
