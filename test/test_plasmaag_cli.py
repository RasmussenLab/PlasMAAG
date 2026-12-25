import shlex
import subprocess
from unittest.mock import Mock

import pytest
from click.testing import CliRunner

from PlasMAAG import command_line_runners as runners
from PlasMAAG.__main__ import main
from PlasMAAG.samples import HEADERS, iter_samples


@pytest.fixture
def cli(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    for name in ("001", "NA"):
        (tmp_path / name).touch()
    (tmp_path / "reads").write_text("# samples\nread2 read1\nNA 001 # comment\n")
    monkeypatch.setattr(runners.shutil, "which", lambda _: "/bin/snakemake")
    monkeypatch.setattr(runners, "version", lambda _: "9.27.2")
    return CliRunner()


ARGS = ["--reads", "reads", "-o", "nested/output dir", "-t", "2"]


def test_literal_paths_and_comments(cli):
    assert list(iter_samples("reads", HEADERS["read_file"], check_paths=True)) == [
        {"read1": "001", "read2": "NA"}
    ]


def test_double_quoted_table_paths(cli, tmp_path):
    (tmp_path / "read one").touch()
    (tmp_path / "reads").write_text('read1 read2\n"read one" NA # note\n')
    assert list(iter_samples("reads", HEADERS["read_file"], check_paths=True)) == [
        {"read1": "read one", "read2": "NA"}
    ]


@pytest.mark.parametrize(
    "text,message",
    [
        ("", "no samples"),
        ("read1 read2\n", "no samples"),
        ("read1 read1\n001 NA", "headers"),
        ("read1 read2\n001", "expected 2 fields"),
        ("read1 read2\n001 NA extra", "expected 2 fields"),
        ("read1 read2\n001 missing", "missing file in read2"),
        ("read1 read2\n001 .", "missing file in read2"),
    ],
)
def test_invalid_table(cli, tmp_path, text, message):
    (tmp_path / "reads").write_text(text)
    result = cli.invoke(main, ARGS + ["-nn"])
    assert result.exit_code == 2
    assert message in result.output


def test_dry_run_is_scoped_and_preserves_quoting(cli, tmp_path, monkeypatch):
    run = Mock()
    monkeypatch.setattr(runners.subprocess, "run", run)
    extra = '--profile "my profile" --config min_contig_len=2500 --keep-going'
    preview = cli.invoke(main, ARGS + ["-nn", "-s", extra])
    assert preview.exit_code == 0, preview.output
    run.assert_not_called()
    command = shlex.split(preview.output)
    assert command.count("--config") == 1
    assert "min_contig_len=2500" in command
    assert "my profile" in command
    assert 'output_directory= "nested/output dir" ' in command
    assert command[command.index("--max-checksum-file-size") + 1] == "0"
    assert "--rerun-incomplete" in command
    assert "--use-conda" in command
    assert not {"--nolock", "--keep-incomplete", "--rerun-triggers"}.intersection(
        command
    )
    assert not (tmp_path / "nested").exists()
    result = cli.invoke(main, ARGS + ["-n"])
    assert result.exit_code == 0, result.output
    run.assert_called_once()
    assert "--dry-run" in run.call_args.args[0]
    assert "--use-conda" not in run.call_args.args[0]


def test_preview_without_snakemake(cli, monkeypatch):
    monkeypatch.setattr(runners.shutil, "which", lambda _: None)
    assert cli.invoke(main, ARGS + ["-nn"]).exit_code == 0
    assert cli.invoke(main, ARGS).exit_code == 2


def test_checksum_override_and_legacy_version(cli, monkeypatch):
    preview = cli.invoke(main, ARGS + ["-nn", "-s", "--max-checksum-file-size=20KB"])
    assert preview.output.count("--max-checksum-file-size") == 1
    assert "20KB" in preview.output
    monkeypatch.setattr(runners, "version", lambda _: "8.27.1")
    legacy = cli.invoke(main, ARGS + ["-nn"])
    assert legacy.exit_code == 0
    assert "--max-checksum-file-size" not in legacy.output


@pytest.mark.parametrize("args", [ARGS, ["--setup_env"]])
def test_failures_reach_caller(cli, monkeypatch, args):
    run = Mock(side_effect=subprocess.CalledProcessError(23, "snakemake"))
    monkeypatch.setattr(runners.subprocess, "run", run)
    result = cli.invoke(main, args)
    assert result.exit_code == 23
    run.assert_called_once()
    assert run.call_args.kwargs["check"]
    assert "exit 23" in result.output


@pytest.mark.parametrize(
    "args",
    [
        ["-t", "0"],
        ["--genomad_db", "missing"],
        ["--genomad_db", "."],
        ["--output", "001"],
        ["--snakemake_arguments", "--profile 'unclosed"],
    ],
)
def test_invalid_options(cli, args):
    assert cli.invoke(main, ARGS + args + ["-nn"]).exit_code == 2
