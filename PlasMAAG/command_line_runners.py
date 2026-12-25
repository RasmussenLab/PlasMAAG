"""Build a single Snakemake invocation, including any database dependency."""

import json
import shlex
import shutil
import subprocess
import sysconfig
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

import rich_click as click

SOURCE_DIR = Path(__file__).resolve().parent.parent
if not (SOURCE_DIR / "snakefile.smk").is_file():
    SOURCE_DIR = Path(sysconfig.get_path("data")) / "share" / "PlasMAAG"


def supports_checksum_limit():
    # Do not start a second Snakemake process just to parse --help.
    try:
        return int(version("snakemake").split(".", 1)[0]) >= 9
    except (PackageNotFoundError, ValueError):
        # Snakemake might only be installed as an external command on PATH.
        return False


def run_snakemake(
    snakefile,
    threads,
    config,
    *,
    target=None,
    extra=(),
    dryrun=False,
    cli_dryrun=False,
    use_conda=True,
):
    executable = shutil.which("snakemake")
    if not executable and not cli_dryrun:
        raise click.UsageError(
            "Could not find snakemake. Activate the PlasMAAG environment."
        )
    path = SOURCE_DIR / snakefile
    if not path.is_file():
        raise click.UsageError(f"Could not find Snakefile at {path}")

    command = [
        executable or "snakemake",
        "--snakefile",
        str(path),
        "--cores",
        str(threads),
    ]
    if target:
        command.append(target)
        # A healthy database is an input-only target. Retry a broken download
        # even if all of its filenames already exist with zero size.
        if target == "download_genomad_db":
            command.append("--force")
    # Preserve locking and the normal input/parameter change checks. Failed
    # products must be removed, while interrupted jobs can be retried.
    command.append("--rerun-incomplete")
    if supports_checksum_limit() and not any(
        arg.split("=", 1)[0] == "--max-checksum-file-size" for arg in extra
    ):
        command.extend(["--max-checksum-file-size", "0"])
    if dryrun:
        command.append("--dry-run")
    if (
        use_conda
        and not dryrun
        and not {"-n", "--dry-run", "--dryrun"}.intersection(extra)
    ):
        command.append("--use-conda")

    # argparse keeps only the last --config. Merge pass-through config entries
    # with the wrapper's settings, keeping explicit PlasMAAG options authoritative.
    config_args = []
    in_config = False
    for arg in extra:
        if arg in ("--config", "-C"):
            in_config = True
        elif arg.startswith("--config="):
            config_args.append(arg.split("=", 1)[1])
        elif in_config and not arg.startswith("-"):
            config_args.append(arg)
        else:
            in_config = False
            command.append(arg)
    command.append("--config")
    command.extend(config_args)
    # Snakemake interprets --config values as numbers, booleans or YAML.
    # Leave whitespace around JSON strings so its first pass (strip quotes)
    # preserves the quotes for YAML, including for numeric paths like "001".
    for key, value in config.items():
        encoded = f" {json.dumps(value)} " if isinstance(value, str) else value
        command.append(f"{key}={encoded}")
    if cli_dryrun:
        click.echo(shlex.join(command))
        return
    try:
        subprocess.run(command, check=True)
    except subprocess.CalledProcessError as exc:
        code = exc.returncode if exc.returncode > 0 else 128 - exc.returncode
        click.echo(f"Snakemake failed (exit {code}).", err=True)
        raise click.exceptions.Exit(code) from exc
    except OSError as exc:
        raise click.ClickException(str(exc)) from exc
