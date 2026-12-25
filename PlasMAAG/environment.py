"""File-level checks for the geNomad database used by the workflow."""

from pathlib import Path


def database_files(directory):
    root = Path(directory)
    return [root / "genomad_db", root / "version.txt"]


def validate_database(directory):
    for path in database_files(directory):
        if not path.is_file() or not path.stat().st_size:
            raise ValueError(f"Missing or empty geNomad database file: {path}")
