"""Sample table parsing shared by the CLI and the Snakemake entry points."""

import shlex
from pathlib import Path

HEADERS = {
    "read_file": ("read1", "read2"),
    "read_assembly_dir": ("read1", "read2", "assembly_dir"),
    "read_contig": ("read1", "read2", "contigs"),
}
SPADES_FILES = (
    "contigs.fasta",
    "assembly_graph_after_simplification.gfa",
    "contigs.paths",
)


def iter_samples(path, expected_headers, *, check_paths=False):
    """Preserve literal filenames (including e.g. NA and 001) and sample order."""
    headers = None
    count = 0
    with open(path, encoding="utf-8-sig") as table:
        for number, line in enumerate(table, 1):
            if '"' in line:
                try:
                    fields = shlex.split(line, comments=True)
                except ValueError as exc:
                    raise ValueError(f"{path}:{number} {exc}") from exc
            else:
                fields = line.partition("#")[0].split()
            if not fields:
                continue
            if headers is None:
                if sorted(fields) != sorted(expected_headers):
                    raise ValueError(
                        f"{path}:{number} expected headers {' '.join(expected_headers)}, "
                        f"found {' '.join(fields)}"
                    )
                headers = fields
                continue
            if len(fields) != len(headers):
                raise ValueError(
                    f"{path}:{number} expected {len(headers)} fields, found {len(fields)}"
                )
            row = dict(zip(headers, fields))
            if check_paths:
                for column, value in row.items():
                    item = Path(value)
                    if column == "assembly_dir":
                        if not item.is_dir():
                            raise ValueError(
                                f"{path}:{number} expected a directory at {item}"
                            )
                        for name in SPADES_FILES:
                            if not (item / name).is_file():
                                raise ValueError(
                                    f"{path}:{number} missing file {item / name}"
                                )
                    elif not item.is_file():
                        raise ValueError(
                            f"{path}:{number} missing file in {column}: {item}"
                        )
            count += 1
            yield row
    if not count:
        raise ValueError(f"{path} contains no samples")
