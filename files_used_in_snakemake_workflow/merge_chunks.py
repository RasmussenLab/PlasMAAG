"""Stream precisely the scheduled pairs, in order, without an argv size limit."""

from pathlib import Path
from shutil import copyfileobj

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from snakemake.script import snakemake

with open(snakemake.output[0], "wb") as combined:
    for path in snakemake.input:
        with open(path, "rb") as source:
            copyfileobj(source, combined, length=1024 * 1024)
Path(snakemake.output[1]).touch()
