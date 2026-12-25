"""Compute the same composition as Vamb's FASTA input path."""

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from snakemake.script import snakemake

from vamb.parsecontigs import Composition
from vamb.vambtools import Reader

with Reader(snakemake.input[0]) as source:
    composition = Composition.from_file(source, minlength=snakemake.params.minlen)
composition.save(snakemake.output[0])
