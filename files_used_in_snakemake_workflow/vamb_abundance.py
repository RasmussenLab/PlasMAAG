"""Keep the sample table order when preparing Vamb's abundance matrix."""

from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np

from vamb.parsebam import Abundance
from vamb.parsecontigs import CompositionMetaData

if TYPE_CHECKING:
    from snakemake.script import snakemake

with np.load(snakemake.input.composition, allow_pickle=True) as arrays:
    metadata = CompositionMetaData.from_npz(arrays)
abundance = Abundance.from_files(
    [Path(bam) for bam in snakemake.input.bamfiles],
    Path(snakemake.params.cache),
    metadata,
    snakemake.params.verify,
    snakemake.params.minid,
    snakemake.threads,
)
abundance.save(snakemake.output[0])
