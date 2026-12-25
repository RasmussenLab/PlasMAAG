"""Exercise the CPU training path on synthetic numeric data only."""

import subprocess
import sys

import numpy as np

from vamb.parsebam import Abundance
from vamb.parsecontigs import Composition, CompositionMetaData


def test_train_from_cached_inputs_with_no_graph_edges(tmp_path):
    size = 512
    rng = np.random.default_rng(207)
    metadata = CompositionMetaData(
        np.array([f"S{i % 2}C{i}" for i in range(size)], dtype=object),
        np.full(size, 2001, dtype=np.int32),
        np.ones(size, dtype=bool),
        2000,
    )
    comp = tmp_path / "composition.npz"
    abundance = tmp_path / "abundance.npz"
    neighbours = tmp_path / "neighbours.npz"
    Composition(metadata, rng.random((size, 103), dtype=np.float32)).save(comp)
    Abundance(
        rng.random((size, 2), dtype=np.float32), ["a", "b"], 0.001, metadata.refhash
    ).save(abundance)
    np.savez_compressed(neighbours, np.empty((size, 0), dtype=object))
    inputs = [comp, abundance, neighbours]
    before = [p.stat().st_mtime_ns for p in inputs]
    result = subprocess.run(
        [
            sys.executable,
            "-m",
            "vamb",
            "bin",
            "contr_vamb",
            "--allow-existing-outdir",
            "--outdir",
            tmp_path,
            "--composition",
            comp,
            "--abundance",
            abundance,
            "--neighs",
            neighbours,
            "-p",
            "1",
            "-m",
            "2000",
            "-o",
            "C",
            "-e",
            "2",
            "-q",
            "1",
            "--seed",
            "1",
        ],
        capture_output=True,
        text=True,
        timeout=90,
    )
    assert result.returncode == 0, result.stderr
    assert [p.stat().st_mtime_ns for p in inputs] == before
    # Training can vary across machines. Verify coverage, not cluster IDs.
    for kind in ("community_based_complete", "density"):
        path = tmp_path / f"vae_clusters_{kind}_unsplit.tsv"
        rows = path.read_text().splitlines()[1:]
        assert len(rows) == size
        assert {row.split("\t")[1] for row in rows} == set(metadata.identifiers)
