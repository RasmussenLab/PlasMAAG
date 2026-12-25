from pathlib import Path
from unittest.mock import Mock

import numpy as np
import pytest

from vamb.parsebam import Abundance
from vamb.parsecontigs import CompositionMetaData


def test_abundance_reference_with_trailing_zero(tmp_path):
    refhash = b"x" * 15 + b"\x00"
    path = tmp_path / "abundance.npz"
    Abundance(np.ones((1, 1), dtype=np.float32), ["a"], 0.0, refhash).save(path)
    assert Abundance.load(path, refhash).refhash == refhash


@pytest.mark.parametrize(
    "change", ["none", "path", "mtime", "mask", "minid", "corrupt"]
)
def test_resume_only_valid_batches(tmp_path, monkeypatch, change):
    files = [tmp_path / str(i) for i in range(4)]
    for path in files:
        path.write_text(path.name)
    cache = tmp_path / "checkpoints"
    cache.mkdir()
    unrelated = cache / "notes"
    unrelated.write_text("keep")
    meta = CompositionMetaData(
        np.array(["x", "y"], dtype=object),
        np.array([2001, 2002]),
        np.array([True, False, True]),
        2000,
    )

    def batch(paths, minid, refhash, identifiers, mask):
        if paths == files[2:]:
            raise RuntimeError("interrupted")
        return np.ones((2, 2), dtype=np.float32), refhash

    load = Mock(side_effect=batch)
    monkeypatch.setattr(Abundance, "run_pycoverm", load)
    with pytest.raises(RuntimeError, match="interrupted"):
        Abundance.from_files(files, cache, meta, True, 0.2, 2)

    load.reset_mock()
    load.side_effect = None
    load.return_value = np.full((2, 2), 2, dtype=np.float32), meta.refhash
    minid = 0.2
    if change == "corrupt":
        next(cache.glob("*.npz")).write_bytes(b"broken")
    elif change == "path":
        files[0], files[1] = files[1], files[0]
    elif change == "mtime":
        files[0].write_text("modified")
    elif change == "mask":
        meta.mask[:] = [False, True, True]
    elif change == "minid":
        minid = 0.3

    result = Abundance.from_files(files, cache, meta, True, minid, 2)
    assert load.call_count == (1 if change == "none" else 2)
    assert np.all(result.matrix[:, :2] == (1 if change == "none" else 2))
    assert np.all(result.matrix[:, 2:] == 2)
    assert [Path(p) for p in result.samplenames] == files
    assert list(cache.iterdir()) == [unrelated]
