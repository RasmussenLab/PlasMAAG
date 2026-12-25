"""Vamb - Variational Autoencoders for Metagenomic Binning
Documentation: https://github.com/RasmussenLab/vamb/
"""

import warnings
from importlib import import_module
from importlib.metadata import version

# Pyhmmer may change CPU handling of subnormal numbers before NumPy starts.
warnings.filterwarnings("ignore", category=UserWarning, module="numpy")

__all__ = [
    "vambtools",
    "parsebam",
    "parsecontigs",
    "parsemarkers",
    "taxonomy",
    "cluster",
    "encode",
    "aamb_encode",
    "semisupervised_encode",
    "taxvamb_encode",
    "hloss_misc",
    "reclustering",
    "encode_n2v_asimetric",
    "git_commit",
]


def __getattr__(name):
    # Keep the vamb.module API without importing Torch, sklearn and the marker
    # libraries for a file conversion or a single matrix preprocessing job.
    if name == "__version_str__":
        value = version("PlasMAAG")
    elif name in __all__:
        value = import_module(f".{name}", __name__)
    else:
        raise AttributeError(name)
    globals()[name] = value
    return value
