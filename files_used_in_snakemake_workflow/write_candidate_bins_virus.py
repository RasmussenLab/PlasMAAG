import argparse

from Bio import SeqIO
from vamb.vambtools import read_clusters
import gzip
import numpy as np 
from pathlib import Path
from collections import OrderedDict



def split_clusters_by_sample(clusters):
    cls_split = dict()
    for i, (cl_id, cl_cs) in enumerate(clusters.items()):
        samples_in_cl = set([c.split("C")[0] for c in cl_cs])

        cl_S_d = {S: set() for S in samples_in_cl}

        for c in cl_cs:
            cl_S_d[c.split("C")[0]].add(c)

        for S, cs in cl_S_d.items():
            cls_split["%s_%s" % (str(cl_id), S)] = cs

    return cls_split

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Write plasmid and non plasmid bins")

    # Add optional arguments with `--flags`
    parser.add_argument(
        "--cls_pl",
        required=True,
        type=str,
        help="Path to the plasmid clusters",
    )

    parser.add_argument(
        "--cls_org",
        required=True,
        type=str,
        help="Path to the organism clusters",
    )

    parser.add_argument(
        "--cls_vir",
        required=True,
        type=str,
        help="Path to the organism clusters",
    )

    parser.add_argument(
        "--contigs",
        required=True,
        type=str,
        help="Path to the fasta contigs file",
    )

    parser.add_argument(
        "--composition",
        required=False,
        help="Composition object containing contignames and contig lengths",
    )

    parser.add_argument(
        "--outdir",
        required=True,
        type=str,
        help="Path to the results directory",
    )

    parser.add_argument(
        "--min_org_len",
        required=False,
        type=int,
        help="Min organism length",
        default=200_000,
    )

    parser.add_argument(
        "--min_vir_len",
        required=False,
        type=int,
        help="Min virus length",
        default=1,
    )

    parser.add_argument(
        "--min_plas_len",
        required=False,
        type=int,
        help="Min plasmid length",
        default=1,
    )

    
    # Parse the arguments
    args = parser.parse_args()
    print(args)
    if args.composition is not None:
        composition = np.load(args.composition, allow_pickle=True)
        contignames = composition["identifiers"]
        contiglengths = composition["lengths"]
        c_len_d = {c: l for c, l in zip(contignames, contiglengths)}

    # Stream each table once. A header-only table is a valid empty category.
    contig_to_bin = {}
    for table, directory, minimum in (
        (args.cls_pl, "candidate_plasmids", args.min_plas_len),
        (args.cls_org, "candidate_genomes", args.min_org_len),
        (args.cls_vir, "candidate_virus", args.min_vir_len),
    ):
        with open(table) as handle:
            clusters = read_clusters(handle)
        if any(len({c.split("C")[0] for c in group}) > 1 for group in clusters.values()):
            clusters = split_clusters_by_sample(clusters)
        for name, group in clusters.items():
            if args.composition is not None:
                length = sum(int(c_len_d[c]) for c in group)
            else:
                length = sum(int(c.split("length_")[1].split("_")[0]) for c in group)
            if length >= minimum:
                for contig in group:
                    contig_to_bin[contig] = (directory, name)

    outdir = Path(args.outdir)

    # Ensure directories exist (no error if already present)
    for d in ("candidate_plasmids", "candidate_genomes", "candidate_virus"):
        (outdir / d).mkdir(parents=True, exist_ok=True)



    # LRU cache for file handles
    MAX_OPEN_FILES = 512  # tune based on your environment; keep well below OS limit
    written = set()
    handles = OrderedDict()  # key: Path, value: open file object

    def get_handle(path: Path):
        """Get a file handle with LRU eviction when exceeding MAX_OPEN_FILES."""
        # If handle exists, mark it as recently used
        fh = handles.get(path)
        if fh is not None:
            # move to the end to denote recent use
            handles.move_to_end(path, last=True)
            return fh

        # Need to open a new handle
        fh = path.open("a" if path in written else "w")
        written.add(path)
        handles[path] = fh
        handles.move_to_end(path, last=True)

        # Evict least-recently-used if over capacity
        if len(handles) > MAX_OPEN_FILES:
            old_path, old_fh = handles.popitem(last=False)
            try:
                old_fh.flush()
            finally:
                old_fh.close()
        return fh

    try:
        contigs_path = Path(args.contigs)
        opener = gzip.open if contigs_path.suffix == ".gz" else open
        with opener(contigs_path, "rt") as handle:
            for record in SeqIO.parse(handle, "fasta"):
                info = contig_to_bin.get(record.id)
                if info is None:
                    continue
                bin_dir, bin_name = info
                bin_path = outdir / bin_dir / f"{bin_name}.fna"
                out_fh = get_handle(bin_path)
                SeqIO.write(record, out_fh, "fasta")
    finally:
        # Close any remaining open handles
        for fh in handles.values():
            try:
                fh.flush()
            finally:
                fh.close()
