import argparse

from vamb.vambtools import read_clusters

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run n2v")

    # Add optional arguments with `--flags`
    parser.add_argument(
        "--cls_plamb",
        required=True,
        type=str,
        help="Path to the plamb clusters",
    )

    parser.add_argument(
        "--cls_circular",
        required=True,
        type=str,
        help="Path to the circular clusters",
    )

    parser.add_argument(
        "--outcls",
        required=True,
        type=str,
        help="Path were circular contigs will be dumped",
    )

    # Parse the arguments
    args = parser.parse_args()
    print(args)

    with open(args.cls_circular) as source:
        circular_contigs = {c for group in read_clusters(source).values() for c in group}

    with open(args.cls_plamb) as source, open(args.outcls, "w") as out:
        out.write("clustername\tcontigname\n")
        for c in sorted(circular_contigs):
            out.write(f"{c}_circ\t{c}\n")
        next(source)  # header
        for line in source:
            if line.strip() and line.split()[1] not in circular_contigs:
                out.write(line)
