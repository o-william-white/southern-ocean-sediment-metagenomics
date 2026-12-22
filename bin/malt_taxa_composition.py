#!/usr/bin/env python3
"""Build a MultiQC custom-content bar plot of MALT taxonomic composition.

Input files are rma2info outputs named <sample>_malt_taxa.txt, with lines like:
    G<TAB>[D] Bacteria; [P] Proteobacteria; ...; [G] Pseudomonas;<TAB>48.0
Counts are reads assigned to that node. Each count is attributed to the taxon at
the requested rank on its path; reads assigned above that rank are reported as
"Unresolved at rank".
"""
import argparse
import collections
import os
import re

RANK_NAMES = {"D": "domain", "K": "kingdom", "P": "phylum", "C": "class",
              "O": "order", "F": "family", "G": "genus", "S": "species"}
UNRESOLVED = "Unresolved at rank"
OTHER = "Other"


def parse(path, rank):
    counts = collections.Counter()
    with open(path) as fh:
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            count = float(fields[2])
            taxon = UNRESOLVED
            for part in fields[1].split(";"):
                m = re.match(r"\s*\[(\w)\]\s*(.+?)\s*$", part)
                if m and m.group(1) == rank:
                    taxon = m.group(2)
                    break
            counts[taxon] += count
    return counts


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rank", default="P", choices=sorted(RANK_NAMES))
    ap.add_argument("--top", type=int, default=20)
    ap.add_argument("--out", required=True)
    ap.add_argument("files", nargs="+")
    args = ap.parse_args()

    samples = {}
    for f in sorted(args.files):
        name = re.sub(r"_malt_taxa\.txt$", "", os.path.basename(f))
        samples[name] = parse(f, args.rank)

    totals = collections.Counter()
    for c in samples.values():
        for taxon, n in c.items():
            if taxon != UNRESOLVED:
                totals[taxon] += n
    top = [t for t, _ in totals.most_common(args.top)]
    columns = top + [OTHER, UNRESOLVED]

    rank_name = RANK_NAMES[args.rank]
    with open(args.out, "w") as out:
        out.write("# id: 'malt_taxonomic_composition'\n")
        out.write(f"# section_name: 'MALT: taxonomic composition ({rank_name})'\n")
        out.write(f"# description: 'Reads assigned by MALT (LCA) at {rank_name} level; "
                  f"top {args.top} taxa across samples, remaining taxa grouped as Other.'\n")
        out.write("# plot_type: 'bargraph'\n")
        out.write("# pconfig:\n")
        out.write("#     id: 'malt_taxonomic_composition_plot'\n")
        out.write(f"#     title: 'MALT: taxonomic composition ({rank_name})'\n")
        out.write("#     ylab: 'Reads'\n")
        out.write("Sample\t" + "\t".join(columns) + "\n")
        for name, c in samples.items():
            row = {t: c.get(t, 0) for t in top}
            row[OTHER] = sum(n for t, n in c.items() if t not in top and t != UNRESOLVED)
            row[UNRESOLVED] = c.get(UNRESOLVED, 0)
            out.write(name + "\t" + "\t".join(f"{row[k]:g}" for k in columns) + "\n")


if __name__ == "__main__":
    main()
