#!/usr/bin/env python3
"""Count reads identified/unidentified by Kraken2 nt, Kraken2 organelle and MALT, per sample.

Unlike bin/read_classification_overlap.py, this does not need to join the three classifiers
by read name, so it sidesteps the mate1/mate2 name-collision issue entirely (Kraken2 and MALT
both truncate read names at the first whitespace, which is where an unmerged pair's mates
differ - see that script's docstring for the full explanation). Each count here comes only
from that classifier's own small summary file:

- Kraken2 nt/org: the "U" (unclassified) and "R"/root (classified) clade counts on the first
  two lines of the .report file. "Identified" = classified by Kraken2's own definition (assigned
  anywhere in the taxonomy, including reads assigned no more specifically than root).
- MALT: the "Aligned queries" count in *_malt.log. "Identified" = aligned to the reference,
  Kraken's definition's natural MALT equivalent (both just mean "this classifier had some
  positive signal for the read"). Note this can include reads MALT could only resolve to root:
  *_malt_taxa.txt's "-" (unassigned) row is stricter still, excluding those along with true
  non-hits, because it was exported with -mro (major ranks only).

Output (long format): sample  method  identified  unidentified  total
"""
import argparse
import csv
import os
import re


def kraken_identified(report_path):
    """Return (identified, total) from a Kraken2 report's first two lines (U, then root)."""
    with open(report_path) as fh:
        rows = [next(fh).rstrip("\n").split("\t") for _ in range(2)]
    unclassified = int(rows[0][1]) if rows[0][3] == "U" else 0
    classified = int(rows[1][1]) if rows[1][3] in ("R", "R1") else 0
    return classified, classified + unclassified


def malt_identified(log_path):
    """Return the "Aligned queries" count from a MALT log."""
    with open(log_path) as fh:
        text = fh.read()
    match = re.search(r"Aligned queries:\s*([\d,]+)", text)
    if not match:
        raise ValueError(f"{log_path}: 'Aligned queries' line not found")
    return int(match.group(1).replace(",", ""))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--kraken-dir", default="results/kraken2")
    p.add_argument("--malt-dir", default="results/malt")
    p.add_argument("--read-counts", default="results/read_counts/read_counts.tsv",
                   help="Used for the MALT denominator (its 'dedupe' column)")
    p.add_argument("--out", default="results/read_counts/read_identification_counts.tsv")
    args = p.parse_args()

    dedupe_totals = {}
    with open(args.read_counts) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            dedupe_totals[row["sample"]] = int(row["dedupe"])

    samples = sorted(
        f[: -len("_nt_kraken2.report")]
        for f in os.listdir(args.kraken_dir) if f.endswith("_nt_kraken2.report")
    )

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    with open(args.out, "w") as out:
        out.write("sample\tmethod\tidentified\tunidentified\ttotal\n")
        for sample in samples:
            total = dedupe_totals[sample]

            nt_id, nt_total = kraken_identified(os.path.join(args.kraken_dir, f"{sample}_nt_kraken2.report"))
            org_id, org_total = kraken_identified(os.path.join(args.kraken_dir, f"{sample}_organelle_kraken2.report"))
            assert nt_total == total, f"{sample}: nt report total {nt_total} != dedupe {total}"
            assert org_total == total, f"{sample}: organelle report total {org_total} != dedupe {total}"

            malt_taxa_path = os.path.join(args.malt_dir, f"{sample}_malt.log")
            malt_id = malt_identified(malt_taxa_path)

            for method, identified in (("kraken_nt", nt_id), ("kraken_org", org_id), ("malt", malt_id)):
                out.write(f"{sample}\t{method}\t{identified}\t{total - identified}\t{total}\n")

    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
