#!/usr/bin/env python3
"""Label each DMR as promoter, gene_body or intergenic, with its gene."""

import argparse
import csv
import sys
from collections import defaultdict

DMR_COLUMNS = ["chrom", "start", "end", "meth_diff", "pvalue", "direction"]


def load_genes(path):
    """Read a 6-column BED file (0-based start) into {chrom: [gene, ...]}."""
    genes = defaultdict(list)
    with open(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 6:
                raise ValueError(f"{path}: expected 6 BED columns, found {len(fields)}")
            chrom, start, end, name, _score, strand = fields[:6]
            start, end = int(start) + 1, int(end)  # convert to 1-based, like the DMRs
            tss = start if strand == "+" else end
            genes[chrom].append({"name": name, "start": start, "end": end, "tss": tss})
    return genes


def distance(start, end, position):
    """Distance from a region to one position. 0 means they overlap."""
    if start <= position <= end:
        return 0
    return min(abs(start - position), abs(end - position))


def annotate(start, end, genes, promoter_distance):
    """Return (gene, feature, distance_to_tss). Promoter wins over gene body."""
    if not genes:
        return "NA", "intergenic", "NA"
    nearest = min(genes, key=lambda g: distance(start, end, g["tss"]))
    nearest_distance = distance(start, end, nearest["tss"])
    if nearest_distance <= promoter_distance:
        return nearest["name"], "promoter", nearest_distance
    overlapping = [g for g in genes if start <= g["end"] and end >= g["start"]]
    if overlapping:
        gene = min(overlapping, key=lambda g: distance(start, end, g["tss"]))
        return gene["name"], "gene_body", distance(start, end, gene["tss"])
    return nearest["name"], "intergenic", nearest_distance


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dmrs", required=True)
    parser.add_argument("--genes", required=True, help="BED6 file of genes")
    parser.add_argument("--output", required=True)
    parser.add_argument("--promoter-distance", type=int, default=2000)
    args = parser.parse_args()

    genes = load_genes(args.genes)
    with open(args.dmrs, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = reader.fieldnames or []
        missing = [c for c in DMR_COLUMNS if c not in columns]
        if missing:
            sys.exit(f"ERROR: {args.dmrs} is missing columns {missing}")
        rows = list(reader)

    for row in rows:
        gene, feature, tss_distance = annotate(
            int(row["start"]), int(row["end"]), genes.get(row["chrom"], []), args.promoter_distance
        )
        row.update(gene=gene, feature=feature, distance_to_tss=tss_distance)

    with open(args.output, "w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=columns + ["gene", "feature", "distance_to_tss"],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)
    print(f"Annotated {len(rows)} DMRs, wrote {args.output}")


if __name__ == "__main__":
    main()