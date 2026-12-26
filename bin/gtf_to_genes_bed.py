#!/usr/bin/env python3
"""Turn a GENCODE or Ensembl GTF (plain or .gz) into the BED6 gene file the pipeline needs."""

import argparse
import gzip
import re


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gtf", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--gene-type", default="protein_coding", help="Use 'all' to keep every gene")
    args = parser.parse_args()

    opener = gzip.open if args.gtf.endswith(".gz") else open
    count = 0
    with opener(args.gtf, "rt") as gtf, open(args.output, "w") as bed:
        for line in gtf:
            if line.startswith("#"):
                continue
            chrom, _source, feature, start, end, _score, strand, _frame, attributes = (
                line.rstrip("\n").split("\t")
            )
            if feature != "gene":
                continue
            tags = dict(re.findall(r'(\w+) "([^"]*)"', attributes))
            # GENCODE calls this gene_type, Ensembl calls it gene_biotype
            gene_type = tags.get("gene_type", tags.get("gene_biotype"))
            if args.gene_type != "all" and gene_type != args.gene_type:
                continue
            name = tags.get("gene_name", tags["gene_id"])
            # GTF starts at 1, BED starts at 0
            bed.write(f"{chrom}\t{int(start) - 1}\t{end}\t{name}\t0\t{strand}\n")
            count += 1
    if count == 0:
        raise SystemExit(f"ERROR: no '{args.gene_type}' genes found in {args.gtf}")
    print(f"Wrote {count} genes to {args.output}")


if __name__ == "__main__":
    main()
    