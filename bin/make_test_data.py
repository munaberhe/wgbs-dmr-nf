#!/usr/bin/env python3
"""Simulate a tiny WGBS expriment with known DMRs, so the pipeline has a right answer.

Two regions change on purpose:
-VPA samples lose methylation in VPA_REGION
-ASO samples lose methylation in ASO_REGION
"""

import argparse
import csv
import gzip
import random
from pathlib import Path

GENOME_SIZE = 60_000
READ_LENGTH = 100
VPA_REGION = (20_000, 23_000)
ASO_REGION = (40_000, 42_000)
CONDITIONS = [ "Scramble_CTRL", "Scramble_VPA", "ASO_CTRL", "ASO_VPA"] 
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def reverse_complement(sequence):
    return sequence.translate(COMPLEMENT) [::-1]

def make_genome(rng):
    """Random bases with a CpG placed about every 25 bases."""
    bases = rng.choices("ACGT", k=GENOME_SIZE)
    for position in range(0, GENOME_SIZE - 1, 25):
        bases[position : position +2] = "CG"
    return "".join(bases)

def methylation_rate(position, condition):
    """Chance that a CpG at this position is methylated in this condition."""
    if condition.endswith("VPA") and VPA_REGION[0] <= position < VPA_REGION[1]:
        return 0.15
    if condition.startswith("ASO_") and ASO_REGION[0] <= position < ASO_REGION[1]:
        return 0.15
    return 0.80

def bisulfite_convert(sequence, positions, condition, rng):
    """Unmethylated C is read as T. Methylated C stays C."""
    converted = []
    for index, base in enumerate(sequence):
        if base == "C":
            is_cpg = sequence[index + 1 : index + 2] == "G"
            rate = methylation_rate(positions[index], condition) if is_cpg else 0.005
            if rng.random() >= rate:
                base = "T"
        converted.append(base)
    return "".join(converted)

def simulate_sample(genome, condition, sample, pairs, outdir, rng):
    paths = [ outdir / f"{sample}_R{read}.fq.gz" for read in (1, 2)]
    quality = "I" * READ_LENGTH
    with gzip.open(paths[0], "wt") as read1, gzip.open(paths[1], "wt") as read2:
        for number in range(pairs):
            length = rng.randint(180, 320)
            start = rng.randint(0, GENOME_SIZE - length)
            fragment = genome[start : start + length]
            positions = list(range(start, start + length))
            if rng.random() < 0.5: # half of the fragments come from the reverse strand
                fragment = reverse_complement(fragment)
                positions.reverse()
            converted = bisulfite_convert(fragment, positions, condition, rng)
            first = converted[:READ_LENGTH] 
            second = reverse_complement(converted[-READ_LENGTH:])
            read1.write(f"@{sample}_{number}/1\n{first}\n+\n{quality}\n")
            read2.write(f"@{sample}_{number}/2\n{second}\n+\n{quality}\n")
        return paths


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", default="tests/data")
    parser.add_argument("--replicates", type=int, default=2)
    parser.add_argument("--pairs", type=int, default=6000)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    rng = random.Random(args.seed)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    genome = make_genome(rng)
    lines = [genome[i : i + 60] for i in range(0, GENOME_SIZE, 60)]
    (outdir / "genome.fa").write_text(">chrTest\n" + "\n".join(lines) + "\n")

    # One gene starts at each planted region, and one gene should stay unchanged
    (outdir / "genes.bed").write_text(
        "chrTest\t21000\t28000\tGENE_VPA\t0\t+\n"
        "chrTest\t41000\t47000\tGENE_ASO\t0\t+\n"
        "chrTest\t52000\t56000\tGENE_STABLE\t0\t-\n" 
    )

    with open(outdir / "samplesheet.csv", "w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["sample", "condition", "replicate", "fastq_1", "fastq_2"])
        for condition in CONDITIONS:
            for replicate in range(1, args.replicates + 1):
                sample = f"{condition}_{replicate}"
                read1, read2 = simulate_sample(genome, condition, sample, args.pairs, outdir, rng)
                writer.writerow([sample, condition, replicate, read1.name, read2.name])
    print(f"Wrote {len(CONDITIONS) * args.replicates} samples to {outdir}")


if __name__ == "__main__":
    main()