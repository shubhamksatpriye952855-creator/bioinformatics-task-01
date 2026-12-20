#!/usr/bin/env python3
"""
FASTA Sequence Analyzer
Reads any standard FASTA file (single or multi-sequence) and reports
sequence length, GC content (%), and nucleotide composition.
"""

import argparse
import csv
import os
import sys


def parse_fasta(filepath):
    """Parse a FASTA file and yield (header, sequence) tuples."""
    header = None
    seq_chunks = []

    with open(filepath, "r", encoding="utf-8") as file:
        for line_num, raw_line in enumerate(file, start=1):
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(seq_chunks).upper()
                header = line[1:].strip()
                seq_chunks = []
            else:
                if header is None:
                    raise ValueError(
                        f"Invalid FASTA format: sequence data found before header on line {line_num}."
                    )
                seq_chunks.append("".join(line.split()))

        if header is not None:
            yield header, "".join(seq_chunks).upper()


def analyze_sequence(header, sequence):
    """Calculate length, GC content, and nucleotide composition for a sequence."""
    seq_id = header.split()[0] if header else "Unknown"
    length = len(sequence)

    count_a = sequence.count("A")
    count_t = sequence.count("T")
    count_g = sequence.count("G")
    count_c = sequence.count("C")
    count_n = sequence.count("N")
    count_other = length - (count_a + count_t + count_g + count_c + count_n)

    if length > 0:
        gc_content = ((count_g + count_c) / length) * 100
        pct_a = (count_a / length) * 100
        pct_t = (count_t / length) * 100
        pct_g = (count_g / length) * 100
        pct_c = (count_c / length) * 100
    else:
        gc_content = pct_a = pct_t = pct_g = pct_c = 0.0

    return {
        "Sequence_ID": seq_id,
        "Description": header,
        "Length_bp": length,
        "GC_Content_%": round(gc_content, 2),
        "A_Count": count_a,
        "A_%": round(pct_a, 2),
        "T_Count": count_t,
        "T_%": round(pct_t, 2),
        "G_Count": count_g,
        "G_%": round(pct_g, 2),
        "C_Count": count_c,
        "C_%": round(pct_c, 2),
        "N_Count": count_n,
        "Other_Count": count_other,
    }


def write_outputs(results, output_csv):
    """Save results to a CSV file and print a readable summary to the terminal."""
    fieldnames = [
        "Sequence_ID",
        "Description",
        "Length_bp",
        "GC_Content_%",
        "A_Count",
        "A_%",
        "T_Count",
        "T_%",
        "G_Count",
        "G_%",
        "C_Count",
        "C_%",
        "N_Count",
        "Other_Count",
    ]

    with open(output_csv, "w", newline="", encoding="utf-8") as csvfile:
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(results)

    print(f"\nAnalyzed {len(results)} sequence(s):\n")
    for r in results:
        print(f"ID          : {r['Sequence_ID']}")
        print(f"Description : {r['Description']}")
        print(f"Length      : {r['Length_bp']} bp")
        print(f"GC Content  : {r['GC_Content_%']:.2f}%")
        print(
            f"Composition : "
            f"A={r['A_Count']} ({r['A_%']:.2f}%), "
            f"T={r['T_Count']} ({r['T_%']:.2f}%), "
            f"G={r['G_Count']} ({r['G_%']:.2f}%), "
            f"C={r['C_Count']} ({r['C_%']:.2f}%), "
            f"N={r['N_Count']}, Other={r['Other_Count']}"
        )
        print("-" * 60)

    print(f"\nResults saved to: {output_csv}")


def main():
    parser = argparse.ArgumentParser(
        description="Parse a FASTA file and report length, GC content, and nucleotide composition."
    )
    parser.add_argument(
        "input_fasta", help="Path to the input FASTA file (.fasta, .fa, .fna)"
    )
    parser.add_argument(
        "-o",
        "--output",
        default="sequence_report.csv",
        help="Path to the output CSV file (default: sequence_report.csv)",
    )
    args = parser.parse_args()

    if not os.path.isfile(args.input_fasta):
        print(f"Error: File not found -> {args.input_fasta}", file=sys.stderr)
        sys.exit(1)

    try:
        results = [
            analyze_sequence(header, seq)
            for header, seq in parse_fasta(args.input_fasta)
        ]
    except ValueError as err:
        print(f"Error: {err}", file=sys.stderr)
        sys.exit(1)

    if not results:
        print("Error: No FASTA sequences found in the input file.", file=sys.stderr)
        sys.exit(1)

    write_outputs(results, args.output)


if __name__ == "__main__":
    main()
