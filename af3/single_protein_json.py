#!/usr/bin/env python3
"""
Generate single-protein AlphaFold3 JSONs from a protein FASTA + the directory of
taxonomy-annotated a3m files produced by `colabfold_search --export-taxonomy 1`.

Each protein becomes one JSON:
  - "sequence"  = the protein sequence
  - "unpairedMsa" = its full (cleaned) a3m from out_msa
  - "pairedMsa"   = "" (single chain, no pairing)

Usage:
  python single_protein_json.py --fasta Arath_chlo_protein_cluster.fa \
      --msa-dir out_msa --out-dir single_json
"""

import argparse
import json
import re
from pathlib import Path


def parse_a3m(path):
    """Parse an a3m file into a list of (header, seq) tuples."""
    entries = []
    header = None
    chunks = []
    with open(path, "r") as f:
        for raw in f:
            line = raw.rstrip("\r\n")
            if line.startswith(">"):
                if header is not None:
                    entries.append((header, "".join(chunks)))
                header = line[1:]
                chunks = []
            else:
                if header is not None:
                    chunks.append(line)
    if header is not None:
        entries.append((header, "".join(chunks)))
    return entries


def clean_header(header):
    """Strip the `taxid=`/`taxname=`/`evalue=` annotations, keep only the accession."""
    return header.split()[0] if header else header


def entries_to_a3m(entries):
    return "".join(f">{clean_header(h)}\n{s}\n" for h, s in entries)


def parse_fasta(fasta_path):
    """Parse a FASTA into [(name, sequence)]."""
    seqs = []
    name = None
    seq = ""
    with open(fasta_path, "r") as f:
        for raw in f:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None and seq:
                    seqs.append((name, seq))
                name = line[1:].strip()
                seq = ""
            else:
                seq += line
    if name is not None and seq:
        seqs.append((name, seq))
    return seqs


def build_seq_to_entries(msa_dir):
    """Map query sequence -> parsed a3m entries, from every a3m in msa_dir."""
    mapping = {}
    files = sorted(Path(msa_dir).glob("*.a3m"))
    print(f"Loading {len(files)} a3m files from {msa_dir} ...")
    for i, a3m in enumerate(files, 1):
        entries = parse_a3m(a3m)
        if not entries:
            continue
        query = entries[0][1].upper()
        mapping[query] = entries
        if i % 500 == 0 or i == len(files):
            print(f"  loaded {i}/{len(files)} a3m files")
    print(f"Loaded {len(mapping)} unique a3m sequences.")
    return mapping


def make_single_json(name, seq, unpaired_msa):
    return {
        "name": name,
        "modelSeeds": [1],
        "dialect": "alphafold3",
        "version": 2,
        "sequences": [
            {
                "protein": {
                    "id": ["A"],
                    "sequence": seq,
                    "modifications": [],
                    "templates": [],
                    "unpairedMsa": unpaired_msa,
                    "pairedMsa": "",
                }
            }
        ],
        "bondedAtomPairs": None,
        "userCCD": None,
    }


def safe_name(name):
    return re.sub(r"[^A-Za-z0-9_.-]", "_", name)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta", type=Path, required=True, help="Input protein FASTA")
    ap.add_argument("--msa-dir", type=Path, required=True, help="Directory of annotated single-chain .a3m files")
    ap.add_argument("--out-dir", type=Path, default=Path("single_json"), help="Output directory")
    args = ap.parse_args()

    seq_to_entries = build_seq_to_entries(args.msa_dir)
    args.out_dir.mkdir(parents=True, exist_ok=True)

    skipped = 0
    written = 0
    for name, seq in parse_fasta(args.fasta):
        seq_upper = seq.upper()
        if seq_upper not in seq_to_entries:
            print(f"WARN: no a3m found for {name} (length {len(seq_upper)}); skipping")
            skipped += 1
            continue
        entries = seq_to_entries[seq_upper]
        unpaired_msa = entries_to_a3m(entries)
        content = make_single_json(name, seq_upper, unpaired_msa)
        out = args.out_dir / f"{safe_name(name)}.json"
        with open(out, "w") as f:
            json.dump(content, f, indent=4)
        written += 1

    print(f"Wrote {written} single-protein JSON(s) to {args.out_dir}; skipped {skipped}")


if __name__ == "__main__":
    main()
