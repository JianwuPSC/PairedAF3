#!/usr/bin/env python3
"""
Convert species-matched single-chain a3m (with taxid annotations) into Boltz's
MSA CSV format (`key,sequence`) plus Boltz YAML input files.

For each protein pair this:
  1. groups each chain's hits by tax_id;
  2. finds the species present in BOTH chains;
  3. writes a `key,sequence` CSV per chain where:
       key 0     = query sequence
       key 1..N  = species-matched hits (same key across chains = same species)
       key -1    = unpaired hits
  4. writes a Boltz YAML per pair pointing at the two CSV files.

Output layout:
  <out_dir>/msa/<pair>_A.csv, <pair>_B.csv
  <out_dir>/yaml/<pair>.yaml

Usage:
  python combine_to_boltz_csv.py --msa-dir out_msa --pairs pairs.fasta \
      --out-dir boltz_input
"""

import argparse
import re
from pathlib import Path

TAXID_RE = re.compile(r"taxid=(\d+)")


def parse_a3m(path):
    """Parse an a3m into [(header, seq)]. First entry is the query."""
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


def get_taxid(header):
    m = TAXID_RE.search(header)
    return int(m.group(1)) if m else None


def parse_fasta_pairs(pairs_file):
    """Parse `>id\\nSEQA:SEQB` into [(id, (seqA, seqB))]."""
    pairs = []
    name = None
    seq = ""
    with open(pairs_file, "r") as f:
        for raw in f:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None and seq:
                    pairs.append((name, _split_pair(seq)))
                name = line[1:].strip()
                seq = ""
            else:
                seq += line
    if name is not None and seq:
        pairs.append((name, _split_pair(seq)))
    return pairs


def _split_pair(seq):
    parts = seq.upper().split(":")
    if len(parts) != 2:
        raise ValueError(f"Expected two sequences separated by ':', got {len(parts)}")
    return parts[0], parts[1]


def build_seq_to_entries(msa_dir):
    """Map query sequence -> parsed a3m entries."""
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


def best_per_taxid(entries):
    """Return {taxid: (header, seq)} for the best hit of each species."""
    best = {}
    for header, seq in entries[1:]:
        tid = get_taxid(header)
        if tid and tid != 0 and tid not in best:
            best[tid] = (header, seq)
    return best


def write_csv(path, query_seq, paired_hits, unpaired_entries):
    """Write Boltz `key,sequence` CSV for one chain."""
    lines = ["key,sequence"]
    lines.append(f"0,{query_seq}")
    for i, (header, seq) in enumerate(paired_hits, start=1):
        lines.append(f"{i},{seq}")
    for header, seq in unpaired_entries:
        lines.append(f"-1,{seq}")
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")


def build_chain_files(entries_a, entries_b, out_csv_a, out_csv_b):
    """Write the two per-chain MSA CSVs. Returns number of paired hits."""
    best_a = best_per_taxid(entries_a)
    best_b = best_per_taxid(entries_b)
    common = set(best_a) & set(best_b)
    sorted_common = sorted(common)

    query_a = entries_a[0][1]
    query_b = entries_b[0][1]

    paired_a = [best_a[tid] for tid in sorted_common]
    paired_b = [best_b[tid] for tid in sorted_common]

    # unpaired = hits whose species is NOT shared by both chains
    unpaired_a = [e for e in entries_a[1:] if get_taxid(e[0]) not in common]
    unpaired_b = [e for e in entries_b[1:] if get_taxid(e[0]) not in common]

    write_csv(out_csv_a, query_a, paired_a, unpaired_a)
    write_csv(out_csv_b, query_b, paired_b, unpaired_b)

    return len(common)


def write_yaml(path, seq_a, seq_b, csv_a, csv_b):
    """Write a Boltz YAML input file for the pair."""
    content = (
        "version: 1\n"
        "sequences:\n"
        "  - protein:\n"
        f"      id: [A]\n"
        f"      sequence: {seq_a}\n"
        f"      msa: {csv_a}\n"
        "  - protein:\n"
        f"      id: [B]\n"
        f"      sequence: {seq_b}\n"
        f"      msa: {csv_b}\n"
    )
    with open(path, "w") as f:
        f.write(content)


def safe_name(name):
    return re.sub(r"[^A-Za-z0-9_.-]", "_", name)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--msa-dir", type=Path, required=True, help="Directory of annotated single-chain .a3m files")
    ap.add_argument("--pairs", type=Path, required=True, help="FASTA of pairs (each entry: >id\\nSEQA:SEQB)")
    ap.add_argument("--out-dir", type=Path, default=Path("boltz_input"), help="Output directory")
    args = ap.parse_args()

    seq_to_entries = build_seq_to_entries(args.msa_dir)

    msa_dir = args.out_dir / "msa"
    yaml_dir = args.out_dir / "yaml"
    msa_dir.mkdir(parents=True, exist_ok=True)
    yaml_dir.mkdir(parents=True, exist_ok=True)

    skipped = 0
    written = 0
    for name, (seq_a, seq_b) in parse_fasta_pairs(args.pairs):
        if seq_a not in seq_to_entries:
            print(f"WARN: no a3m for chain A of {name}; skipping")
            skipped += 1
            continue
        if seq_b not in seq_to_entries:
            print(f"WARN: no a3m for chain B of {name}; skipping")
            skipped += 1
            continue

        pid = safe_name(name)
        csv_a = (msa_dir / f"{pid}_A.csv").resolve()
        csv_b = (msa_dir / f"{pid}_B.csv").resolve()
        n_paired = build_chain_files(seq_to_entries[seq_a], seq_to_entries[seq_b], csv_a, csv_b)
        write_yaml(yaml_dir / f"{pid}.yaml", seq_a, seq_b, str(csv_a), str(csv_b))
        written += 1

    print(f"Wrote {written} pair YAML(s) + MSA CSVs to {args.out_dir}; skipped {skipped}")


if __name__ == "__main__":
    main()
