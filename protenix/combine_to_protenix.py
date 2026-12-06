#!/usr/bin/env python3
"""
Convert annotated single-chain a3m (taxid in headers) into Protenix input.

Protenix expects:
  - A single JSON that is a LIST of jobs.
  - Each proteinChain has `pairedMsaPath` / `unpairedMsaPath` pointing to a3m files.
  - Paired MSA headers carry the taxid in UniRef format: `UniRef100_ACCESSION_TAXID`
    (Protenix extracts species from the header to pair chains by species).

This script:
  1. reads each annotated a3m (headers like `>UniRef100_UPI... taxid=90675 ...`),
  2. rewrites hit headers to `UniRef100_ACCESSION_TAXID`,
  3. writes per-chain `pairing.a3m` (hits WITH taxid) and `non_pairing.a3m` (all hits),
  4. emits one `input.json` listing all pairs.

Usage:
  python combine_to_protenix.py --msa-dir out_msa --pairs pairs.fasta \
      --out-dir protenix_input
"""

import argparse
import json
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


def reformat_header(header):
    """`UniRef100_ACCESSION taxid=XXX ...` -> `UniRef100_ACCESSION_XXX`."""
    accession = header.split()[0]
    tid = get_taxid(header)
    if tid is not None and accession.startswith("UniRef100_"):
        return f"{accession}_{tid}"
    return accession


def write_a3m(path, entries):
    with open(path, "w") as f:
        for header, seq in entries:
            f.write(f">{reformat_header(header)}\n{seq}\n")


def parse_fasta_pairs(pairs_file):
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
    mapping = {}
    files = sorted(Path(msa_dir).glob("*.a3m"))
    print(f"Loading {len(files)} a3m files ...")
    for i, a3m in enumerate(files, 1):
        entries = parse_a3m(a3m)
        if not entries:
            continue
        mapping[entries[0][1].upper()] = entries
        if i % 500 == 0 or i == len(files):
            print(f"  loaded {i}/{len(files)}")
    print(f"Loaded {len(mapping)} unique sequences.")
    return mapping


def safe_name(name):
    return re.sub(r"[^A-Za-z0-9_.-]", "_", name)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--msa-dir", type=Path, required=True, help="Directory of annotated .a3m files")
    ap.add_argument("--pairs", type=Path, required=True, help="FASTA of pairs (>id\\nSEQA:SEQB)")
    ap.add_argument("--out-dir", type=Path, default=Path("protenix_input"), help="Output directory")
    args = ap.parse_args()

    seq_to_entries = build_seq_to_entries(args.msa_dir)

    msa_dir = args.out_dir / "msa"
    msa_dir.mkdir(parents=True, exist_ok=True)

    jobs = []
    skipped = 0
    for name, (seq_a, seq_b) in parse_fasta_pairs(args.pairs):
        if seq_a not in seq_to_entries or seq_b not in seq_to_entries:
            skipped += 1
            continue

        pid = safe_name(name)
        entries_a = seq_to_entries[seq_a]
        entries_b = seq_to_entries[seq_b]

        # pairing.a3m = query + hits WITH taxid; non_pairing.a3m = query + all hits
        pairing_a = [entries_a[0]] + [e for e in entries_a[1:] if get_taxid(e[0]) is not None]
        pairing_b = [entries_b[0]] + [e for e in entries_b[1:] if get_taxid(e[0]) is not None]

        pA = (msa_dir / f"{pid}_A_pairing.a3m").resolve()
        pB = (msa_dir / f"{pid}_B_pairing.a3m").resolve()
        nA = (msa_dir / f"{pid}_A_non_pairing.a3m").resolve()
        nB = (msa_dir / f"{pid}_B_non_pairing.a3m").resolve()

        write_a3m(pA, pairing_a)
        write_a3m(pB, pairing_b)
        write_a3m(nA, entries_a)
        write_a3m(nB, entries_b)

        jobs.append({
            "name": pid,
            "sequences": [
                {"proteinChain": {
                    "sequence": seq_a, "count": 1,
                    "pairedMsaPath": str(pA), "unpairedMsaPath": str(nA),
                }},
                {"proteinChain": {
                    "sequence": seq_b, "count": 1,
                    "pairedMsaPath": str(pB), "unpairedMsaPath": str(nB),
                }},
            ],
        })

    out_json = args.out_dir / "input.json"
    with open(out_json, "w") as f:
        json.dump(jobs, f, indent=2)

    print(f"Wrote {len(jobs)} jobs to {out_json}; skipped {skipped}")


if __name__ == "__main__":
    main()
