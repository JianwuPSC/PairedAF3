#!/usr/bin/env python3
"""
Combine two single-protein a3m files (with taxonomy-annotated headers) into one
AlphaFold3 pair JSON.

The a3m headers are expected to carry annotation tokens appended by
`colabfold_search --export-taxonomy 1`, e.g.:

    >UniRef100_A0A0B4J2F0 taxid=9606 taxname=Homo_sapiens evalue=1.2e-10

Pairing logic (mirrors MMseqs2 `pairaln` greedy mode for two chains):
  1. group each chain's hits by tax_id,
  2. keep the best hit per tax_id (lowest evalue),
  3. for each tax_id present in BOTH chains, pair them row-by-row.

unpairedMsa = the full cleaned MSA of each chain.
pairedMsa  = query + species-matched rows (row i of A corresponds to row i of B).

Each a3m is parsed only ONCE (cached), and pairs are processed in parallel with
multiple processes (-j/--jobs).

Usage:
  Batch (recommended):
    python combine_pair.py --msa-dir <dir_with_annotated_a3m> \
        --pairs pairs.fasta --out-dir pair_json -j 32

    where pairs.fasta contains one pair per entry:
        >pair_id
        MDMEM:MERF

  Single pair:
    python combine_pair.py --a3m-a A.a3m --a3m-b B.a3m --out pair.json
"""

import argparse
import json
import multiprocessing as mp
import os
import re
from pathlib import Path

TAXID_RE = re.compile(r"taxid=(\d+)")
EVALUE_RE = re.compile(r"evalue=(\S+)")

# Populated in the parent process before the pool is created; workers inherit it
# via fork (copy-on-write) on Linux, so no re-parsing or re-pickling happens.
_SEQ_TO_ENTRIES = {}


def parse_a3m(path):
    """Parse an a3m file into a list of dicts {header, seq, taxid, evalue}.

    The first entry is the query sequence (no taxid).
    """
    entries = []
    with open(path, "r") as f:
        header = None
        seq_chunks = []
        for raw in f:
            line = raw.rstrip("\r\n")
            if line.startswith(">"):
                if header is not None:
                    entries.append(_make_entry(header, seq_chunks))
                header = line[1:]
                seq_chunks = []
            else:
                if header is not None:
                    seq_chunks.append(line)
    if header is not None:
        entries.append(_make_entry(header, seq_chunks))
    return entries


def _make_entry(header, seq_chunks):
    seq = "".join(seq_chunks)
    taxid = None
    m = TAXID_RE.search(header)
    if m:
        taxid = int(m.group(1))
    evalue = None
    m = EVALUE_RE.search(header)
    if m:
        try:
            evalue = float(m.group(1))
        except ValueError:
            evalue = None
    return {"header": header, "seq": seq, "taxid": taxid, "evalue": evalue}


def clean_header(header):
    """Keep only the accession (first whitespace token), dropping annotations."""
    return header.split()[0] if header else header


def entries_to_a3m(entries):
    return "".join(f">{clean_header(e['header'])}\n{e['seq']}\n" for e in entries)


def build_msas(entries_a, entries_b):
    """Return (unpaired_a, unpaired_b, paired_a, paired_b) a3m strings."""
    unpaired_a = entries_to_a3m(entries_a)
    unpaired_b = entries_to_a3m(entries_b)

    best_a = {}
    for e in entries_a[1:]:
        tid = e["taxid"]
        if tid and tid != 0 and tid not in best_a:
            best_a[tid] = e
    best_b = {}
    for e in entries_b[1:]:
        tid = e["taxid"]
        if tid and tid != 0 and tid not in best_b:
            best_b[tid] = e

    common = sorted(set(best_a) & set(best_b))
    if not common:
        return unpaired_a, unpaired_b, "", ""

    paired_a = [entries_a[0]]
    paired_b = [entries_b[0]]
    for tid in common:
        paired_a.append(best_a[tid])
        paired_b.append(best_b[tid])

    return unpaired_a, unpaired_b, entries_to_a3m(paired_a), entries_to_a3m(paired_b)


def make_pair_json(name, seq_a, seq_b, unpaired_a, unpaired_b, paired_a, paired_b):
    return {
        "name": name,
        "modelSeeds": [1],
        "dialect": "alphafold3",
        "version": 2,
        "sequences": [
            {
                "protein": {
                    "id": ["A"],
                    "sequence": seq_a,
                    "modifications": [],
                    "templates": [],
                    "unpairedMsa": unpaired_a,
                    "pairedMsa": paired_a,
                }
            },
            {
                "protein": {
                    "id": ["B"],
                    "sequence": seq_b,
                    "modifications": [],
                    "templates": [],
                    "unpairedMsa": unpaired_b,
                    "pairedMsa": paired_b,
                }
            },
        ],
        "bondedAtomPairs": None,
        "userCCD": None,
    }


def write_pair_json(name, seq_a, seq_b, entries_a, entries_b, out_path):
    unpaired_a, unpaired_b, paired_a, paired_b = build_msas(entries_a, entries_b)
    content = make_pair_json(name, seq_a, seq_b, unpaired_a, unpaired_b, paired_a, paired_b)
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as f:
        json.dump(content, f, indent=4)
    n_paired = paired_a.count(">") - 1 if paired_a else 0
    return name, n_paired


def _write_pair_worker(args):
    name, seq_a, seq_b, out_path = args
    return write_pair_json(
        name, seq_a, seq_b, _SEQ_TO_ENTRIES[seq_a], _SEQ_TO_ENTRIES[seq_b], out_path
    )


def _init_worker(entries):
    global _SEQ_TO_ENTRIES
    _SEQ_TO_ENTRIES = entries


def parse_fasta_pairs(pairs_file):
    """Parse a `>id\\nSEQA:SEQB` fasta into [(id, (seqA, seqB))]."""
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
    """Parse every annotated a3m in `msa_dir` exactly once, keyed by query seq."""
    mapping = {}
    files = sorted(Path(msa_dir).glob("*.a3m"))
    print(f"Loading {len(files)} a3m files from {msa_dir} ...")
    for i, a3m in enumerate(files, 1):
        entries = parse_a3m(a3m)
        if not entries:
            continue
        query = entries[0]["seq"].upper()
        mapping[query] = entries
        if i % 500 == 0 or i == len(files):
            print(f"  loaded {i}/{len(files)} a3m files")
    print(f"Loaded {len(mapping)} unique a3m sequences.")
    return mapping


def safe_name(name):
    return re.sub(r"[^A-Za-z0-9_.-]", "_", name)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--msa-dir", type=Path, help="Directory of taxonomy-annotated single-chain .a3m files")
    ap.add_argument("--pairs", type=Path, help="FASTA of pairs (each entry: >id\\nSEQA:SEQB)")
    ap.add_argument("--out-dir", type=Path, default=Path("pair_json"), help="Output directory for pair JSONs")
    ap.add_argument("-j", "--jobs", type=int, default=os.cpu_count(), help="Number of parallel worker processes")
    ap.add_argument("--a3m-a", type=Path, help="Single-pair mode: chain A a3m")
    ap.add_argument("--a3m-b", type=Path, help="Single-pair mode: chain B a3m")
    ap.add_argument("--name", help="Single-pair mode: pair name")
    ap.add_argument("--out", type=Path, help="Single-pair mode: output json path")
    args = ap.parse_args()

    if args.a3m_a and args.a3m_b:
        entries_a = parse_a3m(args.a3m_a)
        entries_b = parse_a3m(args.a3m_b)
        seq_a = entries_a[0]["seq"].upper()
        seq_b = entries_b[0]["seq"].upper()
        name = args.name or f"{args.a3m_a.stem}_{args.a3m_b.stem}"
        out = args.out or Path(f"{safe_name(name)}.json")
        write_pair_json(name, seq_a, seq_b, entries_a, entries_b, out)
        return

    if not (args.msa_dir and args.pairs):
        ap.error("Provide either --a3m-a/--a3m-b, or --msa-dir + --pairs")

    seq_to_entries = build_seq_to_entries(args.msa_dir)

    tasks = []
    skipped = 0
    for name, (seq_a, seq_b) in parse_fasta_pairs(args.pairs):
        if seq_a not in seq_to_entries:
            print(f"WARN: no a3m found for chain A of {name} (length {len(seq_a)}); skipping")
            skipped += 1
            continue
        if seq_b not in seq_to_entries:
            print(f"WARN: no a3m found for chain B of {name} (length {len(seq_b)}); skipping")
            skipped += 1
            continue
        out = args.out_dir / f"{safe_name(name)}.json"
        tasks.append((name, seq_a, seq_b, str(out)))
    if skipped:
        print(f"Skipped {skipped} pair(s) due to missing a3m")

    print(f"Processing {len(tasks)} pairs with {args.jobs} workers ...")

    if "fork" in mp.get_all_start_methods():
        # Linux: workers inherit the pre-loaded dict via copy-on-write (no pickling).
        ctx = mp.get_context("fork")
        global _SEQ_TO_ENTRIES
        _SEQ_TO_ENTRIES = seq_to_entries
        pool = ctx.Pool(processes=args.jobs)
    else:
        # Windows/macOS: pass the dict once per worker through the initializer.
        ctx = mp.get_context()
        pool = ctx.Pool(processes=args.jobs, initializer=_init_worker, initargs=(seq_to_entries,))

    done = 0
    with pool:
        for name, n_paired in pool.imap_unordered(_write_pair_worker, tasks, chunksize=16):
            done += 1
            if done % 100 == 0 or done == len(tasks):
                print(f"  [{done}/{len(tasks)}] {name}: {n_paired} paired rows")
    print(f"Done. Wrote {len(tasks)} pair JSON(s) to {args.out_dir}")


if __name__ == "__main__":
    main()
