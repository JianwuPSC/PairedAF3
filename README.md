# PairedAF3

Efficient structure prediction for large numbers of **protein pairs**, supporting
three prediction backends: **AlphaFold3**, **Boltz**, and **Protenix**.

When you have thousands of protein pairs, the bottleneck is usually the MSA
search: running `colabfold_search` once per pair re-searches every shared single
protein from scratch. **PairedAF3** avoids this with a three-step pipeline where
step 1 is shared across all backends:

1. **Step 1 (shared)** — search each **unique single protein** only once, and
   export per-hit taxonomy (`taxid`) into the a3m headers;
2. **Step 2 (backend-specific)** — combine two single-chain MSAs into a pair
   input (`pairedMsa`/`unpairedMsa`) for the target backend, pairing hits that
   share the same species (mirroring MMseqs2 `pairaln` greedy mode);
3. **Step 3 (backend-specific)** — run the structure prediction with AF3 / Boltz
   / Protenix.

This keeps the single-chain MSA work O(unique proteins) instead of O(pairs).

> **Performance:** after extensive testing, predicting a protein pair (two
> proteins) takes ~0.16 min/pair.

## Directory layout

```
PairedAF3/
├── search.py                     # Step 1 (shared): single-chain MSA + taxonomy
├── af3/
│   ├── combine_pair.py           # Step 2 → AlphaFold3 JSON
│   ├── single_protein_json.py    # Step 2 → single-protein AF3 JSON (controls)
│   └── run_all_af3.sh            # Step 3 → batch AF3 inference
├── boltz/
│   ├── combine_to_boltz_csv.py   # Step 2 → Boltz MSA CSV + YAML
│   ├── run_boltz_batch.py        # Step 3 → batch Boltz inference
│   └── boltz_patched.tar.gz      # Boltz source with batch_size>1 support
└── protenix/
    └── combine_to_protenix.py    # Step 2 → Protenix JSON + a3m files
```

---

## Step 1 (shared) — single-chain MSA (+ taxonomy)

Run the modified `colabfold_search` (`search.py`) once over all unique proteins
(ColabFold environment):

```bash
python search.py \
    --mmseqs /path/to/mmseqs \
    all_proteins.fa /path/to/colabfold_databases out_msa \
    --gpu 1 --db-load-mode 1 --export-taxonomy 1
```

- `all_proteins.fa` is a normal single-protein FASTA (no `:`), one entry per
  unique protein.
- Each protein gets `out_msa/<name>.a3m`, whose hit headers carry
  `taxid=... taxname=... evalue=...`:

  ```
  >UniRef100_UPI000539A2A4 taxid=90675 taxname=Camelina_sativa evalue=9.701E-74
  ```

- `pairs.fasta` uses the `A:B` format, one pair per entry:

  ```fasta
  >pair_id
  SEQA:SEQB
  ```

---

## Path A — AlphaFold3

### Step 2: build AF3 JSON

```bash
python af3/combine_pair.py --msa-dir out_msa --pairs pairs.fasta --out-dir pair_json -j 32
```

Each pair → one JSON with `unpairedMsa` (full MSA) and `pairedMsa`
(species-matched rows; `""` when no species is shared).

### Step 3: run AlphaFold3

```bash
python /path/to/alphafold3/run_alphafold.py \
    --input_dir pair_json/ --output_dir out/ \
    --run_data_pipeline false --num_recycles 3 --num_diffusion_samples 1
```

See `af3/run_all_af3.sh` for a parallel, resume-able batch runner.

---

## Path B — Boltz

### Step 2: build Boltz MSA CSV + YAML

```bash
python boltz/combine_to_boltz_csv.py --msa-dir out_msa --pairs pairs.fasta --out-dir boltz_input
```

Each pair → two per-chain `key,sequence` CSV files (paired rows share the same
`key`, unpaired rows use `key=-1`) + a Boltz YAML.

### Step 3: run Boltz (with batch support)

`boltz/boltz_patched.tar.gz` is the Boltz source codebase patched to support
`--batch_size` (batch inference). Extract it and put it on `PYTHONPATH` (or copy
the modified files over your Boltz install):

```bash
tar xzf boltz/boltz_patched.tar.gz
export PYTHONPATH=/path/to/boltz_patched:$PYTHONPATH
```

Then run (reducing `--sampling_steps` is the main speedup, ~4x at 50 with little
accuracy loss per the Boltz-1 paper):

```bash
python boltz/run_boltz_batch.py --yaml-dir boltz_input/yaml \
    --batch-size 4 --sampling-steps 50 --recycling-steps 3 \
    --cache /path/to/boltz/cache --out-dir boltz_results
```

---

## Path C — Protenix

### Step 2: build Protenix JSON + a3m files

```bash
python protenix/combine_to_protenix.py --msa-dir out_msa --pairs pairs.fasta --out-dir protenix_input
```

Each pair → per-chain `pairing.a3m` / `non_pairing.a3m` (headers rewritten to
`UniRef100_ACCESSION_TAXID`, which Protenix uses to pair chains by species) +
one `input.json` listing all pairs.

### Step 3: run Protenix

```bash
protenix pred -i protenix_input/input.json -o protenix_output \
    -n protenix_base_default_v1.0.0 \
    -e 1 -c 3 -p 50
```

- `-e` = number of samples, `-c` = recycling cycles, `-p` = diffusion steps
  (reduce `-p` for speedup; 50 ≈ little accuracy loss).

---

## Environments

Each step depends on a specific upstream tool. Install and set up these
repositories/environments first:

| Step | Upstream tool | Repository | Command / env |
|------|---------------|------------|---------------|
| Step 1 (`search.py`) | ColabFold | <https://github.com/sokrypton/ColabFold> | colabfold conda env (provides the `colabfold` package) |
| Step 2 (`combine_*.py`) | — | — | any Python 3 (pure stdlib) |
| Step 3 (AF3) | AlphaFold3 | <https://github.com/google-deepmind/alphafold3> | `run_alphafold.py` |
| Step 3 (Boltz) | Boltz | <https://github.com/jwohlwend/boltz> | `boltz` CLI |
| Step 3 (Protenix) | Protenix | <https://github.com/bytedance/Protenix> | `protenix` CLI |

## Notes

- Only UniRef30 hits carry taxonomy (the metagenomic env db has none), so pairing
  is performed on UniRef30 hits only — identical to the original MMseqs2
  `pairaln`.
- If a pair shares no species, `pairedMsa` is empty and the model will tend to
  predict the two chains apart (no co-evolution signal is available).
- All three backends are diffusion models with ~200 default sampling steps; for
  small complexes the GPU is latency-bound, so the biggest speedup comes from
  **reducing the number of sampling steps** (`--num_diffusion_samples` in AF3 is
  fixed at 200, but Boltz `--sampling_steps` and Protenix `-p` can be lowered).
