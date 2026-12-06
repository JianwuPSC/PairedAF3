# PairedAF3

## Efficient AlphaFold3 structure prediction for large numbers of protein pairs.

When you have thousands of protein pairs to predict with AlphaFold3, the
bottleneck is usually the MSA search: running `colabfold_search` once per pair
re-searches every shared single protein from scratch. **PairedAF3** avoids this
by:

1. searching each **unique single protein** only once, and exporting per-hit
   taxonomy (`taxid`) into the a3m headers;
2. combining two single-chain MSAs into a **pair** AlphaFold3 input, building
   `pairedMsa` from hits that share the same species (mirroring MMseqs2
   `pairaln` greedy mode).

This keeps the single-chain MSA work O(unique proteins) instead of O(pairs),
while still producing the `unpairedMsa` / `pairedMsa` fields that AlphaFold3
expects.

> **Performance:** after extensive testing, predicting protein pair (two
> proteins) with **PairedAF3** takes ~0.16 min/pair.

---

## Environments

PairedAF3 spans two separate conda environments (adjust the paths to your own
setup).

### 1. ColabFold environment — used in Phase 1  <https://github.com/sokrypton/ColabFold>

Runs the modified `colabfold_search` (`search.py`). This environment provides
the `colabfold` Python package (`colabfold.input` / `colabfold.utils`) that
`search.py` imports. The `mmseqs` binary is provided externally via `--mmseqs`.

```bash
source /path/to/colabfold-conda/bin/activate
```

### 2. AlphaFold 3 environment — used in Phase 3  <https://github.com/google-deepmind/alphafold3>

Runs AlphaFold 3 inference (`run_alphafold.py`) and provides `mmseqs`.

```bash
source /path/to/miniconda3/envs/af3/bin/activate
```

### Phase 2 — no environment required

`combine_pair.py` and `single_protein_json.py` are pure standard-library Python
and run with any Python 3 interpreter.

---

## Workflow

### Phase 1 — single-chain MSA (+ taxonomy)

Run the modified `colabfold_search` (`search.py`) once over all unique proteins.

```bash
python search.py \
    --mmseqs /path/to/mmseqs \
    all_proteins.fa /path/to/colabfold_databases out_msa \
    --gpu 1 --db-load-mode 2 --export-taxonomy 1
```

- `all_proteins.fa` is a normal single-protein FASTA (no `:`), one entry per
  unique protein.
- Each protein gets `out_msa/<name>.a3m`, whose hit headers carry
  `taxid=... taxname=... evalue=...`, e.g.:

  ```
  >UniRef100_UPI000539A2A4 taxid=90675 taxname=Camelina_sativa evalue=9.701E-74
  ```

- `search.py` is run directly with Python (no need to overwrite the installed
  `colabfold_search`); it reuses the installed `colabfold` package for imports.
  Run it inside the **ColabFold environment** (see
  [Environments](#environments)).

### Phase 2 — build pair inputs

```bash
python combine_pair.py --msa-dir out_msa --pairs pairs.fasta --out-dir pair_json -j 32
```

`pairs.fasta` uses the `A:B` format, one pair per entry:

```fasta
>pair_id
SEQA:SEQB
```

`combine_pair.py` matches each pair by sequence to its single-chain a3m, then:

- `unpairedMsa` = each chain's full (cleaned) MSA;
- `pairedMsa` = query + hits whose `taxid` appears in **both** chains (best hit
  per species, rows corresponding across chains), or `""` when no species is
  shared.

### Phase 3 — run AlphaFold3

Run inside the **AlphaFold 3 environment** (see
[Environments](#environments)).

```bash
python /path/to/alphafold3/run_alphafold.py \
    --json_path pair_json/<id>.json \
    --output_dir out/ \
    --run_data_pipeline false
```
or
```bash
python /path/to/alphafold3/run_alphafold.py \
    --input_dir pair_json/ \
    --output_dir out/ \
    --run_data_pipeline false
```

See `run_all_af3.sh` for a parallel, resume-able batch runner (it splits the
JSONs into groups, runs one process per group, and skips pairs whose
`*_model.cif` already exists).

---

## Scripts

| File | Purpose |
|------|---------|
| `search.py` | Modified `colabfold/mmseqs/search.py`; adds `--export-taxonomy` to annotate a3m headers with `taxid`/`taxname`/`evalue` via `mmseqs convertalis`. |
| `combine_pair.py` | Two single-chain a3m → one pair AlphaFold3 JSON (species-matched `pairedMsa`). |
| `single_protein_json.py` | Single protein → AlphaFold3 JSON (monomer controls). |
| `run_all_af3.sh` | Parallel AF3 inference with skip-if-done. |

## Notes

- `combine_pair.py` and `single_protein_json.py` are pure standard-library
  Python (no dependencies).
- Only UniRef30 hits carry taxonomy (the metagenomic env db has none), so
  pairing is performed on UniRef30 hits only — identical to the original
  MMseqs2 `pairaln`.
- If a pair shares no species, `pairedMsa` is `""` and AlphaFold3 will tend to
  predict the two chains apart (no co-evolution signal is available).
