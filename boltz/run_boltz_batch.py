#!/usr/bin/env python3
"""
Batch Boltz structure prediction over a directory of YAML inputs.

Wraps `boltz predict` with the `--batch_size` option (requires the Boltz
batch_size patch to be applied). Boltz itself skips inputs whose predictions
already exist, so this is safe to re-run.

Usage:
  python run_boltz_batch.py --yaml-dir boltz_input/yaml --batch-size 8
"""

import argparse
import subprocess
import sys
import os
os.environ["PYTHONPATH"] = os.path.expanduser("/home/wuj/data/tools/paired_af3/boltz_patched")

def main():
    ap = argparse.ArgumentParser(description="Batch Boltz structure prediction")
    ap.add_argument("--yaml-dir", required=True, help="Directory of Boltz YAML inputs")
    ap.add_argument("--out-dir", default="boltz_results", help="Output directory")
    ap.add_argument("--cache", default="/home/wuj/data/tools/boltz/cache", help="Boltz cache/model directory")
    ap.add_argument("--batch-size", type=int, default=8, help="Structures per batch")
    ap.add_argument("--recycling-steps", type=int, default=3)
    ap.add_argument("--sampling-steps", type=int, default=200,
                    help="Diffusion sampling steps (default 200; lower = faster, e.g. 100/50)")
    ap.add_argument("--diffusion-samples", type=int, default=1)
    ap.add_argument("--model", default="boltz2", choices=["boltz1", "boltz2"])
    ap.add_argument("--devices", type=int, default=1)
    ap.add_argument("--num-workers", type=int, default=2)
    ap.add_argument("--preprocessing-threads", type=int, default=8,
                    help="Threads for MSA/featurization preprocessing (default 8, not cpu_count)")
    ap.add_argument("--use-kernels", action="store_true", help="Enable fused kernels (default off)")
    args = ap.parse_args()

    cmd = [
        "boltz", "predict", args.yaml_dir,
        "--out_dir", args.out_dir,
        "--cache", args.cache,
        "--recycling_steps", str(args.recycling_steps),
        "--sampling_steps", str(args.sampling_steps),
        "--diffusion_samples", str(args.diffusion_samples),
        "--model", args.model,
        "--devices", str(args.devices),
        "--num_workers", str(args.num_workers),
        "--preprocessing-threads", str(args.preprocessing_threads),
        "--batch_size", str(args.batch_size),
    ]
    if not args.use_kernels:
        cmd.append("--no_kernels")

    print("Running:", " ".join(cmd))
    sys.exit(subprocess.call(cmd))


if __name__ == "__main__":
    main()
