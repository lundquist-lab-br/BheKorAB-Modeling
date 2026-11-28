#!/usr/bin/env python3
"""Build a tamarind `batch` input that runs the SAME Boltz YAML N times.

Tamarind's Boltz-2 UI ignores the model-count box when a YAML config is
uploaded: it runs one `boltz predict` invocation, and diffusion samples are
fixed at 5, so you get 5 models no matter what you type. `numSamples` cannot be
set in the Boltz YAML either - it is a CLI flag (--diffusion_samples), not part
of the Boltz schema (version/sequences/constraints/templates/properties).

The fix is N independent jobs, each drawing its own random seed:
    N jobs x 5 diffusion samples = 5N models.

Usage:
    tamarind files upload boltz_korab_hexamer.yaml
    tamarind schema boltz                 # find the YAML parameter's name
    python make_tamarind_batch.py --param <name> --file boltz_korab_hexamer.yaml \
        --n 20 --set usePotentials=true --set runIpsae=true --out jobs.yaml
    tamarind batch boltz --input jobs.yaml --name korab_hexamer --prevalidate

Reference the uploaded config by BARE filename so it resolves to the
account-scoped object rather than being read as inline content.
"""
import argparse, json, sys

def coerce(v):
    low = v.lower()
    if low in ("true", "false"): return low == "true"
    try: return int(v)
    except ValueError: pass
    try: return float(v)
    except ValueError: pass
    return v

def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--param", required=True, help="name of the Boltz-YAML parameter from `tamarind schema boltz`")
    p.add_argument("--file", required=True, help="bare filename of the uploaded Boltz YAML")
    p.add_argument("--n", type=int, default=20, help="number of jobs (models = 5 x n)")
    p.add_argument("--set", action="append", default=[], metavar="KEY=VALUE",
                   help="extra setting applied to every job (repeatable)")
    p.add_argument("--name-prefix", default="korab_hexamer")
    p.add_argument("--out", default="jobs.yaml")
    a = p.parse_args()

    extra = {}
    for kv in a.set:
        if "=" not in kv:
            sys.exit(f"--set expects KEY=VALUE, got {kv!r}")
        k, v = kv.split("=", 1)
        extra[k] = coerce(v)

    settings = [dict({a.param: a.file}, **extra) for _ in range(a.n)]
    spec = {"batchName": a.name_prefix,
            "type": "boltz",
            "settings": settings,
            "jobNames": [f"{a.name_prefix}_{i+1:03d}" for i in range(a.n)]}
    with open(a.out, "w") as fh:
        json.dump(spec, fh, indent=2)
    print(f"wrote {a.out}: {a.n} jobs x 5 diffusion samples = {5*a.n} models")
    print(f"settings applied to every job: {json.dumps(dict({a.param: a.file}, **extra))}")
    print(f"next: tamarind batch boltz --input {a.out} --name {a.name_prefix} --prevalidate")

if __name__ == "__main__":
    main()
