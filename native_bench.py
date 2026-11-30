"""Multi-trial same-root NTT-accelerated C99 prover & verifier scaling benchmarks."""
import argparse
import csv
import json
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
NATIVE = HERE / "native_terminal"


def bench_point(profile_name: str, prof_attr: str, py_script: str, blocks: int, seed: int, repeats: int = 5, py_verify_check: bool = True, reverse_check: bool = False):
    """Generate one binary-dot root in Python, then run 5x C99 prove & 5x C99 verify at R=0,1."""
    driver = f"""
import json, random, subprocess, sys, tempfile, time
from pathlib import Path
import parameters
parameters.active = parameters.{prof_attr}
import terminal as p

rng = random.Random({seed})
root, w, r = p.fixture({blocks}, rng.getrandbits(256).to_bytes(32, "little"), rng, "binary-dot")
inst = root.encode()
wit = p.pack(w + r)
rows = []
with tempfile.TemporaryDirectory() as tmp:
    f = Path(tmp)
    rpath, wpath = f / "root.bin", f / "wit.bin"
    rpath.write_bytes(inst)
    wpath.write_bytes(wit)
    for rounds in [0, 1]:
        ppath = f / f"proof_r{{rounds}}.bin"
        p_ms, v_ms = [], []
        for rep in range({repeats}):
            t0 = time.perf_counter_ns()
            subprocess.run(["{NATIVE}", "prove", str(rpath), str(wpath), str(ppath), str(rounds), "--test-seed", str({seed} + rounds * 100 + rep)],
                           check=True, capture_output=True)
            p_ms.append((time.perf_counter_ns() - t0) / 1e6)
            t0 = time.perf_counter_ns()
            subprocess.run(["{NATIVE}", "verify", str(rpath), str(ppath), str(rounds)],
                           check=True, capture_output=True)
            v_ms.append((time.perf_counter_ns() - t0) / 1e6)
        py_v_ms = -1.0
        if {py_verify_check}:
            t0 = time.perf_counter_ns()
            subprocess.run([sys.executable, "-B", str(Path("{HERE}") / "{py_script}"),
                            "verify", str(rpath), str(ppath), "--rounds", str(rounds)],
                           check=True, capture_output=True)
            py_v_ms = round((time.perf_counter_ns() - t0) / 1e6, 3)
        if {reverse_check}:
            py_proof = f / "python.proof"
            py_proof.write_bytes(p.prove(inst, w, r, rounds, rng))
            subprocess.run(["{NATIVE}", "verify", str(rpath), str(py_proof), str(rounds)],
                           check=True, capture_output=True)
        p_ms.sort(); v_ms.sort()
        rows.append({{
            "profile": "{profile_name}",
            "workload": "binary-dot",
            "blocks": {blocks},
            "rounds": rounds,
            "seed": {seed},
            "proof_bytes": ppath.stat().st_size,
            "root_bytes": len(inst),
            "c_prove_median_ms": round(p_ms[len(p_ms)//2], 3),
            "c_prove_min_ms": round(p_ms[0], 3),
            "c_prove_max_ms": round(p_ms[-1], 3),
            "c_verify_median_ms": round(v_ms[len(v_ms)//2], 3),
            "c_verify_min_ms": round(v_ms[0], 3),
            "c_verify_max_ms": round(v_ms[-1], 3),
            "py_verify_ms": py_v_ms,
        }})
print(json.dumps(rows))
"""
    res = subprocess.run([sys.executable, "-B", "-c", driver], cwd=str(HERE), check=True, capture_output=True, text=True)
    rows = json.loads(res.stdout.strip().splitlines()[-1])
    for row in rows:
        print(row, flush=True)
    return rows


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--quick", action="store_true", help="check both file directions on small examples")
    cli.add_argument("--output-dir", type=Path, default=HERE / "rerun",
                     help="directory for regenerated full-scale CSVs (default: rerun)")
    args = cli.parse_args()
    subprocess.run(
        [os.environ.get("CC", "clang"), "-O3", "-march=native", "-Wall", "-Wextra", "-o", str(NATIVE), str(HERE / "native_terminal.c")],
        check=True,
    )
    if args.quick:
        for profile, script in [("REFERENCE", "terminal.py"), ("WIDE", "wide_terminal.py"),
                                ("SYNCHRONIZED", "sync_terminal.py")]:
            bench_point(profile.lower(), profile, script, 4, 5072, repeats=1, reverse_check=True)
        return
    args.output_dir.mkdir(parents=True, exist_ok=True)
    all_rows = []
    all_rows.extend(bench_point("reference", "REFERENCE", "terminal.py", 512, 512000, repeats=5, py_verify_check=True))
    for m in [512, 1024, 2048, 4096]:
        all_rows.extend(bench_point("wide", "WIDE", "wide_terminal.py", m, 8642 + m, repeats=5, py_verify_check=(m == 4096)))
    sync_rows = []
    for m in [512, 1024, 2048, 4096]:
        r = bench_point("synchronized", "SYNCHRONIZED", "sync_terminal.py", m, 67492 + m, repeats=5, py_verify_check=(m == 4096))
        all_rows.extend(r)
        if m == 4096:
            sync_rows = r

    fields = [
        "profile", "workload", "blocks", "rounds", "seed",
        "proof_bytes", "root_bytes",
        "c_prove_median_ms", "c_prove_min_ms", "c_prove_max_ms",
        "c_verify_median_ms", "c_verify_min_ms", "c_verify_max_ms",
        "py_verify_ms",
    ]
    with open(args.output_dir / "native_scaling.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(all_rows)
    with open(args.output_dir / "sync_measurements.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(sync_rows)


if __name__ == "__main__":
    main()
