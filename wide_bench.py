"""Paired independent-process run of the wide terminal at one requested width."""
import argparse
import csv
import random
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import parameters
parameters.active = parameters.WIDE
import terminal as p


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--workload",choices=["projection","binary-dot"],default="projection")
    cli.add_argument("--blocks", type=int, default=4096)
    cli.add_argument("--csv", default="wide_rerun.csv")
    cli.add_argument("--seed", type=int, default=8641)
    args = cli.parse_args()
    rng = random.Random(args.seed)
    root,w,r = p.fixture(args.blocks,rng.getrandbits(256).to_bytes(32,"little"),rng,args.workload)
    instance = root.encode()
    script = Path(__file__).resolve().with_name("wide_terminal.py")
    with tempfile.TemporaryDirectory() as tmp, open(args.csv,"w",newline="") as f:
        rootfile, prooffile = Path(tmp)/"root", Path(tmp)/"proof"
        rootfile.write_bytes(instance)
        writer = csv.writer(f)
        writer.writerow(["workload","blocks","rounds","seed","proof_bytes","public_bytes","prover_ms","verifier_ms"])
        for rounds in [0,1]:
            begin = time.perf_counter_ns()
            proof = p.prove(instance,w,r,rounds,random.Random(args.seed+rounds+1))
            prover_ms = (time.perf_counter_ns()-begin)/1e6
            prooffile.write_bytes(proof)
            begin = time.perf_counter_ns()
            subprocess.run([sys.executable,"-B",str(script),"verify",str(rootfile),str(prooffile),"--rounds",str(rounds)],
                           check=True,cwd=tmp)
            verifier_ms = (time.perf_counter_ns()-begin)/1e6
            bound,_ = p.response_bound(args.blocks,rounds)
            response_width = ((2*bound).bit_length()+7)//8
            expected = 5 + (2*rounds+1)*p.HEIGHT*p.WORD.size + p.D*((args.blocks>>rounds)+p.HIDING_WIDTH)*response_width
            if expected != len(proof):
                raise ValueError("wide encoding length")
            row = [args.workload,args.blocks,rounds,args.seed,len(proof),len(instance),round(prover_ms,3),round(verifier_ms,3)]
            writer.writerow(row)
            f.flush()
            print(row, flush=True)


if __name__ == "__main__":
    main()
