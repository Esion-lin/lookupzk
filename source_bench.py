"""Measure the exact-source control and independently verify its encoded length."""
import argparse
import csv
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import source_auth as a
from source_statement import Statement


def run(args):
    command=Path(a.__file__).resolve()
    with tempfile.TemporaryDirectory() as tmp, Path(args.csv).open("w",newline="") as output:
        writer=csv.writer(output)
        writer.writerow(["blocks","reps","items_per_source","gate_count","secret_coeffs","correction_count",
                         "source_bytes","terminal_bytes","prefix_bytes","root_bytes","prove_s","verify_s"])
        for m in args.blocks:
            folder=Path(tmp)/str(m)
            flags=[str(folder),"--rounds","1","--repetitions",str(args.repetitions)]
            elapsed=[]
            for action,more in [("prove",["--blocks",str(m),"--test-seed",str(2000+m)]),("verify",[])]:
                start=time.perf_counter()
                subprocess.run([sys.executable,"-B",str(command),action,*flags,*more],check=True,cwd=tmp)
                elapsed.append(time.perf_counter()-start)
            proof=(folder/"source.proof").read_bytes()
            stmt=Statement.decode((folder/"prefix.bin").read_bytes())
            n=stmt.relation.n
            g=a.dimensions(stmt.relation)
            r=args.repetitions
            js=sum(i!=0 for i in a.challenges(a.context(stmt,r),proof[6:6+192*r],r))
            if len(proof)!=6+r*(256+a.p.active.word_bytes*g)+js*n*a.p.active.word_bytes:
                raise ValueError("source certificate wire model")
            sizes=[(folder/name).stat().st_size for name in ("source.proof","terminal.proof","prefix.bin","root.bin")]
            writer.writerow([m,r,stmt.relation.items,g,n,js,*sizes,*[round(t,3) for t in elapsed]])
            output.flush()


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--blocks",type=int,nargs="+",default=[4,64])
    parser.add_argument("--repetitions",type=int,default=219)
    parser.add_argument("--csv",default="source_rerun.csv")
    run(parser.parse_args())
