"""One large proof for the synchronized profile, verified in a fresh process."""
import argparse
import csv
import subprocess
import sys
import tempfile
import time
from pathlib import Path

from parameters import SYNCHRONIZED
from depth import cost


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--blocks",type=int,default=4096)
    cli.add_argument("--csv",default="sync_rerun.csv")
    args=cli.parse_args()
    script=Path(__file__).resolve().with_name("sync_terminal.py")
    with tempfile.TemporaryDirectory() as folder:
        root,proof=Path(folder)/"root",Path(folder)/"proof"
        times=[]
        for action,flags in [("prove",["--blocks",str(args.blocks),"--workload","binary-dot","--test-seed","67492"]),("verify",[])]:
            start=time.perf_counter()
            subprocess.run([sys.executable,"-B",str(script),action,str(root),str(proof),"--rounds","1",*flags],check=True,cwd=folder)
            times.append(time.perf_counter()-start)
        size=proof.stat().st_size
        assert size==cost(SYNCHRONIZED,args.blocks,1,3*(4*SYNCHRONIZED.weight+2))[0]
        with open(args.csv,"w",newline="") as f:
            writer=csv.writer(f)
            writer.writerow(["blocks","rounds","seed","proof_bytes","root_bytes","generate_including_fixture_s","verify_s"])
            writer.writerow([args.blocks,1,67492,size,root.stat().st_size,*[round(t,3) for t in times]])


if __name__=="__main__":
    main()
