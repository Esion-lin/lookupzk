"""Serialization and arithmetic regressions for the reference terminal."""
import random
import subprocess
import sys
import tempfile
from pathlib import Path

import terminal as p
from evaluate import audit_forks
from workloads import binary_dot, binary_shape, check_binary_dot


def main():
    script = Path(p.__file__).resolve()
    q = p.Q
    assert pow(q,8,32)==1 and pow(q,4,32)!=1
    assert (p.rq_mul((0,1)+(0,)*14,(0,)*15+(1,))) == (q-1,)+(0,)*15
    with tempfile.TemporaryDirectory() as td:
        pub,prf = Path(td)/"root",Path(td)/"proof"
        def call(cmd,*args,ok=True):
            res = subprocess.run([sys.executable,"-B",str(script),cmd,str(pub),str(prf),*args],
                                 capture_output=True,cwd=td)
            if (res.returncode==0)!=ok:
                raise RuntimeError(res.stderr.decode() or "unexpected acceptance")
        call("prove","--rounds","1","--blocks","64","--test-seed","740")
        call("verify","--rounds","1")
        call("verify","--rounds","0",ok=False)
        old = prf.read_bytes()
        for broken in [old[:-1],old+b"\0",old[:5]+p.Q.to_bytes(8,"little")+old[13:]]:
            prf.write_bytes(broken)
            call("verify","--rounds","1",ok=False)
        prf.write_bytes(old)
        rng = random.Random(741)
        root,_,_ = p.fixture(64,rng.getrandbits(256).to_bytes(32,"little"),rng)
        pub.write_bytes(root.encode())
        call("verify","--rounds","1",ok=False)
    bit_rng = random.Random(76)
    width,items = binary_shape(64,p.D)
    flat = [v for poly in binary_dot(64,p.D,bit_rng) for v in poly]
    for pos in (0,p.D+2,p.D+width+3):
        modified = flat.copy()
        modified[pos] ^= 1
        try:
            check_binary_dot(modified,p.D,width,items)
        except ValueError:
            pass
        else:
            raise RuntimeError("invalid binary workload accepted")
    for seed in range(5):
        audit_forks(seed)
    print("fresh-process replay, round policy, parser checks, instance binding and five fork trees passed")


if __name__=="__main__":
    main()
