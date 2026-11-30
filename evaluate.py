"""Paired terminal benchmarks and independent validation of the interactive fork lemma."""
import argparse
import csv
import random
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import terminal as p
from rings import IOTA, rq_sub, rq_mul, rq_add


def subtract(a,b):
    return [rq_sub(x,y) for x,y in zip(a,b)]


def lincomb(weights, vectors):
    out = [p.ZERO]*len(vectors[0])
    for weight,vector in zip(weights,vectors):
        out = p.add(out,p.scale(weight,vector))
    return out


def audit_forks(seed):
    rng = random.Random(seed)
    root,w,r = p.fixture(16,rng.getrandbits(256).to_bytes(32,"little"),rng)
    return fork_opening(root,w,r,rng)[0]


def fork_opening(root,w,r,rng,schedule=None):
    """Construct and verify a tree, optionally on challenges shared with another root."""
    lm, hm, target = p.operators(root)
    limit, shift = p.response_bound(root.m, 1)
    slack, witness, blind = fork_linear_opening(lm, hm, target, w, r, rng, limit, shift, schedule)
    witness[0] = rq_mul(slack, root.public_block)
    return slack, witness, blind


def fork_linear_opening(lm, hm, root_target, w, r, rng, limit, shift, schedule=None):
    """Build six accepting leaves, then recover an opening of the supplied linear system."""
    left,right = p.split(lm)
    h = len(w)//2
    u0,u2 = p.short(rng,len(r),3),p.short(rng,len(r),3)
    d0,d2 = p.opening(left,hm,w[h:],u0),p.opening(right,hm,w[:h],u2)
    def draw():
        return p.challenge(rng.getrandbits(256).to_bytes(32,"little"))
    if schedule is not None and (len(schedule) != 3 or len({row[0] for row in schedule}) != 3):
        raise ValueError("three distinct fold challenges required")
    xs,slacks,openings = [],[],[]
    while len(xs)<3:
        branch = len(xs)
        x = draw() if schedule is None else schedule[branch][0]
        if x in xs:
            continue
        xs.append(x)
        mat,target = p.fold_public(left,right,x,root_target,d0,d2)
        v = p.add(p.scale(x,w[:h]),w[h:]) + p.add(u0,p.scale(x,p.add(r,p.scale(x,u2))))
        if schedule is None:
            c0,c1 = draw(),draw()
            while c1==c0:
                c1 = draw()
        else:
            c0,c1=schedule[branch][1:]
            if c0==c1:
                raise ValueError("duplicate synchronized leaf challenge")
        while True:
            mask = p.short(rng,len(v),limit+shift)
            z0,z1 = [p.add(mask,p.scale(c,v)) for c in [c0,c1]]
            if all(abs(p.centered(a))<=limit for z in [z0,z1] for t in z for a in t):
                break
        first = p.opening(mat,hm,mask[:h],mask[h:])
        for c,z in [(c0,z0),(c1,z1)]:
            if p.opening(mat,hm,z[:h],z[h:]) != p.add(first,p.scale(c,target)):
                raise ValueError("fork equation")
        slacks.append(rq_sub(c0,c1))
        openings.append(subtract(z0,z1))
    squares = [rq_mul(x,x) for x in xs]
    coeff = [rq_sub(squares[(i+1)%3],squares[(i+2)%3]) for i in range(3)]
    weights = [rq_mul(t,rq_mul(slacks[(i+1)%3],slacks[(i+2)%3])) for i,t in enumerate(coeff)]
    det = p.ZERO
    for t,x in zip(coeff,xs):
        det = rq_add(det,rq_mul(t,x))
    slack = det
    for d in slacks:
        slack = rq_mul(slack,d)
    witness = lincomb(weights,[v[:h] for v in openings]) + lincomb([rq_mul(t,x) for t,x in zip(weights,xs)],[v[:h] for v in openings])
    blind = lincomb(weights,[v[h:] for v in openings])
    if p.opening(lm,hm,witness,blind) != p.scale(slack,root_target):
        raise ValueError("extracted root relation")
    # X^d+1 has exactly the two irreducible factors X^(d/2) +/- IOTA.
    mid = p.D//2
    for sign in (-1,1):
        if all((slack[j]+sign*IOTA*slack[j+mid]) % p.Q == 0 for j in range(mid)):
            raise ValueError("nonunit extracted multiplier")
    if sum(abs(p.centered(a)) for a in slack) > (2*p.T)**6:
        raise ValueError("extracted multiplier budget")
    if any(abs(p.centered(a)) > 48*p.T**5*limit for ring in witness+blind for a in ring):
        raise ValueError("extracted coefficient budget")
    return slack,witness,blind


def bench(out,repeats):
    fields = ["blocks","rounds","seed","proof_bytes","public_bytes","prover_ms","verifier_ms"]
    rows = []
    script = Path(__file__).with_name("terminal.py").resolve()
    with tempfile.TemporaryDirectory() as td:
        rootfile = Path(td)/"instance.bin"
        prooffile = Path(td)/"proof.bin"
        for m in (16,64,256,512):
            for seed in range(repeats):
                rng = random.Random(10000*m + seed)
                root,w,r = p.fixture(m,rng.getrandbits(256).to_bytes(32,"little"),rng)
                instance = root.encode()
                rootfile.write_bytes(instance)
                for rounds in (0,1,2):
                    prng = random.Random(20_000_000*m+100*seed+rounds)
                    tic = time.perf_counter_ns()
                    proof = p.prove(instance,w,r,rounds,prng)
                    pm = (time.perf_counter_ns()-tic)/1e6
                    prooffile.write_bytes(proof)
                    tic = time.perf_counter_ns()
                    subprocess.run([sys.executable,"-B",str(script),"verify",str(rootfile),str(prooffile),"--rounds",str(rounds)],
                                   check=True,stdout=subprocess.DEVNULL,cwd=td)
                    vm = (time.perf_counter_ns()-tic)/1e6
                    z,_ = p.response_bound(m,rounds)
                    n = p.D*((m>>rounds)+p.HIDING_WIDTH)
                    element_bytes = ((2*z).bit_length()+7)//8
                    predicted = 5+(2*rounds+1)*p.HEIGHT*p.WORD.size+n*element_bytes
                    if predicted != len(proof):
                        raise ValueError("wire model mismatch")
                    rows.append((m,rounds,seed,len(proof),len(instance),round(pm,3),round(vm,3)))
    with Path(out).open("w",newline="") as f:
        writer = csv.writer(f)
        writer.writerow(fields)
        writer.writerows(rows)
    for m in (16,64,256,512):
        for r in (0,1,2):
            sample = [row for row in rows if row[:2]==(m,r)]
            print(m,r,sample[0][3],round(statistics.median(t[-2] for t in sample),1),
                  round(statistics.median(t[-1] for t in sample),1))


if __name__ == "__main__":
    arg = argparse.ArgumentParser()
    arg.add_argument("--csv",default="measurements.csv")
    arg.add_argument("--repeats",type=int,default=5)
    args = arg.parse_args()
    for i in range(5):
        audit_forks(i)
    print("5 six-transcript fork trees verified")
    bench(args.csv,args.repeats)
