"""Three-view arithmetic source certificate for the binary inner-product workload."""
import argparse
import hashlib
import random
import secrets
import struct
from dataclasses import dataclass
from pathlib import Path

import terminal as p
from source_statement import DEG,F,MOD,Statement,fixture

TAG=b"ZSA1"
DIGEST=32


def digest(domain,*parts):
    h=hashlib.sha256(domain+b"\0")
    for part in parts:
        h.update(part)
    return h.digest()


def encode(v):
    if p.active.word_bytes==8:
        return struct.pack("<%dQ"%len(v),*v)
    return b"".join(t.to_bytes(p.active.word_bytes,"little") for t in v)


def read_vec(rd,n):
    raw=rd.take(n*p.active.word_bytes)
    vals=p.codec(n).unpack(raw)
    if any(x>=MOD for x in vals):
        raise ValueError("noncanonical source field element")
    return list(vals)


def stream(seed,label,n):
    gen=p.Xof(digest(b"source/random",label,seed))
    return [gen.below(MOD) for _ in range(n)]


def dimensions(rel):
    # One Boolean gate per incoming coefficient, one secret product per feature.
    bits=p.FANIN*rel.m*DEG
    return bits+p.FANIN*rel.items+4*(rel.n-bits)


@dataclass
class View:
    seed: bytes
    inp: list
    gates: list


class Arithmetic:
    def __init__(self,ids,seeds,count,boundary=None):
        self.ids=ids
        self.k=len(ids)
        self.zero=(0,)*self.k
        self.pads=[stream(t,b"gate",count) for t in seeds]
        self.log=[[] for _ in ids]
        self.boundary=boundary
        self.pos=0

    def minus(self,a,t):
        return tuple((v-t)%MOD if i==0 else v for v,i in zip(a,self.ids))

    def mul(self,a,b):
        k=self.pos
        self.pos+=1
        z=[]
        for i in range(self.k):
            j=(i+1)%self.k
            if self.k==2 and i==1:
                c=self.boundary[k]
            else:
                c=(a[i]*b[i]+a[i]*b[j]+a[j]*b[i]+self.pads[i][k]-self.pads[j][k])%MOD
            self.log[i].append(c)
            z.append(c)
        return tuple(z)


def circuit(statement,ids,seeds,inputs,boundary=None):
    rel=statement.relation
    gate_count=dimensions(rel)
    ops=Arithmetic(ids,seeds,gate_count,boundary)
    wires=list(zip(*inputs))
    out=[]
    size=rel.m*DEG
    for party in range(p.FANIN):
        w=wires[party*size:(party+1)*size]
        for v in w:
            out.append(ops.mul(v,ops.minus(v,1)))
        offset=DEG
        prev=[ops.zero]*rel.width
        for _ in range(rel.items):
            ab=ops.mul(w[offset],w[offset+1])
            width=rel.width
            carry=w[offset+2:offset+width+3]
            nxt=w[offset+width+3:offset+2*width+3]
            out.append(tuple((a-b)%MOD for a,b in zip(ab,carry[0])))
            out.append(carry[-1])
            for j in range(width):
                out.append(tuple((a+b-c-2*d)%MOD for a,b,c,d in zip(prev[j],carry[j],nxt[j],carry[j+1])))
            prev=nxt
            offset+=2*width+3
        for v,u in zip(prev,w[:rel.width]):
            out.append(tuple((a-b)%MOD for a,b in zip(v,u)))
        out.extend(w[rel.width:DEG])
        out.extend(w[offset:])
    for v in wires[p.FANIN*size:]:
        square=ops.mul(v,v)
        h=ops.mul(ops.minus(square,1),ops.minus(square,4))
        h=ops.mul(h,ops.minus(square,9))
        out.append(ops.mul(v,h))
    if ops.pos!=gate_count:
        raise ValueError("source gate count")
    results=[]
    public=[z for ring in statement.image for z in ring]
    for i,inp in enumerate(inputs):
        affine=[z for ring in rel.image(inp) for z in ring]
        if ids[i]==0:
            affine=[(a-b)%MOD for a,b in zip(affine,public)]
        results.append([v[i] for v in out]+affine)
    return ops.log,results


def view_hash(ctx,i,view):
    return digest(b"source/view",ctx,bytes([i]),view.seed,encode(view.inp),encode(view.gates))


def out_hash(ctx,i,values):
    return digest(b"source/output",ctx,bytes([i]),encode(values))


def context(statement,reps):
    if not 1<=reps<=4096:
        raise ValueError("source repetition policy")
    return digest(b"source/instance",struct.pack("<H",reps),statement.encode())


def round_context(base,k):
    return digest(b"source/repetition",base,struct.pack("<H",k))


def prepare(statement,wit,rng,ctx):
    seeds=[rng.getrandbits(256).to_bytes(32,"little") for _ in range(3)]
    x,y=[stream(seed,b"input",len(wit)) for seed in seeds[:2]]
    inputs=[x,y,[(w-a-b)%MOD for w,a,b in zip(wit,x,y)]]
    gates,outputs=circuit(statement,(0,1,2),seeds,inputs)
    # The identity includes every range, gate, and ordinary/evaluation row.
    if any((a+b+c)%MOD for a,b,c in zip(*outputs)):
        raise ValueError("source relation unsatisfied")
    views=[View(*v) for v in zip(seeds,inputs,gates)]
    header=b"".join(view_hash(ctx,i,views[i])+out_hash(ctx,i,outputs[i]) for i in range(3))
    return header,views


def respond(views,i):
    j=(i+1)%3
    extra=encode(views[2].inp) if 2 in (i,j) else b""
    return views[i].seed+views[j].seed+extra+encode(views[j].gates)


def replay(statement,ctx,head,i,rd):
    if i not in (0,1,2) or len(head)!=6*DIGEST:
        raise ValueError("source challenge or header")
    ids=(i,(i+1)%3)
    seeds=[rd.take(32),rd.take(32)]
    inputs=[read_vec(rd,statement.relation.n) if k==2 else stream(s,b"input",statement.relation.n)
            for k,s in zip(ids,seeds)]
    boundary=read_vec(rd,dimensions(statement.relation))
    gates,outputs=circuit(statement,ids,seeds,inputs,boundary)
    opened={}
    for k,s,v,g,o in zip(ids,seeds,inputs,gates,outputs):
        view=View(s,v,g)
        if head[64*k:64*k+64]!=view_hash(ctx,k,view)+out_hash(ctx,k,o):
            raise ValueError("source view or output commitment")
        opened[k]=view
    k=(i+2)%3
    missing=[(-a-b)%MOD for a,b in zip(*outputs)]
    if head[64*k+32:64*k+64]!=out_hash(ctx,k,missing):
        raise ValueError("source output equation")
    return opened


def challenges(base,headers,reps):
    gen=p.Xof(digest(b"source/challenge",base,headers))
    return [gen.below(3) for _ in range(reps)]


def prove(statement,wit,reps,rng):
    base=context(statement,reps)
    # Retain serialized alternatives. Large integer gate buffers can be freed
    # before committing the next repetition.
    headers=[]
    alternatives=[]
    for k in range(reps):
        header,views=prepare(statement,wit,rng,round_context(base,k))
        headers.append(header)
        alternatives.append([respond(views,i) for i in range(3)])
    header_bytes=b"".join(headers)
    choices=challenges(base,header_bytes,reps)
    return TAG+struct.pack("<H",reps)+header_bytes+b"".join(v[i] for v,i in zip(alternatives,choices))


def verify(statement,proof,reps):
    base=context(statement,reps)
    rd=p.Reader(proof)
    if rd.take(4)!=TAG or struct.unpack("<H",rd.take(2))[0]!=reps:
        raise ValueError("source profile or repetitions")
    headers=rd.take(192*reps)
    for k,i in enumerate(challenges(base,headers,reps)):
        replay(statement,round_context(base,k),headers[192*k:192*(k+1)],i,rd)
    rd.end()


def generate(out,blocks,reps,rounds,rng):
    stmt,wit=fixture(blocks,rng)
    rho=stmt.weights()
    root=stmt.relation.fold(stmt.image,rho).encode()
    w,r=stmt.relation.opening(wit,rho)
    term=p.prove(root,w,r,rounds,rng)
    source=prove(stmt,wit,reps,rng)
    out.mkdir(parents=True,exist_ok=True)
    for name,data in [("prefix.bin",stmt.encode()),("root.bin",root),("source.proof",source),("terminal.proof",term)]:
        (out/name).write_bytes(data)
    return len(source),len(term)


def verify_files(directory,reps,rounds):
    stmt=Statement.decode((directory/"prefix.bin").read_bytes())
    root=(directory/"root.bin").read_bytes()
    if stmt.relation.fold(stmt.image,stmt.weights()).encode()!=root:
        raise ValueError("root differs from public source aggregation")
    verify(stmt,(directory/"source.proof").read_bytes(),reps)
    p.verify(root,(directory/"terminal.proof").read_bytes(),rounds)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest="cmd",required=True)
    for name in ("prove","verify"):
        cmd=sub.add_parser(name)
        cmd.add_argument("directory",type=Path)
        cmd.add_argument("--repetitions",type=int,required=True)
        cmd.add_argument("--rounds",type=int,required=True)
        if name=="prove":
            cmd.add_argument("--blocks",type=int,default=4)
            cmd.add_argument("--test-seed",type=int)
    args=parser.parse_args()
    try:
        if args.cmd=="verify":
            verify_files(args.directory,args.repetitions,args.rounds)
            print("verified source, root derivation and terminal")
        else:
            rng=secrets.SystemRandom() if args.test_seed is None else random.Random(args.test_seed)
            a,b=generate(args.directory,args.blocks,args.repetitions,args.rounds,rng)
            print(f"source_bytes={a} terminal_bytes={b}")
    except (ValueError,OSError) as exc:
        parser.exit(1,f"rejected: {exc}\n")


if __name__=="__main__":
    main()
