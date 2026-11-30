"""Exact binary-dot source relation and its deterministic projection to a terminal root."""
import hashlib
import struct
from dataclasses import dataclass

import terminal as p
from rings import rq_add, rq_mul_packed
from workloads import binary_dot, binary_shape

F = p.FANIN + 1
LANES = p.E
DEG = p.D
MOD = p.Q


def unpack_chunks(values, width):
    return [values[i:i+width] for i in range(0,len(values),width)]


def inner(row, vals):
    out = [0]*DEG
    for a,b in zip(row,vals):
        v = rq_mul_packed(a,b)
        for i in range(DEG):
            out[i] += v[i]
    return tuple(v % MOD for v in out)


class Relation:
    def __init__(self,m,seed,point,old_point,old_row):
        self.m,self.seed,self.point = m,seed,point
        self.keys = p.public_keys(seed,m)
        self.weights = list(zip(*p.eq_vec(point)))
        self.old_point,self.old_row=old_point,old_row
        self.old_weights=list(zip(*p.eq_vec(old_point)))
        self.n = DEG*(F*(m+p.SALT)+p.SALT+2*LANES*p.EVAL_SALT)
        self.h = F*(p.KAPPA+1)+p.KAPPA+LANES*(2*p.KAPPA+F+1)
        self.width,self.items = binary_shape(m,DEG)

    def split(self,v):
        if len(v)!=self.n:
            raise ValueError("source witness shape")
        ring = [tuple(z) for z in unpack_chunks(v,DEG)]
        k = F*self.m
        j = k+F*p.SALT
        return (unpack_chunks(ring[:k],self.m),unpack_chunks(ring[k:j],p.SALT),
                ring[j:j+p.SALT],unpack_chunks(ring[j+p.SALT:j+p.SALT+LANES*p.EVAL_SALT],p.EVAL_SALT),
                unpack_chunks(ring[j+p.SALT+LANES*p.EVAL_SALT:],p.EVAL_SALT))

    def image(self,v):
        ws,rs,r0,ss,prior = self.split(v)
        A,B,A1,bs = self.keys
        out=[]
        for w,r in zip(ws,rs):
            out.extend(rq_add(inner(a,w),inner(b,r)) for a,b in zip(A,B))
            out.append(w[0])
        out.extend(inner(b,r0) for b in B)
        for weights,s in zip(self.weights,ss):
            out.extend(inner(a,s) for a in A1)
            for w,b in zip(ws,bs):
                ev=tuple(sum(g*z[j] for g,z in zip(weights,w))%MOD for j in range(DEG))
                out.append(rq_add(ev,inner(b,s)))
        for weights,s in zip(self.old_weights,prior):
            out.extend(inner(a,s) for a in A1)
            ev=tuple(sum(g*z[j] for g,z in zip(weights,ws[-1]))%MOD for j in range(DEG))
            out.append(rq_add(ev,inner(self.old_row,s)))
        return out

    def fold(self,image,rho):
        def combine(parts):
            return [inner(rho,list(col)) for col in zip(*parts)]
        prefix=F*(p.KAPPA+1)
        rows=unpack_chunks(image[:prefix],p.KAPPA+1)
        values=combine(rows)
        offset=prefix+p.KAPPA
        target=p.add(values[:p.KAPPA],image[prefix:offset])
        for row in unpack_chunks(image[offset:offset+LANES*(p.KAPPA+F)],p.KAPPA+F):
            target.extend(row[:p.KAPPA]+[inner(rho,row[p.KAPPA:])])
        return p.Root(self.m,self.seed,self.point,combine(self.keys[3]),values[-1],target)

    def opening(self,v,rho):
        ws,rs,r0,ss,_=self.split(v)
        folded=[inner(rho,list(col)) for col in zip(*ws)]
        folded[0]=p.ZERO
        blind=p.add([inner(rho,list(col)) for col in zip(*rs)],r0)
        return folded,blind+[z for s in ss for z in s]


@dataclass
class Statement:
    relation: Relation
    image: list
    nonce: bytes

    def encode(self):
        r=self.relation
        return (b"ZSAB"+p.VERSION+struct.pack("<H",r.m)+r.seed+
                b"".join(p.POINT_WORD.pack(*v) for v in r.point+r.old_point)+p.pack(r.old_row+self.image)+self.nonce)

    @classmethod
    def decode(cls,data):
        rd=p.Reader(data)
        if rd.take(8)!=b"ZSAB"+p.VERSION:
            raise ValueError("source profile or workload")
        m=struct.unpack("<H",rd.take(2))[0]
        if not 2<=m<=4096 or m&(m-1):
            raise ValueError("source dimensions")
        seed=rd.take(32)
        pt=tuple(p.POINT_WORD.unpack(rd.take(p.POINT_WORD.size)) for _ in range(2*(m.bit_length()-1)))
        if any(z>=MOD for v in pt for z in v):
            raise ValueError("source point encoding")
        count=F*(p.KAPPA+1)+p.KAPPA+LANES*(2*p.KAPPA+F+1)
        old_row=rd.rings(p.EVAL_SALT)
        im=rd.rings(count)
        nonce=rd.take(32)
        rd.end()
        ell=m.bit_length()-1
        return cls(Relation(m,seed,pt[:ell],pt[ell:],old_row),im,nonce)

    def weights(self):
        prefix=hashlib.sha256(b"source/fold/v1"+self.encode()).digest()
        return [p.challenge(prefix+bytes([i])) for i in range(p.FANIN)]+[p.ONE]


def fixture(m,rng):
    seed=rng.getrandbits(256).to_bytes(32,"little")
    point=tuple(tuple(rng.randrange(MOD) for _ in range(LANES)) for _ in range(m.bit_length()-1))
    prior_point=tuple(tuple(rng.randrange(MOD) for _ in range(LANES)) for _ in range(m.bit_length()-1))
    prior_row=[tuple(rng.randrange(MOD) for _ in range(DEG)) for _ in range(p.EVAL_SALT)]
    r=Relation(m,seed,point,prior_point,prior_row)
    blocks=[z for _ in range(p.FANIN) for z in binary_dot(m,DEG,rng)]
    blocks+=p.short(rng,m+F*p.SALT+p.SALT+2*LANES*p.EVAL_SALT,3)
    v=[a for z in blocks for a in z]
    return Statement(r,r.image(v),rng.getrandbits(256).to_bytes(32,"little")),v
