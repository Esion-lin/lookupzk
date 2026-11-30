"""A coefficient-packed two-block terminal with one public verifier entry point."""
import argparse
import hashlib
import random
import secrets
import struct
from dataclasses import dataclass
from pathlib import Path

from parameters import active
from rings import D, E, Q, eq_vec, rq_add, rq_mul, rq_sub

KAPPA, SALT, EVAL_SALT, FANIN = active.rank, active.salt, active.eval_salt, 4
T, CROSS_BOUND = active.weight, 3
BASE_BOUND = 3 * (FANIN * T + 2)
HEIGHT = KAPPA + E * (KAPPA + 1)
HIDING_WIDTH = SALT + E * EVAL_SALT
ZERO = (0,) * D
ONE = (1,) + (0,) * (D - 1)
class WideWords:
    def __init__(self, length):
        self.size = length * active.word_bytes

    def pack(self, *values):
        return b"".join(v.to_bytes(active.word_bytes, "little") for v in values)

    def unpack(self, data):
        width = active.word_bytes
        return tuple(int.from_bytes(data[j:j + width], "little") for j in range(0, self.size, width))


def codec(length):
    return struct.Struct("<" + "Q" * length) if active.word_bytes == 8 else WideWords(length)


WORD = codec(D)
POINT_WORD = codec(E)
VERSION = active.version


class Xof:
    """Domain-separated byte stream. A buffered counter keeps sampling linear."""
    def __init__(self, seed):
        self.seed, self.counter, self.buf, self.pos = seed, 0, b"", 0

    def word(self):
        if self.pos == len(self.buf):
            self.buf = hashlib.shake_256(self.seed + struct.pack("<Q", self.counter)).digest(8192)
            self.counter += 1
            self.pos = 0
        v = struct.unpack_from("<Q", self.buf, self.pos)[0]
        self.pos += 8
        return v

    def below(self, n):
        if n > (1 << 64):
            bits = n.bit_length()
            while True:
                v = ((self.word() << 64) | self.word()) & ((1 << bits) - 1)
                if v < n:
                    return v
        limit = (1 << 64) - ((1 << 64) % n)
        while True:
            v = self.word()
            if v < limit:
                return v % n


def challenge(state):
    stream = Xof(b"challenge/" + state)
    p = [0] * D
    positions = list(range(D))
    for _ in range(T):
        j = positions.pop(stream.below(len(positions)))
        p[j] = 1 if stream.below(2) else Q - 1
    return tuple(p)


def short(rng, size, bound):
    return [tuple(rng.randint(-bound, bound) % Q for _ in range(D)) for _ in range(size)]


def add(a, b):
    if len(a) != len(b):
        raise ValueError("vector shape mismatch")
    return [rq_add(x, y) for x, y in zip(a, b)]


def scale(x, a):
    return [rq_mul(x, v) for v in a]


def dot(row, vector):
    if len(row) != len(vector):
        raise ValueError("linear map shape mismatch")
    out = ZERO
    for a, b in zip(row, vector):
        if a != ZERO:
            out = rq_add(out, rq_mul(a, b))
    return out


def apply(matrix, v):
    return [dot(row, v) for row in matrix]


def pack(v):
    return b"".join(WORD.pack(*p) for p in v)


class Reader:
    def __init__(self, src):
        self.data, self.pos = src, 0

    def take(self, n):
        if self.pos + n > len(self.data):
            raise ValueError("truncated encoding")
        b = self.data[self.pos:self.pos+n]
        self.pos += n
        return b

    def rings(self, n):
        v = [WORD.unpack(self.take(WORD.size)) for _ in range(n)]
        if any(a >= Q for p in v for a in p):
            raise ValueError("noncanonical field coefficient")
        return v

    def end(self):
        if self.pos != len(self.data):
            raise ValueError("trailing data")


def public_keys(seed, m):
    s = Xof(b"public-key/" + seed)
    def rows(n, k):
        return [[tuple(s.below(Q) for _ in range(D)) for _ in range(k)] for _ in range(n)]
    return rows(KAPPA,m), rows(KAPPA,SALT), rows(KAPPA,EVAL_SALT), rows(FANIN+1,EVAL_SALT)


@dataclass
class Root:
    m: int
    seed: bytes
    point: tuple
    b: list
    public_block: tuple
    target: list

    def encode(self):
        coordinates = b"".join(POINT_WORD.pack(*r) for r in self.point)
        return VERSION + struct.pack("<H", self.m) + self.seed + coordinates + pack(self.b + [self.public_block] + self.target)

    @classmethod
    def decode(cls, data):
        r = Reader(data)
        if r.take(4) != VERSION:
            raise ValueError("root version")
        m = struct.unpack("<H", r.take(2))[0]
        if m < 2 or m > 4096 or m & (m-1):
            raise ValueError("invalid root width")
        seed = r.take(32)
        point = tuple(POINT_WORD.unpack(r.take(POINT_WORD.size)) for _ in range(m.bit_length()-1))
        if any(a >= Q for coord in point for a in coord):
            raise ValueError("noncanonical block point")
        root = cls(m, seed, point, r.rings(EVAL_SALT), r.rings(1)[0], r.rings(HEIGHT))
        r.end()
        return root


def operators(root, keys=None):
    a, bmat, a1, _ = keys or public_keys(root.seed,root.m)
    weights = eq_vec(root.point)
    lm = [row.copy() for row in a]
    hm = [row + [ZERO] * (HIDING_WIDTH - SALT) for row in bmat]
    for lane in range(E):
        for j, row in enumerate([*a1, root.b]):
            if j == KAPPA:
                lm.append([(w[lane],) + (0,) * (D-1) for w in weights])
            else:
                lm.append([ZERO]*root.m)
            hrow = [ZERO]*HIDING_WIDTH
            off = SALT + lane*EVAL_SALT
            hrow[off:off+EVAL_SALT] = row
            hm.append(hrow)
    if any(abs(centered(a)) > BASE_BOUND for a in root.public_block):
        raise ValueError("public block outside root bound")
    target = []
    for row, value in zip(lm,root.target):
        target.append(rq_sub(value,rq_mul(row[0],root.public_block)))
        row[0] = ZERO
    return lm, hm, target


def fixture(m, seed, rng, workload="projection"):
    """Construct a real folded root. Targets are assembled from individual commitments."""
    if m < 2 or m > 4096 or m & (m-1):
        raise ValueError("fixture width must be a power of two between 2 and 4096")
    keys = public_keys(seed,m)
    a,bmat,a1,slots = keys
    point = tuple(tuple(rng.randrange(Q) for _ in range(E)) for _ in range(m.bit_length()-1))
    if workload == "binary-dot":
        from workloads import binary_dot
        ws = [binary_dot(m,D,rng) for _ in range(FANIN)] + [short(rng,m,3)]
    elif workload == "projection":
        ws = [short(rng,m,3) for _ in slots]
        # Four incoming fixtures satisfy a constant-coefficient projection times
        # a cyclic shift. The incoming accumulator (last vector) is unconstrained.
        for i in range(FANIN):
            ws[i] = [(p[0], 0, *p[2:]) for p in ws[i]]
    else:
        raise ValueError("unknown fixture workload")
    rs = [short(rng,SALT,3) for _ in slots]
    r0 = short(rng,SALT,3)
    salts = short(rng,E*EVAL_SALT,3)
    rho = [challenge(hashlib.sha256(b"fixture-fold/"+rng.getrandbits(256).to_bytes(32,"little")).digest()) for _ in range(FANIN)] + [ONE]
    def combine(vectors):
        result = [ZERO]*len(vectors[0])
        for x, v in zip(rho,vectors):
            result = add(result,scale(x,v))
        return result
    c = add(apply(bmat,r0),combine([add(apply(a,w),apply(bmat,r)) for w,r in zip(ws,rs)]))
    weights = eq_vec(point)
    y = c.copy()
    for h in range(E):
        s = salts[h*EVAL_SALT:(h+1)*EVAL_SALT]
        row = [(g[h],)+(0,)*(D-1) for g in weights]
        tb = [[rq_add(dot(row,w),dot(b,s))] for w,b in zip(ws,slots)]
        y.extend(apply(a1,s) + combine(tb))
    folded_w = combine(ws)
    root = Root(m,seed,point,combine(slots),folded_w[0],y)
    folded_w[0] = ZERO
    return root, folded_w, add(combine(rs),r0) + salts


def initial(instance, rounds):
    return hashlib.sha256(b"ZSS/terminal/v1/" + bytes([rounds]) + instance).digest()


def advance(state, tag, raw):
    return hashlib.sha256(tag + state + raw).digest()


def split(lm):
    h = len(lm[0])//2
    return [r[:h] for r in lm], [r[h:] for r in lm]


def fold_public(left,right,x,y,d0,d2):
    new_matrix = [add(a,scale(x,b)) for a,b in zip(left,right)]
    new_target = add(d0,scale(x,add(y,scale(x,d2))))
    return new_matrix,new_target


def response_bound(m,rounds):
    if not 0 <= rounds <= m.bit_length()-1:
        raise ValueError("invalid round count")
    bw = br = BASE_BOUND
    for _ in range(rounds):
        bw *= 1+T
        br = T*br + (1+T*T)*CROSS_BOUND
    n = D*((m>>rounds) + HIDING_WIDTH)
    shift = T*max(bw,br)
    bound = 8*n*shift
    if bound + 2*shift >= Q//2:
        raise ValueError("response would wrap around q")
    return bound,shift


def centered(a):
    return a if a <= Q//2 else a-Q


def opening(lm,hm,w,r):
    return add(apply(lm,w),apply(hm,r))


def encode_response(v,bound):
    width = ((2*bound).bit_length()+7)//8
    return b"".join((centered(a)+bound).to_bytes(width,"little") for p in v for a in p)


def decode_response(r,n,bound):
    width = ((2*bound).bit_length()+7)//8
    out = []
    for _ in range(n):
        ring = []
        for _ in range(D):
            a = int.from_bytes(r.take(width),"little")
            if a > 2*bound:
                raise ValueError("response outside public bound")
            ring.append((a-bound)%Q)
        out.append(tuple(ring))
    return out


def prove(instance,w,r,rounds,rng):
    root = Root.decode(instance)
    bound,shift = response_bound(root.m,rounds)
    lm,hm,y = operators(root)
    state = initial(instance,rounds)
    if opening(lm,hm,w,r) != y or any(abs(centered(a)) > BASE_BOUND for p in w+r for a in p):
        raise ValueError("invalid input opening")
    pieces = [VERSION + bytes([rounds])]
    for _ in range(rounds):
        left,right = split(lm)
        h = len(w)//2
        u0,u2 = short(rng,HIDING_WIDTH,CROSS_BOUND),short(rng,HIDING_WIDTH,CROSS_BOUND)
        d0 = opening(left,hm,w[h:],u0)
        d2 = opening(right,hm,w[:h],u2)
        raw = pack(d0+d2)
        pieces.append(raw)
        state = advance(state,b"fold/",raw)
        x = challenge(state)
        lm,y = fold_public(left,right,x,y,d0,d2)
        w = add(scale(x,w[:h]),w[h:])
        r = add(u0,scale(x,add(r,scale(x,u2))))
    while True:
        mask = short(rng,len(w)+len(r),bound+shift)
        mask_y = opening(lm,hm,mask[:len(w)],mask[len(w):])
        raw = pack(mask_y)
        c = challenge(advance(state,b"open/",raw))
        z = add(mask,scale(c,w+r))
        if all(abs(centered(a))<=bound for p in z for a in p):
            pieces.extend([raw,encode_response(z,bound)])
            return b"".join(pieces)


def verify(instance, proof, expected_rounds):
    root = Root.decode(instance)
    rd = Reader(proof)
    if rd.take(4) != VERSION:
        raise ValueError("proof version")
    rounds = rd.take(1)[0]
    if rounds != expected_rounds:
        raise ValueError("unexpected terminal depth")
    bound,_ = response_bound(root.m,rounds)
    lm,hm,y = operators(root)
    state = initial(instance,rounds)
    for _ in range(rounds):
        d0,d2 = rd.rings(HEIGHT),rd.rings(HEIGHT)
        state = advance(state,b"fold/",pack(d0+d2))
        left,right = split(lm)
        lm,y = fold_public(left,right,challenge(state),y,d0,d2)
    mask_y = rd.rings(HEIGHT)
    c = challenge(advance(state,b"open/",pack(mask_y)))
    n = root.m>>rounds
    z = decode_response(rd,n+HIDING_WIDTH,bound)
    rd.end()
    if opening(lm,hm,z[:n],z[n:]) != add(mask_y,scale(c,y)):
        raise ValueError("terminal equation")
    return rounds


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command",required=True)
    pr = sub.add_parser("prove")
    pr.add_argument("instance",type=Path)
    pr.add_argument("proof",type=Path)
    pr.add_argument("--workload",choices=["projection","binary-dot"],default="projection")
    pr.add_argument("--blocks",type=int,default=64)
    pr.add_argument("--rounds",type=int,default=1)
    pr.add_argument("--test-seed",type=int,help="deterministic benchmarking only")
    vr = sub.add_parser("verify")
    vr.add_argument("instance",type=Path)
    vr.add_argument("proof",type=Path)
    vr.add_argument("--rounds",type=int,required=True,help="depth selected by the verifier")
    args = parser.parse_args()
    if args.command=="prove":
        rng = secrets.SystemRandom() if args.test_seed is None else random.Random(args.test_seed)
        root,w,r = fixture(args.blocks,rng.getrandbits(256).to_bytes(32,"little"),rng,args.workload)
        instance = root.encode()
        proof = prove(instance,w,r,args.rounds,rng)
        args.instance.write_bytes(instance)
        args.proof.write_bytes(proof)
        print(f"blocks={args.blocks} rounds={args.rounds} bytes={len(proof)}")
    else:
        try:
            proof = args.proof.read_bytes()
            rounds = verify(args.instance.read_bytes(),proof,args.rounds)
        except (ValueError,OSError) as exc:
            parser.exit(1,f"rejected: {exc}\n")
        print(f"verified rounds={rounds} bytes={len(proof)}")


if __name__=="__main__":
    main()
