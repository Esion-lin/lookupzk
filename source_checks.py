"""Independent source-extraction, parameter and composition regressions."""
import math
import random
import subprocess
import sys
import tempfile
from pathlib import Path

import terminal as p
import source_auth as a
from source_statement import F,fixture,inner
from evaluate import fork_opening,subtract
from depth import cost
from parameters import WIDE,SYNCHRONIZED
from workloads import check_binary_dot


def certified_profiles():
    # Lucas-Lehmer for prime exponents, then a Pocklington certificate for q.
    for profile,exponent,cofactor in [(WIDE,61,65559),(SYNCHRONIZED,89,79)]:
        z=2
        mersenne=2**exponent-1
        v=4
        for _ in range(exponent-2):
            v=(v*v-2)%mersenne
        q=profile.q
        assert v==0 and q-1==4*cofactor*mersenne and mersenne**2>q
        assert pow(z,q-1,q)==1 and math.gcd(pow(z,(q-1)//mersenne,q)-1,q)==1
        d,t=profile.d,profile.weight
        assert pow(q,d//2,2*d)==1 and pow(q,d//4,2*d)!=1 and q%8==5
        K=math.comb(d,t)*(2**t)
        _,S,E,_=cost(profile,4096,1,3*(4*t+2))
        assert 2*t*max(S,E)<q//2 and 2*S*E>q//2
        if profile==SYNCHRONIZED:
            assert K>4*2**256
        print(f"d={d} synchronized error exponent={math.log2(K)/2-1:.3f} "
              f"log2 input bound={math.log2(2*E):.3f} log2 evaluation salt bound={math.log2(2*t*E):.3f}")


def paired_tree():
    rng=random.Random(6174)
    stmt,wit=fixture(4,rng)
    rel=stmt.relation
    def draw():
        return p.challenge(rng.getrandbits(256).to_bytes(32,"little"))
    schedule=[]
    while len(schedule)<3:
        x,c0,c1=draw(),draw(),draw()
        if c0!=c1 and x not in [b[0] for b in schedule]:
            schedule.append((x,c0,c1))
    weights=stmt.weights()
    idx=2
    a0=weights[idx]
    root=rel.fold(stmt.image,weights)
    base=fork_opening(root,*rel.opening(wit,weights),rng,schedule)
    while weights[idx]==a0:
        weights[idx]=draw()
    root=rel.fold(stmt.image,weights)
    scaled,w,blind=fork_opening(root,*rel.opening(wit,weights),rng,schedule)
    assert scaled==base[0]
    dlt=p.rq_sub(weights[idx],a0)
    alpha=p.rq_mul(scaled,dlt)
    w=subtract(w,base[1])
    r=subtract(blind[:p.SALT],base[2][:p.SALT])
    assert blind[p.SALT:]==base[2][p.SALT:]
    A,B,A1,slots=rel.keys
    pos=idx*(p.KAPPA+1)
    assert p.opening(A,B,w,r)==p.scale(alpha,stmt.image[pos:pos+p.KAPPA])
    assert w[0]==p.rq_mul(alpha,stmt.image[pos+p.KAPPA])
    source_w, source_r, _, _, _ = rel.split(wit)
    assert w + r == p.scale(alpha, source_w[idx] + source_r[idx])
    pos=F*(p.KAPPA+1)+p.KAPPA
    for lane,weights in enumerate(rel.weights):
        off=p.SALT+lane*p.EVAL_SALT
        salt=p.scale(dlt,blind[off:off+p.EVAL_SALT])
        start=pos+lane*(p.KAPPA+F)
        assert p.apply(A1,salt)==p.scale(alpha,stmt.image[start:start+p.KAPPA])
        ev=tuple(sum(g*z[j] for g,z in zip(weights,w))%p.Q for j in range(p.D))
        assert p.rq_add(ev,inner(slots[idx],salt))==p.rq_mul(alpha,stmt.image[start+p.KAPPA+idx])


def exact_tree():
    rng=random.Random(5740)
    stmt,w=fixture(4,rng)
    ctx=a.round_context(a.context(stmt,1),0)
    head,views=a.prepare(stmt,w,rng,ctx)
    collected={}
    for i in range(3):
        rd=p.Reader(a.respond(views,i))
        opened=a.replay(stmt,ctx,head,i,rd)
        rd.end()
        for key,value in opened.items():
            assert key not in collected or collected[key]==value
            collected[key]=value
    source=[sum(v)%p.Q for v in zip(*(collected[j].inp for j in range(3)))]
    rel=stmt.relation
    assert source==w and rel.image(source)==stmt.image
    width=rel.m*p.D
    for i in range(p.FANIN):
        check_binary_dot(source[width*i:width*(i+1)],p.D,rel.width,rel.items)
    assert all(abs(p.centered(x))<=3 for x in source[p.FANIN*width:])
    # Each affine coordinate is an authenticated target, including the prior accumulator.
    for i in [0,p.KAPPA,F*(p.KAPPA+1),F*(p.KAPPA+1)+p.KAPPA,p.KAPPA+F*(p.KAPPA+1)+p.KAPPA,len(stmt.image)-1]:
        saved=stmt.image[i]
        stmt.image[i]=p.rq_add(saved,p.ONE)
        try:
            a.prepare(stmt,w,rng,ctx)
        except ValueError:
            pass
        else:
            raise AssertionError("altered source target")
        finally:
            stmt.image[i]=saved


def independent_replay():
    rng=random.Random(386)
    verifier=Path(a.__file__).resolve()
    with tempfile.TemporaryDirectory() as tmp:
        folder=Path(tmp)
        a.generate(folder,4,3,1,rng)
        def check(ok,reps=3):
            result=subprocess.run([sys.executable,"-B",str(verifier),"verify",tmp,"--rounds","1","--repetitions",str(reps)],
                                  cwd=tmp,capture_output=True)
            assert (result.returncode==0)==ok
        check(True)
        check(False,1)
        for name in ["root.bin","source.proof","terminal.proof","prefix.bin"]:
            path=folder/name
            data=path.read_bytes()
            path.write_bytes(data[:-1]+bytes([data[-1]^1]))
            check(False)
            path.write_bytes(data)
        # Mutating the prior target leaves the algebraic fold itself unchanged for fixed
        # weights. Rebind the nonce-derived weights and root; the source proof still fails.
        stmt=a.Statement.decode((folder/"prefix.bin").read_bytes())
        stmt.image[-1]=p.rq_add(stmt.image[-1],p.ONE)
        (folder/"prefix.bin").write_bytes(stmt.encode())
        (folder/"root.bin").write_bytes(stmt.relation.fold(stmt.image,stmt.weights()).encode())
        check(False)


if __name__=="__main__":
    certified_profiles()
    paired_tree()
    exact_tree()
    independent_replay()
    print("12-response synchronized tree, three-view reconstruction and independent replay passed")
