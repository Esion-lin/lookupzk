"""Arithmetic and parameter certificates for the wide terminal. No third-party packages."""
import math
import random

import parameters
parameters.active = parameters.WIDE
import terminal as p


def main():
    # The Lucas-Lehmer test below uses the prime exponent 61.
    small = 2**61 - 1
    residue = 4
    for _ in range(61-2):
        residue = (residue**2-2) % small
    assert residue == 0
    # Pocklington, with known factor small of q-1 and witness 2.
    assert p.Q - 1 == 4*65559*small and small**2 > p.Q
    assert pow(2, p.Q-1, p.Q) == 1
    assert math.gcd(pow(2,(p.Q-1)//small,p.Q)-1,p.Q) == 1
    assert pow(p.Q,64,256) == 1 and pow(p.Q,32,256) != 1
    assert pow(p.Q,8,32) == 1 and pow(p.Q,4,32) != 1
    # Distinct ternary challenges have coefficient differences in [-2,2].
    assert max(u*u+v*v for u in range(-2,3) for v in range(-2,3)) < p.Q
    assert math.comb(p.D,p.T) * 2**p.T > 3*2**128
    rng = random.Random(35801)
    for _ in range(8):
        a,b = [tuple(rng.randrange(p.Q) for _ in range(p.D)) for j in range(2)]
        expected = [0]*p.D
        for i,u in enumerate(a):
            for j,v in enumerate(b):
                s=i+j
                expected[s%p.D] += (1 if s<p.D else -1)*u*v
        assert p.rq_mul(a,b) == tuple(v%p.Q for v in expected)
    for r in range(3):
        z,_ = p.response_bound(4096,r)
        S,E = 2*p.T,2*z
        for _ in range(r):
            E,S = 6*p.T**3*S**2*E,(2*p.T)**3*S**3
        assert (max(E,S*p.BASE_BOUND)<p.Q//2) == (r<2)
        print(f"depth={r} Z={z} multiplier_1norm={S} opening_bound={E}")
    print("prime, unit condition, challenge cardinality, ring products and bounds verified")


if __name__ == "__main__":
    main()
