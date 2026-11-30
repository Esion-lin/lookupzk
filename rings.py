"""Coefficient arithmetic reused from the ZK-SuperSymphony research prototype."""

from parameters import active

Q = active.q
D = active.d
E = 8
IOTA = next(pow(g, (Q-1)//4, Q) for g in range(2, 100) if pow(g, (Q-1)//2, Q) == Q-1)

def k_zero():
    return (0, 0, 0, 0, 0, 0, 0, 0)


def k_one():
    return (1, 0, 0, 0, 0, 0, 0, 0)


def k_from_fq(x: int):
    return (x % Q, 0, 0, 0, 0, 0, 0, 0)


def k_add(a, b):
    return tuple((a[i] + b[i]) % Q for i in range(8))


def k_sub(a, b):
    return tuple((a[i] - b[i]) % Q for i in range(8))


def k_scale_fq(s: int, a):
    s %= Q
    return tuple((s * a[i]) % Q for i in range(8))


def k_mul(a, b):
    """Multiply in K = F_q[u] / (u^8 - IOTA)."""
    res = [0] * 8
    for i in range(8):
        ai = a[i]
        if ai == 0:
            continue
        for j in range(8):
            bj = b[j]
            if bj == 0:
                continue
            s = i + j
            if s < 8:
                res[s] = (res[s] + ai * bj) % Q
            else:
                res[s - 8] = (res[s - 8] + ai * bj % Q * IOTA) % Q
    return tuple(res)


def rq_mul(a, b):
    res = [0] * D
    for i in range(D):
        ai = a[i]
        if ai == 0:
            continue
        for j in range(D):
            bj = b[j]
            if bj == 0:
                continue
            s = i + j
            if s < D:
                res[s] = (res[s] + ai * bj) % Q
            else:
                res[s - D] = (res[s - D] - ai * bj) % Q
    return tuple(res)


def rq_mul_packed(a, b):
    """Exact Kronecker substitution for nonnegative coefficients, then X^d = -1."""
    if a == _ZERO or b == _ZERO:
        return _ZERO
    if not any(a[1:]):
        return tuple(a[0] * v % Q for v in b)
    if not any(b[1:]):
        return tuple(b[0] * v % Q for v in a)
    left = int.from_bytes(b"".join(v.to_bytes(_SLOT, "little") for v in a), "little")
    right = int.from_bytes(b"".join(v.to_bytes(_SLOT, "little") for v in b), "little")
    raw = (left * right).to_bytes(2 * D * _SLOT, "little")
    coeff = [int.from_bytes(raw[j:j + _SLOT], "little") for j in range(0, len(raw), _SLOT)]
    return tuple((coeff[j] - coeff[j + D]) % Q for j in range(D))


_ZERO = (0,) * D
_SLOT = ((D * (Q - 1) ** 2).bit_length() + 7) // 8
if D >= 128:
    rq_mul = rq_mul_packed


def rq_add(a, b):
    return tuple((a[i] + b[i]) % Q for i in range(D))


def rq_sub(a, b):
    return tuple((a[i] - b[i]) % Q for i in range(D))


def eq_vec(r_coords):
    """Return length-2^len(r) vector of eq(r, bits(k)) in K."""
    vec = [k_one()]
    for r in r_coords:
        one_minus_r = k_sub(k_one(), r)
        nxt = []
        for v in vec:
            nxt.append(k_mul(v, one_minus_r))
            nxt.append(k_mul(v, r))
        vec = nxt
    return vec


