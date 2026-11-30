"""Concrete Core-SVP MSIS (asymptotic BKZ) and MLWE (primal-uSVP + dual) estimator.

No third-party dependencies. Uses the standard asymptotic BKZ root Hermite factor
delta(beta) = ((pi * beta)^(1/beta) * beta / (2 * pi * e))^(1 / (2*(beta - 1)))
with classical Core-SVP cost 0.292 * beta and quantum Core-SVP cost 0.265 * beta.
Note: These are Core-SVP BKZ model estimates (primal-uSVP, dual, and asymptotic
MSIS), not a full Lattice Estimator hybrid-attack audit.
"""
import math
from parameters import REFERENCE, WIDE, SYNCHRONIZED, Profile
from depth import cost


# Certified 134-bit unsynchronized control prime: q' = 4 * 8796093022149 * (2^89 - 1) + 1
UNSYNC_CONTROL_COFACTOR = 8796093022149
UNSYNC_CONTROL_Q = 4 * UNSYNC_CONTROL_COFACTOR * ((1 << 89) - 1) + 1
UNSYNC_CONTROL = Profile(b"ZSU1", UNSYNC_CONTROL_Q, 256, 64, 27, 57, 62, 17)


def certify_pocklington_prime(q: int, exponent: int, cofactor: int, d: int):
    """Verify Lucas-Lehmer primality of 2^exponent-1, Pocklington primality of q,
    and ord_{2d}(q) = d/2 with q == 5 (mod 8) for the two-factor unit argument."""
    mersenne = (1 << exponent) - 1
    v = 4
    for _ in range(exponent - 2):
        v = (v * v - 2) % mersenne
    assert v == 0, "Lucas-Lehmer failed"
    assert q - 1 == 4 * cofactor * mersenne and mersenne * mersenne > q, "Pocklington shape failed"
    # Find a witness a >= 2 passing Pocklington's criterion
    witness = None
    for a in range(2, 100):
        if pow(a, q - 1, q) == 1 and math.gcd(pow(a, (q - 1) // mersenne, q) - 1, q) == 1:
            witness = a
            break
    assert witness is not None, "No Pocklington witness found"
    assert pow(q, d // 2, 2 * d) == 1 and pow(q, d // 4, 2 * d) != 1 and q % 8 == 5
    return witness


def delta_bkz(beta: int) -> float:
    return ((math.pi * beta) ** (1.0 / beta) * beta / (2.0 * math.pi * math.e)) ** (
        1.0 / (2.0 * (beta - 1.0))
    )


def msis_core_svp(n_rows: int, q: int, beta_l2: float):
    """Smallest BKZ blocksize beta where min(q, 2^(2*sqrt(n_rows*log2(q)*log2(delta)))) <= beta_l2."""
    if beta_l2 >= q:
        return 0, 0.0, 0.0
    log2_q = math.log2(q)
    log2_b = math.log2(beta_l2)
    target_log2_delta = (log2_b * log2_b) / (4.0 * n_rows * log2_q)
    for beta in range(50, 3000):
        if math.log2(delta_bkz(beta)) <= target_log2_delta:
            return beta, 0.292 * beta, 0.265 * beta
    return 3000, 0.292 * 3000, 0.265 * 3000


def mlwe_primal_core_svp(n_sec: int, q: int, sigma: float, m_samples: int):
    """Primal uSVP attack blocksize for HNF-MLWE with secret dim n_sec, m_samples, stddev sigma."""
    log2_q = math.log2(q)
    for beta in range(50, 2000):
        log2_d = math.log2(delta_bkz(beta))
        step = max(1, m_samples // 100)
        for m_opt in range(max(1, n_sec // 8), m_samples + 1, step):
            dim = n_sec + m_opt + 1
            lhs = math.log2(sigma) + 0.5 * math.log2(beta)
            rhs = (2.0 * beta - dim - 1.0) * log2_d + (m_opt / dim) * log2_q
            if lhs <= rhs:
                return beta, 0.292 * beta, 0.265 * beta
    return 2000, 0.292 * 2000, 0.265 * 2000


def mlwe_dual_core_svp(n_sec: int, q: int, sigma: float, m_samples: int):
    """Dual distinguishing attack blocksize (Albrecht / ADPS Core-SVP model)."""
    log2_q = math.log2(q)
    target_log2_v = log2_q + 0.5 * math.log2(math.log(2.0) / math.pi) - math.log2(sigma)
    for beta in range(50, 2000):
        log2_d = math.log2(delta_bkz(beta))
        step = max(1, m_samples // 100)
        for m_opt in range(max(1, n_sec // 8), m_samples + 1, step):
            dim = n_sec + m_opt
            log2_v = (dim - 1.0) * log2_d + (n_sec / dim) * log2_q
            if log2_v <= target_log2_v:
                return beta, 0.292 * beta, 0.265 * beta
    return 2000, 0.292 * 2000, 0.265 * 2000


def mlwe_min_core_svp(n_sec: int, q: int, sigma: float, m_samples: int):
    p = mlwe_primal_core_svp(n_sec, q, sigma, m_samples)
    du = mlwe_dual_core_svp(n_sec, q, sigma, m_samples)
    return (p if p[0] <= du[0] else du), p, du


def evaluate_profile(name: str, prof, blocks: int = 4096):
    sigma_s = 2.0  # Uniform on [-3, 3]
    b_honest = 3 * (4 * prof.weight + 2)
    bytes0, _, _, _ = cost(prof, blocks, 0, b_honest)
    bytes1, s1, e1, _ = cost(prof, blocks, 1, b_honest)

    kern_l2 = 2.0 * e1 * math.sqrt(prof.eval_salt * prof.d)
    honest_l2 = (e1 + s1 * b_honest) * math.sqrt((blocks + prof.salt) * prof.d)

    bk_k, c_k, q_k = msis_core_svp(prof.rank * prof.d, prof.q, kern_l2)
    bk_h, c_h, q_h = msis_core_svp(prof.rank * prof.d, prof.q, honest_l2)

    mo_min, mo_p, mo_d = mlwe_min_core_svp((prof.salt - prof.rank) * prof.d, prof.q, sigma_s, prof.rank * prof.d)
    me1_min, me1_p, me1_d = mlwe_min_core_svp((prof.eval_salt - prof.rank - 1) * prof.d, prof.q, sigma_s, (prof.rank + 1) * prof.d)
    me5_min, me5_p, me5_d = mlwe_min_core_svp((prof.eval_salt - prof.rank - 5) * prof.d, prof.q, sigma_s, (prof.rank + 5) * prof.d)

    k_size = math.comb(prof.d, prof.weight) * (2 ** prof.weight)
    root_err_bits = math.log2(k_size / 3.0)
    sync_err_bits = 0.5 * math.log2(k_size) - 1.0

    print(f"=== {name} (d={prof.d}, T={prof.weight}, kappa={prof.rank}, salt={prof.salt}, eval_salt={prof.eval_salt}, m={blocks}) ===")
    print(f"  log2(q)={math.log2(prof.q):.2f}, root_err=2^-{root_err_bits:.2f}, sync_err=2^-{sync_err_bits:.2f}")
    print(f"  bytes(R=0)={bytes0:,}, bytes(R=1)={bytes1:,}, saving={(bytes0 - bytes1) / bytes0 * 100:.2f}%")
    print(f"  log2(2E1)={math.log2(2*e1):.2f}, log2(kern_l2)={math.log2(kern_l2):.2f}, log2(honest_l2)={math.log2(honest_l2):.2f}")
    print(f"  MSIS(A1 kernel, l2):   BKZ-{bk_k:4d} | {c_k:5.1f}b (C) | {q_k:5.1f}b (Q)")
    print(f"  MSIS(J honest, l2):    BKZ-{bk_h:4d} | {c_h:5.1f}b (C) | {q_h:5.1f}b (Q)")
    print(f"  MLWE(B ord/cross):     min BKZ-{mo_min[0]:4d} ({mo_min[1]:5.1f}b C / {mo_min[2]:5.1f}b Q) [primal={mo_p[0]}, dual={mo_d[0]}]")
    print(f"  MLWE(A1,b* cross):     min BKZ-{me1_min[0]:4d} ({me1_min[1]:5.1f}b C / {me1_min[2]:5.1f}b Q) [primal={me1_p[0]}, dual={me1_d[0]}]")
    print(f"  MLWE(A1,b_1..5 batch): min BKZ-{me5_min[0]:4d} ({me5_min[1]:5.1f}b C / {me5_min[2]:5.1f}b Q) [primal={me5_p[0]}, dual={me5_d[0]}]")


def compare_certified_unsync_control():
    """Compare the certified Synchronized profile against the certified 134-bit Unsynchronized
    control profile (q' = 4 * 8796093022149 * (2^89 - 1) + 1, kappa=27, salt=57, eval_salt=62),
    including the masked interface prefix for cached commitment/block pairs."""
    w_sync = certify_pocklington_prime(SYNCHRONIZED.q, 89, 79, 256)
    w_ctrl = certify_pocklington_prime(UNSYNC_CONTROL.q, 89, UNSYNC_CONTROL_COFACTOR, 256)

    b_honest = 3 * (4 * SYNCHRONIZED.weight + 2)
    b1_sync, s1_s, e1_s, _ = cost(SYNCHRONIZED, 4096, 1, b_honest)
    b1_ctrl, s1_u, e1_u, _ = cost(UNSYNC_CONTROL, 4096, 1, b_honest)

    # Bind an extracted input opening to the same known source relation in both profiles.
    # Each source witness and ordinary salt in the workload has coefficient bound 3.
    def reference_binding(profile, s1, e1, extra_multiplier):
        bound = extra_multiplier * (2 * e1 + 2 * profile.weight * s1 * 3)
        euclidean = bound * math.sqrt((4096 + profile.salt) * profile.d)
        return euclidean, msis_core_svp(profile.rank * profile.d, profile.q, euclidean)

    sync_l2, (bk_s, c_s, q_s) = reference_binding(SYNCHRONIZED, s1_s, e1_s, 1)
    u_l2, (bk_u, c_u, q_u) = reference_binding(UNSYNC_CONTROL, s1_u, e1_u, s1_u)
    mo_u, _, _ = mlwe_min_core_svp((UNSYNC_CONTROL.salt - UNSYNC_CONTROL.rank) * 256, UNSYNC_CONTROL.q, 2.0, UNSYNC_CONTROL.rank * 256)
    me1_u, _, _ = mlwe_min_core_svp((UNSYNC_CONTROL.eval_salt - UNSYNC_CONTROL.rank - 1) * 256, UNSYNC_CONTROL.q, 2.0, (UNSYNC_CONTROL.rank + 1) * 256)
    me5_u, _, _ = mlwe_min_core_svp((UNSYNC_CONTROL.eval_salt - UNSYNC_CONTROL.rank - 5) * 256, UNSYNC_CONTROL.q, 2.0, (UNSYNC_CONTROL.rank + 5) * 256)

    # Single ordinary Ajtai commitment encoding: kappa * d * word_bytes
    com_sync = SYNCHRONIZED.rank * SYNCHRONIZED.d * SYNCHRONIZED.word_bytes
    com_ctrl = UNSYNC_CONTROL.rank * UNSYNC_CONTROL.d * UNSYNC_CONTROL.word_bytes

    # Masked interface: four inputs, one accumulator, eight extension lanes.
    fanin, ext_deg = 4, 8
    # C_0 (kappa rings) + t_{A,j} (e*kappa rings) + t_{B,i,j} (e*(f+1) rings)
    ring_sync = SYNCHRONIZED.d * SYNCHRONIZED.word_bytes
    ring_ctrl = UNSYNC_CONTROL.d * UNSYNC_CONTROL.word_bytes
    adapter_rings_sync = SYNCHRONIZED.rank + ext_deg * SYNCHRONIZED.rank + ext_deg * (fanin + 1)
    adapter_rings_ctrl = UNSYNC_CONTROL.rank + ext_deg * UNSYNC_CONTROL.rank + ext_deg * (fanin + 1)
    adapter_sync = adapter_rings_sync * ring_sync
    adapter_ctrl = adapter_rings_ctrl * ring_ctrl

    tot_sync = adapter_sync + b1_sync
    tot_ctrl = adapter_ctrl + b1_ctrl

    print("\n=== Certified Model Comparison: Synchronized vs. Unsynchronized Control (d=256, T=64, m=4096, R=1) ===")
    print(f"  Sync prime certified (Pocklington witness={w_sync}, ord_512=128): log2(q)={math.log2(SYNCHRONIZED.q):.2f} (13 B/coeff)")
    print(f"  Ctrl prime certified (Pocklington witness={w_ctrl}, ord_512=128): log2(q')={math.log2(UNSYNC_CONTROL.q):.2f} (17 B/coeff)")
    print(f"  Sync known-input MSIS(l2={math.log2(sync_l2):.2f}b): BKZ-{bk_s} | {c_s:.1f}b (C) | {q_s:.1f}b (Q)")
    print(f"  Ctrl known-input MSIS(l2={math.log2(u_l2):.2f}b): BKZ-{bk_u} | {c_u:.1f}b (C) | {q_u:.1f}b (Q)")
    print(f"  Ctrl MLWE (B / A1,b* / 5-slot): {mo_u[1]:.1f}b / {me1_u[1]:.1f}b / {me5_u[1]:.1f}b (C)")
    print(f"  Terminal bytes: Sync={b1_sync:,} B vs. Ctrl={b1_ctrl:,} B (Sync saves {(b1_ctrl - b1_sync)/b1_ctrl*100:.2f}%)")
    print(f"  Single Ajtai commitment C_i: Sync={com_sync:,} B vs. Ctrl={com_ctrl:,} B (ratio {com_ctrl/com_sync:.2f}x)")
    print(f"  Masked interface prefix (C_0, t_A, t_B): Sync={adapter_rings_sync} rings ({adapter_sync:,} B) vs. Ctrl={adapter_rings_ctrl} rings ({adapter_ctrl:,} B)")
    print(f"  Subtotal with cached input pairs: Sync={tot_sync:,} B vs. Ctrl={tot_ctrl:,} B (net saving {(tot_ctrl - tot_sync)/tot_ctrl*100:.2f}%)")
    cold_sync = tot_sync + (fanin + 1) * (com_sync + ring_sync)
    cold_ctrl = tot_ctrl + (fanin + 1) * (com_ctrl + ring_ctrl)
    print(f"  Subtotal including all five input pairs: Sync={cold_sync:,} B vs. Ctrl={cold_ctrl:,} B")



def main():
    evaluate_profile("REFERENCE", REFERENCE, blocks=512)
    evaluate_profile("WIDE", WIDE, blocks=4096)
    evaluate_profile("SYNCHRONIZED", SYNCHRONIZED, blocks=4096)
    compare_certified_unsync_control()


if __name__ == "__main__":
    main()
