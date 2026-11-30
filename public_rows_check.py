"""Check the public-row audit on synthetic reduced LatticeFold+ linear statements."""
import argparse
import random

import parameters


def draw(rng):
    import terminal as p
    return p.challenge(rng.getrandbits(256).to_bytes(32, "little"))


def tensor(point):
    import terminal as p
    from rings import rq_mul, rq_sub
    weights = [p.ONE]
    for r in point:
        weights = [rq_mul(a, b) for a in weights for b in (rq_sub(p.ONE, r), r)]
    return weights


def multilinear_value(values, point):
    """Evaluate by interpolation; independent of the tensor-based verifier rows."""
    from rings import rq_add, rq_mul, rq_sub
    for r in point:
        half = len(values) // 2
        values = [rq_add(a, rq_mul(r, rq_sub(b, a)))
                  for a, b in zip(values[:half], values[half:])]
    return values[0]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--profile", choices=["reference", "synchronized"], default="reference")
    args = parser.parse_args()
    # The shared arithmetic modules bind the selected profile when first imported.
    parameters.active = {"reference": parameters.REFERENCE, "synchronized": parameters.SYNCHRONIZED}[args.profile]
    import terminal as p
    from evaluate import fork_linear_opening, lincomb, subtract
    from rings import rq_mul, rq_sub

    rng = random.Random(5072)
    m, sources, source_bound = 8, 5, 3
    A, _, _, _ = p.public_keys(rng.randbytes(32), m)
    matrices = [p.short(rng, m * m, 2) for _ in range(2)]
    matrices = [[flat[i:i + m] for i in range(0, len(flat), m)] for flat in matrices]
    points = [[draw(rng) for _ in range(m.bit_length() - 1)] for _ in range(2)]
    rows = A + [lincomb(tensor(point), matrix) for matrix in matrices for point in points]
    witnesses = [p.short(rng, m, source_bound) for _ in range(sources)]
    targets = [p.apply(A, w) + [multilinear_value(p.apply(matrix, w), point)
                               for matrix in matrices for point in points] for w in witnesses]
    assert all(p.apply(rows, w) == target for w, target in zip(witnesses, targets))

    shift = p.T * (1 + p.T) * (1 + (sources - 1) * p.T) * source_bound
    limit = 8 * p.D * (m // 2) * shift
    assert limit + 2 * shift < p.Q // 2
    weights = [draw(rng) for _ in witnesses[:-1]] + [p.ONE]
    schedule = []
    while len(schedule) < 3:
        x, a, b = draw(rng), draw(rng), draw(rng)
        if x not in [branch[0] for branch in schedule] and a != b:
            schedule.append((x, a, b))

    def extract(outer):
        return fork_linear_opening(rows, [[] for _ in rows], lincomb(outer, targets),
                                   lincomb(outer, witnesses), [], rng, limit, shift, schedule)

    sigma, first, _ = extract(weights)
    for i in range(sources - 1):
        other = list(weights)
        while other[i] == weights[i]:
            other[i] = draw(rng)
        second_sigma, second, _ = extract(other)
        assert sigma == second_sigma
        alpha = rq_mul(sigma, rq_sub(other[i], weights[i]))
        recovered = subtract(second, first)
        assert p.apply(rows, recovered) == p.scale(alpha, targets[i])
        assert sum(abs(p.centered(c)) for c in alpha) <= (2 * p.T) ** 7
        assert max(abs(p.centered(c)) for ring in recovered for c in ring) <= 2 * 48 * p.T ** 5 * limit
    print(f"Degree {p.D}: verified 4 chosen slots, 2 matrices and both ring points against synchronized fork trees.")


if __name__ == "__main__":
    main()
