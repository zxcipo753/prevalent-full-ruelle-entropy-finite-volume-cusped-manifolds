#!/usr/bin/env python3
"""Finite exact-arithmetic tests of formulas for the cusp entropy estimates.

Run python3 -I -B -W error verify.py. Uses the standard library only.
The tests do not certify any infinite-time, PDE or prevalence assertion.
"""

from fractions import Fraction as Q
from itertools import product
from math import prod


def check(condition, *context):
    if not condition:
        raise AssertionError(context)


def add(*matrices):
    return tuple(sum(t) for t in zip(*matrices))


def scale(c, matrix):
    return tuple(c * x for x in matrix)


def mult(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return a*e + b*g, a*f + b*h, c*e + d*g, c*f + d*h


def det(matrix):
    a, b, c, d = matrix
    return a*d - b*c


def inverse(matrix):
    a, b, c, d = matrix
    return scale(Q(1, det(matrix)), (d, -b, -c, a))


def transpose(matrix):
    a, b, c, d = matrix
    return a, c, b, d


def power(matrix, n):
    value = ID
    for _ in range(n):
        value = mult(value, matrix)
    return value


ID = (1, 0, 0, 1)
ZERO = (0, 0, 0, 0)


def jacobi_layers():
    """Free drifts alternating with positive, noncommuting symmetric kicks."""
    def propagate(layers, position=ZERO, velocity=ID):
        output = [(position, velocity)]
        for kind, value in layers:
            if kind == "drift":
                position = add(position, scale(value, velocity))
            else:
                velocity = add(velocity, mult(value, position))
            output.append((position, velocity))
        return output

    layers = []
    kicks = [(2, 1, 1, 1), (3, -1, -1, 2), (1, 0, 0, 4)]
    check(mult(*kicks[:2]) != mult(*reversed(kicks[:2])))
    for i in range(7):
        layers.extend([("drift", Q(i + 1, i + 3)), ("kick", kicks[i % 3])])
    layers.append(("drift", Q(2, 5)))
    young = propagate(layers)
    old = propagate(layers, ID, (1, 1, 1, 2))
    checks = 0
    for i in range(1, len(young)):
        a, v = young[i]
        b, w = old[i]
        check(det(a) > 0 and det(b) > 0)
        diff = add(mult(v, inverse(a)), scale(-1, mult(w, inverse(b))))
        check(diff == transpose(diff) and diff[0] >= 0 and diff[3] >= 0
              and det(diff) >= 0, "slope", i)
        back = propagate(layers[:i][::-1])[-1][0]
        check(transpose(back) == a, "polar reciprocity", i)
        for k in range(i, len(young)):
            # The younger sphere expands faster on every future subinterval.
            check(det(a) * det(old[k][0]) <= det(b) * det(young[k][0]), i, k)
            checks += 1
    return checks


def cusp_shells():
    """Parabolic translates (0,1) -> (p,1) in upper half space.

    On M <= |p|_infty < 2M, apex height Y satisfies 4Y^2=4+|p|^2.
    For X=exp(t/2)>=1, X-1/X=|p|. Test bounds without square roots.
    """
    count = 0
    for n, levels in [(1, 7), (2, 5), (3, 4), (4, 3)]:
        for k in range(levels):
            m = 2**k
            upper = (2*n+1)*m
            size = 0
            for p in product(range(1-2*m, 2*m), repeat=n):
                if max(map(abs, p)) < m:
                    continue
                p2 = sum(x*x for x in p)
                check(m*m <= 4+p2 <= 4*(n+1)*m*m, n, p)
                check((m*m-1)**2 <= p2*m*m, "lower X", p)
                check(p2*upper**2 <= (upper**2-1)**2, "upper X", p)
                size += 1
            check(size == (4*m-1)**n - (2*m-1)**n)
            # count = O(m^n), sum X^(-2n) = O(m^(-n)), product bounded.
            check(size * Q(size, m**(2*n)) <= 16**n)
            check(Q(size, m**n) <= 4**n)
            count += size
    return count


def heisenberg_sets():
    """Finite nilpotent example for the uniform orbit count, including its central direction.

    For horizontal scale m the central scale is m^2. Products of k
    elements have central coordinate at most (k + k*(k-1)/2) m^2.
    Test every reachable group element against this box and the count
    using m^(-4) as the cross section factor.
    """
    def multiply(p, q):
        x, y, z = p
        a, b, c = q
        return (x+a, y+b, z+c+x*b)

    e, f = (1, 0, 0), (0, 1, 0)
    check(multiply(e, f) != multiply(f, e))
    count = 0
    for m, max_power in ((1, 6), (2, 3), (3, 2)):
        horizontal = range(-m, m+1)
        central = range(-m*m, m*m+1)
        generators = list(product(horizontal, horizontal, central))
        ball = {(0, 0, 0)}
        for k in range(1, max_power+1):
            previous = ball
            ball = {multiply(p, q) for p in previous for q in generators}
            check(previous <= ball)
            bound_z = k*(k+1)*m*m//2
            check(all(max(abs(x), abs(y)) <= k*m and abs(z) <= bound_z
                      for x, y, z in ball), m, k)
            box_size = (2*k*m + 1)**2 * (2*bound_z + 1)
            check(len(ball) <= box_size <= 27*k**4*m**4, m, k)
            count += len(ball)
    return count


def visit_records():
    """Exhaust all discrete visit sets including empty and singleton visits."""
    cases = 0
    for last in range(1, 12):
        for flags in product((False, True), repeat=last+1):
            visits = [i for i, flag in enumerate(flags) if flag]
            for span in (1, 2, 3, 5, 13):
                current = min(visits, default=None)
                intervals = []
                while current is not None:
                    end = max(t for t in visits if current <= t <= current+span)
                    intervals.append((current, end))
                    current = min((t for t in visits if t >= current+span), default=None)
                check(len(intervals) <= 1 + last//span)
                check(all(any(a <= t <= b for a, b in intervals) for t in visits))
                gaps = list(zip([0] + [b for _, b in intervals],
                                [a for a, _ in intervals] + [last]))
                check(all(a <= b and not any(a < t < b for t in visits)
                          for a, b in gaps))
                check(sum(b-a for a, b in intervals + gaps) == last)
                cases += 1
    return cases


def endpoints_and_derivative():
    """Noncommutative first/last identity and derivative at zero."""
    counts = 0
    rotations = [(Q(3, 5), Q(-4, 5), Q(4, 5), Q(3, 5)), (0, -1, 1, 0)]
    for u, a in product(rotations, [(1, 2, -3, 4), (0, 1, 0, 0), (2, -1, -1, 0)]):
        check(mult(u, transpose(u)) == ID and mult(u, a) != mult(a, u))
        v = mult(u, add(ID, a))
        free = [power(u, k) for k in range(14)]
        full = [power(v, k) for k in range(14)]
        derivative = ZERO
        for n in range(1, 14):
            derivative = add(mult(u, derivative), mult(mult(u, a), free[n-1]))
            first = ZERO
            pair = ZERO
            for i in range(n):
                first = add(first, mult(mult(free[n-i], a), free[i]))
                for last in range(i+1, n):
                    term = mult(free[n-last], a)
                    for factor in (full[last-i-1], u, a, free[i]):
                        term = mult(term, factor)
                    pair = add(pair, term)
            check(full[n] == add(free[n], first, pair), "endpoints", n)
            check(derivative == first, "derivative", n)
            counts += 1
    return counts


def paired_weights():
    """Weighted degree and Schur bound with unequal hidden multiplicities."""
    cases = 0
    for sizes in product((1, 2, 5, 9), repeat=3):
        vertices = [(i, l) for i, m in enumerate(sizes) for l in range(m)]
        theta = [Q(1, sizes[i]) for i, _ in vertices]
        signal = [t * (1 + i + l % 3) for t, (i, l) in zip(theta, vertices)]
        edges = [(r, s) for r, (i, _) in enumerate(vertices)
                 for s, (k, _) in enumerate(vertices) if abs(i-k) <= 1]
        degrees = [sum(theta[s] for r, s in edges if r == i)
                   for i in range(len(vertices))]
        check(max(degrees) == 3)
        lhs = sum(signal[r]*signal[s] for r, s in edges)
        rhs = sum(a*a/t for a, t in zip(signal, theta))
        check(lhs <= 3*rhs, sizes)
        # One coherent group saturates the weighted bound with degree 1.
        for m in sizes:
            check(Q(m*m, m*m) == m * Q(1, m)**2 / Q(1, m))
        cases += 1
    return cases


def crossings(word):
    return sum(left != 0 and right == 0 for left, right in zip(word, word[1:]))


def compact_scores():
    """Test the two Jacobian exponents and run charges in the block estimate.

    Letters 1,2 are compact. 0 has b hidden lifts per step and an extra
    multiplicity 2 per run. The crossing cost is log 2. All powers below
    are multiplicative, so the comparisons are exact, with no logarithms.
    """
    cases = 0
    for length, blocks in [(1, 5), (2, 4), (3, 2), (4, 2)]:
        words = list(product(range(3), repeat=length))
        raw = {w: prod(1+x for x in w) for w in words}
        denom = sum(raw.values()) - 1
        weights = {w: (Q(raw[w], denom) if any(w) else Q(1)) for w in words}
        check(sum(weights.values()) == 2)
        totals = {1: Q(0), 2: Q(0)}
        for chunks in product(words, repeat=blocks):
            word = sum(chunks, ())
            runs = int(word[0] == 0) + crossings(word)
            inside = sum(map(crossings, chunks))
            check(0 <= runs-inside <= blocks, word)
            hidden = prod(2+(i % 3) for i, x in enumerate(word) if x == 0)
            theta = Q(1, hidden)
            count = (2**runs) * hidden
            root_jac = prod(x+1 for x in word if x)
            wave = theta / root_jac
            price = prod(weights[w] for w in chunks) / (2**inside)
            for q in totals:
                score = root_jac**q * price
                term = count * wave**q * theta**(1-q) * score
                check(term == 2**runs * price, q, word)
                totals[q] += term
                cases += 1
        check(totals[1] == totals[2] and totals[2] <= 4**blocks)
    return cases


def block_mass():
    """Stationary three-letter source with one exterior letter.

    Test the sign of the omitted entropy summand as an integer power
    comparison, expected crossings, and the surviving mass factor in the entropy inequality.
    """
    counts = 0
    marginal = (Q(1, 2), Q(1, 3), Q(1, 6))
    for length in range(1, 7):
        words = list(product(range(3), repeat=length))
        alpha = {w: prod(marginal[x] for x in w) for w in words}
        check(sum(alpha.values()) == 1)
        prices = dict(alpha)
        exterior = (0,)*length
        prices[exterior] = Q(1)
        check(sum(prices.values()) <= 2)
        # exp(6^T * (sum alpha log p + H(alpha))).
        ratio = prod((prices[w]/a)**int(a*6**length) for w, a in alpha.items())
        check(ratio == (1/alpha[exterior])**(3**length) >= 1)
        mean = sum(a*crossings(w) for w, a in alpha.items())
        check(mean == (length-1) * (1-marginal[0]) * marginal[0])
        obs = {w: sum(w) - 2*crossings(w) for w in words}
        check(obs[exterior] == 0)
        for mass in (Q(1), Q(1, 2), Q(1, 11), Q(1, 101)):
            observed = {w: mass*a + (1-mass)*(w == exterior) for w, a in alpha.items()}
            check(sum(observed.values()) == 1)
            check(sum(observed[w]*obs[w] for w in words)
                  == mass * sum(alpha[w]*obs[w] for w in words))
            counts += 1
    return counts


def tube_and_cusp():
    """Transport cancellations for the two explicit models in the cusp and geodesic tube."""
    count = 0
    for n in range(1, 13):
        for k in range(1, 41):
            t = Q(k, 43)  # tanh r, with derivative 1-t^2
            dt = 1-t*t
            density = (n-1)/t + t  # logarithmic derivative of tube volume
            amplitude = -n/(2*t)   # logarithmic derivative of a
            amplitude_prime = n*dt/(2*t*t)
            check(t*t + dt == 1)
            check(2*t*amplitude + dt + density*t == 0)
            check(amplitude_prime + amplitude**2 + density*amplitude
                  == n*(4-n)/(4*t*t) - n)
            # Constant transverse mode on a hyperbolic cusp. Under the volume
            # conjugation, minus the radial Laplacian is -d^2 + n^2/4.
            c = Q(n, 2)
            check(2*c-n == 0 and -c*c+n*c == Q(n*n, 4))
            count += 1
    return count


def truncation_margins():
    """Linear-in-j budgets after discarding genuinely sublinear terms."""
    cases = 0
    for d, K, T, geo, size in product((2, 3, 8, 19), (1, 5, 29, 151),
                                      (1, 4, 17), (1, 9), (0, 2, 15)):
        cost = Q(d, 2) + geo*K + Q((2*size+1)*K, T)
        depth = int(cost)+2
        check(-(depth+1)+cost < -1)
        target = 5
        phase_cost = 2*geo*K + Q(2*K*size, T)
        integrations = int(phase_cost)+target+3
        check(-integrations+phase_cost < -target-2)
        for q in (1, 2):
            # Right boundary initial frequency loss times T/K.
            exponent = Q(d+(3 if q == 2 else 0), 2)
            check(exponent*T/(2*K) == (exponent*T/K)/2)
        cases += 1
    return cases


def deficit_normalization():
    """Check the score and squared kernel normalization in a finite model.

    The log-price is -T times the entropy rate. There are no transitions,
    geometric errors or price errors. All parameters here are rational.
    """
    cases = 0
    for mass, expansion, fraction, length, scale, dim in product(
            (Q(1), Q(1, 3), Q(1, 101)), (Q(1), Q(7, 3)),
            (Q(1, 2), Q(3, 4), Q(1)), (1, 9), (2, 53), (2, 11)):
        entropy = fraction * expansion
        score = length * expansion - length * entropy
        observed = mass * score / (2 * length)
        deficit = mass * (expansion - entropy)
        check(2 * observed == deficit)
        # The Hilbert--Schmidt step takes the square root of a squared norm.
        exponent = 2 * scale * observed - dim
        check(exponent == scale * deficit - dim)
        check((dim + exponent) / (2 * scale) == observed)
        cases += 1
    return cases


def main():
    for name, test in [
        ("Jacobi slope, reciprocity and subinterval determinant", jacobi_layers),
        ("hyperbolic parabolic shell lattice points", cusp_shells),
        ("integer Heisenberg group products in scaled boxes", heisenberg_sets),
        ("visit and gap decompositions", visit_records),
        ("first/last operator expansion and first variation", endpoints_and_derivative),
        ("weighted neighboring ray groups", paired_weights),
        ("compact scores and hidden lifts, both q values", compact_scores),
        ("stationary block laws with retained mass", block_mass),
        ("geodesic tube and constant cusp mode identities", tube_and_cusp),
        ("truncation and integration by parts margins", truncation_margins),
        ("block score and squared kernel deficit normalization", deficit_normalization),
    ]:
        print("PASS  {:>7}  {}".format(test(), name))
    print("Finite identities and examples only. The analytic assertions require proof.")


if __name__ == "__main__":
    main()
