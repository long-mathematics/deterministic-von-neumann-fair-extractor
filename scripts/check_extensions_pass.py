#!/usr/bin/env python3
"""Exact finite checks for notes/extensions-grouped-pass.md.

This checks integer type counts, not random simulations. The note contains
the all-parameter arguments. No third-party package is required.
"""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import comb, gcd
import json


def compositions(n, d):
    if d == 1:
        yield (n,)
    else:
        for k in range(n + 1):
            for rest in compositions(n - k, d - 1):
                yield (k,) + rest


def multinomial(ns):
    answer = 1
    remaining = sum(ns)
    for n in ns:
        answer *= comb(remaining, n)
        remaining -= n
    return answer


def extend_counts(counts, extra, d):
    out = defaultdict(int)
    suffixes = [(ns, multinomial(ns)) for ns in compositions(extra, d)]
    for ns, count in counts.items():
        if count:
            for tail, ways in suffixes:
                out[tuple(x + y for x, y in zip(ns, tail))] += count * ways
    return dict(out)


def constant_descendant_capacity(ns, prefix):
    """Words of type ns beginning with prefix identical symbols."""
    total = 0
    for i, n in enumerate(ns):
        if n >= prefix:
            tail = list(ns)
            tail[i] -= prefix
            total += multinomial(tail)
    return total


def check_generic(d, m, stages):
    n = max(1, (m - 2 + d - 2) // (d - 1))
    active = {ns: multinomial(ns) for ns in compositions(n, d)}
    total_types = 0
    for _ in range(stages):
        h = d * n + 1
        padded = extend_counts(active, h - n, d)
        residual = {}
        for ns in compositions(h, d):
            full = multinomial(ns)
            residue = full % m
            cap = constant_descendant_capacity(ns, n)
            assert cap >= residue
            assert padded.get(ns, 0) >= cap
            assert (padded.get(ns, 0) - residue) % m == 0
            assert padded.get(ns, 0) - residue >= 0
            if max(ns) != h:
                assert cap >= m - 1
            if residue:
                residual[ns] = residue
            total_types += 1
        active = residual
        n = h
    return {"alphabet": d, "outputs": m, "stages": stages,
            "last_horizon": n, "types_checked": total_types}


def prime_power_counts(d, prime, exponent, scale):
    small = prime ** (exponent - 1)
    block = prime ** scale
    return {
        tuple(block * x for x in ns): multinomial(ns)
        for ns in compositions(small, d)
    }


def check_prime_power(d, prime, exponent, stages):
    m = prime ** exponent
    small = prime ** (exponent - 1)
    active = prime_power_counts(d, prime, exponent, 0)
    previous = small
    total_types = 0
    for scale in range(1, stages + 1):
        h = small * prime ** scale
        padded = extend_counts(active, h - previous, d)
        residual = prime_power_counts(d, prime, exponent, scale)
        for ns in compositions(h, d):
            full = multinomial(ns)
            remainder = residual.get(ns, 0)
            assert (full - remainder) % m == 0
            assert padded.get(ns, 0) >= remainder
            assert (padded.get(ns, 0) - remainder) % m == 0
            total_types += 1
        active = residual
        previous = h
    return {"alphabet": d, "outputs": m, "prime": prime,
            "exponent": exponent, "stages": stages,
            "last_horizon": h, "types_checked": total_types}


def block_content(n, multiplier):
    """Content of p^n+(1-p)^n-p^(kn)-(1-p)^(kn)."""
    stop = multiplier * n
    coeffs = [0] * (stop + 1)
    coeffs[n] += 1
    coeffs[stop] -= 1
    for k in range(n + 1):
        coeffs[k] += (-1) ** k * comb(n, k)
    for k in range(stop + 1):
        coeffs[k] -= (-1) ** k * comb(stop, k)
    content = 0
    for c in coeffs:
        content = gcd(content, c)
    assert content == 2
    assert coeffs[-1] == -2
    return {"start": n, "stop": stop, "content": content}


def explicit_binary_tree(m, stages=2):
    """Realize the generic construction as a finite prefix tree.

    Decisions at each stage have exactly equal per-weight output counts;
    retained words really descend from constant prefixes and from the
    previous active set. The small instances exercise actual word choices.
    """
    n = max(1, m - 2)
    active = set(product((0, 1), repeat=n))
    stopped = []
    for _ in range(stages):
        h = 2 * n + 1
        tails = list(product((0, 1), repeat=h - n))
        groups = defaultdict(list)
        for prefix in sorted(active):
            for tail in tails:
                word = prefix + tail
                groups[sum(word)].append(word)
        next_active = set()
        label_counts = {}
        for weight, words in groups.items():
            words.sort()
            residue = comb(h, weight) % m
            candidates = [w for w in words
                          if len(set(w[:n])) == 1]
            assert len(candidates) >= residue
            retained = set(candidates[:residue])
            next_active.update(retained)
            terminal = [w for w in words if w not in retained]
            assert len(terminal) % m == 0
            per_output = len(terminal) // m
            label_counts[weight] = [per_output] * m
            for output in range(m):
                for word in terminal[output * per_output:
                                     (output + 1) * per_output]:
                    stopped.append((word, output))
        for word in next_active:
            assert len(set(word[:n])) == 1
        assert (0,) * h in next_active and (1,) * h in next_active
        active = next_active
        n = h
    # Check the exact finite stopped probabilities at several rational biases.
    for p in [Fraction(1, 7), Fraction(1, 2), Fraction(5, 7)]:
        masses = [Fraction(0)] * m
        for word, output in stopped:
            ones = sum(word)
            masses[output] += p ** ones * (1 - p) ** (len(word) - ones)
        assert len(set(masses)) == 1
        active_mass = sum(p ** sum(w) * (1 - p) ** (len(w) - sum(w))
                          for w in active)
        assert sum(masses) + active_mass == 1
    return {"outputs": m, "stages": stages, "horizon": n,
            "stopped_prefixes": len(stopped), "residual_words": len(active)}


def startup_threshold(m):
    t = 2
    while m * (t - 1) ** (t - 1) > t ** t:
        t += 1
    assert all(m * (u - 1) ** (u - 1) > u ** u for u in range(2, t))
    assert m * (t - 1) ** (t - 1) <= t ** t
    return {"outputs": m, "necessary_deadline_at_L1": t}


def main():
    result = {
        "generic": [],
        "prime_power": [],
        "block_content": [],
        "explicit_binary_trees": [],
        "startup_lower_thresholds": [],
    }
    for m in range(2, 17):
        result["generic"].append(check_generic(2, m, 3))
    for m in range(2, 10):
        result["generic"].append(check_generic(3, m, 2))
    for m in range(2, 8):
        result["generic"].append(check_generic(4, m, 2))
    for prime, exponent, stages in [
        (2, 1, 5), (2, 2, 4), (2, 3, 3), (3, 1, 3),
        (3, 2, 2), (5, 1, 2),
    ]:
        for d in (2, 3):
            result["prime_power"].append(
                check_prime_power(d, prime, exponent, stages))
    for n in [1, 2, 4, 8, 16, 32, 64]:
        result["block_content"].append(block_content(n, 2))
    for n in [1, 4, 16, 64]:
        result["block_content"].append(block_content(n, 4))
    for m in (2, 3, 4):
        result["explicit_binary_trees"].append(explicit_binary_tree(m))
    for m in (2, 3, 4, 5, 8, 16, 32, 64, 128, 256):
        result["startup_lower_thresholds"].append(startup_threshold(m))
    result["status"] = "all exact finite checks passed"
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
