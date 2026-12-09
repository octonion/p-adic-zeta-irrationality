"""Enumerate finite denominator modules and compare with saturated scalar pivots."""
from itertools import product
from math import gcd
from random import Random


def valuation(value, prime):
    assert value > 0
    exponent = 0
    while value % prime == 0:
        exponent += 1
        value //= prime
    return exponent


def pivot_loss(rows, prime, depth):
    direction = None
    loss = 0
    for u, v in rows:
        if direction is None:
            generator = gcd(u, v)
            if generator:
                loss += max(0, depth - valuation(generator, prime))
                direction = (v // generator, -u // generator)
        else:
            generator = abs(u * direction[0] + v * direction[1])
            if generator:
                return loss + max(0, depth - valuation(generator, prime))
    return loss


def check_prefix(rows, prime, depths, integral_count):
    depth = max(depths)
    modulus = prime ** depth
    image = {tuple((a*u + b*v) % modulus for u, v in rows)
             for a, b in product(range(modulus), repeat=2)}
    length = valuation(len(image), prime)
    assert len(image) == prime ** length
    tail = max(0, len(rows) - integral_count)
    envelope = sum(min(tail, sum(s >= grade for s in depths))
                   for grade in range(1, depth + 1))
    assert pivot_loss(rows, prime, depth) <= length <= envelope
    return length


def main():
    rng = Random(20261007)
    count = positive = 0
    for prime, depths, integral_count in product((2, 3), product(range(3), repeat=2), range(3)):
        modulus = prime ** max(depths)
        for _ in range(4):
            rows = []
            for i in range(5):
                rows.append(tuple(rng.randint(-4, 4) * (modulus if i < integral_count
                                  else modulus // prime ** s) for s in depths))
                positive += check_prefix(rows, prime, depths, integral_count) > 0
                count += 1
    assert positive
    print(f"{count} prefixes, including {positive} nonintegral images")


if __name__ == "__main__":
    main()
