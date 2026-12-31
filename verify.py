"""Small stand-alone checker. Uses no construction code and works under python -O."""
from collections import Counter
import json
import sys


def square(M, n, upper):
    if (type(M) is not list or len(M) != n or
            any(type(row) is not list or len(row) != n or
                any(type(x) is not int or not 0 <= x < upper for x in row)
                for row in M)):
        raise ValueError("expected a square integer matrix with entries in range")


def group_table(M):
    """Check group axioms. No assumption about the position of the identity."""
    if not isinstance(M, list) or not M:
        raise ValueError("empty table")
    n = len(M)
    square(M, n, n)
    full = set(range(n))
    if any(set(row) != full for row in M) or any(set(col) != full for col in zip(*M)):
        raise ValueError("not Latin")
    e = M[0].index(0)
    if M[e] != list(range(n)) or any(M[x][e] != x for x in full):
        raise ValueError("no identity")

    # Check associativity with a growing set of rightmost generators g.
    # If (xy)z = x(yz) holds for every x,y and also for g in place of z,
    # then (xy)(zg) = ((xy)z)g = (x(yz))g = x((yz)g) = x(y(zg)).
    # This proves associativity for every right word generated below.
    gens = []
    reached = {e}
    for g in range(n):
        if g in reached:
            continue
        if any(M[M[x][y]][g] != M[x][M[y][g]] for x in full for y in full):
            raise ValueError("not associative")
        gens.append(g)
        queue = [e]
        reached = {e}
        for x in queue:
            for y in gens:
                z = M[x][y]
                if z not in reached:
                    reached.add(z)
                    queue.append(z)
    return e


def check(M, colours):
    e = group_table(M)
    n = len(M)
    if n % 2:
        raise ValueError("expected even order")
    # An element whose order has the full 2-part certifies the cyclic Sylow hypothesis.
    two = n & -n
    for g in range(n):
        z = e
        for k in range(1, n + 1):
            z = M[z][g]
            if z == e:
                break
        if k % two == 0:
            break
    else:
        raise ValueError("Sylow 2-subgroups are not cyclic")

    square(colours, n, n + 2)
    seen = [set() for _ in range(n + 2)]
    count = Counter()
    for x, row in enumerate(colours):
        for y, c in enumerate(row):
            for part, name in enumerate((x, y, M[x][y])):
                if (part, name) in seen[c]:
                    raise ValueError(f"conflict at ({x},{y}), colour {c}, part {part}")
                seen[c].add((part, name))
            count[c] += 1
    if sorted(count.values()) != [n // 2] * 2 + [n - 1] * n:
        raise ValueError("wrong colour-class sizes")
    return n


def read(path):
    with open(path, encoding="utf-8-sig") as stream:
        return json.load(stream)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("usage: python verify.py table.json colours.json")
    n = check(read(sys.argv[1]), read(sys.argv[2]))
    print(f"Verified a group of order {n}, cyclic Sylow 2-subgroup, "
          f"{n+2} colours, {n*n} cells, and all class sizes.")
