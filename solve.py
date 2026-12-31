"""Construct an optimal colouring for an even group with cyclic Sylow 2-subgroup.

Reference implementation for small inputs. For clarity it searches small matrix
spaces exhaustively. It is NOT an implementation of the fast complexity bound.
"""
from itertools import product
import json
import sys

from check146 import run, Space
from transport146 import test
from verify import group_table, check, read


class Data:
    def __init__(self, M):
        self.M = M
        self.e = group_table(M)
        self.n = len(M)
        self.two = self.n & -self.n
        self.all = range(self.n)
        self.inv = [row.index(self.e) for row in M]
        self.powers = self.sylow()
        self.N = self.kernel()

    def sylow(self):
        if self.two == 1:
            raise ValueError("this construction is only for even orders")
        for g in self.all:
            P = [self.e]
            while self.M[P[-1]][g] != self.e:
                P.append(self.M[P[-1]][g])
            if len(P) == self.two:
                return P
        raise ValueError("Sylow 2-subgroups are not cyclic")

    def kernel(self):
        H = set(self.all)
        while len(H) % 2 == 0:
            K = set()
            for x in H:
                # Sign of left multiplication by x on H.
                todo = set(H)
                parity = len(H) % 2
                while todo:
                    y = next(iter(todo))
                    parity ^= 1
                    while y in todo:
                        todo.remove(y)
                        y = self.M[x][y]
                if not parity:
                    K.add(x)
            assert len(H) == 2*len(K)
            H = K
        assert len(H) * self.two == self.n
        return H

    def conjugate(self, x, y):
        return self.M[self.M[x][y]][self.inv[x]]

    def series(self):
        # A minimal normal subgroup modulo K inside N/K is elementary abelian.
        # Build one at a time by comparing normal closures.
        K = {self.e}
        layers = [K]
        while K != self.N:
            best = self.N
            for x in sorted(self.N - K):
                orbit = {self.conjugate(g, x) for g in self.all}
                H = set(K)
                queue = list(K)
                for y in queue:
                    for z in orbit:
                        t = self.M[y][z]
                        if t not in H:
                            H.add(t)
                            queue.append(t)
                if len(H) < len(best):
                    best = H
            assert K < best <= self.N
            K = best
            layers.append(K)
        return list(reversed(layers))

    def cosets(self, K, reps):
        lookup = {self.M[x][y]: i for i, y in enumerate(reps) for x in K}
        assert len(lookup) == len(K) * len(reps)
        return lookup

    def basis(self, H, K):
        target = len(H) // len(K)
        p = next(i for i in range(2, target + 1) if target % i == 0)
        vec = [self.e]
        basis = []
        while len(vec) < target:
            x = min(H - self.cosets(K, vec).keys())
            basis.append(x)
            powers = [self.e]
            for _ in range(1, p):
                powers.append(self.M[powers[-1]][x])
            assert self.M[powers[-1]][x] in K
            vec = [self.M[y][z] for y in vec for z in powers]
        idx = self.cosets(K, vec)
        assert set(idx) == H
        V = Space(p, len(basis))
        assert all(idx[self.M[x][y]] == V.add[i][j]
                   for i, x in enumerate(vec) for j, y in enumerate(vec))
        return V, vec, idx, basis

    def layer(self, H, K, old):
        """Record N/K over N/H. Digits multiply on the left of a lift."""
        V, vec, idx, basis = self.basis(H, K)
        proj = self.cosets(H, old)
        alpha = self.powers[self.two // 2]

        def action(x):
            columns = [V.v[idx[self.conjugate(x, b)]] for b in basis]
            return tuple(zip(*columns))

        def defect(z):
            return idx[self.M[z][self.inv[old[proj[z]]]]]

        T = [action(x) for x in old]
        f = [[defect(self.M[x][y]) for y in old] for x in old]
        g = [defect(self.conjugate(alpha, x)) for x in old]
        digit = (V.p, dict(r=V.r, T=T.__getitem__, A=action(alpha),
                           f=lambda x, y: f[x][y], g=g.__getitem__))
        return digit, [self.M[w][x] for x in old for w in vec]

    def build(self):
        layers = self.series()
        odd = [self.e]
        steps = []
        for H, K in zip(layers, layers[1:]):
            digit, odd = self.layer(H, K, odd)
            steps.append(digit)
        idx = {x: i for i, x in enumerate(odd)}
        assert set(idx) == self.N
        gamma = [idx[self.conjugate(self.powers[1], x)] for x in odd]
        names = [self.M[x][s] for s in self.powers for x in odd]
        assert sorted(names) == list(self.all)
        if self.two == 2:
            grid = run(None, *steps)
        else:
            grid = test(self.two // 2, None, gamma.__getitem__, *steps)
        output = [[None]*self.n for _ in self.all]
        for i, j in product(self.all, repeat=2):
            output[names[i]][names[j]] = grid[i][j]
        check(self.M, output)
        return output


def solve(M):
    if not __debug__:
        raise RuntimeError("run without -O to retain construction diagnostics")
    try:
        return Data(M).build()
    finally:
        Space.choice.cache_clear()
        Space.slopes.cache_clear()


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("usage: python solve.py table.json colours.json (new file)")
    result = solve(read(sys.argv[1]))
    with open(sys.argv[2], "x", encoding="utf-8") as out:
        json.dump(result, out)
        out.write("\n")
    print(f"Constructed and checked {len(result)+2} colours.")
