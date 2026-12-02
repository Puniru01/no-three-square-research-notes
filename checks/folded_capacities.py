"""Rational diagonal-cover certificates for two folded sheets of a rectangular lift."""
from fractions import Fraction
from itertools import product


def folded_rows(nx, ny):
    blocks = {}
    for i, j in product(range(nx), range(ny)):
        a, b = min(i, nx-1-i), min(j, ny-1-j)
        if nx == ny:
            a, b = sorted((a, b))
        blocks.setdefault((a,b), []).append((i,j))
    groups = list(blocks.values())
    objective = [len(group) for group in groups]
    rows, rhs, names = [], [], []
    def add(name, predicate, bound):
        row = [sum(predicate(*z) for z in group) for group in groups]
        if row in rows:
            index = rows.index(row)
            if bound < rhs[index]:
                rhs[index] = bound
                names[index] = name
        else:
            rows.append(row)
            rhs.append(bound)
            names.append(name)
    for index in range((nx+1)//2):
        add('row'+str(index), lambda i,j: i==index, 4)
    for index in range((ny+1)//2):
        add('col'+str(index), lambda i,j: j==index, 4)
    for index in range((nx+ny)//2):
        add('sum'+str(index), lambda i,j: i+j==index, 2)
    return objective, rows, rhs, names


def diagonal_dual(nx, ny):
    objective, rows, rhs, names = folded_rows(nx, ny)
    n, m = len(objective), len(rows)
    tab = [[Fraction(t) for t in row+[int(j==i) for j in range(m)]+[rhs[i]]]
           for i, row in enumerate(rows)]
    tab.append([Fraction(-v) for v in objective]+[Fraction(0)]*(m+1))
    basis = list(range(n, n+m))
    while True:
        col = next((j for j in range(n+m) if tab[-1][j]<0), None)
        if col is None:
            break
        choices = [(tab[i][-1]/tab[i][col], basis[i], i)
                   for i in range(m) if tab[i][col]>0]
        _, _, pivot = min(choices)
        divisor = tab[pivot][col]
        tab[pivot] = [v/divisor for v in tab[pivot]]
        for i, row in enumerate(tab):
            if i != pivot and row[col]:
                mult = row[col]
                tab[i] = [a-mult*b for a,b in zip(row,tab[pivot])]
        basis[pivot] = col
    coeffs = tab[-1][n:n+m]
    assert all(v >= 0 for v in coeffs)
    for j in range(n):
        assert sum(w*row[j] for w,row in zip(coeffs,rows)) >= objective[j]
    value = sum(w*budget for w,budget in zip(coeffs,rhs))
    assert value == tab[-1][-1]
    return value, [(name, str(w)) for name,w in zip(names,coeffs) if w]


if __name__ == '__main__':
    for size, expected in [((4,4),12),((4,5),Fraction(96,7)),((5,5),Fraction(76,5)),
                           ((5,6),17),((6,6),18)]:
        value, cert = diagonal_dual(*size)
        assert value == expected
        print(size, value, int(value), cert)
