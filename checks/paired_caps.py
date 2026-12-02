"""Exact local upper bounds from the two real diagonals and internal triples."""

from collections import defaultdict
from itertools import combinations, product


def aligned(a, b, c):
    return (a[0]-b[0])*(a[1]-c[1]) == (a[1]-b[1])*(a[0]-c[0])


def check_linear_certificates():
    """Check the two rational upper certificates on a basis of symmetric tables."""
    for width, height in ((4,5),(5,5)):
        sites = list(product(range(width),range(height)))
        def symmetry_key(x,y):
            key = min(x,width-1-x),min(y,height-1-y)
            return tuple(sorted(key)) if width == height else key
        for key in {symmetry_key(*z) for z in sites}:
            cells = [z for z in sites if symmetry_key(*z)==key]
            diagonal = lambda d: sum(x-y==d for x,y in cells)
            row = lambda i: sum(x==i for x,_ in cells)
            col = lambda j: sum(y==j for _,y in cells)
            if width==4:
                weight = 2*row(3)+4*col(4)+8*diagonal(2)+12*diagonal(1)+16*diagonal(0)
                assert 7*len(cells)==weight-2*((1,2) in cells)
            else:
                weight = 4*col(4)+6*diagonal(3)+8*diagonal(2)+10*diagonal(1)+6*diagonal(0)
                assert 5*len(cells)==weight-((2,2) in cells)


def cells_by_size(width, height, minimum):
    cells = list(product(range(width), range(height)))
    bad = [[] for _ in cells]
    for a, b, c in combinations(range(len(cells)), 3):
        if aligned(cells[a], cells[b], cells[c]):
            bad[c].append((1 << a) | (1 << b))
    subsets = defaultdict(list)

    def visit(index, mask, size):
        if index == len(cells):
            if size >= minimum:
                subsets[size].append(mask)
            return
        x, y = cells[index]
        this_row = (mask >> (x * height)).bit_count()
        possible = min(2-this_row, height-y) + 2*(width-1-x)
        if size + possible < minimum:
            return
        visit(index+1, mask, size)
        if this_row < 2 and all((mask & pair) != pair for pair in bad[index]):
            visit(index+1, mask | (1 << index), size+1)

    visit(0, 0, 0)
    return cells, subsets


def optimum(width, height, minimum_sum):
    """Each of A and folded B is a cap. On both diagonal families A+B has load <=2."""
    individual_bound = 2*min(width, height)
    cells, groups = cells_by_size(width, height, minimum_sum-individual_bound)
    diagonals = []
    for sign in (-1, 1):
        lines = defaultdict(int)
        for i, (x, y) in enumerate(cells):
            lines[x + sign*y] |= 1 << i
        diagonals.extend(lines.values())
    caches = {}

    def witness(a_size, b_size):
        if b_size not in caches:
            group = groups[b_size]
            blocks = (len(group)+7)//8
            forbidden = [[bytearray(blocks) for _ in range(2)] for _ in diagonals]
            for j, mask in enumerate(group):
                for pair, line in zip(forbidden, diagonals):
                    count = (mask & line).bit_count()
                    for level in range(count):
                        pair[level][j//8] |= 1 << (j%8)
            caches[b_size] = [[int.from_bytes(b, 'little') for b in pair]
                              for pair in forbidden]
        for a in groups[a_size]:
            available = (1 << len(groups[b_size]))-1
            for line, forbidden in zip(diagonals, caches[b_size]):
                count = (a & line).bit_count()
                if count:
                    available &= ~forbidden[2-count]
                if not available:
                    break
            if available:
                b = groups[b_size][(available & -available).bit_length()-1]
                assert all((a & line).bit_count()+(b & line).bit_count() <= 2
                           for line in diagonals)
                return a, b
        return None

    for total in range(2*individual_bound, minimum_sum-1, -1):
        for b_size in range((total+1)//2, individual_bound+1):
            pair = witness(total-b_size, b_size)
            if pair:
                return total, [[pt for i, pt in enumerate(cells) if mask >> i & 1]
                               for mask in pair]
    raise ValueError('decrease the minimum sum')


if __name__ == '__main__':
    check_linear_certificates()
    for w, h, low in [(4, 4, 12), (4, 5, 12), (5, 5, 14)]:
        cap, witness = optimum(w, h, low)
        print(f'{w}x{h}: {cap} {witness}', flush=True)
