"""Simultaneous gain on expanded four-period boards. Python standard library."""

import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import gcd, isqrt

from paired_caps import cells_by_size


EVEN = ((0,0),(0,2),(1,3),(2,0),(3,1),(3,3))
ODD = tuple((3-i,j) for i,j in EVEN)
PATTERNS = (EVEN, ODD)
CELLS = tuple(product(range(-1,4), range(4)))
DIRECTIONS = tuple((u,v) for u in range(1,5) for v in range(-4,5)
                   if v and gcd(u,v)==1 and abs(v)!=u)


def centered(r,p):
    return (r+p//2)%p-p//2


def mask_to_shape(mask):
    return tuple(z for i,z in enumerate(CELLS) if mask >> i & 1)


@lru_cache(None)
def candidates():
    """All oriented pairs with sum 13 and both diagonal sums bounded by two."""
    _, groups = cells_by_size(5,4,5)
    diagonals = [sum(1<<i for i,(x,y) in enumerate(CELLS) if y+sign*x == key)
                 for sign in (-1,1) for key in {y+sign*x for x,y in CELLS}]
    pairs = []
    for small in (5,6):
        large = groups[13-small]
        forbidden = []
        for line in diagonals:
            bits = [bytearray((len(large)+7)//8) for _ in range(2)]
            for j,mask in enumerate(large):
                for t in range((mask & line).bit_count()):
                    bits[t][j//8] |= 1 << (j%8)
            forbidden.append(tuple(int.from_bytes(row,'little') for row in bits))
        for a in groups[small]:
            ok = (1 << len(large))-1
            for line, bins in zip(diagonals,forbidden):
                load = (a & line).bit_count()
                if load:
                    ok &= ~bins[2-load]
                if not ok:
                    break
            while ok:
                bit = ok & -ok
                b = large[bit.bit_length()-1]
                pairs.extend(((a,b),(b,a)))
                ok ^= bit
    return tuple(pairs)


@lru_cache(None)
def allowed(u,v,shift,phase):
    """Both folded blocks face a six-point partner, in opposite physical colors."""
    lines = {key:sum(1<<i for i,(x,y) in enumerate(CELLS) if u*y-v*x == key)
             for key in {u*y-v*x for x,y in CELLS}}
    constraints = []
    for bit in (phase,1-phase):
        old = Counter(u*y-v*x-shift for x,y in PATTERNS[bit])
        constraints.append([(line,2-old[key]) for key,line in lines.items() if old[key]])
    pairs = candidates()
    good = bytearray((len(pairs)+7)//8)
    first = {a for a in {x for x,_ in pairs} if all((a & l).bit_count()<=cap for l,cap in constraints[0])}
    second = {b for b in {y for _,y in pairs} if all((b & l).bit_count()<=cap for l,cap in constraints[1])}
    for j,(a,b) in enumerate(pairs):
        if a in first and b in second:
            good[j//8] |= 1 << (j%8)
    return int.from_bytes(good,'little')


def neighbor_data(r,s,p,u,v):
    a = centered(-u*s*pow(v,-1,p),p)
    d = centered(-v*r*pow(u,-1,p),p)
    shift,rem = divmod(u*(s-d)-v*(r-a),p)
    assert rem==0
    return shift,(a+d)%2


@lru_cache(None)
def removal_groups(parity):
    masks = [sum(1<<i for i,z in enumerate(CELLS) if z in base) for base in PATTERNS]
    group = [0]*13
    for j,(a,b) in enumerate(candidates()):
        common = (a & masks[1-parity]).bit_count() + (b & masks[parity]).bit_count()
        group[12-common] |= 1<<j
    return tuple(group)


def find_pair(r,s,p):
    ok = (1<<len(candidates()))-1
    for u,v in DIRECTIONS:
        shift,phase = neighbor_data(r,s,p,u,v)
        ok &= allowed(u,v,shift,phase)
        if not ok:
            return None
    for group in removal_groups((r+s)%2):
        choices = ok & group
        if choices:
            return candidates()[(choices & -choices).bit_length()-1]
    raise AssertionError('every candidate has a removal count')


def audit_pair(r,s,p,pair):
    """Recheck untransposed integer coordinates on every short-direction line."""
    a,d = map(mask_to_shape,pair)
    t = tuple((j,i) for i,j in d)
    coord = lambda r,s,shape: [(r+i*p,s+j*p) for i,j in shape]
    ag,bg = coord(r,s,a),coord(s,r,t)
    for group in (ag,bg):
        for i,(x,y) in enumerate(group):
            seen=set()
            for j,(z,w) in enumerate(group):
                if i==j:
                    continue
                u,v=z-x,w-y
                g=gcd(u,v)*(1 if u>0 or u==0 and v>0 else -1)
                assert (u//g,v//g) not in seen
                seen.add((u//g,v//g))
    for u,v in ((1,1),(1,-1)):
        other = bg if v==-1 else [(3*p-x,3*p-y) for x,y in bg]
        assert max(Counter(u*y-v*x for x,y in ag+other).values())<=2
    for (x0,y0,shade,group) in ((r,s,0,ag),(s,r,1,bg)):
        for u,v in DIRECTIONS:
            a0=centered(-u*y0*pow(v,-1,p),p)
            d0=centered(-v*x0*pow(u,-1,p),p)
            old=coord(a0,d0,PATTERNS[(a0+d0+shade)%2])
            assert max(Counter(u*y-v*x for x,y in group+old).values())<=2


def type_table(p=10009):
    assert p%24==1 and all(p%d for d in range(2,isqrt(p)+1))
    good = set()
    cuts = Counter()
    for rm in range(24):
        r = p//2-(p//2-rm)%24
        assert 11*p < 24*r < 12*p
        for j in range(-12,12):
            for sm in range(24):
                s = (j*p)//24+1
                s += (sm-s)%24
                assert j*p < 24*s < (j+1)*p and s
                pair = find_pair(r,s,p)
                if pair:
                    good.add((rm,sm,j))
                    audit_pair(r,s,p,pair)
                    a,d = map(mask_to_shape,pair)
                    bit=(rm+sm)%2
                    cuts[2*(12-len(set(a) & set(PATTERNS[1-bit]))
                              -len(set(d) & set(PATTERNS[bit])))] += 1
    rows = Counter(rm for rm,_,_ in good)
    cols = Counter(j for _,_,j in good)
    assert all(-6<=j<6 for _,_,j in good)
    edges = sum((rm,3*sm%24,j) in good and ((3*rm-1)%24,sm,j//3) in good
                for rm,sm,j in product(range(24),range(24),range(-6,6)))
    assert len(candidates())==3620 and len(good)==908 and edges==0
    return [rows[i] for i in range(24)], [cols[j] for j in range(-12,12)], edges, dict(sorted(cuts.items()))


def verify(points,n):
    ordered = sorted(points)
    assert points == {(n-1-x,n-1-y) for x,y in points}
    assert all(0<=x<n and 0<=y<n for x,y in points)
    total = 0
    for i,(x,y) in enumerate(ordered):
        seen = set()
        for a,b in ordered[i+1:]:
            u,v = a-x,b-y
            g = gcd(u,v)
            ray = u//g,v//g
            assert ray not in seen, ((x,y),(a,b),ray)
            seen.add(ray)
        total += len(seen)
    return total


def orbit_key(r,s):
    return min((r,s),(s,r),(-r,-s),(-s,-r))


def proof_orbit(r,s,p,b):
    return 12*b<=p and 11*p < 24*r and all(abs(centered(2*u*s,p))>4*b for u in range(1,5))


def build(p,c,b):
    """Take every successful proof orbit first, then any further compatible orbits."""
    assert p%24==1 and all(p%d for d in range(2,isqrt(p)+1))
    assert 0<=b<p and b%2==0
    squares={i*i%p for i in range(1,p)}
    assert c%p and c%p not in squares
    chosen, excluded, changed = [], set(), {}
    pairs = [(r,centered(c*pow(r,-1,p),p)) for r in range((p+1-b)//2,p//2+1)]
    for r,s in sorted(pairs,key=lambda pair: not proof_orbit(*pair,p,b)):
        if 2*abs(s)>=p-b or orbit_key(r,s) in excluded:
            continue
        pair = find_pair(r,s,p)
        if not pair:
            continue
        a,d = map(mask_to_shape,pair)
        # The first mask was tested against old partners of physical color zero.
        if r%p in squares:
            a,d = d,a
        changed[r] = a
        changed[s] = tuple((j,i) for i,j in d)
        for t in (r,s):
            changed[-t] = tuple((3-i,3-j) for i,j in changed[t])
        chosen.append((r,s))
        excluded.add(orbit_key(r,s))
        for u,v in DIRECTIONS:
            neighbor = centered(-u*s*pow(v,-1,p),p), centered(-v*r*pow(u,-1,p),p)
            excluded.add(orbit_key(*neighbor))
    n = 4*p+b
    points=set()
    for r in range(-p//2+1,p//2+1):
        if r==0:
            continue
        s = centered(c*pow(r,-1,p),p)
        shade = int(r%p not in squares)
        shape = changed.get(r,PATTERNS[(r+s+shade)%2])
        for i,j in shape:
            x,y = b//2+p//2+r+i*p,b//2+p//2+s+j*p
            assert (2*x-n+1)*(2*y-n+1)%p == 4*c%p
            points.add((x,y))
    assert len(points)==6*(p-1)+2*len(chosen)
    return points,chosen


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--table',nargs='?',type=int,const=10009)
    ap.add_argument('--board',nargs=3,type=int,metavar=('p','c','b'))
    ap.add_argument('--best',nargs=2,type=int,metavar=('p','b'))
    args=ap.parse_args()
    if args.table:
        rows,cols,edges,cuts=type_table(args.table)
        print('pairs, rows, columns:',len(candidates()),rows,cols)
        print('successful types, adjacent types, gain coefficient:',sum(rows),edges,
              Fraction(9*sum(rows)-edges,124416))
        print('deleted old points per four-fiber orbit:',cuts)
    if args.board or args.best:
        if args.best:
            p,b=args.best
            squares={i*i%p for i in range(1,p)}
            c=max((z for z in range(1,p) if z not in squares),key=lambda z:len(build(p,z,b)[1]))
        else:
            p,c,b=args.board
        pts,orbits=build(p,c,b)
        print('p, level in ordinary centered coordinates, b:',p,c,b)
        print('n, size, gain, actual pairs:',4*p+b,len(pts),2*len(orbits),verify(pts,4*p+b))
        print('modified orbits:',orbits)
        print('orbits satisfying the simultaneous theorem:',sum(proof_orbit(r,s,p,b) for r,s in orbits))
