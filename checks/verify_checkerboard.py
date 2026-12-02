"""Construct centered three-to-four-period caps and check every true direction."""
from itertools import combinations, product
from math import gcd, isqrt


def prime(p):
    return p > 1 and all(p % d for d in range(2, isqrt(p)+1))


def canon(u, p):
    u %= p
    return min(u, p-u)


def color_classes(p, c):
    """Two-color the signed ternary quotient after removing its inversion loops."""
    assert prime(p) and p > 3 and c % p
    unused = set(range(1,(p+1)//2))
    cycles = []
    addresses = {}
    while unused:
        a = min(unused)
        orbit = []
        t = a
        while t in unused:
            unused.remove(t)
            addresses[t] = len(cycles),len(orbit)
            orbit.append(t)
            t = canon(3*t,p)
        assert t == a
        cycles.append(orbit)

    shade = {}
    for number,orbit in enumerate(cycles):
        a = orbit[0]
        partner, shift = addresses[canon(c*pow(a,-1,p),p)]
        if number != partner:
            shade.update((u,int(number < partner)) for u in orbit)
            continue
        h = len(orbit)
        for i,u in enumerate(orbit):
            s = (2*i-shift) % (2*h)
            if min(s,2*h-s,abs(s-h))<=1:
                continue
            shade[u] = int(s < h)
    colors = {u:shade[canon(u,p)] for u in range(1,p) if canon(u,p) in shade}
    forbidden = {u for u in range(1,p) if u*u%p in
                 {(s*c*k)%p for s in (-1,1) for k in (1,3,pow(3,-1,p))}}
    assert set(range(1,p))-colors.keys() == forbidden
    for u,col in colors.items():
        assert colors[p-u] == col
        for k in (1,3,pow(3,-1,p)):
            v = (k*c*pow(u,-1,p))%p
            assert v not in colors or colors[v]!=col
    return colors


EVEN_33=((0,0),(0,2),(2,0),(2,2))
ODD_33=((0,1),(1,0),(1,2),(2,1))
EVEN_43=((0,0),(0,2),(2,0),(2,2),(3,1))
EVEN_44=((0,0),(0,2),(1,3),(2,0),(3,1),(3,3))


def shape(nx,ny,bit):
    if nx==ny==3:
        return ODD_33 if bit else EVEN_33
    if nx==3:
        return tuple((j,i) for i,j in shape(ny,nx,bit))
    base=EVEN_44 if ny==4 else EVEN_43
    return tuple((3-i,j) for i,j in base) if bit else base


def direction(a,b):
    x,y=b[0]-a[0],b[1]-a[1]
    g=gcd(x,y)
    if x<0 or (x==0 and y<0):
        g=-g
    return x//g,y//g


def all_directions(points):
    ordered=sorted(points)
    for i,w in enumerate(ordered):
        seen=set()
        for z in ordered[i+1:]:
            d=direction(w,z)
            assert d not in seen, (w,z,d)
            seen.add(d)
    return len(ordered)*(len(ordered)-1)//2


def construct(n,p,c):
    assert 3*p<=n<=4*p
    colors=color_classes(p,c)
    points=set()
    inv2=pow(2,-1,p)
    def representative(u):
        return ((u+n-1)*inv2)%p
    def length(u):
        return 1+(n-1-representative(u))//p
    unretained=0
    for r in range(1,p):
        s=c*pow(r,-1,p)%p
        if r not in colors:
            unretained+=length(r)+length(s)-2
            continue
        if r>p-r: continue
        x0,y0=representative(r),representative(s)
        pattern=shape(length(r),length(s),(colors[r]-x0-y0)%2)
        assert len(pattern)==length(r)+length(s)-2
        for i,j in pattern:
            x,y=x0+p*i,y0+p*j
            assert 0<=x<n and 0<=y<n and (x+y)%2==colors[r]
            assert ((2*x-n+1)*(2*y-n+1)-c)%p==0
            opposite=n-1-x,n-1-y
            assert (x,y) not in points and opposite not in points
            points.update(((x,y),opposite))
    expected=2*n-2*p+2-2*length(0)-unretained
    assert len(points)==expected
    assert points=={(n-1-x,n-1-y) for x,y in points}
    return points


def choose_level(p):
    sq={x*x%p for x in range(1,p)}
    # When -1 is a square, choose the character which sacrifices fewer fibers.
    if p%4==1 and 3 in sq:
        return next(c for c in range(1,p) if c not in sq)
    return 1


def max_monochromatic(nx,ny,bit):
    sites=[w for w in product(range(nx),range(ny)) if sum(w)%2==bit]
    for m in range(len(sites),0,-1):
        for selected in combinations(sites,m):
            ok=True
            for i,w in enumerate(selected):
                seen=set()
                for z in selected[i+1:]:
                    a,b=direction(w,z)
                    if (a and b and a%2!=b%2) or (a,b) in seen:
                        ok=False
                        break
                    seen.add((a,b))
                if not ok:break
            if ok:return m
    return 0


def check_zero_fiber(p):
    """Independently detect the true secants having each of 16 holes as midpoint."""
    assert p % 12 == 1
    n = 4 * p
    c = choose_level(p)
    cap = construct(n, p, c)
    color = color_classes(p, c)
    # The signed fibers paired by r -> c/r have opposite physical colors.
    # This check also allows independent flips of paired ternary cosets.
    for r, bit in color.items():
        assert color[c * pow(r, -1, p) % p] != bit
    counts = []
    for a, b in product((-3, -1, 1, 3), repeat=2):
        wx, wy = (a*p+n-1)//2, (b*p+n-1)//2
        assert (2*wx-n+1, 2*wy-n+1) == (a*p, b*p)
        assert (wx, wy) not in cap
        blocked = set()
        for x, y in cap:
            z = (2*wx-x, 2*wy-y)
            if z in cap:
                u = canon(2*x-n+1, p)
                assert canon(2*z[0]-n+1, p) == u
                assert (x, y) != z
                blocked.add(u)
        expected = (p-1)//(4 if abs(a)==abs(b) else 2)
        assert len(blocked) == expected, (p, a, b, len(blocked), expected)
        counts.append(len(blocked))
    print(f'p={p} n={n} zero-fiber true midpoint holes={len(counts)} '
          f'disjoint signed fibers={min(counts)}..{max(counts)}')


def main():
    small=pairs=0
    for p in (5,7,11,13,17,19):
        for c in range(1,p):
            for n in range(3*p+1,4*p+1,2):
                cap=construct(n,p,c)
                pairs+=all_directions(cap)
                small+=1
    print(f'small p,c,n cases={small} true unordered pairs={pairs}')
    odd_cases = odd_pairs = 0
    for p in (5, 7, 11, 13, 17, 19):
        for c in range(1, p):
            for n in range(3*p, 4*p, 2):
                odd_pairs += all_directions(construct(n, p, c))
                odd_cases += 1
    print(f'odd-window p,c,n cases={odd_cases} true unordered pairs={odd_pairs}')
    for p in (13,19,31,37,61,73,97,101,193,241):
        c=choose_level(p)
        set4=construct(4*p,p,c)
        assert len(set4)>=6*(p-1)-36
        if p%12==1: assert len(set4)==6*(p-1)
        print(f'p={p} c={c} n={4*p} removed_classes={p-1-len(color_classes(p,c))} '
              f'size={len(set4)} checked_pairs={all_directions(set4)}')
    for k in (18,24,32,40,50):
        n=k*k
        p=next(t for t in range((n+3)//4,n//3+1) if prime(t))
        c=choose_level(p)
        cap=construct(n,p,c)
        print(f'k={k} p={p} c={c} side={n} size={len(cap)} checked_pairs={all_directions(cap)}')
    for x,y in ((3,3),(3,4),(4,4),(4,5),(5,5)):
        vals=tuple(max_monochromatic(x,y,bit) for bit in (0,1))
        print(f'odd-direction monochromatic optimum {x}x{y}: {vals}')
        assert vals==(min(6,x+y-2),)*2
    for p in (13, 37, 73, 97, 241):
        check_zero_fiber(p)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Use standard Python without -O.')
    main()

