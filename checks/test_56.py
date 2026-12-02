"""Enumerate the equality case of the 5-by-6 folded linear relaxation."""
from itertools import product


def aggregates():
    coords=list(product(range(5),range(6)))
    sites=[z for z in coords if not (1<=z[0]<=3 and z[1] in (2,3))]
    lower={z:0 for z in sites}
    upper={z:2 for z in sites}
    for z in ((0,0),(4,0),(0,5),(4,5)):
        lower[z]=upper[z]=int(z[1]==0)
    limits=[]
    for kind,dataset in (
        ('r',range(5)),('c',range(6)),('s',range(1,9)),('d',range(-4,4))
    ):
        for d in dataset:
            value={'r':lambda i,j:i,'c':lambda i,j:j,'s':lambda i,j:i+j,
                   'd':lambda i,j:i-j}[kind]
            line=[z for z in sites if value(*z)==d]
            hi=2 if kind in ('s','d') else 4
            lo=hi if kind in ('s','d') or d==0 or (kind,d) in (('r',4),('c',5)) else 0
            limits.append((line,lo,hi))

    def dfs(lo,hi):
        while True:
            changed=False
            for positions,a,b in limits:
                x=sum(lo[z] for z in positions)
                y=sum(hi[z] for z in positions)
                if x>b or y<a:
                    return
                for z in positions:
                    bot=max(lo[z], a-y+hi[z])
                    top=min(hi[z], b-x+lo[z])
                    if bot>top:
                        return
                    if (bot,top)!=(lo[z],hi[z]):
                        changed=True
                        lo[z],hi[z]=bot,top
            if not changed:
                break
        variable=min((z for z in sites if hi[z]>lo[z]),key=lambda z:hi[z]-lo[z],default=None)
        if variable is None:
            assert sum(lo.values())==17
            yield lo
            return
        for val in range(lo[variable],hi[variable]+1):
            newlo,newhi=lo.copy(),hi.copy()
            newlo[variable]=newhi[variable]=val
            yield from dfs(newlo,newhi)
    yield from dfs(lower,upper)


if __name__=='__main__':
    count=sum(1 for grid in aggregates())
    assert count==0
    print('5 by 6 folded integer tables of mass 17:',count)
