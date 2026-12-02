"""Mark the whole board's old secants, then pack actual antipodal point pairs."""
import argparse
from collections import defaultdict
from contextlib import contextmanager
from functools import lru_cache
import json
from math import gcd
from pathlib import Path
import random
import subprocess
import sys
from uuid import uuid4

HERE = Path(__file__).resolve().parent
from verify_checkerboard import all_directions, color_classes, shape


def reflected(point, n):
    x, y = point
    return n-1-x, n-1-y


def ray(a, b):
    dx, dy = b[0]-a[0], b[1]-a[1]
    g = gcd(dx, dy)
    if dx < 0 or (dx == 0 and dy < 0):
        g = -g
    return dx//g, dy//g


def seed(n, p, c, flips):
    side = min(4*p, n)
    if side < 3*p or n % 2:
        raise ValueError("The base needs an even three-to-four-period window.")
    margin = (n-side)//2
    colors = color_classes(p, c)
    vertices = {min(t, p-t) for t in colors}
    component = {}
    group_count = 0
    while vertices:
        stack = [min(vertices)]
        while stack:
            u = stack.pop()
            if u not in vertices:
                continue
            vertices.remove(u)
            component[u] = group_count
            for factor in (1, 3, pow(3, -1, p)):
                v = factor*c*pow(u, -1, p) % p
                stack.append(min(v, p-v))
        group_count += 1
    pts = set()
    for r, group in component.items():
        s = c*pow(r, -1, p) % p
        x = (r+side-1)*pow(2, -1, p) % p
        y = (s+side-1)*pow(2, -1, p) % p
        a, b = 1+(side-1-x)//p, 1+(side-1-y)//p
        color = (colors[r] ^ (flips >> group & 1)) - x - y
        for i, j in shape(a, b, color % 2):
            point = margin+x+p*i, margin+y+p*j
            pts.update((point, reflected(point, n)))
    return sorted(pts), group_count


class SecantMarker:
    def __init__(self, exe):
        self.exe = exe

    def mark(self, n, points):
        data = [f"{n} {len(points)}"] + [f"{x} {y}" for x, y in points]
        run = subprocess.run([self.exe], input="\n".join(data)+"\n",
                             text=True, capture_output=True, check=True)
        return [divmod(int(z), n) for z in run.stdout.split()]


@contextmanager
def compiled_marker():
    compiler = Path("C:/Windows/Microsoft.NET/Framework64/v4.0.30319/csc.exe")
    exe = HERE / f"RingFree-{uuid4().hex}.exe"
    try:
        subprocess.run([compiler, "/nologo", "/optimize+", "/out:"+str(exe),
                        HERE/"RingFree.cs"], check=True)
        yield SecantMarker(exe)
    finally:
        exe.unlink(missing_ok=True)


def bit_indices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length()-1
        mask ^= bit


class Packing:
    def __init__(self, n, old, candidates):
        self.points = candidates
        self.n = n
        q = len(candidates)
        self.neighbors = [(1 << q)-1 ^ (1 << i) for i in range(q)]
        self.opposite = [reflected(z, n) for z in candidates]
        for i, w in enumerate(candidates):
            old_rays = {ray(w, t) for t in old}
            radial = ray(w, self.opposite[i])
            assert radial not in old_rays and len(old_rays) == len(old)
            for j in range(i+1, q):
                directions = (ray(w, candidates[j]), ray(w, self.opposite[j]))
                if radial in directions or any(d in old_rays for d in directions):
                    self.neighbors[i] &= ~(1 << j)
                    self.neighbors[j] &= ~(1 << i)

    def triangle_ok(self, i, selected):
        w = self.points[i]
        used = set()
        for j in selected:
            for z in (self.points[j], self.opposite[j]):
                d = ray(w, z)
                if d in used:
                    return False
                used.add(d)
        return True

    def exact_cover(self, max_states=300000):
        """Minimize deletions from the pool of individually legal pairs."""
        size = len(self.points)
        edges = set()
        for i, w in enumerate(self.points):
            bit = 1 << i
            groups = defaultdict(list)
            for j in range(i+1, size):
                other = 1 << j
                if not self.neighbors[i] & other:
                    edges.add(bit | other)
                    continue
                for z in (self.points[j], self.opposite[j]):
                    d = ray(w, z)
                    for k in groups[d]:
                        if self.neighbors[k] & other:
                            edges.add(bit | other | (1 << k))
                    groups[d].append(j)
        edge_list = sorted(edges, key=lambda mask:(mask.bit_count(),mask))
        per_vertex = [0]*size
        for e, mask in enumerate(edge_list):
            for v in bit_indices(mask):
                per_vertex[v] |= 1 << e
        visits = 0

        @lru_cache(maxsize=None)
        def min_cover(active):
            nonlocal visits
            visits += 1
            if visits > max_states:
                raise OverflowError("exact-cover state budget")
            if not active:
                return 0
            # Disjoint components of the forbidden hypergraph add independently.
            first = active & -active
            component = frontier = first
            while frontier:
                next_edges = 0
                for e in bit_indices(frontier):
                    for v in bit_indices(edge_list[e]):
                        next_edges |= per_vertex[v]
                frontier = (next_edges & active) & ~component
                component |= frontier
            if component != active:
                return min_cover(component) | min_cover(active ^ component)
            choices = None
            weight = None
            for e in bit_indices(active):
                ids = list(bit_indices(edge_list[e]))
                cover = {v: per_vertex[v] & active for v in ids}
                # When two vertices cover the same remaining edges, prefer smaller id.
                ids = [v for v in ids if not any(v != u and cover[v] & ~cover[u] == 0
                       and (cover[u] != cover[v] or u < v) for u in cover)]
                if len(ids) == 1:
                    v = ids[0]
                    return (1 << v) | min_cover(active & ~per_vertex[v])
                priority = (len(ids),-sum(cover[v].bit_count() for v in ids))
                if weight is None or priority < weight:
                    choices,weight = ids,priority
            options = [(1 << v) | min_cover(active & ~per_vertex[v]) for v in choices]
            return min(options,key=int.bit_count)

        try:
            dropped = min_cover((1 << len(edge_list))-1)
            kept = [w for i,w in enumerate(self.points) if not dropped & (1 << i)]
            assert all(dropped & edge for edge in edge_list)
            return kept
        except OverflowError:
            return None
        finally:
            min_cover.cache_clear()

    def color_bound(self, pool):
        count = 0
        while pool:
            count += 1
            same_color = pool
            while same_color:
                bit = same_color & -same_color
                i = bit.bit_length()-1
                pool ^= bit
                same_color &= ~(bit | self.neighbors[i])
        return count

    def solve(self, trials, node_cap):
        all_bits = (1 << len(self.points))-1
        best = []
        rng = random.Random(17031)
        for run in range(trials):
            selected = []
            pool = all_bits
            while pool:
                ids = list(bit_indices(pool))
                rng.shuffle(ids)
                # Vary between high forward-degree and arbitrary feasible choices.
                if run % 4:
                    ids.sort(key=lambda j:(self.neighbors[j] & pool).bit_count(), reverse=True)
                for j in ids:
                    pool &= ~(1 << j)
                    if self.triangle_ok(j, selected):
                        selected.append(j)
                        pool &= self.neighbors[j]
                        break
            if len(selected) > len(best):
                best = selected
        upper = self.color_bound(all_bits)
        visited = 0
        exhausted = True

        def branch(pool, selected):
            nonlocal best, visited, exhausted
            if visited >= node_cap:
                exhausted = False
                return
            visited += 1
            if len(selected) > len(best):
                best = selected.copy()
            if not pool or len(selected)+self.color_bound(pool) <= len(best):
                return
            while pool:
                if len(selected)+pool.bit_count() <= len(best):
                    return
                bit = pool & -pool
                j = bit.bit_length()-1
                pool ^= bit
                if self.triangle_ok(j, selected):
                    branch(pool & self.neighbors[j], selected+[j])
                    if not exhausted:
                        return
        if len(best) < upper:
            branch(all_bits, [])
        return [self.points[i] for i in best], (len(best) if exhausted else upper)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("case", nargs="+", help="k,p,c,orientation")
    parser.add_argument("--count", action="store_true")
    parser.add_argument("--trials", type=int, default=16)
    parser.add_argument("--nodes", type=int, default=5000)
    parser.add_argument("--audit", action="store_true")
    parser.add_argument("--exact", action="store_true",
                        help="Try the independent forbidden-set cover solver.")
    parser.add_argument("--save-strict", action="store_true",
                        help="Save the left representatives of each strict witness.")
    parser.add_argument("--first-strict", action="store_true",
                        help="Move to the next square after its first strict witness.")
    args = parser.parse_args()
    done = set()
    with compiled_marker() as marker:
        for spec in args.case:
            k, p, c, flips = map(int, spec.split(","))
            if args.first_strict and k in done:
                continue
            n = k*k
            old, groups = seed(n, p, c, flips)
            free = marker.mark(n, old)
            summary = f"k={k} p={p} c={c} flips={flips} bits={groups} old={len(old)} free_pairs={len(free)}"
            if args.count:
                print(summary, flush=True)
                continue
            packing = Packing(n, old, free)
            additions = packing.exact_cover() if args.exact else None
            if additions is None:
                additions, upper = packing.solve(args.trials, args.nodes)
            else:
                upper = len(additions)
            points = set(old) | set(additions) | {reflected(z,n) for z in additions}
            assert len(points) == len(old)+2*len(additions)
            assert all(0 <= x < n and 0 <= y < n for x,y in points)
            assert all(reflected(z,n) in points for z in points)
            if args.audit:
                pairs = all_directions(points)
                print("audited_integer_pairs", pairs)
                print("new_left", sorted(additions))
            if args.save_strict and 16*len(points)>24*n+15*k:
                data = {"k":k, "n":n, "p":p, "c":c, "flips":flips,
                        "seed_points":len(old), "new_left":sorted(additions),
                        "left":sorted(z for z in points if z[0] < n//2)}
                target = HERE / f"structured_k{k}_p{p}_c{c}_f{flips}.json"
                target.write_text(json.dumps(data,separators=(",",":"))+"\n", encoding="utf8")
            if 16*len(points)>24*n+15*k:
                done.add(k)
            print(summary+f" add_pairs={len(additions)} upper_pairs={upper} full={len(points)} above_main={len(points)-3*n//2}", flush=True)


if __name__ == "__main__":
    main()
