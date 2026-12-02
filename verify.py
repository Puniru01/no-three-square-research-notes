"""Check full integer coordinates; optionally delegate the pair loop to CheckDirections.cs."""
import argparse
import json
import subprocess
from math import gcd
from pathlib import Path


def check(path, checker):
    data = json.loads(path.read_bytes())
    k, n = data["k"], data["n"]
    assert type(k) is int and k >= 4 and k % 2 == 0 and n == k*k
    left = list(map(tuple, data["left"]))
    assert all(type(x) is int and type(y) is int and 0 <= x < n//2 and 0 <= y < n for x,y in left)
    full = sorted(left + [(n-1-x,n-1-y) for x,y in left])
    assert len(set(full)) == len(full) and 16*len(full) > 24*n + 15*k
    if "new_left" in data:
        new = set(map(tuple, data["new_left"]))
        assert new <= set(left) and len(new) == len(data["new_left"])
        p,c = data["p"],data["c"]
        outside = {(x,y) for x,y in left if (2*x-n+1)*(2*y-n+1)%p != c}
        assert outside <= new and len(full)-2*len(new) == data["seed_points"]
    pairs = len(full)*(len(full)-1)//2
    if checker:
        lines = [f"{n} {len(full)}"] + [f"{x} {y}" for x,y in full]
        result = subprocess.run([checker], input="\n".join(lines)+"\n", text=True, capture_output=True, check=True)
        assert int(result.stdout) == pairs
    else:
        for i,(x,y) in enumerate(full):
            seen = set()
            for a,b in full[i+1:]:
                g = gcd(a-x,b-y)
                direction = (a-x)//g, (b-y)//g
                assert direction not in seen, (k,i,direction)
                seen.add(direction)
    print(f"k={k} full={len(full)} pairs={pairs}", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run Python without -O.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs="*", type=Path)
    parser.add_argument("--checker", type=Path)
    args = parser.parse_args()
    for path in args.files or sorted((Path(__file__).parent/"coordinates").glob("k*.json")):
        check(path, args.checker.resolve() if args.checker else None)
