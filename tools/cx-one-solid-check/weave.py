"""Weaving blocks of my own: other wave counts, two woven edges, turned, stretched and far."""
import json, math, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
source = open(os.path.join(HERE, "wavy.py")).read()
start = source.index("def number(x):")
end = source.index("rows = []")
body = source[start:end].replace("def wavy_block(lx, ly, lz, amp):", "def wavy_block(lx, ly, lz, amp, count=26, move=None):")
body = body.replace("    count = 26\n", "")
# Every point and direction goes through the move.
body = body.replace('    def point(p):\n        return', '    def point(p):\n        p = move[0](p) if move else p\n        return')
body = body.replace('    def direction(p):\n        return', '    def direction(p):\n        p = move[1](p) if move else p\n        return')
exec(body)

out = sys.argv[1]
os.makedirs(out, exist_ok=True)


def turn(angle, axis, shift):
    n = math.sqrt(sum(a * a for a in axis))
    x, y, z = (a / n for a in axis)
    c, s = math.cos(angle), math.sin(angle)
    m = [[c + x * x * (1 - c), x * y * (1 - c) - z * s, x * z * (1 - c) + y * s],
         [y * x * (1 - c) + z * s, c + y * y * (1 - c), y * z * (1 - c) - x * s],
         [z * x * (1 - c) - y * s, z * y * (1 - c) + x * s, c + z * z * (1 - c)]]
    rot = lambda p: tuple(sum(m[i][j] * p[j] for j in range(3)) for i in range(3))
    return (lambda p: tuple(a + b for a, b in zip(rot(p), shift)), rot)


rows = []
poses = [("plain", None), ("turned", turn(0.7, (1, 2, 3), (0, 0, 0))), ("half", turn(math.pi, (0, 0, 1), (5, 7, 11))),
         ("far", turn(2.1, (3, -1, 2), (2.0e5, -1.0e5, 5.0e4)))]
k = 0
for side in (12.0, 30.0, 45.0, 100.0, 200.0, 500.0, 1500.0):
    for count in (8, 14, 26, 44):
        for share in (3e-5, 1e-4, 3e-4, 1e-3):
            amp = side * share
            pose_name, move = poses[k % 4]
            k += 1
            if k % 2:
                continue
            ident = f"weave-{int(side)}-{count}-{share:g}-{pose_name}"
            flat = (0.5, 0.5) if count % 4 else (0.2, 0.9)
            ly, lz = side * flat[0], side * flat[1]
            open(os.path.join(out, ident + ".step"), "w").write(wavy_block(side, ly, lz, amp, count, move))
            rows.append({"id": ident, "file": ident + ".step", "kind": "weave", "volume": side * ly * lz,
                         "valid": True, "faces": 7, "formula": side * ly * lz})
open(os.path.join(out, "manifest.jsonl"), "w").write("".join(json.dumps(r) + "\n" for r in rows))
print("files", len(rows))
