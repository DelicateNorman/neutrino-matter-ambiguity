"""Continuous comparison and zero count for two-flavor tomography."""

from flint import arb as R, acb as C, ctx
from fractions import Fraction as Q
from collections import Counter
import json
from pathlib import Path

ctx.prec = 160
a = R.pi() / R(2).sqrt()
h = Q(3, 2)


def r(x):
    return R(x.numerator) / x.denominator


def f(k, v):
    t = (k * k + v * v).sqrt() / 2
    return (t.cos() - C(0, 1) * (k + v) * t.sinc() / 2) / R(2).sqrt()


def point(side, x):
    if side == "real":
        return C(r(x))
    if side == "top":
        return C(r(x), r(h))
    if side == "bottom":
        return C(r(x), -r(h))
    if side == "left":
        return C(-5, r(x))
    if side == "right":
        return C(0, r(x))
    raise ValueError(side)


def require(x):
    if not x:
        raise ValueError("failed certificate")


def unique(items):
    require(len(dict(items)) == len(items))
    return dict(items)


def box(side):
    return (-h, h) if side in ("left", "right") else (Q(-5), Q(0))


def verify(d):
    expected = {"real", "left", "right", "top", "bottom"}
    require(type(d) == dict and set(d) == expected)
    count = Counter()
    for side in sorted(d):
        record = d[side]
        require(type(record) == dict and set(record) == {"edges", "depth"})
        m = record["edges"]
        depth = record["depth"]
        require(
            type(m) == int
            and 1 <= m <= 1024
            and type(depth) == int
            and 0 <= depth <= 24
        )
        lo, hi = box(side)
        if side != "real":
            # Real part of f(k,a)/(k+a) by a second-derivative estimate.
            for i in range(m):
                k = point(side, lo + (hi - lo) * (2 * i + 1) / (2 * m))
                val = (f(k, a) / (k + a)).real
                require(val > r((hi - lo) / (2 * m)) * (r(h) / 2).exp() / 8 + R("0.10"))
                count["anchor"] += 1
        va, vb = (Q(0), Q(19, 10)) if side == "real" else (Q(19, 10), Q(22, 7))
        stack = [(lo, hi, va, vb, 0)]
        while stack:
            x, y, v, w, n = stack.pop()
            z, b = (x + y) / 2, (v + w) / 2
            k = point(side, z)
            dx, dv = r((y - x) / 2), r((w - v) / 2)
            p = abs(k) + dx
            err = min(p / 24, 1 / R(48).sqrt()) + R(3) / 500
            fac = ((abs(k.imag) + (dx if side in ("left", "right") else 0)) / 2).exp()
            if abs(f(k, r(b))) > fac * (err + (dx + dv) / 2 + R("0.001")):
                count[side] += 1
                continue
            if n >= depth:
                raise ValueError((side, float(z), float(b), n))
            if y - x >= w - v:
                stack.extend([(x, z, v, w, n + 1), (z, y, v, w, n + 1)])
            else:
                stack.extend([(x, y, v, b, n + 1), (x, y, b, w, n + 1)])
    return dict(count)


def parse(s):
    return json.loads(s, object_pairs_hook=unique)


if __name__ == "__main__":
    data = Path(__file__).with_name("cover.json").read_text()
    d = parse(data)
    print("Certified subintervals and cells", verify(d))
    bad = [data.replace('"left"', '"right"'), data.replace('"real"', '"test"')]
    for p in sorted(d):
        for key, x in [("depth", 0), ("depth", True), ("edges", 0)]:
            bad.append(json.dumps({**d, p: {**d[p], key: x}}))
    bad.append(json.dumps({**d, "bottom": {**d["bottom"], "edges": 1}}))
    for s in bad:
        try:
            verify(parse(s))
        except ValueError:
            continue
        raise AssertionError("unexpected pass")
    print("Rejected", len(bad), "altered records")
