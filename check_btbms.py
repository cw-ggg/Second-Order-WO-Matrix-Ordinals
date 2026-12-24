"""Finite checks for BTBMS-Z2-WO.md. Python 3.10+, no packages.

Optional: pass the btbm-lngi/src/rust directory to compare all steps with
BTBMS's own Rust code, including the path from family(4). See the proof note.
"""
from collections import Counter, deque
from dataclasses import dataclass
from pathlib import Path
import subprocess
import sys
import tempfile

from marked_bms import ancestors, plain_step, Matrix, BOTTOM


@dataclass(frozen=True)
class Flag:
    parent: int  # the column p immediately followed by (p^(p+1))


Pointers = tuple[int, ...]
Term = tuple[Pointers | Flag, ...]
G = ((), Flag(1))
S = G + ((1, 1), Flag(3))
PATH = (1, 1, 1, 1, 1, 1, 2, 0, 1, 2, 1)
examples = set()
counts = Counter()


def show(t: Term) -> str:
    def part(c):
        if isinstance(c, Flag):
            return f'({c.parent}^({c.parent+1}))'
        return '(' + (','.join(map(str, c)) or '0') + ')'
    return ''.join(map(part, t))


def moved(c, p, delta):
    if isinstance(c, Flag):
        assert c.parent >= p
        return Flag(c.parent + delta)
    return tuple(x + delta if x >= p else x for x in c)


def step(t: Term, n: int) -> Term:
    assert t and n >= 0
    v = t[-1]
    if isinstance(v, Flag):
        assert v.parent == len(t)-1
        result = t[:-1] + ((v.parent,) * (n+1),)
    elif not v or not n:
        result = t[:-1]
    else:
        p, r = v[-1], len(v)-1
        root = t[p-1]
        assert not isinstance(root, Flag)
        gap = len(t)-p
        result = list(t[:-1])
        for j in range(1, n+1):
            result.append(moved(v[:-1], p, (j-1)*gap) + root[r:])
            result.extend(moved(c, p, j*gap) for c in t[p:-1])
        result = tuple(result)
    examples.add((t, n, result))
    return result


def local_pointers(u: Matrix, offset=0, parent=0) -> Term:
    """Place ordinary BM4 after 'offset' columns, under outside 'parent'."""
    a = ancestors(u)
    return tuple(tuple(offset + row[j][0] + 1 for row in a if row[j])
                 or ((parent,) if parent else ()) for j in range(len(u)))


def projection(t: Term) -> Matrix:
    bare = tuple((c.parent,) if isinstance(c, Flag) else c for c in t)
    h = max([2] + list(map(len, bare)))
    rows = []
    for c in bare:
        rows.append(tuple(rows[p-1][i]+1 for i, p in enumerate(c)) + (0,)*(h-len(c)))
    out = tuple(rows)
    assert local_pointers(out) == bare
    return out


def bm(u: Matrix, n: int) -> Matrix:
    return tuple(c for c, _ in plain_step(tuple((c, BOTTOM) for c in u), n))


@dataclass(frozen=True)
class Point:
    d: int
    high: Pointers = ()  # target depth plus one
    flag: bool = False
    cell: Matrix = ()


def render(forest: tuple[Point, ...]) -> Term:
    result = []
    path = []
    for node in forest:
        del path[node.d:]
        assert len(path) == node.d
        parent = path[-1] if path else 0
        if node.cell:
            result.extend(local_pointers(node.cell, len(result), parent))
            continue
        pointers = ((parent,) if parent else ()) + tuple(path[i-1] for i in node.high)
        result.append(pointers)
        path.append(len(result))
        if node.flag:
            assert not node.high
            result.append(Flag(len(result)))
    return tuple(result)


def forest_step(f, n):
    leaf = f[-1]
    d = leaf.d
    if leaf.flag:
        counts['flag'] += 1
        return f[:-1] + (Point(d, cell=((0,)*(n+1), (1,)*(n+1))),)
    if leaf.cell:
        if any(leaf.cell[-1]) or d == 0:
            counts['local'] += 1
            new = bm(leaf.cell, n)
            return f[:-1] + ((Point(d, cell=new),) if new else ())
        counts['crossing'] += 1
        v = leaf.cell[:-1]
        f = f[:-1] + ((Point(d, cell=v),) if v else ()) + (Point(d),)
        leaf = f[-1]
    if not d:
        return f[:-1]
    pivot = leaf.high[-1]-1 if leaf.high else d-1
    pos = max(i for i, x in enumerate(f[:-1]) if x.d == pivot)
    root = f[pos]
    assert not root.cell
    if not leaf.high:
        return f[:pos] + f[pos:-1] * (n+1)
    r = len(leaf.high)-1
    assert not root.flag or r == 0
    mixed = Point(d, leaf.high[:r]+root.high[r:], root.flag)
    diff = d-pivot
    block = tail = f[pos+1:-1]
    for _ in range(n):
        shifted = tuple(Point(x.d+diff, tuple(j+diff if j > pivot else j for j in x.high),
                              x.flag, x.cell) for x in tail)
        tail = block + (mixed,) + shifted
    return f[:pos+1] + tail


def check_forests():
    queue = deque()
    for m in range(7):
        f = (Point(0, flag=True), Point(1, (1,)), Point(2, (2,)*m))
        assert render(f) == step(S, m)
        queue.append(f)
    seen = set(queue)
    while queue and counts['forest'] < 24000:
        f = queue.popleft()
        if not f:
            continue
        t = render(f)
        matrix = projection(t)
        for n in range(3):
            child = forest_step(f, n)
            raw = step(t, n)
            assert render(child) == raw
            if not isinstance(t[-1], Flag):
                assert local_pointers(projection(raw)) == local_pointers(bm(matrix, n))
            counts['forest'] += 1
            if len(raw) <= 14 and child not in seen:
                seen.add(child)
                queue.append(child)


def prefix(t, length):
    assert len(t) >= length
    # Each suffix column takes [0], or [0][0] for a flag.
    return t[:length]


def peel(t):
    return prefix(step(t, 1), len(t))


def seek(t, p, row):
    for _ in range(500000):
        if len(t[-1]) == row + 1 and t[-1][-1] == p:
            return t
        t = peel(t)
    raise AssertionError('test bound exceeded')


def prepare(t, k, b, w, h):
    tip = len(t)
    while t[-1][0] != b:
        t = peel(t)
    assert t[-1][1] == b
    t = seek(t, 1, 1)
    assert t[-1] == (b, 1)
    t = prefix(step(t, 1), tip+2)
    assert t[tip-1:] == ((b,), Flag(tip), (tip, tip))
    t = peel(peel(t))
    assert t[-1] == (b,)
    t = prefix(step(t, 1), len(t) + w-b)
    assert k-1 in ancestors(projection(t))[h-1][-1]
    counts['prepared'] += 1
    return t, tip


def embed(u, start, b):
    return tuple(moved(c, 1, start-1) if c else (b,) for c in u)


def call(t, k, b, start, u, y, h):
    t = seek(t, k, 0)
    delta = len(t)-k
    k, b, start = k+delta, b+delta, start+delta
    t = prefix(step(t, 1), start+len(u)-1)
    target = y + ((), ())
    assert t[start-1:] == embed(u, start, b)
    for _ in range(100):
        if u == target:
            break
        if u == G:
            n = max(map(len, target))
        else:
            n = next(n for n in range(12) if step(u, n) >= target)
        u = step(u, n)
        t = step(t, n)
        assert t[start-1:] == embed(u, start, b)
    assert u == target and t[-1] == (b,)
    t = peel(t)
    assert t[-1] == t[b-1]
    assert k-1 in ancestors(projection(t))[h-1][-1]
    counts['calls'] += 1
    return t, k, b, start, u[:-1]


def check_calls():
    choices = [((), (1,)*i) for i in (7, 4, 3, 2, 1)] + [((),)*i for i in (3, 2, 0)]
    for h in range(2, 7):
        base = step(step(S, h), 6)
        assert base == G + ((1, 1),) + tuple((j,)*h for j in range(3, 9))
        for k, b, w in ((5, 6, 8), (5, 7, 8)):
            t, start = prepare(base, k, b, w, h)
            for level in (None, 1, h-1):
                a, p, q, at = t, k, b, start
                if level is not None:
                    # Copy an already stored interval across a declaration,
                    # stopping inside the next chain in the copied block.
                    pivot = 4
                    a = seek(a, pivot, level)
                    gap = len(a)-pivot
                    a = step(a, 1)
                    p, q, at = k+gap, b+gap, start+gap
                    counts['moved'] += 1
                u = G
                for y in choices:
                    a, p, q, at, u = call(a, p, q, at, u, y, h)


# Compile only the five pure upstream modules. The harness checks the global
# path and then reads tab-separated, independently generated examples.
HARNESS = r'''
#![allow(dead_code)]
mod types;
mod height;
mod display;
mod compare;
mod fs;
use std::io::{self, BufRead};
use display::from_display as parse;
fn main() {
    let mut x = parse("(0)(1^(2^(3)))").unwrap();
    for k in [PATH] { x = fs::expand(&x, k); }
    assert_eq!(x, parse("(0)(1^(2))(1,1)(3^(4))").unwrap());
    let mut count = 0;
    for line in io::stdin().lock().lines() {
        let line = line.unwrap();
        let mut fields = line.split('\t');
        let before = parse(fields.next().unwrap()).unwrap();
        let n = fields.next().unwrap().parse::<i64>().unwrap();
        let after = parse(fields.next().unwrap()).unwrap();
        assert_eq!(fs::expand(&before, n), after);
        assert!(compare::compare(&after, &before).is_lt());
        count += 1;
    }
    println!("Rust path from family(4) and {} distinct steps checked", count);
}
'''


def check_original(source):
    with tempfile.TemporaryDirectory() as temp:
        build = Path(temp)
        for name in ('types', 'height', 'display', 'compare', 'fs'):
            (build / f'{name}.rs').symlink_to((source / f'{name}.rs').resolve(strict=True))
        (build/'main.rs').write_text(HARNESS.replace('[PATH]', str(list(PATH))))
        subprocess.run(['rustc', '--edition=2021', '-O', 'main.rs'], cwd=build, check=True)
        with (build/'test.tsv').open('w+') as cases:
            for t, n, output in examples:
                print(show(t), n, show(output), sep='\t', file=cases)
            cases.seek(0)
            subprocess.run([build/'main'], stdin=cases, check=True)


if __name__ == '__main__':
    check_forests()
    check_calls()
    print(show(S), dict(counts), flush=True)
    if len(sys.argv) == 2:
        check_original(Path(sys.argv[1]))
