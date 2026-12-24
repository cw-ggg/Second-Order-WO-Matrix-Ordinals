"""Finite steps of the marked BM4 orders in BMS-WO.md. Python 3.10+."""
from dataclasses import dataclass
from itertools import product

Column = tuple[int, ...]
Matrix = tuple[Column, ...]
Mark = tuple[int, Matrix]
Word = tuple[tuple[Column, Mark], ...]
BOTTOM: Mark = (0, ())
TOP: Mark = (2, ())


def ancestors(cols: Matrix) -> list[list[tuple[int, ...]]]:
    """Return strict ancestor chains, nearest first, checking legality."""
    rows: list[list[tuple[int, ...]]] = []
    if not cols:
        return rows
    height = len(cols[0])
    if not all(len(c) == height for c in cols):
        raise ValueError('nonrectangular matrix')
    for r in range(height):
        chains: list[tuple[int, ...]] = []
        for j, c in enumerate(cols):
            candidates = rows[-1][j] if r else range(j - 1, -1, -1)
            p = next((i for i in candidates if cols[i][r] < c[r]), None)
            chain = () if p is None else (p,) + chains[p]
            if c[r] != len(chain):
                raise ValueError(f'illegal entry at column {j}, row {r}')
            chains.append(chain)
        rows.append(chains)
    return rows


def plain_step(w: Word, copies: int) -> Word:
    """BM4. copies is the number of additional bad blocks."""
    if not w or w[-1][1] != BOTTOM or copies < 0:
        raise ValueError('need an unmarked last column and a natural index')
    cols = tuple(c for c, _ in w)
    a = ancestors(cols)
    last = cols[-1]
    r = max((i for i in range(len(last)) if a[i][-1]), default=-1)
    if r < 0:
        return w[:-1]
    b = a[r][-1][0]
    out = list(w[:-1])
    for k in range(1, copies + 1):
        for j in range(b, len(w) - 1):
            v, label = w[j]
            u = tuple(t + k * (last[i] - cols[b][i])
                      if i < r and (j == b or b in a[i][j]) else t
                      for i, t in enumerate(v))
            out.append((u, label))
    return tuple(out)


def marked_step(w: Word, y: Mark) -> Word:
    if not w or not BOTTOM <= y < w[-1][1]:
        raise ValueError('the new mark must be strictly smaller')
    c = w[-1][0]
    return w[:-1] + ((c, y), ((c[0] + 1,) + c[1:], BOTTOM))


def diagonal(height: int, width: int) -> Word:
    if height < 2 or width < 1:
        raise ValueError('need at least two rows and one column')
    return tuple(((i,) * height, TOP) for i in range(width))


def coefficient(seed_height: int, history: tuple[int, ...], *, bo: bool) -> Mark:
    """Construct an element of BO or SHO by an ordinary generation history."""
    if seed_height < 1:
        raise ValueError('a seed height is positive')
    w = (((0,) * seed_height, BOTTOM), ((1,) * seed_height, BOTTOM))
    for i in history:
        w = plain_step(w, i)
    cols = tuple(trim(c) for c, _ in w)
    if bo and any(len(c) > 2 for c in cols):
        raise ValueError('coefficient is outside BO')
    return (1, cols)

def trim(c: Column) -> Column:
    """Canonical zero-extended key for one column."""
    return c[:max((i + 1 for i, t in enumerate(c) if t), default=0)]


def order_key(w: Word) -> Word:
    """Compare across heights or identify equal elements of the union."""
    return tuple((trim(c), mark) for c, mark in w)


# A step is a copy count, None for bottom, or an ordinary BM4 seed and path.
Step = int | None | tuple[int, tuple[int, ...]]


def generate(height: int, width: int, history: tuple[Step, ...], *, bo: bool) -> Word:
    """Evaluate a D_h history. Use bo=True for B_2 and False for B_<omega."""
    w = diagonal(height, width)
    for arg in history:
        if isinstance(arg, int):
            w = plain_step(w, arg)
        else:
            y = BOTTOM if arg is None else coefficient(*arg, bo=bo)
            w = marked_step(w, y)
    return w


@dataclass(frozen=True)
class Point:
    depth: int
    header: tuple[int, ...]
    q: Mark = BOTTOM


def forest(w: Word) -> tuple[Point, ...]:
    """A pointer is its target depth + 1. Zero denotes an absent pointer."""
    a = ancestors(tuple(c for c, _ in w))
    out = []
    for j, (v, mark) in enumerate(w):
        header = tuple(w[row[j][0]][0][0] + 1 if row[j] else 0 for row in a[1:])
        out.append(Point(v[0], header))
        if mark != BOTTOM:
            out.append(Point(v[0] + 1, (v[0] + 1,), mark))
    return tuple(out)


def forest_step(f: tuple[Point, ...], arg: int | Mark) -> tuple[Point, ...]:
    leaf = f[-1]
    if leaf.q != BOTTOM:
        assert isinstance(arg, tuple) and arg < leaf.q
        rem = () if arg == BOTTOM else (Point(leaf.depth, leaf.header, arg),)
        return f[:-1] + rem + (Point(leaf.depth, f[-2].header),)
    assert isinstance(arg, int)
    if leaf.depth == 0:
        return f[:-1]
    r = max((j for j, v in enumerate(leaf.header) if v), default=-1)
    i = leaf.depth - 1 if r < 0 else leaf.header[r] - 1
    b = max(j for j, v in enumerate(f[:-1]) if v.depth == i and v.q == BOTTOM)
    root = f[b]
    if r < 0:
        return f[:b] + f[b:-1] * (arg + 1)
    R = f[b + 1:-1]
    mixed = leaf.header[:r] + root.header[r:]
    gap = leaf.depth - i

    def shift(x: int) -> int:
        return x if x <= i else x + gap

    H = R
    for _ in range(arg):
        moved = tuple(Point(shift(v.depth), tuple(map(shift, v.header)), v.q) for v in H)
        H = R + (Point(leaf.depth, mixed),) + moved
    return f[:b + 1] + H


def check() -> None:
    # Finite samples, never a termination test for the full relation.
    zero = coefficient(1, (0, 0), bo=True)
    one = coefficient(1, (0,), bo=True)
    omega = coefficient(1, (), bo=True)
    eps = coefficient(2, (), bo=True)
    buchholz = coefficient(3, (), bo=False)
    assert BOTTOM < zero < one < omega < eps < buchholz < TOP
    assert coefficient(3, (2,), bo=True) == coefficient(4, (1, 2), bo=False)
    try:
        coefficient(3, (), bo=True)
    except ValueError:
        pass
    else:
        raise AssertionError('BO cannot be a member of itself')
    for h, w in product(range(2, 7), range(1, 8)):
        direct = generate(h, w, (), bo=False)
        cut = generate(h+1, 2, (None, 0), bo=False)
        child = plain_step(cut, w-1)
        assert order_key(direct) == order_key(child) < order_key(cut)
        marked = generate(h, w, ((3, ()), 0, (2, ())), bo=False)
        assert order_key(marked) < order_key(direct)
    seen: set[Word] = set()
    pending = {diagonal(h, k) for h, k in product((2, 3, 4), (1, 2, 3, 4))}
    ticks = ordinary = 0
    for _ in range(10):
        next_layer = set()
        for w in pending - seen:
            seen.add(w)
            if not w:
                continue
            f = forest(w)
            if w[-1][1] == BOTTOM:
                children = [(n, plain_step(w, n)) for n in range(3)]
                ordinary += len(children)
            else:
                children = [(x, marked_step(w, x)) for x in (BOTTOM, zero, omega, eps)
                            if x < w[-1][1]]
                ticks += len(children)
            for arg, child in children:
                assert child < w
                assert forest(child) == forest_step(f, arg)
                if len(child) <= 10:
                    next_layer.add(child)
            next_layer.add(w[:-1])
        pending = next_layer
    print(f'{len(seen)} words, {ticks} marked steps, {ordinary} ordinary steps checked')


if __name__ == '__main__':
    check()
