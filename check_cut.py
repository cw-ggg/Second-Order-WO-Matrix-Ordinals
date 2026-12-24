"""Check the finite BM4 paths used for the upper bound in Section 5."""
from marked_bms import ancestors, plain_step, BOTTOM, Matrix

E: Matrix = ((0, 0, 0), (1, 1, 1), (1, 1, 0), (2, 2, 1))


def step(m: Matrix, n: int) -> Matrix:
    out = tuple(c for c, _ in plain_step(tuple((c, BOTTOM) for c in m), n))
    assert out < m
    ancestors(out)
    return out


def peel(m: Matrix) -> Matrix:
    """Expose the first column of the first copy."""
    assert m[-1][0] > 0
    return step(m, 1)[:len(m)]


def up(m: Matrix) -> Matrix:
    """Descend by BM4 steps until the last column copies its depth parent."""
    d = m[-1][0]
    while m[-1][0] == d:
        m = peel(m)
    return m


def check_initial() -> None:
    m = ((0, 0, 0), (1, 1, 1), (2, 2, 2))
    path = [221, 220, 211, 210, 200, 111]
    for c in path:
        m = peel(m)
        assert m[-1] == tuple(map(int, str(c)))
    assert step(m, 1) == E
    for n in range(8):
        assert step(E, n) == E[:2] + tuple((j, j, 0) for j in range(1, n + 2))


def prepare(m: Matrix, k: int, t: int, endpoint: int) -> tuple[Matrix, int, int]:
    # k is a fresh slot. t is a higher-row descendant with at least one
    # intermediate higher-row ancestor. endpoint is inside the running chain.
    a = ancestors(m)
    b = a[0][t][0]
    assert k in a[1][b] and t in a[1][endpoint] and endpoint < len(m) - 1
    assert m[0:2] == E[0:2] and 0 in a[1][t]
    u = up(m)
    while u[-1][0] > m[t][0]:
        u = up(u)
    assert u[-1] == m[t] and u[:-1] == m[:-1]
    while u[-1][1] > 1:
        u = peel(u)
    assert ancestors(u)[1][-1][0] == 0
    start = len(u) - 1
    u = step(u, 1)[:start + 3]
    d = m[t][0]
    assert u[start:] == ((d, 0, 0), (d+1, 1, 1), (d+1, 1, 0))
    u = up(u)
    assert u[-1] == (d, 0, 0)
    assert ancestors(u)[0][-1][0] == b
    new_b = len(u) - 1
    out = step(u, 1)[:new_b + endpoint - b + 1]
    assert out[new_b:] == m[b:endpoint + 1]
    assert k in ancestors(out)[1][-1]
    return out, start, b


def invoke(m: Matrix, k: int, start: int, b: int, first: bool, n: int):
    # Call the stored rank-one object, keeping the whole record until it is used.
    a = ancestors(m)
    assert k in a[0][-1]
    while any(m[-1][1:]) or ancestors(m)[0][-1][0] != k:
        m = peel(m)
    dest = len(m)-1
    offset = dest-k
    old_length = 2 if first else n + 2
    u = step(m, 1)[:start + offset + old_length]
    new_start = start + offset
    # Demonstrate a concrete descending choice. The clocks are forests of
    # n+1 identical roots. First unroll the pair into an ordinary diagonal.
    if first:
        u = step(u, 1)
        u = peel(u)
        u = step(u, n + 1)
    else:
        assert len(u) == new_start + n + 2
    assert u[new_start:] == ((m[start][0], 0, 0),)*(n+2)
    assert ancestors(u)[0][-1][0] == b + offset
    out = peel(u)
    assert out[-1] == m[b]
    assert dest in ancestors(out)[1][-1]
    assert all(i in ancestors(out)[1][-1] for i in a[1][k])
    return out, dest, new_start, b + offset


def check() -> None:
    check_initial()
    cases = calls = 0
    for depth in range(7, 12):
        m = step(E, depth)
        for k in range(3, len(m)-4):
            for t in range(k+2, len(m)-2):
                for endpoint in range(t+1, len(m)-1):
                    out, start, b = prepare(m, k, t, endpoint)
                    cases += 1
                    slot = k
                    for n in range(4, -1, -1):
                        out, slot, start, b = invoke(out, slot, start, b, n == 4, n)
                        calls += 1
    print(f'{cases} allocations and {calls} successive calls checked')

# Comparison of Section 5.1's forest operation with uncompressed BM4.
# The middle component is the depth of a high parent plus one, or zero.
FlagForest = tuple[tuple[int, int, bool], ...]


def compressed(m: Matrix) -> FlagForest:
    if not m:
        return ()
    a = ancestors(m)
    out = []
    j = 0
    while j < len(m):
        d, e, r = m[j]
        assert r == 0
        assert all(not m[p][2] for p in a[0][j])
        pointed = m[a[1][j][0]][0] + 1 if e else 0
        flag = j + 1 < len(m) and m[j+1][2] > 0
        if flag:
            assert e == 0 and m[j+1] == (d+1, 1, 1)
        out.append((d, pointed, flag))
        j += 2 if flag else 1
    return tuple(out)


def compressed_step(f: FlagForest, n: int) -> FlagForest:
    d, e, flag = f[-1]
    if flag:
        return f[:-1] + tuple((d+i, d+i if i else 0, False) for i in range(n+1))
    if not d:
        return f[:-1]
    pivot = e - 1 if e else d - 1
    b = max(k for k, (i, _, _) in enumerate(f[:-1]) if i == pivot)
    if not e:
        return f[:b] + f[b:-1] * (n+1)
    rest = f[b+1:-1]
    tail = rest
    for _ in range(n):
        lifted = tuple((i+d-pivot, t+d-pivot if t > pivot else t, flag)
                       for i, t, flag in tail)
        tail = rest + ((d, f[b][1], f[b][2]),) + lifted
    return f[:b+1] + tail


def check_forests() -> None:
    from collections import deque
    queue = deque(step(E, n) for n in range(6))
    visited = set(queue)
    tests = flags = 0
    while queue and tests < 30000:
        m = queue.popleft()
        if not m:
            continue
        f = compressed(m)
        for n in range(3):
            new = step(m, n)
            assert compressed(new) == compressed_step(f, n)
            tests += 1
            flags += f[-1][-1]
            if len(new) <= 16 and new not in visited:
                visited.add(new)
                queue.append(new)
    print(f'{tests} compressed forest steps checked, {flags} at flags')


def check_nondiagonal() -> None:
    # Generate non-diagonal chains by opening a block at an intermediate
    # ancestor and stopping at the copy of a later descendant. Step at a
    # new, now much deeper, endpoint. All slots stay above the seed prefix.
    total = 0
    for depth in range(8, 13):
        base = step(E, depth)
        for pivot in range(3, len(base)-6):
            a = base
            while ancestors(a)[1][-1][0] != pivot:
                a = peel(a)
            for copies in (1, 2):
                m = step(a, copies)
                chain = list(reversed(ancestors(m)[1][-1]))
                for v in range(2, len(chain)-3):
                    k, t, end = chain[v], chain[v+2], chain[-1]
                    out, start, b = prepare(m, k, t, end)
                    for n in (2, 1, 0):
                        out, k, start, b = invoke(out, k, start, b, n == 2, n)
                    total += 1
    print(f'{total} non-diagonal allocations followed by three calls each checked')


def local_descent(v: Matrix, target: Matrix) -> list[int]:
    """Choose a path inside one clock by the ordinary BM4 comparison theorem."""
    assert target <= v
    path = []
    while target != v:
        for i in range(50):  # A test bound for the small examples below.
            child = step(v, i)
            if child >= target:
                break
        else:
            raise AssertionError('no covering child in the sample')
        path.append(i)
        v = child
    return path


def check_clocks() -> None:
    # Move through nontrivial two-row terms, including the ranks epsilon_0
    # and omega. The second and third calls have nonempty local paths.
    zero = (0, 0, 0)
    terms = [step(E[:2], 2), (zero, (1, 1, 0)), (zero, (1, 0, 0)), (zero,)*4, ()]
    for n in (7, 10, 13):
        m = step(E, n)
        k = 3
        m, start, b = prepare(m, k, 5, len(m)-2)
        local = E[:2]
        for y in terms:
            while any(m[-1][1:]) or ancestors(m)[0][-1][0] != k:
                m = peel(m)
            dest = len(m)-1
            offset = dest-k
            start += offset
            b += offset
            k = dest
            u = step(m, 1)[:start + len(local)]
            d = u[b][0] + 1
            goal = y + (zero, zero)
            for count in local_descent(local, goal):
                u = step(u, count)
            assert u[start:] == tuple((a+d, e, r) for a, e, r in goal)
            assert ancestors(u)[0][-1][0] == b
            m = peel(u)
            assert k in ancestors(m)[1][-1]
            assert m[-1] == m[b]
            local = goal[:-1]
    print('15 successive calls using nontrivial two-row clocks checked')


if __name__ == '__main__':
    check()
    check_forests()
    check_nondiagonal()
    check_clocks()
