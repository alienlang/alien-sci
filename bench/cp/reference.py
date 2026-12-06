"""Specialized reference kernels for the CP benchmark (no dependencies)."""
import sys
from pathlib import Path

MASK = (1 << 30) - 1
BOX = tuple(3 * (i // 27) + i % 9 // 3 for i in range(81))


def mix(h, x):
    return ((h ^ (x + 17)) * 65599) & MASK


def sudokus():
    puzzles = Path('bench/cp/sudoku.txt').read_text(encoding='ascii').splitlines()
    assert len(puzzles) == 200
    h = 1
    for puzzle in puzzles:
        assert len(puzzle) == 81 and puzzle.isdigit()
        values = [int(x) for x in puzzle]
        row, col, box = [0] * 9, [0] * 9, [0] * 9
        for i, x in enumerate(values):
            if x:
                bit = 1 << (x - 1)
                row[i // 9] |= bit
                col[i % 9] |= bit
                box[BOX[i]] |= bit

        def solve():
            v, best, options = -1, 10, 0
            for i, x in enumerate(values):
                if not x:
                    mask = 511 & ~(row[i // 9] | col[i % 9] | box[BOX[i]])
                    count = mask.bit_count()
                    if not count:
                        return False
                    if count < best:
                        v, best, options = i, count, mask
            if v < 0:
                return True
            r, c, b = v // 9, v % 9, BOX[v]
            while options:
                bit = options & -options
                options ^= bit
                values[v] = bit.bit_length()
                row[r] ^= bit
                col[c] ^= bit
                box[b] ^= bit
                if solve():
                    return True
                row[r] ^= bit
                col[c] ^= bit
                box[b] ^= bit
                values[v] = 0
            return False

        solved = solve()
        assert solved
        for i, x in enumerate(values):
            assert 1 <= x <= 9 and puzzle[i] in ('0', str(x))
            assert all(x != values[j] or (i // 9 != j // 9 and i % 9 != j % 9 and BOX[i] != BOX[j]) for j in range(i))
            h = mix(h, x)
    print('sudoku 200', h)


def check_queens(values):
    for i, x in enumerate(values):
        assert 0 <= x < len(values)
        assert all(x != values[j] and abs(x - values[j]) != i - j for j in range(i))


def queens():
    check_queens(list(range(1, 100, 2)) + list(range(0, 100, 2)))
    values, count, total = [0] * 11, 0, 0

    def visit(i, rows, left, right):
        nonlocal count, total
        if i == 11:
            check_queens(values)
            h = 1
            for x in values:
                h = mix(h, x)
            count += 1
            total = (total + h) & MASK
            return
        options = 2047 & ~(rows | left | right)
        while options:
            bit = options & -options
            options ^= bit
            values[i] = bit.bit_length() - 1
            visit(i + 1, rows | bit, (left | bit) << 1, (right | bit) >> 1)

    visit(0, 0, 0, 0)
    assert count == 2680
    print('queens 100', count, total)


def jobs():
    h = 1
    for i in range(200):
        a, b, c, d = [1 + i // power % 3 for power in (1, 3, 9, 27)]
        best = 11
        for w in range(7):
            for x in range(w + a, 7):
                for y in range(7):
                    for z in range(y + c, 7):
                        end = max(x + b, z + d)
                        if end < best and (w + a <= z or z + d <= w) and (x + b <= y or y + c <= x):
                            best = end
        assert best <= 10
        h = mix(h, best)
    print('job 200', h)


if __name__ == '__main__':
    {'sudoku': sudokus, 'queens': queens, 'job': jobs}[sys.argv[1]]()
