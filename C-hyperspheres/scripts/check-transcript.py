from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import sys


def check(lines):
    markers = ['constant bounds passed', 'All exact inequalities passed.',
               'PASS: embedded center shot, one node at each test value',
               'PASS: limiting positive half y(v) >= v/2; 86130181 < 10^8 tanh(y(1)) < 86130183',
               'PASS: projection >= 1/4; |y| <= 2; core gap >= 1/32; wall x_v >= 1/4',
               'PASS all panels, tails and seams', 'PASS, finite cells 1314, frozen cells 6',
               'covered 119987 leaves in 239891 attempts', 'PASS: both moment tests',
               'PASS: all certificate processes exited successfully']
    for marker in markers:
        if lines.count(marker) != 1:
            raise ValueError(marker)
    result = '625c36089116c60917cc743c992242a7c39b6724e0810c1526319ab7d5929648  result'
    assert 'e0a2f53ff3daedce4d0444e436d037a5822b0850196e2cf3ae26af0d91fb1db2  grid' in lines
    start = lines.index(result) + 1
    table = lines[start:start + 25]
    assert sha256(('\n'.join(table)+'\n').encode()).hexdigest() == result.split()[0]
    columns = [list(map(int, row.split())) for row in table[:24]]
    assert [row[0] for row in columns] == list(range(24))
    assert [max(row[index] for row in columns) for index in (6, 7, 8)] == [996441674764, 21165858627158, 589820607637777]
    assert table[-1] == 'limit L2 in units 10^-45: 1 404 95 168446'
    bounds = {'B': (3, 2, 7), 'b': (6, 8), 'c': (23, 110), 'h': (1, 5, 67),
              'p': (127, 70, 327), 'R': (3, 8, 60), 'e1': (2, 12, 95),
              'e2': (7, 41, 709), 'e3': (6, 71, 1702), 'e4': (7, 58, 1655),
              'e5': (2, 15, 483)}
    for field, limits in bounds.items():
        rows = [line.split() for line in lines if line.startswith(field+' ') and ' sum ' in line]
        assert len(rows) == 1 and rows[0][4] == 'sum'
        for position, limit in enumerate(limits, 1):
            value = Fraction(rows[0][position])
            assert 0 <= value and value + Fraction(1, 10**8) < limit, (field, position, value)
    print('PASS: published grid, defect limits and coefficient maxima')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    check(Path(sys.argv[1]).read_text().splitlines())
