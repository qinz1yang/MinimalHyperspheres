from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import sys


def check(path):
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    assert sha256(path.read_bytes()).hexdigest() == '19878a49c34556f9fc499cac1cdd35555a6a2da575340bf5d7ee9bfc5f2c404a'
    coefficients = {}
    with path.open() as source:
        next(source)
        next(source)
        for line in source:
            panel, degree, mode, numerator = map(int, line.split())
            if not panel and mode % 2:
                assert not degree and mode > 0
                coefficients[mode] = coefficients.get(mode, 0) + Fraction(numerator, 10**51)
    leading = coefficients[1]
    tail = sum(mode * abs(value) for mode, value in coefficients.items() if mode > 1)
    assert leading - tail > Fraction(1, 2)
    wall = sum(value * (-1)**(mode//2) for mode, value in coefficients.items())
    assert 1 < wall < 2
    term = total = Fraction(1)
    for order in range(1, 41):
        term *= 2 * wall / order
        total += term
    maximum = total + term / 8
    lower = (total - 1) / (total + 1)
    upper = (maximum - 1) / (maximum + 1)
    assert Fraction(86130181, 10**8) < lower < upper < Fraction(86130183, 10**8)
    print('PASS: limiting positive half y(v) >= v/2; 86130181 < 10^8 tanh(y(1)) < 86130183')


if __name__ == '__main__':
    check(Path(sys.argv[1]))
