from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from math import factorial
from pathlib import Path
import sys


UNIT = 1 << 192
HASH = '19878a49c34556f9fc499cac1cdd35555a6a2da575340bf5d7ee9bfc5f2c404a'


def ceildiv(top, bottom):
    return -((-top) // bottom)


def point(value):
    value = Fraction(value)
    top = value.numerator * UNIT
    return top // value.denominator, ceildiv(top, value.denominator)


def add(left, right):
    return left[0] + right[0], left[1] + right[1]


def neg(value):
    return -value[1], -value[0]


def times(left, right):
    products = [entry * other for entry in left for other in right]
    return min(products) // UNIT, ceildiv(max(products), UNIT)


def div(value, denominator):
    return value[0] // denominator, ceildiv(value[1], denominator)


def mag(value):
    return max(abs(value[0]), abs(value[1]))


def arctan(reciprocal):
    total = sum(Fraction((-1)**index, (2*index+1)*reciprocal**(2*index+1))
                for index in range(100))
    return point(total)[0], point(total + Fraction(1, 201*reciprocal**201))[1]


PI = add(times(point(16), arctan(5)), neg(times(point(4), arctan(239))))
A = div(PI, 6)
ZERO = point(0)
assert 3 * UNIT < PI[0] and PI[1] < 4 * UNIT


@lru_cache(maxsize=16384)
def wave(phase):
    phase %= 4
    if phase.denominator == 1:
        return (ZERO, point(1), ZERO, point(-1))[phase.numerator], (
            point(1), ZERO, point(-1), ZERO)[phase.numerator]
    quarter = phase // 1
    angle = times(div(PI, 2), point(phase - quarter))
    square = times(angle, angle)
    sine, cosine = angle, point(1)
    sin_term, cos_term = sine, cosine
    for index in range(1, 65):
        sin_term = div(times(neg(square), sin_term), (2*index)*(2*index+1))
        cos_term = div(times(neg(square), cos_term), (2*index)*(2*index-1))
        sine, cosine = add(sine, sin_term), add(cosine, cos_term)
    sine, cosine = add(sine, (-1, 1)), add(cosine, (-1, 1))
    return ((sine, cosine), (cosine, neg(sine)), (neg(sine), neg(cosine)),
            (neg(cosine), sine))[quarter]


def waves(angular, frequencies):
    result = []
    for frequency in range(1, frequencies+1):
        sine, cosine = wave((angular*frequency) % 4)
        result.append((sine, times(cosine, times(div(PI, 2), point(frequency)))))
    return result


def verify(panel, rows, degree, frequencies, lo, hi, scale):
    bounds = [[0]*3 for _ in range(3)]
    for order, frequency, coeff in rows:
        extension = ceildiv(mag(coeff)*9**order, 8**order)
        radial = order**2 * scale
        angular = 2*frequency
        for ds, dv in ((0,0), (0,1), (1,0), (1,1), (0,2), (2,0)):
            factor = radial**ds * angular**dv
            bounds[ds][dv] += ceildiv(extension*factor.numerator, factor.denominator)
    for ds, dv in ((0,0), (0,1), (1,0), (1,1), (0,2), (2,0)):
        assert bounds[ds][dv] + UNIT <= 32*UNIT, (panel, ds, dv, ceildiv(bounds[ds][dv], UNIT))

    @lru_cache(maxsize=512)
    def amplitudes(radial):
        basis = [point(1), point(radial)]
        twice = point(2*radial)
        for order in range(2, degree+1):
            basis.append(add(times(twice, basis[-1]), neg(basis[-2])))
        accum = [ZERO]*frequencies
        for order, frequency, coeff in rows:
            idx = frequency - 1
            accum[idx] = add(accum[idx], times(coeff, basis[order]))
        return accum

    @lru_cache(maxsize=512)
    def trig(angular):
        return waves(angular, frequencies)

    def pad(value, ds, dv, radial_half, angular_half):
        margin = bounds[ds+1][dv]*radial_half/scale + bounds[ds][dv+1]*angular_half
        if dv == 0:
            margin += Fraction(A[1])*angular_half
        radius = ceildiv(margin.numerator, margin.denominator)
        return add(value, (-radius, radius))

    boxes = [(lo, hi, Fraction(0), Fraction(7, 8), 0),
             (lo, hi, Fraction(7, 8), Fraction(1), 0)]
    count = 0
    while boxes:
        rlo, rhi, vlo, vhi, depth = boxes.pop()
        radial, angular = (rlo+rhi)/2, (vlo+vhi)/2
        radial_half, angular_half = (rhi-rlo)/2, (vhi-vlo)/2
        xpos, ypos, xslope, yslope = times(A, point(angular)), ZERO, A, ZERO
        for idx, (amp, (sine, derivative)) in enumerate(zip(amplitudes(radial), trig(angular))):
            if idx % 2:
                xpos = add(xpos, times(amp, sine))
                xslope = add(xslope, times(amp, derivative))
            else:
                ypos = add(ypos, times(amp, sine))
                yslope = add(yslope, times(amp, derivative))
        xpos = pad(xpos, 0, 0, radial_half, angular_half)
        ypos = pad(ypos, 0, 0, radial_half, angular_half)
        xslope = pad(xslope, 0, 1, radial_half, angular_half)
        yslope = pad(yslope, 0, 1, radial_half, angular_half)
        if (xslope[0] + 2*yslope[0] >= UNIT//4 and mag(ypos) <= 2*UNIT
            and (mag(xpos) <= A[0] - UNIT//32 if vhi <= Fraction(7,8)
                 else xslope[0] >= UNIT//4 and xpos[0] >= 0)):
            count += 1
            continue
        assert depth < 28, (panel, radial, angular, xpos, ypos, xslope, yslope)
        if bounds[1][1]*radial_half/scale > (bounds[0][2]+UNIT)*angular_half:
            boxes.extend(((rlo, radial, vlo, vhi, depth+1), (radial, rhi, vlo, vhi, depth+1)))
        else:
            boxes.extend(((rlo, rhi, vlo, angular, depth+1), (rlo, rhi, angular, vhi, depth+1)))
    print(f'panel {panel}: {count} boxes', flush=True)


def main(path):
    assert __debug__
    source = Path(path).read_bytes()
    assert sha256(source).hexdigest() == HASH
    lines = source.splitlines()
    angular, degree, size = map(int, lines[0].split())
    edges = [Fraction(edge.decode()) for edge in lines[1].split()]
    assert len(edges) == size and edges[0] == -48 and edges[-1] == 38
    groups = [[] for _ in edges]
    seen = set()
    for line in lines[2:]:
        panel, order, frequency, integer = map(int, line.split())
        assert 0 <= panel < size and 0 <= order <= (degree if panel else 0)
        assert 0 < frequency < 2*angular and (panel, order, frequency) not in seen
        seen.add((panel, order, frequency))
        groups[panel].append((order, frequency, point(Fraction(integer, 10**51))))
    assert 2**130 * UNIT < factorial(130)
    verify(0, groups[0], degree, 2*angular-1, Fraction(0), Fraction(0), Fraction(1))
    for panel in range(1, size):
        width = edges[panel]-edges[panel-1]
        assert width >= Fraction(3, 8)
        verify(panel, groups[panel], degree, 2*angular-1, -Fraction(257,256),
               Fraction(257,256), 2/width)
    print('PASS: projection >= 1/4; |y| <= 2; core gap >= 1/32; wall x_v >= 1/4')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('assertions must be enabled')
    main(sys.argv[1])
