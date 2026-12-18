from math import isqrt


SCALE = 1 << 80


class I:
    def __init__(self, lower, upper=None, *, raw=False):
        self.lo = lower if raw else lower*SCALE
        self.hi = self.lo if upper is None else upper if raw else upper*SCALE

    def __add__(self, other):
        if not isinstance(other, (I, int)):
            return NotImplemented
        other = as_interval(other)
        return I(self.lo+other.lo, self.hi+other.hi, raw=True)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo, raw=True)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        if not isinstance(other, (I, int)):
            return NotImplemented
        other = as_interval(other)
        products = [a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return I(min(products)//SCALE, -(-max(products)//SCALE), raw=True)

    __rmul__ = __mul__

    def __truediv__(self, other):
        if not isinstance(other, (I, int)):
            return NotImplemented
        other = as_interval(other)
        assert other.lo*other.hi > 0, other
        floors = [a*SCALE//b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        ceils = [-((-a*SCALE)//b) for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return I(min(floors), max(ceils), raw=True)

    def __rtruediv__(self, other):
        return as_interval(other)/self

    def sqrt(self):
        assert self.lo >= 0
        root = isqrt(self.hi*SCALE)
        return I(isqrt(self.lo*SCALE), root+(root**2 != self.hi*SCALE), raw=True)

    def mid(self):
        return I((self.lo+self.hi)//2, raw=True)

    def hull(self, other):
        return I(min(self.lo, other.lo), max(self.hi, other.hi), raw=True)

    def inside(self, other):
        return other.lo < self.lo and self.hi < other.hi

    def sign(self):
        return 1 if self.lo > 0 else -1 if self.hi < 0 else 0

    def __repr__(self):
        return f'[{self.lo}/{SCALE},{self.hi}/{SCALE}]'


def as_interval(value):
    return value if isinstance(value, I) else I(value)


class Jet:
    def __init__(self, coefficients):
        self.co = coefficients

    def promote(self, other):
        return other if isinstance(other, Jet) else Jet([as_interval(other)]+[I(0)]*(len(self.co)-1))

    def __add__(self, other):
        return Jet([a+b for a,b in zip(self.co, self.promote(other).co)])

    __radd__ = __add__

    def __neg__(self):
        return Jet([-a for a in self.co])

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        other = self.promote(other)
        return Jet([sum(self.co[j]*other.co[k-j] for j in range(k+1)) for k in range(len(self.co))])

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.promote(other)
        out = []
        for k, coefficient in enumerate(self.co):
            out.append((coefficient-sum(out[j]*other.co[k-j] for j in range(k)))/other.co[0])
        return Jet(out)

    def __rtruediv__(self, other):
        return self.promote(other)/self

    def sqrt(self):
        out = [self.co[0].sqrt()]
        for k in range(1,len(self.co)):
            out.append((self.co[k]-sum(out[j]*out[k-j] for j in range(1,k)))/(2*out[0]))
        return Jet(out)


VALUES = (-I(9)/4, I(-2), I(4))


def collar_rhs(z, state, values):
    t, big_b = state[:2]
    b = z*big_b
    a = (1-b*b).sqrt()
    c = (1-9*z*z).sqrt()
    curvature = -4*t*a-c*big_b
    ac = a*c
    result = [(1-t*t)*big_b/ac, -4*t*a/c]
    for index, value in enumerate(values):
        f, big_d = state[2+2*index:4+2*index]
        potential = curvature*curvature+(4*a*a+(value-4))*(1-t*t)+big_b*big_b
        result.extend((big_d/ac, (4*t*b*z*big_d-potential*f)/ac))
    return result


def collar(t0, values):
    order = 48
    z = Jet([I(0), I(1)]+[I(0)]*(order-1))
    state = [[t0], [-2*t0]]
    for value in values:
        state.extend(([I(1)], [-(8*t0*t0+value*(1-t0*t0))/2]))
    for k in range(1,order+1):
        previous = collar_rhs(Jet(z.co[:k]), [Jet(row) for row in state], values)
        for index, row in enumerate(state):
            row.append(previous[index].co[k-2]/k if index % 2 == 0 and k >= 2 else I(0))
        current = collar_rhs(Jet(z.co[:k+1]), [Jet(row) for row in state], ())
        state[1][k] = current[1].co[k]/(k+2)
        current = collar_rhs(Jet(z.co[:k+1]), [Jet(row) for row in state], values)
        for index in range(3,len(state),2):
            state[index][k] = current[index].co[k]/(k+2)
    z0 = I(1)/32
    def evaluate(row):
        result = I(0)
        for coefficient in reversed(row):
            result = result*z0+coefficient
        return result+I(-1,1)/(1 << (order-6))
    t, big_b, *spectral = map(evaluate,state)
    b = z0*big_b
    result = [(1-b*b).sqrt(), b, t, 3*z0, (1-9*z0*z0).sqrt()]
    for index, value in enumerate(values):
        result.extend((spectral[2*index], z0*spectral[2*index+1]))
    return result


def field(state, values):
    a,b,t,sine,cosine = state[:5]
    quot = 3*cosine/sine
    curvature = -4*t*a-quot*b
    result = [-b*curvature, a*curvature, (1-t*t)*b, 3*cosine*a, -3*sine*a]
    slope = -4*t*b+quot*a
    ratio = 3*b/sine
    for index, value in enumerate(values):
        f,d = state[5+2*index:7+2*index]
        potential = curvature*curvature+(4*a*a+(value-4))*(1-t*t)+ratio*ratio
        result.extend((d, -slope*d-potential*f))
    return result


def jacobian(state, values):
    columns = [field([Jet([entry,I(int(i==j))]) for i,entry in enumerate(state)], values)
               for j in range(len(state))]
    return [[column[i].co[1] for column in columns] for i in range(len(state))]


def derivatives(state, values, order):
    rows = [[entry] for entry in state]
    for k in range(1,order+1):
        outputs = field([Jet(row) for row in rows],values)
        for row, output in zip(rows,outputs):
            row.append(output.co[k-1]/k)
    return rows


def advance(state, step, values):
    span = I(0).hull(step)
    initial_rates = field(state,values)
    tube = [entry+span*rate+I(-1,1)/1024 for entry,rate in zip(state,initial_rates)]
    for _ in range(12):
        candidate = [entry+span*rate for entry,rate in zip(state,field(tube,values))]
        if all(new.inside(old) for new,old in zip(candidate,tube)):
            break
        tube = [new.hull(old)+I(-1,1)/1024 for new,old in zip(candidate,tube)]
    else:
        raise ArithmeticError('unproved tube')
    assert tube[1].sign() == -1 and tube[3].sign() == 1
    midpoint = [entry.mid() for entry in state]
    delta = [entry-middle for entry,middle in zip(state,midpoint)]
    middle_rates = field(midpoint,values)
    matrix = jacobian(state,values)
    order = 7
    initial_jets = derivatives(state,values,order-1)
    remainder = derivatives(tube,values,order)
    output = []
    for i, (middle, rate) in enumerate(zip(midpoint,middle_rates)):
        enclosure = middle+step*rate+sum((int(i==j)+step*entry)*diff for j,(entry,diff) in enumerate(zip(matrix[i],delta)))
        term = remainder[i][order]
        for k in range(order-1,1,-1):
            term = initial_jets[i][k]+step*term
        output.append(enclosure+step*step*term)
    return output, tube, initial_jets, remainder


def shoot(t0, values):
    state = collar(t0,values)
    step = I(1)/512
    assert state[2].sign() == 1 and state[4].sign() == 1
    assert all(state[5+2*j].sign() == 1 for j in range(len(values)))
    longitude_phase = 0
    for k in range(830):
        new, tube, initial, remainder = advance(state,step,values)
        for j in range(len(values)):
            assert tube[5+2*j].sign() or tube[6+2*j].sign() == -1, (k,j,tube[5+2*j:7+2*j])
        if longitude_phase == 0:
            assert tube[4].sign() == 1 or tube[0].sign() == 1
            if new[4].sign() == -1:
                longitude_phase = 1
        elif longitude_phase == 1:
            assert tube[4].sign() == -1 or tube[0].sign() == -1
        if k == 829:
            assert longitude_phase == 1 and tube[0].sign() == -1
            assert state[2].sign() == 1 and new[2].sign() == -1
            def evaluate(index, time):
                result = remainder[index][-1]
                for coefficient in reversed(initial[index]):
                    result = coefficient+time*result
                return result
            slope = field(tube,values)[2]
            time = I(0).hull(step)
            for _ in range(5):
                middle = time.mid()
                updated = middle-evaluate(2,middle)/slope
                time = I(max(updated.lo,time.lo), min(updated.hi,time.hi), raw=True)
                assert time.lo <= time.hi
            end = [evaluate(i,time) for i in range(len(state))]
            assert all(end[5+2*j].sign() == -1 for j in range(len(values)))
            return k, end[4], end[5::2]
        state = new


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled, without -O or -OO')
    lower = I(8613017)/10**7
    upper = I(86130195)/10**8
    _, left, _ = shoot(I(lower.lo,raw=True), ())
    _, right, _ = shoot(I(upper.hi,raw=True), ())
    print('bracket center cosines:', left, right, flush=True)
    assert left.sign()*right.sign() == -1
    cell, _, speeds = shoot(lower.hull(upper), VALUES)
    print('event step:', cell, 'signed midpoint solutions:', *speeds, flush=True)
    print('PASS: embedded center shot, one node at each test value')
