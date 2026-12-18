import hashlib
import sys
from decimal import Decimal as Num, getcontext, ROUND_CEILING
from fractions import Fraction
from math import comb, factorial, isqrt, lcm
from pathlib import Path

getcontext().prec = 70
getcontext().rounding = ROUND_CEILING
data = Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(data).hexdigest() == '19878a49c34556f9fc499cac1cdd35555a6a2da575340bf5d7ee9bfc5f2c404a'
lines = data.splitlines()
edges = [Fraction(word.decode()) for word in lines[1].split()]
panels = [[] for idx in edges]
for line in lines[2:]:
    panel, order, freq, coeff = map(int, line.split())
    panels[panel].append((order, freq, coeff))
grid = [list(map(int, line.split())) for line in Path(sys.argv[2]).read_text().splitlines()]
assert len(grid) == len(edges) == 24
omega = Num(11)/7
unit = 10**51

def upper(value):
    return Num(value.numerator)/value.denominator

def width(panel):
    return edges[panel]-edges[panel-1] if panel else Fraction(2)

def expanded(panel, center, half):
    if panel == -1:
        return {}, 1
    offset = (2*center-edges[panel]-edges[panel-1])/width(panel) if panel else Fraction(0)
    slope = 2*half/width(panel)
    den = lcm(offset.denominator, slope.denominator)
    base, step = int(offset*den), int(slope*den)
    basis = [[1], [base, step]]
    for order in range(2,65):
        prev, low = basis[-1], basis[-2]
        basis.append([2*base*val+2*step*other-den**2*old for val,other,old in
                      zip(prev+[0], [0]+prev, low+[0,0])])
    rows = {}
    for order,freq,coeff in panels[panel]:
        row = rows.setdefault(freq, [0]*65)
        factor = coeff*den**(64-order)
        for idx,val in enumerate(basis[order]):
            row[idx] += val*factor
    return rows, den**64

def seam(left,right,center,half,parts=1):
    if parts>1:
        pieces = [piece(left,right,center+half*Fraction(2*idx+1-parts,parts),half,parts) for idx in range(parts)]
        return {key:max(entry[key] for entry in pieces) for key in pieces[0]}
    return piece(left,right,center,half,1)

def piece(left,right,center,half,parts):
    low, first = expanded(left,center,half/parts)
    high, second = expanded(right,center,half/parts)
    diffs = []
    for freq in low.keys() | high.keys():
        for idx,(before,after) in enumerate(zip(low.get(freq,[0]*65),high.get(freq,[0]*65))):
            val = abs(after*first-before*second)
            if val:
                diffs.append((idx,freq,val))
    weights = [1,16,192,3000]
    bounds = {}
    for deriv in range(4):
        factors = [sum(comb(deriv,count)*weights[deriv-count]*parts**count*factorial(idx)//factorial(idx-count)
                       for count in range(min(idx,deriv)+1)) for idx in range(65)]
        for angular in range(4-deriv):
            for axis in range(2):
                total = sum(factors[idx]*freq**angular*val for idx,freq,val in diffs if freq%2==axis)
                bounds[axis,deriv,angular] = upper(Fraction(total,unit*first*second)/half**deriv)
    return bounds

def moments(panel, weighted):
    bounds = {}
    for deriv in range(4):
        for angular in range(4-deriv):
            for axis in range(2):
                total = sum(abs(coeff)*freq**angular*order**(2*deriv)*
                            (2**order*5**freq*4**(159-freq) if weighted else 1)
                            for order,freq,coeff in panels[panel] if freq%2==axis)
                bounds[axis,deriv,angular] = upper(Fraction(total,unit*(4**159 if weighted else 1))*(2/width(panel))**deriv)
    return bounds

class Bound:
    def __init__(self,val,ds=0,dv=0,delta=0,mixs=0,mixv=0):
        self.val,self.ds,self.dv,self.delta,self.mixs,self.mixv = map(Num,(val,ds,dv,delta,mixs,mixv))

    def __add__(self,other):
        return Bound(*(val+rhs for val,rhs in zip(vars(self).values(),vars(other).values())))

    def __mul__(self,other):
        if not isinstance(other,Bound):
            other = Bound(other)
        return Bound(self.val*other.val,self.ds*other.val+self.val*other.ds,
                     self.dv*other.val+self.val*other.dv,self.delta*other.val+self.val*other.delta,
                     self.mixs*other.val+self.ds*other.delta+self.delta*other.ds+self.val*other.mixs,
                     self.mixv*other.val+self.dv*other.delta+self.delta*other.dv+self.val*other.mixv)

    def compose(self,hyper):
        factor = Num(1)
        if hyper:
            assert self.val < 64
            for order in range(128,0,-1):
                factor = 1+self.val*factor/order
            factor += self.val**128*2/factorial(128)
        return Bound(1,self.ds,self.dv,self.delta,self.mixs+self.ds*self.delta,
                     self.mixv+self.dv*self.delta)*factor

def formula(base,change,weighted=False):
    def field(axis,deriv,angular,divide=0):
        def get(table,extra,more):
            return table.get((axis,deriv+extra,angular+more+divide),Num(0))*omega**(angular+more)
        return Bound(*(get(base,extra,more)+get(change,extra,more) for extra,more in [(0,0),(1,0),(0,1)]),
                     *(get(change,extra,more) for extra,more in [(0,0),(1,0),(0,1)]))
    shift,height = field(0,0,0),field(1,0,0)
    tx,ty = field(0,0,1)+Bound(omega/3),field(1,0,1)
    vx,vy = field(0,1,0),field(1,1,0)
    speed = tx*tx+ty*ty
    cross = tx*vy+ty*vx
    curve = tx*field(1,0,2)+ty*field(0,0,2)
    accel = tx*field(1,2,0)+ty*field(0,2,0)
    mixed = tx*field(1,1,1)+ty*field(0,1,1)
    trig = (shift*3).compose(weighted)
    wave = Bound(1,0,omega)*(Num(5)/4 if weighted else 1)
    gap = trig+wave*field(0,0,0,1)*3*trig
    sinx = wave*trig*2
    ch = height.compose(True)
    square = ch*ch
    jac = speed*square+cross*cross
    bend = (square+vx*vx+vy*vy)*curve+speed*accel+(tx*vx+ty*vy)*mixed*2
    num = gap*(square*bend+square*tx*(jac*4+cross*cross)+cross*jac*5)+square*jac*field(1,0,1,1)*sinx*3
    return num,gap,speed,jac

def wall_test():
    rows,den = expanded(1,Fraction(-45),Fraction(1))
    assert all(freq%2 for freq in rows)
    def at_wall(deriv,angular):
        return Fraction(sum(row[deriv]*factorial(deriv)*(-1)**(freq//2)*freq**angular
                            for freq,row in rows.items()),unit*den)
    pos,vel,acc,bend = at_wall(0,0),at_wall(1,0),at_wall(2,0),at_wall(0,2)
    assert max(map(abs,(pos,vel,acc,bend))) < Fraction(1,10**38)
    linear = -9*bend+2*pos+5*(vel/2+pos)+acc/2+2*vel
    assert 55 < linear*10**40 < 56
    assert Fraction(27,10)**45*5 > 10**20

wall_test()

def certify(panel,seams):
    idx,peak,gapmin,speedmin = grid[panel]
    assert idx == panel and min(peak,gapmin,speedmin)>0
    delta = {key:max(entry[key] for entry in seams) for key in seams[0]}
    num,gap,speed,jac = formula(moments(panel,False),delta)
    major = formula(moments(panel,True),{},True)[0].val
    tail = major*(Num(1)/2**224+Num(4**768)/5**768)
    norm = (Num(peak)/10**55+tail)*830+tail
    distance = upper(width(panel))*omega/448 if panel else Num(0)
    def lower(sample,field):
        error = field.ds*distance+field.dv/768+field.delta
        return sample*10**3-int((error*10**9).to_integral_value())
    gaplow,speedlow = lower(gapmin,gap),lower(speedmin,speed)
    assert gaplow>0 and speedlow>0,(panel,gaplow,speedlow)
    invgap,invjac = Num(10**9)/gaplow,Num(10**9)/speedlow
    factor = invgap*invjac*10**9/isqrt(speedlow*10**9)
    value = (norm+num.delta)*factor
    ds = (norm*224**2*upper(2/width(panel))+num.mixs)*factor+value*(gap.ds*invgap+jac.ds*invjac*3/2)
    dv = (norm*768*omega+num.mixv)*factor+value*(gap.dv*invgap+jac.dv*invjac*3/2)
    start = max(edges[panel-1],-46) if panel else 37
    root = 1+Fraction(start,1024)
    physical = upper(root**(-1024))
    print(panel,gaplow,speedlow,*(int((val*10**45).to_integral_value()) for val in
          (tail,norm,num.delta,value,ds,dv,physical*value,physical*(ds+value),physical*dv)),flush=True)
    return max(value,ds,dv)

def limiting_panel():
    index, peak, gapmin, speedmin = grid[0]
    assert index == 0 and min(peak,gapmin,speedmin)>0
    num,gap,speed,jac = formula(moments(0,False),{})
    major = formula(moments(0,True),{},True)[0].val
    tail = major*Num(4**768)/5**768
    mass = Num(peak)/10**55+2*tail
    gaplow = gapmin*1000-int((gap.dv/768*10**9).to_integral_value())
    speedlow = speedmin*1000-int((speed.dv/768*10**9).to_integral_value())
    assert gaplow>0 and speedlow>0
    invgap,invjac = Num(10**9)/gaplow,Num(10**9)/speedlow
    factor = invgap*invjac*10**9/isqrt(speedlow*10**9)
    value = mass*factor
    derivative = value*(768*omega+gap.dv*invgap+jac.dv*invjac*3/2)
    print('limit L2 in units 10^-45:', *(int((bound*10**45).to_integral_value()) for bound in (tail,mass,value,derivative)))
    assert value <= Num('1e-42') and derivative <= Num('3e-40')

joins = [seam(-1,1,Fraction(-45),Fraction(1))]
for panel in range(1,23):
    joins.append(seam(panel,panel+1,edges[panel],min(width(panel),width(panel+1))/512))
joins.append(seam(23,0,Fraction(36),Fraction(1),8))
results = [certify(0,[joins[-1]])]+[certify(panel,joins[panel-1:panel+1]) for panel in range(1,24)]
assert max(results) < Num('1e-30')
limiting_panel()
