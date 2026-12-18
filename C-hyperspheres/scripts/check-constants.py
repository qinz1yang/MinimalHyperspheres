from fractions import Fraction as Q
from math import factorial


def partial(argument, count, sign):
    return sum(sign**index * argument**(2*index+1) / (2*index+1)
               for index in range(count))


def binary(text):
    return Q(float.fromhex(text))


pi_low = 16*partial(Q(1, 5), 20, -1) - 4*partial(Q(1, 239), 21, -1)
pi_high = 16*partial(Q(1, 5), 21, -1) - 4*partial(Q(1, 239), 20, -1)
assert binary('0x1.921fb54442d18p1') < pi_low < pi_high < binary('0x1.921fb54442d19p1')
ln_low = 2*partial(Q(1, 3), 24, 1)
ln_high = ln_low + 3*Q(1, 3)**49
assert binary('0x1.62e42fefa39efp-1') < ln_low < ln_high < binary('0x1.62e42fefa39f0p-1')
assert 1074*ln_high < 746 and 1024*ln_high < 710
assert 126 > 181*ln_high
assert 10**5 * 64**8 * Q(1, 2)**181 < Q(9, 10**25)
assert Q(3, 2)**26/factorial(26) < Q(9, 10**21)
assert 2*Q(7, 20)**17/factorial(17) < Q(9, 10**21)
assert 3*Q(1, 5)**33/33 < Q(9, 10**23)
print('constant bounds passed')
