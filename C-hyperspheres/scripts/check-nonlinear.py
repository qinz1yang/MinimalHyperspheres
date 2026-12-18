from fractions import Fraction as Rat

radius = Rat(1, 10**10)
shape = 128
speed = 1024
argument = shape * speed * radius
increment = (1 + argument)**5 - 1
inverse = 1 / (1 - increment)
gradient = 129 * radius
metric = 16 / (1 - argument)**2
metric_prime = 32 * shape * speed / (1 - argument)**3
slope = speed**2 * gradient**2 * metric
root_error = slope / (1 - slope)
flux = metric * gradient / (1 - slope)
flux_error = (metric - 16 + metric * root_error) * gradient
potential = 35 * shape**2
numerator_error = 5 * shape**2 * sum((1 + argument)**power - 1 - power * argument for power in (4, 5)) / argument
potential_error = (numerator_error + potential * increment) * inverse
remainder = (145 * flux_error + increment * inverse * flux
             + radius * (potential_error + (potential + potential_error) * root_error)
             + 5 * shape * speed * gradient**2 * metric / (1 - slope)
             + metric_prime * gradient**2 / (2 * (1 - slope)))
assert max(increment, slope) < Rat(1, 100)
assert remainder < 10**12 * radius**2
upgrade = 40000
assert (1 + 256 * (1 + 4 + 8 + 8 + Rat(33, 2) + Rat(128, 3))) * Rat(8, 7) < upgrade
angular = Rat(8, 10**33)
finite = Rat(8, 10**21)
local = finite + 100 * angular
assert 128 * local < radius / 2
assert 2 * 256 * 10**12 * local * upgrade < Rat(1, 4)
assert 10 * Rat(1, 10**37) + 301 * 100 * angular < Rat(1, 10**26)
assert upgrade * Rat(11, 10**26) + finite / 4 < finite
assert 3 * Rat(11, 10)**2 < 4
assert 2 * root_error < 1
print('All exact inequalities passed.')
