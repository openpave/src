# Test for the python module.  Run by "meson test", or by hand with:
#     python test.py <directory holding the _openpave extension module>
# openpave.py itself is taken from beside this file.
import copy
import os
import pickle
import sys
from array import array
from fractions import Fraction
from math import pi, sqrt

if len(sys.argv) > 1:
	sys.path.insert(0, sys.argv[1])
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import openpave as OP


def close(a, b, tol, what):
	assert abs(a - b) <= tol * max(1, abs(b)), f'{what}: {a} should be {b}'


def raises(exc, match, func, *args):
	try:
		func(*args)
	except exc as e:
		assert match in str(e), f'{func.__name__}: "{e}" lacks "{match}"'
	else:
		raise AssertionError(f'{func.__name__} did not raise {exc.__name__}')


assert isinstance(OP.version, str)
assert OP.__version__ == OP.version

# A three layer system with one load and three points down the centre.
h, E, v = [100, 200, 0], [3000, 300, 100], [0.35, 0.35, 0.35]
f = [1, 1, 1]
pz = [0, 100, 300]

# All in one call.
res = OP.OP_LE_Calc(0, h, E, v, f, [0], [0], [40e3], [0.7], [0],
	[0, 0, 0], [0, 0, 0], pz, [0, 0, 0])
assert isinstance(res, array) and res.typecode == 'd'
assert len(res) == 3 * 27
for x in res:
	assert x == x and abs(x) != float('inf')
# The vertical stress at the surface under the load is the pressure
# (compression is negative), and the surface moves down.
close(res[2], -0.7, 1e-6, 'surface vertical stress')
assert res[14] > 0, 'surface deflection'
# Stress and deflection die away with depth.
assert abs(res[27 + 2]) < abs(res[2])
assert res[2 * 27 + 14] < res[14]

# Other sequences work as arguments too.
res2 = OP.OP_LE_Calc(0, array('d', h), tuple(E), v, f, [0], [0],
	[40e3], [0.7], [0], (0, 0, 0), [0.0, 0.0, 0.0], array('f', pz),
	array('I', [0, 0, 0]))
assert res2 == res

# The same system built up with a token gives the same answers.
t = OP.OP_LE_Create()
assert t > 0
for i in range(len(h)):
	assert OP.OP_LE_AddLayer(t, h[i], E[i], v[i], f[i]) is None
OP.OP_LE_AddLoad(t, 0, 0, 40e3, 0.7, 0)
for z in pz:
	OP.OP_LE_AddPoint(t, 0, 0, z, 0)
assert OP.OP_LE_NumResults(t) == 0
raises(RuntimeError, 'No results', OP.OP_LE_Results, t)
OP.OP_LE_Calculate(t, 0)
assert OP.OP_LE_NumResults(t) == 3
all_res = OP.OP_LE_Results(t)
assert len(all_res) == 3 * 27
# The points are kept in order, so each must match one of the first set.
for i in range(3):
	one = OP.OP_LE_Result(t, i)
	assert one == all_res[i * 27:(i + 1) * 27]
	assert any(all(abs(x - res[j * 27 + k]) <= 1e-9 * max(1, abs(x))
		for k, x in enumerate(one)) for j in range(3)), \
		f'token result {i} matches'
raises(IndexError, 'result number', OP.OP_LE_Result, t, 3)
OP.OP_LE_Reset(t)

# Load groups: two groups with different loads at the same place.
tg = OP.OP_LE_Create()
for i in range(len(h)):
	OP.OP_LE_AddLayer(tg, h[i], E[i], v[i], f[i])
OP.OP_LE_AddGroupLoad(tg, 0, 0, 0, 40e3, 0.7, 0)
OP.OP_LE_AddGroupLoad(tg, 1, 0, 0, 80e3, 0.7, 0)
OP.OP_LE_AddPoint(tg, 0, 0, 0, 0)
OP.OP_LE_Calculate(tg, 0)
assert OP.OP_LE_NumGroups(tg) == 2
g0, g1 = OP.OP_LE_GroupResults(tg, 0), OP.OP_LE_GroupResults(tg, 1)
assert len(g0) == 27
single = OP.OP_LE_Calc(0, h, E, v, f, [0], [0], [40e3], [0.7], [0],
	[0], [0], [0], [0])
close(g0[14], single[14], 1e-9, 'group 0 deflection')
assert g1[14] > g0[14], 'bigger load deflects more'
assert OP.OP_LE_GroupResult(tg, 1, 0) == g1
raises(IndexError, 'group number', OP.OP_LE_GroupResults, tg, 2)
OP.OP_LE_Reset(tg)

# Errors from the library are raised, with its message.
raises(RuntimeError, 'Invalid token', OP.OP_LE_AddLayer, t, 100, 3000, 0.35, 1)
raises(RuntimeError, 'Invalid token', OP.OP_LE_Result, 12345, 0)

# Bad arguments are caught before they get to the library.
raises(TypeError, 'argument 1 must be a number',
	OP.OP_LE_AddLayer, 'x', 100, 3000, 0.35, 1)
raises(TypeError, 'takes 5 arguments (4 given)',
	OP.OP_LE_AddLayer, t, 100, 3000, 0.35)
raises(TypeError, 'sequence of numbers', OP.OP_LE_Calc, 0, h, 'abc', v, f,
	[0], [0], [40e3], [0.7], [0], [0], [0], [0], [0])
raises(ValueError, 'must have 3 values', OP.OP_LE_Calc, 0, h, [3000], v, f,
	[0], [0], [40e3], [0.7], [0], [0], [0], [0], [0])
raises(ValueError, 'non-negative integers', OP.OP_LE_Calc, 0, h, E, v, f,
	[0], [0], [40e3], [0.7], [0], [0], [0], [0], [-1])

# Backcalculation: make deflections from known moduli, then recover them.
px = [0, 200, 300, 450, 600, 900, 1200, 1500, 1800]
zero = [0] * len(px)
bowl = OP.OP_LE_Calc(0, h, E, v, f, [0], [0], [40], [0], [150],
	px, zero, zero, zero)
dz = [bowl[i * 27 + 14] for i in range(len(px))]
back = OP.OP_LE_BackCalc(1e-4, 0, 1e-12, 12, h, [2000, 200, 150], v, f,
	[0], [0], [40], [0], [150], px, zero, dz)
assert back['converged'] is True
assert len(back['E']) == 3
for i in range(3):
	close(back['E'][i], E[i], 0.02, f'backcalculated modulus {i + 1}')
raises(RuntimeError, 'without layers', OP.OP_LE_BackCalc, 1e-4, 0, 1e-12, 12,
	[], [], [], [], [0], [0], [40], [0], [150], px, zero, dz)

# Heat transfer: a uniform temperature with a matching surface stays put.
nd = [0, 50, 100, 200, 300]
ht = OP.OP_HT_Init([100, 200], [0.5, 0.5], nd, [20] * len(nd), 1, 1)
assert ht != 0, 'a token is never zero'
OP.OP_HT_Step(ht, [20, 20, 20], 20)
temps = OP.OP_HT_Interpolate(ht, [25, 150, 250])
assert len(temps) == 3
for x in temps:
	close(x, 20, 1e-6, 'temperature')
OP.OP_HT_Reset(ht)
raises(RuntimeError, 'bandwidth', OP.OP_HT_Init, [100, 200], [0.5, 0.5], nd,
	[20] * len(nd), 3, 1)
# The depths to interpolate at can be in any order.
nd = [0, 100, 200, 300]
ht = OP.OP_HT_Init([300], [0.5], nd, [0, 10, 40, 90], 1, 1)
temps = OP.OP_HT_Interpolate(ht, [250, 50, 300, 100, 150, 0])
for x, y in zip(temps, [65, 5, 90, 10, 25, 0]):
	close(x, y, 1e-9, 'unsorted temperature')
OP.OP_HT_Reset(ht)
# A mesh that goes below the last layer is an error.
raises(RuntimeError, 'below the layers', OP.OP_HT_Init, [100, 100],
	[0.5, 0.5], nd, [20] * len(nd), 1, 1)

# The classes.  The same system as above gives the same answers.
s = OP.LESystem()
for i in range(len(h)):
	s.add_layer(h[i], E[i], v[i])
load = s.add_load(0, 0, force=40e3, pressure=0.7)
for z in pz:
	s.add_point(0, 0, z)
assert len(s.layers) == 3 and len(s.loads) == 1 and len(s.points) == 3
assert s.layers[0] == OP.Layer(100, 3000, 0.35, 1.0)
r = s.calculate()
assert isinstance(r, OP.Results) and len(r) == 3
assert r.values == res
assert len(OP.RESULT_NAMES) == 27
assert list(r.szz) == [res[2], res[27 + 2], res[54 + 2]]
assert r['dzz'] == r.dzz and r['DZZ'] == r.dzz
assert r[0]['szz'] == res[2] and r[-1]['dzz'] == res[54 + 14]
assert [p['dzz'] for p in r] == list(r.dzz)
assert r.points[1].z == 100
raises(KeyError, 'abc', r.__getitem__, 'abc')
raises(AttributeError, 'abc', getattr, r, 'abc')
raises(IndexError, '', r.__getitem__, 3)
# A system can be made in one go, from tuples, and its lists changed.
s2 = OP.LESystem(layers=zip(h, E, v), loads=[(0, 0, 40e3, 0.7)],
	points=[(0, 0, z) for z in pz])
assert s2.calculate().values == res
s2.layers[0].modulus = 6000
assert s2.calculate().dzz[0] < r.dzz[0], 'stiffer layer deflects less'
s2.layers[0] = (100, 3000, 0.35)
del s2.points[1:]
assert s2.calculate().dzz[0] == r.dzz[0] and len(s2.calculate()) == 1
mid = s2.add_layer(50, 1000, 0.3, slip=0.5, position=1)
assert s2.layers[1] is mid and len(s2.layers) == 4
# The other ways to calculate give much the same answer.
close(s.calculate('accurate').dzz[0], r.dzz[0], 1e-3, 'accurate deflection')
close(s.calculate('fast', deflections_only=True).dzz[0], r.dzz[0], 1e-2,
	'fast deflection')
assert s.calculate('odemark').dzz[0] != r.dzz[0]
raises(ValueError, 'unknown method', s.calculate, 'quick')
# A point can be put in a layer, at its boundary.
s.points = [OP.Point(0, 0, 100, 0), OP.Point(0, 0, 100, 1)]
two = s.calculate()
assert two.sxx[0] != two.sxx[1], 'the two sides of a boundary'
close(two.szz[0], two.szz[1], 1e-6, 'vertical stress across a boundary')
s.points.append(OP.Point(0, 0, 100, 3))
raises(IndexError, 'layer out of range', s.calculate)
s.points.clear()
s.add_grid([0, 100], [0], [0, 50, 150])
assert len(s.calculate()) == 6
s.points.clear()
s.add_grid(iter([0, 100]), iter([0, 50]), iter([0, 150]))
assert len(s.points) == 8, 'a grid from iterators'
s.layers.clear()
raises(Exception, '', s.calculate)

# Back-calculation with the classes.
b = OP.LESystem(layers=zip(h, [2000, 200, 150], v))
b.add_load(0, 0, force=40, radius=150)
fit = b.backcalculate(px, dz, precision=1e-4, noise=0, tolerance=1e-12,
	max_steps=12)
assert isinstance(fit, OP.Backcalculation) and fit.converged is True
for i in range(3):
	close(fit.moduli[i], E[i], 0.02, f'class modulus {i + 1}')
	assert b.layers[i].modulus == fit.moduli[i]
assert len(fit.calculated) == len(px)
for m, c in zip(dz, fit.calculated):
	close(c, m, 1e-3, 'fitted deflection')
close(fit.error, sqrt(sum((m - c)**2 for m, c in zip(dz, fit.calculated))),
	1e-12, 'total error')
# Two drops, given by force and then by pressure.
bowl2 = OP.OP_LE_Calc(0, h, E, v, f, [0], [0], [60], [0], [150],
	px, [0]*len(px), [0]*len(px), [0]*len(px))
dz2 = [bowl2[i*27 + 14] for i in range(len(px))]
for kind, each in (('forces', [40, 60]),
		('pressures', [40/(pi*150**2), 60/(pi*150**2)])):
	b = OP.LESystem(layers=zip(h, [2000, 200, 150], v))
	b.add_load(0, 0, force=40, radius=150)
	fit = b.backcalculate(px, [dz, dz2], noise=0, tolerance=1e-12,
		max_steps=12, **{kind: each})
	for i in range(3):
		close(fit.moduli[i], E[i], 0.02, f'two drop modulus by {kind}')
	assert len(fit.calculated) == 2 and len(fit.calculated[1]) == len(px)
	close(fit.calculated[1][0], dz2[0], 1e-3, 'second drop deflection')
raises(ValueError, 'forces or pressures', b.backcalculate, px, [dz, dz2])
# Any kind of number will do for the deflections.
b = OP.LESystem(layers=zip(h, [2000, 200, 150], v))
b.add_load(0, 0, force=40, radius=150)
fit = b.backcalculate(px, [Fraction(d) for d in dz], noise=0,
	tolerance=1e-12, max_steps=12)
close(fit.moduli[0], E[0], 0.02, 'modulus from other numbers')
raises(ValueError, 'several drops', lambda: b.backcalculate(px, dz,
	forces=[40]))
raises(ValueError, 'deflection for each', b.backcalculate, px, dz[1:])

# Heat transfer with the classes.
with OP.FemThermal([100, 200], [0.5, 0.5], nd, [20]*len(nd)) as ht:
	ht.step([20, 20], 20)
	ht.step(20, 20)
	for x in ht.interpolate([25, 150, 250]):
		close(x, 20, 1e-6, 'class temperature')
raises(ValueError, 'closed', ht.step, 20, 20)
# A copy would share the model in the library.
ht = OP.FemThermal([100, 200], [0.5, 0.5], nd, [20]*len(nd))
raises(TypeError, 'copied', copy.copy, ht)
raises(TypeError, 'copied', copy.deepcopy, ht)
raises(TypeError, 'copied', pickle.dumps, ht)
ht.step(Fraction(20), 20)
ht.close()
ht = OP.FemThermal([300], [0.5], [0, 100, 200, 300], [0, 10, 40, 90])
for x, y in zip(ht.interpolate([250, 50]), [65, 5]):
	close(x, y, 1e-9, 'class unsorted temperature')
del ht
raises(RuntimeError, 'bandwidth', OP.FemThermal, [100, 200], [0.5, 0.5],
	nd, [20]*len(nd), 1, 3)

print('python module: all tests passed')
