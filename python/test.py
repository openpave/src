# Test for the python module.  Run by "meson test", or by hand with:
#     python test.py <directory holding the openpave module>
import sys
from array import array

if len(sys.argv) > 1:
	sys.path.insert(0, sys.argv[1])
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
res = OP.OP_LE_Calc(0, h, E, v, f, [0], [0], [40], [0.7], [0],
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
	[40], [0.7], [0], (0, 0, 0), [0.0, 0.0, 0.0], array('f', pz),
	array('I', [0, 0, 0]))
assert res2 == res

# The same system built up with a token gives the same answers.
t = OP.OP_LE_Create()
assert t > 0
for i in range(len(h)):
	assert OP.OP_LE_AddLayer(t, h[i], E[i], v[i], f[i]) is None
OP.OP_LE_AddLoad(t, 0, 0, 40, 0.7, 0)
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
OP.OP_LE_AddGroupLoad(tg, 0, 0, 0, 40, 0.7, 0)
OP.OP_LE_AddGroupLoad(tg, 1, 0, 0, 80, 0.7, 0)
OP.OP_LE_AddPoint(tg, 0, 0, 0, 0)
OP.OP_LE_Calculate(tg, 0)
assert OP.OP_LE_NumGroups(tg) == 2
g0, g1 = OP.OP_LE_GroupResults(tg, 0), OP.OP_LE_GroupResults(tg, 1)
assert len(g0) == 27
single = OP.OP_LE_Calc(0, h, E, v, f, [0], [0], [40], [0.7], [0],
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
	[0], [0], [40], [0.7], [0], [0], [0], [0], [0])
raises(ValueError, 'must have 3 values', OP.OP_LE_Calc, 0, h, [3000], v, f,
	[0], [0], [40], [0.7], [0], [0], [0], [0], [0])
raises(ValueError, 'non-negative integers', OP.OP_LE_Calc, 0, h, E, v, f,
	[0], [0], [40], [0.7], [0], [0], [0], [0], [-1])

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

print('python module: all tests passed')
