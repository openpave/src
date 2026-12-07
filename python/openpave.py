#
#	OPENPAVE.PY - The OpenPave.org module for Python.
#
#	The contents of this file are subject to the Academic Development
#	and Distribution License Version 1.0 (the "License"); you may not
#	use this file except in compliance with the License.  You should
#	have received a copy of the License with this file.  If you did not
#	then please contact whoever distributed this file too you, since
#	they may be in violation of the License, and this may affect your
#	rights under the License.
#
#	Software distributed under the License is distributed on an "AS IS"
#	basis, WITHOUT WARRANTY OF ANY KIND, either express or implied. See
#	the License for the specific language governing rights and
#	limitations under the License.
#
#	Purpose:
#		The functions of the libop C API (OP_LE_Calc and so on) come
#		from the extension module _openpave, and are passed on from
#		here unchanged.  The classes below are an easier way to use
#		them from Python.  They are plain Python: a system is a list of
#		layers, a list of loads and a list of points, which are handed
#		to the library when something is calculated.
#
"""OpenPave.org pavement engineering calculations.

LESystem is a layered elastic system, which can be calculated and
back-calculated, and FemThermal is a model of heat flow through the
layers:

    s = LESystem()
    s.add_layer(100, 3000, 0.35)
    s.add_layer(200, 300, 0.35)
    s.add_layer(0, 100, 0.35)
    s.add_load(0, 0, force=40e3, pressure=0.7)
    s.add_point(0, 0, 100)
    res = s.calculate()
    print(res.szz[0], res.dzz[0])

The units only have to be consistent: with lengths in mm and moduli and
pressures in MPa, loads are in N.  Compression is negative, and shear
strains are engineering strains.

The OP_ functions are the C API of the library, as it is in libop.h.
"""

from array import array
from dataclasses import dataclass
from itertools import product
from math import pi, sqrt
from typing import Optional

import _openpave
from _openpave import *  # noqa: F401,F403
from _openpave import __version__, version

__all__ = [n for n in dir(_openpave) if n.startswith('OP_')] + [
	'Backcalculation', 'FemThermal', 'LESystem', 'Layer', 'Load', 'Point',
	'RESULT_NAMES', 'Results', 'version',
]

#: The 27 results at a point, in order: the stresses, their principal
#: values and principal shears, the deflections, and then the strains in
#: the same three sets.
RESULT_NAMES = (
	'sxx', 'syy', 'szz', 'sxy', 'sxz', 'syz',
	'sp1', 'sp2', 'sp3', 'ss1', 'ss2', 'ss3',
	'dxx', 'dyy', 'dzz',
	'exx', 'eyy', 'ezz', 'exy', 'exz', 'eyz',
	'ep1', 'ep2', 'ep3', 'es1', 'es2', 'es3',
)

# The ways to calculate, as the flags for OP_LE_Calc.
_METHODS = {
	'default': 0, 'fast': 1, 'dirty': 2, 'odemark': 3, 'fastnum': 4,
	'accurate': 0xFF,
}


@dataclass
class Layer:
	"""A linear elastic layer.  A thickness of zero has no bottom, and
	slip is on the bottom boundary (1 is fully bonded)."""
	thickness: float
	modulus: float
	poissons_ratio: float
	slip: float = 1.0


@dataclass
class Load:
	"""A circular load, given by any two of its force, pressure and
	radius, with the other as zero."""
	x: float = 0.0
	y: float = 0.0
	force: float = 0.0
	pressure: float = 0.0
	radius: float = 0.0


@dataclass
class Point:
	"""A point to get results at.  The layer is the number of the layer
	which it is in, from zero, or None for the layer at its depth."""
	x: float
	y: float
	z: float
	layer: Optional[int] = None


def _as(cls, value):
	"""An item of a list, which can also be given as a tuple."""
	return value if isinstance(value, cls) else cls(*value)


class Results:
	"""The results of a calculation, for each of the points.

	Each of RESULT_NAMES is an attribute, with one value for each point
	(res.szz, or res['szz']), and res[i] is all of the results at point i,
	by name.  values has everything, 27 numbers for each point; with numpy,
	numpy.asarray(res.values).reshape(-1, 27) does not copy it.
	"""

	def __init__(self, points, values):
		self.points = tuple(points)
		self.values = values

	def __len__(self):
		return len(self.points)

	def __getitem__(self, key):
		if isinstance(key, str):
			try:
				k = RESULT_NAMES.index(key.lower())
			except ValueError:
				raise KeyError(key) from None
			return self.values[k::27]
		i = range(len(self))[key]
		return dict(zip(RESULT_NAMES, self.values[27*i:27*(i + 1)]))

	def __getattr__(self, name):
		if name in RESULT_NAMES:
			return self[name]
		raise AttributeError(name)

	def __iter__(self):
		return (self[i] for i in range(len(self)))

	def __repr__(self):
		return f'<openpave.Results at {len(self)} points>'


@dataclass
class Backcalculation:
	"""What a back-calculation found: the moduli of the layers, whether
	the search converged, the deflections calculated with those moduli
	(in the same shape as the measured ones), and the root of the sum of
	the squares of the differences."""
	moduli: list
	converged: bool
	calculated: list
	error: float


def _several(value):
	"""Whether this is a sequence of numbers and not one number."""
	try:
		iter(value)
	except TypeError:
		return False
	return True


class LESystem:
	"""A layered elastic system: layers, loads and points.

	layers, loads and points are ordinary lists (of Layer, Load and Point),
	so they can be changed in any way; the add_ functions are only a
	shorter way to add to them.  An item can also be given as a tuple of
	what its class takes.
	"""

	def __init__(self, layers=(), loads=(), points=()):
		self.layers = [_as(Layer, l) for l in layers]
		self.loads = [_as(Load, l) for l in loads]
		self.points = [_as(Point, p) for p in points]

	def add_layer(self, thickness, modulus, poissons_ratio, slip=1.0,
			position=None):
		"""Add a layer at the bottom, or in front of the layer numbered
		position.  A thickness of zero has no bottom."""
		layer = Layer(thickness, modulus, poissons_ratio, slip)
		if position is None:
			self.layers.append(layer)
		else:
			self.layers.insert(position, layer)
		return layer

	def add_load(self, x=0.0, y=0.0, *, force=0.0, pressure=0.0, radius=0.0):
		"""Add a circular load, from any two of its force, pressure and
		radius."""
		load = Load(x, y, force, pressure, radius)
		self.loads.append(load)
		return load

	def add_point(self, x, y, z, layer=None):
		"""Add a point to get results at, in the layer at its depth or in
		the one given."""
		point = Point(x, y, z, layer)
		self.points.append(point)
		return point

	def add_grid(self, xs, ys, zs):
		"""Add a point at every combination of these."""
		for x, y, z in product(xs, ys, zs):
			self.points.append(Point(x, y, z))

	def _layers(self):
		layers = [_as(Layer, l) for l in self.layers]
		return ([l.thickness for l in layers], [l.modulus for l in layers],
			[l.poissons_ratio for l in layers], [l.slip for l in layers])

	def _loads(self):
		loads = [_as(Load, l) for l in self.loads]
		return ([l.x for l in loads], [l.y for l in loads],
			[l.force for l in loads], [l.pressure for l in loads],
			[l.radius for l in loads])

	def calculate(self, method='default', deflections_only=False):
		"""Calculate the results at all of the points, as a Results.

		The method is 'default', 'fast', 'dirty', 'accurate' (slow),
		'odemark' (the method of equivalent thicknesses) or 'fastnum'.
		"""
		try:
			flags = _METHODS[method]
		except KeyError:
			raise ValueError(f'unknown method: {method!r}') from None
		if deflections_only:
			flags += 256
		points = [_as(Point, p) for p in self.points]
		for p in points:
			if p.layer is not None and not 0 <= p.layer < len(self.layers):
				raise IndexError('point layer out of range')
		values = _openpave.OP_LE_Calc(flags, *self._layers(), *self._loads(),
			[p.x for p in points], [p.y for p in points],
			[p.z for p in points],
			# The library counts these from one, with zero as automatic.
			[0 if p.layer is None else p.layer + 1 for p in points])
		return Results(points, values)

	def backcalculate(self, x, deflections, y=None, *, forces=None,
			pressures=None, precision=1e-4, noise=5e-4, tolerance=1e-6,
			max_steps=6):
		"""Find the layer moduli which best match measured deflections.

		The deflections were measured on the surface at the positions x
		(and y, if they are not all zero).  The search starts from the
		moduli which the layers have, and leaves them with the best
		moduli that it found.  Returns a Backcalculation.

		For several drops at one place, deflections has a sequence for
		each drop, and either forces or pressures has the load for each
		drop.  The system must then have only one load.

		precision and noise describe the deflections, tolerance is what
		to converge to, and max_steps is the most steps to take.
		"""
		x = list(x)
		y = [0.0]*len(x) if y is None else list(y)
		if len(y) != len(x):
			raise ValueError('x and y must be the same length')
		deflections = list(deflections)
		drops = None
		if deflections and _several(deflections[0]):
			drops = [list(d) for d in deflections]
		elif forces is not None or pressures is not None:
			raise ValueError('forces and pressures are for several drops')
		if drops is None:
			measured = [deflections]
			loads = [self._loads()]
		else:
			if (forces is None) == (pressures is None):
				raise ValueError('several drops need forces or pressures')
			if len(self.loads) != 1:
				raise ValueError('several drops need exactly one load')
			load = _as(Load, self.loads[0])
			each = list(forces if pressures is None else pressures)
			if len(each) != len(drops):
				raise ValueError('there must be a load for each drop')
			measured = drops
			if pressures is None:
				loads = [([load.x], [load.y], [f], [load.pressure],
					[load.radius]) for f in each]
			else:
				# The radius stays the same from drop to drop.
				r = load.radius
				if r == 0.0:
					if load.force <= 0.0 or load.pressure <= 0.0:
						raise ValueError('the load must have a size')
					r = sqrt(load.force/(load.pressure*pi))
				loads = [([load.x], [load.y], [0.0], [p], [r]) for p in each]
		for d in measured:
			if len(d) != len(x):
				raise ValueError('there must be a deflection for each position')
		h, E, v, f = self._layers()
		if drops is None:
			ax, ay, al, ap, ar = loads[0]
		else:
			ax, ay, _, _, ar = loads[0]
			al = [l[2][0] for l in loads] if pressures is None else [0.0]
			ap = [l[3][0] for l in loads] if pressures is not None \
				else loads[0][3]
		fit = _openpave.OP_LE_BackCalc(precision, noise, tolerance, max_steps,
			h, E, v, f, ax, ay, al, ap, ar, x, y,
			[d for drop in measured for d in drop])
		moduli = list(fit['E'])
		for i, m in enumerate(moduli):
			if not isinstance(self.layers[i], Layer):
				self.layers[i] = _as(Layer, self.layers[i])
			self.layers[i].modulus = m
		# The deflections which those moduli give.
		calculated, total = [], 0.0
		for load, drop in zip(loads, measured):
			res = _openpave.OP_LE_Calc(256, h, moduli, v, f, *load, x, y,
				[0.0]*len(x), [1]*len(x))
			dz = list(res[14::27])
			total += sum((float(m) - c)**2 for m, c in zip(drop, dz))
			calculated.append(dz)
		return Backcalculation(moduli, bool(fit['converged']),
			calculated[0] if drops is None else calculated, sqrt(total))


class FemThermal:
	"""A one dimensional finite element model of heat flow down through
	the layers.

	It takes the thickness and diffusivity of each layer, the depth and
	starting temperature of each node, the time step, and the number of
	bands (1, 2 or 4, which is the size of the elements).  It holds a
	model in the library, which is freed when this is closed, used up as a
	context manager, or no longer wanted.
	"""

	def __init__(self, thickness, diffusivity, node_depths,
			node_temperatures, time_step=1.0, bands=1):
		self._token = 0
		self._token = _openpave.OP_HT_Init(thickness, diffusivity,
			node_depths, node_temperatures, bands, time_step)

	def _model(self):
		if not self._token:
			raise ValueError('the model has been closed')
		return self._token

	def step(self, top, bottom):
		"""Move on one time step, to the given temperatures at the top
		and bottom.  With several temperatures for the top it takes a
		step for each of them."""
		if not _several(top):
			top = [top]
		_openpave.OP_HT_Step(self._model(), top, bottom)

	def interpolate(self, depths):
		"""The temperatures at these depths."""
		return _openpave.OP_HT_Interpolate(self._model(), depths)

	def close(self):
		"""Free the model.  It cannot be used after this."""
		token, self._token = self._token, 0
		if token:
			_openpave.OP_HT_Reset(token)

	def __reduce_ex__(self, protocol):
		# A copy would hold the same model in the library, and could
		# free it or outlive it.
		raise TypeError('a FemThermal cannot be copied or pickled')

	def __enter__(self):
		return self

	def __exit__(self, *exc):
		self.close()

	def __del__(self):
		try:
			self.close()
		except Exception:
			pass
