OpenPave.org for Python
=======================

This is the `openpave` Python module: the [OpenPave.org](https://www.openpave.org)
pavement engineering calculations (layered elastic analysis, backcalculation
and heat transfer), wrapped from the `libop` C API.

Installing
----------

The module is built from source, so you need a C++20 compiler (Visual C++
2022, or a recent GCC or Clang). Then, from the top of the source:

    pip install .

or straight from GitHub:

    pip install git+https://github.com/openpave/src.git

It needs Python 3.9 or later, and has no other dependencies.

Using it
--------

The functions are the ones in `libop/libop.h`, with the same names and the
same arguments in the same order, except that:

- the lengths of arrays are taken from the arrays, so the count arguments
  (`nl`, `na`, `np`, `nd`, `nn`, `nt`) are left out;
- arrays can be any sequence of numbers (lists, tuples, `array.array`,
  numpy arrays);
- output arrays are returned as an `array.array('d')`, rather than being
  passed in (`OP_LE_BackCalc` returns a dict with `E` and `converged`); and
- errors are raised as exceptions, rather than returned.

The units only have to be consistent: with lengths in mm and moduli and
pressures in MPa, loads are in N. A load is a circle, given by any two of
its force, pressure and radius, with the third as zero.

    import openpave as OP

    # Three layers (the last is semi-infinite), fully bonded.
    h = [100, 200, 0]         # thickness
    E = [3000, 300, 100]      # modulus
    v = [0.35, 0.35, 0.35]    # Poisson's ratio
    f = [1, 1, 1]             # friction with the layer below

    # One 40 kN load at 0.7 MPa, and three points under its centre.
    res = OP.OP_LE_Calc(0, h, E, v, f,
        [0], [0], [40e3], [0.7], [0],            # ax, ay, al, ap, ar
        [0, 0, 0], [0, 0, 0], [0, 100, 300],     # px, py, pz
        [0, 0, 0])                               # pl (0 for automatic)

Each point has 27 results, in the order given in `libop.h`, so `res` has
27 values for each point, one point after another:

    for i, z in enumerate([0, 100, 300]):
        r = res[i*27:(i + 1)*27]
        print(f'z = {z}: szz = {r[2]:.4f} MPa, dz = {r[14]:.4f} mm')

or with numpy (this does not copy the results):

    import numpy
    res = numpy.asarray(res).reshape(-1, 27)
    print(res[:, 14])         # the vertical deflection at each point

A system can also be built up in steps, and then be changed and
recalculated. `OP_LE_Create` returns a token for it, which must be given
back to `OP_LE_Reset` once it is no longer needed:

    t = OP.OP_LE_Create()
    for i in range(3):
        OP.OP_LE_AddLayer(t, h[i], E[i], v[i], f[i])
    OP.OP_LE_AddLoad(t, 0, 0, 40e3, 0.7, 0)
    OP.OP_LE_AddPoint(t, 0, 0, 100, 0)
    OP.OP_LE_Calculate(t, 0)
    res = OP.OP_LE_Results(t)
    OP.OP_LE_Reset(t)

`help(OP)` lists all of the functions and their arguments, and `test.py`
in this directory has an example of each kind of calculation.

Working on it
-------------

The normal Meson build (see the `README.md` at the top of the source)
builds the module as well, and `meson test` runs `test.py` against it. The
module is left in the `python` directory of the build directory.
