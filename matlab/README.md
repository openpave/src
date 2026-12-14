OpenPave.org for MATLAB
=======================

This is the `openpave` class for MATLAB (and GNU Octave): the
[OpenPave.org](https://www.openpave.org) pavement engineering calculations
(layered elastic analysis, backcalculation and heat transfer), wrapped from
the `libop` C API.

Building
--------

The calculations are in a MEX file, which is built from source, so you
need a C++20 compiler that MATLAB knows about (Visual C++ 2022 or later on
Windows; run `mex -setup C++` to choose it), and Python 3 on the path, which
makes one of the header files. Then, in MATLAB:

    cd matlab         % this directory
    build
    test_openpave

`build` leaves `openpave_mex` (`.mexw64` on Windows) in this directory, and
`test_openpave` checks it. To use the class from elsewhere, add this
directory to the path with `addpath`. Nothing else is needed: there is no
DLL or header file to keep with it.

Using it
--------

The methods are the functions in `libop/libop.h`, with the same names and
the same arguments in the same order, except that:

- the lengths of arrays are taken from the arrays, so the count arguments
  (`nl`, `na`, `np`, `nd`, `nn`, `nt`) are left out;
- arrays can be rows or columns, of any numeric class;
- output arrays are returned, rather than being passed in; and
- errors are raised as errors, rather than returned.

The units only have to be consistent: with lengths in mm and moduli and
pressures in MPa, loads are in N. A load is a circle, given by any two of
its force, pressure and radius, with the third as zero.

    % Three layers (the last is semi-infinite), fully bonded.
    h = [100 200 0];          % thickness
    E = [3000 300 100];       % modulus
    v = [0.35 0.35 0.35];     % Poisson's ratio
    f = [1 1 1];              % friction with the layer below

    % One 40 kN load at 0.7 MPa, and three points under its centre.
    res = openpave.OP_LE_Calc(0, h, E, v, f, ...
        0, 0, 40e3, 0.7, 0, ...                  % ax, ay, al, ap, ar
        [0 0 0], [0 0 0], [0 100 300], ...       % px, py, pz
        [0 0 0]);                                % pl (0 for automatic)

`res` has 27 rows, in the order given in `libop.h`, and a column for each
point. The rows are named in `openpave.names`, and `openpave.result` picks
them out by name:

    dz = openpave.result(res, 'dzz');            % deflection at each point
    s = openpave.result(res, {'sxx','syy','szz'});

A system can also be built up in steps, and then be changed and
recalculated. `OP_LE_Create` returns a token for it, which must be given
back to `OP_LE_Reset` once it is no longer needed:

    OP = openpave;            % a shorter name for the class
    t = OP.OP_LE_Create();
    for i = 1:3
        OP.OP_LE_AddLayer(t, h(i), E(i), v(i), f(i));
    end
    OP.OP_LE_AddLoad(t, 0, 0, 40e3, 0.7, 0);
    OP.OP_LE_AddPoint(t, 0, 0, 100, 0);
    OP.OP_LE_Calculate(t, 0);
    res = OP.OP_LE_Results(t);
    OP.OP_LE_Reset(t);

While any tokens are in use the MEX file stays in memory, so `clear mex`
does not lose them. `openpave.release()` gives all of them back at once,
which is the way out if one has been lost.

Backcalculation returns the moduli and whether it converged:

    [E, converged] = openpave.OP_LE_BackCalc(1e-4, 0, 1e-12, 12, ...
        h, [2000 200 150], v, f, 0, 0, 40e3, 0, 150, px, py, dz);

With the deflections from several drops at one place, `dz` has all of the
points for the first drop, then the second, and so on. The drops differ in
either their force or their pressure, not both: give a force for each drop
and one pressure (or zero), or a force of zero and a pressure for each drop.

Layer, load, group and result numbers (the arguments `p`, `l`, `g` and `i`)
count from zero, as they do in `libop.h`. The layer for a point (`pl`)
counts from one, with zero meaning that it is worked out from the depth.

`help openpave` describes the class, `help openpave.OP_LE_Calc` (and so
on) describes each function, and `test_openpave.m` has an example of each
kind of calculation.

Coming from loadlibrary
-----------------------

Scripts that loaded `libop.dll` with `loadlibrary` and called
`OP_LE_Calc` or `OP_LE_Calc_Matlab` with `calllib` can drop the library
loading, the counts and the results argument:

    % Before:
    res = zeros(27*np, 1);
    [bFail, res] = calllib('libop', 'OP_LE_Calc_Matlab', iMethod, res, ...
        nl, h, E, v, f, na, ax, ay, al, ap, ar, np, px, py, pz, pl);
    res = reshape(res, 27, np);

    % After (a failure is now an error, so there is no bFail):
    res = openpave.OP_LE_Calc(iMethod, h, E, v, f, ax, ay, al, ap, ar, ...
        px, py, pz, pl);
