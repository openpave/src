OpenPave.org for C#
===================

These are the [OpenPave.org](https://www.openpave.org) pavement engineering
calculations (layered elastic analysis, backcalculation and heat transfer)
as C# classes, in the `OpenPave` namespace.

The classes are modelled on the C++ ones, but named and shaped in the way
that is usual for C#: `LESystem`, `LEBackcalc`, `LELayer`, `PaveLoad`,
`PavePoint`, `PaveData`, `Point2D`, `Point3D`, `DeflData` and `FemThermal`.

Building
--------

There are two parts:

- `OpenPave.cs` is all of the C#. Add it to your own project, or let Meson
  compile it into `OpenPave.dll`. It needs nothing newer than .NET
  Framework 4.5 or .NET Standard 2.0.
- `openpave_csharp` is a shared library of the C++ code
  (`openpave_csharp.dll`, or `libopenpave_csharp.so`), which the classes
  load when they are first used. It has to be beside your program, or
  somewhere else that the system looks for shared libraries, and it has to
  match the program: a 64 bit program needs the 64 bit library.

The normal Meson build (see the `README.md` at the top of the source)
builds the shared library in the `csharp` directory of the build directory.
If Meson finds a C# compiler it compiles the classes as well, and
`meson test` runs `test.cs` against them. From a Visual C++ command prompt,
or with `--vsenv`, it finds the compiler that comes with Visual Studio.

Using it
--------

    using OpenPave;

    using (LESystem s = new LESystem()) {
        // Three layers (the last is semi-infinite): thickness, modulus
        // and Poisson's ratio.
        s.AddLayer(100, 3000, 0.35);
        s.AddLayer(200, 300, 0.35);
        s.AddLayer(0, 100, 0.35);
        // A 40 kN load at 0.7 MPa, and a point under its centre.
        s.AddLoad(new Point2D(0, 0), 40e3, 0.7);
        Point3D p = new Point3D(0, 0, 100);
        s.AddPoint(p);
        if (!s.Calculate())
            throw new Exception(Library.Message);
        PaveData d = s.Result(p);
        Console.WriteLine("szz = {0} MPa, dz = {1} mm",
            d.Stress(Direction.ZZ), d.Deflection(Direction.ZZ));
        // Change a layer and calculate again.
        s.Layers[0].Modulus = 5000;
        s.Calculate();
        foreach (PaveData r in s.Results)
            Console.WriteLine("ezz = {0}", r.Strain(Direction.ZZ));
    }

The units only have to be consistent: with lengths in mm and moduli and
pressures in MPa, loads are in N. A load is a circle, given by any two of
its force, pressure and radius, with the third as zero. Compression is
negative, and shear strains are engineering strains.

`LEBackcalc` is an `LESystem` which also takes measured deflections
(`AddDeflection`), and `Backcalculate()` then changes the moduli of its
layers to match them; `Deflections` has what was measured and what was
calculated. `FemThermal` steps the temperatures in the layers through time.
`test.cs` has an example of each.

Some things to know:

- `LESystem`, `LEBackcalc` and `FemThermal` hold C++ objects, so they must
  be disposed of (with `using`, or by calling `Dispose`).
- `Layers`, `Loads`, `Results` and `Deflections` are read-only lists, which
  always show what is in the system now. To change them use `AddLayer`,
  `RemoveLayer`, and so on. `GetLoads` and `GetResults` are the same lists
  for a load group other than the default one.
- Everything is numbered from zero. Where a layer number is optional, -1
  means the layer at that depth (for a point) or the bottom (for a new
  layer).
- An `LELayer` is the layer with that number in the system: setting its
  `Modulus` changes the system, and it is a different layer once layers
  have been added or removed above it. Loads, results and deflections are
  copies, which do not change when the system does.
- Errors are thrown: `ArgumentOutOfRangeException` for a number which is
  out of range, `ArgumentException` for other bad arguments, and
  `OpenPaveException` for anything else. A calculation which just returns
  false leaves its reason in `Library.Message`.

An object must not be used from two threads at once, but different objects
can be.
