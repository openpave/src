OpenPave.org for Java
=====================

These are the [OpenPave.org](https://www.openpave.org) pavement engineering
calculations (layered elastic analysis, backcalculation and heat transfer)
as Java classes, in the `org.openpave` package.

The classes are modelled on the C++ ones, but named and shaped in the way
that is usual for Java: `LESystem`, `LEBackcalc`, `LELayer`, `PaveLoad`,
`PavePoint`, `PaveData`, `Point2D`, `Point3D`, `DeflData` and `FemThermal`.

Building
--------

There are two parts:

- `openpave.jar` has the classes. They need Java 8 or later.
- `openpave_java` is a shared library of the C++ code
  (`openpave_java.dll`, or `libopenpave_java.so`), which the classes load
  through the Java Native Interface when they are first used. It has to be
  in a directory on `java.library.path`, and it has to match the Java
  virtual machine: a 64 bit Java needs the 64 bit library.

The normal Meson build (see the `README.md` at the top of the source)
builds both in the `java` directory of the build directory, if it finds a
Java Development Kit, and `meson test` runs `Test.java` against them. Meson
finds the kit from `javac` on the path, so set `PATH` (and `JAVA_HOME`, if
`javac` is only a link) before `meson setup`.

Using it
--------

    import org.openpave.*;

    public class Example {
        public static void main(String[] args) {
            try (LESystem s = new LESystem()) {
                // Three layers (the last is semi-infinite): thickness,
                // modulus and Poisson's ratio.
                s.addLayer(100, 3000, 0.35);
                s.addLayer(200, 300, 0.35);
                s.addLayer(0, 100, 0.35);
                // A 40 kN load at 0.7 MPa, and a point under its centre.
                s.addLoad(new Point2D(0, 0), 40e3, 0.7);
                Point3D p = new Point3D(0, 0, 100);
                s.addPoint(p);
                if (!s.calculate())
                    throw new RuntimeException(OpenPave.message());
                PaveData d = s.getResult(p);
                System.out.printf("szz = %g MPa, dz = %g mm%n",
                    d.getStress(Direction.ZZ), d.getDeflection(Direction.ZZ));
                // Change a layer and calculate again.
                s.getLayers().get(0).setModulus(5000);
                s.calculate();
                for (PaveData r : s.getResults())
                    System.out.printf("ezz = %g%n", r.getStrain(Direction.ZZ));
            }
        }
    }

Save that as `Example.java`, beside `openpave.jar` and the shared library.
Compile it, and run it with the jar on the class path and the shared
library on the library path:

    javac -cp openpave.jar Example.java
    java -cp openpave.jar:. -Djava.library.path=. Example

On Windows the class path is separated with a semicolon, which has to be
quoted:

    javac -cp openpave.jar Example.java
    java -cp "openpave.jar;." "-Djava.library.path=." Example

The units only have to be consistent: with lengths in mm and moduli and
pressures in MPa, loads are in N. A load is a circle, given by any two of
its force, pressure and radius, with the third as zero. Compression is
negative, and shear strains are engineering strains.

`LEBackcalc` is an `LESystem` which also takes measured deflections
(`addDeflection`), and `backcalculate()` then changes the moduli of its
layers to match them; `getDeflections()` has what was measured and what was
calculated. `FemThermal` steps the temperatures in the layers through time.
`Test.java` has an example of each.

Some things to know:

- `LESystem`, `LEBackcalc` and `FemThermal` hold C++ objects, so they must
  be closed (with try-with-resources, or by calling `close`). One which is
  just forgotten is never freed. Using one after it has been closed throws
  `IllegalStateException`.
- `getLayers()`, `getLoads()`, `getResults()` and `getDeflections()` give
  lists which cannot be changed, and which always show what is in the
  system now. To change them use `addLayer`, `removeLayer`, and so on.
  `getLoads(group)` and `getResults(group)` are the same lists for a load
  group other than the default one.
- Everything is numbered from zero. A `PavePoint` has a layer, and a plain
  `Point3D` is in whichever layer is at its depth.
- An `LELayer` is the layer with that number in the system: `setModulus`
  changes the system, and it is a different layer once layers have been
  added or removed above it. Points, loads, results and deflections are
  values which cannot be changed, and do not change when the system does.
- Errors are thrown: `IndexOutOfBoundsException` for a number which is out
  of range, `IllegalArgumentException` for other bad arguments, and
  `OpenPaveException` for anything else. A calculation which just returns
  false leaves its reason in `OpenPave.message()`.

An object must not be used from two threads at once, but different objects
can be.
