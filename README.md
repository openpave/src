Welcome to OpenPave.org, the home of open source pavement engineering
software. Open source software allows you, the user, to access the source
code for your software so that you can both see how it works and change it
to better perform the tasks for which you are using it. This is particularly
valuable in engineering where you often need specialized software for
particular tasks. Ordinarily this would mean having to code your application
from scratch, hence the proliferation of small programs which are
essentially the same. With open source you can benefit from building on a
tested base, and all for free!

For you, the developer, open source gives you the ability to implement your
ideas without building from scratch, and to benefit from the changes of
other developers. This is particularly valuable for students wishing to
explore new algorithms, and for researchers looking to calibrate models
without the expense of developing from scratch.

At the moment there is not a lot of code available through OpenPave.org, but
it is hoped that this will change quickly! OpenPave.org code is not intended
to compete with commercial offerings, and currently only includes the
calculation 'engines', and no user interface code.

Building
--------

The code is built with [Meson](https://mesonbuild.com) and Ninja
(`pip install meson ninja`), using any C++20 compiler:

    meson setup op-dbg                        # debug build
    meson setup op-opt --buildtype=release    # optimised build
    meson compile -C op-dbg
    meson test -C op-dbg

On Windows add `--vsenv` to the `meson setup` command so that Visual C++
is found without a developer command prompt. This builds the core static
library, the `libop` shared library (the C API), `fem3d` and the test
programs. `-Dlibop=disabled`, `-Dfem3d=disabled` and `-Dtests=disabled`
turn parts off.

The Node.js addon in `node/` (a wrapper for the `libop` C API) is built
as well if `node` is found and `npm install` has been run in `node/`.
It is left in the build directory as `node/openpave.node`.

The Python extension module in `python/` (the same wrapper, as the module
`openpave`) is built as well if the headers for the Python that is running
Meson are found. It is left in the `python/` directory of the build
directory. To just install the module, without building anything else,
use `pip install .` instead; see `python/README.md` for that, and for how
to use it.

The MATLAB class in `matlab/` (the same wrapper again, which also works
in GNU Octave) is not built by Meson: run `build` in that directory from
MATLAB. See `matlab/README.md`.

The Excel workbook in `excel/` calls the `libop` shared library from
Visual Basic, for layered elastic calculations and back-calculation. See
`excel/README.md` for how to package it with the library.

The C# classes in `csharp/` are modelled on the C++ ones. Meson builds the
shared library that they need, and compiles them if it finds a C# compiler;
`-Dcsharp=disabled` turns this off. See `csharp/README.md`.

The Java classes in `java/` are much the same as the C# ones. Meson builds
them, and the shared library that they need, if it finds a Java Development
Kit; `-Djava=disabled` turns this off. See `java/README.md`.

There is no configure step for the sources themselves. To compile them
from another build system (node-gyp, for example), list the files in
`src/` that you need, add `include/` and `src/` to the include path, and
force `include/config.h` into every file (`-include config.h`, or
`-FIconfig.h` for Visual C++).

Releases
--------

Every change is built and tested on Windows, Linux and macOS by the GitHub
workflow in `.github/workflows/build.yml`. To make a release:

1. Set the version in `meson.build`. If the workbook is to be signed, sign
   `excel/openpave.xlsm` and check it in (the workflow warns if it is not).
2. Push a tag which matches the version, such as `v1.5`.
3. The workflow builds everything and makes a draft release with the
   libraries for each platform, the Python wheels, the MATLAB MEX file, the
   WebAssembly module and the Excel workbook attached.
4. Check the draft on GitHub, write its notes, and publish it.

Each published release is archived by Zenodo, which gives it a DOI of its
own. The DOI for all versions, which always leads to the latest one, is
[10.5281/zenodo.24954918](https://doi.org/10.5281/zenodo.24954918).
`CITATION.cff` has the details that are used to cite the software.

OpenPave.org code is distributed under the Academic Development and
Distribution License, which is similar to the Mozilla Public License (which
is used by the Firefox webbrowser), with an added clause requiring that code
used for academic publications be distributed.
