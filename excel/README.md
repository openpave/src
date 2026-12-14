OpenPave for Excel
==================

`openpave.xlsm` is a workbook which does layered elastic calculations,
back-calculation and the analysis of dynamic cone penetrometer (DCP) tests
in Excel, by calling the `libop` shared library from Visual Basic. It has
four sheets:

- **Layer Elastic** calculates the deflections, stresses and strains at any
  number of points, for a set of layers and circular loads.
- **Backcalculation** finds the layer moduli which best reproduce a
  measured deflection bowl, starting from the moduli in the layer table,
  which it then replaces with its answer.
- **Manual Backcalculation** shows the deflection bowl for the moduli in
  the layer table beside the measured one, so that you can adjust them
  yourself. The Snapshot button keeps a copy of the layers and the bowl
  below the tables, to compare with later attempts.
- **DCP** analyses dynamic cone penetrometer tests, and makes a report on
  each with plots of it.

Every sheet recalculates as soon as one of its tables is edited. The tables
grow as you fill in their blank last row, and a row which is cleared is
removed. Cells which are not valid are marked, and nothing is calculated
until they are fixed.

Lengths are in mm, loads in kN, moduli in MPa, and pressures and stresses
in kPa. Compression is negative, and shear strains are engineering strains.
The bowl is measured on the surface along the X axis, and the error below it
is the root of the sum of the squared errors.
On the Backcalculation sheet the cell below the settings says whether the
search converged. If it did not, the moduli are the best that it found.

On the DCP sheet each test is a column: the distance, the position, the
date and the number of blows for each reading, and then the readings (mm),
starting with the one before any blows. Where a layer was drilled through,
enter its DN (mm/blow) as a negative number in place of a reading, and
then the reading below it. A test which stops before 800 mm is carried on
down at its last DN. Readings can be pasted in, and a new test goes in
the blank column.

Above the readings are the results for the test: DSN800 (the blows to
reach 800 mm), the balance number B and the area A between the test and
the standard pavement balance curve for B, the mean DN of each user defined
layer, and the layers which were redefined from the test statistically
(the depth of the bottom of each and its mean DN). The user defined layers
are the depths in the table at the top, of which there can be six, and
the last is always 800 mm. If there is a design traffic (in millions of
standard axles, up to one) then each test is also checked against the
DCP-DN design catalogue for low volume roads.

The Report button makes a page for the test which holds the selected cell,
with the layer tables, the balance curve and the layer strength diagram,
and opens it in your browser. It is saved beside the workbook as
`dcp-road-distance-position.html`. The area, the road, the category, the
base, the moisture and the expected pavement are only used for the report,
which needs the category, the base and the moisture; for those the first
letter is enough.

Using it
--------

The workbook needs Excel on Windows, with the library in the same folder:
`libop64.dll` for 64 bit Excel, or `libop.dll` for 32 bit Excel. That must
be a folder on the computer (not one that Excel opens through a web
address, as it does for some cloud storage), and macros have to be enabled.

Excel will not run the macros in a workbook which came from the internet
until it has been unblocked. After taking the files out of the zip file,
right click on `openpave.xlsm`, choose Properties, and tick Unblock; then
open it and choose Enable Content. This is needed whether or not the
workbook has been signed, unless the signature is from a publisher which
your computer already trusts.

It does not work in Excel on a Mac any more, because Excel there will no
longer load a library like this one. The Visual Basic still has the
declarations for it.

Packaging it
------------

Build `libop` for release with the static C runtime, so that it needs
nothing else installed, once from a 64 bit and once from a 32 bit Visual
C++ command prompt:

    meson setup op-dist64 --buildtype=release -Db_vscrt=mt
    meson compile -C op-dist64

and the same for `op-dist32`. Then

    python excel/package.py --win64 op-dist64 --win32 op-dist32

writes `openpave-YYYYMMDD.zip`, holding the workbook, the libraries under
the names above, and the license.

Changing it
-----------

`Module1.bas` and the `.cls` files are the Visual Basic from the workbook,
exported so that changes to it can be seen. The workbook is what is used:
edit the code there (Alt+F11), export the modules again over these files,
and sign the project again, since any change removes the signature.

All of the code is in `Module1`; the sheet modules (`LE`, `BC`, `MB` and
`DCP`) only pass on changes to the tables. The tables are named ranges
(Layers, Loads, Points, Bowl and Settings; and Site, Expected, Defined and
Tests on the DCP sheet). On the first sheet the names belong to the
workbook, and on the others to the sheet, so `Range("Layers")` is always
the table on the active sheet.
