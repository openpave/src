#!/usr/bin/env python3
# Put the workbook and the libop shared libraries it needs into a zip file
# for distribution.  The workbook looks beside itself for libop64.dll (64
# bit Excel on Windows) or libop.dll (32 bit Excel), so the libraries are
# renamed as they are added.
#
#     python excel/package.py --win64 op-dist64 --win32 op-dist32
#
# Each argument is a Meson build directory, or the library itself.
import argparse
import datetime
import os
import zipfile

here = os.path.dirname(os.path.abspath(__file__))


def library(path, name):
	"""The library called name in a build directory, or path if it is one."""
	if os.path.isdir(path):
		path = os.path.join(path, 'libop', name)
	if not os.path.isfile(path):
		raise SystemExit(f'{path} not found')
	return path


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--win64', help='64 bit Windows build of libop')
parser.add_argument('--win32', help='32 bit Windows build of libop')
parser.add_argument('-o', '--output', help='the zip file to write',
	default=f'openpave-{datetime.date.today():%Y%m%d}.zip')
args = parser.parse_args()

files = [
	(os.path.join(here, 'openpave.xlsm'), 'openpave.xlsm'),
	(os.path.join(here, '..', 'LICENSE'), 'LICENSE'),
]
if args.win64:
	files.append((library(args.win64, 'libop.dll'), 'libop64.dll'))
if args.win32:
	files.append((library(args.win32, 'libop.dll'), 'libop.dll'))
if len(files) == 2:
	parser.error('give at least one of --win64 and --win32')

with zipfile.ZipFile(args.output, 'w', zipfile.ZIP_DEFLATED) as z:
	for path, name in files:
		z.write(path, name)
		print(f'{name:16}{os.path.getsize(path):9} bytes')
print('wrote', args.output)
