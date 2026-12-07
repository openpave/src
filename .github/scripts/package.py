#!/usr/bin/env python3
# Collect what one job of the GitHub workflow has built into a zip file
# for a release, as dist/openpave-<version>-<name>.zip.  The version is
# the one in the top meson.build.
#
#     python .github/scripts/package.py binaries windows-x64 build
#     python .github/scripts/package.py wasm wasm op-wasm
#     python .github/scripts/package.py matlab matlab-windows-x64
#
# Files which were not built (a part that is turned off, say) are left
# out, but it is an error if nothing from the build is found.
import argparse
import glob
import os
import re
import zipfile

top = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

# For each kind of package: the files to look for, and the directory in
# the zip file to put them in.  B is the build directory.
CONTENTS = {
	'binaries': [
		('B/libop/libop.dll', 'libop'),
		('B/libop/libop.lib', 'libop'),
		('B/libop/libop.so', 'libop'),
		('B/libop/libop.dylib', 'libop'),
		('libop/libop.h', 'libop'),
		('include/config.h', 'libop'),
		('B/csharp/openpave_csharp.dll', 'csharp'),
		('B/csharp/libopenpave_csharp.so', 'csharp'),
		('B/csharp/libopenpave_csharp.dylib', 'csharp'),
		('B/csharp/OpenPave.dll', 'csharp'),
		('csharp/README.md', 'csharp'),
		('B/java/openpave_java.dll', 'java'),
		('B/java/libopenpave_java.so', 'java'),
		('B/java/libopenpave_java.dylib', 'java'),
		('B/java/openpave.jar', 'java'),
		('java/README.md', 'java'),
		('B/node/openpave.node', 'node'),
	],
	'wasm': [
		('B/wasm/openpave.js', ''),
		('B/wasm/openpave.wasm', ''),
		('wasm/test_wasm.html', ''),
	],
	'matlab': [
		('matlab/openpave_mex.mex*', ''),
		('matlab/openpave.m', ''),
		('matlab/README.md', ''),
	],
}


def version():
	with open(os.path.join(top, 'meson.build')) as f:
		m = re.search(r"^\s*version:\s*'([^']+)'", f.read(), re.M)
	if not m:
		raise SystemExit('no version in meson.build')
	return m.group(1)


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('kind', choices=sorted(CONTENTS))
parser.add_argument('name', help='what to call it, such as windows-x64')
parser.add_argument('build', nargs='?', default='build',
	help='the Meson build directory')
args = parser.parse_args()

files, built = [], 0
for pattern, where in CONTENTS[args.kind]:
	inbuild = pattern.startswith('B/')
	if inbuild:
		pattern = os.path.join(args.build, pattern[2:])
	else:
		pattern = os.path.join(top, pattern)
	for path in sorted(glob.glob(pattern)):
		files.append((path, '/'.join(filter(None,
			[where, os.path.basename(path)]))))
		built += inbuild or '*' in pattern
if not built:
	raise SystemExit(f'nothing to package was found in {args.build}')
files.append((os.path.join(top, 'LICENSE'), 'LICENSE'))

os.makedirs('dist', exist_ok=True)
output = os.path.join('dist', f'openpave-{version()}-{args.name}.zip')
with zipfile.ZipFile(output, 'w', zipfile.ZIP_DEFLATED) as z:
	for path, name in files:
		z.write(path, name)
		print(f'{name:40}{os.path.getsize(path):10} bytes')
print('wrote', output)
