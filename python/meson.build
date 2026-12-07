# The Python module (openpave.py), and the extension module which it uses
# (_openpave), a wrapper for the libop C API.
#
# This is built for the Python that is running Meson, and needs its
# headers (the python3-dev or python3-devel package on Linux).  It uses
# the limited API, so the module does not depend on the version of Python
# that it was built with.

py_dep = py.dependency(required: get_option('python'))
if not py_dep.found()
	message('Not building the python module: the Python headers are missing.')
	subdir_done()
endif

# libop.cpp is compiled in, rather than linking to the shared library, so
# that the module can catch its error messages and has no other files.
py_module = py.extension_module('_openpave',
	'openpave_python.cpp',
	'../libop/libop.cpp',
	cpp_args: build_args + [
		'-DBUILD_DLL',
		'-DLIBOP_STATIC',
	],
	include_directories: include_directories('../libop'),
	dependencies: openpave_dep,
	limited_api: '3.9',
	gnu_symbol_visibility: 'hidden',
	install: true,
)

py.install_sources('openpave.py')

test('python', py,
	args: [files('test.py'), meson.current_build_dir()],
	depends: py_module,
	timeout: 300,
)
