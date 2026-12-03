# libop - the C wrapper API, as libop.dll or libop.so.

if host_machine.system() == 'windows'
	libop_deps = [cxx.find_library('user32')]
else
	libop_deps = []
endif

libop = shared_library('op',
	'libop.cpp',
	name_prefix: 'lib',
	cpp_args: build_args + ['-DBUILD_DLL'],
	dependencies: [openpave_dep] + libop_deps,
	gnu_symbol_visibility: 'hidden',
	install: true,
)

libop_dep = declare_dependency(
	link_with: libop,
	include_directories: [include_directories('.'), inc],
	compile_args: config_args,
)

install_headers('libop.h', '../include/config.h', subdir: 'openpave')

pkg = import('pkgconfig')
pkg.generate(libop,
	name: 'libop',
	description: 'OpenPave.org pavement engineering C API',
	subdirs: 'openpave',
	extra_cflags: config_args,
)
