#
#	MESON.BUILD - Build description for the OpenPave.org source.
#
#	Standalone:
#	    meson setup op-dbg                        (debug build)
#	    meson setup op-opt --buildtype=release    (optimised build)
#	    meson compile -C op-dbg
#	    meson test -C op-dbg
#	On Windows add --vsenv to the setup command to find Visual C++.
#
#	As a subproject, in the parent project's meson.build:
#	    openpave_dep = dependency('openpave',
#	        fallback: ['openpave', 'openpave_dep'])
#	Only the core static library is built in that case.
#

project('openpave', 'cpp',
	version: '1.5',
	license: 'ADDL-1.0',
	meson_version: '>=1.3.0',
	default_options: [
		'cpp_std=c++20',
		'warning_level=2',
		'buildtype=debug',
		'default_library=static',
	],
)

cxx = meson.get_compiler('cpp')
msvc_like = cxx.get_argument_syntax() == 'msvc'

# Everything is compiled with include/config.h forced in first.
if msvc_like
	config_args = ['-FIconfig.h']
else
	config_args = ['-include', 'config.h']
endif

# DEBUG changes the inline code in the headers (set.h, table.h), so
# anything using the C++ headers must be built the same way we are.
# The C API in libop.h does not care, so it only gets config_args.
header_args = config_args
if get_option('buildtype') == 'debug'
	header_args += ['-DDEBUG']
endif

# These only apply to our own code, not to anything that uses us.
build_args = []
if msvc_like
	build_args += ['-GF', '-Gy']
	# Do not add -fp:fast here: numerics.cpp relies on infinities and
	# NaNs, and test_numerics aborts when it is built that way.
	if get_option('optimization') in ['2', '3']
		build_args += ['-GS-']
	endif
else
	build_args += cxx.get_supported_arguments(
		'-fexceptions',
		'-Wconversion',
		'-Winit-self',
		'-Wmissing-format-attribute',
		'-Wpacked',
		'-Wpointer-arith',
		'-Wshadow',
		'-Wstrict-aliasing=2',
		'-Wswitch-enum',
		'-Wunsafe-loop-optimizations',
		'-Wwrite-strings',
		'-Wctor-dtor-privacy',
		'-Wold-style-cast',
		'-Woverloaded-virtual',
		'-Wsign-promo',
	)
endif
# None of the code needs RTTI, and the WebAssembly module is smaller
# without it (see wasm/meson.build).
if host_machine.system() == 'emscripten'
	build_args += ['-fno-rtti']
endif

inc = include_directories('include', 'src')

sys_deps = [
	cxx.find_library('m', required: false),
	cxx.find_library('rt', required: false),
]

# The template for the DCP report, which is made with the Python that is
# running Meson.
dcpsvg_h = custom_target('dcpsvg.h',
	input: ['src/dcpsvg.py', 'src/dcp.h'],
	output: 'dcpsvg.h',
	command: [import('python').find_installation(), '@INPUT@', '@OUTPUT@'],
)

# The core code, as a static library.
openpave_lib = static_library('openpave',
	'src/dcp.cpp', dcpsvg_h,
	'src/linalg.cpp',
	'src/numerics.cpp',
	'src/pavement.cpp',
	'src/statistics.cpp',
	'src/thermal.cpp',
	include_directories: inc,
	cpp_args: header_args + build_args,
	dependencies: sys_deps,
	pic: true,
)

# What an in-tree or parent project needs to use the core code.
openpave_dep = declare_dependency(
	link_with: openpave_lib,
	include_directories: inc,
	compile_args: header_args,
	dependencies: sys_deps,
)
meson.override_dependency('openpave', openpave_dep)

standalone = not meson.is_subproject()

if host_machine.system() == 'emscripten'
	if standalone
		subdir('wasm')
	endif
	subdir_done()
endif

if get_option('libop').disable_auto_if(not standalone).allowed()
	subdir('libop')
endif
if get_option('fem3d').disable_auto_if(not standalone).allowed()
	subdir('fem3d')
endif
if get_option('tests').disable_auto_if(not standalone).allowed()
	subdir('test')
endif
node = find_program('node',
	required: get_option('node').disable_auto_if(not standalone))
if node.found()
	subdir('node')
endif
py = import('python').find_installation(
	required: get_option('python').disable_auto_if(not standalone))
if py.found()
	subdir('python')
endif
if get_option('csharp').disable_auto_if(not standalone).allowed()
	subdir('csharp')
endif
if get_option('java').disable_auto_if(not standalone).allowed()
	subdir('java')
endif
