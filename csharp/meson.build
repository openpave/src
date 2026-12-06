# The C# classes (OpenPave.dll), and the shared library of C functions
# which they call to get at the C++ classes (openpave_csharp).
#
# The shared library is always built.  The C# is only compiled, and
# tested, if Meson finds a C# compiler (csc or mcs); it is one file, so
# it can just as well be added to a project of your own.

# C# looks for openpave_csharp.dll, or libopenpave_csharp.so.
csharp_native = shared_library('openpave_csharp',
	'openpave_csharp.cpp',
	name_prefix: host_machine.system() == 'windows' ? '' : 'lib',
	cpp_args: build_args,
	dependencies: openpave_dep,
	gnu_symbol_visibility: 'hidden',
	install: true,
)

if not add_languages('cs', native: false, required: get_option('csharp'))
	message('Not compiling the C# classes: there is no C# compiler.')
	subdir_done()
endif

csharp_lib = shared_library('OpenPave', 'OpenPave.cs')
csharp_test = executable('test_csharp', 'test.cs',
	link_with: csharp_lib,
)

# The program has to be able to find the shared library.
csharp_env = environment()
csharp_env.prepend('PATH', meson.current_build_dir())
csharp_env.prepend('LD_LIBRARY_PATH', meson.current_build_dir())
test('csharp', csharp_test,
	env: csharp_env,
	depends: csharp_native,
	timeout: 300,
)
