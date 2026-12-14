# Each of these is one source file, built as test_<name> and run by
# "meson test".
unit_tests = [
	'ctti',
	'dcp',
	'fft',
	'listen',
	'matrix',
	'numerics',
	'pavement',
	'randomvar',
	'rng',
	'set',
	'table',
	'task',
	'thermal',
	'variant',
]

# task.h starts std::threads, which need -pthread on some platforms.
threads_dep = dependency('threads')

foreach t : unit_tests
	exe = executable('test_' + t,
		'test_' + t + '.cpp',
		cpp_args: build_args,
		dependencies: [openpave_dep, threads_dep],
	)
	test(t, exe, timeout: 1800)
endforeach

# The scratch test program (test.exe in the old build; 'test' is a
# reserved target name in Meson).  This is not run automatically.
executable('optest',
	'test.cpp',
	'test_backcalc.cpp',
	cpp_args: build_args,
	dependencies: openpave_dep,
)
