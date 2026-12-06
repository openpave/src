# The Java classes (openpave.jar), and the shared library which they call
# to get at the C++ classes (openpave_java), through the Java Native
# Interface.  This is only built if there is a Java Development Kit.

# The compiler has to be found first, since that is how Meson finds the
# headers for the Java Native Interface.
if not add_languages('java', native: false, required: get_option('java'))
	message('Not building the Java classes: there is no Java compiler.')
	subdir_done()
endif
jni_dep = dependency('jni', version: '>=1.8', required: get_option('java'))
if not jni_dep.found()
	message('Not building the Java classes: there are no JNI headers.')
	subdir_done()
endif

# Java looks for openpave_java.dll, or libopenpave_java.so.
java_native = shared_library('openpave_java',
	'openpave_java.cpp',
	name_prefix: host_machine.system() == 'windows' ? '' : 'lib',
	cpp_args: build_args,
	dependencies: [openpave_dep, jni_dep],
	gnu_symbol_visibility: 'hidden',
	install: true,
)

# Java 8 is enough.  Not every member has a comment in the form that
# javadoc wants, which the higher warning levels would complain of.
java_args = ['-source', '8', '-target', '8', '-Xlint:-options',
	'-Xdoclint:all,-missing']

java_lib = jar('openpave',
	'org/openpave/DeflData.java',
	'org/openpave/Direction.java',
	'org/openpave/FemThermal.java',
	'org/openpave/LEBackcalc.java',
	'org/openpave/LELayer.java',
	'org/openpave/LESystem.java',
	'org/openpave/Native.java',
	'org/openpave/OpenPave.java',
	'org/openpave/OpenPaveException.java',
	'org/openpave/PaveData.java',
	'org/openpave/PaveLoad.java',
	'org/openpave/PavePoint.java',
	'org/openpave/Point2D.java',
	'org/openpave/Point3D.java',
	'org/openpave/Quantity.java',
	'org/openpave/ResultType.java',
	java_args: java_args,
	install: true,
	install_dir: get_option('datadir') / 'java',
)
java_test = jar('test_java', 'Test.java',
	main_class: 'Test',
	link_with: java_lib,
	java_args: java_args,
)

# The classes have to be able to find the shared library.
java = find_program('java', required: false)
if java.found()
	test('java', java,
		args: [
			'-Djava.library.path=' + meson.current_build_dir(),
			'-cp', java_lib.full_path() + (host_machine.system() == 'windows'
				? ';' : ':') + java_test.full_path(),
			'Test',
		],
		depends: [java_native, java_lib, java_test],
		timeout: 300,
	)
endif
