# The Node.js addon (openpave.node), a wrapper for the libop C API.
#
# This needs node, and the two header packages from package.json:
#     cd node && npm install
# It uses Node-API, so the addon does not depend on the version of Node
# that it was built with.

napi_paths = run_command(node, files('napi-paths.js'), check: false)
if napi_paths.returncode() != 0
	if get_option('node').enabled()
		error('The node addon needs "npm install" to be run in node/.')
	endif
	message('Not building the node addon: run "npm install" in node/ first.')
	subdir_done()
endif
napi_paths = napi_paths.stdout().strip().split('\n')
napi_inc = include_directories(napi_paths[0].strip(), napi_paths[1].strip())
napi_def = napi_paths[2].strip()

# On Windows the addon links against node.exe, so it needs an import
# library made from the list of Node-API functions.
napi_link = []
if host_machine.system() == 'windows'
	if msvc_like
		machine = {'x86_64': 'X64', 'x86': 'X86', 'aarch64': 'ARM64'}
		napi_link += custom_target('node_api_lib',
			input: napi_def,
			output: 'node_api.lib',
			command: [find_program('lib'), '/nologo', '/def:@INPUT@',
				'/out:@OUTPUT@',
				'/machine:' + machine[host_machine.cpu_family()]],
		)
	else
		napi_link += custom_target('node_api_lib',
			input: napi_def,
			output: 'libnode_api.a',
			command: [find_program('dlltool'), '-d', '@INPUT@',
				'-l', '@OUTPUT@'],
		)
	endif
endif

# libop.cpp is compiled in, rather than linking to the shared library, so
# that the addon can catch its error messages and has no other files.
addon = shared_module('openpave',
	'openpave_node.cpp',
	'../libop/libop.cpp',
	name_prefix: '',
	name_suffix: 'node',
	cpp_args: build_args + [
		'-DBUILD_DLL',
		'-DLIBOP_STATIC',
		'-DNAPI_VERSION=8',
		'-DNAPI_CPP_EXCEPTIONS',
	],
	include_directories: [napi_inc, include_directories('../libop')],
	dependencies: openpave_dep,
	link_with: napi_link,
	gnu_symbol_visibility: 'hidden',
)

test('node', node,
	args: [files('test.js'), addon.full_path()],
	depends: addon,
	timeout: 300,
)
