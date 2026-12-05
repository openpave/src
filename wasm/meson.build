# The WebAssembly module (openpave.js and openpave.wasm).  Set up with:
#     meson setup op-wasm --cross-file wasm/emscripten.ini --buildtype=release

wasm_link_args = [
	'-lembind',
	# Without this at link time an exception in the C++ code aborts the
	# whole module, rather than being thrown in JavaScript.
	'-fexceptions',
	# This must match how the code was compiled (see build_args), since it
	# picks the version of the embind library that is linked in.
	'-fno-rtti',
	'--no-entry',
	'-sMODULARIZE=1',
	'-sEXPORT_ES6=1',
	'-sEXPORT_NAME=OP',
	'-sENVIRONMENT=web,node',
	'-sFILESYSTEM=0',
	# Do not use eval() or new Function(), so that the module works on
	# pages with a strict content security policy.
	'-sDYNAMIC_EXECUTION=0',
	'-sWASM_BIGINT',
	'-sALLOW_MEMORY_GROWTH=1',
]
# Minify the JavaScript (this needs Java, or the closure compiler from npm).
if not get_option('debug')
	wasm_link_args += ['--closure=1']
endif

executable('openpave',
	'wasm.cpp',
	# embind cannot name unbound types without RTTI.
	cpp_args: build_args + ['-DEMSCRIPTEN_HAS_UNBOUND_TYPE_NAMES=0'],
	link_args: wasm_link_args,
	dependencies: openpave_dep,
	name_suffix: 'js',
)
