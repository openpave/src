# The WebAssembly module (openpave.js and openpave.wasm).  Set up with:
#     meson setup op-wasm --cross-file wasm/emscripten.ini --buildtype=release

wasm_link_args = [
	'-lembind',
	'-sMODULARIZE=1',
	'-sEXPORT_ES6=1',
	'-sEXPORT_NAME=OP',
	'-sALLOW_MEMORY_GROWTH=1',
]

executable('openpave',
	'wasm.cpp',
	cpp_args: build_args,
	link_args: wasm_link_args,
	dependencies: openpave_dep,
	name_suffix: 'js',
)
