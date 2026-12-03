// Print the paths the build needs, one per line: the node-addon-api
// include directory, the Node-API include directory, and the Node-API
// .def file (for making an import library on Windows).  They are given
// relative to this directory, which is what Meson wants.  This is run by
// meson.build; it fails if "npm install" has not been run here.
const path = require('path');
const headers = require('node-api-headers');

for (const p of [
	path.dirname(require.resolve('node-addon-api/package.json')),
	headers.include_dir,
	headers.def_paths.node_api_def,
])
	console.log(path.relative(__dirname, p).split(path.sep).join('/'));
