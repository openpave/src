function build(varargin)
%BUILD  Compile the OpenPave.org MEX file (openpave_mex).
%   BUILD compiles the MEX file that the openpave class uses, and leaves
%   it in this directory.  It needs a C++20 compiler: in MATLAB, one that
%   "mex -setup C++" has been run for (Visual C++ 2022 or later on
%   Windows); in GNU Octave, the one that Octave itself was built with.
%   It also needs Python 3 on the path, to make one of the header files.
%
%   Any arguments are passed on to the compiler driver (MEX in MATLAB,
%   MKOCTFILE in Octave), so BUILD -v shows the commands that are run.
%
%   See also OPENPAVE, TEST_OPENPAVE.

	here = fileparts(mfilename('fullpath'));
	top = fileparts(here);
	% The template for the DCP report is made by a Python script, and is
	% only needed while we compile.
	gen = tempname;
	mkdir(gen);
	tidy = onCleanup(@() rmdir(gen,'s'));
	made = false;
	for py = {'python','python3'}
		made = system(sprintf('%s "%s" "%s" "%s"',py{1}, ...
			fullfile(top,'src','dcpsvg.py'),fullfile(top,'src','dcp.h'), ...
			fullfile(gen,'dcpsvg.h'))) == 0;
		if made
			break;
		end
	end
	if ~made
		error('openpave:build', ...
			'Python 3 is needed to make dcpsvg.h, and could not be run.');
	end
	% libop.cpp is compiled in, along with the core code that it uses.
	src = { ...
		fullfile(here,'openpave_matlab.cpp'), ...
		fullfile(top,'libop','libop.cpp'), ...
		fullfile(top,'src','dcp.cpp'), ...
		fullfile(top,'src','linalg.cpp'), ...
		fullfile(top,'src','numerics.cpp'), ...
		fullfile(top,'src','pavement.cpp'), ...
		fullfile(top,'src','statistics.cpp'), ...
		fullfile(top,'src','thermal.cpp')};
	opts = { ...
		['-I' fullfile(top,'include')], ...
		['-I' fullfile(top,'src')], ...
		['-I' fullfile(top,'libop')], ...
		['-I' gen], ...
		'-DBUILD_DLL', ...
		'-DLIBOP_STATIC'};
	% Everything is compiled as C++20, with include/config.h forced in
	% first.
	gnuflags = '-std=c++20 -include config.h';

	if exist('OCTAVE_VERSION','builtin')
		% mkoctfile takes its compiler flags from the environment.
		old = getenv('CXXFLAGS');
		restore = onCleanup(@() setenv('CXXFLAGS',old));
		setenv('CXXFLAGS', ...
			[strtrim(mkoctfile('-p','CXXFLAGS')) ' ' gnuflags]);
		mkoctfile('--mex','-o',fullfile(here,'openpave_mex'), ...
			opts{:},varargin{:},src{:});
	else
		cc = mex.getCompilerConfigurations('C++','Selected');
		if isempty(cc)
			error('openpave:build', ...
				'No C++ compiler is set up: run "mex -setup C++" first.');
		end
		if strcmp(cc(1).Manufacturer,'Microsoft')
			flags = 'COMPFLAGS=$COMPFLAGS /std:c++20 /EHsc /FIconfig.h';
		else
			flags = ['CXXFLAGS=$CXXFLAGS ' gnuflags];
		end
		mex(flags,opts{:},'-outdir',here,'-output','openpave_mex', ...
			varargin{:},src{:});
	end
	fprintf('Built %s\n',which('openpave_mex'));
end
