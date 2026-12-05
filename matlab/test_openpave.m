function test_openpave()
%TEST_OPENPAVE  Test the openpave class and its MEX file.
%   Run BUILD first.  This raises an error at the first thing that is
%   wrong, and prints a message at the end if everything passed.

	OP = openpave;
	assert(ischar(OP.version()) && ~isempty(OP.version()));
	assert(numel(openpave.names) == 27);

	% A three layer system with one load and three points down the centre.
	h = [100 200 0]; E = [3000 300 100]; v = [0.35 0.35 0.35];
	f = [1 1 1];
	pz = [0 100 300];

	% All in one call.
	res = OP.OP_LE_Calc(0,h,E,v,f,0,0,40e3,0.7,0,[0 0 0],[0 0 0],pz,[0 0 0]);
	assert(isa(res,'double') && isequal(size(res),[27 3]));
	assert(all(isfinite(res(:))));
	% The vertical stress at the surface under the load is the pressure
	% (compression is negative), and the surface moves down.
	close(res(3,1),-0.7,1e-6,'surface vertical stress');
	assert(res(15,1) > 0,'surface deflection');
	% Stress and deflection die away with depth.
	assert(abs(res(3,2)) < abs(res(3,1)));
	assert(res(15,3) < res(15,1));
	% Rows can be picked out by name.
	assert(isequal(OP.result(res,'dzz'),res(15,:)));
	assert(isequal(OP.result(res,{'szz','DZZ'}),res([3 15],:)));
	raises('openpave:badArgument','unknown',@() OP.result(res,'abc'));

	% Columns and other classes of number work as arguments too.
	res2 = OP.OP_LE_Calc(uint8(0),h',single(E),v,f,0,0,40e3,0.7,0, ...
		int32([0;0;0]),[0 0 0],single(pz),uint32([0 0 0]));
	assert(isequal(res2,res));

	% The same system built up with a token gives the same answers.
	t = OP.OP_LE_Create();
	assert(t > 0);
	for i = 1:numel(h)
		OP.OP_LE_AddLayer(t,h(i),E(i),v(i),f(i));
	end
	OP.OP_LE_AddLoad(t,0,0,40e3,0.7,0);
	for i = 1:numel(pz)
		OP.OP_LE_AddPoint(t,0,0,pz(i),0);
	end
	assert(OP.OP_LE_NumResults(t) == 0);
	raises('openpave:failed','No results',@() OP.OP_LE_Results(t));
	OP.OP_LE_Calculate(t,0);
	assert(OP.OP_LE_NumResults(t) == 3);
	all_res = OP.OP_LE_Results(t);
	assert(isequal(size(all_res),[27 3]));
	% The points are kept in order, so each must match one of the first
	% set.  Result numbers count from zero.
	for i = 1:3
		one = OP.OP_LE_Result(t,i-1);
		assert(isequal(size(one),[27 1]));
		assert(isequal(one,all_res(:,i)));
		match = false;
		for j = 1:3
			match = match || all(abs(one-res(:,j)) ...
				<= 1e-9*max(1,abs(one)));
		end
		assert(match,sprintf('token result %d matches',i));
	end
	raises('openpave:badIndex','result number',@() OP.OP_LE_Result(t,3));
	OP.OP_LE_Reset(t);

	% Load groups: two groups with different loads at the same place.
	tg = OP.OP_LE_Create();
	for i = 1:numel(h)
		OP.OP_LE_AddLayer(tg,h(i),E(i),v(i),f(i));
	end
	OP.OP_LE_AddGroupLoad(tg,0,0,0,40e3,0.7,0);
	OP.OP_LE_AddGroupLoad(tg,1,0,0,80e3,0.7,0);
	OP.OP_LE_AddPoint(tg,0,0,0,0);
	OP.OP_LE_Calculate(tg,0);
	assert(OP.OP_LE_NumGroups(tg) == 2);
	g0 = OP.OP_LE_GroupResults(tg,0);
	g1 = OP.OP_LE_GroupResults(tg,1);
	assert(isequal(size(g0),[27 1]));
	single_res = OP.OP_LE_Calc(0,h,E,v,f,0,0,40e3,0.7,0,0,0,0,0);
	close(g0(15),single_res(15),1e-9,'group 0 deflection');
	assert(g1(15) > g0(15),'bigger load deflects more');
	assert(isequal(OP.OP_LE_GroupResult(tg,1,0),g1));
	raises('openpave:badIndex','group number', ...
		@() OP.OP_LE_GroupResults(tg,2));
	OP.OP_LE_Reset(tg);

	% Errors from the library are raised, with its message.
	raises('openpave:failed','Invalid token', ...
		@() OP.OP_LE_AddLayer(t,100,3000,0.35,1));
	raises('openpave:failed','Invalid token',@() OP.OP_LE_Result(12345,0));

	% Bad arguments are caught before they get to the library.
	raises('openpave:badArgument','argument 1 must be a number', ...
		@() OP.OP_LE_AddLayer('x',100,3000,0.35,1));
	raises('openpave:badArgument','argument 2 must be a number', ...
		@() OP.OP_LE_AddLayer(t,[100 200],3000,0.35,1));
	raises('openpave:badArgument','takes 5 arguments (4 given)', ...
		@() openpave_mex('OP_LE_AddLayer',t,100,3000,0.35));
	raises('openpave:badArgument','returns 0 values', ...
		@() one_output('OP_LE_Reset',t));
	raises('openpave:badFunction','no function called', ...
		@() openpave_mex('OP_LE_Nothing'));
	raises('openpave:badArgument','array of numbers', ...
		@() OP.OP_LE_Calc(0,h,'abc',v,f,0,0,40e3,0.7,0,0,0,0,0));
	raises('openpave:badArgument','array of numbers', ...
		@() OP.OP_LE_Calc(0,h,E*1i,v,f,0,0,40e3,0.7,0,0,0,0,0));
	raises('openpave:badValue','must have 3 values', ...
		@() OP.OP_LE_Calc(0,h,3000,v,f,0,0,40e3,0.7,0,0,0,0,0));
	raises('openpave:badValue','non-negative integers', ...
		@() OP.OP_LE_Calc(0,h,E,v,f,0,0,40e3,0.7,0,0,0,0,-1));

	% The CalME version of the calculation returns a fixed size table.
	cal = OP.OP_LE_Calc_CalME(0,h,E,v,f,0,0,0.7,150,0,0,50,1);
	assert(isequal(size(cal),[150 18]));
	assert(all(isfinite(cal(:))));

	% Backcalculation: make deflections from known moduli, then recover
	% them.
	px = [0 200 300 450 600 900 1200 1500 1800];
	zero = zeros(size(px));
	bowl = OP.OP_LE_Calc(0,h,E,v,f,0,0,40,0,150,px,zero,zero,zero);
	dz = OP.result(bowl,'dzz');
	[back,converged] = OP.OP_LE_BackCalc(1e-4,0,1e-12,12,h, ...
		[2000;200;150],v,f,0,0,40,0,150,px,zero,dz);
	assert(islogical(converged) && converged);
	% The moduli come back in the shape that they went in.
	assert(isequal(size(back),[3 1]));
	for i = 1:3
		close(back(i),E(i),0.02,sprintf('backcalculated modulus %d',i));
	end
	% Two drops at different loads, given by force or by pressure.
	bowl2 = OP.OP_LE_Calc(0,h,E,v,f,0,0,60,0,150,px,zero,zero,zero);
	dz2 = [dz OP.result(bowl2,'dzz')];
	back = OP.OP_LE_BackCalc(1e-4,0,1e-12,12,h,[2000 200 150],v,f, ...
		0,0,[40 60],0,150,px,zero,dz2);
	pr = [40 60]/(pi*150^2);
	backp = OP.OP_LE_BackCalc(1e-4,0,1e-12,12,h,[2000 200 150],v,f, ...
		0,0,0,pr,150,px,zero,dz2);
	for i = 1:3
		close(back(i),E(i),0.02,sprintf('two drop modulus %d',i));
		close(backp(i),E(i),0.02,sprintf('two drop modulus %d',i));
	end
	% Only one of them can change from drop to drop.
	raises('openpave:badValue','ap must be the same', ...
		@() OP.OP_LE_BackCalc(1e-4,0,1e-12,12,h,[2000 200 150],v,f, ...
			0,0,[40 60],[0 0.1],150,px,zero,dz2));
	raises('openpave:badValue','al must be zero', ...
		@() OP.OP_LE_BackCalc(1e-4,0,1e-12,12,h,[2000 200 150],v,f, ...
			0,0,[0 60],pr,150,px,zero,dz2));
	raises('openpave:failed','without layers', ...
		@() OP.OP_LE_BackCalc(1e-4,0,1e-12,12,[],[],[],[],0,0,40,0,150, ...
			px,zero,dz));

	% Heat transfer: a uniform temperature with a matching surface stays
	% put.
	nd = [0 50 100 200 300];
	ht = OP.OP_HT_Init([100 200],[0.5 0.5],nd,20*ones(size(nd)),1,1);
	assert(ht ~= 0,'a token is never zero');
	OP.OP_HT_Step(ht,[20 20 20],20);
	temps = OP.OP_HT_Interpolate(ht,[25;150;250]);
	assert(isequal(size(temps),[3 1]));
	for i = 1:3
		close(temps(i),20,1e-6,'temperature');
	end
	OP.OP_HT_Reset(ht);
	raises('openpave:failed','bandwidth', ...
		@() OP.OP_HT_Init([100 200],[0.5 0.5],nd,20*ones(size(nd)),3,1));
	% The depths to interpolate at can be in any order.
	nd = [0 100 200 300];
	ht = OP.OP_HT_Init(300,0.5,nd,[0 10 40 90],1,1);
	temps = OP.OP_HT_Interpolate(ht,[250 50 300 100 150 0]);
	want = [65 5 90 10 25 0];
	assert(isequal(size(temps),size(want)));
	for i = 1:numel(want)
		close(temps(i),want(i),1e-9,'unsorted temperature');
	end
	% They come back in the shape that they went in.
	pd = reshape([0 100 200 300 0 100 200 300],[2 2 2]);
	temps = OP.OP_HT_Interpolate(ht,pd);
	assert(isequal(size(temps),[2 2 2]));
	assert(isequal(temps(:)',[0 10 40 90 0 10 40 90]));
	assert(isequal(size(OP.OP_HT_Interpolate(ht,zeros(0,3))),[0 3]));
	% The MEX file stays in memory while there are tokens in use, so
	% that they stay good.
	if ~exist('OCTAVE_VERSION','builtin')
		assert(mislocked('openpave_mex'),'locked with a token in use');
		clear mex
		temps = OP.OP_HT_Interpolate(ht,[250 50]);
		assert(isequal(temps,[65 5]),'the token outlives "clear mex"');
		lost = OP.OP_LE_Create(); %#ok<NASGU>
		OP.release();
		assert(~mislocked('openpave_mex'),'unlocked by release');
		raises('openpave:failed','Invalid token', ...
			@() OP.OP_HT_Interpolate(ht,0));
		ht = OP.OP_HT_Init(300,0.5,nd,[0 10 40 90],1,1);
	end
	OP.OP_HT_Reset(ht);
	% A mesh that goes below the last layer is an error.
	raises('openpave:failed','below the layers', ...
		@() OP.OP_HT_Init([100 100],[0.5 0.5],nd,20*ones(size(nd)),1,1));

	% Check the heat transfer against a plain MATLAB version of the same
	% finite element model, for each kind of element, with three layers,
	% uneven nodes and a daily cycle of surface temperatures.
	hl = [60 60 480]; D = [2000 2000 3500];
	nd = [0:15:120 160:40:600];
	nt = 20+5*nd/600;
	tt = 20+10*sin((1:48)*2*pi/24);
	tb = 25;
	for nw = [1 2 4]
		ref = ht_reference(hl,D,nd,nt,nw,1,tt,tb);
		ht = OP.OP_HT_Init(hl,D,nd,nt,nw,1);
		OP.OP_HT_Step(ht,tt,tb);
		temps = OP.OP_HT_Interpolate(ht,nd);
		for i = 1:numel(nd)
			close(temps(i),ref(i),1e-9, ...
				sprintf('temperature at node %d with nw = %d',i,nw));
		end
		if nw == 1
			% Between the nodes of the simplest element it is a line.
			pd = [7.5 100 300];
			mid = OP.OP_HT_Interpolate(ht,pd);
			want = interp1(nd,ref,pd);
			for i = 1:numel(pd)
				close(mid(i),want(i),1e-9,'temperature between nodes');
			end
		end
		OP.OP_HT_Reset(ht);
	end
	% The surface has cooled the top, and the bottom has not moved.
	assert(ref(3) < 19 && ref(end) == tb);

	fprintf('openpave for MATLAB: all tests passed\n');
end

function close(a, b, tol, what)
	assert(abs(a-b) <= tol*max(1,abs(b)), ...
		sprintf('%s: %g should be %g',what,a,b));
end

function T = ht_reference(h, D, nd, nt, nw, dt, tt, tb)
%HT_REFERENCE  One dimensional heat transfer, to check OP_HT_* against.
%   This is the same finite element model (elements with nw+1 nodes, and
%   Crank-Nicolson steps in time, with the temperature fixed at the top
%   and the bottom), but with full matrices and MATLAB's own solver.  It
%   returns the temperature at each node after a step for each of tt.
	switch nw
	case 1
		Ke = [1/2 -1/2; -1/2 1/2];
		Fe = [2/3 1/3; 1/3 2/3];
	case 2
		Ke = [7/6 -4/3 1/6; -4/3 8/3 -4/3; 1/6 -4/3 7/6];
		Fe = [4/15 2/15 -1/15; 2/15 16/15 2/15; -1/15 2/15 4/15];
	case 4
		Ke = [  985/378 -3424/945   508/315  -736/945  347/1890; ...
		      -3424/945  1664/189 -2368/315  2944/945  -736/945; ...
		        508/315 -2368/315    248/21 -2368/315   508/315; ...
		       -736/945  2944/945 -2368/315  1664/189 -3424/945; ...
		       347/1890  -736/945   508/315 -3424/945   985/378];
		Fe = [ 292/2835  296/2835   -58/945     8/405  -29/2835; ...
		       296/2835   256/405  -128/945  256/2835     8/405; ...
		        -58/945  -128/945   208/315  -128/945   -58/945; ...
		          8/405  256/2835  -128/945   256/405  296/2835; ...
		       -29/2835     8/405   -58/945  296/2835  292/2835];
	end
	n = numel(nd);
	lb = cumsum(h);
	KK = zeros(n);
	FF = zeros(n);
	for j = 1:nw:n-nw
		e = j:j+nw;
		% The layer that this element is in.
		il = find(lb > nd(j),1);
		len = nd(j+nw)-nd(j);
		KK(e,e) = KK(e,e)+D(il)*2/len*Ke;
		FF(e,e) = FF(e,e)+len/2*Fe;
	end
	E = KK+2*FF/dt;
	Et = E(:,1);
	Eb = E(:,n);
	E(1,:) = 0; E(:,1) = 0; E(n,:) = 0; E(:,n) = 0;
	E(1,1) = 1; E(n,n) = 1;
	T = nt(:);
	g = 2*T/dt;
	for i = 1:numel(tt)
		b = FF*g-tt(i)*Et-tb*Eb;
		b(1) = tt(i);
		b(n) = tb;
		T = E\b;
		g = 4*T/dt-g;
	end
end

function x = one_output(varargin)
	x = openpave_mex(varargin{:});
end

function raises(id, match, func)
	try
		func();
	catch e
		assert(strcmp(e.identifier,id), ...
			sprintf('"%s" should be "%s" (%s)',e.identifier,id,e.message));
		assert(~isempty(strfind(e.message,match)), ...
			sprintf('"%s" lacks "%s"',e.message,match)); %#ok<STREMP>
		return;
	end
	error('openpave:test','%s did not raise %s',func2str(func),id);
end
