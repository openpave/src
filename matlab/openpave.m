classdef openpave
%OPENPAVE  OpenPave.org pavement engineering calculations.
%   The methods of this class are the functions in libop/libop.h (layered
%   elastic analysis, backcalculation and heat transfer), with the same
%   names and the same arguments in the same order, except that:
%     - the lengths of arrays are taken from the arrays, so the count
%       arguments (nl, na, np, nd, nn, nt) are left out;
%     - output arrays are returned, rather than being passed in; and
%     - errors are raised as errors, rather than returned.
%
%   They are all static, so they are called as openpave.OP_LE_Calc(...),
%   or with a shorter name for the class:
%       OP = openpave;
%       res = OP.OP_LE_Calc(...);
%
%   Arrays can be rows or columns.  The units only have to be consistent:
%   with lengths in mm and moduli and pressures in MPa, loads are in N.
%   A load is a circle, given by any two of its force, pressure and
%   radius, with the third as zero.
%
%   Results have 27 rows and a column for each point.  The rows are named
%   in openpave.names, and openpave.result picks rows out by name:
%       res = openpave.OP_LE_Calc(0, h, E, v, f, 0, 0, 40e3, 0.7, 0, ...
%           [0 0 0], [0 0 0], [0 100 300], [0 0 0]);
%       dz = openpave.result(res, 'dzz');
%
%   NOTE: layer, load, group and result numbers (the arguments p, l, g
%   and i) count from zero, as they do in libop.h.  The layer for a point
%   (pl) counts from one, with zero meaning that it is worked out from
%   the depth.
%
%   The calculations are in the MEX file openpave_mex, which is made by
%   running build.m in this directory.
%
%   See also OPENPAVE.OP_LE_CALC, OPENPAVE.OP_LE_CREATE,
%   OPENPAVE.OP_LE_BACKCALC, OPENPAVE.OP_HT_INIT, OPENPAVE.RESULT.

	properties (Constant)
		% The names of the 27 rows of a result, in order: stresses,
		% principal and shear stresses, deflections, strains, and
		% principal and shear strains.
		names = {'sxx','syy','szz','sxy','sxz','syz', ...
			'sp1','sp2','sp3','ss1','ss2','ss3', ...
			'dxx','dyy','dzz', ...
			'exx','eyy','ezz','exy','exz','eyz', ...
			'ep1','ep2','ep3','es1','es2','es3'};
	end

	methods (Static)
		function v = version()
		%VERSION  The version of the OpenPave.org code, as text.
			v = openpave_mex('version');
		end

		function x = result(res, name)
		%RESULT  Pick rows out of a result by name.
		%   X = OPENPAVE.RESULT(RES, NAME) returns the row of RES (a
		%   result with 27 rows) called NAME, which is one of
		%   openpave.names ('szz' or 'dzz', for example).  NAME can
		%   also be a cell array of names, to get a row for each.
			if size(res,1) ~= 27
				error('openpave:badArgument', ...
					'openpave.result: a result has 27 rows');
			end
			[found,idx] = ismember(lower(name),openpave.names);
			if ~all(found)
				error('openpave:badArgument', ...
					'openpave.result: unknown result name');
			end
			x = res(idx,:);
		end

		function res = OP_LE_Calc(flags, h, E, v, f, ax, ay, al, ap, ...
				ar, px, py, pz, pl)
		%OP_LE_CALC  Layered elastic calculation with circular loads.
		%   RES = OPENPAVE.OP_LE_CALC(FLAGS, H, E, V, F, AX, AY, AL, AP,
		%   AR, PX, PY, PZ, PL) calculates the response of a layered
		%   system, all in one call.
		%     FLAGS           method: 0 default, 1 fast, 2 dirty,
		%                     3 Odemark, 4 fast numerical, 255 accurate
		%     H, E, V, F      for each layer: thickness (0 for the
		%                     semi-infinite last layer), modulus,
		%                     Poisson's ratio and friction with the
		%                     layer below (0 to 1)
		%     AX, AY          for each load: the centre
		%     AL, AP, AR      for each load: force, pressure and
		%                     radius (one of them 0, to be worked out)
		%     PX, PY, PZ      for each point: where it is
		%     PL              for each point: its layer (0 for auto)
		%   RES has 27 rows (see openpave.names) and a column for each
		%   point.
			res = openpave_mex('OP_LE_Calc',flags,h,E,v,f,ax,ay,al,ap, ...
				ar,px,py,pz,pl);
		end

		function res = OP_LE_Calc_CalME(flags, h, E, v, f, ax, ay, ap, ...
				ar, px, py, pz, pl)
		%OP_LE_CALC_CALME  Layered elastic calculation, as CalME uses it.
		%   RES = OPENPAVE.OP_LE_CALC_CALME(FLAGS, H, E, V, F, AX, AY,
		%   AP, AR, PX, PY, PZ, PL) is like OP_LE_CALC, but with CalME's
		%   units and sign conventions, loads given by pressure and
		%   radius, and no more than 150 points.  RES has 150 rows (one
		%   for each point) and 18 columns.
			res = openpave_mex('OP_LE_Calc_CalME',flags,h,E,v,f,ax,ay, ...
				ap,ar,px,py,pz,pl);
		end

		function token = OP_LE_Create()
		%OP_LE_CREATE  Start a layered elastic system to build in steps.
		%   TOKEN = OPENPAVE.OP_LE_CREATE() returns a token for a new,
		%   empty system.  Give it to OP_LE_ADDLAYER, OP_LE_ADDLOAD and
		%   OP_LE_ADDPOINT to build the system, then OP_LE_CALCULATE and
		%   OP_LE_RESULTS.  The system can then be changed and
		%   calculated again.  Give the token back to OP_LE_RESET once
		%   it is no longer needed.
			token = openpave_mex('OP_LE_Create');
		end

		function OP_LE_AddLayer(token, h, E, v, f)
		%OP_LE_ADDLAYER  Add a layer to the bottom of a system.
		%   OPENPAVE.OP_LE_ADDLAYER(TOKEN, H, E, V, F) adds a layer of
		%   thickness H (0 for the semi-infinite last layer), modulus E,
		%   Poisson's ratio V and friction F with the layer below.
			openpave_mex('OP_LE_AddLayer',token,h,E,v,f);
		end

		function OP_LE_InsertLayer(token, p, h, E, v, f)
		%OP_LE_INSERTLAYER  Insert a layer into a system.
		%   OPENPAVE.OP_LE_INSERTLAYER(TOKEN, P, H, E, V, F) inserts a
		%   layer at position P, counting from zero.
			openpave_mex('OP_LE_InsertLayer',token,p,h,E,v,f);
		end

		function OP_LE_RemoveLayer(token, p)
		%OP_LE_REMOVELAYER  Remove layer P (counting from zero).
			openpave_mex('OP_LE_RemoveLayer',token,p);
		end

		function OP_LE_RemoveLayers(token)
		%OP_LE_REMOVELAYERS  Remove all of the layers of a system.
			openpave_mex('OP_LE_RemoveLayers',token);
		end

		function OP_LE_AddLoad(token, ax, ay, al, ap, ar)
		%OP_LE_ADDLOAD  Add a circular load to a system.
		%   OPENPAVE.OP_LE_ADDLOAD(TOKEN, AX, AY, AL, AP, AR) adds a
		%   load centred at (AX, AY), with force AL, pressure AP and
		%   radius AR, one of which is 0 so that it is worked out.
			openpave_mex('OP_LE_AddLoad',token,ax,ay,al,ap,ar);
		end

		function OP_LE_RemoveLoad(token, l)
		%OP_LE_REMOVELOAD  Remove load L (counting from zero).
			openpave_mex('OP_LE_RemoveLoad',token,l);
		end

		function OP_LE_RemoveLoads(token)
		%OP_LE_REMOVELOADS  Remove all of the loads of a system.
			openpave_mex('OP_LE_RemoveLoads',token);
		end

		function OP_LE_AddGroupLoad(token, g, ax, ay, al, ap, ar)
		%OP_LE_ADDGROUPLOAD  Add a circular load to a load group.
		%   OPENPAVE.OP_LE_ADDGROUPLOAD(TOKEN, G, AX, AY, AL, AP, AR) is
		%   like OP_LE_ADDLOAD, for load group G (counting from zero).
		%   Each group is calculated separately, with its own results
		%   from OP_LE_GROUPRESULTS.
			openpave_mex('OP_LE_AddGroupLoad',token,g,ax,ay,al,ap,ar);
		end

		function OP_LE_RemoveGroupLoad(token, g, l)
		%OP_LE_REMOVEGROUPLOAD  Remove load L from group G (from zero).
			openpave_mex('OP_LE_RemoveGroupLoad',token,g,l);
		end

		function OP_LE_RemoveGroup(token, g)
		%OP_LE_REMOVEGROUP  Remove load group G (counting from zero).
			openpave_mex('OP_LE_RemoveGroup',token,g);
		end

		function OP_LE_RemoveAllLoadGroups(token)
		%OP_LE_REMOVEALLLOADGROUPS  Remove all of the load groups.
			openpave_mex('OP_LE_RemoveAllLoadGroups',token);
		end

		function OP_LE_AddPoint(token, px, py, pz, pl)
		%OP_LE_ADDPOINT  Add an evaluation point to a system.
		%   OPENPAVE.OP_LE_ADDPOINT(TOKEN, PX, PY, PZ, PL) adds a point
		%   at (PX, PY, PZ) in layer PL (0 to work it out from PZ).
			openpave_mex('OP_LE_AddPoint',token,px,py,pz,pl);
		end

		function OP_LE_RemovePoint(token, px, py, pz, pl)
		%OP_LE_REMOVEPOINT  Remove an evaluation point from a system.
			openpave_mex('OP_LE_RemovePoint',token,px,py,pz,pl);
		end

		function OP_LE_RemovePoints(token)
		%OP_LE_REMOVEPOINTS  Remove all of the evaluation points.
			openpave_mex('OP_LE_RemovePoints',token);
		end

		function OP_LE_Calculate(token, flags)
		%OP_LE_CALCULATE  Calculate the results for a system.
		%   OPENPAVE.OP_LE_CALCULATE(TOKEN, FLAGS) calculates with the
		%   method in FLAGS (see OP_LE_CALC).
			openpave_mex('OP_LE_Calculate',token,flags);
		end

		function n = OP_LE_NumGroups(token)
		%OP_LE_NUMGROUPS  The number of load groups in a system.
			n = openpave_mex('OP_LE_NumGroups',token);
		end

		function n = OP_LE_NumResults(token)
		%OP_LE_NUMRESULTS  The number of points with results.
		%   This is zero until OP_LE_CALCULATE has been called.
			n = openpave_mex('OP_LE_NumResults',token);
		end

		function res = OP_LE_Result(token, i)
		%OP_LE_RESULT  The 27 results for point I (counting from zero).
			res = openpave_mex('OP_LE_Result',token,i);
		end

		function res = OP_LE_Results(token)
		%OP_LE_RESULTS  The results for every point of a system.
		%   RES has 27 rows (see openpave.names) and a column for each
		%   point.
			res = openpave_mex('OP_LE_Results',token);
		end

		function res = OP_LE_GroupResult(token, g, i)
		%OP_LE_GROUPRESULT  The results for point I under load group G.
		%   Both count from zero.
			res = openpave_mex('OP_LE_GroupResult',token,g,i);
		end

		function res = OP_LE_GroupResults(token, g)
		%OP_LE_GROUPRESULTS  The results for every point under group G.
			res = openpave_mex('OP_LE_GroupResults',token,g);
		end

		function OP_LE_Reset(token)
		%OP_LE_RESET  Delete a system, once it is no longer needed.
			openpave_mex('OP_LE_Reset',token);
		end

		function [E, converged] = OP_LE_BackCalc(p, n, t, m, h, E, v, ...
				f, ax, ay, al, ap, ar, px, py, dz)
		%OP_LE_BACKCALC  Backcalculate layer moduli from deflections.
		%   [E, CONVERGED] = OPENPAVE.OP_LE_BACKCALC(P, N, T, M, H, E, V,
		%   F, AX, AY, AL, AP, AR, PX, PY, DZ) finds the layer moduli
		%   that give the surface deflections DZ at the points (PX, PY).
		%     P       precision (typically 1e-4 mm)
		%     N       noise (typically 5e-4 mm)
		%     T       tolerance (typically less than 1e-12)
		%     M       maximum number of iterations (typically 12)
		%     E       the moduli to start from
		%   The other arguments are as for OP_LE_CALC.  With deflections
		%   for more than one drop (DZ is then all of the points for the
		%   first drop, then the second, and so on) there must be one
		%   load location, and the drops differ in either pressure or
		%   force.  If AL is zero then AP has a value for each drop;
		%   otherwise AL has a value for each drop and AP has one value.
		%   CONVERGED is true if it converged.
			[E,converged] = openpave_mex('OP_LE_BackCalc',p,n,t,m,h,E, ...
				v,f,ax,ay,al,ap,ar,px,py,dz);
		end

		function token = OP_HT_Init(h, D, nd, nt, nw, dt)
		%OP_HT_INIT  Set up a one dimensional heat transfer model.
		%   TOKEN = OPENPAVE.OP_HT_INIT(H, D, ND, NT, NW, DT) returns a
		%   token for a finite element model of the layers.
		%     H, D    for each layer: thickness and thermal diffusivity
		%     ND, NT  for each node: depth and starting temperature
		%     NW      nodes in an element, less one: 1, 2 or 4
		%     DT      the time step
		%   The nodes must line up with the layers, and must not go
		%   below the last layer.  Give the token back to OP_HT_RESET
		%   once it is no longer needed.
			token = openpave_mex('OP_HT_Init',h,D,nd,nt,nw,dt);
		end

		function OP_HT_Step(token, tt, tb)
		%OP_HT_STEP  Step a heat transfer model forward in time.
		%   OPENPAVE.OP_HT_STEP(TOKEN, TT, TB) takes a time step for
		%   each surface temperature in TT, with the temperature at the
		%   bottom held at TB.
			openpave_mex('OP_HT_Step',token,tt,tb);
		end

		function pt = OP_HT_Interpolate(token, pd)
		%OP_HT_INTERPOLATE  The temperatures at any depths.
		%   PT = OPENPAVE.OP_HT_INTERPOLATE(TOKEN, PD) returns the
		%   temperatures at the depths PD, in the same shape as PD
		%   (which can have any number of dimensions).
			pt = openpave_mex('OP_HT_Interpolate',token,pd);
		end

		function OP_HT_Reset(token)
		%OP_HT_RESET  Delete a heat transfer model.
			openpave_mex('OP_HT_Reset',token);
		end

		function release()
		%RELEASE  Delete every system and heat transfer model.
		%   OPENPAVE.RELEASE() gives back every token which is still in
		%   use, as if each had been given to OP_LE_RESET or
		%   OP_HT_RESET.  The MEX file stays in memory while there are
		%   tokens in use (CLEAR MEX does not remove it), so this is
		%   how to let go of it if any have been lost, such as before
		%   building it again.
			openpave_mex('release');
		end
	end
end
