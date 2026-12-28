function tests = test_geometric_callbacks
tests = functiontests(localfunctions);
end

function testSmallPositiveBounds(testCase)
% An unbounded log coordinate used to get a floor of log(sqrt(eps)).
sdpvar x
ops = sdpsettings('solver','fmincon-geometric','verbose',0,'debug',1);
sol = optimize([1e-12<=x<=1],1e12*x,ops);
assertEqual(testCase,sol.problem,0);
verifyEqual(testCase,1e12*value(x),1,'AbsTol',1e-4);

% Exercise a box supplied directly by branch and bound as well.
p = scalarModel();
out = callfmincongp(p);
assertEqual(testCase,out.problem,0);
verifyEqual(testCase,out.Primal,1e-4,'RelTol',1e-4);
end

function testLogCoordinates(testCase)
p = scalarModel();
p.lb = [-inf;0;1e-100;1e-4];
p.ub = [inf;1e-200;1e-20;1e-4];
p.x0 = [0;1;1e-80;0];
p.monomtable = speye(4);
p.Q = sparse(4,4);
p.c = ones(4,1);
p.F_struc = sparse([1 -1 0 0 0]);
[prob,status,~,x0,lb,ub] = preparegpmodel(p);
assertEqual(testCase,status,0);
verifyEqual(testCase,lb,[-inf;-inf;log(1e-100);log(1e-4)]);
verifyEqual(testCase,ub,log(p.ub));
verifyEqual(testCase,x0(2:end),log([1e-200;1e-80;1e-4]));
verifyEqual(testCase,max(prob.map),1);
p.ub(2) = 0;
[~,status] = preparegpmodel(p);
verifyNotEqual(testCase,status,0);
end

function testExtremeLogSumExp(testCase)
p.A = sparse([1 0;2 0;1 0;2 0;-1 0;-2 0;0 1]);
p.b = [1;1;1;1;1;1;3];
p.map = [0;0;1;1;2;2;3];
p.h = 2;
p.G = sparse([1 -1]);
p = precalcgpstruct(p);
for sign = [1 -1]
    x = [1000*sign;20];
    [f,df] = fmincon_fungp(x,p);
    [g,h,dg,dh] = fmincon_congp(x,p);
    verifyEqual(testCase,f,500+1500*sign);
    verifyEqual(testCase,df,[1.5+.5*sign 0]);
    verifyEqual(testCase,g,[f;500-1500*sign;log(3)+20]);
    verifyEqual(testCase,full(dg),[1.5+.5*sign -1.5+.5*sign 0;0 0 1]);
    verifyEqual(testCase,h,log(2)+x(1)-20,'AbsTol',1e-12);
    verifyEqual(testCase,full(dh),[1;-1]);
    verifyEqual(testCase,fmincon_fungp(x,p),f);
    verifyEqual(testCase,ipoptgp_callback_g(x,p),[g;h]);
    verifyEqual(testCase,full(ipoptgp_callback_dg(x,p)),full([dg dh]'));
end
end

function testWeightedTerms(testCase)
% Neither shifting just the exponents nor exponentiating before weighting
% keeps both terms representable.
p.A = [1;-1];
p.Afun = p.A;
p.bfun = [1e-300;1e300];
p.B = sparse(p.bfun');
p.h = [];
x = log(1e300);
[f,df] = fmincon_fungp(x,p);
[g,~,dg] = fmincon_congp(x,p);
verifyEqual(testCase,[f g],log(2)*[1 1],'AbsTol',1e-12);
verifyEqual(testCase,[df full(dg)],[0 0],'AbsTol',1e-12);
end

function testNoObjective(testCase)
p = precalcgpstruct(struct('A',speye(2),'b',[2;3],'map',[1;2],'h',[]));
[f,df] = fmincon_fungp([0;0],p);
verifyEqual(testCase,f,0);
verifyEqual(testCase,df,[0 0]);
[g,~,dg] = fmincon_congp([1000;-1000],p);
verifyEqual(testCase,g,log([2;3])+[1000;-1000]);
verifyEqual(testCase,full(dg),eye(2));
end

function testInterleavedGradients(testCase)
p.Afun = [1;2];
p.bfun = [1;1];
ipoptgp_callback_f(0,p);
ipoptgp_callback_df(1,p);
verifyEqual(testCase,ipoptgp_callback_df(0,p),1.5);
p.Afun = [3;5];
verifyEqual(testCase,ipoptgp_callback_df(0,p),4);
end

function testSolverInterfaces(testCase)
p = scalarModel();
p.options.ipopt = struct('tol',3e-7);
folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
fid = fopen(fullfile(folder.Folder,'ipoptset.m'),'w');
fprintf(fid,'function y = ipoptset()\nerror(''No OPTI installed'');\n');
fclose(fid);
fid = fopen(fullfile(folder.Folder,'ipopt.m'),'w');
fprintf(fid,'function [x,info] = ipopt(x,funcs,opts)\n');
fprintf(fid,'info.status = 0; info.tol = opts.ipopt.tol;\n');
fprintf(fid,'info.pattern = funcs.jacobianstructure(); info.J = funcs.jacobian(x);\n');
fprintf(fid,'x = opts.lb(:);\n');
fclose(fid);
fid = fopen(fullfile(folder.Folder,'snoptcmex.m'),'w');
fprintf(fid,'function varargout = snoptcmex(varargin)\n');
fprintf(fid,'x = varargin{3}; [F,G] = feval(varargin{end},x);\n');
fprintf(fid,'varargout = {x,F,[],zeros(size(F)),1,[],[],[],[],[],[],[],[]};\n');
fclose(fid);
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(folder.Folder));
out = callipoptgp(p);
verifyEqual(testCase,out.problem,0);
verifyEqual(testCase,out.Primal,p.lb,'RelTol',1e-12);
verifyEqual(testCase,out.solveroutput.info.tol,p.options.ipopt.tol);
verifyEqual(testCase,out.solveroutput.info.pattern,sparse(1));
verifyEqual(testCase,out.solveroutput.info.J,sparse(1));
out = callsnoptgp(p);
verifyEqual(testCase,out.problem,0);
verifyEqual(testCase,out.Primal,p.lb,'RelTol',1e-12);
verifyEqual(testCase,out.solveroutput.fmin,log(p.lb));
end

function p = scalarModel()
p = emptyNumericalModel;
p.options = sdpsettings('verbose',0,'savesolveroutput',1);
p.c = 1;
p.Q = 0;
p.x0 = .2;
p.extended_variables = [];
p.lb = 1e-4;
p.ub = 1;
p.monomtable = 1;
p.K.l = 1;
p.F_struc = sparse([1 -1]);
p.solver.tag = 'fmincon-geometric';
end
