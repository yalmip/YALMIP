function tests = test_solver_callback_outputs
tests = functiontests(localfunctions);
end

function testFixedBoundDualRows(testCase)
sdpvar x y z
opts = sdpsettings('solver','quadprog','verbose',0,'saveduals',1,'savesolveroutput',1);
[~,~,diagnostic,p] = export([z==4,y>=1],x^2+y^2+z^2,opts);
assertEmpty(testCase,diagnostic);
p.lb = [3;-inf;-inf];
p.ub = [3;inf;inf];
out = callquadprog(p);
assertEqual(testCase,out.problem,0);
verifyEqual(testCase,out.Primal,[3;1;4],'AbsTol',1e-6);
% Only the raw output should contain the extra fixed-bound multiplier.
verifyEqual(testCase,numel(out.solveroutput.lambda.eqlin),2);
assertSize(testCase,out.Dual,[2 1]);
verifyEqual(testCase,full(p.F_struc(:,3:4)'*out.Dual),[2;8],'AbsTol',1e-6);

folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
fid = fopen(fullfile(folder.Folder,'callhighs.m'),'w');
fprintf(fid,'function [soln,info,opts,basis] = callhighs(c,A,varargin)\n');
fprintf(fid,'soln.col_value = zeros(size(c)); soln.row_dual = -(1:size(A,1));\n');
fprintf(fid,'info.model_status_string = ''Optimal''; opts = []; basis = [];\n');
fclose(fid);
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(folder.Folder));
out = call_highsmex(p);
verifyEqual(testCase,out.solveroutput.soln.row_dual,[-1 -2 -3]);
verifyEqual(testCase,out.Dual,[2;3]);
end

function testLagrangianHessian(testCase)
sdpvar x y
opts = sdpsettings('solver','ipopt','verbose',0,'savesolveroutput',1);
[~,~,diagnostic,p] = export(x+y>=1,3*x^2+2*x*y+2*y^2,opts);
assertEmpty(testCase,diagnostic);
% Capture the callbacks at the solver boundary without either solver.
folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
for name = {'ipopt','bonmin'}
    fid = fopen(fullfile(folder.Folder,[name{1} '.m']),'w');
    fprintf(fid,'function [x,info] = %s(x,funcs,opts)\n',name{1});
    fprintf(fid,'info.status = 0; info.pattern = funcs.hessianstructure();\n');
    fprintf(fid,'info.zero = funcs.hessian(x,0,1); info.half = funcs.hessian(x,.5,1);\n');
    fclose(fid);
end
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(folder.Folder));
for solver = {@callipopt,@callbonmin}
    out = solver{1}(p);
    info = out.solveroutput.info;
    verifyEqual(testCase,info.pattern,sparse([1 0;1 1]));
    verifyEqual(testCase,info.zero,sparse(2,2));
    verifyEqual(testCase,info.half,sparse([3 0;1 2]));
end
end

function testConstraintEvaluationWithLinearCost(testCase)
sdpvar x
opts = sdpsettings('solver','fmincon','verbose',0);
[~,~,diagnostic,p] = export(sin(x)<=.4,x,opts);
assertEmpty(testCase,diagnostic);
m = yalmip2nonlinearsolver(p);
% A linear cost only evaluates the decision coordinates. Its third
% output does not contain the sine needed by the constraint.
[~,~,values] = fmincon_fun_liftlayer(.1,m);
[g,~,dg] = fmincon_con_liftlayer(.1,m,values);
verifyEqual(testCase,g,sin(.1)-.4,'AbsTol',1e-12);
verifyEqual(testCase,full(dg),cos(.1),'AbsTol',1e-12);
[g,~] = fmincon_con_liftlayer(.2,m,[]);
verifyEqual(testCase,g,sin(.2)-.4,'AbsTol',1e-12);
end

function testValueOnlyCallbacks(testCase)
sdpvar x y
opts = sdpsettings('solver','fmincon','verbose',0);
[~,~,diagnostic,p] = export([sin(x)<=.4,sin(y)==.3],exp(x)+exp(y),opts);
assertEmpty(testCase,diagnostic);
z = [.1;.2];
for lifted = [false true]
    m = yalmip2nonlinearsolver(p);
    if lifted
        m.lift = struct('linearIndex',1,'liftedIndex',2,'d',0,'T',2);
        v = z(1);
        T = [1;2];
    else
        v = z;
        T = eye(2);
    end
    f = fmincon_fun_liftlayer(v,m);
    verifyEmpty(testCase,m.callbackCache.derivative);
    [g,h] = fmincon_con_liftlayer(v,m);
    verifyEmpty(testCase,m.callbackCache.derivative);
    [cost,df,values] = fmincon_fun_liftlayer(v,m);
    verifyEqual(testCase,cost,f);
    verifyEqual(testCase,df(:),T'*exp(z),'AbsTol',1e-12);
    verifyNotEmpty(testCase,m.callbackCache.derivative);
    % A constraint gradient must not request the objective gradient.
    for k = 1:numel(m.evalMap)
        if strcmp(m.evalMap{k}.fcn,'exp')
            m.evalMap{k}.properties.derivative = @(x) error('Unexpected objective derivative.');
        end
    end
    [gg,hh,dg,dh] = fmincon_con_liftlayer(v,m,values);
    verifyEqual(testCase,gg,g);
    verifyEqual(testCase,hh,h);
    [~,~,G,H] = fmincon_con(z,m);
    verifyEqual(testCase,full(dg),full(T'*G),'AbsTol',1e-12);
    verifyEqual(testCase,full(dh),full(T'*H),'AbsTol',1e-12);
end
end
