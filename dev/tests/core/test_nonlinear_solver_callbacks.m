function tests = test_nonlinear_solver_callbacks
tests = functiontests(localfunctions);
end

function testCancellationChangesFeasibility(testCase)
sdpvar x y
f = (1e12+1)*x^3 - 1e12*y^3;
F = [0<=x<=2,0<=y<=2,x+y>=1,f<=.5];
for solver = {'baron','scip-nl'}
    [obj,con,cl,cu] = callbacks(testCase,solver{1},F,f);
    verifyEqual(testCase,obj([1;1]),1);
    verifyEqual(testCase,con([1;1]),1);
    verifyEqual(testCase,cl,-inf);
    verifyEqual(testCase,cu,.5);
    verifyGreaterThan(testCase,con([1;1]),cu);
end
end

function testObjectivePrecision(testCase)
checkObjectives(testCase,{ ...
    @(z) z(1)^3+z(2)^2-5, ...
    @(z) 1.123456789012345*z(1)^2-.123456789012345*z(1)*z(2)+1.123456789, ...
    @(z) z(1)^.512345678912345-z(2)^.517654321098765, ...
    @(z) 2^z(1)+3^z(2), ...
    @(z) 1.123456789^sin(z(1))+sin(2^z(2))});
end

function testScalarAndVectorOperators(testCase)
checkObjectives(testCase,{ ...
    @(z) logsumexp(z), ...
    @(z) logsumexp(z.^2), ...
    @(z) entropy(z.^2), ...
    @(z) plog(z.^2), ...
    @(z) pexp(z.^2), ...
    @(z) atan2(z(1),z(2)), ...
    @(z) cos(sin(z))'*[1;2], ...
    @(z) tan(z(1))+tanh(z(2))+atan(z(1))+log(z(2)), ...
    @(z) log(1+z(1)^2)+sin(z(2))});
end

function testShiftedLogAndFixedArguments(testCase)
x = sdpvar(2,1);
F = (0<=x<=2);
factor = 3;
for solver = {'baron','scip-nl'}
    for z = {slog(x(1)),slogfrac(x)}
        [obj,con] = callbacks(testCase,solver{1},[F,1e20*z{1}<=2],1e20*z{1});
        verifyEqual(testCase,obj([1e-20;1]),1,'AbsTol',1e-14);
        verifyEqual(testCase,con([1e-20;1]),1,'AbsTol',1e-14);
        % A solver traces the callback on overloaded scalar variables.
        traced = obj(x);
        assign(x,[1e-20;1]);
        verifyEqual(testCase,value(traced),1,'AbsTol',1e-14);
    end
    % Fixed arguments and closures must survive expression generation.
    f = gammainc(x(1),2)+gammainc(3,x(2))+blackbox(x(1),@(v)factor*v.^2);
    obj = callbacks(testCase,solver{1},F,f);
    verifyEqual(testCase,obj([.5;1]),gammainc(.5,2)+gammainc(3,1)+.75,'AbsTol',1e-14);
    obj = callbacks(testCase,solver{1},F,-quadratic_over_affine(x(1)^2,x(2)));
    verifyEqual(testCase,obj([2;1.5]),-4/1.5,'AbsTol',1e-14);
end
end

function testUnsupportedComplexOperators(testCase)
sdpvar x y
F = [.1<=x<=1,.1<=y<=1];
for f = {@tan,@tanh,@atan,@log}
    z = f{1}(x+1i*y);
    for solver = {'baron','scip-nl'}
        verifyError(testCase,@()callbacks(testCase,solver{1},F,real(z)+imag(z)), ...
            'YALMIP:nonlinearSolverCallbacks:ComplexOperator');
    end
end
end

function testNonlinearLogsumexpArguments(testCase)
x = sdpvar(2,1);
for solver = {'baron','scip-nl'}
    obj = callbacks(testCase,solver{1},31<=x<=33,logsumexp(x.^2));
    for v = [32 31 33;31 31 33]
        verifyEqual(testCase,obj(v),logsumexp(v.^2),'AbsTol',1e-12);
    end
    obj = callbacks(testCase,solver{1},-11<=x<=-10,logsumexp(x.^3));
    verifyEqual(testCase,obj([-11;-10]),-1000,'AbsTol',1e-12);
    % A batch of exponential callbacks feeds the nonlinear constraint.
    F = [6.8<=x<=7.1,logsumexp(exp(x))<=1100];
    [~,con,~,cu] = callbacks(testCase,solver{1},F,sum(x));
    verifyEqual(testCase,con([7;7]),exp(7)+log(2),'AbsTol',1e-12);
    verifyEqual(testCase,cu,1100);
end
end

function testNonlinearRows(testCase)
z = sdpvar(2,1);
f = @(v) logsumexp(v.^2)+v(1);
g = @(v) 2^v(1)-v(2)^3;
F = [0<=z<=2,f(z)<=3,g(z)==1];
for solver = {'baron','scip-nl'}
    [~,con,cl,cu] = callbacks(testCase,solver{1},F,sum(z));
    verifyEqual(testCase,cl,[-inf;1]);
    verifyEqual(testCase,cu,[3;1]);
    for point = [1 2 .5;1 .5 2]
        verifyEqual(testCase,con(point),[f(point);g(point)],'AbsTol',1e-13);
    end
end
end

function testZeroScaleAndLargeArguments(testCase)
sdpvar x y
for solver = {'baron','scip-nl'}
    obj = callbacks(testCase,solver{1},[x==0,0<=y<=2],plog(x,y));
    verifyEqual(testCase,obj([0;1]),plog(0,1));
    obj = callbacks(testCase,solver{1},[x==0,-2<=y<=0],pexp(x,y));
    verifyEqual(testCase,obj([0;-1]),pexp(0,-1));
    obj = callbacks(testCase,solver{1},[x==0,1<=y<=2],entropy([x;y]));
    verifyEqual(testCase,obj([0;2]),entropy([0;2]));
    for fun = {@kullbackleibler,@crossentropy}
        obj = callbacks(testCase,solver{1},[x==0,0<=y<=2],fun{1}(x,y));
        verifyEqual(testCase,obj([0;0]),0);
        verifyEqual(testCase,obj([0;1]),0);
    end
    for offset = [-1000 1000]
        F = (offset-2 <= [x;y] <= offset+2);
        obj = callbacks(testCase,solver{1},F,logsumexp([x;y]));
        point = offset+[1;-1];
        verifyEqual(testCase,obj(point),logsumexp(point),'AbsTol',1e-12);
    end
    % A one-sided upper bound gives no guarantee that a shift is safe.
    obj = callbacks(testCase,solver{1},[x;y]<=2000,logsumexp([x;y]));
    verifyEqual(testCase,obj([1;2]),logsumexp([1;2]),'AbsTol',1e-13);
end
end

function checkObjectives(testCase,expressions)
z = sdpvar(2,1);
F = [0<=z<=2,sum(z)>=1];
stream = RandStream('mt19937ar','Seed',42);
points = [[1 2 .5;1 .5 2] .75+.5*rand(stream,2,5)];
for solver = {'baron','scip-nl'}
    for k = 1:numel(expressions)
        f = expressions{k};
        obj = callbacks(testCase,solver{1},F,f(z));
        for point = points
            verifyEqual(testCase,obj(point),f(point),'AbsTol',1e-13,func2str(f));
        end
    end
end
end

function [obj,con,cl,cu] = callbacks(testCase,solver,F,f)
% Stop immediately before the external solver call.
[~,~,diagnostics,p] = export(F,f,sdpsettings('solver',solver,'verbose',0));
assertEmpty(testCase,diagnostics);
[obj,con,cl,cu] = nonlinearSolverCallbacks(yalmip2nonlinearsolver(p));
end
