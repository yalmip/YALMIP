function tests = test_dualize_diagnostics
tests = functiontests(localfunctions);
end

function testLPStatus(tc)
x = sdpvar(2,1);
for name = {'linprog','sedumi'}
    ops = sdpsettings('solver',name{1},'verbose',0);
    % The first primal is infeasible. The second has a feasible ray
    % x = [1+t;t] on which the objective tends to minus infinity.
    verifyPair(tc,[x>=0,sum(x)==-1],sum(x),ops,1,2);
    verifyPair(tc,[x>=0,x(1)-x(2)==1],-sum(x),ops,2,1);
    verifyPair(tc,[x>=0,sum(x)==1],[1 2]*x,ops,0,0);
    verifyEqual(tc,value(x),[1;0],'AbsTol',1e-6);
    % Infeasibility without an objective is still primal infeasibility.
    ops.dualize = 1;
    d = optimize([x>=0,sum(x)<=-1],[],ops);
    verifyEqual(tc,d.problem,1,d.info);
end
end

function testSOCPStatus(tc)
x = sdpvar(2,1);
t = sdpvar(1);
ops = sdpsettings('solver','sedumi','verbose',0);
verifyPair(tc,[cone(x,t),t==-1],t,ops,1,2);
verifyPair(tc,[cone(x,t),x(2)==1],-t,ops,2,1);
verifyPair(tc,[cone(x,t),t==2],-x(1),ops,0,0);
verifyEqual(tc,value(x(1)),2,'AbsTol',1e-6);
end

function testSOCFreeVariableRepresentations(tc)
x = sdpvar(2,1);
t = sdpvar(1);
for useCone = [0 1]
    ops = sdpsettings('solver','sedumi','verbose',0,'sedumi.free',useCone, ...
        'savesolveroutput',1,'savesolverinput',1);
    F = [cone(x,t),t==-1];
    d = optimize(F,t,ops);
    verifyStatus(tc,d,1);
    [Fd,hd] = dualize(F,t,0,[],[],ops);
    d = optimize(Fd,-hd,ops);
    verifyStatus(tc,d,2);
    % The explicit dual must have a feasible point as well as a ray.
    verifyEqual(tc,d.solveroutput.feasibilityinfo.dinf,0);
    if isfield(d.solveroutput,'initialinfo')
        verifyEqual(tc,d.solverinput.pars.free,0);
        verifyEqual(tc,d.solveroutput.info.numerr,0);
    end
end
end

function testSDPStatus(tc)
X = sdpvar(2);
ops = sdpsettings('solver','sedumi','verbose',0);
verifyPair(tc,[X>=0,trace(X)==-1],trace(X),ops,1,2);
verifyPair(tc,[X>=0,X(1,1)-X(2,2)==1],-trace(X),ops,2,1);
verifyPair(tc,[X>=0,trace(X)==1],trace(X),ops,0,0);
verifyEqual(tc,value(trace(X)),1,'AbsTol',1e-6);
end

function testBothInfeasible(tc)
% Swapping 1 and 2 would label one of these problems unbounded.
% x1 = -1 while the dual requires both y1+y2 <= -1 and >= 1.
x = sdpvar(3,1);
F = [x>=0,[1 1 -1;0 1 -1]*x==[-1;0]];
for name = {'linprog','sedumi'}
    ops = sdpsettings('solver',name{1},'verbose',0);
    verifyPair(tc,F,-sum(x),ops,1,1);
end
% The primal requires X11 = -1 and the dual requires S22 = -1.
X = sdpvar(2);
ops = sdpsettings('solver','sedumi','verbose',0,'savesolveroutput',1);
verifyPair(tc,[X>=0,X(1,1)==-1],-trace(X),ops,1,1);
end

function testUnusedColumns(tc)
x = sdpvar(2,1);
ops = sdpsettings('solver','linprog','verbose',0);
for lb = [0 3]
    F = [x>=[lb;0],x(2)==1];
    assign(x,[42;42]);
    verifyPair(tc,F,[2 1]*x,ops,0,0);
    verifyEqual(tc,value(x),[lb;1],'AbsTol',1e-8);
    verifyPair(tc,F,[-2 1]*x,ops,2,1);
end
% All the LP columns can be absent, leaving just a free equality.
verifyPair(tc,[x(1)>=3,x(2)==1],[2 1]*x,ops,0,0);
verifyEqual(tc,value(x),[3;1],'AbsTol',1e-8);
verifyPair(tc,[x(1)>=3,x(2)==1],[-2 1]*x,ops,2,1);
% x1 is completely free.
verifyPair(tc,[x(2)>=0,x(2)==1],sum(x),ops,2,1);
end

function verifyPair(tc,F,h,ops,primalStatus,dualStatus)
d = optimize(F,h,ops);
verifyStatus(tc,d,primalStatus);
[Fd,hd] = dualize(F,h,0,[],[],ops);
d = optimize(Fd,-hd,ops);
verifyStatus(tc,d,dualStatus);
ops.dualize = 1;
ops.saveduals = 0;
d = optimize(F,h,ops);
verifyStatus(tc,d,primalStatus);
if any(is(F,'sdp'))
    ops.dualize = -1;
    d = optimize(F,h,ops);
    verifyStatus(tc,d,primalStatus);
end
end

function verifyStatus(tc,d,expected)
verifyEqual(tc,d.problem,expected,d.info);
if expected == 1
    verifyNotEmpty(tc,strfind(d.info,'Infeasible'),d.info);
elseif expected == 2
    verifyNotEmpty(tc,strfind(d.info,'Unbounded'),d.info);
end
end
