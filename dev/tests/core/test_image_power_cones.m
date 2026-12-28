function tests = test_image_power_cones
tests = functiontests(localfunctions);
end

function testExponentialImage(testCase)
sdpvar x y
[F,h] = imgmodel([x==0,0<=y<=2,expcone(x,1,y)],y);
assign(h,0);
verifyEqual(testCase,min(check(F)),-1,'AbsTol',1e-12);
assign(h,1);
verifyEqual(testCase,min(check(F)),0,'AbsTol',1e-12);
end

function testPowerImage(testCase)
sdpvar x y
[F,h] = imgmodel([x==1,0<=y<=2,pcone(x,1,y,.5)],y);
assign(h,2);
verifyEqual(testCase,min(check(F)),-1,'AbsTol',1e-12);
assign(h,1);
verifyEqual(testCase,min(check(F)),0,'AbsTol',1e-12);
end

function testMixedImageRows(testCase)
sdpvar x y
F = [x==1,0<=y<=4,expcone([x y;1 2;y x]), ...
    pcone([x 2;1 x;y y;.25 .75]),pcone(x,3,[x;y],.5), ...
    [x y;y 2]>=0,cone([x;y],3)];
ops = sdpsettings('solver','none','removeequalities',1,'verbose',0);
model = compileinterfacedata(F,[],[],y,ops,0);
[Fi,h] = imgmodel(F,y,ops);
[B,K] = lmi2sedumistruct(Fi);
verifyEqual(testCase,K.e,2);
verifyEqual(testCase,K.p,[4 4 5]);
verifyEqual(testCase,K.s,model.K.s);
verifyEqual(testCase,B(:,[1 1+getvariables(h)]),model.F_struc,'AbsTol',1e-12);
end

function testInfeasibleConstantBlocks(testCase)
% The equality fixes the entire cone while leaving the objective free.
sdpvar x y
for C = {expcone(x,1,1),pcone(x,1,2,.5)}
    [F,h] = imgmodel([x==1,0<=y<=2,C{1}],y);
    assign(h,1);
    verifyLessThan(testCase,min(check(F)),-.5);
end
end

function testInvalidExponents(testCase)
sdpvar x y
id = 'YALMIP:pcone:InvalidExponent';
for a = {x+.75,-.1,1.1,NaN,Inf,1i,[.25;.5]}
    verifyError(testCase,@()pcone(4,1,y,a{1}),id);
end
for a = {x+.75,-.1,1.1,1i}
    verifyError(testCase,@()pcone([1 4;1 1;y y;.5 a{1}]),id);
end
end

function testPowerConeAxes(testCase)
sdpvar x y z
verifyError(testCase,@()pcone([x;y],z,0,.5),'YALMIP:pcone:InvalidAxis');
verifyError(testCase,@()pcone(x,[y;z],0,.5),'YALMIP:pcone:InvalidAxis');
verifyError(testCase,@()pcone(x+1i*y,1,z,.5),'YALMIP:pcone:ComplexAxis');
verifyError(testCase,@()pcone([x x;y 1i*y;z z;.5 .5]),'YALMIP:pcone:ComplexAxis');
end

function testComplexNormArgument(testCase)
sdpvar x y z
assign([x;y;z],[3;4;5]);
for F = {pcone(z,z,x+1i*y,.5),pcone([z z;z z;x+1i*y y-1i*x;.25 .75])}
    G = imag2reallmi(F{1});
    [B,K] = lmi2sedumistruct(G);
    verifyTrue(testCase,isreal(B));
    verifyEqual(testCase,K.p,5*ones(1,size(B,1)/5));
    verifyEqual(testCase,min(check(G)),0,'AbsTol',1e-12);
    assign(z,4);
    verifyEqual(testCase,min(check(G)),-1,'AbsTol',1e-12);
    assign(z,5);
end
end

function testEndpointExponents(testCase)
sdpvar x y z
for a = [0 1]
    F = pcone(x,y,z,a);
    assign([x;y;z],[2;3;3-a]);
    verifyEqual(testCase,min(check(F)),0,'AbsTol',1e-12);
    assign(z,4);
    verifyLessThan(testCase,min(check(F)),0);
    % The axis with exponent zero is still nonnegative.
    assign([x;y;z],[2;3;0]);
    if a==0
        assign(x,-1);
    else
        assign(y,-1);
    end
    verifyLessThan(testCase,min(check(F)),0);
end
F = pcone([x x x;y y y;z z z;0 .5 1]);
assign([x;y;z],[4;1;2]);
verifyEqual(testCase,min(check(F)),-1,'AbsTol',1e-12);
[~,K] = lmi2sedumistruct(F);
verifyEqual(testCase,K.p,4);
verifyEqual(testCase,K.q,[2 2]);
end

function testMosekRejectsVariableExponentRows(testCase)
% Exercise both adapters before any external solver call.
sdpvar x y
ops = sdpsettings('solver','+none','verbose',0);
m = compileinterfacedata(pcone(x,1,y,.5),[],[],y,ops,0);
m.F_struc(end,2) = 1;
for adapter = {@call_mosek_primal,@call_mosek_dual}
    verifyError(testCase,@()adapter{1}(m),'YALMIP:pcone:InvalidExponent');
end
end

function [F,h] = multiplePowerCones
sdpvar x y z
b = binvar(1);
F = [cone(z,2),pcone(1,1,x,.5),pcone(1,1,y,.25),z>=b];
h = -x-y+z-b;
end

function testMultiplePowerConeExport(testCase)
% Exercise the mixed-integer cone layout without loading the solver.
[F,h] = multiplePowerCones;
[m,~,d] = export(F,h,sdpsettings('solver','mosek','verbose',0));
assertEmpty(testCase,d);
q = m.prob;
verifyEqual(testCase,q.ints.sub,4);
verifyEqual(testCase,q.cones.type,[0 4 4]);
verifyEqual(testCase,q.cones.subptr,[1 3 6]);
verifyEqual(testCase,q.cones.conepar,[0 .5 .25]);
% x=y=1 and z=b=0 with one slack for every cone coordinate.
lifted = [1;1;0;0;2;0;1;1;1;1;1;1];
verifyGreaterThanOrEqual(testCase,q.a*lifted,q.blc);
verifyLessThanOrEqual(testCase,q.a*lifted,q.buc);
verifyEqual(testCase,q.c'*lifted,-2);
end

function testMosekMultiplePowerCones(testCase)
assumeFalse(testCase,isempty(which('mosekopt')));
[F,h] = multiplePowerCones;
ops = sdpsettings('solver','mosek','verbose',0,'savesolverinput',1);
sol = optimize(F,h,ops);
assumeFalse(testCase,ismember(sol.problem,[-11 -5 -4 -3]));
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,sol.solverinput.prob.cones.conepar,[0 .5 .25]);
verifyEqual(testCase,value(h),-2,'AbsTol',1e-6);
end
