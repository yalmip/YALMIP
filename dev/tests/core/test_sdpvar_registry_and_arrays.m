function tests = test_sdpvar_registry_and_arrays
tests = functiontests(localfunctions);
end

function testIntegerAbsRegistration(testCase)
b = binvar(2,1);
x = intvar(3,1);
before = yalmip('intvariables');
y = abs([x(1);b(1)]);
z = abs([x;b]);
% Repeated and partially reused ABS calls must register each output once.
verifyEqual(testCase,getvariables(y),getvariables(z([1 4])));
verifyEqual(testCase,yalmip('intvariables'),[before getvariables(z)]);
again = abs(x(1));
verifyEqual(testCase,getvariables(again),getvariables(y(1)));
verifyEqual(testCase,yalmip('intvariables'),[before getvariables(z)]);
end

function testIntegerAbsScaling(testCase)
x = intvar(20,1);
before = numel(yalmip('intvariables'));
for k = 1:numel(x)
    y = abs(x(k));
    verifyTrue(testCase,ismember(getvariables(y),yalmip('intvariables')));
end
verifyEqual(testCase,numel(yalmip('intvariables'))-before,numel(x));
end

function testAbsLeavesBinaryDisequalityUnchanged(testCase)
b = binvar(2,1);
unused = abs(b);
ops = sdpsettings('solver','intlinprog','verbose',0);
sol = optimize(2*b~=0,sum(b),ops);
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,value(sum(b)),2,'AbsTol',1e-8);
end

function testInfinitePlaceholders(testCase)
x = sdpvar(1);
y = sdpvar(1);
assign([x;y],[3;4]);
X = [Inf;x;-Inf];
X(2) = y;
verifyEqual(testCase,full(getbase(X)),[Inf 0;0 1;-Inf 0]);
Y = subsasgn([Inf;0],substruct('()',{2}),x);
verifyEqual(testCase,full(getbase(Y)),[Inf 0;0 1]);
% A shared variable takes a separate coefficient update path.
A = [Inf x;-Inf 0];
A(2,2) = 2*x+y;
verifyEqual(testCase,value(A),[Inf 3;-Inf 10]);
B = getbase(A);
verifyTrue(testCase,all(isfinite(nonzeros(B(:,2:end)))));
end

function testIntegerConcatenation(testCase)
x = sdpvar(1);
assign(x,1);
z = .75*x+.3;
for c = {uint8(2),int16(-2),single(1.25),true}
    a = c{1};
    verifyEqual(testCase,value([z a]),[1.05 double(a)],'AbsTol',1e-14);
    verifyEqual(testCase,value([a;z]),[double(a);1.05],'AbsTol',1e-14);
end
% Long rows split recursively, leaving a numeric-only second half.
args = [{z} num2cell(2:19) {uint8(20), .75}];
verifyEqual(testCase,value(horzcat(args{:})),[1.05 2:20 .75],'AbsTol',1e-14);
end

function testEmptyPages(testCase)
before = yalmip('nvars');
verifyEqual(testCase,sdpvar(2,3,0,'full'),zeros(2,3,0));
verifyEqual(testCase,sdpvar(2,2,0,4),zeros(2,2,0,4));
verifyEqual(testCase,sdpvar(2,2,3,0,'hermitian','complex'),zeros(2,2,3,0));
verifyEqual(testCase,yalmip('nvars'),before);
end
