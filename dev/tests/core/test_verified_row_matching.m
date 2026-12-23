function tests = test_verified_row_matching
tests = functiontests(localfunctions);
end

function testGroupsWithOneKey(testCase)
A = sparse([1 2;1 3;1 2;0 1;1 3;1 4;1 4]);
keys = zeros(size(A,1),1);
[idx,group] = groupRowsByKey(A,keys);
verifyEqual(testCase,idx,[1;2;4;6]);
verifyEqual(testCase,group,[1;2;1;3;2;4;4]);
verifyEqual(testCase,A(idx(group),:),A);
found = ismemberRowsByKey(A,A(1:2,:),keys,keys(1:2));
verifyEqual(testCase,found,logical([1;1;1;0;1;0;0]));
end

function testKKTDistinctRows(testCase)
sdpvar x y
ops = sdpsettings('verbose',0,'kkt.dualbounds',0);
for s = [-1 1]
    % Neither projections with equal signs nor opposite projections
    % establish that these two inequalities bound the same expression.
    F = [1e20*x+y<=0,s*(1e20*x-y)<=0];
    [~,d] = kkt(F,y,[],ops);
    verifyEqual(testCase,full(d.A),[1e20 1;s*1e20 -s]);
    verifyEmpty(testCase,d.E);
end
end

function testKKTTightBoundsAndEqualities(testCase)
sdpvar x y
F = [x<=2,x<=1,x>=1,y>=1,y<=6,y<=5,y>=.5,y>=.5];
[~,d] = kkt(F,x+y,[],sdpsettings('verbose',0,'kkt.dualbounds',0));
verifyEqual(testCase,full([d.E d.f]),[1 0 1]);
verifyEqual(testCase,sortrows(full([d.A d.b])),[0 -1 -1;0 1 5]);
end

function testDualKeepsDistinctEquations(testCase)
sdpvar x y
F = [1e20*x+y==0,1e20*x-y==0,1e20*x+y==0];
Fd = dualize(F,x+y);
verifyEqual(testCase,numel(depends(Fd)),2);
end

function testParameterExponentCollision(testCase)
p = sdpvar(2,1);
sdpvar t
[~,~,~,w] = yalmip('monomtable');
idx = getvariables(p);
% Swapping the two weights makes the projected exponents identical.
a = p(1)^w(idx(2));
b = p(2)^w(idx(1));
f = a*t+b*t^2;
[c,v] = coefficients(f,t);
verifyEqual(testCase,getvariables(c),[getvariables(a) getvariables(b)]);
assign(p,[1;2]);
assign(t,2);
verifyEqual(testCase,value(c(:).'*v(:)),value(f),'RelTol',1e-12);
end

function testRepeatedParameterFactors(testCase)
sdpvar x y z
f = 2+(y*z+z^2)*x+3*y*z*x^2-y^3*x^4;
[c,v] = coefficients(f,x);
assign([x;y;z],[2;3;5]);
verifyEqual(testCase,value(c(:).'*v(:)),value(f));
end

function testSedumiDiagonalRows(testCase)
K = struct('f',1,'l',4,'q',3,'e',0,'p',0,'s',[2 2]);
F = sparse(reshape(1:48,16,3));
F(2,:) = [0 1e20 1];
F(9,:) = [0 1e20 -1];
F(3,:) = F(12,:);
F(4,:) = F(13,:);
F(5,:) = F(14,:); % Off-diagonal
[G,L,removed] = removeRedundantSedumiRows(F,K);
verifyEqual(testCase,removed,[3;4]);
verifyEqual(testCase,L.l,2);
verifyEqual(testCase,G,F([1 2 5:16],:));
end

function testSedumiDualOrdering(testCase)
assumeFalse(testCase,isempty(which('sedumi')));
sdpvar x y t
F = [x>=0,y>=2,cone(y,t),[x 1;1 1]>=0];
sol = optimize(F,x+t,sdpsettings('verbose',0,'solver','sedumi'));
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,dual(F(1)),0,'AbsTol',1e-5);
verifyEqual(testCase,dual(F(2)),1,'AbsTol',1e-5);
verifyEqual(testCase,dual(F(4)),[1 -1;-1 1],'AbsTol',1e-4);
end
