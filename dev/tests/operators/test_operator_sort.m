function tests = test_operator_sort
tests = functiontests(localfunctions);

function test1(testCase)
x = sdpvar(4,1);
z = sdpvar(4,1);
[y,loc] = sort(x);
w = randn(4,1);
sol = optimize((-100 <= x <= 100)+(z == y),norm(x-w,1));
testCase.assertTrue(sol.problem == 0);
testCase.assertTrue(norm(sort(w)-value(z)) <= 1e-4);

A = ones(20,5);
b = (1:20)';
x = sdpvar(5,1);
e = b-A*x;
F = (mean(x) == median(x)) + (-100 <= x <= 100);
sol = optimize(F,norm(e,1));
testCase.assertTrue(sol.problem == 0);
testCase.assertTrue(abs(mean(value(x))-median(value(x)))<1e-4);
testCase.assertTrue(abs(norm(value(e),1)-100)<1e-4);

function testComplexOrder(testCase)
a = [3i 1+1i 3i;2-1i -2+1i 2+1i];
x = sdpvar(2,3,'full','complex');
assign(x,a);
for dim = [1 2]
    for direction = {'ascend','descend'}
        [v,k] = sort(x,dim,direction{1});
        [y,j] = sort(a,dim,direction{1});
        testCase.verifyEqual(value(v),y);
        testCase.verifyEqual(value(imag(v)),imag(y));
        testCase.verifyTrue(isreal(k));
        testCase.verifyEqual(value(k),j);
    end
    for op = {@min,@max}
        [v,k] = op{1}(x,[],dim);
        [y,j] = op{1}(a,[],dim);
        testCase.verifyEqual(value(v),y);
        testCase.verifyEqual(value(k),j);
    end
end
