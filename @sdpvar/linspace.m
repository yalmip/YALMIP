function A=linspace(x1,x2,N)
%LINSPACE (overloaded)

if nargin < 3
    N = 100;
elseif isa(N,'sdpvar')
    error('SDPVAR/LINSPACE does not support N as a decision variable');
end

if numel(x1)~=1 || numel(x2)~=1
    error('SDPVAR/LINSPACE requires scalar endpoints');
end
% Computing x1 + t*(x2-x1) can lose the entire second endpoint.
t = linspace(0,1,N);
if isempty(t)
    A = t;
elseif numel(t)==1
    A = x2;
else
    A = x1*fliplr(t) + x2*t;
end
