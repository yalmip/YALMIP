function [M,m] = affineScalarBounds(x)
% Box bounds of a scalar expression, preserving infinite endpoints.
B = getbase(x);
v = getvariables(x);
a = full(B(2:end))';
used = a~=0;
terms = bsxfun(@times,a(used),yalmip('getbounds',v(used)));
m = full(B(1))+sum(min(terms,[],2));
M = full(B(1))+sum(max(terms,[],2));
