function [Q,c,f,x,info] = vecquaddecomp(p,z)
%VECQUADDECOMP Decompose each entry of p in the same variable basis.

[mt,variabletype] = yalmip('monomtable');
vars = getvariables(p);
basis = getbase(p);
n = size(basis,1);
Q = cell(n,1);
c = cell(n,1);
f = cell(n,1);
types = variabletype(vars);
if any(types>2)
    info = 1;
    x = [];
    return
end
info = 0;
x_var = find(any(mt(vars,:),1));
if nargin==2
    x_var = union(x_var,depends(z));
end
x = recover(x_var);
nx = length(x_var);

% FIND visits the factors of each monomial together. A square has a
% single nonzero exponent, so its first and last factor coincide.
[factor,term] = find(mt(vars,x_var).');
first = zeros(length(vars),1);
last = first;
first(term(end:-1:1)) = factor(end:-1:1);
last(term) = factor;

% Access one sparse column per output instead of scanning the entire
% monomial table for every row of the basis.
f = num2cell(full(basis(:,1)));
coeff = basis(:,2:end).';
for i = 1:n
    [ids,~,v] = find(coeff(:,i));
    linear = types(ids)==0;
    c{i} = sparse(first(ids(linear)),1,v(linear),nx,1);
    j = ids(~linear);
    H = sparse(first(j),last(j),v(~linear)/2,nx,nx);
    Q{i} = H + H.';
end

