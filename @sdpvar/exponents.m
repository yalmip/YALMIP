function [ML,dummy] = exponents(poly,x)
%EXPONENTS Internal function to extract powers of nonlinear expression

mt = yalmip('monomtable');
x_lin = getvariables(poly);

% Traverse the basis in input order. Repeated entries, permutations and
% entries involving multiple variables must retain their column order.
B = getbase(x);
[columns,~] = find(B(:,2:end).');
variables = getvariables(x);
x_var = variables(columns);

ML = mt(x_lin,x_var);
if nnz(poly.basis(:,1))
    ML = [sparse(1,size(ML,2));ML];
end
dummy = [];
