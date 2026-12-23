function issym = issymmetric(X)
%ISSYMMETRIC Check whether each coefficient matrix is symmetric.

n = X.dim(1);
if n ~= X.dim(2)
    issym = false;
elseif n == 1 || isequal(X.conicinfo,[1 0]) || isa(X.basis,'lazybasis')
    issym = true;
else
    issym = isSymmetricBasis(X.basis,n,false,false);
end

