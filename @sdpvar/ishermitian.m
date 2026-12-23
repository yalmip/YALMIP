function issym = ishermitian(X,exact)
%ISHERMITIAN Check whether each coefficient matrix is Hermitian.
% Equality elimination requires exact agreement of the two triangles.

n = X.dim(1);
if n ~= X.dim(2)
    issym = false;
    return
elseif n == 1 && isreal(X.basis)
    issym = true;
    return
end
% The constructor marks symmetric real and Hermitian complex variables.
if isequal(X.conicinfo,[1 0]) || isequal(X.conicinfo,[1i 0]) || isa(X.basis,'lazybasis')
    issym = true;
else
    issym = isSymmetricBasis(X.basis,n,true,nargin>1 && exact);
end
