function X=flipud(X)
%FLIPUD (overloaded)

if issparse(X.basis) && nnz(X.basis)<prod(X.dim)/4
    X.basis = flipSparseBasis(X.basis,X.dim,1);
else
    index = flipud(reshape(1:prod(X.dim),X.dim));
    X.basis = X.basis(index(:),:);
end
% Reset info about conic terms
X.conicinfo = [0 0];
X.extra.opname = '';

