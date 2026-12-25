function X=fliplr(X)
%FLIPLR (overloaded)

if issparse(X.basis) && nnz(X.basis)<prod(X.dim)/4
    X.basis = flipSparseBasis(X.basis,X.dim,2);
else
    index = fliplr(reshape(1:prod(X.dim),X.dim));
    X.basis = X.basis(index(:),:);
end
% Reset info about conic terms
X.conicinfo = [0 0];
X.extra.opname = '';

