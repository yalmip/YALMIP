function X=transpose(X)
%TRANSPOSE (overloaded)

if isa(X,'blkvar')
    X = sdpvar(X);
end

n = X.dim(1);
m = X.dim(2);
if n>1 && m>1
    if issparse(X.basis) && nnz(X.basis)<n*m/4
        X.basis = transposeSparseBasis(X.basis,n,m);
    else
        ind = reshape(reshape(1:n*m,n,m)',n*m,1);
        X.basis = X.basis(ind,:);
    end
end
X.dim(1) = m;
X.dim(2) = n;
% Reset info about conic terms
X.conicinfo = [0 0];

