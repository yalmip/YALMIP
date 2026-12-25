function X=rot90(X,k)
%ROT90 (overloaded)

if nargin < 2
    k = 1;
end
if issparse(X.basis) && nnz(X.basis)<prod(X.dim)/4
    rot90(0,k); % Validate the rotation count.
    switch mod(double(k),4)
        case 1
            X = flipud(transpose(X));
        case 2
            [i,j,v] = find(X.basis);
            n = prod(X.dim);
            X.basis = sparse(n+1-i,j,v,n,size(X.basis,2));
        case 3
            X = fliplr(transpose(X));
    end
else
    index = rot90(reshape(1:prod(X.dim),X.dim),k);
    X.basis = X.basis(index(:),:);
    X.dim = size(index);
end
% Reset info about conic terms
X.conicinfo = [0 0];
X.extra.opname = '';


