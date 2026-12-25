function X = circshift(X,varargin)
% CIRCSHIFT (overloaded)

if issparse(X.basis) && nnz(X.basis)<prod(X.dim)/4
    circshift(0,varargin{:}); % Validate shifts and dimension.
    shift = double(varargin{1});
    offset = [0 0];
    if numel(varargin) == 2
        dim = varargin{2};
        if dim <= 2
            offset(dim) = shift;
        end
    elseif isscalar(shift) && X.dim(1) == 1
        offset(2) = shift;
    else
        d = min(2,numel(shift));
        offset(1:d) = shift(1:d);
    end
    offset = mod(offset,X.dim);
    [i,j,v] = find(X.basis);
    [r,c] = ind2sub(X.dim,i);
    i = 1 + mod(r-1+offset(1),X.dim(1)) + X.dim(1)*mod(c-1+offset(2),X.dim(2));
    X.basis = sparse(i,j,v,size(X.basis,1),size(X.basis,2));
else
    index = circshift(reshape(1:prod(X.dim),X.dim),varargin{:});
    X.basis = X.basis(index(:),:);
end
X.conicinfo = [0 0];
X.extra.opname = '';
