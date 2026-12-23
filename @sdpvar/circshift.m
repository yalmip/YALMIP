function X = circshift(X,varargin)
% CIRCSHIFT (overloaded)

index = circshift(reshape(1:prod(X.dim),X.dim),varargin{:});
X.basis = X.basis(index(:),:);
X.conicinfo = [0 0];
X.extra.opname = '';
