function X=rot90(X,varargin)
%ROT90 (overloaded)

index = rot90(reshape(1:prod(X.dim),X.dim),varargin{:});
X.basis = X.basis(index(:),:);
X.dim = size(index);
% Reset info about conic terms
X.conicinfo = [0 0];
X.extra.opname = '';


