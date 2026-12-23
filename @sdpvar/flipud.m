function X=flipud(X)
%FLIPUD (overloaded)

index = flipud(reshape(1:prod(X.dim),X.dim));
X.basis = X.basis(index(:),:);
% Reset info about conic terms
X.conicinfo = [0 0];
X.extra.opname = '';

