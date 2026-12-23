function [X,n] = shiftdim(X,varargin)
%SHIFTDIM (overloaded)

% Every basis column undergoes the same permutation.
index = reshape(1:prod(X.dim),X.dim);
[index,n] = shiftdim(index,varargin{:});
if n>0
    X.basis = X.basis(index(:),:);
end
X.dim = size(index);
X.conicinfo = [0 0];
X.extra.opname = '';
if length(X.dim)==2
    X = sdpvar([],[],[],[],[],[],[],struct(X));
end
