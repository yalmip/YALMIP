function [X,d] = spdiags(B,varargin)
%SPDIAGS (overloaded)
% With no offsets, extract every structurally nonzero diagonal. A single
% set of offsets must apply to the constant and all variable coefficients.
narginchk(1,4);

% Let numeric SPDIAGS handle alignment, including padding on rectangular
% matrices. An entry of zero in the index map denotes a padding zero.
if nargin<=2
    active = find(any(B.basis,2));
    indices = sparse(active,ones(size(active)),active,numel(B),1);
    [map,d] = spdiags(reshape(indices,B.dim),varargin{:});
else
    d = varargin{1};
    indices = reshape(1:numel(B),size(B));
    if nargin==3
        A = varargin{2};
        map = spdiags(indices,d,sparse(size(A,1),size(A,2)));
    else
        map = spdiags(indices,d,varargin{2},varargin{3});
    end
end
rows = find(map);
source = nonzeros(map);
if isa(B,'sdpvar')
    X = B;
    [i,j,v] = find(B.basis(source,:));
    X.basis = sparse(rows(i),j,v,numel(map),size(B.basis,2));
    X.dim = size(map);
    X.conicinfo = [0 0];
    X = clean(X);
else
    X = reshape(sparse(rows,ones(size(rows)),B(source),numel(map),1),size(map));
end

if nargin==3
    % Preserve entries outside the replacement diagonals exactly once.
    if isa(A,'sdpvar')
        A.basis(rows,:) = 0;
        A.conicinfo = [0 0];
        A = clean(A);
    else
        A(rows) = 0;
    end
    X = X+A;
end
