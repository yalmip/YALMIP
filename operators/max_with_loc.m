function [y,loc] = max_with_loc(direction,varargin)

% MAX and MIN select the first element in the requested order.

X = varargin{1};
if nargin==2
    dim = 1+(size(X,1)==1);
elseif nargin==4 && isempty(varargin{2})
    dim = varargin{3};
    validateattributes(dim,{'numeric'},{'scalar','integer','positive'});
else
    error('Location indices require a vector or matrix reduction.')
end
if dim>2 || size(X,dim)==1
    y = X;
    loc = ones(size(X));
    return
end

% A stable sort gives the first occurrence when evaluating
% assigned data. The integer sort model allows either order at a tie.
[values,indices] = sort(X,dim,direction);
if dim==1
    y = values(1,:);
    loc = indices(1,:);
else
    y = values(:,1);
    loc = indices(:,1);
end

