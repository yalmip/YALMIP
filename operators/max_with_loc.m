function [y,loc] = max_with_loc(varargin)

% Called from max to handle case when user wants location index

X = varargin{1};
if nargin==1
    dim = 1+(size(X,1)==1);
elseif nargin==3 && isempty(varargin{2})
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

% Descending stable sort gives the first occurrence when evaluating
% assigned data. The integer sort model allows either order at a tie.
[values,indices] = sort(X,dim,'descend');
if dim==1
    y = values(1,:);
    loc = indices(1,:);
else
    y = values(:,1);
    loc = indices(:,1);
end

