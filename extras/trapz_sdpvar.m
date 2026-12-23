function Z = trapz_sdpvar(X,Y,dim)
% Trapezoidal integration for both SDPVAR and NDSDPVAR arrays.

% In the two-input form, a numeric scalar second argument selects the axis.
if nargin<3
    dim = [];
end
if nargin==1 || (nargin==2 && isnumeric(Y) && isscalar(Y))
    if nargin==2
        dim = Y;
    end
    Y = X;
    X = 1;
end
if isempty(dim) && nargin<3
    dim = find(size(Y)~=1,1);
    if isempty(dim)
        dim = 1;
    end
else
    validateattributes(dim,{'numeric'},{'real','scalar','positive','integer'});
end

n = size(Y,dim);
if numel(X)~=1 && (ndims(X)>2 || min(size(X))>1 || numel(X)~=n)
    error('YALMIP:InvalidTrapzSpacing','Point spacing must be a scalar or one coordinate per data point.');
end
if n<=1
    sz = size(Y);
    if dim<=length(sz)
        sz(dim) = 1;
    end
    Z = zeros(sz);
    return
end

% Combine the half-intervals at each data point. The transpose must not
% conjugate complex-valued coordinates.
if numel(X)==1
    weights = [0.5;ones(n-2,1);0.5]*X;
else
    dx = diff(reshape(X,[],1));
    weights = ([dx;0]+[0;dx])/2;
end
if ndims(Y)>2
    sz = size(Y);
    Y = permute(Y,[dim 1:dim-1 dim+1:length(sz)]);
    sz(dim) = 1;
    Z = reshape(weights.'*reshape(Y,n,[]),sz);
elseif dim==1
    Z = weights.'*Y;
else
    Z = Y*weights;
end
