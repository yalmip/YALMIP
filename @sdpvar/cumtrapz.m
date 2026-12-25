function Z = cumtrapz(X,Y,dim)
%CUMTRAPZ (overloaded)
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
if numel(X)~=1 && (min(size(X))>1 || numel(X)~=n)
    error('YALMIP:InvalidTrapzSpacing','Point spacing must be a scalar or one coordinate per data point.');
end
if n<=1
    Z = zeros(size(Y));
    return
end
if dim==2
    Y = Y.';
end

% Numeric spacing acts linearly on every coefficient. For symbolic
% spacing, form the individual trapezoids before accumulating them.
if isa(X,'sdpvar')
    if numel(X)>1
        X = diff(reshape(X,[],1));
    end
    k = 1:n-1;
    average = sparse([k k],[k k+1],.5,n-1,n);
    areas = bsxfun(@times,X,average*Y);
    Y = [zeros(1,size(Y,2));areas];
    integrate = @(b)cumsum(b,1);
elseif isscalar(X)
    integrate = @(b)X*cumtrapz(b,1);
else
    integrate = @(b)cumtrapz(X(:),b,1);
end
if isa(Y,'sdpvar')
    Z = Y;
    if size(Y,2)==1
        Z.basis = integrate(Y.basis);
    else
        % Each column starts with a fresh zero. Group only nonempty
        % coefficient columns so wide sparse matrices stay sparse.
        [i,j,v] = find(Y.basis);
        m = size(Y,2);
        [cols,~,group] = unique((j-1)*m + floor((i-1)/n));
        B = sparse(mod(i-1,n)+1,group,v,n,numel(cols));
        [i,j,v] = find(integrate(B));
        Z.basis = sparse(i+n*mod(cols(j),m),1+floor(cols(j)/m),v,n*m,size(Y.basis,2));
    end
    Z.conicinfo = [0 0];
    Z = clean(Z);
else
    Z = integrate(Y);
end
if dim==2
    Z = Z.';
end
