function [X,Y,dim] = expandNDElements(X,Y)
% Expand singleton dimensions before vectorizing N-D elementwise operands.
% Leave scalars to the ordinary SDPVAR operators.

sx = size(X);
sy = size(Y);
if isequal(sx,sy) || numel(Y)==1
    dim = sx;
elseif numel(X)==1
    dim = sy;
else
    n = max(length(sx),length(sy));
    sx(end+1:n) = 1;
    sy(end+1:n) = 1;
    if any(sx~=sy & sx~=1 & sy~=1)
        error('YALMIP:IncompatibleArraySizes','Array dimensions must agree.');
    end
    dim = sx;
    dim(sx==1) = sy(sx==1);
    if any(sx~=dim)
        copies = ones(1,n);
        copies(sx==1) = dim(sx==1);
        X = repmat(X,copies);
    end
    if any(sy~=dim)
        copies = ones(1,n);
        copies(sy==1) = dim(sy==1);
        Y = repmat(Y,copies);
    end
end

if any(dim==0)
    X = zeros(0,1);
    Y = X;
    return
end
if isa(X,'ndsdpvar')
    X = sdpvar(X);
else
    X = X(:);
end
if isa(Y,'ndsdpvar')
    Y = sdpvar(Y);
else
    Y = Y(:);
end
