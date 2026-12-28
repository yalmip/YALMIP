function y = rdivide(X,Y)
%RDIVIDE (overloaded)

sx = size(X);
sy = size(Y);
if numel(sx)>2 || numel(sy)>2
    [X,Y,dim] = expandNDElements(X,Y);
    y = reshape(X./Y,dim);
    return
elseif prod(sx)~=1 && prod(sy)~=1 && any(sx~=sy)
    error('Matrix dimensions must agree.')
end

% Form reciprocals in floating point before multiplying the basis.
if isa(Y,'integer')
    Y = double(Y);
end

% Quick exit for simple case X/scalar
if isnumeric(Y) && prod(sy)==1
    y = X;
    y.basis = y.basis/Y;
    % Reset info about conic terms
    y.conicinfo = [0 0];
    return
end

if isa(X,'sdpvar') & isnumeric(Y)
    y = X.*(1./Y);
    return
end

% normalize scalar./matrix and matrix./scalar
if prod(sx)==1 && prod(sy)~=1
    X = repmat(X,sy);
end;
if prod(sy)==1 && prod(sx)~=1
    Y = repmat(Y,sx);
end

% power is optimized already for simple cases
y = X.*(Y.^(-1));

% Reset info about conic terms
if isa(y,'sdpvar')
    y.conicinfo = [0 0];
end
