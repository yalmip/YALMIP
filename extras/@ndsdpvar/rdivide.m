function Z = rdivide(X,Y)
% RDIVIDE (overloaded)

if isnumeric(Y) && numel(Y)==1
    if isa(Y,'integer')
        Y = double(Y);
    end
    if isinf(Y)
        Z = zeros(size(X));
    else
        Z = X;
        Z.basis = X.basis/Y;
        Z.conicinfo = [0 0];
    end
elseif isa(Y,'sdpvar') && numel(Y)==1
    Z = X.*(Y^-1);
else
    [X,Y,dim] = expandNDElements(X,Y);
    Z = reshape(X./Y,dim);
end
