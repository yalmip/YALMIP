function Z = plus(X,Y)
%PLUS (overloaded)

if isa(Y,'double') && numel(Y)==1
    Z = X;
    Z.basis(:,1) = Z.basis(:,1) + Y;
    Z.conicinfo = [0 0];
    Z.extra.opname = '';
    return
elseif isa(X,'double') && numel(X)==1
    Z = Y;
    Z.basis(:,1) = Z.basis(:,1) + X;
    Z.conicinfo = [0 0];
    Z.extra.opname = '';
    return
end

[X,Y,dim] = expandNDElements(X,Y);
Z = reshape(X + Y,dim);
