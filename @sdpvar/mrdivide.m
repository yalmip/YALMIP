function y = mrdivide(X,Y)

if (isa(Y,'sdpvar'))
    if Y.dim(1)*Y.dim(2) == 1
        y = X*Y^-1;
        return
    else
        error('Division of matrix variables not possible (maybe you meant ./).')
    end
end

if isa(Y,'integer')
    Y = double(Y);
end
if isscalar(Y)
    if isinf(Y)
        y = zeros(X.dim);
    else
        y = X;
        y.basis = y.basis/Y;
        y.conicinfo = [0 0];
    end
else
    % Use the grouped left solve for all coefficient matrices together.
    y = (Y'\X')';
end

