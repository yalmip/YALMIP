function Z=conv(X,Y)
%CONV (overloaded)

numericFirst = isnumeric(X);
if numericFirst
    temp = X;
    X = Y;
    Y = temp;
end
if isa(X,'sdpvar') & isa(Y,'sdpvar')
    error('nonlinear CONV not supported yet. Make feature request');
end
Z = X;
kernel = full(Y);
% Use MATLAB's own shape rules, which can depend on operand order and
% release for equal-length row and column vectors.
x = full(reshape(X.basis(:,1),X.dim));
if numericFirst
    z = conv(kernel,x);
else
    z = conv(x,kernel);
end
if isempty(z) || ~nnz(kernel)
    Z = zeros(size(z));
    return
end
Z.dim = size(z);
n = numel(X);
[k,~,a] = find(kernel(:));
if n*numel(k) <= 2^20
    % Each nonzero tap contributes one diagonal to the convolution map.
    % Apply it to all coefficients, including the constant column.
    rows = bsxfun(@plus,k,0:n-1);
    cols = repmat(1:n,numel(k),1);
    T = sparse(rows(:),cols(:),repmat(a,n,1),numel(z),n);
    Z.basis = T*X.basis;
else
    % Avoid constructing an enormous map for two long, dense vectors.
    columns = cell(1,size(X.basis,2));
    columns{1} = sparse(z(:));
    for i = 2:numel(columns)
        columns{i} = sparse(conv(full(X.basis(:,i)),kernel(:)));
    end
    Z.basis = [columns{:}];
end
Z.conicinfo = [0 0];
Z = clean(Z);
