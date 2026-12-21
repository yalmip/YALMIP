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
x_lmi_variables = X.lmi_variables;
n = X.dim(1);
m = X.dim(2);
Z=X;
ii = [];
jj = [];
ss = [];
kernel = full(Y);
for i = 1:length(x_lmi_variables)+1
    x = full(reshape(X.basis(:,i),n,m));
    % Before R2026a, full convolution can depend on operand order
    % for the orientation of equal-length row and column vectors.
    if numericFirst
        z = conv(kernel,x);
    else
        z = conv(x,kernel);
    end
    [iiz,jjz,ssz] = find(z(:));
    ii = [ii iiz(:)'];
    jj = [jj jjz(:)'+i-1];
    ss = [ss ssz(:)'];    
end  
Z.basis = sparse(ii,jj,ss,numel(z),length(x_lmi_variables)+1);
Z.dim(1) = size(z,1);
Z.dim(2) = size(z,2);
Z = clean(Z);
% Reset info about conic terms
if isa(Z,'sdpvar')
    Z.conicinfo = [0 0];    
end
