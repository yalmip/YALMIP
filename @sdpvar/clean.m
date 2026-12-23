function Z=clean(X,tol)
%CLEAN Remove terms with small coefficients
%
% Z = clean(X,tol) zeros each coefficient (including the constant) whose
% magnitude is strictly less than tol. Z = clean(X) only removes unused
% variables.

X.extra.opname='';
if nargin==2
    if issparse(X.basis)
        % Comparing implicit zeros to a positive tolerance makes a dense mask.
        small = abs(nonzeros(X.basis)) < tol;
        if any(small)
            positions = find(X.basis);
            X.basis(positions(small)) = 0;
        end
    else
        X.basis(abs(X.basis)<tol) = 0;
    end
    if ~isreal(X.basis) && nnz(imag(X.basis))==0
        X.basis = real(X.basis);
    end
end
temp = any(X.basis,1);
index = find(temp(2:end));
if ~isempty(index)
    Z = X;
    if length(index)~=length(Z.lmi_variables)
        Z.basis = Z.basis(:,[1 1+index]);
        Z.lmi_variables = Z.lmi_variables(index);
    end
else
    Z = full(reshape(X.basis(:,1),X.dim(1),X.dim(2)));
end
