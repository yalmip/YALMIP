function X=cumsum(X,I)
%CUMSUM (overloaded)

if nargin == 1
    I = 1 + (X.dim(1)==1);
end
if I == 1 || I == 2
    if X.dim(I) > 1
        if min(X.dim)==1
            X.basis = cumsum(X.basis,1);
        else
            if I == 2
                X = transpose(X);
            end
            X.basis = applyBasisColumns(X.basis,X.dim(1),X.dim(2),@(B)cumsum(B,1));
            if I == 2
                X = transpose(X);
            end
        end
    end
end
X.conicinfo = [0 0];
X.extra.opname = '';
X = clean(X);
