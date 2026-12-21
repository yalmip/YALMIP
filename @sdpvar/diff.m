function Y = diff(X,k,dim)
%DIFF (overloaded)
if nargin<2 || isempty(k)
    k = 1;
elseif isa(k,'sdpvar')
    error('I think you meant to use the JACOBIAN operator');
end
validateattributes(k,{'numeric'},{'scalar','integer','nonnegative'});
if nargin<3
    dim = 1 + (X.dim(1)==1);
    if k>=X.dim(dim)
        % Older MATLAB versions continue along the next dimension. Ask
        % the installed numeric implementation which shape is expected.
        target = diff(zeros(X.dim),k);
        if isempty(target)
            Y = target;
            return
        end
        Y = diff(diff(X,X.dim(1)-1,1),k-X.dim(1)+1,2);
        return
    end
else
    validateattributes(dim,{'numeric'},{'scalar','integer','positive'});
end
if k==0
    Y = X;
    return
elseif dim>2 || k>=X.dim(dim)
    Y = diff(zeros(X.dim),k,dim);
    return
end

% Difference the appropriate axis of each coefficient matrix.
shift = diff(speye(X.dim(dim)),k,1);
if dim==1
    shift = kron(speye(X.dim(2)),shift);
else
    shift = kron(shift,speye(X.dim(1)));
end
Y = X;
Y.basis = shift*X.basis;
Y.dim(dim) = Y.dim(dim)-k;
Y.conicinfo = [0 0];
Y = clean(Y);
