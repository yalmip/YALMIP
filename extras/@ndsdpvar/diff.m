function X = diff(Y,k,dim)
% DIFF (overloaded)

if nargin<2 || isempty(k)
    k = 1;
end
validateattributes(k,{'numeric'},{'scalar','integer','nonnegative'});
if nargin<3
    dim = find(Y.dim~=1,1);
    if k>=Y.dim(dim)
        % Older versions of MATLAB continue along the next dimension.
        target = diff(zeros(Y.dim),k);
        if isempty(target)
            X = target;
            return
        end
        steps = Y.dim(dim)-1;
        X = diff(diff(Y,steps,dim),k-steps);
        return
    end
else
    validateattributes(dim,{'numeric'},{'scalar','integer','positive'});
end
if k==0
    X = Y;
    return
elseif dim>numel(Y.dim) || k>=Y.dim(dim)
    X = diff(zeros(Y.dim),k,dim);
    return
end

% Apply the same sparse difference operator to every basis column.
shift = diff(speye(Y.dim(dim)),k,1);
if dim>1
    shift = kron(shift,speye(prod(Y.dim(1:dim-1))));
end
if dim<numel(Y.dim)
    shift = kron(speye(prod(Y.dim(dim+1:end))),shift);
end
X = Y;
X.basis = shift*Y.basis;
X.dim(dim) = Y.dim(dim)-k;
X.conicinfo = [0 0];
X = clean(X);
