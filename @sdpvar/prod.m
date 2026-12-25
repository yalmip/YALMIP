function product=prod(X,dimen)
%PROD (overloaded)

if nargin == 2
    if dimen > 2 || size(X,dimen) == 1
        product = X;
        return
    end
    if dimen == 2
        product = prod(X')';
        return
    end
end

if numel(X)==1
    product = X;
    return
elseif min(X.dim)>1
    columns = cell(1,X.dim(2));
    for j = 1:X.dim(2)
        columns{j} = prod(extsubsref(X,':',j));
    end
    product = [columns{:}];
    return
end

% Preserve the original coefficients while the running product of the
% largest magnitudes stays in a safe range. If necessary normalize both
% small and large factors, accumulating the binary exponent separately.
magnitude = full(max(abs(X.basis),[],2));
if any(magnitude==0)
    product = 0;
    return
end
scale = 1;
partialExponents = cumsum(log2(magnitude));
if any(partialExponents<log2(realmin) | partialExponents>=log2(realmax))
    [r,c,v] = find(X.basis);
    X.basis = sparse(r,c,v./magnitude(r),size(X.basis,1),size(X.basis,2));
    [f,e] = log2(magnitude);
    exponent = sum(e);
    for i = 1:numel(f)
        [scale,shift] = log2(scale*f(i));
        exponent = exponent + shift;
    end
    scale = pow2(scale,exponent);
    if scale==0 || ~isfinite(scale)
        error('YALMIP:prod:ScaleOutOfRange','Product scale is outside the representable range.');
    end
end

% With one nonzero term per factor the product is one monomial. Sum
% exponent rows before registering it, avoiding all intermediate products.
% Leave operator-specific rewrites and signomial arithmetic to mtimes.
if nnz(X.basis)==numel(X)
    [mt,types] = yalmip('monomtable');
    vars = X.lmi_variables;
    if ~any(types(vars)==4) && ~any(ismember(vars,yalmip('extvariables')))
        counts = sum(spones(X.basis(:,2:end)),1);
        powers = counts*mt(vars,:);
        active = find(powers);
        factor = prod(full(sum(X.basis,2)));
        product = (factor*scale)*recovermonoms(powers(active),recover(active));
        return
    end
end

product = 1;
for i = 1:numel(X)
    product = product*extsubsref(X,i);
end
product = product*scale;
