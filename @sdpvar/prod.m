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

% Track both ends of the coefficient range. Dividing each row by its
% largest entry can erase smaller terms before the factors are combined.
magnitude = full(max(abs(X.basis),[],2));
if any(magnitude==0)
    product = 0;
    return
end
upper = cumsum(log2(magnitude));
singleTerm = nnz(X.basis)==numel(X);
realMonomial = singleTerm && isreal(X.basis);
if realMonomial
    lower = upper;
elseif isreal(X.basis) && ~any(upper>=log2(realmax)) && ...
        numel(X)*log2(min(abs(nonzeros(X.basis))))>=log2(realmin)
    % Even multiplying the smallest entry by itself is safe. Skip
    % computing the minimum of every row in the common mixed case.
    lower = 0;
else
    [r,c,v] = find(X.basis);
    smallest = abs(v);
    if ~isreal(v)
        both = real(v)~=0 & imag(v)~=0;
        smallest(both) = min(abs(real(v(both))),abs(imag(v(both))));
    end
    lower = cumsum(log2(accumarray(r,smallest,[],@min)));
end
exponent = 0;
if any(lower<log2(realmin) | upper>=log2(realmax))
    if realMonomial
        [r,c,v] = find(X.basis);
    end
    % Center the range of each partial product, keeping some room for
    % subnormals when the range is wider than the normal exponent range.
    shifts = max(round((upper+lower)/2),ceil(upper-log2(realmax)));
    exponent = shifts(end);
    e = diff([0;shifts]);
    X.basis = sparse(r,c,shiftCoefficients(v,-e(r)),size(X.basis,1),size(X.basis,2));
end

% With one nonzero term per factor the product is one monomial. Sum
% exponent rows before registering it, avoiding all intermediate products.
% Leave operator-specific rewrites and signomial arithmetic to mtimes.
if singleTerm
    [mt,types] = yalmip('monomtable');
    vars = X.lmi_variables;
    if ~any(types(vars)==4) && ~any(ismember(vars,yalmip('extvariables')))
        counts = sum(spones(X.basis(:,2:end)),1);
        powers = counts*mt(vars,:);
        active = find(powers);
        factor = prod(full(sum(X.basis,2)));
        if exponent~=0
            factor = shiftCoefficients(factor,exponent);
        end
        product = factor*recovermonoms(powers(active),recover(active));
        return
    end
end

product = 1;
for i = 1:numel(X)
    product = product*extsubsref(X,i);
end
if exponent~=0
    if isa(product,'sdpvar')
        [r,c,v] = find(product.basis);
        product.basis = sparse(r,c,shiftCoefficients(v,exponent),1,size(product.basis,2));
    else
        product = shiftCoefficients(product,exponent);
    end
end

function y = shiftCoefficients(x,e)
% pow2 scales by an exact power of two without forming 2^e first.
if isreal(x)
    y = pow2(x,e);
    lost = x~=0 & y==0;
else
    y = complex(pow2(real(x),e),pow2(imag(x),e));
    lost = (real(x)~=0 & real(y)==0) | (imag(x)~=0 & imag(y)==0);
end
if any(~isfinite(y) | lost)
    error('YALMIP:prod:ScaleOutOfRange','Product scale is outside the representable range.');
end
