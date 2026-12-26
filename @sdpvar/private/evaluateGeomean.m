function y = evaluateGeomean(x)
% Evaluate the geometric mean without forming an overflowing product.
if any(isnan(x(:)))
    y = NaN;
elseif isscalar(x) && isreal(x)
    y = max(0,x);
elseif size(x,1)==size(x,2) && isessentiallyhermitian(x)
    % A Hermitian argument represents the determinant root. The product
    % of the squared Cholesky diagonals is its determinant.
    [R,p] = chol(x);
    if p==0
        y = exp(2*mean(log(full(diag(R)))));
        y = min(y,max(real(diag(x))));
    else
        % Preserve the existing convention for nonpositive determinants.
        y = max(0,real(det(x)))^(1/size(x,1));
    end
elseif isvector(x) && isreal(x) && all(x>=0)
    if any(x==0)
        y = 0;
    else
        y = exp(mean(log(full(x))));
        % Keep the mean in range even at the floating point limits.
        y = min(max(y,min(x)),max(x));
    end
elseif isvector(x)
    % Preserve the previous behavior outside the nonnegative domain.
    y = prod(x)^(1/numel(x));
else
    y = prod(x).^(1/size(x,1));
end
