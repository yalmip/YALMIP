function [M,m] = signBranchBounds(x,operator)
% Keep the box bounds that prove a sign separate from big-M estimates.
[M,m,unbounded] = derivebounds(x);
if ~unbounded
    return
end

% Missing bounds in one row must not change the signs of other rows.
% Multiply only nonzero coefficients so that zero times infinity is absent.
B = getbase(x);
box = yalmip('getbounds',getvariables(x));
[row,col,a] = find(B(:,2:end));
terms = bsxfun(@times,a(:),box(col(:),:));
n = size(B,1);
m = full(B(:,1)) + accumarray(row(:),min(terms,[],2),[n 1]);
M = full(B(:,1)) + accumarray(row(:),max(terms,[],2),[n 1]);
switch operator
    case {'abs','norm'}
        % Absolute values need no selector when the sign is known.
        split = m<0 & M>0;
    case 'norminf'
        % The maximum over signed entries also needs finite magnitudes.
        split = true(n,1);
        operator = 'norm';
    otherwise
        % SIGN and NNZ have a separate branch at zero.
        split = m<=0 & M>=0;
end
missingLower = split & ~isfinite(m);
missingUpper = split & ~isfinite(M);
if any(missingLower | missingUpper)
    warning(['YALMIP:' operator ':UnboundedArgument'], ...
        'Supply explicit bounds on the %s argument to avoid artificial limits.',upper(operator));
    % A shifted expression may cross zero even when its value at both
    % estimated variable endpoints has the same sign.
    box(~isfinite(box)) = max([1e4;abs(box(isfinite(box)))]);
    radius = max(1e4,abs(B)*[1;max(abs(box),[],2)]);
    m(missingLower) = -radius(missingLower);
    M(missingUpper) = radius(missingUpper);
end
