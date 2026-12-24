function [x,F] = normalizeLogicOperand(x)
% Logical array comparisons pair entries in column-major order.
F = [];
if ~isa(x,'sdpvar')
    return
elseif numel(x)~=1
    x = x(:);
elseif ~is(x,'linear')
    % A scalar product of binaries (or its complement) can be used
    % directly as a truth value on either side of IMPLIES and IFF.
    B = getbase(x);
    if isequal(B,[0 1]) || isequal(B,[1 -1])
        [truth,F] = binaryEqualityIndicator(x-1);
        if ~isempty(truth)
            x = truth;
        end
    end
end
