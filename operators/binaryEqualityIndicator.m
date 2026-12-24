function [truth,F] = binaryEqualityIndicator(x)
% Recognize a scalar binary monomial equal to zero or one.
truth = [];
F = [];
id = getvariables(x);
if numel(id)~=1
    return
end
B = getbase(x);
if B(2)==0 || (B(1)~=0 && B(1)~=-B(2))
    return
end
declared = yalmip('tempbinvariables');
if ismember(id,declared)
    truth = recover(id);
else
    % A product of binaries is one iff every factor is one. Using the
    % vector of dependencies directly would test each factor separately.
    mt = yalmip('monomtable');
    [~,ids,powers] = find(mt(id,:));
    if isempty(ids) || any(powers<=0) || ~all(ismember(ids,declared))
        return
    end
    factors = recover(ids);
    if numel(ids)==1
        truth = factors;
    else
        truth = binvar(1);
        F = [truth<=factors, truth>=sum(factors)-numel(ids)+1];
    end
end
if B(1)==0
    truth = 1-truth;
end
