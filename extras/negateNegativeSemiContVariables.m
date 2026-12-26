function [negative,H,c,A,lb,ub] = negateNegativeSemiContVariables(H,c,A,lb,ub,semicont_variables)
% Return absolute column indices so recovery can undo the same substitution.
negative = semicont_variables(ub(semicont_variables)<0);
if isempty(negative)
    return
end
temp = ub(negative);
ub(negative) = -lb(negative);
lb(negative) = -temp;
c(negative) = -c(negative);
if ~isempty(A)
    A(:,negative) = -A(:,negative);
end
if ~isempty(H)
    H(:,negative) = -H(:,negative);
    H(negative,:) = -H(negative,:);
end
