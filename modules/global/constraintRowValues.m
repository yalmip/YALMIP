function r = constraintRowValues(F,x)
% Keep the ordinary sparse product unless an active row could lose
% sqrt(eps) in absolute accuracy from large cancelling terms.
if isreal(F) && isreal(x) && norm(F,inf)*max(1,norm(x,inf)) > 1/sqrt(eps)
    r = stableAffineRows(F(:,1),F(:,2:end),x);
else
    r = F*[1;x];
end
end
