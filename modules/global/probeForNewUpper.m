function s = probeForNewUpper(s,upper,p)
% Probe the opposite binary value against the cheapest assignment.
if nargin == 2
    p = s;
end
if ~isfinite(upper) || ~(p.LinearBinaryPositiveCost || p.LinearBinaryNegativeCost)
    return
end
binary = s.binary_variables(:);
probe = binary(s.lb(binary)==0 & s.ub(binary)==1);
if isempty(probe)
    return
end
if p.LinearBinaryPositiveCost
    best = s.lb(binary);
else
    best = s.ub(binary);
end
lower = bnbLinearCostLower(p.f,full(p.c(binary)),best,abs(full(p.c(probe))));
if p.LinearBinaryPositiveCost
    s.ub(probe(lower >= upper)) = 0;
else
    s.lb(probe(lower >= upper)) = 1;
end
end
