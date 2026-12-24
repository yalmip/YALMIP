function unit = discreteCommonUnit(coefficients)
% RAT proposes simple rational ratios. Accept a denominator only when
% every original coefficient is an integer multiple to working precision.
unit = 0;
base = min(abs(coefficients));
ratios = abs(coefficients)/base;
if any(~isfinite(ratios)) || max(ratios)>=flintmax
    return
end
if all(ratios==fix(ratios))
    unit = base;
    return
end
[~,denominators] = rat(ratios,sqrt(eps));
multiple = 1;
for d = unique(denominators(:))'
    multiple = multiple*(d/gcd(d,multiple));
    if multiple*max(ratios)>=flintmax
        return
    end
end
candidate = base/multiple;
normalized = coefficients/candidate;
if candidate>0 && all(isfinite(normalized)) && all(abs(normalized-round(normalized))<=4*eps(normalized))
    unit = candidate;
end
