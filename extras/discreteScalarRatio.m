function [x,d,discrete] = discreteScalarRatio(x,d)
% Express x/d as a ratio of integers if x is a scalar affine expression
% in declared integer variables and its coefficients share a unit with d.
% Without a verified unit, keep the original closed continuous bounds.
discrete = false;
declared = [yalmip('tempintvariables') yalmip('tempbinvariables')];
if ~all(ismember(getvariables(x),declared))
    return
end
B = getbase(x);
if ~isreal(B)
    return
end
unit = discreteCommonUnit([d;nonzeros(B)]);
if unit>0
    discrete = true;
    x = setbase(x,round(B/unit));
    d = round(d/unit);
end
