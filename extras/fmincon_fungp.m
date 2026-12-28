function [f,df] = fmincon_fungp(x,prob)
% In a feasibility problem there are no objective terms to take logs of.
if isempty(prob.bfun)
    f = 0;
    if nargout > 1
        df = zeros(1,numel(x));
    end
    return
end

if isfield(prob,'logbfun')
    logb = prob.logbfun;
else
    logb = log(full(prob.bfun(:)));
end
% Shift after adding the log coefficients so extreme weights are safe too.
z = prob.Afun*x + logb;
shift = max(z);
w = exp(z-shift);
s = sum(w);
f = shift+log(s);
if nargout > 1
    df = full((w/s)'*prob.Afun);
end
