function [g,geq,dg,dgeq] = fmincon_congp(x,prob)
m = size(prob.B,1);
if m == 0
    g = [];
    dg = [];
else
    if isfield(prob,'group')
        row = prob.group;
        A = prob.Acon;
        logb = prob.logbcon;
        monomial = prob.monomial;
    else
        % Also accept callbacks supplied directly in matrix form.
        [row,col,b] = find(prob.B);
        row = row(:);
        A = prob.A(col,:);
        logb = log(b(:));
        monomial = isequal(row,(1:m)');
    end
    z = A*x + logb;
    if monomial
        g = z;
        if nargout > 2
            dg = A';
        end
    else
        % Shift each posynomial independently, including its coefficients.
        shift = accumarray(row,z,[m 1],@max,-inf);
        w = exp(z-shift(row));
        s = accumarray(row,w,[m 1]);
        g = shift+log(s);
        if nargout > 2
            W = sparse(row,1:numel(w),w./s(row),m,numel(w));
            dg = (W*A)';
        end
    end
end

if isempty(prob.h)
    geq = [];
    dgeq = [];
else
    geq = log(prob.h) + prob.G*x;
    if nargout > 3
        dgeq = prob.G';
    end
end
