function [F_xw,F_sprocedure] = filter_sprocedure(F_xw,w,uncertaintyModel,ops)

F_sprocedure = [];
lp = is(F_xw,'elementwise');
if ~any(lp)
    return
end
F_lp = F_xw(find(lp));
% The degree in the uncertainty vector is the sum of the exponents
% in each monomial. In particular w(1)*w(2) is quadratic.
mt = yalmip('monomtable');
p = sdpvar(F_lp);
d = sum(mt(getvariables(p),getvariables(w)),2);
if ~any(d==2)
    return
end
B = getbase(p);
use = any(B(:,1+find(d==2)),2) & ~any(B(:,1+find(d>2)),2);
if ~any(use)
    return
end
F_xw = F_xw(find(~lp));
if any(~use)
    F_xw = [F_xw,p(find(~use))>=0];
end

if ops.verbose
    disp(' - Using exact S-procedure to eliminate uncertainty');
end
ops.verbose = 0;
ops.sos.model = 2;
if isempty(uncertaintyModel{1}.r)
    g = uncertaintyModel{1}.g;
else
    e = w-uncertaintyModel{1}.center;
    g = uncertaintyModel{1}.r^2-e'*e;
end
p = p(find(use));
lambda = sdpvar(numel(p),1);
Parameters = [recover(setdiff(depends(p),depends(w)));lambda];
F_sprocedure = (lambda>=0);
if isfield(uncertaintyModel{1},'cone')
    % A variable cone axis must stay on the original sheet. Every
    % Lorentz dual multiplier gives a nonnegative affine function there.
    h = uncertaintyModel{1}.cone;
    z = sdpvar(numel(h),numel(p),'full');
    F_sprocedure = [F_sprocedure,cone(z)];
    Parameters = [Parameters;z(:)];
    p = p(:)-z'*h;
end
for i = 1:numel(p)
    F_sprocedure = [F_sprocedure, sos(p(i)-lambda(i)*g)];
end
F_sprocedure = compilesos(F_sprocedure,[],ops,Parameters);
