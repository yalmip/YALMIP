function p = bmibnb_quadratic_epigraph(p)
% Convert a convex quadratic cost to a second-order cone for an SDP solver.
% A small positive coefficient can dominate over a wide domain. Use the
% same scaled PSD factorization as the quadratic constraint converter.
used = find(any(p.Q,2));
[R,flag] = factorizeQuadratic(p.Q(used,used));
if flag
    p = [];
    return
end

% norm([1-s;2*R*x]) <= 1+s, where s = t-c'*x-f.
n = numel(p.c);
if isempty(p.F_struc)
    p.F_struc = sparse(0,n+2);
else
    p.F_struc(:,n+2) = 0;
end
p.lb(end+1) = -inf;
p.ub(end+1) = inf;
q = emptyNumericalModel;
q.F_struc = spalloc(2+size(R,1),n+2,2*nnz(p.c)+4+nnz(R));
q.F_struc(1,:) = [1-p.f -p.c(:)' 1];
q.F_struc(2,:) = [1+p.f p.c(:)' -1];
q.F_struc(3:end,1+used) = 2*R;
q.K.q = size(q.F_struc,1);
p.c = [zeros(n,1);1];
p.Q = [];
p.f = 0;
p = mergeNumericalModels(p,q);
