function p = preprocess_bilinear_bounds(p)

if isempty(p.ub)
    p.ub = repmat(inf,length(p.c),1);
end
if isempty(p.lb)
    p.lb = repmat(-inf,length(p.c),1);
end
if ~isempty(p.F_struc)
    discrete = [p.integer_variables(:);p.binary_variables(:)];
    [lb,ub,used_rows_eq,used_rows_lp] = find_lp_bounds(p.F_struc,p.K,[],[],0,discrete);
    if ~isempty([used_rows_eq;used_rows_lp])
        lower_defined = find(~isinf(lb));
        if ~isempty(lower_defined)
            p.lb(lower_defined) = max(p.lb(lower_defined),lb(lower_defined));
        end
        upper_defined = find(~isinf(ub));
        if ~isempty(upper_defined)
            p.ub(upper_defined) = min(p.ub(upper_defined),ub(upper_defined));
        end
        % Remove linear bound inequalities
        if ~isempty(used_rows_lp)
            used_rows_lp = used_rows_lp(find(~any(p.F_struc(p.K.f+used_rows_lp,1+p.nonlinears),2)));
            not_used_rows = setdiff(1:p.K.l,used_rows_lp);
             newKCutl = [];
            for i = 1:length(p.KCut.l)
                 newKCutl  = [newKCutl  find(not_used_rows==p.KCut.l(i))];
               % p.KCut.l(i) = find(not_used_rows == p.KCut.l(i));
               % p.originalModel.KCut.l(i) = find(not_used_rows == p.originalModel.KCut.l(i) );
            end
             p.KCut.l = newKCutl;
            if ~isempty(used_rows_lp)
                p.F_struc(p.K.f+used_rows_lp,:)=[];
              %  p.originalModel.F_struc(p.originalModel.K.f+used_rows_lp,:)=[];
                p.K.l = p.K.l - length(used_rows_lp);
               % p.originalModel.K.l = p.originalModel.K.l - length(used_rows_lp);
            end
        end
        % Remove linear bound inequalities
        if ~isempty(used_rows_eq)
            used_rows_eq = used_rows_eq(find(~any(p.F_struc(used_rows_eq,1+p.nonlinears),2)));                       
            not_used_rows = setdiff(1:p.K.f,used_rows_eq);
            newKCutf = [];
            for i = 1:length(p.KCut.f)
                newKCutf  = [newKCutf  find(not_used_rows==p.KCut.f(i))];
               % p.KCut.f(i) = find(not_used_rows==p.KCut.f(i));
              %  p.originalModel.KCut.f(i) = find(not_used_rows==p.originalModel.KCut.f(i));
            end
            p.KCut.f = newKCutf;
            if ~isempty(used_rows_eq)
                p.F_struc(used_rows_eq,:)=[];
              %  p.originalModel.F_struc(used_rows_eq,:)=[];
                p.K.f = p.K.f - length(used_rows_eq);
              %  p.originalModel.K.f = p.originalModel.K.f - length(used_rows_eq);
            end
        end
    end
end
p = update_integer_bounds(p);
p = clean_bounds(p);
if size(p.F_struc,1)==0
    p.F_struc = [];
end
if ~isempty(p.bilinears)
    if p.originallyNonlinearConstraints
        % A constraint on z=x*y may now be stored only as bounds on z.
        % Recover factor bounds before constructing the root relaxation.
        p = boundFactor(p,2,3);
        p = boundFactor(p,3,2);
    end
    p = propagate_bounds_from_monomials(p);
end

function p = boundFactor(p,target,divisor)
x = p.bilinears(:,target);
y = p.bilinears(:,divisor);
z = p.bilinears(:,1);
% The extrema of z/y occur at corners when y stays on one side of zero.
use = x~=y & (p.lb(y)>0 | p.ub(y)<0) & isfinite(p.lb(y)) & isfinite(p.ub(y)) ...
    & (isfinite(p.lb(z)) | isfinite(p.ub(z)));
for k = find(use)'
    v = x(k);
    q = [p.lb(z(k)) p.ub(z(k))]./[p.lb(y(k));p.ub(y(k))];
    L = min(q(:));
    U = max(q(:));
    if isfinite(L)
        p.lb(v) = max(p.lb(v),L-eps(L));
    end
    if isfinite(U)
        p.ub(v) = min(p.ub(v),U+eps(U));
    end
end
