function [p_lp,infeasibility,infeasible_socp_cones] = add_socp_cut(p,p_lp,x,infeasibility)
infeasible_socp_cones = zeros(1,length(p.K.q));
if p.solver.lower.constraint.inequalities.secondordercone.linear || ~any(p.K.q)
    return
end

% The arrow matrix for (t,u) has eigenvalues t +/- norm(u) and
% (for n>2) t. All eigenvectors for the repeated eigenvalue give
% the same cut t >= 0. Compute the distinct cuts directly.
top = startofSOCPCone(p.K);
limit = p.options.cutsdp.cutlimit;
cuts = cell(1,numel(p.K.q));
for i = 1:numel(p.K.q)
    n = p.K.q(i);
    F = p.F_struc(top:top+n-1,:);
    top = top+n;
    point = F*[1;x];
    t = point(1);
    u = point(2:end);
    radius = norm(u);
    violation = t-radius;
    infeasibility = min(infeasibility,violation);
    infeasible_socp_cones(i) = violation < p.options.cutsdp.feastol;
    if violation>=0 || limit<1
        continue
    end
    if radius==0
        rows = F(1,:);
    else
        % Scale extreme magnitudes before normalization to keep the
        % separating direction finite and of unit length.
        if isinf(radius) || radius<realmin
            u = u/max(abs(u));
            direction = u/norm(u);
        else
            direction = u/radius;
        end
        support = sparse(direction')*F(2:end,:);
        rows = F(1,:)-support;
        if n>2 && t<0 && limit>=2
            rows = [rows; F(1,:)];
        end
        if t+radius<0 && size(rows,1)<limit
            rows = [rows; F(1,:)+support];
        end
    end
    cuts{i} = rows(any(rows(:,2:end),2) | rows(:,1)<0,:);
end
newF = vertcat(cuts{:});
if ~isempty(newF)
    p_lp.F_struc = [p_lp.F_struc;newF];
    p_lp.K.l = p_lp.K.l + size(newF,1);
end
