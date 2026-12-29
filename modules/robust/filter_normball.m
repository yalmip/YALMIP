function [F,feasible] = filter_normball(F_xw,Zmodel,x,w,allw,norm_p,ops,VariableType)

% Creates robustified version of the uncertain set of linear inequalities
% s.t A(w)*x <= b(w) for all norm(w,p)<r

feasible = 1;
if length(F_xw) == 0
    F = [];
    return
end
% A singleton contributes its center only. Constructing a support norm
% here could turn a linear problem into a cone problem with a zero weight.
if strcmp(norm_p,'2-norm') && Zmodel.r==0
    F = replace(F_xw,w,Zmodel.center,0);
    return
elseif strcmp(norm_p,'inf-norm') && all(Zmodel.lb==Zmodel.ub)
    F = replace(F_xw,w,Zmodel.lb,0);
    return
end

X = sdpvar(F_xw);

% Some pre-calc. Consider uncertainties not in this class as decision
% variables (i.e. other than the ones we are robustifying)
vars = [getvariables(x) depends(X) getvariables(allw)];
vars = setdiff(vars,getvariables(w));
x = recover(vars);

% Trying to cope with cases as x+norm(w,1)+norm(w,2)<1, s.t norm(w,2)<1
% In test_robust_5
%extended_in_w = intersect(VariableType.w_variables,yalmip('extvariables'));
%extended_in_F = intersect(vars,yalmip('extvariables'));
if ~(strcmp(ops.robust.auxreduce,'none') | strcmp(ops.robust.auxreduce,'affine'))
    if ~isempty(intersect(vars,intersect(VariableType.w_variables,yalmip('extvariables'))))
        F = F_xw;
        return
    end
end

if ops.verbose
    disp([' - Eliminating uncertainty using explicit maximization of ' norm_p])
end

if is(X,'linear')
    % With numeric uncertainty coefficients the support function of
    % every row can be evaluated directly on the sparse basis.
    if strcmp(norm_p,'inf-norm') && any(Zmodel.lb>Zmodel.ub)
        error('The uncertainty box is empty.');
    end
    vars = getvariables(X);
    [isw,loc] = ismember(vars,getvariables(w));
    if ~any(isw)
        F = F_xw;
        return
    end
    B = getbase(X);
    C = B(:,1+find(isw));
    idx = loc(isw);
    switch norm_p
        case 'inf-norm'
            endpoints = [Zmodel.ub(idx(:));Zmodel.lb(idx(:))];
            offset = stableAffineRows(B(:,1),[min(C,0) max(C,0)],endpoints);
        case {'1-norm','2-norm'}
            scale = full(max(abs(C),[],2));
            factor = 1;
            if strcmp(norm_p,'2-norm')
                % Scale each nonzero row before squaring to avoid overflow
                % and underflow even for highly disparate coefficients.
                [row,~,a] = find(C);
                a = a(:)./scale(row(:));
                factor = sqrt(accumarray(row(:),a.^2,[size(C,1) 1]));
            end
            center = Zmodel.center(idx(:));
            if any(center)
                % Keep the radius as a separate factor. At the boundary
                % the translation and support products can cancel exactly,
                % including their rounding errors.
                magnitude = scale.*factor;
                radius = Zmodel.r;
                if any(isinf(magnitude))
                    % The norm alone may overflow even for finite support.
                    magnitude = (radius*scale).*factor;
                    radius = 1;
                end
                offset = stableAffineRows(B(:,1),[C -sparse(magnitude)],[center(:);radius]);
            else
                offset = B(:,1) - (Zmodel.r*scale).*factor;
            end
        otherwise
            error('The detected norm-ball has not been implemented yet')
    end
    A = B(:,1+find(~isw));
    keep = any(A,2);
    if any(offset(~keep)<0)
        error('Problem is trivially infeasible');
    end
    if any(keep)
        F = (A(keep,:)*recover(vars(~isw)) + offset(keep) >= 0);
    else
        F = [];
    end
    return
end

[Qs,cs,fs,z,nonquadratic] = vecquaddecomp(X,[x;w]);
if nonquadratic
    if ~strcmp(norm_p,'inf-norm')
        % Leave unsupported polynomials for the next filter.
        F = F_xw;
        return
    end
    % Higher powers of x can still multiply an affine function of w.
    % Use their monomials as the variables in the same box calculation.
    F = [];
    for i = 1:length(X)
        [c,~] = coefficients(X(i),w,[1;w]);
        B = getbase(c);
        y = recover(getvariables(c));
        Q = sparse(length(y),length(y));
        Fi = filter_norm_inf(B(1,1),B(2:end,1)',B(1,2:end)', ...
            B(2:end,2:end)/2,y,Zmodel,allw,X(i),{Q},VariableType);
        F = F + Fi;
    end
    return
end

% Stack the linear and cross terms once, preserving the row order of X.
wind = ismember(getvariables(z),getvariables(w));
xind = ~wind;
C = [cs{:}];
all_c_w = C(wind,:)';
all_c_x = reshape(C(xind,:),[],1);
all_f = vertcat(fs{:});
Q_xx = cell(size(Qs));
Q_wx = cell(size(Qs));
for i = 1:numel(Qs)
    Q_xx{i} = Qs{i}(xind,xind);
    Q_wx{i} = Qs{i}(wind,xind);
end
all_Q_xw = [Q_wx{:}];
switch norm_p
    case '1-norm'
        [F,feasible] = filter_norm_1(all_f,all_c_w,all_c_x,all_Q_xw,x,Zmodel,allw,X,Q_xx,VariableType);
    case '2-norm'
        [F,feasible] = filter_norm_2(all_f,all_c_w,all_c_x,all_Q_xw,x,Zmodel,allw,X,Q_xx,VariableType);
    case 'inf-norm'
        [F,feasible] = filter_norm_inf(all_f,all_c_w,all_c_x,all_Q_xw,x,Zmodel,allw,X,Q_xx,VariableType);
    otherwise
        error('The detected norm-ball has not been implemented yet')
end
