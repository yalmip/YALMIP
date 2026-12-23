function [F,feasible] = filter_norm_inf(all_f,all_c_w,all_c_x,all_Q_xw,x,Zmodel,allw,X,Q_xx,VariableType)

if any(Zmodel.lb > Zmodel.ub)
    error('The uncertainty model is weird. Some of the lower bounds on the uncertainty are larger than the upper bounds. In other words, the feasible set for the uncertainty is empty.');    
end

feasible = 1;
lower = Zmodel.lb;
upper = Zmodel.ub;
T = diag(sparse((upper-lower)))/2;
e = (upper+lower)/2;

F = ([]);

% To speed up the construction, compute the ci vectors for all constraints
% in one call ci_basis = [c1 c2 ...]
ci_basis = all_c_w';

collectA = [];
collectb = [];
collectE = [];
collectd = [];
groups = [];
           
allbi = [];
alldi = [];
for i = 1:length(all_f)
    Bi = 2*all_Q_xw(:,length(x)*(i-1)+1:length(x)*i)';
    bi = all_c_x(length(x)*(i-1)+1:length(x)*i);
    
    if (nnz(ci_basis(:,i))==0) & nnz(Bi)==0
        % This constraint row is constant
        F = F + (X(i)>=0);
    else
        ci = ci_basis(:,i);

        di = all_f(i);
        if nnz(Bi) == 0
            if nnz(bi)==0 & nnz(Q_xx{i})==0
                % Basically constant + w > 0
                if  (di+e'*ci) - norm(T*ci,1) < 0
                    error('Problem is trivially infeasible');
                    feasible = 0;
                    return
                end
            elseif nnz(Q_xx{i})==0
                allbi = [allbi;bi'];
                alldi = [alldi;(di+e'*ci)-norm(T*ci,1) ];    
               % F = F + (bi'*x + (di+e'*ci) - norm(T*ci,1) > 0);
            else                           
                F = F + (x'*Q_xx{i}*x+bi'*x + (di+e'*ci) - norm(T*ci,1) >= 0);                
            end
        else
            % (bi' + (Bi*w)')*x + (ci'*w + di)
            % (bi' + (Bi*(e+Tw))')*x + (ci'*(e+Tw) + di). |w|<1
            % (bi'+e'*Bi')*x + (di+e'*ci) +(ci'T+x'*Bi*T')*w
            active = any(Bi,1);
            a = bi'+e'*Bi';
            b = di+e'*ci - norm(T(~active,:)*ci,1);
            E = T(active,:)*Bi';
            d = T(active,:)*ci;
            if nnz(active)>1 && nnz(Q_xx{i})==0
                % Batch the affine rows, with one group of absolute values
                % per robust inequality.
                collectA = [collectA;sparse(a)];
                collectb = [collectb;b];
                groups = [groups;repmat(length(collectb),nnz(active),1)];
                collectE = [collectE;E];
                collectd = [collectd;d];
            elseif nnz(active)>1
                % Every coordinate of a box can be adverse simultaneously.
                % The quadratic term does not change the support function.
                t = sdpvar(nnz(active),1);
                F = F + (x'*Q_xx{i}*x + a*x + b >= sum(t)) + (-t<=E*x+d<=t);
            else
                % With a single coordinate the two endpoints suffice.
                base = x'*Q_xx{i}*x + a*x + b;
                shift = E*x + d;
                for direction = [-1 1]
                    extremecase = base + direction*shift;
                    if ~isnumeric(extremecase)
                        F = F + (extremecase >= 0);
                    elseif extremecase < 0
                        error('A worst-case computation reveals a trivially infeasible constraint.');
                    end
                end
            end
        end
    end
end
if ~isempty(allbi)
    F = F+[allbi*x+alldi>=0];
end
if ~isempty(collectA)
    collectC = sparse(groups,1:length(groups),-1,length(collectb),length(groups));
    % Only use actual bounds to certify the sign of E*x+d. In particular,
    % a finite lower bound can suffice even with no upper bound. Sparse
    % products skip absent terms at infinite endpoints.
    bounds = yalmip('getbounds',getvariables(x));
    pos = max(sparse(collectE),0);
    neg = min(sparse(collectE),0);
    L = collectd + pos*bounds(:,1) + neg*bounds(:,2);
    U = collectd + pos*bounds(:,2) + neg*bounds(:,1);
    % A cancellation within the roundoff of the dot product is inconclusive.
    gamma = (sum(spones(collectE),2)+3)*eps;
    if all(isfinite(L) & L>=0) && all(L>=gamma.*(abs(collectd)+pos*abs(bounds(:,1))-neg*abs(bounds(:,2))))
        F = F + ((collectA+collectC*collectE)*x + (collectb+collectC*collectd) >= 0);
    elseif all(isfinite(U) & U<=0) && all(-U>=gamma.*(abs(collectd)+pos*abs(bounds(:,2))-neg*abs(bounds(:,1))))
        F = F + ((collectA-collectC*collectE)*x + (collectb-collectC*collectd) >= 0);
    else
        t = sdpvar(size(collectC,2),1);
        %  F = F + (collectA*x + collectb+collectC*t >= 0);
        %  F = F + (-t <= collectE*x + collectd <= t);
        F = F + ([-collectA -collectC;collectE -speye(length(t));-collectE -speye(length(t))]*[x;t] + [-collectb;collectd;-collectd] <= 0);
    end
end
