function [F,feasible] = filter_norm_inf(all_f,all_c_w,all_c_x,all_Q_xw,x,Zmodel,allw,X,Q_xx,VariableType)

if any(Zmodel.lb > Zmodel.ub)
    error('The uncertainty model is weird. Some of the lower bounds on the uncertainty are larger than the upper bounds. In other words, the feasible set for the uncertainty is empty.');
end

feasible = 1;
lower = Zmodel.lb;
upper = Zmodel.ub;

F = [];
allbi = [];
alldi = [];
collectA = [];
collectb = [];
collectE = [];
collectd = [];
collectL = [];
collectU = [];
groups = [];
ci_basis = all_c_w';
if nnz(all_Q_xw)
    bounds = yalmip('getbounds',getvariables(x));
    % In the polynomial fallback some columns are squares.
    [~,types] = yalmip('monomtable');
    squares = types(getvariables(x))==2;
    bounds(squares,1) = max(bounds(squares,1),0);
end

for i = 1:length(all_f)
    cols = length(x)*(i-1)+1:length(x)*i;
    E = 2*all_Q_xw(:,cols);
    bi = all_c_x(cols);
    ci = ci_basis(:,i);
    if ~nnz(E) && ~nnz(ci)
        F = F + (X(i)>=0);
        continue
    end

    % Minimize each coordinate at an original endpoint. Reconstructing
    % endpoints from a center and radius can lose the smaller one entirely.
    active = any(E,2);
    constant = ci;
    constant(active) = 0;
    useUpper = ci<0;
    if any(active)
        E = E(active,:);
        d = ci(active);
        lo = lower(active);
        hi = upper(active);
        % A certified sign fixes the adverse endpoint without introducing
        % another constraint, which may have a much larger coefficient.
        [positive,negative] = coefficientSigns(E,d,bounds);
        known = positive | negative;
        if any(known)
            endpoint = lo;
            endpoint(negative) = hi(negative);
            bi = stableAffineRows(bi,E(known,:)',endpoint(known));
            indices = find(active);
            constant(indices(known)) = d(known);
            useUpper(indices(known)) = negative(known);
            E = E(~known,:);
            d = d(~known);
            lo = lo(~known);
            hi = hi(~known);
        end
    end

    % Combine fixed contributions in one sum. A known-sign term can
    % cancel a much larger constant term from another coordinate.
    point = lower;
    point(useUpper) = upper(useUpper);
    di = linearObjectiveValue(all_f(i),constant,point);

    if ~nnz(E)
        if nnz(Q_xx{i})
            F = F + (x'*Q_xx{i}*x + bi'*x + di >= 0);
        elseif nnz(bi)
            allbi = [allbi;bi'];
            alldi = [alldi;di];
        elseif di < 0
            error('Problem is trivially infeasible');
        end
    elseif size(E,1)==1
        % With a single coordinate the two endpoints suffice.
        base = x'*Q_xx{i}*x + bi'*x + di;
        coefficient = E*x + d;
        for endpoint = [lo hi]
            extremecase = base + endpoint*coefficient;
            if ~isnumeric(extremecase)
                F = F + (extremecase >= 0);
            elseif extremecase < 0
                error('A worst-case computation reveals a trivially infeasible constraint.');
            end
        end
    elseif nnz(Q_xx{i})
        t = sdpvar(size(E,1),1);
        coefficient = E*x + d;
        F = [F,x'*Q_xx{i}*x + bi'*x + di + sum(t) >= 0, ...
            t <= lo.*coefficient,t <= hi.*coefficient];
    else
        % Batch affine rows with one group of endpoint minima per row.
        collectA = [collectA;bi'];
        collectb = [collectb;di];
        groups = [groups;repmat(length(collectb),size(E,1),1)];
        collectE = [collectE;E];
        collectd = [collectd;d];
        collectL = [collectL;lo];
        collectU = [collectU;hi];
    end
end
if ~isempty(allbi)
    F = F + (allbi*x+alldi>=0);
end
if ~isempty(collectA)
    C = sparse(groups,1:length(groups),1,length(collectb),length(groups));
    t = sdpvar(length(groups),1);
    coefficient = collectE*x + collectd;
    F = [F,collectA*x + collectb + C*t >= 0, ...
        t <= collectL.*coefficient,t <= collectU.*coefficient];
end

function [positive,negative] = coefficientSigns(E,d,bounds)
% Only use actual bounds. Sparse products skip absent terms at infinite
% endpoints. Cancellation within roundoff of the dot product is inconclusive.
pos = max(sparse(E),0);
neg = min(sparse(E),0);
L = d + pos*bounds(:,1) + neg*bounds(:,2);
U = d + pos*bounds(:,2) + neg*bounds(:,1);
gamma = (sum(spones(E),2)+3)*eps;
positive = isfinite(L) & L>=gamma.*(abs(d)+pos*abs(bounds(:,1))-neg*abs(bounds(:,2)));
negative = isfinite(U) & -U>=gamma.*(abs(d)+pos*abs(bounds(:,2))-neg*abs(bounds(:,1)));
