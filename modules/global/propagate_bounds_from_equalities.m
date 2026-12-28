function p = propagate_bounds_from_equalities(p)

if p.K.f == 0
    return
end

try
    if ~any(abs(p.ub(p.branch_variables)-p.lb(p.branch_variables))>p.options.bmibnb.vartol)
        return
    end
catch
end

LU = [p.lb p.ub];

p_F_struc = p.F_struc;
usedVariables = find(any(p.F_struc(:,2:end)));
if all(isinf(p.lb(usedVariables))) && all(isinf(p.ub(usedVariables))) && ...
        ~any(p.variabletype(usedVariables)==1)
    return
end

if p.K.f >0
    interestingRows = find(p_F_struc(1:p.K.f,1));    
    if ~isempty(interestingRows)
        S = p_F_struc(interestingRows,:);
        S(:,1)=0;
        S = sum(S|S,2) - abs(sum(S,2));
        interestingRows = interestingRows(find(S==0));
        for j = interestingRows(:)'
            thisrow = p_F_struc(j,:);
            if thisrow(1)<0
                thisrow = -thisrow;
            end
            [row,col,val] = find(thisrow);
            if length(row) == 1 && col(1) && abs(val)>1e-8
                p.feasible = 0;
                return
            end
            % Find bounds from sum(xi) = 1, xi>0
            if all(val(2:end) < 0)
                usedVars = col(2:end)-1;
                if all(p.lb(usedVars)>=0)
                    p.ub(usedVars) = min( p.ub(usedVars) , val(1)./abs(val(2:end)'));
                end
            end
        end
    end
    
    A = p.F_struc(1:p.K.f,2:end);
    AT = A';
    terms = full(sum(spones(A),2));
    % A row can fix a product after the linear terms have been fixed.
    % Keep those terms in the activity bounds. Folding them into a single
    % rounded constant can change the product even by an entire unit.
    products = find(p.variabletype(:) == 1);
    rows = terms > 1;
    if ~isempty(products)
        free = p.lb ~= p.ub | p.variabletype(:) ~= 0;
        singleton = sum(spones(A(:,free)),2) == 1;
        products = products(any(A(singleton,products),1));
        rows = rows | any(A(:,products),2);
    end
    for j = find(rows)'
        % Simple x == y
        done = 0;
        b = full(p_F_struc(j,1));
        if b==0 && terms(j)==2
            [row,col,val] = find(p_F_struc(j,:));
            if length(row) == 2
                if val(1) == -val(2)
                    p.lb(col(1)-1) = max(p.lb(col(1)-1),p.lb(col(2)-1));
                    p.lb(col(2)-1) = max(p.lb(col(1)-1),p.lb(col(2)-1));
                    p.ub(col(1)-1) = min(p.ub(col(1)-1),p.ub(col(2)-1));
                    p.ub(col(2)-1) = min(p.ub(col(1)-1),p.ub(col(2)-1));
                    done = 1;
                elseif val(1) == val(2)
                    p.lb(col(1)-1) = max(p.lb(col(1)-1),-p.ub(col(2)-1));
                    p.lb(col(2)-1) = max(-p.ub(col(1)-1),p.lb(col(2)-1));
                    p.ub(col(1)-1) = min(p.ub(col(1)-1),-p.lb(col(2)-1));
                    p.ub(col(2)-1) = min(-p.lb(col(1)-1),p.ub(col(2)-1));
                    done = 1;
                end
            end
        end
        if ~done
            [idx,~,a] = find(AT(:,j));
            lb = p.lb(idx);
            ub = p.ub(idx);
            if terms(j)==1 || ~all(isinf(lb) & isinf(ub))
                [lo,hi] = rowActivityBounds(a,-b,lb,ub);
                left = lo./a;
                right = hi./a;
                p.lb(idx) = max(lb,min(left,right));
                p.ub(idx) = min(ub,max(left,right));
            end
        end
    end
    for z = products(:)'
        if (p.lb(z) <= 0 && p.ub(z) >= 0) || p.lb(z) > p.ub(z)
            continue
        end
        % A nonzero product and one known factor sign determine both
        % signs. Divide the magnitude interval by the opposite factor.
        xy = find(p.monomtable(z,:));
        signs = double(p.lb(xy)>=0) - double(p.ub(xy)<=0);
        known = find(signs,1);
        if isempty(known)
            continue
        end
        signs(3-known) = sign(p.lb(z))*signs(known);
        endpoints = [p.lb(xy).*signs p.ub(xy).*signs];
        lo = max(0,min(endpoints,[],2));
        hi = max(endpoints,[],2);
        if any(hi<=0)
            p.feasible = 0;
            return
        end
        magnitude = abs([p.lb(z) p.ub(z)]);
        L = min(realmax,min(magnitude)./flipud(hi));
        U = inf(2,1);
        denominator = flipud(lo);
        finite = denominator>0;
        U(finite) = max(magnitude)./denominator(finite);
        L = max(0,L-eps(L));
        finite = isfinite(U);
        U(finite) = U(finite)+eps(U(finite));
        endpoints = [L.*signs U.*signs];
        p.lb(xy) = max(p.lb(xy),min(endpoints,[],2));
        p.ub(xy) = min(p.ub(xy),max(endpoints,[],2));
    end
end
% Repair small inversions only. A narrow feasible interval can still
% have a large effect in another row with a large coefficient.
p = widenSmashedBox(p);
p = update_integer_bounds(p);

if ~isequal(LU,[p.lb p.ub])
    p.changedbounds = 1;
end

if any(p.lb > p.ub)
    p.feasible = 0;
end






























