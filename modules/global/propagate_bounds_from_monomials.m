function p = propagate_bounds_from_monomials(p)
LU = [p.lb p.ub];
if ~isempty(p.bilinears)
    x = p.bilinears(:,2);
    y = p.bilinears(:,3);
    z = p.bilinears(:,1);
    x_lb = p.lb(x);
    x_ub = p.ub(x);
    y_lb = p.lb(y);
    y_ub = p.ub(y);
    bounds = [x_lb.*y_lb x_lb.*y_ub x_ub.*y_lb x_ub.*y_ub];
    new_lb = max([p.lb(z) min(bounds,[],2)],[],2);
    new_ub = min([p.ub(z) max(bounds,[],2)],[],2);
    % Avoid updating small bounds (numerical reasons)
    update = find(p.lb(z) < p.ub(z)-1e-4);
    p.lb(z(update)) = new_lb(update);
    p.ub(z(update)) = new_ub(update);
    
    implied_pos = find(p.lb(z)>0 & p.lb(x)>=0 & p.lb(y)<0);
    if ~isempty(implied_pos)
        p.lb(y(implied_pos))=0;
    end
    implied_pos = find(p.lb(z)>0 & p.lb(y)>=0 & p.lb(x)<0);
    if ~isempty(implied_pos)
        p.lb(x(implied_pos))=0;
    end
    
    squares = x == y;
    quadratic_variables = z(squares);
    if any(p.ub(quadratic_variables) < 0)
        % No real square can have a negative upper bound.
        p.feasible = 0;
        return
    end
    p.lb(quadratic_variables) = max(0,p.lb(quadratic_variables));
    from_square = squares & isfinite(p.ub(z));
    if any(from_square)
        base = x(from_square);
        radius = sqrt(p.ub(z(from_square)));
        p.ub(base) = min(p.ub(base),radius);
        p.lb(base) = max(p.lb(base),-radius);
    end
    
    p = update_integer_bounds(p);
    
end

if ~isempty(p.high_monom_model)
    for i = 1:size(p.high_monom_model,1)
        j = p.high_monom_model(i,1);
        % x(j) = x(b)^c
        [a,b,c] = find(p.high_monom_model(i,2:end));
        if length(a) == 1 && c > 0 && c == fix(c)
            if  even(c)
                p.lb(j) = max(0,p.lb(j));
                if p.ub(j) < 0
                    p.feasible = 0;
                    continue
                end
                radius = monomialRootBound(p.ub(j),c,true);
                p.ub(b) = min(p.ub(b),radius);
                p.lb(b) = max(p.lb(b),-radius);
                if p.lb(b) > 0
                    p.lb(j) = max(p.lb(j),p.lb(b)^c);
                    p.lb(b) = max(p.lb(b),monomialRootBound(p.lb(j),c,false));
                elseif p.ub(b) < 0
                    p.ub(b) = min(p.ub(b),-monomialRootBound(p.lb(j),c,false));
                end
            else
                p.ub(b) = min(p.ub(b),monomialRootBound(p.ub(j),c,true));
                p.lb(b) = max(p.lb(b),monomialRootBound(p.lb(j),c,false));
            end
        end
    end
end

if ~isequal(LU,[p.lb p.ub])
    p.changedbounds = 1;
end
