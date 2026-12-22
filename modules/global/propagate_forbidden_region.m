function p = propagate_forbidden_region(p)

if ~isempty(p)
    for i = 1:length(p.evalMap)
        gap = p.evalMap{i}.properties.forbidden;
        if ~isempty(gap)
            % The forbidden interval is open, e.g. acsc is defined at +/-1.
            for spliton = p.evalMap{i}.variableIndex(:)'
                if p.ub(spliton) > gap(1) && p.ub(spliton) < gap(2)
                    p.ub(spliton) = gap(1);
                elseif p.lb(spliton) > gap(1) && p.lb(spliton) < gap(2)
                    p.lb(spliton) = gap(2);
                end
            end
        end
    end
end
