function ok = outsideForbiddenRegions(p,z)
% Evaluators can return the real part of a complex value outside the
% operator's domain. Check its argument before accepting an incumbent.
ok = true;
for i = 1:length(p.evalMap)
    if ~isfield(p.evalMap{i},'properties') || ~isfield(p.evalMap{i}.properties,'forbidden')
        continue
    end
    gap = p.evalMap{i}.properties.forbidden;
    if ~isempty(gap)
        x = z(p.evalMap{i}.variableIndex);
        if any(x > gap(1) & x < gap(2))
            ok = false;
            return
        end
    end
end
