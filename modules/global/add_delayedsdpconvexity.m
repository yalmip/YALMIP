function p = add_delayedsdpconvexity(p,spliton)

if nargin == 1
    for i = p.linears
        p = checkSingle(p,i);    
    end
else
    p = checkSingle(p,spliton);
end

function p = checkSingle(p,spliton)
if isempty(p.hiddendelayedconvex.variable)
    return
end
% Several principal minors can involve the same squared variable.
% Activate each implied cone once on the current branch.
for loc = find(spliton == p.hiddendelayedconvex.variable(1,:))
    if p.ub(spliton) <= p.hiddendelayedconvex.variable(3,loc)
        p.delayedconvex = mergeNumericalModels(p.delayedconvex,p.hiddendelayedconvex.modeldown{loc});
        p.hiddendelayedconvex.variable(3,loc) = nan;
    end
    if p.lb(spliton) >= p.hiddendelayedconvex.variable(2,loc)
        p.delayedconvex = mergeNumericalModels(p.delayedconvex,p.hiddendelayedconvex.modelup{loc});
        p.hiddendelayedconvex.variable(2,loc) = nan;
    end
    if all(isnan(p.hiddendelayedconvex.variable(2:3,loc)))
        p.hiddendelayedconvex.variable(1,loc) = 0;
    end
end
