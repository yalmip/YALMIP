function [candidate,info] = findDesignIncumbent(p,budget)
% Search for a feasible design in private cumulative coordinates.
% Exact column differences preserve the complete input model. Decode and
% check the candidate in the caller's coordinates before returning it.
candidate = [];
info = struct('recognized',false,'groups',0,'seconds',0,'objective',inf, ...
    'reason','unsupported');
timer = tic;
if ~isscalar(budget) || ~isfinite(budget) || budget<0.5 || ...
        numel(p.K.s)~=1 || p.K.s(1)<1 || p.K.s(1)>48 || p.K.f || ...
        numel(p.binary_variables)<4 || numel(p.binary_variables)>256 || ...
        nnz(p.F_struc)>2e5 || ~isreal(p.F_struc) || ~isreal(p.c)
    return
end
q = p;
q.rowtype = zeros(1,p.K.f+p.K.l);
[q,groups] = reencodeOneHotLevelGroups(q,p.binary_variables);
info.groups = numel(groups);
if numel(groups)<16 || numel(groups)>64 || budget-toc(timer)<0.5
    info.seconds = toc(timer);
    return
end
info.recognized = true;
info.reason = 'no feasible design candidate';
q.oneHotLevelGroups = groups;
q.options.bnb.feastol = abs(p.options.cutsdp.feastol);
q.options.bnb.inttol = q.options.bnb.feastol;
[point,~] = bnbMatrixDesignPeelRoot(q,[],inf);
if ~isempty(point)
    for g = 1:numel(groups)
        members = groups{g};
        thresholds = point(members);
        point(members) = thresholds-[thresholds(2:end);0];
    end
    discrete = union(p.binary_variables,p.integer_variables);
    if all(abs(point(discrete)-round(point(discrete)))<=q.options.bnb.inttol) && ...
            checkfeasiblefast(p,point,q.options.bnb.feastol)
        cost = p.f+p.c'*point+point'*p.Q*point;
        if isfinite(cost)
            candidate = point;
            info.objective = cost;
            info.reason = 'checked original-coordinate incumbent';
        end
    end
end
info.seconds = toc(timer);
end
