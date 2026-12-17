function [candidate,info] = findMatrixIncumbent(p,budget)
% Try supported matrix primal searches within one shared time allowance.
timer = tic;
[candidate,info] = findSchurIncumbent(p,budget);
info.method = 'schur';
remaining = budget-toc(timer);
if isempty(candidate) && ~info.recognized && remaining>=0.5
    [design,designInfo] = findDesignIncumbent(p,min(1,remaining));
    if designInfo.recognized || ~isempty(design)
        candidate = design;
        info = designInfo;
        info.method = 'design_peeling';
    end
end
info.seconds = toc(timer);
end
