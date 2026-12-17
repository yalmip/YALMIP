function [seed,stats] = findSchurIncumbent(original,budget)
% Bounded primal heuristic for scalar Schur epigraphs with binary core updates.
% Approximate rank-one factors only rank moves. Exact original data validates
% every accepted candidate, so this routine makes no reduction or bound claim.
timer = tic; seed = [];
stats = struct('recognized',false,'seconds',0,'candidates',0,'additions',0, ...
    'swaps',0,'objective',inf,'reason','unsupported structure');
p = original;
if nnz(p.Q) || any(p.variabletype) || ~isempty(p.evalMap) || ...
        ~isempty(p.semicont_variables) || ~isreal(p.F_struc) || ~isreal(p.c) || ...
        any(p.K.q) || any(p.K.e) || numel(p.K.s)~=1 || p.K.s<2
    finish(); return
end
p.nonlinear = []; nvar = numel(p.c);
p.isbinary = ismember(1:nvar,p.binary_variables);
p.isinteger = ismember(1:nvar,p.integer_variables);
[p,negated] = detect_negated_binary(p);
discrete = union(p.integer_variables,p.binary_variables);
continuous = setdiff(1:nvar,discrete);
if numel(continuous)~=1 || any(p.lb(discrete)<0 | p.ub(discrete)>1) || ...
        any(~isfinite(p.lb(discrete)) | ~isfinite(p.ub(discrete)))
    finish(); return
end
tvar = continuous; n = p.K.s;
top = startofSDPCone(p.K); F = p.F_struc(top:top+n*n-1,:);
[position,~,gamma] = find(F(:,1+tvar));
if numel(position)~=1 || p.c(tvar)*gamma<=0
    finish(); return
end
[corner,j] = ind2sub([n n],position);
if corner~=j, finish(); return; end
core = setdiff(1:n,corner);
border = unique([sub2ind([n n],core,corner*ones(size(core))), ...
    sub2ind([n n],corner*ones(size(core)),core),position]);
if nnz(F(border,1+discrete)), finish(); return; end
A = zeros(n-1,numel(discrete));
for k = 1:numel(discrete)
    if toc(timer)>=budget, stats.reason='recognition budget'; finish(); return; end
    M = full(reshape(F(:,1+discrete(k)),n,n)); M = (M+M')/2;
    M = M(core,core); [pivot,i] = max(diag(M));
    if pivot<=0 || ~isfinite(pivot), finish(); return; end
    a = M(:,i)/sqrt(pivot);
    if norm(M-a*a',inf)>1e-4*max(1,norm(M,inf)), finish(); return; end
    A(:,k) = a;
end
stats.recognized = true;
x = zeros(nvar,1); x(discrete) = ceil(p.lb(discrete));
[x,cost,R,u,ok] = complete(x,true);
if ~ok, stats.reason='no feasible starting support'; finish(); return; end
stats.reason = 'validated initial support';
% Add improving choices, checking the full model after each proposal.
while toc(timer)<budget
    scores = moveScores(R,u);
    scores(x(discrete)>=p.ub(discrete)) = inf;
    [~,order] = sort(scores); improved = false;
    for k = order(:)'
        if toc(timer)>=budget || ~isfinite(scores(k)) || scores(k)>=-1e-9, break; end
        trial = x; trial(discrete(k)) = 1;
        [candidate,newcost,newR,newu,ok] = complete(trial,true);
        if ok && newcost<cost-1e-8*(1+abs(cost))
            x=candidate; cost=newcost; R=newR; u=newu; improved=true;
            stats.additions=stats.additions+1; break
        end
    end
    if ~improved, break; end
end
% Bounded one-for-one exchanges preserve cardinality when it is active.
for iteration = 1:4
    if toc(timer)>=budget, break; end
    proposals = zeros(0,3);
    for drop = find(x(discrete)>p.lb(discrete))'
        if toc(timer)>=budget, break; end
        trial = x; trial(discrete(drop))=0;
        [~,basecost,baseR,baseu,ok] = complete(trial,false);
        if ~ok, continue; end
        scores = moveScores(baseR,baseu);
        scores(x(discrete)>0)=inf;
        [scores,order] = sort(scores);
        for k = 1:min(4,numel(order))
            if isfinite(scores(k)) && basecost+scores(k)<cost
                proposals(end+1,:) = [basecost+scores(k),drop,order(k)]; %#ok<AGROW>
            end
        end
    end
    if isempty(proposals), break; end
    proposals=sortrows(proposals,1); improved=false;
    for k=1:size(proposals,1)
        if toc(timer)>=budget, break; end
        trial=x; trial(discrete(proposals(k,2)))=0; trial(discrete(proposals(k,3)))=1;
        [candidate,newcost,newR,newu,ok]=complete(trial,true);
        if ok && newcost<cost-1e-8*(1+abs(cost))
            x=candidate; cost=newcost; R=newR; u=newu; improved=true;
            stats.swaps=stats.swaps+1; break
        end
    end
    if ~improved, break; end
end
x(negated)=-x(negated);
if checkfeasiblefast(original,x,1e-5)
    seed=x; stats.objective=original.f+original.c'*x;
    stats.reason='validated original-model incumbent';
else
    stats.reason='final original-model validation failed';
end
finish();

    function scores=moveScores(factor,solution)
        solved=factor\(factor'\A);
        improvement=(A'*solution).^2./(1+sum(A.*solved,1)');
        scores=p.c(discrete)-(p.c(tvar)/gamma)*improvement;
    end

    function [trial,value,factor,solution,ok]=complete(trial,validate)
        stats.candidates=stats.candidates+1;
        value=inf; factor=[]; solution=[]; ok=false;
        X=reshape(F*[1;trial],n,n); X=(X+X')/2;
        [factor,flag]=chol(full(X(core,core)));
        if flag, return; end
        r=full(X(core,corner)); solution=factor\(factor'\r);
        constant=X(corner,corner)-gamma*trial(tvar);
        required=(r'*solution-constant)/gamma;
        allowance=1e-8*(1+abs(required));
        if gamma>0, trial(tvar)=max(p.lb(tvar),required+allowance);
        else, trial(tvar)=min(p.ub(tvar),required-allowance); end
        if any(~isfinite(trial)) || any(trial<p.lb) || any(trial>p.ub), return; end
        if validate && ~checkfeasiblefast(p,trial,1e-5), return; end
        value=p.f+p.c'*trial; ok=isfinite(value);
    end

    function finish
        stats.seconds=toc(timer);
    end
end
