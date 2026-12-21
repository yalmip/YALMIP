function [cost,x] = bnbGramUpper(method,p,node,relaxation,upper,lower,budget)
% Construct an incumbent for a binary partition SDP. All trial fixings are
% private to the heuristic. Failure says nothing about node feasibility.
cost = inf;
x = [];
timer = tic;
if isempty(p) || node.depth ~= 0 || ~(budget > 0) || ...
        numel(p.K.s) ~= 1 || p.K.s < 3 || p.K.s > 80 || ...
        nnz(p.Q) || ~isempty(p.evalMap) || any(p.variabletype) || ...
        any(p.K.c) || any(p.K.q) || any(p.K.r) || any(p.K.e) || any(p.K.p) || ...
        ~isequal(p.K.m,0) || ~isempty(p.K.sos.type) || ~isempty(p.semicont_variables) || ...
        (~isempty(p.K.rank) && (numel(p.K.rank) ~= 1 || p.K.rank < p.K.s))
    return
end
n = p.K.s;
nv = numel(p.c);
tol = p.options.bnb.feastol;
if nv ~= n*(n-1)/2 || ~all(p.isbinary) || ~all(ismember(1:nv,p.integral_variables)) || ...
        ~isfinite(tol) || tol <= 0 || numel(relaxation) ~= nv || ...
        ~isreal(relaxation) || any(~isfinite(relaxation(:))) || ...
        any(~isfinite(p.c)) || numel(node.c) ~= nv
    return
end
if isfinite(upper) && isfinite(lower) && ...
        abs(upper-lower) <= p.options.bnb.gaptol*(1e-3+abs(upper)+abs(lower))
    return
end
if strcmp(method,'grambacktrack')
    if n < 20 || n > 40, return; end
elseif ~strcmp(method,'gramline')
    return
end
g = completeGram(p,n,nv);
if isempty(g), return; end
lb = ceil(max([zeros(nv,1) p.lb(:) node.lb(:)],[],2));
ub = floor(min([ones(nv,1) p.ub(:) node.ub(:)],[],2));
if any(lb>ub) || any(~isfinite([lb;ub])) || toc(timer)>=budget
    return
end

% Express all linear rows as b+A*x >= 0, including both sides of equalities.
linear = p.F_struc(1:p.K.f+p.K.l,:);
if p.K.f
    linear = [linear;-linear(1:p.K.f,:)];
end
b = linear(:,1);
A = linear(:,2:end);
if strcmp(method,'gramline')
    candidate = bnbGramLinePartition(g,p.c,A,b,lb,ub,timer,budget);
    if isempty(candidate) || ~validCandidate(candidate), return; end
else
    % Backtracking only returns a candidate accepted by validCandidate.
    candidate = bnbGramBacktrack(g,relaxation(:),A,b,lb,ub,p.options.bnb,timer,budget,@validCandidate);
end
if ~isempty(candidate)
    cost = computecost(p.f,p.c,p.Q,candidate,p);
    x = candidate;
end

    function ok = validCandidate(y)
        % Always check both the input model and the current node. In
        % particular, a partition alone does not certify PSD after rounding.
        value = computecost(p.f,p.c,p.Q,y,p);
        ok = isfinite(value) && value < upper && all(y==0 | y==1) && ...
            all(isfinite(p.F_struc*[1;y])) && all(isfinite(node.F_struc*[1;y])) && ...
            checkfeasiblefast(p,y,tol) && checkfeasiblefast(node,y,tol);
    end
end

function g = completeGram(p,n,nv)
% Recognize one distinct binary per unordered pair in a single sparse scan.
% The ordinary triangle separator also allows incomplete pair maps.
g = [];
first = startofSDPCone(p.K);
block = p.F_struc(first:first+n*n-1,:);
diagonal = (1:n+1:n*n)';
off = true(n*n,1);
off(diagonal) = false;
constant = full(block(:,1));
d = constant(1);
base = constant(2);
if ~isreal(block) || any(~isfinite(constant)) || ...
        any(constant(diagonal)~=d) || any(constant(off)~=base)
    return
end
[rows,variables,values] = find(block(:,2:end));
if numel(values)~=2*nv || any(~isfinite(values)) || any(values~=values(1)) || ...
        ~isequal(accumarray(rows,1,[n*n 1]),double(off))
    return
end
pair = zeros(n);
pair(rows) = variables;
if ~isequal(pair,pair') || ~isequal(sort(pair(triu(true(n),1))),(1:nv)')
    return
end
coefficient = values(1);
equalValue = double(abs(base+coefficient-d)<abs(base-d));
trial = struct('pair',pair,'equalValue',equalValue,'diagonal',d, ...
    'otherEntry',base+(1-equalValue)*coefficient,'exactPattern',true);
trial = certifyGramClasses(trial,base+equalValue*coefficient);
if trial.class_certificate
    g = trial;
end
end
