function x = bnbGramLinePartition(g,c,A,b,lb,ub,timer,budget)
% Find a low-cost partition into intervals if pair costs are line distances.
% Contiguous classes restrict the candidate search, never the BNB model.
x = [];
n = size(g.pair,1);
[i,j] = find(triu(g.pair,1));
vars = g.pair(sub2ind([n n],i,j));
weights = (2*g.equalValue-1)*full(c(vars));
if any(weights<0), return; end
W = zeros(n);
W(sub2ind([n n],i,j)) = weights;
W = W+W';

% A diameter endpoint gives a coordinate for every vertex.
[diameter,entry] = max(W(:));
anchor = mod(entry-1,n)+1;
coordinates = W(anchor,:)';
distance = abs(bsxfun(@minus,coordinates,coordinates'));
if max(abs(distance(:)-W(:)))>1e-10*(1+diameter)
    return
end
[~,order] = sort(coordinates);
[minimum,maximum] = classSizes(n,g.equalValue,i,j,vars,A,b);
minimum = minimum(order);
maximum = maximum(order);

fixed = lb(vars)==ub(vars);
equal = fixed & lb(vars)==g.equalValue;
different = fixed & ~equal;
same = sparse(i(equal),j(equal),1,n,n);
same = same+same';
conflict = sparse(i(different),j(different),1,n,n);
conflict = conflict+conflict';

% A fixed equal pair prohibits every boundary between its endpoints.
[left,right] = find(triu(same(order,order),1));
changes = accumarray(left,1,[n 1])-accumarray(right,1,[n 1]);
boundary = [true;cumsum(changes)==0];
prefix = zeros(n+1);
prefix(2:end,2:end) = cumsum(cumsum(W(order,order),1),2);
conflicts = zeros(n+1);
conflicts(2:end,2:end) = cumsum(cumsum(conflict(order,order),1),2);
diagonalCost = diag(prefix);
diagonalConflicts = diag(conflicts);
interval = inf(n);
for first = 1:n
    if ~boundary(first), continue; end
    last = (first:n)';
    sizes = last-first+1;
    costs = (diagonalCost(last+1)-prefix(first,last+1)'-prefix(last+1,first)+prefix(first,first))/2;
    forbidden = diagonalConflicts(last+1)-conflicts(first,last+1)'-conflicts(last+1,first)+conflicts(first,first);
    allowed = boundary(last+1) & forbidden==0 & ...
        sizes>=cummax(minimum(first:n)) & sizes<=cummin(maximum(first:n));
    interval(first,last(allowed)) = costs(allowed)';
end

% dp(t+1,k+1) is the cheapest partition of the first t vertices into k classes.
dp = inf(n+1,g.class_cap+1);
previous = zeros(size(dp));
dp(1,1) = 0;
for count = 1:g.class_cap
    if toc(timer)>=budget, return; end
    for last = count:n
        [dp(last+1,count+1),previous(last+1,count+1)] = ...
            min(dp(1:last,count)+interval(1:last,last));
    end
end
[cost,count] = min(dp(end,2:end));
if ~isfinite(cost), return; end
labels = zeros(n,1);
last = n;
for k = count:-1:1
    first = previous(last+1,k+1);
    labels(order(first:last)) = k;
    last = first-1;
end
x = zeros(numel(c),1);
x(vars) = (labels(i)==labels(j))==g.equalValue;
end

function [minimum,maximum] = classSizes(n,equalValue,i,j,vars,A,b)
% A unit row containing every edge incident to one vertex bounds the
% number of other members of that vertex's class.
minimum = ones(n,1);
maximum = n*ones(n,1);
endpoints = zeros(numel(vars),2);
endpoints(vars,:) = [i j];
stars = find(sum(spones(A),2)==n-1);
for row = stars(:)'
    [~,edges,values] = find(A(row,:));
    signValue = values(1);
    constant = full(b(row));
    if abs(signValue)~=1 || any(values~=signValue) || constant~=round(constant)
        continue
    end
    pairs = endpoints(edges,:);
    vertex = pairs(1,1);
    if ~all(any(pairs==vertex,2))
        vertex = pairs(1,2);
        if ~all(any(pairs==vertex,2)), continue; end
    end
    if equalValue==0
        constant = constant+signValue*(n-1);
        signValue = -signValue;
    end
    if signValue==1
        minimum(vertex) = max(minimum(vertex),1-constant);
    else
        maximum(vertex) = min(maximum(vertex),1+constant);
    end
end
end
