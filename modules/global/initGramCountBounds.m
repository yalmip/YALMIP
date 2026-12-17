function gram = initGramCountBounds(gram)
% Bound equal-pair counts using every admitted number of logical classes.
% Class sizes lie in [L,U]. For a fixed class count, a most unequal size
% profile majorizes all other profiles and maximizes convex subset counts.
for block = 1:numel(gram)
    g = gram{block};
    if ~isfield(g,'degree_rows') || any(g.degree_lower > g.degree_upper)
        continue
    end
    n = size(g.pair,1);
    L = max(1,min(g.degree_lower)+1);
    U = min(n,max(g.degree_upper)+1);
    first = ceil(n/U);
    last = min(g.class_cap,floor(n/L));
    if L > U || first > last
        continue
    end
    upper = zeros(1,n+1);
    lower = inf;
    for classes = first:last
        % Balanced sizes minimize the total convex pair count.
        q = floor(n/classes);
        r = mod(n,classes);
        lower = min(lower,r*q*(q+1)/2+(classes-r)*q*(q-1)/2);
        % Fill the largest classes to U, leaving at least L in the others.
        % Greedily packing a subset into these capacities gives a vector
        % majorizing every feasible subset occupancy of the same size.
        extra = n-classes*L;
        population = 0;
        pairs = 0;
        profileUpper = zeros(1,n+1);
        for k = 1:classes
            capacity = L+min(extra,U-L);
            extra = extra-(capacity-L);
            occupancy = 0:capacity;
            profileUpper(1+population+occupancy) = pairs+occupancy.*(occupancy-1)/2;
            pairs = pairs+capacity*(capacity-1)/2;
            population = population+capacity;
        end
        upper = max(upper,profileUpper);
    end
    g.count_upper = upper;
    g.total_count_lower = lower;
    g.class_size_lower = L;
    g.class_size_upper = U;
    g.class_count_range = [first last];
    gram{block} = g;
end
end
