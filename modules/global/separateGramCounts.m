function [cuts,maxViolation] = separateGramCounts(gram,x,nvars)
% Capacity-aware upper pair counts, and total lower/upper pair bounds.
% An empty point requests only the initial, unconditional total bounds.
cuts = sparse(0,nvars+1);
maxViolation = 0;
for block = 1:numel(gram)
    g = gram{block};
    if ~isfield(g,'count_upper')
        continue
    end
    n = size(g.pair,1);
    edges = n*(n-1)/2;
    if isempty(x)
        if g.total_count_lower > 0
            cuts = [cuts;countRow(g,1:n,g.total_count_lower,nvars,1)]; %#ok<AGROW>
        end
        if g.count_upper(n+1) < edges
            cuts = [cuts;countRow(g,1:n,g.count_upper(n+1),nvars,-1)]; %#ok<AGROW>
        end
        continue
    end
    weight = zeros(n);
    valid = g.pair > 0;
    weight(valid) = x(g.pair(valid));
    if g.equalValue == 0
        weight(valid) = 1-weight(valid);
    end
    total = sum(sum(triu(weight,1)));
    lowerViolation = g.total_count_lower-total;
    maxViolation = max(maxViolation,lowerViolation);
    if lowerViolation > 1e-6
        cuts = [cuts;countRow(g,1:n,g.total_count_lower,nvars,1)]; %#ok<AGROW>
    end
    % Search a bounded number of dense subsets near class-capacity breaks.
    sizes = unique([min(n,g.class_size_upper+1), ...
        min(n,2*g.class_size_upper+1),n]);
    [~,seeds] = sort(sum(weight,2),'descend');
    blockCuts = sparse(0,nvars+1);
    violations = [];
    for r = sizes
        rhs = g.count_upper(r+1);
        if rhs >= r*(r-1)/2
            continue
        end
        if r == n
            candidates = 1:n;
        else
            candidates = zeros(0,r);
            for seed = seeds(1:min(12,n))'
                selected = seed;
                available = true(1,n);
                available(seed) = false;
                while numel(selected) < r
                    choices = find(available);
                    [~,best] = max(sum(weight(selected,choices),1));
                    selected(end+1) = choices(best); %#ok<AGROW>
                    available(choices(best)) = false;
                end
                candidates(end+1,:) = sort(selected); %#ok<AGROW>
            end
            candidates = unique(candidates,'rows');
        end
        for k = 1:size(candidates,1)
            selected = candidates(k,:);
            violation = sum(sum(triu(weight(selected,selected),1)))-rhs;
            maxViolation = max(maxViolation,violation);
            if violation > 1e-6
                blockCuts = [blockCuts;countRow(g,selected,rhs,nvars,-1)]; %#ok<AGROW>
                violations(end+1,1) = violation; %#ok<AGROW>
            end
        end
    end
    [~,order] = sort(violations,'descend');
    cuts = [cuts;blockCuts(order(1:min(20,numel(order))),:)]; %#ok<AGROW>
end
end

function row = countRow(g,selected,rhs,nvars,sense)
variables = nonzeros(triu(g.pair(selected,selected),1));
onesHere = ones(numel(variables),1);
row = sparse(onesHere,1+variables, ...
    sense*(2*g.equalValue-1)*onesHere,1,nvars+1);
row(1) = sense*((1-g.equalValue)*numel(variables)-rhs);
end
