function [X,p_lp,infeasibility,asave,bsave,failure,timedOut] = add_one_sdp_cut(p,p_lp,x,i,p_original,starttime)
% Common spectral separator for CUTSDP and BNB. The optional clock enables
% CUTSDP deadlines and restricts its cuts to genuinely violated directions.
X = [];
infeasibility = -inf;
asave = [];
bsave = [];
failure = 0;
timedOut = false;
bounded = nargin >= 6;
if expired()
    timedOut = true;
    return
end
n = p.K.s(i);
F = p.semidefinite{i}.F_struc;
if nnz(x)/max(1,numel(x)) < .1
    X = F*sparse([1;x]);
else
    X = F*[1;x];
end
X = reshape(X,n,n);
X = (X+X')/2;
permutation = [];
if n <= p_lp.options.cutsdp.switchtosparse || p.options.cutsdp.cutlimit == 0
    [V,D] = eig(full(X));
else
    [V,D,permutation,failure] = dmpermblockeig(X,p_lp.options.cutsdp.switchtosparse);
end
if isempty(D)
    if ~failure
        infeasibility = 0;
    end
    return
end
infeasibility = min(diag(D));
if expired()
    timedOut = true;
    return
end
if p.options.cutsdp.cutlimit == 0
    return
end
[eigenvalues,order] = sort(diag(D));
if bounded
    order = order(eigenvalues < -abs(p.options.cutsdp.feastol));
elseif infeasibility <= 1e-6
    % BNB also uses near-feasible supporting planes for candidate screening.
    order = order(eigenvalues <= 1e-5);
else
    return
end
order = order(1:min(numel(order),p.options.cutsdp.cutlimit));
if isempty(order)
    return
end
if ~isempty(permutation)
    [~,inverse] = ismember(1:numel(permutation),permutation);
end
% Sparse projections only shortlist possible duplicates. Keep the original
% coefficient-distance check: hash collisions can never discard a new cut.
columns = (1:size(F,2))';
weights = [sin(sqrt(2)*columns),cos(sqrt(3)*columns)];
pool = sparse(p_lp.F_struc);
if isempty(pool)
    pool = sparse(0,size(F,2));
end
signatures = pool*weights;
rowNorms = full(sum(abs(pool),2));
newF = sparse(0,size(F,2));
for index = order(:)'
    if expired()
        timedOut = true;
        break
    end
    direction = V(:,index);
    if ~isempty(permutation)
        direction = direction(inverse);
    end
    product = direction*direction';
    row = sparse(real(product(:)'*F));
    signature = row*weights;
    radius = 1e-10*(1+rowNorms+full(sum(abs(row))));
    candidates = find(all(abs(bsxfun(@minus,signatures,signature)) <= radius,2));
    duplicate = false;
    for candidate = candidates(:)'
        if full(sum(abs(pool(candidate,:)-row))) <= 1e-12
            duplicate = true;
            break
        end
        if expired()
            timedOut = true;
            break
        end
    end
    if timedOut
        break
    end
    if ~duplicate && (nnz(row(2:end)) || row(1) < 0)
        if isempty(asave) && nnz(row(2:end))
            asave = full(row(2:end))';
            bsave = full(row(1));
        end
        newF = [newF;row]; %#ok<AGROW>
    end
end
if ~isempty(newF)
    newF = unique(newF,'rows');
    p_lp.F_struc = [p_lp.F_struc;newF];
    p_lp.K.l = p_lp.K.l+size(newF,1);
end

    function yes = expired
        yes = bounded && etime(clock,starttime) >= p.options.cutsdp.maxtime;
    end
end
