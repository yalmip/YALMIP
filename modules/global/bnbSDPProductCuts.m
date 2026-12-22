function cuts = bnbSDPProductCuts(p)
% For each three-index principal submatrix, PSD implies 1'*X*1 >= 0.
% If three active binary terms would make this negative, at most two can
% be selected. Hence at most one distinct pair product can be active.
nvar = numel(p.c);
cuts = sparse(0,nvar+1);
if isempty(p.binaryProduct) || ~any(p.K.s>=4)
    return
end

products = [];
top = startofSDPCone(p.K);
% Bound the total number of triples and the sizes of temporary matrices.
remaining = min(1024,floor(2e6/(nvar+size(p.binaryProduct,1))));
blocks = cell(numel(p.K.s),1);
added = 0;
for n = p.K.s(:)'
    first = top;
    top = top+n*n;
    work = n*(n-1)*(n-2)/6;
    if n < 4 || work > remaining
        continue
    end
    B = p.F_struc(first:top-1,:);
    if ~isreal(B) || ~all(p.isbinary(any(B(:,2:end),1)))
        continue
    end
    % Consecutive triples are already considered by the SDP GUB detector.
    triples = nchoosek(1:n,3);
    triples = triples(triples(:,3)-triples(:,1)>2,:);
    count = size(triples,1);
    remaining = remaining-count;
    indices = triples(:,[1 2 3 1 2 3 1 2 3]) + ...
        n*(triples(:,[1 1 1 2 2 2 3 3 3])-1);
    select = sparse(repmat((1:count)',9,1),indices(:),1,count,n*n);
    witness = select*B;
    A = witness(:,2:end);
    [r,~,a] = find(A);
    largest = accumarray(r,a,[count 1],@max,0);
    % Require strictly negative coefficients. Even the three largest
    % possible contributions must violate PSD by a numerical margin.
    margin = 1e-8*(1+select*sum(abs(B),2));
    valid = largest<0 & witness(:,1)+3*largest < -margin;
    support = spones(A(valid,:));
    if isempty(support), continue; end
    if isempty(products)
        % Several auxiliaries can represent one unordered pair.
        [~,keep] = unique(sort(p.binaryProduct(:,2:3),2),'rows');
        products = p.binaryProduct(keep,:);
        out = sparse(1:size(products,1),products(:,1),1,size(products,1),nvar);
    end
    pairs = support(:,products(:,2)) .* support(:,products(:,3));
    lifted = spones(pairs*out);
    use = sum(support,2)>2 & sum(lifted,2)>1;
    if ~any(use), continue; end
    m = nnz(use);
    block = [2*ones(m,1) -support(use,:); ones(m,1) -lifted(use,:)];
    added = added+1;
    blocks{added} = block(reshape([1:m;m+(1:m)],[],1),:);
end
cuts = vertcat(cuts,blocks{1:added});
end
