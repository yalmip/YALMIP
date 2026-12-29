function [F,matched] = filter_affine_identities(F,w,model)
% Match polynomial identities in independent coordinates. Leave affine
% blocks for support maximization over the complete uncertainty set.
matched = [];
ids = getvariables(w);
mt = yalmip('monomtable');
remove = false(length(F),1);
for k = find(is(F,'equality'))'
    remove(k) = any(sum(mt(getvariables(F(k)),ids),2)>1);
end
if ~any(remove)
    return
end
equations = sdpvar(F(find(remove)));
F = F(find(~remove));
% Keep the original coefficients separate until all substitutions are
% done. For u=v=w combining 1e16*u^2 + v^2 first would lose the unit
% coefficient before cancellation against -1e16*w^2.
B = getbase(equations);
p = [1;recover(getvariables(equations))];

% Eliminate one coordinate per independent equation. Clear denominators
% instead of dividing out a pivot (e.g. 3*w1 = 2*w2). This preserves
% polynomial cancellations even when the ratio is not representable.
A = model.F_struc(1:model.K.f,:);
for k = 1:size(A,1)
    [scale,j] = max(abs(A(k,2:end)));
    if scale==0
        if A(k,1)~=0
            error('YALMIP:EmptyUncertaintySet','The uncertainty equations are inconsistent.')
        end
        continue
    end
    % A power-of-two rescaling keeps products near unit scale.
    [~,e] = log2(full(scale));
    row = A(k,:)/2^(e-1);
    a = full(row(j+1));
    rows = k + find(A(k+1:end,j+1));
    if ~isempty(rows)
        A(rows,:) = a*A(rows,:) - A(rows,j+1)*row;
    end
    mt = yalmip('monomtable');
    d = full(max(mt(getvariables(p),ids(j))));
    if isempty(d) || d==0
        continue
    end
    row(j+1) = 0;
    b = -row*[1;w];
    % For a*w(j) = b, replace each p by a^d*p(...,b/a,...).
    for i = 1:numel(p)
        if ~ismember(ids(j),depends(p(i)))
            if a^d~=1
                p(i) = a^d*p(i);
            end
            continue
        end
        [c,v] = coefficients(p(i),w(j));
        powers = degree(v,[],1);
        q = 0;
        for r = 1:numel(c)
            q = q + c(r)*a^(d-powers(r))*b^powers(r);
        end
        p(i) = q;
    end
end

T = getbase(p);
terms = [1;recover(getvariables(p))];
for i = 1:size(B,1)
    weights = B(i,:).';
    row = linearObjectiveValue(0,real(weights),T);
    if ~isreal(weights)
        row = row + 1i*linearObjectiveValue(0,imag(weights),T);
    end
    c = row*terms;
    if any(ismember(depends(c),ids))
        c = coefficients(c,w);
    end
    C = getbase(c);
    constant = ~any(C(:,2:end),2);
    if any(C(constant,1))
        % Preserve an infeasibility diagnostic for a false identity.
        z = sdpvar(1);
        matched = [z;-z-1]>=0;
        return
    elseif any(~constant)
        scale = full(max(abs(C(~constant,:)),[],2));
        matched = matched + (c(~constant)./scale==0);
    end
end
