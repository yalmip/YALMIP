function [lb,ub,cand_rows_eq,cand_rows_lp] = find_lp_bounds(F_struc,K,lb,ub,sloppy,discrete)
%find_lp_bounds Internal function to extract upper and lower variable bounds

if nargin < 5
    sloppy = 0;
end
if nargin < 6
    discrete = [];
end

n = size(F_struc,2)-1;
if nargin < 3 || (isempty(lb) && isempty(ub))
    lb = -inf*ones(n,1);
    ub = inf*ones(n,1);
end
cand_rows_eq = [];
cand_rows_lp = [];
if (K.f ~=0)
    A = -F_struc(1:K.f,2:end);
    b = F_struc(1:K.f,1);
    cand_rows_eq = find(sum(A~=0,2)==1);
    if ~isempty(cand_rows_eq)
        [ii,jj,kk] = find(A(cand_rows_eq,:));
        [lower,upper] = singletonBounds(b(cand_rows_eq(ii)),kk,jj,discrete);
        for i = 1:numel(jj)
            j = jj(i);
            ub(j) = min(ub(j),upper(i));
            lb(j) = max(lb(j),lower(i));
        end
    end
end

if (K.l ~=0)
    A = -F_struc(K.f+1:K.f+K.l,2:end);
    b = F_struc(K.f+1:K.f+K.l,1);
    [lb,ub,cand_rows_lp] = localBoundsFromInequality(A,b,lb,ub,sloppy,discrete);
end

if isfield(K,'q') && nnz(K.q) > 0
    % Pick out the c'x+d termn in cone(Ax+b,cx+d)
    top = cumsum([1 K.q(1:end-1)]);
    A = -F_struc(K.f+K.l+top,2:end);
    b = F_struc(K.f+K.l+top,1);
    [lb,ub] = localBoundsFromInequality(A,b,lb,ub,sloppy,discrete);
end

function [lb,ub,cand_rows_lp] = localBoundsFromInequality(A,b,lb,ub,sloppy,discrete)
cand_rows_lp = find(sum(A~=0,2)==1);
if ~isempty(cand_rows_lp)
    [ii,jj,kk] = find(A(cand_rows_lp,:));
    [lower,upper] = singletonBounds(b(cand_rows_lp(ii)),kk,jj,discrete);
    s_pos = find(kk>0);
    s_neg = find(kk<=0);
    if ~isempty(s_pos)
        if sloppy
            % Allow sloppy check which might miss if there are several
            ub(jj(s_pos),1) = min(ub(jj(s_pos)),upper(s_pos));
        else
            for s = 1:length(s_pos)
                j = jj(s_pos(s));
                ub(j) = min(ub(j),upper(s_pos(s)));
            end
        end
    end
    if ~isempty(s_neg)
        if sloppy
            lb(jj(s_neg),1) = max(lb(jj(s_neg)),lower(s_neg));
        else
            for s = 1:length(s_neg)
                j = jj(s_neg(s));
                lb(j) = max(lb(j),lower(s_neg(s)));
            end
        end
    end
end

function [lower,upper] = singletonBounds(rhs,a,columns,discrete)
% Division can round across an integer boundary, e.g. 2048.1/.1.
% Recover the endpoint only when it exactly satisfies the original row.
rhs = full(rhs);
values = rhs./a;
candidate = round(values);
product = a.*candidate;
exact = values~=candidate & product==rhs;
values(exact) = candidate(exact);
lower = values;
upper = values;
if ~isempty(discrete)
    % A few ulps of quotient roundoff are allowed in update_integer_bounds.
    % Check the original row before removing it. At large scales the
    % nearest integer may violate the row by units, even if rhs/a rounds
    % to that integer. Preserve harmless decimal roundoff such as .3/.1.
    missed = abs(values-candidate)<=1e-12 & abs(product-rhs)>1e-12;
    if any(missed)
        missed = missed & ismember(columns,discrete);
        above = (product>rhs) == (a>0);
        upper(missed & above) = candidate(missed & above)-1;
        lower(missed & ~above) = candidate(missed & ~above)+1;
    end
end
