function p = presolve_impliedintegers_from_equalities(p)
% Record implied integrality for bound propagation, without branching on
% the extra variables. For example, z = 2*x implies integer z for integer x.
p.implied_integers = [];
if ~p.feasible || ~any(p.K.f)
    return
end
E = p.F_struc(1:p.K.f,:);
integer = false(1,size(E,2)-1);
integer(p.binary_variables) = true;
integer(p.integer_variables) = true;
candidate = find(~integer);
if isempty(candidate)
    return
end
% The constant and all coefficients must be integral. Among the remaining
% variables, only a sole variable with coefficient +1 or -1 is implied.
valid = ~any(E~=fix(E) | isinf(E),2);
[row,col,a] = find(E(valid,1+candidate));
if isempty(row)
    return
end
row = row(:);
col = col(:);
count = accumarray(row,1);
unit = col.*(abs(a(:))==1);
% Once count reaches one, the sum of the unit-coefficient column indices
% identifies the last variable, or zero if its coefficient is nonunit.
last = accumarray(row,unit);
seed = last(count==1 & last>0);
if isempty(seed)
    return
end
implied = false(size(candidate));
implied(seed) = true;
if any(count>1)
    % FIND groups entries by column. Visit each newly integral column
    % once, even when the equalities form a long chain in reverse order.
    n = numel(candidate);
    first = [1;1+cumsum(accumarray(col,1,[n 1]))];
    queue = zeros(1,n);
    tail = nnz(implied);
    queue(1:tail) = find(implied);
    head = 1;
    while head<=tail
        j = queue(head);
        head = head+1;
        for k = first(j):first(j+1)-1
            i = row(k);
            count(i) = count(i)-1;
            last(i) = last(i)-unit(k);
            if count(i)==1 && last(i)>0 && ~implied(last(i))
                implied(last(i)) = true;
                tail = tail+1;
                queue(tail) = last(i);
            end
        end
    end
end
p.implied_integers = candidate(implied);
