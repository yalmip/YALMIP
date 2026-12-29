function p = bounds_from_cones_to_lp(p)

if any(p.K.e)
    % x3 >= x2*exp(x1/x2) so x2>=0
    top = startofEXPCone(p.K);
    rows = top+1 + 3*(0:p.K.e-1);
    p = addInequality(p,p.F_struc(rows,:));
end

if any(p.K.p)
    % x1^a x2^(1-a)>=norm(x3) so x1,x2>=0
    first = cumsum([startofPOWCone(p.K);p.K.p(:)]);
    first(end) = [];
    rows = reshape([first first+1]',[],1);
    p = addInequality(p,p.F_struc(rows,:));
end

if any(p.K.s)
    % Collect all diagonal rows before slicing the sparse constraint matrix.
    top = startofSDPCone(p.K);
    rows = zeros(sum(p.K.s),1);
    offset = 0;
    for i = 1:numel(p.K.s)
        n = p.K.s(i);
        rows(offset+(1:n)) = top + (0:n-1)*(n+1);
        top = top + n^2;
        offset = offset + n;
    end
    D = p.F_struc(rows,:);
    D = D(sum(spones(D(:,2:end)),2)==1,:);
    if ~isempty(D)
        % Several blocks can impose different bounds on the same variable.
        [r,j,a] = find(D(:,2:end));
        b = -full(D(r,1))./a;
        pos = a>0;
        dims = [size(D,2)-1 1];
        if any(pos)
            p.lb(:) = max(p.lb(:),accumarray(j(pos),b(pos),dims,@max,-inf));
        end
        if any(~pos)
            p.ub(:) = min(p.ub(:),accumarray(j(~pos),b(~pos),dims,@min,inf));
        end
    end
end
