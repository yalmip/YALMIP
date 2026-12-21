function [p,infeasible] = detectRedundantInfeasiblePOWRows(p)
infeasible = 0;
if any(p.K.p)
    newEqualities = [];
    nonnegative = [];
    top = startofPOWCone(p.K);
    for j = 1:length(p.K.p)
        % Looking for 0 >= norm(x3)
        m = p.K.p(j);
        M = p.F_struc(top:top+1,:);
        fixed = ~any(M,2);
        if any(fixed)
            % At a zero base the tail vanishes, but the other base must
            % still be nonnegative.
            nonnegative = [nonnegative;M(~fixed,:)];
            newEqualities = [newEqualities;
                             p.F_struc(top+2:top+m-2,:)];
            p.F_struc(top:top+m-1,:) = [];
            p.K.p(j) = 0;
        else
            top = top + m;
        end
    end
    p.K.p(p.K.p == 0) = [];
    p = addEquality(p,newEqualities);
    if ~isempty(nonnegative)
        p = addInequality(p,nonnegative);
    end
end
