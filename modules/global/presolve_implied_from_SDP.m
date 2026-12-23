function p = presolve_implied_from_SDP(p)
if p.feasible && nnz(p.K.q)==0 && nnz(p.K.e)==0 && nnz(p.K.s) > 0
    % Search for rows where there is a constant, and a diagonal term 
    % which thus has to be strictly positive, we might leads us to a
    % constraints of the type sum x_i >= 1, if only non-negative integer
    % variables are involved, entering with positive coefficient (and v.s)
    newF = [];
    top = startofSDPCone(p.K);
    for i = 1:length(p.K.s)
        F = p.F_struc(top:top + p.K.s(i)^2-1,:);
        % Constant term in SDP
        X0 = reshape(F(:,1),p.K.s(i),p.K.s(i));
        % linear terms 
        XX = reshape(sum(F(:,2:end) ~= 0,2),p.K.s(i),p.K.s(i));
        % A constant coefficient alone does not make an entry nonzero:
        % variable terms might cancel it. Only use genuinely constant entries.
        constantNonzero = (X0 ~= 0) & (XX == 0);
        constantNonzero(1:p.K.s(i)+1:end) = false;
        candidates = find(any(constantNonzero,2) & (diag(X0)<=0) & diag(XX));
        if ~isempty(candidates);
            I = speye(p.K.s(i),p.K.s(i));
            pos = find(I(:));
            for j = candidates(1:end)'
                row = F(pos(j),2:end);
                used = find(row);
                if ~isempty(used)
                    % Semi-continuous variables are listed separately from
                    % the other continuous variables. They can be in (0,1).
                    if ~any(row(p.noninteger_variables)) && ~any(row(p.semicont_variables))
                        if all(row <=0) && all(p.ub(used)<=0)
                            row(find(row)) = 1;
                            newF = [newF;-1 -row];
                        elseif all(row >=0) && all(p.lb(used)>=0)
                            row(find(row)) = 1;
                            newF = [newF;-1 row];
                        end
                    end
                end
            end
        end
        top = top + p.K.s(i)^2;
    end    
    p = addInequality(p,newF);
    
    % Search for trivial variables entering in diagonal elements alone, and
    % not entering anywhere else in model. Bad modelling?
    % A power cone can also constrain the variable. Exclude every column
    % used before the SDP blocks, including the power-cone rows.
    % TODO: Check for possibility of different signs etc, currently only
    % implemented for typical test cases
    top = startofSDPCone(p.K);
    candidates = find(~any(p.F_struc(1:top-1,2:end),1));
    % This fixing rule uses only the linear objective and affine SDP data.
    if nnz(p.Q) || any(p.variabletype) || ~isempty(p.evalMap)
        candidates = [];
    end
    fixable = nan(1,length(candidates));   
    
    for j = 1:length(p.K.s)
        F = p.F_struc(top:top + p.K.s(j)^2-1,:);
        for i = 1:length(candidates(:)')
            X0 = reshape(F(:,1 + candidates(i)),p.K.s(j),p.K.s(j));
            % Diagonal matrix?
            d = diag(X0);
            if nnz((X0-diag(d)))==0                
                if all(sign(d)<=0) && p.c(candidates(i))>=0 && (isnan(fixable(i)) || fixable(i)==-1)
                    fixable(i) = -1;
                elseif all(sign(d)>=0) && p.c(candidates(i))<=0 && (isnan(fixable(i)) || fixable(i)==1)
                    fixable(i) = 1;
                else
                    fixable(i) = 0;
                end
            else
                fixable(i) = 0;
            end          
        end
        top = top + p.K.s(j)^2;
    end   
    for i = (find(~isnan(fixable)))
        if fixable(i) == 1 && ~isinf(p.ub(candidates((i))))
            p.lb(candidates((i))) = p.ub(candidates((i)));
        elseif fixable(i) == -1 && ~isinf(p.lb(candidates((i))))
            p.ub(candidates(i)) = p.lb(candidates((i)));
        end
    end
    % Make sure we didn't add redundants
    p = presolve_remove_repeatedrows(p);
end

