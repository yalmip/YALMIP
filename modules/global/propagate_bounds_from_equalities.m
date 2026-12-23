function p = propagate_bounds_from_equalities(p)

if p.K.f == 0
    return
end

try
    if ~any(abs(p.ub(p.branch_variables)-p.lb(p.branch_variables))>p.options.bmibnb.vartol)
        return
    end
catch
end

LU = [p.lb p.ub];

p_F_struc = p.F_struc;
n_p_F_struc_cols = size(p_F_struc,2);

fixedVars = find(p.lb == p.ub & p.variabletype(:) == 0);
if ~isempty(fixedVars)
    p_F_struc_forbilin = p_F_struc;
    p_F_struc_forbilin(:,1) = p_F_struc(:,1) + p_F_struc(:,1+fixedVars)*p.lb(fixedVars);
    p_F_struc_forbilin(:,1+fixedVars) = 0;
else
    p_F_struc_forbilin=p_F_struc;
end

usedVariables = find(any(p.F_struc(:,2:end)));
if all(isinf(p.lb(usedVariables))) & all(isinf(p.ub(usedVariables)))
    return
end

if p.K.f >0
    interestingRows = find(p_F_struc(1:p.K.f,1));    
    if ~isempty(interestingRows)
        S = p_F_struc(interestingRows,:);
        S(:,1)=0;
        S = sum(S|S,2) - abs(sum(S,2));
        interestingRows = interestingRows(find(S==0));
        for j = interestingRows(:)'
            thisrow = p_F_struc(j,:);
            if thisrow(1)<0
                thisrow = -thisrow;
            end
            [row,col,val] = find(thisrow);
            if length(row) == 1 && col(1) && abs(val)>1e-8
                p.feasible = 0;
                return
            end
            % Find bounds from sum(xi) = 1, xi>0
            if all(val(2:end) < 0)
                usedVars = col(2:end)-1;
                if all(p.lb(usedVars)>=0)
                    p.ub(usedVars) = min( p.ub(usedVars) , val(1)./abs(val(2:end)'));
                end
            end
        end
    end
    
    % Presolve from bilinear x*y == k
    if any(p.variabletype == 1)
        for j = 1:p.K.f
            if p_F_struc_forbilin(j,1)~=0
                [row,col,val] = find(p_F_struc_forbilin(j,:));
                
                % Find bounds from sum(xi) = 1, xi>0
                if length(col)==2
                    val = val/val(2); % val(1) + x==0
                    var = col(2)-1;
                    if p.variabletype(var)==1
                        [ij] = find(p.monomtable(var,:));
                        if p.lb(ij(1))>=0 & p.lb(ij(2))>=0
                            % xi*xj == val(1)
                            if -val(1)<0
                                p.feasible = 0;
                                return
                            else
                                p.ub(ij(2)) = min( p.ub(ij(2)),-val(1)/p.lb(ij(1)));
                                p.ub(ij(1)) = min( p.ub(ij(1)),-val(1)/p.lb(ij(2)));
                                p.lb(ij(2)) = max( p.lb(ij(2)),-val(1)/p.ub(ij(1)));
                                p.lb(ij(1)) = max( p.lb(ij(1)),-val(1)/p.ub(ij(2)));
                            end
                        elseif p.ub(ij(1))<=0 & p.ub(ij(2))<=0
                            if -val(1)<0
                                p.feasible = 0;
                                return
                            else
                                x = ij(1);y = ij(2);
                                if p.ub(y)
                                    p.lb(x) = max(p.lb(x),-val(1)/p.ub(y));
                                end
                                if p.ub(x)
                                    p.lb(y) = max(p.lb(y),-val(1)/p.ub(x));
                                end
                                if p.lb(y)
                                    p.ub(x) = min( p.ub(x),-val(1)/p.lb(y));
                                end
                                if p.ub(x)
                                    p.ub(y) = min( p.ub(y),-val(1)/p.lb(x));                                
                                end
                            end
                            
                        elseif -val(1)>0 &  p.lb(ij(1))>=0
                            p.lb(ij(2)) = max(0,p.lb(ij(2)));
                        elseif -val(1)>0 &  p.lb(ij(2))>=0
                            p.lb(ij(1)) = max(0,p.lb(ij(1)));
                        elseif val(1) < 0 &&  val(2) > 0 % x*y == pos so sign can be derived at least
                            if p.lb(ij(1))>=0
                                p.lb(ij(2)) = max(0,p.lb(ij(2)));
                            elseif p.lb(ij(2))>=0
                                p.lb(ij(1)) = max(0,p.lb(ij(1)));
                            elseif p.ub(ij(1))<=0
                                p.ub(ij(2)) = min(0,p.ub(ij(2)));
                            elseif p.ub(ij(2))<=0
                                 p.ub(ij(1)) = min(0,p.ub(ij(1)));
                            end
                        end
                    end
                end
            end
        end
    end
    
   
    A = p.F_struc(1:p.K.f,2:end);
    AT = A';
    terms = full(sum(spones(A),2));
    for j = find(terms>1)'
        % Simple x == y
        done = 0;
        b = full(p_F_struc(j,1));
        if b==0 && terms(j)==2
            [row,col,val] = find(p_F_struc(j,:));
            if length(row) == 2
                if val(1) == -val(2)
                    p.lb(col(1)-1) = max(p.lb(col(1)-1),p.lb(col(2)-1));
                    p.lb(col(2)-1) = max(p.lb(col(1)-1),p.lb(col(2)-1));
                    p.ub(col(1)-1) = min(p.ub(col(1)-1),p.ub(col(2)-1));
                    p.ub(col(2)-1) = min(p.ub(col(1)-1),p.ub(col(2)-1));
                    done = 1;
                elseif val(1) == val(2)
                    p.lb(col(1)-1) = max(p.lb(col(1)-1),-p.ub(col(2)-1));
                    p.lb(col(2)-1) = max(-p.ub(col(1)-1),p.lb(col(2)-1));
                    p.ub(col(1)-1) = min(p.ub(col(1)-1),-p.lb(col(2)-1));
                    p.ub(col(2)-1) = min(-p.lb(col(1)-1),p.ub(col(2)-1));
                    done = 1;
                end
            end
        end
        if ~done
            [idx,~,a] = find(AT(:,j));
            lb = p.lb(idx);
            ub = p.ub(idx);
            if ~all(isinf(lb) & isinf(ub))
                [lo,hi] = rowActivityBounds(a,-b,lb,ub);
                left = lo./a;
                right = hi./a;
                p.lb(idx) = max(lb,min(left,right));
                p.ub(idx) = min(ub,max(left,right));
            end
        end
    end
end
% Repair small inversions only. A narrow feasible interval can still
% have a large effect in another row with a large coefficient.
p = widenSmashedBox(p);
p = update_integer_bounds(p);

if ~isequal(LU,[p.lb p.ub])
    p.changedbounds = 1;
end

if any(p.lb > p.ub)
    p.feasible = 0;
end






























