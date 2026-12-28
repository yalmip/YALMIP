function model = presolve_bounds_from_modelbounds(model,remove,keepScaledNonlinear)
%% In case we move monomial constraints to bounds
%% we should remember that this was a nonlinear model
model.originallyNonlinearConstraints = 0;
if ~isempty(model.F_struc)      
    if any(any(model.F_struc(:,1+model.nonlinears)))
        model.originallyNonlinearConstraints = 1;
    end
    discrete = [model.integer_variables(:);model.binary_variables(:)];
    if isfield(model,'implied_integers')
        discrete = [discrete;model.implied_integers(:)];
    end
    [L,U,cand_rows_eq,cand_rows_lp] = find_lp_bounds(model.F_struc,model.K,[],[],0,discrete);
    lb = max([model.lb L],[],2);
    ub = min([model.ub U],[],2);
    % Check for empty intersections before removing the rows and trying
    % incumbents. Bound tolerances alone can hide a large row residual.
    if any(lb>ub) && isfield(model,'feasible')
        rows = [cand_rows_eq(:);model.K.f+cand_rows_lp(:)];
        [lb,ub] = reconcileSingletonBounds(lb,ub,model.lb,model.ub, ...
            -model.F_struc(rows,2:end),model.F_struc(rows,1),numel(cand_rows_eq));
        if any(lb>ub)
            model.feasible = 0;
        end
    end
    model.lb = lb;
    model.ub = ub;
    model.equalitypresolved = 1;
    if nargin > 1
        if remove
            % For a lifted z = f(x), evaluating a candidate can undo the
            % projection of z onto its bounds. Keep scaled rows so the
            % original residual and equality tolerance are still checked.
            if nargin >= 3 && keepScaledNonlinear && model.originallyNonlinearConstraints
                cols = 1+model.nonlinears;
                cand_rows_lp(any(abs(model.F_struc(model.K.f+cand_rows_lp,cols))>1,2)) = [];
                cand_rows_eq(any(abs(model.F_struc(cand_rows_eq,cols))>1,2)) = [];
            end
            if ~isempty(cand_rows_lp)
                model.F_struc(model.K.f + cand_rows_lp,:) = [];                
                [~,loc] = ismember(model.KCut.l,setdiff(1:model.K.l,cand_rows_lp));                
                model.KCut.l = loc(find(loc));                                
                model.K.l = model.K.l - length(cand_rows_lp);
            end
            if ~isempty(cand_rows_eq)
                model.F_struc(cand_rows_eq,:) = [];                
                [~,loc] = ismember(model.KCut.f,setdiff(1:model.K.f,cand_rows_eq));
                if ~isempty(loc)
                    model.KCut.f = loc(find(loc));
                end
                model.K.f = model.K.f - length(cand_rows_eq);
            end            
        end
    end
end


