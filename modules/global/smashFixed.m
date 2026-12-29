function p = smashFixed(p,action)
% Even with no constraint rows the column count determines the number
% of variables for solver interfaces that infer it from F_struc.
if p.feasible && size(p.F_struc,2)>0
    r = find(p.lb == p.ub);
    if ~isempty(r)
        if ~isempty(p.F_struc)
            % Keep small offsets when large fixed terms cancel.
            p.F_struc(:,1) = stableAffineRows(p.F_struc(:,1),p.F_struc(:,1+r),p.lb(r));
        end
        if nargin == 1 || strcmp(action,'keep')
            p.F_struc(:,1+r) = 0;
        elseif strcmp(action,'reduce')
            % Not used, just testing
            p.F_struc(:,1+r) = [];
            p.f = linearObjectiveValue(p.f,p.c(r),p.lb(r));
            p.c(r) = [];
            p.lb(r)=[];
            p.ub(r)=[];                         
            p.Q(:,r)=[];
            p.Q(r,:)=[];
            p.variabletype(r) = [];
            p.monomtable(r,:) = [];
            p.monomtable(:,r) = [];
            kept = setdiff(1:length(p.c),r);
            [~,p.binary_variables] = find(ismember(kept,p.binary_variables));
            [~,p.integer_variables] = find(ismember(kept,p.binary_variables));
            p = presolve_strengthen_coefficients(p);
            p = presolve_empty_rows(p);                   
        else
            p.F_struc(:,1+r) = [];
        end
    end
end
