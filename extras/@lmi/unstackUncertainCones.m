function F = unstackUncertainCones(F,w)
% Stacked columns can describe different parts of a robust model, or
% involve different subsets of the uncertain coordinates.
F = flatten(F);
added = lmi;
infeasible = false;
keep = true(1,length(F.LMIid));
for i = 1:length(F.LMIid)
    block = F.clauses{i};
    switch block.type
        case 54
            type = 4;
        case 22
            type = 21;
        case 58
            type = 20;
        otherwise
            continue
    end
    if isempty(intersect(depends(block.data),getvariables(w)))
        continue
    end
    keep(i) = false;
    for k = 1:size(block.data,2)
        column = block.data(:,k);
        if isnumeric(column)
            if type==4
                slack = column(1)-norm(column(2:end));
            else
                slack = coneResidual(type,column);
            end
            infeasible = infeasible || ~(slack>=0);
        else
            clause = block;
            clause.type = type;
            clause.data = column;
            added.clauses{end+1} = clause;
            added.LMIid(end+1) = yalmip('lmiid');
        end
    end
end
if ~all(keep)
    F.clauses = F.clauses(keep);
    F.LMIid = F.LMIid(keep);
    F = F + added;
    if infeasible
        z = sdpvar(1);
        F = F + ([z;-z-1]>=0);
    end
end
