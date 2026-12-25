function vars = differentiationVariables(f)
% Follow operator arguments to the independent variables, in ID order.
vars = depends(f);
extended = yalmip('extvariables');
if isempty(extended)
    return
end
active = intersect(vars,extended);
if ~isempty(active)
    graph = yalmip('getdependence');
    mt = yalmip('monomtable');
    while ~isempty(active)
        args = find(any(graph(active,:),1));
        parents = find(any(mt(args,:),1));
        active = intersect(setdiff(parents,vars),extended);
        vars = union(vars,parents);
    end
    vars = setdiff(vars,extended);
end
