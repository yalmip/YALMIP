function sol = mosekContinuousSolution(res)
% A simplex solve may return only the basic solution. If both are
% present, use the same record for primal values, multipliers and status.
sol = [];
if ~isfield(res,'sol')
    return
end
if isfield(res.sol,'itr') && isfield(res.sol.itr,'prosta')
    sol = res.sol.itr;
end
if isfield(res.sol,'bas') && isfield(res.sol.bas,'prosta')
    basic = res.sol.bas;
    if isempty(sol) || (strcmp(sol.prosta,'UNKNOWN') && ...
            (~isfield(sol,'solsta') || strcmp(sol.solsta,'UNKNOWN')) && ...
            strcmp(basic.prosta,'PRIMAL_AND_DUAL_FEASIBLE') && ...
            isfield(basic,'solsta') && strcmp(basic.solsta,'OPTIMAL'))
        sol = basic;
    end
end
