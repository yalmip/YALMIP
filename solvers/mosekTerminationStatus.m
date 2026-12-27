function problem = mosekTerminationStatus(res,sol)
% A feasible incumbent can accompany an early stop. An optimal basic
% solution can also be available after the interior-point method stalls.
problem = [];
if ~isfield(res,'rcodestr') || (isfield(sol,'solsta') && ...
        any(strcmp(sol.solsta,{'OPTIMAL','INTEGER_OPTIMAL'})))
    return
end
switch res.rcodestr
    case {'MSK_RES_TRM_MAX_ITERATIONS','MSK_RES_TRM_MAX_TIME', ...
          'MSK_RES_TRM_SERVER_MAX_TIME','MSK_RES_TRM_MIO_NUM_RELAXS', ...
          'MSK_RES_TRM_MIO_NUM_BRANCHES','MSK_RES_TRM_NUM_MAX_NUM_INT_SOLUTIONS'}
        problem = 3;
    case {'MSK_RES_TRM_STALL','MSK_RES_TRM_NUMERICAL_PROBLEM','MSK_RES_TRM_MAX_NUM_SETBACKS'}
        problem = 4;
    case 'MSK_RES_TRM_USER_CALLBACK'
        problem = 16;
end
end
