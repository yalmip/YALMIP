function [x,upper,possible,p,successful] = sdpPump(p,x,tolerance)

upper = inf;
intvars = [p.integer_variables(:);p.binary_variables(:)];
convars = p.noninteger_variables;
possible = 0;
successful = 0;

if length(convars)==1 && length(p.K.s)==1 && p.K.s(1)>0 && sum(p.K.q)==0
    possible = 1;
    if isempty(p.sdpPumpData)
        p.sdpPumpData.H = p.F_struc(1+p.K.f+p.K.l:end,:);
        p.sdpPumpData.H0 = reshape(p.sdpPumpData.H(:,1),p.K.s(1),p.K.s(1));
        p.sdpPumpData.Hx = reshape(p.sdpPumpData.H(:,1+convars),p.K.s(1),p.K.s(1));
        p.sdpPumpData.Hz = p.sdpPumpData.H(:,1 + intvars);if nnz(p.sdpPumpData.Hz)/numel(p.sdpPumpData.Hz)>0.5;p.sdpPumpData.Hz = full(p.sdpPumpData.Hz);end    
    end
    Hy = p.sdpPumpData.H0 + reshape(p.sdpPumpData.Hz*x(intvars),p.K.s(1),p.K.s(1));
    % The feasible endpoint depends on the sign of Hx and the objective.
    % Direct pencil eigenvalues also retain a possible endpoint at zero.
    s = eig(-full(Hy),full(p.sdpPumpData.Hx));
    s = real(s(isfinite(s) & abs(imag(s))<=tolerance));
    candidates = [s(:);p.lb(convars);p.ub(convars);x(convars)];
    if p.Q(convars,convars)>0
        slope = p.c(convars)+p.Q(convars,:)*x+x'*p.Q(:,convars)-2*p.Q(convars,convars)*x(convars);
        candidates(end+1) = -slope/(2*p.Q(convars,convars));
    end
    candidates = unique(max(p.lb(convars),min(p.ub(convars),candidates)));
    candidates = candidates(isfinite(candidates));
    costs = zeros(length(candidates),1);
    for i = 1:length(candidates)
        trial = x;
        trial(convars) = candidates(i);
        costs(i) = computecost(p.f,p.c,p.Q,trial,p);
    end
    [~,order] = sort(costs);
    for i = order(:)'
        trial = x;
        trial(convars) = candidates(i);
        if checkfeasiblefast(p,trial,tolerance)
            x = trial;
            upper = costs(i);
            successful = 1;
            break
        end
    end
end
    
