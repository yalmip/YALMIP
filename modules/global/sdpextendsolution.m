function [xtemp,fail] = sdpextendsolution(p,xtemp)
% Given z and H0 + H*x + Hz*z try to find scalar x
% such that SDP is feasible
% Used in MISDP heuristics
fail = 1;
if p.sdpextendable  
    Hy = p.sdpfix.H0 + reshape(p.sdpfix.Hz*xtemp(p.sdpfix.convars),p.K.s(1),p.K.s(1));
    k = p.sdpfix.forvars;
    s = eig(-full(Hy),full(p.sdpfix.Hx));
    s = real(s(isfinite(s) & abs(imag(s))<=1e-8));
    candidates = [s(:);p.lb(k);p.ub(k);xtemp(k)];
    candidates = unique(max(p.lb(k),min(p.ub(k),candidates)));
    candidates = candidates(isfinite(candidates));
    best = inf;
    for i = 1:length(candidates)
        trial = xtemp;
        trial(k) = candidates(i);
        if checkfeasiblefast(p,trial,1e-8)
            cost = computecost(p.f,p.c,p.Q,trial,p);
            if cost < best
                best = cost;
                xtemp = trial;
                fail = 0;
            end
        end
    end
end
