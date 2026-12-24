function feasible = checkfeasiblefast(p,x,tol)

feasible = 0;
if isempty(x)
    return
end
% Check residuals directly. At a large endpoint adding tol can round
% back to the endpoint itself, and an exact bound is feasible at tol=0.
if ~(all(x-p.ub <= tol) && all(p.lb-x <= tol))
    return
end

if ~isempty(p.F_struc)
    vecres = p.F_struc*[1;x];

    if any(p.K.f)
        if any(-abs(vecres(1:p.K.f)) < - tol)
            return
        end
    end

    if any(p.K.l)
        if any(vecres(p.K.f+1:p.K.f+p.K.l) <-tol)
            return
        end
    end

    if any(p.K.q)
        top = startofSOCPCone(p.K);
        for i = 1:length(p.K.q)
            n = p.K.q(i);
            X = vecres(top:top+n-1);top = top+n;
            if X(1)-norm(full(X(2:end))) < -tol
                return
            end
        end
    end
    
    if any(p.K.e)
        top = startofEXPCone(p.K);
        for i = 1:p.K.e           ;
            X = vecres(top:top+2);top = top+3;
            if any(~isfinite(X)) || X(2) < -tol || X(3) < -tol
                return
            elseif X(2) <= 0
                % Closure at y=0 requires x<=0 and z>=0.
                if X(1) > tol
                    return
                end
            elseif X(3) - X(2)*exp(X(1)/X(2)) < -tol
                return
            end
        end
    end
    
    if any(p.K.p)
        top = startofPOWCone(p.K);
        for i = 1:length(p.K.p)
            X = vecres(top:top+p.K.p(i)-1);
            a = X(end);
            top = top+p.K.p(i);
            if any(~isfinite(X)) || any(X(1:2)<-tol) || ...
                    max(0,X(1))^a*max(0,X(2))^(1-a) - norm(X(3:end-1)) < -tol
                return
            end
        end
    end

    if any(p.K.s)
        top = startofSDPCone(p.K);
        for i = 1:length(p.K.s)
            n = p.K.s(i);
            X = reshape(vecres(top:top+n^2-1),n,n);top = top+n^2;
            X = (X+X')/2 + tol*eye(n);
            [~,fail] = chol(X);
            if fail
                return
            end
        end
    end
end
feasible = 1;
