function [Fconv,info] = nonlineartocone(F)
%NONLINEARTOCONE Convert the scalar inequality F >= 0 to a second order cone.

Fconv = F;
info = 0;
if islinear(F)
    return
end

info = 1;
if numel(F)~=1
    if nargout<2
        error('nonlineartocone can only be applied to scalar inequalities')
    end
    return
end
if isreal(F)
    [Q,c,f,x,failed] = quaddecomp(F);
    if ~failed
        [R,failed] = factorizeQuadratic(-Q);
        if ~failed
            % F >= 0 is equivalent to ||R*x||^2 <= c'*x + f.
            if ~nnz(c) && f>=0
                % Avoid losing the unit shift for large constant radii.
                Fconv = cone(R*x,sqrt(f));
            else
                d = c'*x + f;
                Fconv = cone([R*x;0.5*(1-d)],0.5*(1+d));
            end
            info = 0;
            return
        end
    end
end
if nargout<2
    warning('Cannot re-write to second order cone constraint');
end
