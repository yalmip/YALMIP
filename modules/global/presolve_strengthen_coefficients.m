function p = presolve_strengthen_coefficients(p)

if p.feasible
    if p.K.f>0
        Aeq = -p.F_struc(1:p.K.f,2:end);
        beq = p.F_struc(1:p.K.f,1);
        A = [Aeq;-Aeq];
        b = [beq;-beq];
        [p.lb,p.ub] = tightenbounds(A,b,p.lb,p.ub,p.integer_variables,p.binary_variables);
    end
    if p.K.l>0        
        A = -p.F_struc(1+p.K.f:p.K.f+p.K.l,2:end);
        b = p.F_struc(1+p.K.f:p.K.f+p.K.l,1);        
        % tightenbounds also handles infinite endpoints. Computing a
        % separate bound without its roundoff allowance can exclude an
        % integer before propagation starts (e.g. floor(0.3/0.1)).
        [p.lb,p.ub,redundant] = tightenbounds(A,b,p.lb,p.ub,p.integer_variables,p.binary_variables);
        if ~isempty(redundant)
            p.F_struc(p.K.f+redundant,:)=[];
            p.K.l = p.K.l - length(redundant);
        end
    end
end

