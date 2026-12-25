function p = detect_quadratic_disjoints(p)

p.quadraticdisjoints = [];
if any(p.K.l)
    top = startofLPCone(p.K);
    for i = 1:p.K.l
        row = p.F_struc(top,:);
        if nnz(row)<=3
            a = row(1);            
            [~,var,val] = find(row(2:end));
            if length(var)==1
                if p.variabletype(var)==2
                    if val > 0 && a < 0
                        % val*x^2 >= -a. Take square roots before dividing
                        % to avoid overflow, and round towards a smaller gap.
                        w = sqrt(-a)/sqrt(val);
                        w = w - 4*eps(w);
                        if isfinite(w) && w>0
                            x = find(p.monomtable(var,:));
                            p.quadraticdisjoints(:,end+1) = [x;w;-w];
                        end
                    end
                end
            end
        end
        top = top + 1;
    end
end
