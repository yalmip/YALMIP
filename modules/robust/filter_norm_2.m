function [F,feasible] = filter_norm_2(all_f,all_c_w,all_c_x,all_Q_xw,x,Zmodel,allw,X,Q_xx,VariableType)

feasible = 1;
% As a first step, we figure out the radius
r = Zmodel.r;
center = Zmodel.center;
F = ([]);
ci_basis = all_c_w';
lastBici = [];
lastScalar = [];
% (bi' + (Bi*w)')*x + (ci'*w + di).
for i = 1:length(all_f)
    Bi = 2*all_Q_xw(:,length(x)*(i-1)+1:length(x)*i)';
    bi = all_c_x(length(x)*(i-1)+1:length(x)*i);
    if (nnz(ci_basis(:,i))==0) & nnz(Bi)==0
        F = F + (X(i)>=0);
        % This constraint row is constant
    elseif ~nnz(Bi)
        % Even in a mixed block, sum each numeric support together with
        % the center shift. Rounding them separately can lose the offset.
        ci = ci_basis(:,i);
        di = linearObjectiveValue(all_f(i),[ci;-norm(full(ci))],[center;r]);
        F = F + (x'*Q_xx{i}*x + bi'*x + di >= 0);
    else
        ci = ci_basis(:,i);
        di = all_f(i);
        % Shift |w-center|, wtilde = w-center i.e. w=wtilde+center
        if any(center)
            di = linearObjectiveValue(di,ci,center);
            bi = stableAffineRows(bi,Bi,center);
        end
        % Cache the entire norm, including the scale of a scalar factor.
        % A sign change leaves the norm invariant, but changes the shift.
        Bici = [Bi' ci];
        if ~isequal(lastBici,Bici) && ~isequal(lastBici,-Bici)
            used = find(any(Bici,2));
            if numel(used)==1
                support = sdpvar(1,1);
                F = F + (-support<=Bi(:,used)'*x+ci(used)<=support);
            else
                rows = find(any(Bi,2));
                if numel(rows)==1 && nnz(ci)==0
                    % Only the epigraph of abs(x(j)) can be reused across
                    % different coefficient vectors multiplying x(j).
                    if ~isequal(rows,lastScalar)
                        absX = sdpvar(1,1);
                        F = F + (-absX<=x(rows)<=absX);
                        lastScalar = rows;
                    end
                    support = norm(full(Bi(rows,used)))*absX;
                else
                    support = sdpvar(1,1);
                    F = F + cone(Bi(:,used)'*x+ci(used),support);
                end
            end
            lastBici = Bici;
        end
        F = F + (x'*Q_xx{i}*x+bi'*x + di - r*support >= 0);
    end
end
