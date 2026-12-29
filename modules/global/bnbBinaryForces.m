function forces = bnbBinaryForces(p,direction)
% A single coefficient of the selected sign forces the other binaries
% in a zero-constant inequality with unit coefficients.
forces = {};
if ~p.feasible || ~p.K.l || isempty(p.binary_variables)
    return
end
F = p.F_struc(startofLPCone(p.K)+(0:p.K.l-1),:);
% Reject nonzero constants and nonbinary variables in one sparse pass.
binary = false(1,size(F,2));
binary(1+p.binary_variables) = true;
eligible = ~any(F(:,~binary),2);
if ~any(eligible)
    return
end
% Store inequalities as columns for cheap extraction of matching rows.
A = F(eligible,2:end).';
forcing = sum(A==direction,1);
forced = sum(A==-direction,1);
rows = find(forcing==1 & forcing+forced==sum(spones(A),1));
if isempty(rows)
    return
end
forces = cell(1,numel(rows));
for i = 1:numel(rows)
    row = A(:,rows(i));
    forces{i}.forcing = find(row==direction);
    forces{i}.forced = find(row==-direction).';
end
end
