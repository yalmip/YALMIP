function sys = dual(X)
%DUAL Extract dual variable
%   
%   Z = DUAL(F)     Returns the dual variable for the constraint F
% 
%   See also SOLVESDP
  
X = flatten(X);
nlmi = length(X.LMIid);

% Is it an empty SET
if (nlmi == 0) 
    sys = [];
    return
end

if nlmi==1
    sys = getMultiplier(X,1);
    return
else
    if ~(all(is(X,'elementwise')) || all(is(X,'equality')))
        error('Dual not applicable on list of constraints. Use dual(F(index)) or dual(F(''tag''))')
    end
end

% Preserve each constraint's position even if a multiplier is missing.
blocks = cell(nlmi,1);
for i = 1:nlmi
    blocks{i} = getMultiplier(X,i);
end
sys = vertcat(blocks{:});

function block = getMultiplier(X,i)
block = yalmip('dual',X.LMIid(i));
if isempty(block)
    dim = size(X.clauses{i}.data);
    if ismember(X.clauses{i}.type,[20 58])
        % The last row stores the power cone exponent.
        dim(1) = dim(1)-1;
    end
    block = nan(dim);
end
