function [yes,rows] = value(x)
%VALUE (Overloaded)

% Evaluate every link of a chained constraint. An assignment can make
% an elementwise inequality symmetric, so inspect the symbolic expression.
yes = true;
if nargout>1
    % NNZ needs each row's truth value, including constant rows.
    rows = cell(numel(x.Evaluated),1);
end
for k = 1:numel(x.Evaluated)
    expression = x.Evaluated{k};
    residual = value(expression);
    if strcmp(x.List{2*k},'==')
        holds = residual(:)==0;
    elseif size(residual,1)>1 && ishermitian(expression)
        holds = all(isfinite(residual(:))) && all(real(eig(full(residual)))>=0);
    else
        holds = residual(:)>=0;
    end
    yes = yes && all(holds);
    if nargout>1
        rows{k} = holds;
    elseif ~yes
        return
    end
end
if nargout>1
    rows = vertcat(rows{:});
end
