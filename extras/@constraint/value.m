function yes = value(x)
%VALUE (Overloaded)

% Evaluate every link of a chained constraint. An assignment can make
% an elementwise inequality symmetric, so inspect the symbolic expression.
yes = true;
for k = 1:numel(x.Evaluated)
    expression = x.Evaluated{k};
    residual = value(expression);
    if strcmp(x.List{2*k},'==')
        yes = all(residual(:)==0);
    elseif size(residual,1)>1 && ishermitian(expression)
        yes = all(isfinite(residual(:))) && all(real(eig(full(residual)))>=0);
    else
        yes = all(residual(:)>=0);
    end
    if ~yes
        return
    end
end
