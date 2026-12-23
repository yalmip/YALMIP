function x = double(x);
%DOUBLE (Overloaded)

equality = isequal(x.List{2},'==');
expression = x.Evaluated{1};
x = double(expression);

% A particular assignment can make an elementwise constraint symmetric.
% Use the symbolic expression to decide which feasibility test applies.
if equality
    x = all(x(:)==0);
elseif ishermitian(expression)
    x = min(eig(x)) >= 0;
else
    x = min(x(:)) >= 0;
end
