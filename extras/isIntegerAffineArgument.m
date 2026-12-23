function yes = isIntegerAffineArgument(x,expanding)
% An integer coefficient on every declared integer or binary variable,
% and an integer offset, suffice. A single integer variable does not.
v = getvariables(x);
if expanding
    % expandmodel also includes constraints such as integer(x).
    declared = [yalmip('tempintvariables') yalmip('tempbinvariables')];
else
    declared = yalmip('quantvariables');
end
yes = all(ismember(v,declared));
if yes
    a = nonzeros(getbase(x));
    yes = isreal(a) && all(isfinite(a)) && all(a==fix(a));
end
