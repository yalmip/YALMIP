function [f,discrete,failed] = normalizeDiscreteRows(f)
% A positive common scale does not change the truth of a row. Remove it
% so that the integer gap applies also to e.g. .1*x + .15*y <= .25.
B = getbase(f);
failed = false;
fractional = any(B~=fix(B),2);
if nargout==1 && ~any(fractional)
    return
end
declared = [yalmip('tempintvariables') yalmip('tempbinvariables')];
other = find(~ismember(getvariables(f),declared));
discrete = ~any(B(:,other+1),2);
rows = find(fractional & discrete);
for i = rows(:)'
    unit = discreteCommonUnit(nonzeros(B(i,:)));
    if unit>0
        B(i,:) = round(B(i,:)/unit);
    else
        discrete(i) = false;
        failed = true;
    end
end
if ~isempty(rows)
    f = setbase(f,B);
end
