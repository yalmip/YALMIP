function [simplex_model,simplexSum] = find_simplex_models(p)

simplex_model = false(1,numel(p));
simplexSum = zeros(1,numel(p));
for i = 1:length(p)
    aux = p{i};
    if aux.K.f~=1 || any(aux.K.q) || any(aux.K.s)
        continue
    end
    % A common nonzero coefficient gives sum(w) = b. Mixed signs do
    % not define a simplex, even if all magnitudes are equal.
    a = aux.F_struc(1,2:end);
    if isempty(a) || a(1)==0 || ~all(a==a(1))
        continue
    end
    b = full(-aux.F_struc(1,1)/a(1));
    aux.F_struc(1,:) = [];
    aux.K.f = 0;
    [aux,lower,upper] = find_simple_variable_bounds(aux);
    if b>=0 && all(lower==0) && aux.K.l==0 && all(upper>=b)
        simplex_model(i) = true;
        simplexSum(i) = b;
    end
end
