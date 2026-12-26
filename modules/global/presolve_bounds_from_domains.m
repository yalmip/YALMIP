function model = presolve_bounds_from_domains(model);

% The real domain of a fractional power starts at zero. Negative powers
% have a pole there, but arbitrarily small positive bases are admissible.
signomials = find((model.variabletype == 4));
for i = 1:length(signomials)
    j = signomials(i);
    involved = find(model.monomtable(j,:));
    fractional = involved(model.monomtable(j,involved)~=fix(model.monomtable(j,involved)));
    model.lb(fractional) = max(0,model.lb(fractional));
end

if ~isempty(signomials) && model.K.f
    % A denominator x cannot vanish. Reduce x*(a+b'*y)=0 to a+b'*y=0
    % so an arbitrarily small x cannot hide a violation from the local
    % solver. This imposes no artificial lower bound on |x|.
    active = any(model.F_struc(:,1+signomials),1) | model.c(signomials)'~=0;
    denominator = any(model.monomtable(signomials(active),:)<0,1);
    for i = find(model.F_struc(1:model.K.f,1)==0)'
        row = model.F_struc(i,2:end);
        used = find(row);
        x = used(model.variabletype(used)==0);
        if ~isscalar(x) || ~denominator(x) || numel(used)<2 || any(model.variabletype(used)>2)
            continue
        end
        products = used(used~=x);
        factors = model.monomtable(products,:);
        if all(factors(:,x)>0)
            factors(:,x) = factors(:,x)-1;
            model.F_struc(i,:) = [row(x) row(products)*factors];
        end
    end
end

% The evaluation based operators can communicate the domain (although
% this really should be available via domain constraints anyway)
% The operator model can however also include range constraints, which we
% just as well might extract and add to the model
for i = 1:length(model.evalVariables)
    j = model.evalVariables(i);
    model.lb(j) = max([model.lb(j) model.evalMap{i}.properties.range(1)]);
    model.ub(j) = min([model.ub(j) model.evalMap{i}.properties.range(2)]);
    j = model.evalMap{i}.variableIndex;
    model.lb(j) = max([model.lb(j) repmat(model.evalMap{i}.properties.domain(1),length(j),1)],[],2);
    model.ub(j) = min([model.ub(j) repmat(model.evalMap{i}.properties.domain(2),length(j),1)],[],2);
end


