function prob = precalcgpstruct(prob)
% Each monomial belongs to either the objective or one inequality.
% Cache its coefficient in log coordinates and the row of its constraint.
prob.b = full(prob.b(:));
prob.map = prob.map(:);
objective = prob.map==0;
prob.Afun = prob.A(objective,:);
prob.bfun = prob.b(objective);
prob.logbfun = log(prob.bfun);
prob.Acon = prob.A(~objective,:);
prob.group = prob.map(~objective);
prob.logbcon = log(prob.b(~objective));
m = max([0;prob.group]);
prob.B = sparse(prob.group,find(~objective),prob.b(~objective),m,size(prob.A,1));
prob.monomial = isequal(prob.group,(1:m)');
