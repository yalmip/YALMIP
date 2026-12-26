function [prob,model] = mosekPrimalModel(model)
% Use the primal formulation for LP/QP, mixed-integer and conic exports.
[model,alpha] = mosekPowerConeData(model);
prob.c = model.c;
if ~isempty(model.F_struc)
    prob.a = -model.F_struc(:,2:end);
    prob.buc = full(model.F_struc(:,1));
    prob.blc = repmat(-inf,length(prob.buc),1);
else
    prob.a = sparse(ones(1,length(model.c))); % Dummy constraint
    prob.buc = inf;
    prob.blc = -inf;
end
if isempty(model.lb)
    prob.blx = -inf(length(model.c),1);
else
    prob.blx = model.lb;
end
if isempty(model.ub)
    prob.bux = inf(length(model.c),1);
else
    prob.bux = model.ub;
end

if model.K.f>0
    prob.blc(1:model.K.f) = prob.buc(1:model.K.f);
end

[prob.qosubi,prob.qosubj,prob.qoval] = find(tril(sparse(2*model.Q)));

% Each cone coordinate has one slack and one linking equality.
top = model.K.f+model.K.l;
count = sum(model.K.q)+3*model.K.e+sum(model.K.p);
if count
    prob.cones = mosekConeBlocks(model.K,alpha,length(prob.c),false);
    prob.a = [prob.a [sparse(top,count);speye(count);sparse(sum(model.K.s.^2),count)]];
    rows = top+(1:count);
    prob.blc(rows) = prob.buc(rows);
    prob.c = [prob.c;zeros(count,1)];
    prob.blx = [prob.blx(:);-inf(count,1)];
    prob.bux = [prob.bux(:);inf(count,1)];
end

if any(model.K.s)

    top = top + count;
    sdpRows = top+(1:sum(model.K.s.^2));
    prob.blc(sdpRows) = prob.buc(sdpRows);

    prob.bara.subi = [];
    prob.bara.subj = [];
    prob.bara.subl = [];
    prob.bara.subk = [];
    prob.bardim  = model.K.s;
    prob.bara.val = [];

    prob.barc.subj = [];
    prob.barc.subk = [];
    prob.barc.subl = [];
    prob.barc.val = [];
    A = prob.a(top+1:end,:);
    blc = prob.blc(top+1:end);
    buc = prob.buc(top+1:end);
    prob.a = prob.a(1:top,:);
    prob.buc = prob.buc(1:top,:);
    prob.blc = prob.blc(1:top,:);
    topA = 0;
    for i = 1:length(model.K.s)
        jj = find(tril(true(model.K.s(i))));
        [kk,ll] = ind2sub([model.K.s(i) model.K.s(i)],jj);
        m = length(kk);
        prob.a = [prob.a;A(topA + jj,:)];
        prob.buc = [prob.buc;buc(topA + jj)];
        prob.blc = [prob.blc;blc(topA + jj)];
        prob.bara.subi = [prob.bara.subi top + (1:m)];
        prob.bara.subj = [ prob.bara.subj  i*ones(1,m)];
        prob.bara.subk = [prob.bara.subk kk(:)'];
        prob.bara.subl = [ prob.bara.subl ll(:)'];
        temp = ones(1,m);
        temp(kk~=ll) = temp(kk~=ll)/2;
        prob.bara.val = [prob.bara.val temp];
        top = top + m;
        topA = topA + model.K.s(i)^2;
    end
end

if ~isempty(model.integer_variables)
    prob.ints.sub = model.integer_variables;
end

if ~isempty(model.integer_variables) && model.options.warmstart && ~isempty(model.x0) && ~any(model.K.s)
	prob.sol.int.xx = nan(length(prob.c),1);
	prob.sol.int.xx(model.integer_variables) = model.x0(model.integer_variables);
end
